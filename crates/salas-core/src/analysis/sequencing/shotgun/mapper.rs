//! Maps one read to a reference by seeding (16-mers), chaining and gap filling.
//!
//! shortcut: las parejas se mapean por separado, sin tamaño de inserto ni scaffolding; mejorar si se piden reordenamientos
//! shortcut: indels de hasta ~200 pb; los mayores se ven como hueco o lecturas recortadas; mejorar con lecturas partidas
//! shortcut: referencia de hasta 6 Mb (~300 MB); mejorar con pileup por ventanas

use std::sync::atomic::{AtomicBool, Ordering};

use crate::analysis::alignment::{AlignmentConfig, AlignmentMode, align_pairwise_cancellable};
use crate::analysis::sequencing::CONFIG;
use crate::analysis::sequencing::contig::{Index, SEED, kmers};

pub(super) const MAX_REFERENCE: usize = 6_000_000;
const MAX_WRAP: usize = 20_000;
const MAX_SEED_HITS: usize = 64;
const MIN_ANCHORS: usize = 3;
const MAX_GAP_CELLS: usize = 1_000_000;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Op {
    Aligned(u32),
    Insertion(u32),
    Deletion(u32),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Placement {
    /// In `0..len` of the reference.
    pub ref_start: usize,
    /// Offset in the oriented read (the bases before it are clipped).
    pub read_start: usize,
    pub reverse: bool,
    pub ambiguous: bool,
    pub ops: Vec<Op>,
}

pub(super) struct RefIndex {
    /// Upper-case reference plus, if circular, its first `min(len, MAX_WRAP)` bases.
    bases: Vec<u8>,
    len: usize,
    circular: bool,
    seeds: Index,
}

#[derive(Clone, Copy)]
struct Anchor {
    diag: usize,
    q: usize,
    r: usize,
}

struct Block {
    q: usize,
    r: usize,
    len: usize,
}

struct Segment {
    q: usize,
    r: usize,
    ops: Vec<Op>,
    bases: usize,
}

struct Window {
    count: usize,
    /// Best anchor count of a distinct window of the same strand.
    rival: usize,
    anchors: Vec<Anchor>,
}

fn is_acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
}

fn push_op(ops: &mut Vec<Op>, op: Op) {
    match (ops.last_mut(), op) {
        (_, Op::Aligned(0) | Op::Insertion(0) | Op::Deletion(0)) => {}
        (Some(Op::Aligned(a)), Op::Aligned(b))
        | (Some(Op::Insertion(a)), Op::Insertion(b))
        | (Some(Op::Deletion(a)), Op::Deletion(b)) => *a += b,
        _ => ops.push(op),
    }
}

impl RefIndex {
    pub fn new(residues: &str, circular: bool) -> Result<Self, String> {
        let mut bases: Vec<u8> = residues.bytes().map(|b| b.to_ascii_uppercase()).collect();
        let len = bases.len();
        if len < SEED {
            return Err(tr!(
                "The reference is too short to map reads (minimum 16 bp).",
                "La referencia es demasiado corta para mapear lecturas (mínimo 16 pb)."
            )
            .to_string());
        }
        if len > MAX_REFERENCE {
            return Err(tr!(
                "The reference is too long to map reads (maximum 6 Mb).",
                "La referencia es demasiado larga para mapear lecturas (máximo 6 Mb)."
            )
            .to_string());
        }
        if circular {
            bases.extend_from_within(..len.min(MAX_WRAP));
        }
        // Own index: skips windows with N or IUPAC codes (`base_code` would read them as T).
        let mut seeds: Index = kmers(&bases)
            .filter(|&(j, _)| bases[j..j + SEED].iter().all(|&b| is_acgt(b)))
            .map(|(j, c)| (c, j as u32))
            .collect();
        seeds.sort_unstable();
        Ok(Self {
            bases,
            len,
            circular,
            seeds,
        })
    }

    pub fn len(&self) -> usize {
        self.len
    }

    pub fn circular(&self) -> bool {
        self.circular
    }

    /// Base at `pos` (modulo the length).
    pub fn base(&self, pos: usize) -> u8 {
        self.bases[pos % self.len]
    }

    /// Base at a signed position: wraps in circular, `None` outside a linear one.
    fn base_at(&self, pos: i64) -> Option<u8> {
        if self.circular {
            Some(self.bases[pos.rem_euclid(self.len as i64) as usize])
        } else {
            usize::try_from(pos)
                .ok()
                .filter(|&p| p < self.len)
                .map(|p| self.bases[p])
        }
    }

    /// Exterior `None` = cancelled; interior `None` = does not map.
    /// `forward` and `reverse` (its reverse complement) must be upper case.
    pub fn place(
        &self,
        forward: &[u8],
        reverse: &[u8],
        cancel: &AtomicBool,
    ) -> Option<Option<Placement>> {
        if cancel.load(Ordering::Relaxed) {
            return None;
        }
        let fwd = self.best_window(forward);
        let rev = self.best_window(reverse);
        let (reversed, win, other) = if fwd.count >= rev.count {
            (false, fwd, rev)
        } else {
            (true, rev, fwd)
        };
        if win.count < MIN_ANCHORS {
            return Some(None);
        }
        let read = if reversed { reverse } else { forward };
        let cut = ambiguity_cut(win.count);
        let ambiguous = win.rival >= cut || other.count >= cut;
        let chain = chain_of(&win.anchors);
        if chain.len() < MIN_ANCHORS {
            return Some(None);
        }
        let blocks = merge_blocks(&chain);
        let Some(seg) = self.fill(read, &blocks, cancel)? else {
            return Some(None);
        };
        let (qe, re) = seg_end(&seg);
        let left = self.extend(read, seg.q as i64 - 1, seg.r as i64 - 1, -1);
        let right = self.extend(read, qe as i64, re as i64, 1);
        let (q0, r0) = (seg.q - left, seg.r as i64 - left as i64);
        let mut ops = Vec::new();
        push_op(&mut ops, Op::Aligned(left as u32));
        for op in seg.ops {
            push_op(&mut ops, op);
        }
        push_op(&mut ops, Op::Aligned(right as u32));
        let covered: usize = ops
            .iter()
            .map(|op| match *op {
                Op::Aligned(n) | Op::Insertion(n) => n as usize,
                Op::Deletion(_) => 0,
            })
            .sum();
        if covered < 30.max(read.len() * 3 / 10) {
            return Some(None);
        }
        let ref_start = if self.circular {
            r0.rem_euclid(self.len as i64) as usize
        } else {
            r0 as usize
        };
        Some(Some(Placement {
            ref_start,
            read_start: q0,
            reverse: reversed,
            ambiguous,
            ops,
        }))
    }

    /// Anchors of one strand and the best diagonal window.
    fn best_window(&self, read: &[u8]) -> Window {
        let mut anchors: Vec<Anchor> = Vec::new();
        for (i, code) in kmers(read) {
            if !read[i..i + SEED].iter().all(|&b| is_acgt(b)) {
                continue;
            }
            let start = self.seeds.partition_point(|e| e.0 < code);
            let hits = || self.seeds[start..].iter().take_while(|e| e.0 == code);
            if hits().take(MAX_SEED_HITS + 1).count() > MAX_SEED_HITS {
                continue;
            }
            for &(_, j) in hits() {
                let j = j as usize;
                if self.bases[j..j + SEED] == read[i..i + SEED] {
                    anchors.push(Anchor {
                        diag: j + read.len() - i,
                        q: i,
                        r: j,
                    });
                }
            }
        }
        anchors.sort_unstable_by_key(|a| (a.diag, a.q));
        let width = 200.max(read.len() / 10);
        let n = anchors.len();
        // counts[i] = anchors with diagonal in [diag_i, diag_i + width]
        let mut counts = Vec::with_capacity(n);
        let mut hi = 0;
        for i in 0..n {
            while hi < n && anchors[hi].diag <= anchors[i].diag + width {
                hi += 1;
            }
            counts.push(hi - i);
        }
        let Some(best) = (0..n).reduce(|b, i| if counts[i] > counts[b] { i } else { b }) else {
            return Window {
                count: 0,
                rival: 0,
                anchors,
            };
        };
        let d0 = anchors[best].diag;
        let rival = (0..n)
            .filter(|&i| {
                let dist = anchors[i].diag.abs_diff(d0);
                let wrapped = dist % self.len;
                dist > width && (!self.circular || wrapped.min(self.len - wrapped) > width)
            })
            .map(|i| counts[i])
            .max()
            .unwrap_or(0);
        let count = counts[best];
        let anchors = anchors[best..best + count].to_vec();
        Window {
            count,
            rival,
            anchors,
        }
    }

    /// Ungapped extension (+1/-4) from `(q, r)` in direction `step`; returns the best length.
    fn extend(&self, read: &[u8], mut q: i64, mut r: i64, step: i64) -> usize {
        let (mut score, mut best, mut best_len, mut n) = (0i32, 0i32, 0usize, 0usize);
        while q >= 0 && (q as usize) < read.len() {
            let Some(b) = self.base_at(r) else { break };
            let c = read[q as usize];
            score += if c == b && is_acgt(c) { 1 } else { -4 };
            n += 1;
            if score > best {
                best = score;
                best_len = n;
            }
            q += step;
            r += step;
        }
        best_len
    }

    /// Joins the blocks with gap ops; the best segment if an oversized gap splits the chain.
    /// Exterior `None` = cancelled.
    fn fill(&self, read: &[u8], blocks: &[Block], cancel: &AtomicBool) -> Option<Option<Segment>> {
        let new_seg = |b: &Block| Segment {
            q: b.q,
            r: b.r,
            ops: vec![Op::Aligned(b.len as u32)],
            bases: b.len,
        };
        let mut segs: Vec<Segment> = Vec::new();
        let mut cur = new_seg(&blocks[0]);
        for w in blocks.windows(2) {
            let (p, b) = (&w[0], &w[1]);
            match self.gap(read, (p.q + p.len, b.q), (p.r + p.len, b.r), cancel)? {
                Some(ops) => {
                    for op in ops {
                        push_op(&mut cur.ops, op);
                    }
                    push_op(&mut cur.ops, Op::Aligned(b.len as u32));
                    cur.bases += b.len;
                }
                None => segs.push(std::mem::replace(&mut cur, new_seg(b))),
            }
        }
        segs.push(cur);
        let mut it = segs.into_iter();
        let first = it.next();
        Some(first.map(|f| it.fold(f, |best, s| if s.bases > best.bases { s } else { best })))
    }

    /// Ops between two blocks. Exterior `None` = cancelled; interior `None` = too big.
    fn gap(
        &self,
        read: &[u8],
        (qa, qb): (usize, usize),
        (ra, rb): (usize, usize),
        cancel: &AtomicBool,
    ) -> Option<Option<Vec<Op>>> {
        let (la, lb) = (qb - qa, rb - ra);
        if la == 0 || lb == 0 {
            // `align_pairwise` returns no gaps for an empty input: direct indel.
            let mut ops = Vec::new();
            push_op(&mut ops, Op::Insertion(la as u32));
            push_op(&mut ops, Op::Deletion(lb as u32));
            return Some(Some(ops));
        }
        if la == lb {
            let mm = (0..la)
                .filter(|&k| read[qa + k] != self.bases[ra + k] || !is_acgt(read[qa + k]))
                .count();
            if mm * 10 <= la {
                return Some(Some(vec![Op::Aligned(la as u32)]));
            }
        }
        if la.saturating_mul(lb) > MAX_GAP_CELLS {
            return Some(None);
        }
        let q = std::str::from_utf8(&read[qa..qb]).ok()?;
        let t = std::str::from_utf8(&self.bases[ra..rb]).ok()?;
        let cfg = AlignmentConfig {
            mode: AlignmentMode::Global,
            ..CONFIG
        };
        let aln = align_pairwise_cancellable(q, t, &cfg, cancel)?;
        let mut ops = Vec::new();
        for (a, b) in aln.query_aligned.bytes().zip(aln.target_aligned.bytes()) {
            push_op(
                &mut ops,
                match (a, b) {
                    (b'-', _) => Op::Deletion(1),
                    (_, b'-') => Op::Insertion(1),
                    _ => Op::Aligned(1),
                },
            );
        }
        Some(Some(ops))
    }
}

/// Another window is a rival from 90 % of the best one.
fn ambiguity_cut(best: usize) -> usize {
    (best * 9).div_ceil(10).max(1)
}

/// Longest chain increasing in read and reference (strict), O(n log n).
fn chain_of(anchors: &[Anchor]) -> Vec<Anchor> {
    let mut a = anchors.to_vec();
    a.sort_unstable_by_key(|x| (x.q, std::cmp::Reverse(x.r)));
    let mut tails: Vec<usize> = Vec::new(); // index of the smallest tail per length
    let mut prev = vec![usize::MAX; a.len()];
    for i in 0..a.len() {
        let pos = tails.partition_point(|&t| a[t].r < a[i].r);
        if pos > 0 {
            prev[i] = tails[pos - 1];
        }
        if pos == tails.len() {
            tails.push(i);
        } else {
            tails[pos] = i;
        }
    }
    let mut chain = Vec::with_capacity(tails.len());
    let mut i = tails.last().copied().unwrap_or(usize::MAX);
    while i != usize::MAX {
        chain.push(a[i]);
        i = prev[i];
    }
    chain.reverse();
    chain
}

/// Merges contiguous anchors of one diagonal; drops those overlapping on another diagonal.
fn merge_blocks(chain: &[Anchor]) -> Vec<Block> {
    let diag = |q: usize, r: usize| r as i64 - q as i64;
    let mut blocks: Vec<Block> = Vec::new();
    let mut cur = Block {
        q: chain[0].q,
        r: chain[0].r,
        len: SEED,
    };
    for a in &chain[1..] {
        if diag(a.q, a.r) == diag(cur.q, cur.r) && a.q <= cur.q + cur.len {
            cur.len = a.q + SEED - cur.q;
        } else if a.q >= cur.q + cur.len && a.r >= cur.r + cur.len {
            blocks.push(std::mem::replace(
                &mut cur,
                Block {
                    q: a.q,
                    r: a.r,
                    len: SEED,
                },
            ));
        }
    }
    blocks.push(cur);
    blocks
}

/// End `(read, ref)` coordinates of a segment.
fn seg_end(s: &Segment) -> (usize, usize) {
    s.ops.iter().fold((s.q, s.r), |(q, r), op| match *op {
        Op::Aligned(n) => (q + n as usize, r + n as usize),
        Op::Insertion(n) => (q + n as usize, r),
        Op::Deletion(n) => (q, r + n as usize),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::iupac::reverse_complement;

    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            self.0 >> 33
        }
        fn dna(&mut self, n: usize) -> String {
            (0..n)
                .map(|_| b"ACGT"[(self.next() % 4) as usize] as char)
                .collect()
        }
    }

    fn rc(s: &str) -> String {
        reverse_complement(s, false)
    }

    fn place(idx: &RefIndex, read: &str) -> Option<Placement> {
        let cancel = AtomicBool::new(false);
        idx.place(read.as_bytes(), rc(read).as_bytes(), &cancel)
            .expect("not cancelled")
    }

    fn total(p: &Placement, pick: fn(&Op) -> Option<u32>) -> u32 {
        p.ops.iter().filter_map(pick).sum()
    }
    fn aligned(o: &Op) -> Option<u32> {
        if let Op::Aligned(n) = o {
            Some(*n)
        } else {
            None
        }
    }
    fn inserted(o: &Op) -> Option<u32> {
        if let Op::Insertion(n) = o {
            Some(*n)
        } else {
            None
        }
    }
    fn deleted(o: &Op) -> Option<u32> {
        if let Op::Deletion(n) = o {
            Some(*n)
        } else {
            None
        }
    }

    #[test]
    fn exact_read_maps_on_both_strands() {
        let r = Lcg(1).dna(1000);
        let idx = RefIndex::new(&r, false).unwrap();
        let read = &r[300..400];
        let p = place(&idx, read).unwrap();
        assert_eq!(
            (p.ref_start, p.read_start, p.reverse, p.ambiguous),
            (300, 0, false, false)
        );
        assert_eq!(p.ops, vec![Op::Aligned(100)]);
        let p = place(&idx, &rc(read)).unwrap();
        assert_eq!((p.ref_start, p.reverse), (300, true));
        assert_eq!(p.ops, vec![Op::Aligned(100)]);
    }

    #[test]
    fn read_with_a_snv_and_an_indel_has_the_right_ops() {
        let r = Lcg(2).dna(2000);
        let idx = RefIndex::new(&r, false).unwrap();
        let mut read: Vec<u8> = r[500..700].bytes().collect();
        read[40] = if read[40] == b'A' { b'C' } else { b'A' }; // SNV
        read.drain(100..103); // 3 bp deletion
        read.splice(150..150, *b"GGGGG"); // 5 bp insertion
        let p = place(&idx, std::str::from_utf8(&read).unwrap()).unwrap();
        assert_eq!((p.ref_start, p.read_start), (500, 0));
        assert_eq!((total(&p, deleted), total(&p, inserted)), (3, 5));
        assert_eq!(total(&p, aligned) as usize + 5, read.len());
    }

    #[test]
    fn read_crossing_the_origin_maps_on_a_circular_reference() {
        let r = Lcg(3).dna(1000);
        let idx = RefIndex::new(&r, true).unwrap();
        let read = format!("{}{}", &r[950..], &r[..50]);
        let p = place(&idx, &read).unwrap();
        assert_eq!((p.ref_start, p.read_start), (950, 0));
        assert_eq!(p.ops, vec![Op::Aligned(100)]);
        assert!(!p.ambiguous);
    }

    #[test]
    fn the_same_read_is_clipped_on_a_linear_reference() {
        let r = Lcg(3).dna(1000);
        let idx = RefIndex::new(&r, false).unwrap();
        let read = format!("{}{}", &r[950..], &r[..50]);
        let p = place(&idx, &read).unwrap();
        // Only one half maps; the other is clipped.
        let n = total(&p, aligned);
        assert!((50..60).contains(&n), "{n}");
        assert!(p.ref_start == 950 || p.ref_start == 0);
    }

    #[test]
    fn repeat_reads_are_ambiguous() {
        let unit = Lcg(4).dna(300);
        let r = format!("{}{}{}{}", Lcg(5).dna(400), unit, Lcg(6).dna(400), unit);
        let idx = RefIndex::new(&r, false).unwrap();
        let p = place(&idx, &unit[50..150]).unwrap();
        assert!(p.ambiguous);
        assert_eq!(p.ref_start, 450); // first copy
        assert!(!place(&idx, &r[100..200]).unwrap().ambiguous);
    }

    #[test]
    fn circular_wrap_is_not_a_repeat() {
        let r = Lcg(7).dna(600);
        let idx = RefIndex::new(&r, true).unwrap();
        // its anchors exist at `pos` and at `pos + len` of the extended reference
        let p = place(&idx, &r[20..120]).unwrap();
        assert!(!p.ambiguous);
        assert_eq!(p.ref_start, 20);
    }

    #[test]
    fn noisy_long_read_maps() {
        let mut g = Lcg(8);
        let r = g.dna(5000);
        let idx = RefIndex::new(&r, false).unwrap();
        let mut read = String::new();
        for c in r[1000..3000].chars() {
            match g.next() % 100 {
                0..=3 => read.push(b"ACGT"[(g.next() % 4) as usize] as char), // substitution
                4..=5 => {}                                                   // deletion
                6..=7 => {
                    read.push(c);
                    read.push(b"ACGT"[(g.next() % 4) as usize] as char); // insertion
                }
                _ => read.push(c),
            }
        }
        assert_eq!(idx.base(1005), r.as_bytes()[1005]);
        let p = place(&idx, &read).expect("maps");
        assert!(!p.reverse && !p.ambiguous);
        assert!(
            (p.ref_start - p.read_start).abs_diff(1000) < 30,
            "{} {}",
            p.ref_start,
            p.read_start
        );
        let covered = total(&p, aligned) + total(&p, inserted);
        assert!(covered as usize > read.len() * 9 / 10, "{covered}");
    }

    #[test]
    fn unrelated_read_does_not_map() {
        let idx = RefIndex::new(&Lcg(9).dna(3000), false).unwrap();
        assert!(place(&idx, &Lcg(10).dna(150)).is_none());
    }

    #[test]
    fn n_in_read_or_reference_is_not_an_anchor() {
        // all-N reference: T-rich windows of the read must not anchor (base_code reads N as T)
        let idx = RefIndex::new(&"N".repeat(500), false).unwrap();
        assert!(place(&idx, &"T".repeat(100)).is_none());
        // N every 10 bases in the read leaves no clean 16-mer
        let r = Lcg(11).dna(1000);
        let idx = RefIndex::new(&r, false).unwrap();
        let mut read: Vec<u8> = r[200..300].bytes().collect();
        for i in (5..100).step_by(10) {
            read[i] = b'N';
        }
        assert!(place(&idx, std::str::from_utf8(&read).unwrap()).is_none());
    }

    #[test]
    fn oversized_reference_is_rejected() {
        assert!(RefIndex::new(&"A".repeat(MAX_REFERENCE + 1), false).is_err());
        assert!(RefIndex::new("ACGT", false).is_err());
    }

    #[test]
    fn place_stops_when_cancelled() {
        let r = Lcg(12).dna(500);
        let idx = RefIndex::new(&r, false).unwrap();
        let cancel = AtomicBool::new(true);
        assert!(
            idx.place(&r.as_bytes()[..100], rc(&r[..100]).as_bytes(), &cancel)
                .is_none()
        );
    }
}
