//! De novo assembly: de Bruijn graph of canonical 31-mers, tip and bubble cleaning.
//!
//! shortcut: un solo k = 31; repeticiones de más de 30 pb parten el contig; mejorar con varios k
//! shortcut: máximo 14 M de k-meros distintos (~430 MB); mejorar con conteo por particiones

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::atomic::{AtomicBool, Ordering};

use crate::analysis::sequencing::report::{AssembledContig, AssemblyReport};

/// Odd, so no k-mer is its own reverse complement.
pub(super) const K: usize = 31;
const MAX_KMERS: usize = 14_000_000;
const MIN_CONTIG: usize = 200;
/// Mean error rate above which the reads are too noisy for this assembler.
pub(super) const MAX_ERROR: f64 = 0.02;
const MAX_ROUNDS: usize = 10;
/// K-mers processed between two cancellation checks.
const CHECK_EVERY: usize = 65_536;
const MAX_CONTIGS: usize = 200;
const HIST: usize = 256;
const MASK: u64 = (1u64 << (2 * K)) - 1;

fn code(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Reverse complement of a 2-bit packed k-mer (A=0, C=1, G=2, T=3).
fn rc(x: u64) -> u64 {
    let mut v = !x;
    v = ((v >> 2) & 0x3333_3333_3333_3333) | ((v & 0x3333_3333_3333_3333) << 2);
    v = ((v >> 4) & 0x0F0F_0F0F_0F0F_0F0F) | ((v & 0x0F0F_0F0F_0F0F_0F0F) << 4);
    v.swap_bytes() >> (64 - 2 * K)
}

fn decode(x: u64) -> Vec<u8> {
    (0..K)
        .rev()
        .map(|i| b"ACGT"[((x >> (2 * i)) & 3) as usize])
        .collect()
}

fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

fn cancelled(cancel: &AtomicBool) -> bool {
    cancel.load(Ordering::Relaxed)
}

/// Counts canonical k-mers of the reads.
pub(super) struct KmerCounter {
    counts: HashMap<u64, u32>,
    max: usize,
}

impl Default for KmerCounter {
    fn default() -> Self {
        Self {
            counts: HashMap::new(),
            max: MAX_KMERS,
        }
    }
}

impl KmerCounter {
    /// `N` (or any non-ACGT byte) restarts the k-mer window.
    pub fn add(&mut self, read: &[u8]) -> Result<(), String> {
        let (mut fwd, mut len) = (0u64, 0usize);
        for &b in read {
            let Some(c) = code(b) else {
                (fwd, len) = (0, 0);
                continue;
            };
            fwd = ((fwd << 2) | c) & MASK;
            len += 1;
            if len >= K {
                self.bump(fwd.min(rc(fwd)))?;
            }
        }
        Ok(())
    }

    fn bump(&mut self, key: u64) -> Result<(), String> {
        if let Some(c) = self.counts.get_mut(&key) {
            *c = c.saturating_add(1);
            return Ok(());
        }
        if self.counts.len() >= self.max {
            // Singletons are almost all sequencing errors: drop them to make room.
            self.counts.retain(|_, c| *c > 1);
            if self.counts.len() > self.max / 2 {
                return Err(tr!(
                    "Genome too large for the de novo assembler",
                    "Genoma demasiado grande para el ensamblador de novo"
                )
                .to_string());
            }
        }
        self.counts.insert(key, 1);
        Ok(())
    }

    /// `None` = cancelled.
    pub fn assemble(self, cancel: &AtomicBool) -> Option<Result<AssemblyReport, String>> {
        let mut hist = vec![0u64; HIST];
        for &c in self.counts.values() {
            hist[(c as usize).min(HIST - 1)] += 1;
        }
        let valley = valley(&hist);
        let mut kept: Vec<(u64, u32)> = self
            .counts
            .into_iter()
            .filter(|&(_, c)| c >= valley)
            .collect();
        let mut sorted: Vec<u32> = kept.iter().map(|&(_, c)| c).collect();
        sorted.sort_unstable();
        let median = sorted.get(sorted.len() / 2).copied().unwrap_or(0);
        drop(sorted);
        // The relative part covers plasmids at thousands of X, where the histogram valley is too low.
        let min_count = valley.max(median / 10);
        kept.retain(|&(_, c)| c >= min_count);
        kept.sort_unstable_by_key(|&(k, _)| k);
        let mut graph = Graph {
            alive: vec![true; kept.len()],
            counts: kept.iter().map(|&(_, c)| c).collect(),
            keys: kept.into_iter().map(|(k, _)| k).collect(),
        };

        let mut unitigs = Vec::new();
        for round in 0..=MAX_ROUNDS {
            if cancelled(cancel) {
                return None;
            }
            unitigs = graph.unitigs(cancel)?;
            if round == MAX_ROUNDS {
                break;
            }
            let weak = Cleaner::new(&graph, &unitigs).weak();
            if weak.is_empty() {
                break;
            }
            for id in weak {
                for kmer in kmers_of(&unitigs[id].seq) {
                    if let Some(i) = graph.index(kmer) {
                        graph.alive[i] = false;
                    }
                }
            }
        }
        Some(Ok(report(unitigs, min_count)))
    }
}

fn report(unitigs: Vec<Unitig>, min_count: u32) -> AssemblyReport {
    let mut contigs: Vec<AssembledContig> = unitigs
        .into_iter()
        .filter(|u| u.seq.len() >= MIN_CONTIG)
        .map(|u| {
            let reverse = revcomp(&u.seq);
            let seq = if reverse < u.seq { reverse } else { u.seq };
            AssembledContig {
                sequence: String::from_utf8(seq).unwrap_or_default(),
                depth: (u.sum as f64 / u.nk as f64) as f32,
                circular: u.circular,
            }
        })
        .collect();
    contigs.sort_by(|a, b| {
        b.sequence
            .len()
            .cmp(&a.sequence.len())
            .then_with(|| a.sequence.cmp(&b.sequence))
    });
    let lens: Vec<usize> = contigs.iter().map(|c| c.sequence.len()).collect();
    let (contig_count, total_len) = (contigs.len(), lens.iter().sum());
    contigs.truncate(MAX_CONTIGS);
    AssemblyReport {
        k: K,
        min_count,
        contigs,
        contig_count,
        total_len,
        n50: n50(&lens),
    }
}

/// First local minimum of the count histogram after the error peak (`h[c]` = k-mers seen `c` times).
fn valley(h: &[u64]) -> u32 {
    let mut t = 2;
    while t + 1 < h.len() && h[t + 1] < h[t] {
        t += 1;
    }
    t as u32
}

fn n50(sorted_desc: &[usize]) -> usize {
    let total: usize = sorted_desc.iter().sum();
    let mut acc = 0;
    for &l in sorted_desc {
        acc += l;
        if acc * 2 >= total {
            return l;
        }
    }
    0
}

fn kmers_of(seq: &[u8]) -> impl Iterator<Item = u64> + '_ {
    seq.windows(K)
        .map(|w| w.iter().fold(0u64, |a, &b| (a << 2) | code(b).unwrap_or(0)))
}

struct Unitig {
    /// Oriented sequence (circular: without the repeated `K - 1` bases).
    seq: Vec<u8>,
    first: u64,
    last: u64,
    nk: usize,
    sum: u64,
    circular: bool,
}

impl Unitig {
    fn coverage(&self) -> f64 {
        self.sum as f64 / self.nk as f64
    }
}

/// Surviving k-mers, sorted by canonical value.
struct Graph {
    keys: Vec<u64>,
    counts: Vec<u32>,
    alive: Vec<bool>,
}

impl Graph {
    fn index(&self, oriented: u64) -> Option<usize> {
        let key = oriented.min(rc(oriented));
        self.keys
            .binary_search(&key)
            .ok()
            .filter(|&i| self.alive[i])
    }

    fn successors(&self, x: u64) -> impl Iterator<Item = u64> + '_ {
        (0..4u64)
            .map(move |b| ((x << 2) | b) & MASK)
            .filter(move |&y| self.index(y).is_some())
    }

    /// Cannot be extended backwards: not exactly one predecessor, or that one branches.
    fn is_start(&self, x: u64) -> bool {
        let mut preds = self.successors(rc(x));
        match (preds.next(), preds.next()) {
            (Some(p), None) => self.successors(rc(p)).count() != 1,
            _ => true,
        }
    }

    fn walk(&self, start: u64, visited: &mut [bool]) -> Unitig {
        let mut seq = decode(start);
        let (mut cur, mut nk, mut circular) = (start, 1, false);
        let i = self.index(start).unwrap_or(0);
        visited[i] = true;
        let mut sum = u64::from(self.counts[i]);
        loop {
            let mut next = self.successors(cur);
            let (Some(y), None) = (next.next(), next.next()) else {
                break;
            };
            if self.successors(rc(y)).count() != 1 {
                break;
            }
            if y == start {
                circular = true;
                break;
            }
            let Some(j) = self.index(y).filter(|&j| !visited[j]) else {
                break;
            };
            visited[j] = true;
            sum += u64::from(self.counts[j]);
            seq.push(b"ACGT"[(y & 3) as usize]);
            nk += 1;
            cur = y;
        }
        if circular {
            seq.truncate(nk);
        }
        Unitig {
            seq,
            first: start,
            last: cur,
            nk,
            sum,
            circular,
        }
    }

    /// Maximal non-branching paths, from the sorted k-mers (deterministic). `None` = cancelled.
    fn unitigs(&self, cancel: &AtomicBool) -> Option<Vec<Unitig>> {
        let mut visited = vec![false; self.keys.len()];
        let mut out = Vec::new();
        // Pass 0: paths with a start; pass 1: what is left are pure cycles.
        for pass in 0..2 {
            for (i, &key) in self.keys.iter().enumerate() {
                if i % CHECK_EVERY == 0 && cancelled(cancel) {
                    return None;
                }
                if !self.alive[i] || visited[i] {
                    continue;
                }
                if pass == 0 {
                    if let Some(x) = [key, rc(key)].into_iter().find(|&x| self.is_start(x)) {
                        out.push(self.walk(x, &mut visited));
                    }
                } else {
                    out.push(self.walk(key, &mut visited));
                }
            }
        }
        Some(out)
    }
}

/// Finds the tips and bubbles to delete. An oriented unitig is `2 * id + strand`.
struct Cleaner<'a> {
    graph: &'a Graph,
    unitigs: &'a [Unitig],
    starts: HashMap<u64, usize>,
}

impl<'a> Cleaner<'a> {
    fn new(graph: &'a Graph, unitigs: &'a [Unitig]) -> Self {
        let mut starts = HashMap::new();
        for (id, u) in unitigs.iter().enumerate().filter(|(_, u)| !u.circular) {
            starts.insert(u.first, 2 * id);
            starts.insert(rc(u.last), 2 * id + 1);
        }
        Self {
            graph,
            unitigs,
            starts,
        }
    }

    fn succ(&self, o: usize) -> Vec<usize> {
        let u = &self.unitigs[o / 2];
        let end = if o.is_multiple_of(2) {
            u.last
        } else {
            rc(u.first)
        };
        let mut out: Vec<usize> = self
            .graph
            .successors(end)
            .filter_map(|y| self.starts.get(&y).copied())
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    fn weak(&self) -> BTreeSet<usize> {
        let short = |id: usize, max: usize| {
            let u = &self.unitigs[id];
            !u.circular && u.nk <= max
        };
        let mut remove = BTreeSet::new();
        // Tips: a short branch with a free end that a better-covered sibling outcompetes.
        for id in (0..self.unitigs.len()).filter(|&id| short(id, 2 * K - 1)) {
            for o in [2 * id, 2 * id + 1] {
                let preds = self.succ(o ^ 1);
                if !self.succ(o).is_empty() || preds.is_empty() {
                    continue;
                }
                let beaten = preds.iter().any(|&p| {
                    self.succ(p ^ 1).iter().any(|&s| {
                        s / 2 != id && self.unitigs[s / 2].coverage() > self.unitigs[id].coverage()
                    })
                });
                if beaten {
                    remove.insert(id);
                }
            }
        }
        // Bubbles: short unitigs with the same neighbours on both sides; the deepest survives.
        let mut groups: BTreeMap<(Vec<usize>, Vec<usize>), BTreeSet<usize>> = BTreeMap::new();
        for id in (0..self.unitigs.len()).filter(|&id| short(id, 2 * K)) {
            for o in [2 * id, 2 * id + 1] {
                let (after, before) = (self.succ(o), self.succ(o ^ 1));
                if !after.is_empty() && !before.is_empty() {
                    groups.entry((after, before)).or_default().insert(id);
                }
            }
        }
        for ids in groups.values().filter(|g| g.len() > 1) {
            let best = ids
                .iter()
                .copied()
                .max_by(|&a, &b| {
                    let (ca, cb) = (self.unitigs[a].coverage(), self.unitigs[b].coverage());
                    ca.total_cmp(&cb).then(b.cmp(&a))
                })
                .unwrap_or(0);
            remove.extend(ids.iter().copied().filter(|&id| id != best));
        }
        remove
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
        fn dna(&mut self, n: usize) -> Vec<u8> {
            (0..n).map(|_| b"ACGT"[self.below(4)]).collect()
        }
    }

    /// Reads of `len` bases from random positions (both strands), with substitution errors.
    fn random_reads(
        genome: &[u8],
        circular: bool,
        len: usize,
        depth: usize,
        error: f64,
        rng: &mut Rng,
    ) -> Vec<Vec<u8>> {
        let n = genome.len();
        let count = n * depth / len;
        (0..count)
            .map(|_| {
                let start = if circular {
                    rng.below(n)
                } else {
                    rng.below(n - len + 1)
                };
                let mut read: Vec<u8> = (0..len).map(|i| genome[(start + i) % n]).collect();
                for b in read.iter_mut() {
                    if (rng.next() % 1_000_000) as f64 / 1e6 < error {
                        *b = b"ACGT"
                            [(b"ACGT".iter().position(|x| x == b).unwrap() + 1 + rng.below(3)) % 4];
                    }
                }
                if rng.below(2) == 1 {
                    revcomp(&read)
                } else {
                    read
                }
            })
            .collect()
    }

    /// Error-free reads every `step` bases, all on the forward strand (or all reversed).
    fn tiled_reads(genome: &[u8], len: usize, step: usize, reverse: bool) -> Vec<Vec<u8>> {
        (0..=genome.len() - len)
            .step_by(step)
            .map(|s| {
                let r = genome[s..s + len].to_vec();
                if reverse { revcomp(&r) } else { r }
            })
            .collect()
    }

    fn assemble(reads: &[Vec<u8>]) -> AssemblyReport {
        let mut counter = KmerCounter::default();
        for r in reads {
            counter.add(r).unwrap();
        }
        counter.assemble(&AtomicBool::new(false)).unwrap().unwrap()
    }

    fn text(b: &[u8]) -> &str {
        std::str::from_utf8(b).unwrap()
    }

    fn same_circle(a: &str, b: &[u8]) -> bool {
        let doubled = format!("{a}{a}");
        a.len() == b.len() && (doubled.contains(text(b)) || doubled.contains(text(&revcomp(b))))
    }

    #[test]
    fn error_free_reads_rebuild_the_sequence() {
        let genome = Rng(1).dna(3000);
        let r = assemble(&tiled_reads(&genome, 100, 3, false));
        assert_eq!(r.contig_count, 1);
        let c = &r.contigs[0];
        assert!(!c.circular);
        let rev = revcomp(&genome);
        let (g, rg) = (text(&genome), text(&rev));
        assert!(g.contains(&c.sequence) || rg.contains(&c.sequence));
        // Only the few bases covered by too few reads at each end are lost.
        assert!(c.sequence.len() >= 3000 - 40, "{}", c.sequence.len());
    }

    #[test]
    fn both_strands_give_the_same_contig() {
        let genome = Rng(2).dna(3000);
        let f = assemble(&tiled_reads(&genome, 100, 3, false));
        let r = assemble(&tiled_reads(&genome, 100, 3, true));
        assert_eq!(f.contigs[0].sequence, r.contigs[0].sequence);
        // Mixed strands too.
        let mut mixed = tiled_reads(&genome, 100, 6, false);
        mixed.extend(tiled_reads(&genome, 100, 6, true));
        let m = assemble(&mixed);
        assert_eq!(m.contig_count, 1);
        assert!(m.contigs[0].sequence.len() >= 2950);
    }

    #[test]
    fn circular_plasmid_closes_without_repeated_bases() {
        let genome = Rng(3).dna(3000);
        let reads = random_reads(&genome, true, 100, 40, 0.0, &mut Rng(30));
        let r = assemble(&reads);
        assert_eq!(r.contig_count, 1);
        let c = &r.contigs[0];
        assert!(c.circular);
        assert_eq!(c.sequence.len(), 3000);
        assert!(same_circle(&c.sequence, &genome));
    }

    #[test]
    fn sequencing_errors_do_not_split_the_contig() {
        let genome = Rng(4).dna(4000);
        let reads = random_reads(&genome, true, 100, 50, 0.005, &mut Rng(40));
        let r = assemble(&reads);
        assert_eq!(r.contig_count, 1, "min_count {}", r.min_count);
        assert!(r.contigs[0].circular);
        assert!(same_circle(&r.contigs[0].sequence, &genome));
    }

    #[test]
    fn a_snp_bubble_keeps_the_deeper_branch() {
        let a = Rng(5).dna(3000);
        let mut b = a.clone();
        b[1500] = if a[1500] == b'A' { b'C' } else { b'A' };
        let mut reads = random_reads(&a, true, 100, 40, 0.0, &mut Rng(50));
        reads.extend(random_reads(&b, true, 100, 12, 0.0, &mut Rng(51)));
        let r = assemble(&reads);
        assert_eq!(r.contig_count, 1);
        assert!(same_circle(&r.contigs[0].sequence, &a));
        assert!(!same_circle(&r.contigs[0].sequence, &b));
    }

    #[test]
    fn a_long_repeat_splits_the_contig() {
        let mut rng = Rng(6);
        let (a, b, c, rep) = (rng.dna(1500), rng.dna(1500), rng.dna(1500), rng.dna(100));
        let genome = [a, rep.clone(), b, rep, c].concat();
        let r = assemble(&tiled_reads(&genome, 100, 3, false));
        assert!(r.contig_count >= 3, "{}", r.contig_count);
        assert!(r.contigs.iter().all(|c| c.sequence.len() < 1700));
    }

    #[test]
    fn n_breaks_the_kmer_window() {
        let seq = Rng(7).dna(80);
        let mut clean = KmerCounter::default();
        clean.add(&seq).unwrap();
        assert_eq!(clean.counts.len(), 80 - K + 1);
        let mut with_n = seq.clone();
        with_n[40] = b'N';
        let mut counter = KmerCounter::default();
        counter.add(&with_n).unwrap();
        // 40 bases before the N and 39 after it.
        assert_eq!(counter.counts.len(), (40 - K + 1) + (39 - K + 1));
        let mut short = KmerCounter::default();
        short
            .add(&[&seq[..20], b"N", &seq[21..40]].concat())
            .unwrap();
        assert!(short.counts.is_empty());
    }

    #[test]
    fn valley_finds_the_first_minimum() {
        assert_eq!(valley(&[0, 900, 300, 80, 20, 40, 200, 500, 300]), 4);
        // Flat or empty histograms stop at the floor of 2.
        assert_eq!(valley(&[0; 8]), 2);
        // Never walks past the end.
        assert_eq!(valley(&[0, 9, 8, 7, 6, 5]), 5);
    }

    #[test]
    fn n50_of_known_lengths() {
        assert_eq!(n50(&[]), 0);
        assert_eq!(n50(&[100]), 100);
        assert_eq!(n50(&[80, 70, 50, 40, 30, 20, 10]), 70);
        assert_eq!(n50(&[10, 10, 10, 10]), 10);
    }

    #[test]
    fn result_does_not_depend_on_read_order() {
        let genome = Rng(8).dna(3000);
        let mut reads = random_reads(&genome, true, 100, 40, 0.003, &mut Rng(80));
        let first = assemble(&reads);
        let mut rng = Rng(81);
        for i in (1..reads.len()).rev() {
            reads.swap(i, rng.below(i + 1));
        }
        let second = assemble(&reads);
        assert_eq!(first.min_count, second.min_count);
        assert_eq!(first.contig_count, second.contig_count);
        for (x, y) in first.contigs.iter().zip(&second.contigs) {
            assert_eq!(
                (&x.sequence, x.depth, x.circular),
                (&y.sequence, y.depth, y.circular)
            );
        }
    }

    #[test]
    fn too_many_kmers_is_an_error() {
        let genome = Rng(9).dna(3000);
        let mut counter = KmerCounter {
            max: 500,
            ..Default::default()
        };
        let err = tiled_reads(&genome, 100, 3, false)
            .iter()
            .find_map(|r| counter.add(r).err());
        assert!(err.is_some());
        // Singletons alone are pruned instead of failing.
        let mut counter = KmerCounter {
            max: 500,
            ..Default::default()
        };
        counter.add(&Rng(10).dna(450)).unwrap();
        counter.add(&Rng(11).dna(450)).unwrap();
        assert!(counter.counts.len() <= 500);
    }

    #[test]
    fn assembly_stops_when_cancelled() {
        let genome = Rng(12).dna(3000);
        let mut counter = KmerCounter::default();
        for r in tiled_reads(&genome, 100, 3, false) {
            counter.add(&r).unwrap();
        }
        assert!(counter.assemble(&AtomicBool::new(true)).is_none());
    }
}
