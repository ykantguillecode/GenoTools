//! Pileup of mapped reads: depth, low-coverage regions and variant calling.
//!
//! shortcut: umbrales fijos, sin genotipo ni valor p; mejorar con un modelo de error si se buscan minoritarias
//! shortcut: no se marcan duplicados de PCR ni se corrige el solape de la pareja

use std::collections::HashMap;

use super::mapper::{Op, Placement, RefIndex};
use crate::analysis::sequencing::report::{LowRegion, ReadTech, Variant};

/// Depth needed to call a variant and to count a base as callable.
pub(super) const MIN_DEPTH: u32 = 10;
const MIN_ALT_READS: u32 = 4;
const MAX_INDEL_KEYS: usize = 2_000_000;
/// Variants kept in the report.
pub(super) const MAX_VARIANTS: usize = 5_000;
/// Left-shift limit of an indel, in bases.
const MAX_SHIFT: usize = 1_000;
/// Points of the coverage chart.
const MAX_POINTS: usize = 2_000;
/// Depth per strand needed to judge strand bias.
const MIN_STRAND_DEPTH: u32 = 5;
const HOMOPOLYMER_RUN: usize = 4;

/// Minimum base quality to vote.
pub(in crate::analysis::sequencing) fn min_quality(tech: ReadTech) -> u8 {
    match tech {
        ReadTech::Short => 20,
        ReadTech::Long => 7,
    }
}

/// Minimum allele frequency to call.
pub(in crate::analysis::sequencing) fn min_frequency(tech: ReadTech) -> f64 {
    match tech {
        ReadTech::Short => 0.10,
        // Measured on DRR155250 (8 % error, 1421 reads on 821 bp, depth ~770): against its own
        // polished consensus there were 165 calls at 10 %, 53 at 20 %, 19 at 30 %, 5 at 40 %
        // and 0 at 50 %, so nanopore noise reaches ~47 %.
        // shortcut: no separa minoritarias reales del ruido nanopore, solo ve las fijadas; mejorar con un modelo de error por contexto
        ReadTech::Long => 0.50,
    }
}

fn base_index(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum Indel {
    Deletion(u32),
    Insertion(Vec<u8>),
}

/// Votes per reference position, by strand (0 forward, 1 reverse) and base (ACGT).
pub(super) struct Pileup {
    votes: Vec<[[u32; 4]; 2]>,
    deleted: Vec<[u32; 2]>,
    /// Reads that cover the position but may belong elsewhere: no votes.
    ambiguous: Vec<u32>,
    /// Key: left-shifted position and indel. Value: reads per strand.
    indels: HashMap<(u32, Indel), [u32; 2]>,
}

pub(super) struct PileupSummary {
    pub mean_depth: f64,
    pub breadth: f64,
    pub callable: f64,
    pub bin: usize,
    pub depth_mean: Vec<f32>,
    pub depth_min: Vec<f32>,
    pub low: Vec<LowRegion>,
    /// Covered only by ambiguous reads or too few called bases (never `empty`).
    pub uncallable: Vec<LowRegion>,
    pub variants: Vec<Variant>,
    pub variants_truncated: bool,
}

impl Pileup {
    pub fn new(len: usize) -> Self {
        Self {
            votes: vec![[[0; 4]; 2]; len],
            deleted: vec![[0; 2]; len],
            ambiguous: vec![0; len],
            indels: HashMap::new(),
        }
    }

    /// `read` (upper case) and `quality` come already oriented as in the placement.
    pub fn add(
        &mut self,
        index: &RefIndex,
        p: &Placement,
        read: &[u8],
        quality: &[u8],
        tech: ReadTech,
    ) {
        let len = self.votes.len();
        let min_q = min_quality(tech);
        let strand = usize::from(p.reverse);
        let (mut r, mut q) = (p.ref_start, p.read_start);
        for op in &p.ops {
            match *op {
                Op::Aligned(n) => {
                    let n = n as usize;
                    for i in 0..n {
                        let pos = (r + i) % len;
                        let Some(b) = base_index(read[q + i]) else {
                            continue;
                        };
                        if p.ambiguous {
                            self.ambiguous[pos] += 1;
                        } else if quality[q + i] >= min_q {
                            self.votes[pos][strand][b] += 1;
                        }
                    }
                    r += n;
                    q += n;
                }
                Op::Insertion(n) => {
                    let n = n as usize;
                    let bases = &read[q..q + n];
                    if !p.ambiguous
                        && bases.iter().all(|&b| base_index(b).is_some())
                        && quality[q..q + n].iter().all(|&x| x >= min_q)
                    {
                        self.count_indel(index, r % len, Indel::Insertion(bases.to_vec()), strand);
                    }
                    q += n;
                }
                Op::Deletion(n) => {
                    for i in 0..n as usize {
                        let pos = (r + i) % len;
                        if p.ambiguous {
                            self.ambiguous[pos] += 1;
                        } else {
                            self.deleted[pos][strand] += 1;
                        }
                    }
                    if !p.ambiguous {
                        self.count_indel(index, r % len, Indel::Deletion(n), strand);
                    }
                    r += n as usize;
                }
            }
        }
    }

    /// Counts an indel after moving it as far left as the reference allows.
    fn count_indel(&mut self, index: &RefIndex, pos: usize, indel: Indel, strand: usize) {
        let len = self.votes.len();
        let (pos, indel) = shift_left(index, len, pos, indel);
        self.indels.entry((pos as u32, indel)).or_default()[strand] += 1;
        if self.indels.len() > MAX_INDEL_KEYS {
            self.prune(MAX_INDEL_KEYS);
        }
    }

    /// Drops the rarest indels until at most half of `cap` remain.
    fn prune(&mut self, cap: usize) {
        // shortcut: se pierden los indels vistos en pocas lecturas si hay millones de claves distintas, mejorar con un conteo aproximado
        let mut cut = 2;
        while self.indels.len() > cap / 2 {
            self.indels.retain(|_, c| c[0] + c[1] >= cut);
            cut += 1;
        }
    }

    /// Reads with a base or a deletion at `pos` (the depth used to call variants).
    fn called(&self, pos: usize) -> u32 {
        let v = &self.votes[pos];
        v[0].iter().sum::<u32>()
            + v[1].iter().sum::<u32>()
            + self.deleted[pos][0]
            + self.deleted[pos][1]
    }

    fn strand_depth(&self, pos: usize, strand: usize) -> u32 {
        self.votes[pos][strand].iter().sum::<u32>() + self.deleted[pos][strand]
    }

    pub fn finish(self, index: &RefIndex, tech: ReadTech) -> PileupSummary {
        let len = self.votes.len();
        let cover: Vec<u32> = (0..len)
            .map(|i| self.called(i) + self.ambiguous[i])
            .collect();
        let total: u64 = cover.iter().map(|&d| u64::from(d)).sum();
        let frac = |pred: &dyn Fn(u32) -> bool| {
            cover.iter().filter(|&&d| pred(d)).count() as f64 / len.max(1) as f64
        };

        let bin = len.div_ceil(MAX_POINTS).max(1);
        let (mut depth_mean, mut depth_min) = (Vec::new(), Vec::new());
        for chunk in cover.chunks(bin) {
            let sum: u64 = chunk.iter().map(|&d| u64::from(d)).sum();
            depth_mean.push((sum as f64 / chunk.len() as f64) as f32);
            depth_min.push(chunk.iter().copied().min().unwrap_or(0) as f32);
        }

        let mut low = Vec::new();
        let mut i = 0;
        while i < len {
            if cover[i] >= MIN_DEPTH {
                i += 1;
                continue;
            }
            let empty = cover[i] == 0;
            let start = i;
            while i < len && cover[i] < MIN_DEPTH && (cover[i] == 0) == empty {
                i += 1;
            }
            low.push(LowRegion {
                start,
                end: i,
                empty,
            });
        }

        // Depth from called bases only: ambiguous reads do not vote, so a stretch they
        // alone cover would otherwise come out as the reference.
        let mut uncallable = Vec::new();
        let mut i = 0;
        while i < len {
            if cover[i] < MIN_DEPTH || self.called(i) >= MIN_DEPTH {
                i += 1;
                continue;
            }
            let start = i;
            while i < len && cover[i] >= MIN_DEPTH && self.called(i) < MIN_DEPTH {
                i += 1;
            }
            uncallable.push(LowRegion {
                start,
                end: i,
                empty: false,
            });
        }

        let (mut variants, truncated) = self.call_variants(index, tech);
        variants.sort_by(|a, b| (a.pos, &a.reference, &a.alt).cmp(&(b.pos, &b.reference, &b.alt)));
        PileupSummary {
            mean_depth: total as f64 / len.max(1) as f64,
            breadth: frac(&|d| d >= 1),
            callable: frac(&|d| d >= MIN_DEPTH),
            bin,
            depth_mean,
            depth_min,
            low,
            uncallable,
            variants,
            variants_truncated: truncated,
        }
    }

    fn call_variants(&self, index: &RefIndex, tech: ReadTech) -> (Vec<Variant>, bool) {
        let len = self.votes.len();
        let min_freq = min_frequency(tech) - 1e-9;
        let make = |pos: usize, reference: String, alt: String, counts: [u32; 2], homopolymer| {
            let alt_reads = counts[0] + counts[1];
            // Indel reads may not be in `called` (different quality filter): never above 100 %.
            let depth = self.called(pos).max(alt_reads);
            let (sf, sr) = (self.strand_depth(pos, 0), self.strand_depth(pos, 1));
            (depth >= MIN_DEPTH
                && alt_reads >= MIN_ALT_READS
                && f64::from(alt_reads) / f64::from(depth) >= min_freq)
                .then(|| Variant {
                    pos,
                    reference,
                    alt,
                    depth,
                    forward: counts[0],
                    reverse: counts[1],
                    frequency: (f64::from(alt_reads) / f64::from(depth)) as f32,
                    strand_bias: sf >= MIN_STRAND_DEPTH
                        && sr >= MIN_STRAND_DEPTH
                        && (counts[0] == 0 || counts[1] == 0),
                    homopolymer,
                })
        };

        let mut variants = Vec::new();
        for (pos, votes) in self.votes.iter().enumerate().take(len) {
            let Some(r) = base_index(index.base(pos)) else {
                continue;
            };
            for a in (0..4).filter(|&a| a != r) {
                let counts = [votes[0][a], votes[1][a]];
                if counts[0] + counts[1] == 0 {
                    continue;
                }
                let alt = b"ACGT"[a] as char;
                let reference = b"ACGT"[r] as char;
                variants.extend(make(pos, reference.into(), alt.into(), counts, false));
            }
        }

        // Sorted keys: the result must not depend on the HashMap order.
        let mut keys: Vec<_> = self.indels.iter().collect();
        keys.sort_by(|a, b| a.0.cmp(b.0));
        for (&(pos, ref indel), &counts) in keys {
            let pos = pos as usize;
            let (reference, alt, base, size) = match indel {
                Indel::Deletion(n) => {
                    let s: String = (0..*n as usize)
                        .map(|i| index.base(pos + i) as char)
                        .collect();
                    (s, String::new(), index.base(pos), *n as usize)
                }
                Indel::Insertion(s) => (
                    String::new(),
                    String::from_utf8_lossy(s).into_owned(),
                    s[0],
                    s.len(),
                ),
            };
            let homopolymer = size == 1 && run_length(index, pos, base) >= HOMOPOLYMER_RUN;
            variants.extend(make(pos, reference, alt, counts, homopolymer));
        }

        let truncated = variants.len() > MAX_VARIANTS;
        if truncated {
            variants.sort_by(|a, b| {
                b.frequency
                    .total_cmp(&a.frequency)
                    .then(a.pos.cmp(&b.pos))
                    .then_with(|| (&a.reference, &a.alt).cmp(&(&b.reference, &b.alt)))
            });
            variants.truncate(MAX_VARIANTS);
        }
        (variants, truncated)
    }
}

/// Moves an indel to its leftmost equivalent position (at most `MAX_SHIFT` bases).
fn shift_left(index: &RefIndex, len: usize, mut pos: usize, mut indel: Indel) -> (usize, Indel) {
    for _ in 0..MAX_SHIFT.min(len) {
        if pos == 0 && !index.circular() {
            break;
        }
        let prev = (pos + len - 1) % len;
        let moved = match &mut indel {
            Indel::Deletion(n) => index.base(prev) == index.base(pos + *n as usize - 1),
            Indel::Insertion(s) => {
                let same = index.base(prev) == s[s.len() - 1];
                if same {
                    s.rotate_right(1);
                }
                same
            }
        };
        if !moved {
            break;
        }
        pos = prev;
    }
    (pos, indel)
}

/// Equal bases around `pos`, counting from `pos` forwards and from `pos - 1` backwards.
fn run_length(index: &RefIndex, pos: usize, base: u8) -> usize {
    let len = index.len();
    let circular = index.circular();
    let mut run = 0;
    let mut p = pos;
    while run < 2 * HOMOPOLYMER_RUN && (circular || p < len) && index.base(p) == base {
        run += 1;
        p += 1;
    }
    let mut p = pos;
    while run < 2 * HOMOPOLYMER_RUN && (circular || p > 0) && index.base(p + len - 1) == base {
        run += 1;
        p = (p + len - 1) % len;
    }
    run
}

#[cfg(test)]
mod tests {
    use super::*;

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

    fn place(ref_start: usize, ops: Vec<Op>, reverse: bool, ambiguous: bool) -> Placement {
        Placement {
            ref_start,
            read_start: 0,
            reverse,
            ambiguous,
            ops,
        }
    }

    /// Adds `count` copies of an exact-length read; `reverse_every` flags every other read as reverse.
    #[allow(clippy::too_many_arguments)]
    fn feed(
        pile: &mut Pileup,
        index: &RefIndex,
        read: &str,
        start: usize,
        count: usize,
        quality: u8,
        flags: (bool, bool),
        tech: ReadTech,
    ) {
        let n = read.len() as u32;
        let q = vec![quality; read.len()];
        for i in 0..count {
            let reverse = if flags.0 { i % 2 == 1 } else { false };
            let p = place(start, vec![Op::Aligned(n)], reverse, flags.1);
            pile.add(index, &p, read.as_bytes(), &q, tech);
        }
    }

    fn mutate(s: &str, at: usize) -> String {
        let mut b = s.as_bytes().to_vec();
        b[at] = if b[at] == b'A' { b'C' } else { b'A' };
        String::from_utf8(b).unwrap()
    }

    #[test]
    fn pileup_finds_a_planted_snv() {
        let r = Lcg(1).dna(1000);
        let index = RefIndex::new(&r, false).unwrap();
        let mut pile = Pileup::new(1000);
        let read = &r[450..550];
        feed(
            &mut pile,
            &index,
            &mutate(read, 50),
            450,
            20,
            40,
            (true, false),
            ReadTech::Short,
        );
        let s = pile.finish(&index, ReadTech::Short);
        assert_eq!(s.variants.len(), 1, "{:?}", s.variants);
        let v = &s.variants[0];
        assert_eq!(v.pos, 500);
        assert_eq!(v.reference, (r.as_bytes()[500] as char).to_string());
        assert_eq!(v.alt, mutate(&r[500..501], 0));
        assert_eq!((v.depth, v.forward, v.reverse), (20, 10, 10));
        assert!((v.frequency - 1.0).abs() < 1e-6);
        assert!(!v.strand_bias && !v.homopolymer);
        assert_eq!(s.low.len(), 2); // before and after the covered stretch
    }

    #[test]
    fn pileup_finds_planted_insertion_and_deletion_left_aligned() {
        let mut g = Lcg(2);
        let r = format!("{}ATTTTTG{}", g.dna(300), g.dna(200));
        // Run of T at 301..306; 300 is A and 306 is G.
        let index = RefIndex::new(&r, false).unwrap();
        let q = vec![40u8; 200];

        let mut pile = Pileup::new(r.len());
        let read = format!("{}{}", &r[250..305], &r[306..400]);
        let ops = vec![Op::Aligned(55), Op::Deletion(1), Op::Aligned(94)];
        for _ in 0..12 {
            pile.add(
                &index,
                &place(250, ops.clone(), false, false),
                read.as_bytes(),
                &q,
                ReadTech::Short,
            );
        }
        let s = pile.finish(&index, ReadTech::Short);
        assert_eq!(s.variants.len(), 1, "{:?}", s.variants);
        let v = &s.variants[0];
        assert_eq!(
            (v.pos, v.reference.as_str(), v.alt.as_str()),
            (301, "T", "")
        );
        assert!(v.homopolymer);

        let mut pile = Pileup::new(r.len());
        let read = format!("{}T{}", &r[250..306], &r[306..400]);
        let ops = vec![Op::Aligned(56), Op::Insertion(1), Op::Aligned(94)];
        for _ in 0..12 {
            pile.add(
                &index,
                &place(250, ops.clone(), false, false),
                read.as_bytes(),
                &q,
                ReadTech::Short,
            );
        }
        let s = pile.finish(&index, ReadTech::Short);
        assert_eq!(s.variants.len(), 1, "{:?}", s.variants);
        let v = &s.variants[0];
        assert_eq!(
            (v.pos, v.reference.as_str(), v.alt.as_str()),
            (301, "", "T")
        );
        assert!(v.homopolymer);
    }

    #[test]
    fn minor_variant_is_reported_but_not_in_the_consensus() {
        let r = Lcg(3).dna(600);
        let index = RefIndex::new(&r, false).unwrap();
        let read = &r[100..200];
        let mut pile = Pileup::new(600);
        feed(
            &mut pile,
            &index,
            read,
            100,
            16,
            40,
            (true, false),
            ReadTech::Short,
        );
        feed(
            &mut pile,
            &index,
            &mutate(read, 30),
            100,
            4,
            40,
            (true, false),
            ReadTech::Short,
        );
        let s = pile.finish(&index, ReadTech::Short);
        assert_eq!(s.variants.len(), 1);
        assert!((s.variants[0].frequency - 0.2).abs() < 1e-6);
        assert!(s.variants[0].frequency <= 0.5, "a mix, not a majority");

        // Three alternative reads are below MIN_ALT_READS.
        let mut pile = Pileup::new(600);
        feed(
            &mut pile,
            &index,
            read,
            100,
            17,
            40,
            (true, false),
            ReadTech::Short,
        );
        feed(
            &mut pile,
            &index,
            &mutate(read, 30),
            100,
            3,
            40,
            (true, false),
            ReadTech::Short,
        );
        assert!(pile.finish(&index, ReadTech::Short).variants.is_empty());
    }

    #[test]
    fn low_quality_bases_do_not_vote() {
        let r = Lcg(4).dna(600);
        let index = RefIndex::new(&r, false).unwrap();
        let read = mutate(&r[100..200], 30);
        let mut pile = Pileup::new(600);
        feed(
            &mut pile,
            &index,
            &read,
            100,
            20,
            10,
            (true, false),
            ReadTech::Short,
        );
        let s = pile.finish(&index, ReadTech::Short);
        assert!(s.variants.is_empty());
        assert_eq!(
            s.low,
            vec![LowRegion {
                start: 0,
                end: 600,
                empty: true
            }]
        );

        // Q10 passes in long reads (minimum Q7).
        let mut pile = Pileup::new(600);
        feed(
            &mut pile,
            &index,
            &read,
            100,
            20,
            10,
            (true, false),
            ReadTech::Long,
        );
        assert_eq!(pile.finish(&index, ReadTech::Long).variants.len(), 1);
    }

    #[test]
    fn one_strand_variant_is_flagged() {
        let r = Lcg(5).dna(600);
        let index = RefIndex::new(&r, false).unwrap();
        let read = &r[100..200];
        let mut pile = Pileup::new(600);
        feed(
            &mut pile,
            &index,
            &mutate(read, 30),
            100,
            10,
            40,
            (false, false),
            ReadTech::Short,
        );
        feed(
            &mut pile,
            &index,
            read,
            100,
            5,
            40,
            (false, false),
            ReadTech::Short,
        );
        // Five reads on the reverse strand without the variant.
        let q = vec![40u8; 100];
        for _ in 0..5 {
            let p = place(100, vec![Op::Aligned(100)], true, false);
            pile.add(&index, &p, read.as_bytes(), &q, ReadTech::Short);
        }
        let s = pile.finish(&index, ReadTech::Short);
        assert_eq!(s.variants.len(), 1);
        let v = &s.variants[0];
        assert_eq!((v.forward, v.reverse), (10, 0));
        assert!(v.strand_bias);
    }

    #[test]
    fn uncovered_region_is_an_empty_gap() {
        let r = Lcg(6).dna(400);
        let index = RefIndex::new(&r, false).unwrap();
        let mut pile = Pileup::new(400);
        feed(
            &mut pile,
            &index,
            &r[..100],
            0,
            12,
            40,
            (true, false),
            ReadTech::Short,
        );
        feed(
            &mut pile,
            &index,
            &r[300..],
            300,
            12,
            40,
            (true, false),
            ReadTech::Short,
        );
        // A shallow stretch (depth 5) next to the gap is not empty.
        feed(
            &mut pile,
            &index,
            &r[100..120],
            100,
            5,
            40,
            (true, false),
            ReadTech::Short,
        );
        let s = pile.finish(&index, ReadTech::Short);
        assert_eq!(
            s.low,
            vec![
                LowRegion {
                    start: 100,
                    end: 120,
                    empty: false
                },
                LowRegion {
                    start: 120,
                    end: 300,
                    empty: true
                },
            ]
        );
        assert!((s.mean_depth - (1200.0 + 1200.0 + 100.0) / 400.0).abs() < 1e-9);
        assert!((s.breadth - 0.55).abs() < 1e-9);
    }

    #[test]
    fn repeat_is_covered_but_calls_no_variants() {
        let r = Lcg(7).dna(500);
        let index = RefIndex::new(&r, false).unwrap();
        let mut pile = Pileup::new(500);
        feed(
            &mut pile,
            &index,
            &mutate(&r[100..200], 30),
            100,
            20,
            40,
            (true, true),
            ReadTech::Short,
        );
        let s = pile.finish(&index, ReadTech::Short);
        assert!(s.variants.is_empty());
        assert!((s.callable - 0.2).abs() < 1e-9);
        assert!((s.mean_depth - 4.0).abs() < 1e-9);
    }

    #[test]
    fn coverage_bins_keep_a_one_base_gap() {
        let r = Lcg(8).dna(4500);
        let index = RefIndex::new(&r, false).unwrap();
        let mut pile = Pileup::new(4500);
        feed(
            &mut pile,
            &index,
            &r[..2250],
            0,
            12,
            40,
            (true, false),
            ReadTech::Short,
        );
        feed(
            &mut pile,
            &index,
            &r[2251..],
            2251,
            12,
            40,
            (true, false),
            ReadTech::Short,
        );
        let s = pile.finish(&index, ReadTech::Short);
        assert_eq!(s.bin, 3);
        assert_eq!(s.depth_mean.len(), 1500);
        assert_eq!(s.depth_min[750], 0.0);
        assert!((s.depth_mean[750] - 8.0).abs() < 1e-6);
        assert_eq!(s.depth_min[0], 12.0);
        assert_eq!(
            s.low,
            vec![LowRegion {
                start: 2250,
                end: 2251,
                empty: true
            }]
        );
    }

    #[test]
    fn pileup_wraps_on_a_circular_reference() {
        let r = Lcg(9).dna(500);
        let index = RefIndex::new(&r, true).unwrap();
        let mut pile = Pileup::new(500);
        let read = format!("{}{}", &r[450..], &r[..50]);
        // Position 10 of the reference is base 60 of the read.
        feed(
            &mut pile,
            &index,
            &mutate(&read, 60),
            450,
            20,
            40,
            (true, false),
            ReadTech::Short,
        );
        let s = pile.finish(&index, ReadTech::Short);
        assert_eq!(s.variants.len(), 1);
        assert_eq!(s.variants[0].pos, 10);
        assert_eq!(
            s.low,
            vec![LowRegion {
                start: 50,
                end: 450,
                empty: true
            }]
        );
    }

    #[test]
    fn ambiguous_only_region_is_masked() {
        let r = Lcg(5).dna(1000);
        let index = RefIndex::new(&r, false).unwrap();
        let mut pile = Pileup::new(1000);
        feed(
            &mut pile,
            &index,
            &r[0..100],
            0,
            20,
            40,
            (true, false),
            ReadTech::Short,
        );
        feed(
            &mut pile,
            &index,
            &r[100..200],
            100,
            20,
            40,
            (true, true),
            ReadTech::Short,
        );
        feed(
            &mut pile,
            &index,
            &r[200..300],
            200,
            20,
            40,
            (true, false),
            ReadTech::Short,
        );
        let s = pile.finish(&index, ReadTech::Short);
        let region = LowRegion {
            start: 100,
            end: 200,
            empty: false,
        };
        assert_eq!(s.uncallable, vec![region.clone()]);
        assert!(
            s.low
                .iter()
                .all(|l| l.end <= 100 || l.start >= 200 || l.start >= 300)
        );
    }

    #[test]
    fn fixed_deletion_on_one_strand_is_flagged() {
        let r = Lcg(6).dna(1000);
        let index = RefIndex::new(&r, false).unwrap();
        let mut pile = Pileup::new(1000);
        // 20 forward reads carry the deletion; 20 reverse reads cover it with no deletion.
        for rev in [false, true] {
            for _ in 0..20 {
                let ops = if rev {
                    vec![Op::Aligned(100)]
                } else {
                    vec![Op::Aligned(49), Op::Deletion(1), Op::Aligned(50)]
                };
                let n = if rev { 100 } else { 99 };
                let p = place(450, ops, rev, false);
                pile.add(
                    &index,
                    &p,
                    &r.as_bytes()[450..450 + n],
                    &vec![40; n],
                    ReadTech::Short,
                );
            }
        }
        let s = pile.finish(&index, ReadTech::Short);
        let d = s
            .variants
            .iter()
            .find(|v| v.alt.is_empty())
            .expect("deletion called");
        assert!(d.strand_bias, "{d:?}");
    }

    #[test]
    fn indel_frequency_never_exceeds_one() {
        let r = Lcg(7).dna(1000);
        let index = RefIndex::new(&r, false).unwrap();
        let mut pile = Pileup::new(1000);
        // The insertion reads' flanking bases are low quality, so `called` misses them.
        for _ in 0..20 {
            let mut read = r[450..500].to_string();
            read.push_str("GG");
            read.push_str(&r[500..550]);
            let mut q = vec![40u8; read.len()];
            q[49] = 0;
            q[52] = 0;
            let p = place(
                450,
                vec![Op::Aligned(50), Op::Insertion(2), Op::Aligned(50)],
                false,
                false,
            );
            pile.add(&index, &p, read.as_bytes(), &q, ReadTech::Short);
        }
        let s = pile.finish(&index, ReadTech::Short);
        assert!(!s.variants.is_empty());
        assert!(
            s.variants
                .iter()
                .all(|v| v.frequency <= 1.0 && v.forward + v.reverse <= v.depth)
        );
    }

    #[test]
    fn indel_table_is_pruned() {
        let mut pile = Pileup::new(100);
        for i in 0..40u32 {
            pile.indels.insert((i, Indel::Deletion(2)), [1, 0]);
        }
        pile.indels.insert((50, Indel::Deletion(3)), [3, 2]);
        pile.indels
            .insert((51, Indel::Insertion(b"AC".to_vec())), [0, 4]);
        pile.prune(10);
        assert_eq!(pile.indels.len(), 2);
        assert!(pile.indels.contains_key(&(50, Indel::Deletion(3))));

        // Equal counts force a higher cut.
        let mut pile = Pileup::new(100);
        for i in 0..20u32 {
            pile.indels.insert((i, Indel::Deletion(1)), [2, 1]);
        }
        pile.indels.insert((60, Indel::Deletion(1)), [9, 9]);
        pile.prune(10);
        assert_eq!(pile.indels.len(), 1);
    }
}
