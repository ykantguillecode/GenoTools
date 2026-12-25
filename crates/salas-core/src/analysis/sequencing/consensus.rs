//! Consenso de amplicones FASTQ: alinea una muestra de lecturas contra una semilla y pule.

use std::cmp::Reverse;
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

use crate::analysis::alignment::{self, Alignment};
use crate::analysis::iupac::{self, reverse_complement};
use crate::analysis::sequencing::CONFIG;
use crate::analysis::sequencing::kit;
use crate::analysis::sequencing::report::ConsensusSequence;

const SAMPLE_READS: usize = 300;
pub(super) const MAX_READ_LEN: usize = 3000;
const CELLS_PER_PASS: usize = 100_000_000;
const MIN_IDENTITY: f32 = 70.0;
const MIN_SPAN: f32 = 0.3;
const MAX_ROUNDS: usize = 4;
const STRAND_TRIM: f32 = 0.2;
const SEED_K: usize = 11;
/// Techo para las matrices de DP (12 bytes por celda) de los alineamientos en paralelo.
const DP_MEMORY: usize = 256 << 20;
const MAX_WORKERS: usize = 4;
/// Orden A,C,G,T a propósito (índice en los conteos del pileup); no es el T,C,A,G de `translate::base_code`.
const BASES: [u8; 4] = *b"ACGT";

/// Muestra de depósito (reservoir) determinista, para que la memoria no crezca con el archivo.
#[derive(Default)]
pub(super) struct ReadSample {
    reads: Vec<(String, Vec<u8>)>,
    seen: u64,
    state: u64,
}

impl ReadSample {
    pub(super) fn offer(&mut self, sequence: &str, quality: &[u8]) {
        if sequence.is_empty() || sequence.len() > MAX_READ_LEN {
            return;
        }
        self.seen += 1;
        let read = || (sequence.to_ascii_uppercase(), quality.to_vec());
        if self.reads.len() < SAMPLE_READS {
            self.reads.push(read());
            return;
        }
        if self.state == 0 {
            self.state = 0x2545_F491_4F6C_DD1D;
        }
        self.state ^= self.state << 13;
        self.state ^= self.state >> 7;
        self.state ^= self.state << 17;
        let slot = (self.state % self.seen) as usize;
        if slot < SAMPLE_READS {
            self.reads[slot] = read();
        }
    }
}

struct Read {
    sequence: String,
    quality: Vec<u8>,
    /// 0 = como la semilla, 1 = complementaria inversa.
    strand: usize,
}

#[derive(Clone, Default)]
struct Column {
    /// A, C, G, T, deleción.
    counts: [u32; 5],
    /// Sumas de probabilidad de error por base (la Q del consenso promedia errores, no Q).
    qual: [f32; 4],
    depth: u32,
    strand_depth: [u32; 2],
    /// Por desplazamiento tras la columna: (recuentos, sumas de probabilidad de error).
    ins: Vec<([u32; 4], [f32; 4])>,
}

struct Pile {
    cols: Vec<Column>,
    used: usize,
    strand_used: [usize; 2],
}

#[derive(Default)]
struct Called {
    sequence: String,
    quality: Vec<f32>,
    confidence: Vec<f32>,
    coverage: Vec<u64>,
    ambiguities: Vec<char>,
    strands: Vec<[u32; 2]>,
}

impl Called {
    fn push(
        &mut self,
        base: u8,
        quality: f32,
        confidence: f32,
        coverage: u32,
        ambiguity: char,
        strands: [u32; 2],
    ) {
        self.sequence.push(char::from(base));
        self.quality.push(quality);
        self.confidence.push(confidence);
        self.coverage.push(u64::from(coverage));
        self.ambiguities.push(ambiguity);
        self.strands.push(strands);
    }
}

/// `None` si se cancela; `Err` explica por qué no hay consenso.
pub(super) fn aligned_consensus(
    sample: ReadSample,
    cancel: &AtomicBool,
) -> Option<Result<ConsensusSequence, String>> {
    let longest = sample.reads.iter().map(|(s, _)| s.len()).max().unwrap_or(0);
    let cores = std::thread::available_parallelism().map_or(1, |n| n.get());
    let workers = (DP_MEMORY / (12 * longest * longest).max(1))
        .clamp(1, MAX_WORKERS)
        .min(cores);
    consensus_with(sample, cancel, workers)
}

/// `f(0..n)` en `workers` hilos, con los resultados en orden; `None` si algún `f` la devuelve.
fn parallel_map<T: Send>(
    n: usize,
    workers: usize,
    f: impl Fn(usize) -> Option<T> + Sync,
) -> Option<Vec<T>> {
    let next = AtomicUsize::new(0);
    let done = Mutex::new(Vec::with_capacity(n));
    let work = || {
        loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            if i >= n {
                break;
            }
            let Some(value) = f(i) else { break };
            if let Ok(mut done) = done.lock() {
                done.push((i, value));
            }
        }
    };
    std::thread::scope(|scope| {
        for _ in 1..workers {
            scope.spawn(work);
        }
        work();
    });
    let mut done = done.into_inner().ok()?;
    done.sort_unstable_by_key(|&(i, _)| i);
    (done.len() == n).then(|| done.into_iter().map(|(_, value)| value).collect())
}

fn consensus_with(
    sample: ReadSample,
    cancel: &AtomicBool,
    workers: usize,
) -> Option<Result<ConsensusSequence, String>> {
    let mut reads = sample.reads;
    if reads.is_empty() {
        return Some(Err(trf!(
            "no read is {} bp or shorter; the aligned consensus is meant for amplicons.",
            "ninguna lectura mide {} pb o menos; el consenso alineado está pensado para amplicones.",
            MAX_READ_LEN
        )));
    }

    // Presupuesto de celdas: las lecturas largas entran en menor número.
    let median = median_length(&reads);
    let keep = (CELLS_PER_PASS / (median * median)).clamp(1, reads.len());
    reads.truncate(keep);
    let sampled = reads.len();

    let seed = reads[seed_index(&reads)].0.clone();
    let orientations = parallel_map(sampled, workers, |i| {
        let (sequence, _) = &reads[i];
        let reverse = reverse_complement(sequence, false);
        let forward = alignment::align_pairwise_cancellable(sequence, &seed, &CONFIG, cancel)?;
        let backward = alignment::align_pairwise_cancellable(&reverse, &seed, &CONFIG, cancel)?;
        Some(if backward.score > forward.score {
            (Some(reverse), backward)
        } else {
            (None, forward)
        })
    })?;
    // El alineamiento ganador ya es el de la primera pasada (la plantilla es la semilla).
    let mut first = Vec::with_capacity(sampled);
    let oriented: Vec<Read> = reads
        .into_iter()
        .zip(orientations)
        .map(|((sequence, mut quality), (reverse, alignment))| {
            first.push(alignment);
            match reverse {
                Some(sequence) => {
                    quality.reverse();
                    Read {
                        sequence,
                        quality,
                        strand: 1,
                    }
                }
                None => Read {
                    sequence,
                    quality,
                    strand: 0,
                },
            }
        })
        .collect();

    let mut template = seed;
    let mut rounds = 0;
    let mut pile = accumulate(template.len(), &oriented, first.iter().map(Some));
    drop(first);
    let (pile, called) = loop {
        let called = call(&pile);
        if called.sequence == template || rounds == MAX_ROUNDS {
            break (pile, called);
        }
        template = called.sequence;
        rounds += 1;
        pile = pileup(&template, &oriented, workers, cancel)?;
    };

    let used = pile.used;
    if used * 2 < sampled {
        return Some(Err(trf!(
            "only {} of {} sampled reads ({:.0}%) align to a common sequence (needs 50%). The reads may come from several loci or a shotgun library.",
            "solo {} de {} lecturas muestreadas ({:.0}%) se alinean con una secuencia común (hace falta el 50%). Las lecturas pueden venir de varios loci o de una librería shotgun.",
            used,
            sampled,
            used as f32 * 100.0 / sampled as f32
        )));
    }

    // Los extremos que solo cubre una hebra son adaptadores; los códigos de barras simétricos los detecta `kit`.
    let maxs = [0, 1].map(|k| called.strands.iter().map(|s| s[k]).max().unwrap_or(0));
    let total = maxs[0] + maxs[1];
    let covered = |s: &[u32; 2]| {
        (0..2).all(|k| maxs[k] * 10 < total || s[k] as f32 >= STRAND_TRIM * maxs[k] as f32)
    };
    let span = match (
        called.strands.iter().position(covered),
        called.strands.iter().rposition(covered),
    ) {
        (Some(first), Some(last)) => first..last + 1,
        _ => 0..called.strands.len(),
    };

    let mut sequence = called.sequence[span.clone()].to_string();
    let mut quality = called.quality[span.clone()].to_vec();
    let mut confidence = called.confidence[span.clone()].to_vec();
    let mut coverage = called.coverage[span.clone()].to_vec();
    let mut ambiguities = called.ambiguities[span].to_vec();

    // Orientación de la mayoría, para que el resultado no dependa de la semilla.
    if pile.strand_used[1] > pile.strand_used[0] {
        sequence = reverse_complement(&sequence, false);
        quality.reverse();
        confidence.reverse();
        coverage.reverse();
        let codes: String = ambiguities.iter().collect();
        ambiguities = reverse_complement(&codes, false).chars().collect();
    }

    Some(Ok(ConsensusSequence {
        kit_trim: kit::find(&sequence),
        kit_removed: false,
        length: sequence.len(),
        sequence,
        quality,
        confidence,
        coverage,
        ambiguities,
        reads_used: used,
        reads_sampled: sampled,
    }))
}

fn median_length(reads: &[(String, Vec<u8>)]) -> usize {
    let mut lengths: Vec<usize> = reads.iter().map(|(sequence, _)| sequence.len()).collect();
    lengths.sort_unstable();
    lengths[lengths.len() / 2]
}

/// Lectura que comparte más k-meros canónicos con las demás.
fn seed_index(reads: &[(String, Vec<u8>)]) -> usize {
    let kmers: Vec<Vec<u32>> = reads
        .iter()
        .map(|(sequence, _)| {
            let codes: Vec<u32> = sequence
                .bytes()
                .map(|b| BASES.iter().position(|&x| x == b).unwrap_or(0) as u32)
                .collect();
            let mut kmers: Vec<u32> = codes
                .windows(SEED_K)
                .map(|window| {
                    let forward = window.iter().fold(0, |kmer, &code| kmer << 2 | code);
                    let reverse = window
                        .iter()
                        .rev()
                        .fold(0, |kmer, &code| kmer << 2 | (3 - code));
                    forward.min(reverse)
                })
                .collect();
            kmers.sort_unstable();
            kmers.dedup();
            kmers
        })
        .collect();

    let shared = |a: &[u32], b: &[u32]| {
        let (mut i, mut j, mut count) = (0, 0, 0u64);
        while i < a.len() && j < b.len() {
            match a[i].cmp(&b[j]) {
                std::cmp::Ordering::Less => i += 1,
                std::cmp::Ordering::Greater => j += 1,
                std::cmp::Ordering::Equal => {
                    count += 1;
                    i += 1;
                    j += 1;
                }
            }
        }
        count
    };

    // Solo longitudes cercanas a la mediana: un concatémero (amplicón + su complementaria inversa) ganaría.
    let median = median_length(reads);
    (0..reads.len())
        .filter(|&i| reads[i].0.len().abs_diff(median) * 100 <= median * 15)
        .max_by_key(|&i| {
            let score: u64 = (0..reads.len())
                .filter(|&other| other != i)
                .map(|other| shared(&kmers[i], &kmers[other]))
                .sum();
            (score, Reverse(i))
        })
        .unwrap_or(0)
}

/// Lleva cada hueco al final de su homopolímero para que todas las lecturas voten en la misma columna.
fn shift_gaps_right(q: &mut [u8], t: &mut [u8]) {
    fn pass(a: &mut [u8], b: &[u8]) -> bool {
        let mut moved = false;
        for i in 0..a.len().saturating_sub(1) {
            if a[i] == b'-'
                && a[i + 1] != b'-'
                && b[i + 1] != b'-'
                && a[i + 1] == b[i]
                && b[i] == b[i + 1]
            {
                a.swap(i, i + 1);
                moved = true;
            }
        }
        moved
    }
    while pass(q, t) | pass(t, q) {}
}

/// Alinea en paralelo y acumula después en serie, así que el resultado no depende de `workers`.
fn pileup(template: &str, reads: &[Read], workers: usize, cancel: &AtomicBool) -> Option<Pile> {
    let alignments = parallel_map(reads.len(), workers, |i| {
        let sequence = &reads[i].sequence;
        // Salvaguarda: lecturas y plantilla rondan como mucho las 3000 pb.
        if sequence.len().saturating_mul(template.len()) > alignment::MAX_DP_CELLS {
            return Some(None);
        }
        alignment::align_pairwise_cancellable(sequence, template, &CONFIG, cancel).map(Some)
    })?;
    Some(accumulate(
        template.len(),
        reads,
        alignments.iter().map(Option::as_ref),
    ))
}

fn accumulate<'a>(
    len: usize,
    reads: &[Read],
    alignments: impl IntoIterator<Item = Option<&'a Alignment>>,
) -> Pile {
    let mut pile = Pile {
        cols: vec![Column::default(); len],
        used: 0,
        strand_used: [0; 2],
    };
    for (read, a) in reads.iter().zip(alignments) {
        let Some(a) = a else { continue };
        if a.score <= 0
            || a.identity < MIN_IDENTITY
            || ((a.target_end - a.target_start) as f32) < MIN_SPAN * len as f32
        {
            continue;
        }
        pile.used += 1;
        pile.strand_used[read.strand] += 1;

        let mut query = a.query_aligned.clone().into_bytes();
        let mut target = a.target_aligned.clone().into_bytes();
        shift_gaps_right(&mut query, &mut target);

        let (mut qi, mut tj, mut offset) = (a.query_start, a.target_start, 0);
        for (&q, &t) in query.iter().zip(&target) {
            let base = BASES.iter().position(|&x| x == q);
            let err =
                super::quality::phred_to_error_prob(read.quality.get(qi).copied().unwrap_or(0))
                    as f32;
            if t == b'-' {
                if let (true, Some(base)) = (tj > 0, base) {
                    let ins = &mut pile.cols[tj - 1].ins;
                    if ins.len() <= offset {
                        ins.resize(offset + 1, Default::default());
                    }
                    ins[offset].0[base] += 1;
                    ins[offset].1[base] += err;
                }
                // Avanza aunque no se cuente, o las calidades se desplazarían.
                offset += 1;
                qi += 1;
                continue;
            }
            offset = 0;
            let column = &mut pile.cols[tj];
            column.depth += 1;
            column.strand_depth[read.strand] += 1;
            if q == b'-' {
                column.counts[4] += 1;
            } else {
                if let Some(base) = base {
                    column.counts[base] += 1;
                    column.qual[base] += err;
                }
                qi += 1;
            }
            tj += 1;
        }
    }
    pile
}

/// Índice del mayor recuento; en empate gana el menor (una base antes que la deleción).
fn argmax(counts: &[u32]) -> usize {
    (0..counts.len())
        .max_by_key(|&i| (counts[i], Reverse(i)))
        .unwrap_or(0)
}

fn call(pile: &Pile) -> Called {
    let mut called = Called::default();
    for (i, column) in pile.cols.iter().enumerate() {
        if column.depth == 0 {
            continue;
        }
        let k = argmax(&column.counts);
        if column.counts == [0; 5] {
            // Solo N en la columna.
            called.push(b'N', 0.0, 0.0, column.depth, 'N', column.strand_depth);
        } else if k < 4 {
            let top = column.counts[k];
            let mut others = column.counts;
            others[k] = 0;
            let second = argmax(&others[..4]);
            let base = char::from(BASES[k]);
            let ambiguity = if others[second] * 5 > top {
                iupac_ambiguity(base, char::from(BASES[second]))
            } else {
                base
            };
            called.push(
                BASES[k],
                super::quality::error_prob_to_phred(f64::from(column.qual[k]) / f64::from(top)),
                top as f32 / column.depth as f32,
                column.depth,
                ambiguity,
                column.strand_depth,
            );
        }

        // Tras la última columna no hay vecina: ahí no se insertan bases.
        let span = pile
            .cols
            .get(i + 1)
            .map_or(0, |next| next.depth.min(column.depth));
        if span == 0 {
            continue;
        }
        for (counts, quals) in &column.ins {
            if counts.iter().sum::<u32>() * 2 <= span {
                break;
            }
            let k = argmax(counts);
            called.push(
                BASES[k],
                super::quality::error_prob_to_phred(f64::from(quals[k]) / f64::from(counts[k])),
                counts[k] as f32 / span as f32,
                span,
                char::from(BASES[k]),
                column.strand_depth,
            );
        }
    }
    called
}

/// IUPAC ambiguity codes for mixed bases; anything that is not a pair of ACGT bases is `N`.
fn iupac_ambiguity(b1: char, b2: char) -> char {
    if b1 == b2 {
        return b1;
    }
    let is_base = |b: char| b.is_ascii() && BASES.contains(&(b as u8));
    if !is_base(b1) || !is_base(b2) {
        return 'N';
    }
    iupac::letter(iupac::mask(b1 as u8) | iupac::mask(b2 as u8))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shift_gaps_right_moves_gaps_to_the_end_of_the_homopolymer() {
        let mut query = *b"A-AAC";
        let mut target = *b"AAAAC";

        shift_gaps_right(&mut query, &mut target);

        assert_eq!(&query, b"AAA-C");
    }

    const TEMPLATE: &str = "ACGTTGCAAGCTTCGAGGATCCTAGC";

    fn read(sequence: &str, strand: usize) -> Read {
        Read {
            sequence: sequence.to_owned(),
            quality: vec![30; sequence.len()],
            strand,
        }
    }

    fn column(counts: [u32; 5], strand_depth: [u32; 2]) -> Column {
        Column {
            counts,
            qual: [0, 1, 2, 3].map(|i| counts[i] as f32 * 0.001),
            depth: counts.iter().sum(),
            strand_depth,
            ins: Vec::new(),
        }
    }

    fn pile_of(cols: Vec<Column>) -> Pile {
        Pile {
            cols,
            used: 0,
            strand_used: [0; 2],
        }
    }

    #[test]
    fn iupac_ambiguity_names_each_pair_and_falls_back_to_n() {
        for (a, b, code) in [
            ('A', 'G', 'R'),
            ('C', 'T', 'Y'),
            ('G', 'C', 'S'),
            ('A', 'T', 'W'),
            ('G', 'T', 'K'),
            ('A', 'C', 'M'),
        ] {
            assert_eq!(iupac_ambiguity(a, b), code);
            assert_eq!(iupac_ambiguity(b, a), code);
        }
        assert_eq!(iupac_ambiguity('C', 'C'), 'C');
        // `-` y `N` no son bases: no forman un código de dos bases.
        assert_eq!(iupac_ambiguity('A', '-'), 'N');
        assert_eq!(iupac_ambiguity('N', 'G'), 'N');
        assert_eq!(iupac_ambiguity('-', 'N'), 'N');
    }

    #[test]
    fn pileup_counts_matching_reads_and_skips_unrelated_ones() {
        let cancel = AtomicBool::new(false);
        let reads = [
            read(TEMPLATE, 0),
            read(TEMPLATE, 1),
            read("TTTTTTTTTTTTTTTTTTTTTTTTTT", 0),
        ];

        let pile = pileup(TEMPLATE, &reads, 2, &cancel).unwrap();

        assert_eq!(pile.used, 2);
        assert_eq!(pile.strand_used, [1, 1]);
        assert_eq!(pile.cols.len(), TEMPLATE.len());
        assert!(
            pile.cols
                .iter()
                .all(|c| c.depth == 2 && c.strand_depth == [1, 1])
        );
        // La primera columna es una A en las dos lecturas.
        assert_eq!(pile.cols[0].counts, [2, 0, 0, 0, 0]);

        assert_eq!(call(&pile).sequence, TEMPLATE);
    }

    #[test]
    fn pileup_returns_none_when_cancelled() {
        let cancel = AtomicBool::new(true);

        assert!(pileup(TEMPLATE, &[read(TEMPLATE, 0)], 2, &cancel).is_none());
    }

    #[test]
    fn call_marks_a_split_column_with_an_iupac_code() {
        // A:4, G:2 -> gana A, pero G pasa el 20 % del recuento principal.
        let called = call(&pile_of(vec![column([4, 0, 2, 0, 0], [3, 3])]));

        assert_eq!(called.sequence, "A");
        assert_eq!(called.ambiguities, ['R']);
        assert_eq!(called.coverage, [6]);

        // A:10, G:1 -> la segunda base no llega al 20 %: sin ambigüedad.
        let called = call(&pile_of(vec![column([10, 0, 1, 0, 0], [5, 6])]));

        assert_eq!(called.ambiguities, ['A']);
    }

    #[test]
    fn consensus_quality_averages_error_probabilities() {
        // Q10 y Q30 con un voto cada una: error medio 0,0505 -> Q12,97, no la media 20.
        let mut c = column([2, 0, 0, 0, 0], [1, 1]);
        c.qual = [0.1 + 0.001, 0.0, 0.0, 0.0];
        let q = call(&pile_of(vec![c])).quality[0];
        assert!((q - 12.97).abs() < 0.05, "{q}");
    }

    #[test]
    fn call_handles_deletions_and_columns_without_bases() {
        // Mayoría de deleciones: la columna no aporta base.
        let called = call(&pile_of(vec![column([1, 0, 0, 0, 3], [2, 2])]));
        assert!(called.sequence.is_empty());

        // Sin recuentos pero con profundidad: solo había N.
        let mut only_n = column([0; 5], [1, 0]);
        only_n.depth = 1;
        let called = call(&pile_of(vec![only_n]));
        assert_eq!(called.sequence, "N");
        assert_eq!(called.ambiguities, ['N']);
        assert_eq!(called.quality, [0.0]);

        // Sin profundidad la columna se salta.
        assert!(call(&pile_of(vec![Column::default()])).sequence.is_empty());
    }

    #[test]
    fn call_inserts_a_base_only_when_most_reads_carry_it() {
        let mut first = column([4, 0, 0, 0, 0], [2, 2]);
        first.ins = vec![([0, 0, 3, 0], [0.0, 0.0, 0.003, 0.0])];
        let next = column([4, 0, 0, 0, 0], [2, 2]);

        assert_eq!(
            call(&pile_of(vec![first.clone(), next.clone()])).sequence,
            "AGA"
        );

        first.ins = vec![([0, 0, 2, 0], [0.0, 0.0, 0.002, 0.0])];
        assert_eq!(call(&pile_of(vec![first.clone(), next])).sequence, "AA");

        // Tras la última columna no se insertan bases.
        first.ins = vec![([0, 0, 4, 0], [0.0, 0.0, 0.004, 0.0])];
        assert_eq!(call(&pile_of(vec![first])).sequence, "A");
    }

    /// ~150 reads of 820 bp with 1 % substitutions, both strands.
    fn amplicon_sample(reads: usize, len: usize) -> ReadSample {
        let mut x = 7u64;
        let mut next = move |n: u64| {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (x >> 33) % n
        };
        let template: String = (0..len)
            .map(|_| char::from(BASES[next(4) as usize]))
            .collect();
        let mut sample = ReadSample::default();
        for i in 0..reads {
            let read: String = template
                .chars()
                .map(|c| {
                    if next(100) == 0 {
                        char::from(BASES[next(4) as usize])
                    } else {
                        c
                    }
                })
                .collect();
            let read = if i % 2 == 1 {
                reverse_complement(&read, false)
            } else {
                read
            };
            sample.offer(&read, &vec![30; read.len()]);
        }
        sample
    }

    #[test]
    fn parallel_consensus_matches_serial() {
        let cancel = AtomicBool::new(false);
        let run = |workers| {
            let consensus = consensus_with(amplicon_sample(40, 200), &cancel, workers)
                .unwrap()
                .unwrap();
            serde_json::to_string(&consensus).unwrap()
        };

        assert_eq!(run(1), run(4));
    }

    #[test]
    fn consensus_stops_when_cancelled() {
        let cancel = AtomicBool::new(true);

        assert!(consensus_with(amplicon_sample(10, 100), &cancel, 4).is_none());
    }

    #[test]
    #[ignore = "timing; run in release with --nocapture"]
    fn consensus_timing() {
        let sample = amplicon_sample(150, 820);
        let start = std::time::Instant::now();
        let result = aligned_consensus(sample, &AtomicBool::new(false));
        eprintln!("aligned_consensus: {:?}", start.elapsed());
        assert_eq!(result.unwrap().unwrap().length, 820);
    }
}
