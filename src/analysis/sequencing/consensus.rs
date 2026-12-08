//! Consenso de amplicones FASTQ: alinea una muestra de lecturas contra una semilla y pule.

use std::cmp::Reverse;
use std::sync::atomic::AtomicBool;

use crate::analysis::alignment::{self, AlignmentConfig, AlignmentMode, SubstitutionMatrix};
use crate::analysis::iupac::reverse_complement;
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
// Puntuación tipo nanopore (minimap2 map-ont): los indels de 1 pb son el error más común.
pub(super) const CONFIG: AlignmentConfig = AlignmentConfig {
    matrix: SubstitutionMatrix {
        match_score: 2,
        mismatch_score: -4,
        full: None,
    },
    gap_open: 4,
    gap_extend: 2,
    mode: AlignmentMode::SemiGlobal,
};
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
    qual: [u32; 4],
    depth: u32,
    strand_depth: [u32; 2],
    /// Por desplazamiento tras la columna: (recuentos, sumas de calidad).
    ins: Vec<([u32; 4], [u32; 4])>,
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
    let mut oriented = Vec::with_capacity(sampled);
    for (sequence, mut quality) in reads {
        let reverse = reverse_complement(&sequence, false);
        let forward_score =
            alignment::align_pairwise_cancellable(&sequence, &seed, &CONFIG, cancel)?.score;
        let reverse_score =
            alignment::align_pairwise_cancellable(&reverse, &seed, &CONFIG, cancel)?.score;
        oriented.push(if reverse_score > forward_score {
            quality.reverse();
            Read {
                sequence: reverse,
                quality,
                strand: 1,
            }
        } else {
            Read {
                sequence,
                quality,
                strand: 0,
            }
        });
    }

    let mut template = seed;
    let mut rounds = 0;
    let (pile, called) = loop {
        let pile = pileup(&template, &oriented, cancel)?;
        let called = call(&pile);
        if called.sequence == template || rounds == MAX_ROUNDS {
            break (pile, called);
        }
        template = called.sequence;
        rounds += 1;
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

fn pileup(template: &str, reads: &[Read], cancel: &AtomicBool) -> Option<Pile> {
    let mut pile = Pile {
        cols: vec![Column::default(); template.len()],
        used: 0,
        strand_used: [0; 2],
    };
    for read in reads {
        // Salvaguarda: lecturas y plantilla rondan como mucho las 3000 pb.
        if read.sequence.len().saturating_mul(template.len()) > alignment::MAX_DP_CELLS {
            continue;
        }
        let a = alignment::align_pairwise_cancellable(&read.sequence, template, &CONFIG, cancel)?;
        if a.score <= 0
            || a.identity < MIN_IDENTITY
            || ((a.target_end - a.target_start) as f32) < MIN_SPAN * template.len() as f32
        {
            continue;
        }
        pile.used += 1;
        pile.strand_used[read.strand] += 1;

        let mut query = a.query_aligned.into_bytes();
        let mut target = a.target_aligned.into_bytes();
        shift_gaps_right(&mut query, &mut target);

        let (mut qi, mut tj, mut offset) = (a.query_start, a.target_start, 0);
        for (&q, &t) in query.iter().zip(&target) {
            let base = BASES.iter().position(|&x| x == q);
            let phred = u32::from(read.quality.get(qi).copied().unwrap_or(0));
            if t == b'-' {
                if let (true, Some(base)) = (tj > 0, base) {
                    let ins = &mut pile.cols[tj - 1].ins;
                    if ins.len() <= offset {
                        ins.resize(offset + 1, Default::default());
                    }
                    ins[offset].0[base] += 1;
                    ins[offset].1[base] += phred;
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
                    column.qual[base] += phred;
                }
                qi += 1;
            }
            tj += 1;
        }
    }
    Some(pile)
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
                column.qual[k] as f32 / top as f32,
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
                quals[k] as f32 / counts[k] as f32,
                counts[k] as f32 / span as f32,
                span,
                char::from(BASES[k]),
                column.strand_depth,
            );
        }
    }
    called
}

/// IUPAC ambiguity codes for mixed bases.
fn iupac_ambiguity(b1: char, b2: char) -> char {
    use std::collections::HashSet;
    let mut bases = HashSet::new();
    bases.insert(b1);
    bases.insert(b2);
    match bases.len() {
        1 => b1,
        2 => {
            if bases.contains(&'A') && bases.contains(&'G') {
                'R'
            } else if bases.contains(&'C') && bases.contains(&'T') {
                'Y'
            } else if bases.contains(&'G') && bases.contains(&'C') {
                'S'
            } else if bases.contains(&'A') && bases.contains(&'T') {
                'W'
            } else if bases.contains(&'G') && bases.contains(&'T') {
                'K'
            } else if bases.contains(&'A') && bases.contains(&'C') {
                'M'
            } else {
                'N'
            }
        }
        _ => 'N',
    }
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
}
