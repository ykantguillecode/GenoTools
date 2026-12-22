//! Sequencing report types.

use crate::analysis::sequencing::histogram::length_bin_bounds;
use crate::formats::abi::ChromatogramData;
use crate::formats::fastq::QualityEncoding;
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

/// Maximum cycles tracked per read.
pub const MAX_TRACKED_CYCLES: usize = 10_000;

/// A paired or single sequencing file entry.
#[derive(Clone, Debug)]
pub struct SequencingFilePair {
    /// Forward read file (always present).
    pub forward: PathBuf,
    /// Reverse read file (None for single-ended).
    pub reverse: Option<PathBuf>,
    /// Whether this is a paired-end read.
    pub is_paired: bool,
}

impl SequencingFilePair {
    /// Create a new single-ended entry.
    pub fn single(forward: PathBuf) -> Self {
        Self {
            forward,
            reverse: None,
            is_paired: false,
        }
    }

    /// Create a new paired-end entry.
    pub fn paired(forward: PathBuf, reverse: PathBuf) -> Self {
        Self {
            forward,
            reverse: Some(reverse),
            is_paired: true,
        }
    }
}

/// Options for sequencing analysis.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SequencingOptions {
    pub quality_encoding: QualityEncoding,
    #[serde(default)]
    pub library: LibraryKind,
    /// Shotgun only: also assemble the reads de novo.
    #[serde(default)]
    pub assemble: bool,
}

impl Default for SequencingOptions {
    fn default() -> Self {
        Self {
            quality_encoding: QualityEncoding::Phred33,
            library: LibraryKind::Amplicon,
            assemble: false,
        }
    }
}

/// Kind of library behind the reads.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum LibraryKind {
    /// Amplicon or Sanger: the reads share one locus and get an aligned consensus.
    #[default]
    Amplicon,
    /// Shotgun reads (plasmid or genome): QC and filtering only.
    Shotgun,
}

/// Read length class, from the totals.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ReadTech {
    Short,
    Long,
}

impl ReadTech {
    pub fn label(self) -> &'static str {
        match self {
            Self::Short => tr!("Short reads", "Lecturas cortas"),
            Self::Long => tr!("Long reads", "Lecturas largas"),
        }
    }

    /// Filtering rule applied to this kind of reads.
    pub fn criterion(self) -> &'static str {
        match self {
            Self::Short => tr!(
                "Trimmed with the modified Mott algorithm (error limit 0.05); reads under 35 bp are dropped.",
                "Recortadas con el algoritmo de Mott modificado (límite de error 0,05); se descartan las de menos de 35 pb."
            ),
            Self::Long => tr!(
                "Not trimmed; reads under 100 bp or with mean quality below Q7 (averaging error probabilities) are dropped.",
                "Sin recorte; se descartan las de menos de 100 pb o con calidad media inferior a Q7 (promediando probabilidades de error)."
            ),
        }
    }

    /// Variant and gap rules applied to this kind of reads.
    pub fn variant_criterion(self) -> &'static str {
        match self {
            Self::Short => tr!(
                "Variants: depth of at least 10, at least 4 reads with the alternative, frequency of at least 10% and base quality of at least Q20. Gaps: depth below 10.",
                "Variantes: profundidad de al menos 10, al menos 4 lecturas con el alternativo, frecuencia de al menos 10 % y calidad de base de al menos Q20. Huecos: profundidad menor que 10."
            ),
            Self::Long => tr!(
                "Variants: depth of at least 10, at least 4 reads with the alternative, frequency of at least 30% (provisional) and base quality of at least Q7. Gaps: depth below 10.",
                "Variantes: profundidad de al menos 10, al menos 4 lecturas con el alternativo, frecuencia de al menos 30 % (provisional) y calidad de base de al menos Q7. Huecos: profundidad menor que 10."
            ),
        }
    }
}

/// Reads and bases before and after filtering.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct FilterStats {
    pub reads_in: u64,
    pub reads_kept: u64,
    pub bases_in: u64,
    pub bases_kept: u64,
}

/// Shotgun-specific results (a later task adds the assembly).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ShotgunReport {
    pub tech: ReadTech,
    pub filter: FilterStats,
    #[serde(default)]
    pub mapping: Option<MappingReport>,
    #[serde(default)]
    pub assembly: Option<AssemblyReport>,
}

/// De novo assembly (de Bruijn graph) of the shotgun reads.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AssemblyReport {
    pub k: usize,
    pub min_count: u32,
    /// Longest first, then by sequence; at most 200.
    pub contigs: Vec<AssembledContig>,
    pub contig_count: usize,
    pub total_len: usize,
    pub n50: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AssembledContig {
    pub sequence: String,
    pub depth: f32,
    pub circular: bool,
}

/// Coverage and variants of the reads mapped to a reference.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MappingReport {
    pub reference_name: String,
    pub reference_len: usize,
    pub circular: bool,
    pub mapped: u64,
    /// Included in `mapped`.
    pub ambiguous: u64,
    pub mean_depth: f64,
    /// Fraction of the reference with depth >= 1.
    pub breadth: f64,
    /// Fraction of the reference with depth >= the calling minimum.
    pub callable: f64,
    /// Reference bases per chart point.
    pub bin: usize,
    pub depth_mean: Vec<f32>,
    pub depth_min: Vec<f32>,
    /// Complete list (it masks the consensus).
    pub low: Vec<LowRegion>,
    pub variants: Vec<Variant>,
    pub variants_truncated: bool,
}

/// Half-open 0-based stretch with too little depth.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LowRegion {
    pub start: usize,
    pub end: usize,
    /// Depth 0 along the whole stretch.
    pub empty: bool,
}

/// A difference between the reads and the reference.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Variant {
    /// 0-based; for an insertion, the base that follows the insertion point.
    pub pos: usize,
    /// Empty for an insertion.
    pub reference: String,
    /// Empty for a deletion.
    pub alt: String,
    pub depth: u32,
    pub forward: u32,
    pub reverse: u32,
    pub frequency: f32,
    pub strand_bias: bool,
    pub homopolymer: bool,
}

/// Progress information for the sequencing job.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SequencingProgress {
    pub files_completed: usize,
    pub total_files: usize,
    pub bytes_processed: u64,
    pub total_bytes: u64,
    pub reads_processed: u64,
    pub phase: String,
}

/// Warnings generated during analysis.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum SequencingWarning {
    /// Reads longer than MAX_TRACKED_CYCLES were found.
    CycleLimitExceeded {
        max_tracked: usize,
        actual_max: usize,
    },
    /// A file with no readable record was left out of the run.
    FileSkipped {
        path: PathBuf,
        reason: String,
    },
    /// A forward/reverse pair produced no consensus.
    PairFailed {
        forward: PathBuf,
        reverse: PathBuf,
        reason: String,
    },
    ConsensusSkipped {
        reason: String,
    },
    /// The consensus matches less than 90% of the sampled reads.
    ConsensusPartial {
        used: usize,
        sampled: usize,
    },
    /// A shotgun-mode notice.
    Shotgun {
        message: String,
    },
}

/// Aggregated totals across all files.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SequencingTotals {
    pub reads: u64,
    pub bases: u64,
    pub min_length: usize,
    pub max_length: usize,
    pub mean_length: f64,
    pub gc_fraction: f64,
    pub n_fraction: f64,
    pub q20_fraction: f64,
    pub q30_fraction: f64,
    pub mean_q: f32,
    pub mean_fidelity: f64,
    pub estimated_errors: f64,
}

/// Metrics for a single cycle (position).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CycleMetrics {
    pub cycle: usize, // 1-based
    pub reads: u64,
    pub a: u64,
    pub c: u64,
    pub g: u64,
    pub t: u64,
    pub n: u64,
    pub other: u64,
    pub mean_q: f32,
    pub fidelity: f32,
}

/// Summary for a single file.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FileSummary {
    pub path: PathBuf,
    pub reads: u64,
    pub bases: u64,
    pub mean_length: f64,
    pub gc_fraction: f64,
    pub q30_fraction: f64,
}

/// Histogram stored in a sequencing report.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Histogram {
    pub bins: Vec<u64>,
    pub count: u64,
}

/// ONT kit sequences (barcodes, PCR tails) found at the consensus ends.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct KitTrim {
    /// Bases from the 5′ end through the innermost kit element.
    pub start: usize,
    /// Bases from the 3′ end through the innermost kit element.
    pub end: usize,
    /// Elements found, outermost first, joined with " + " (e.g. "BC01 + forward tail").
    pub start_names: String,
    pub end_names: String,
}

impl KitTrim {
    pub fn summary(&self) -> String {
        let or_dash = |names: &str| match names {
            "" => "–".to_owned(),
            names => names.to_owned(),
        };
        trf!(
            "ONT kit sequences at the ends: {} bp at the start ({}), {} bp at the end ({}).",
            "Secuencias del kit de ONT en los extremos: {} pb al inicio ({}), {} pb al final ({}).",
            self.start,
            or_dash(&self.start_names),
            self.end,
            or_dash(&self.end_names)
        )
    }
}

/// Consensus sequence with quality information.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConsensusSequence {
    pub sequence: String,
    pub length: usize,
    /// Per-position quality (mean Phred)
    pub quality: Vec<f32>,
    /// Per-position consensus confidence (0.0-1.0)
    pub confidence: Vec<f32>,
    /// Per-position coverage (number of reads)
    pub coverage: Vec<u64>,
    /// Ambiguity codes where base is mixed (IUPAC)
    pub ambiguities: Vec<char>,
    /// Reads aligned into the consensus
    #[serde(default)]
    pub reads_used: usize,
    /// Reads sampled for the consensus (0 = not an aligned consensus)
    #[serde(default)]
    pub reads_sampled: usize,
    /// Kit ends detected (not removed) in this sequence
    #[serde(default)]
    pub kit_trim: Option<KitTrim>,
    /// This copy is the consensus with `kit_trim` removed
    #[serde(default)]
    pub kit_removed: bool,
}

impl ConsensusSequence {
    /// Create FASTA representation.
    pub fn to_fasta(&self, name: &str) -> String {
        format!(">{}\n{}\n", name, self.sequence)
    }

    /// The consensus without its kit ends, or `None` when none were found.
    pub fn without_kit(&self) -> Option<ConsensusSequence> {
        let kit = self.kit_trim.as_ref()?;
        let len = self.sequence.len();
        // Un informe de sesión es entrada externa: nada de cortes fuera de rango.
        if kit.start.saturating_add(kit.end) > len
            || !self.sequence.is_ascii()
            || [
                self.quality.len(),
                self.confidence.len(),
                self.coverage.len(),
                self.ambiguities.len(),
            ]
            .iter()
            .any(|&l| l < len)
        {
            return None;
        }
        let range = kit.start..len - kit.end;
        Some(ConsensusSequence {
            sequence: self.sequence[range.clone()].to_owned(),
            length: range.len(),
            quality: self.quality[range.clone()].to_vec(),
            confidence: self.confidence[range.clone()].to_vec(),
            coverage: self.coverage[range.clone()].to_vec(),
            ambiguities: self.ambiguities[range].to_vec(),
            kit_removed: true,
            ..self.clone()
        })
    }
}

/// Paired-read consensus. It intentionally has no chromatogram: the trace
/// belongs to a single read, not to the merged consensus.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PairedConsensus {
    pub name: String,
    pub sequence: String,
    pub quality: Vec<f32>,
    pub confidence: Vec<f32>,
    pub coverage: Vec<usize>, // 1 or 2 (forward only, reverse only, or both)
}

/// A single read that can be opened in the SnapGene-style sequence view.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SequencingReadView {
    pub name: String,
    #[serde(default)]
    pub path: PathBuf,
    pub sequence: String,
    #[serde(default)]
    pub quality: Vec<u8>,
    #[serde(default)]
    pub chromatogram: Option<ChromatogramData>,
}

/// Complete sequencing analysis report.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SequencingReport {
    pub dataset_name: String,
    pub files: Vec<FileSummary>,
    pub totals: SequencingTotals,
    pub cycles: Vec<CycleMetrics>,
    pub quality_histogram: Histogram,
    pub length_histogram: Histogram,
    pub gc_histogram: Histogram,
    pub warnings: Vec<SequencingWarning>,
    /// Consensus sequence derived from all reads (single-end or merged paired-end).
    pub consensus: Option<ConsensusSequence>,
    /// Individual ABI reads with raw traces, for the sequence + chromatogram view.
    #[serde(default)]
    pub reads: Vec<SequencingReadView>,
    /// Paired-read consensuses for each forward/reverse pair.
    pub paired_consensuses: Vec<PairedConsensus>,
    /// Present only for shotgun runs.
    #[serde(default)]
    pub shotgun: Option<ShotgunReport>,
}

impl SequencingReport {
    /// Approximate median length from the binned histogram.
    ///
    /// Bins above 1000 bp cover ten bases, so their midpoint is used instead
    /// of the bin index.
    pub fn median_length(&self) -> usize {
        median_from_bins(
            &self.length_histogram.bins,
            self.length_histogram.count,
            self.totals.max_length,
        )
    }
}

fn median_from_bins(bins: &[u64], count: u64, max_length: usize) -> usize {
    if count == 0 {
        return 0;
    }

    let mid = count.div_ceil(2);
    let mut cumulative = 0u64;
    for (index, &bin) in bins.iter().enumerate() {
        cumulative += bin;
        if cumulative >= mid {
            let (start, end) = length_bin_bounds(index);
            let midpoint = (start + end) / 2;
            return if max_length > 0 {
                midpoint.min(max_length)
            } else {
                midpoint
            };
        }
    }

    max_length
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn median_uses_the_midpoint_of_ten_base_bins() {
        let mut bins = vec![0; 1003];
        bins[1001] = 2;

        assert_eq!(median_from_bins(&bins, 2, 2000), 1005);
    }

    #[test]
    fn without_kit_slices_every_vector() {
        let full = ConsensusSequence {
            sequence: "AACGTACGGG".to_owned(),
            length: 10,
            quality: vec![30.0; 10],
            confidence: vec![1.0; 10],
            coverage: vec![1; 10],
            ambiguities: vec!['A'; 10],
            reads_used: 1,
            reads_sampled: 1,
            kit_trim: Some(KitTrim {
                start: 2,
                end: 3,
                ..KitTrim::default()
            }),
            kit_removed: false,
        };

        let trimmed = full.without_kit().expect("kit ends");

        assert_eq!(trimmed.sequence, full.sequence[2..7]);
        assert_eq!(trimmed.length, 5);
        assert_eq!(trimmed.quality.len(), 5);
        assert_eq!(trimmed.confidence.len(), 5);
        assert_eq!(trimmed.coverage.len(), 5);
        assert_eq!(trimmed.ambiguities.len(), 5);
        assert!(trimmed.kit_removed);
    }

    #[test]
    fn median_uses_exact_one_base_bins() {
        let mut bins = vec![0; 200];
        bins[150] = 3;

        assert_eq!(median_from_bins(&bins, 3, 150), 150);
    }
}
