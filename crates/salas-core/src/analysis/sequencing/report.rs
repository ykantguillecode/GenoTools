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

    /// Minimum base quality that votes in the mapping (depth, variants and gaps).
    pub fn min_base_quality(self) -> u8 {
        super::shotgun::variants::min_quality(self)
    }

    /// Name of the depth the mapping reports: only bases of enough quality count.
    pub fn useful_depth_label(self) -> String {
        let q = self.min_base_quality();
        trf!("Useful depth (Q≥{q})", "Profundidad útil (Q≥{q})")
    }

    /// Variant and gap rules applied to this kind of reads.
    pub fn variant_criterion(self) -> String {
        let pct = (super::shotgun::variants::min_frequency(self) * 100.0).round();
        match self {
            Self::Short => trf!(
                "Variants: depth of at least 10, at least 4 reads with the alternative, frequency of at least {pct}% and base quality of at least Q20. Gaps: useful depth below 10.",
                "Variantes: profundidad de al menos 10, al menos 4 lecturas con el alternativo, frecuencia de al menos {pct} % y calidad de base de al menos Q20. Huecos: profundidad útil menor que 10."
            ),
            Self::Long => trf!(
                "Variants: depth of at least 10, at least 4 reads with the alternative, frequency of at least {pct}% and base quality of at least Q7. Gaps: useful depth below 10.",
                "Variantes: profundidad de al menos 10, al menos 4 lecturas con el alternativo, frecuencia de al menos {pct} % y calidad de base de al menos Q7. Huecos: profundidad útil menor que 10."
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
    /// Depth is enough but few called bases (ambiguous reads do not vote); also masked.
    #[serde(default)]
    pub uncallable: Vec<LowRegion>,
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
    /// Reads with no bases were left out of the statistics.
    EmptyReads {
        count: u64,
    },
    /// The file has no quality values (all Q0 or no quality column).
    NoQualityValues {
        file: PathBuf,
    },
    /// The qualities look like Phred+64 read as Phred+33.
    SuspectedPhred64 {
        file: PathBuf,
    },
    /// A shotgun-mode notice.
    Shotgun {
        message: String,
    },
    /// Several amplicon FASTQ files: each has its own consensus and no mixed one is built.
    MultipleSamples {
        files: usize,
    },
    /// Shotgun files with different read technologies; one rule set applies to all of them.
    MixedTechnologies {
        short: Vec<PathBuf>,
        long: Vec<PathBuf>,
    },
}

/// Text of the `MultipleSamples` warning.
pub fn multiple_samples_text(files: usize) -> String {
    trf!(
        "{files} FASTQ files were analyzed as separate samples: each one has its own consensus and no combined consensus is built.",
        "Se analizaron {files} archivos FASTQ como muestras separadas: cada uno tiene su consenso y no se fabrica un consenso conjunto."
    )
}

/// Text of the `MixedTechnologies` warning.
pub fn mixed_technologies_text(short: &[PathBuf], long: &[PathBuf]) -> String {
    let names = |paths: &[PathBuf]| {
        paths
            .iter()
            .map(|p| p.file_name().unwrap_or_default().to_string_lossy())
            .collect::<Vec<_>>()
            .join(", ")
    };
    let (short, long) = (names(short), names(long));
    trf!(
        "The files mix read technologies (short: {short}; long: {long}). Each file is filtered with its own rules, but variants are called with the long-read rules for all of them; analyze them separately to see low-frequency variants.",
        "Los archivos mezclan tecnologías de lectura (cortas: {short}; largas: {long}). Cada archivo se filtra con sus propias reglas, pero las variantes se llaman con las reglas de lecturas largas para todos; analízalos por separado para ver las variantes de baja frecuencia."
    )
}

fn file_name(path: &std::path::Path) -> String {
    path.file_name()
        .unwrap_or_default()
        .to_string_lossy()
        .into_owned()
}

/// Text of the `NoQualityValues` warning.
pub fn no_quality_text(path: &std::path::Path) -> String {
    let name = file_name(path);
    trf!(
        "{name} has no quality values (all calls are Q0): its quality metrics are not shown and it is left out of the quality averages.",
        "{name} no tiene valores de calidad (todas las bases son Q0): sus métricas de calidad no se muestran y no entra en las medias de calidad."
    )
}

/// Text of the `SuspectedPhred64` warning.
pub fn suspected_phred64_text(path: &std::path::Path) -> String {
    let name = file_name(path);
    trf!(
        "{name} looks like Phred+64 read as Phred+33 (very high minimum quality). Its quality figures are probably wrong; choose the Phred+64 encoding and analyze it again.",
        "{name} parece Phred+64 leído como Phred+33 (calidad mínima muy alta). Sus cifras de calidad probablemente son erróneas; elige la codificación Phred+64 y analízalo de nuevo."
    )
}

/// Text of the `EmptyReads` warning.
pub fn empty_reads_text(count: u64) -> String {
    trn!(
        count,
        "{count} read with no bases was left out of the statistics.",
        "{count} reads with no bases were left out of the statistics.",
        "{count} lectura sin bases se dejó fuera de las estadísticas.",
        "{count} lecturas sin bases se dejaron fuera de las estadísticas."
    )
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
    /// Phred P10, P25, P50, P75 and P90; `None` without quality values.
    #[serde(default)]
    pub q_quantiles: Option<[u8; 5]>,
}

/// Summary for a single file.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct FileSummary {
    pub path: PathBuf,
    pub reads: u64,
    pub bases: u64,
    pub mean_length: f64,
    pub gc_fraction: f64,
    pub q30_fraction: f64,
    #[serde(default)]
    pub min_length: usize,
    #[serde(default)]
    pub max_length: usize,
    #[serde(default)]
    pub n_fraction: f64,
    #[serde(default)]
    pub q20_fraction: f64,
    /// Mean Phred, averaging error probabilities (like the totals).
    #[serde(default)]
    pub mean_q: f32,
    /// The file has no usable quality values (e.g. an ABI file whose calls are all Q0):
    /// its quality metrics are not measured and are left out of the quality totals.
    #[serde(default)]
    pub no_quality: bool,
    /// Per-cycle metrics of this file; only filled when there is more than one.
    #[serde(default)]
    pub cycles: Vec<CycleMetrics>,
}

/// Aligned consensus of one amplicon FASTQ file.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FileConsensus {
    pub path: PathBuf,
    /// Reads of the file.
    pub reads: u64,
    pub consensus: ConsensusSequence,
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
    /// Positions called with an IUPAC code or N instead of a single base.
    pub fn ambiguity_count(&self) -> usize {
        self.ambiguities
            .iter()
            .filter(|c| !matches!(c, 'A' | 'C' | 'G' | 'T'))
            .count()
    }

    /// Mean number of reads per position (0 when there is no coverage).
    pub fn mean_coverage(&self) -> f64 {
        if self.coverage.is_empty() {
            return 0.0;
        }
        self.coverage.iter().sum::<u64>() as f64 / self.coverage.len() as f64
    }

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
    pub coverage: Vec<usize>, // 1 or 2 (forward only, reverse only, or both)
    /// Columns of the F/R overlap where the reads disagree (mismatches and gaps).
    #[serde(default)]
    pub discrepancies: usize,
    /// First consensus position covered by both reads.
    #[serde(default)]
    pub overlap_start: usize,
    /// Aligned columns of the overlap.
    #[serde(default)]
    pub overlap_len: usize,
    /// Percent identity of the overlap (0-100).
    #[serde(default)]
    pub overlap_identity: f32,
    /// Merged from the two per-file consensuses (FASTQ), not from two trimmed Sanger reads.
    #[serde(default)]
    pub from_consensus: bool,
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
    /// Consensus of the amplicon run. Only with a single FASTQ file; several files
    /// have one each in `file_consensuses` (see `SequencingWarning::MultipleSamples`).
    pub consensus: Option<ConsensusSequence>,
    /// One aligned consensus per amplicon FASTQ file that gave one.
    #[serde(default)]
    pub file_consensuses: Vec<FileConsensus>,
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
    /// False when every file lacks quality values (nothing quality-related was measured).
    pub fn has_quality(&self) -> bool {
        !self.files.iter().all(|f| f.no_quality)
    }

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

    /// Read N50 and L50 from the length histogram, or `None` when it is empty.
    pub fn read_n50(&self) -> Option<(usize, u64)> {
        n50_from_bins(
            &self.length_histogram.bins,
            self.length_histogram.count,
            self.totals.bases,
            self.totals.max_length,
        )
    }

    /// N50 is only informative for long reads: nanopore/PacBio, or any read over 1 kb.
    pub fn show_read_n50(&self) -> bool {
        self.totals.reads > 1
            && (self.totals.max_length > 1000
                || self
                    .shotgun
                    .as_ref()
                    .is_some_and(|s| s.tech == ReadTech::Long))
    }
}

/// N50 (length of the read at which half of the bases are reached, longest first) and
/// L50 (reads needed to get there) from a length histogram.
///
/// shortcut: bins above 1000 bp span 10 bp, so those reads count at the bin midpoint
/// (error under 5 bp); reads beyond the last bin (the histogram holds no lengths for
/// them) count at the midpoint between the last bin and `max_length`. Improve it by
/// storing exact lengths of the longest reads if a precise N50 is ever needed.
fn n50_from_bins(bins: &[u64], count: u64, bases: u64, max_length: usize) -> Option<(usize, u64)> {
    if count == 0 || bases == 0 {
        return None;
    }
    let binned: u64 = bins.iter().sum();
    let overflow = count.saturating_sub(binned);
    let limit = bins
        .len()
        .checked_sub(1)
        .map_or(0, |l| length_bin_bounds(l).1 + 1);
    let half = bases.div_ceil(2);
    let mut cumulative = 0u64;
    let mut reads = 0u64;
    if overflow > 0 {
        let length = (limit + max_length.max(limit)) / 2;
        let needed = (half.div_ceil(length as u64)).min(overflow);
        cumulative += needed * length as u64;
        reads += needed;
        if cumulative >= half {
            return Some((length, reads));
        }
        cumulative = overflow * length as u64;
        reads = overflow;
    }
    for (index, &bin) in bins.iter().enumerate().rev() {
        if bin == 0 {
            continue;
        }
        let (start, end) = length_bin_bounds(index);
        let length = ((start + end) / 2) as u64;
        let needed = half.saturating_sub(cumulative).div_ceil(length.max(1));
        if needed <= bin {
            return Some(((start + end) / 2, reads + needed));
        }
        cumulative += bin * length;
        reads += bin;
    }
    Some((max_length, reads))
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

/// Nombre de cada ruta: el del archivo y, solo si dos coinciden, la carpeta padre
/// (y más niveles hasta distinguirlas). El tooltip de quien lo muestre en la UI lleva la ruta completa.
pub fn display_names(paths: &[PathBuf]) -> Vec<String> {
    let parts: Vec<Vec<String>> = paths
        .iter()
        .map(|p| {
            p.components()
                .filter_map(|c| match c {
                    std::path::Component::Normal(n) => Some(n.to_string_lossy().into_owned()),
                    _ => None,
                })
                .collect()
        })
        .collect();
    let mut depth = vec![1usize; paths.len()];
    let label = |i: usize, d: usize| {
        let v = &parts[i];
        v[v.len().saturating_sub(d)..].join("/")
    };
    loop {
        let labels: Vec<String> = (0..paths.len()).map(|i| label(i, depth[i])).collect();
        let mut changed = false;
        for i in 0..paths.len() {
            let clash = (0..paths.len()).any(|j| j != i && labels[j] == labels[i]);
            if clash && depth[i] < parts[i].len() {
                depth[i] += 1;
                changed = true;
            }
        }
        if !changed {
            return labels;
        }
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn long_variant_criterion_matches_the_code_threshold() {
        use crate::i18n::{Lang, set_lang};
        set_lang(Lang::En);
        assert!(ReadTech::Long.variant_criterion().contains("50%"));
        set_lang(Lang::Es);
        assert!(ReadTech::Long.variant_criterion().contains("50 %"));
        set_lang(Lang::En);
    }

    use super::*;

    #[test]
    fn display_names_disambiguate_only_on_collision() {
        let p = |s: &str| PathBuf::from(s);
        assert_eq!(
            display_names(&[
                p("/a/placa1/A1.ab1"),
                p("/a/placa2/A1.ab1"),
                p("/a/placa1/B2.ab1")
            ]),
            ["placa1/A1.ab1", "placa2/A1.ab1", "B2.ab1"]
        );
        // Dos niveles si la carpeta padre también coincide.
        assert_eq!(
            display_names(&[p("/x/r1/p/A.ab1"), p("/x/r2/p/A.ab1")]),
            ["r1/p/A.ab1", "r2/p/A.ab1"]
        );
        assert_eq!(
            display_names(&[p("/a/one.fq"), p("/b/two.fq")]),
            ["one.fq", "two.fq"]
        );
        assert_eq!(
            display_names(&[p("/a/one.fq"), p("/a/one.fq")]),
            ["a/one.fq", "a/one.fq"]
        );
    }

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
    fn consensus_counts_ambiguities_and_mean_coverage() {
        let c = ConsensusSequence {
            sequence: "ARGN".to_owned(),
            length: 4,
            quality: vec![30.0; 4],
            confidence: vec![1.0; 4],
            coverage: vec![2, 4, 6, 4],
            ambiguities: vec!['A', 'R', 'G', 'N'],
            reads_used: 0,
            reads_sampled: 0,
            kit_trim: None,
            kit_removed: false,
        };
        assert_eq!(c.ambiguity_count(), 2);
        assert!((c.mean_coverage() - 4.0).abs() < 1e-9);
    }

    #[test]
    fn n50_from_bins_matches_exact_on_exact_lengths() {
        // Lengths 100,200,300,400,500 (1 pb bins): 1500 bases, half 750 -> 500+400=900 at 2 reads.
        let mut bins = vec![0; 600];
        for l in [100, 200, 300, 400, 500] {
            bins[l] = 1;
        }
        assert_eq!(n50_from_bins(&bins, 5, 1500, 500), Some((400, 2)));
        assert_eq!(n50_from_bins(&bins, 0, 0, 0), None);
    }

    #[test]
    fn n50_handles_overflow_reads() {
        // 1001 one-base bins + 2 ten-base bins (limit 1021); 2 reads beyond, max 5000.
        let mut bins = vec![0; 1003];
        bins[100] = 10; // 1000 bases
        let bases = 1000 + 2 * 5000;
        // Overflow reads count at (1021+5000)/2 = 3010; one of them reaches half (5500)? no: needs 2.
        let (n50, l50) = n50_from_bins(&bins, 12, bases, 5000).unwrap();
        assert_eq!(n50, 3010);
        assert_eq!(l50, 2);
    }

    #[test]
    fn median_uses_exact_one_base_bins() {
        let mut bins = vec![0; 200];
        bins[150] = 3;

        assert_eq!(median_from_bins(&bins, 3, 150), 150);
    }

    #[test]
    fn old_cycle_json_loads() {
        let json = r#"{"cycle":1,"reads":2,"a":2,"c":0,"g":0,"t":0,"n":0,"other":0,"mean_q":30.0,"fidelity":0.999}"#;
        let cycle: CycleMetrics = serde_json::from_str(json).unwrap();
        assert_eq!(cycle.q_quantiles, None);
        let json = r#"{"path":"a.fq","reads":1,"bases":1,"mean_length":1.0,"gc_fraction":0.0,"q30_fraction":0.0}"#;
        let file: FileSummary = serde_json::from_str(json).unwrap();
        assert!(file.cycles.is_empty());
    }
}
