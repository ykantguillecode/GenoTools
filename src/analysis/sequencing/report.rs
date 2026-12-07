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
}

impl Default for SequencingOptions {
    fn default() -> Self {
        Self {
            quality_encoding: QualityEncoding::Phred33,
        }
    }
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
    /// File was empty or had no valid records.
    EmptyFile { path: PathBuf },
    /// A forward/reverse pair produced no consensus.
    PairFailed {
        forward: PathBuf,
        reverse: PathBuf,
        reason: String,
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
}

impl ConsensusSequence {
    /// Create FASTA representation.
    pub fn to_fasta(&self, name: &str) -> String {
        format!(">{}\n{}\n", name, self.sequence)
    }
}

/// Paired-read consensus. It intentionally has no chromatogram: the trace
/// belongs to a single read, not to the merged consensus.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PairedConsensus {
    pub sequence: String,
    pub quality: Vec<f32>,
    pub confidence: Vec<f32>,
    pub coverage: Vec<usize>, // 1 or 2 (forward only, reverse only, or both)
}

/// A single read that can be opened in the SnapGene-style sequence view.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SequencingReadView {
    pub name: String,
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
    fn median_uses_exact_one_base_bins() {
        let mut bins = vec![0; 200];
        bins[150] = 3;

        assert_eq!(median_from_bins(&bins, 3, 150), 150);
    }
}
