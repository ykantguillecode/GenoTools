//! Sequencing report types.

use crate::formats::abi::ChromatogramData;
use crate::formats::fastq::QualityEncoding;
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

/// Maximum cycles tracked per read.
pub const MAX_TRACKED_CYCLES: usize = 10_000;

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

/// Generic histogram.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Histogram {
    pub bins: Vec<u64>,
    pub min: Option<f64>,
    pub max: Option<f64>,
    pub sum: f64,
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

/// Paired-read consensus with merged chromatogram data.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PairedConsensus {
    pub sequence: String,
    pub quality: Vec<f32>,
    pub confidence: Vec<f32>,
    pub coverage: Vec<usize>,        // 1 or 2 (forward only, reverse only, or both)
    pub chromatogram: Option<ChromatogramData>,  // merged traces
    pub forward_chromatogram: Option<ChromatogramData>,
    pub reverse_chromatogram: Option<ChromatogramData>,
    pub alignment: Vec<(usize, usize)>,  // (forward_pos, reverse_pos) alignment pairs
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
    /// Paired-read consensuses for each forward/reverse pair.
    pub paired_consensuses: Vec<PairedConsensus>,
}

impl SequencingReport {
    /// Get median length from histogram.
    pub fn median_length(&self) -> usize {
        if self.length_histogram.count == 0 {
            return 0;
        }
        let mid = self.length_histogram.count.div_ceil(2);
        let mut cum = 0u64;
        for (i, &bin) in self.length_histogram.bins.iter().enumerate() {
            cum += bin;
            if cum >= mid {
                return i;
            }
        }
        self.totals.max_length
    }
}
