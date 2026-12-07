//! Sequencing analysis module.
//!
//! Provides FASTQ parsing, quality metrics, and report generation.

pub mod accumulator;
pub mod export;
pub mod histogram;
pub mod quality;
pub mod report;

pub use accumulator::analyze_paired_paths;
pub use export::{cycles_to_csv, to_markdown, write_atomically};
pub use report::{
    CycleMetrics, FileSummary, Histogram, MAX_TRACKED_CYCLES, PairedConsensus, SequencingFilePair,
    SequencingOptions, SequencingProgress, SequencingReport, SequencingTotals, SequencingWarning,
};
