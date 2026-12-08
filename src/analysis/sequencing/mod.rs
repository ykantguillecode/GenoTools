//! Sequencing analysis module.
//!
//! Provides FASTQ parsing, quality metrics, and report generation.

pub mod accumulator;
mod consensus;
pub mod export;
pub mod histogram;
mod kit;
pub mod quality;
pub mod reference;
pub mod report;

pub use accumulator::analyze_paired_paths;
pub use export::{cycles_to_csv, to_markdown};
pub use report::{
    CycleMetrics, FileSummary, Histogram, MAX_TRACKED_CYCLES, SequencingFilePair,
    SequencingOptions, SequencingProgress, SequencingReport, SequencingTotals, SequencingWarning,
};
