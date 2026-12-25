//! Sequencing analysis module.
//!
//! Provides FASTQ parsing, quality metrics, and report generation.

pub mod accumulator;
mod consensus;
pub mod contig;
pub mod export;
pub mod histogram;
mod kit;
pub mod quality;
pub mod reference;
pub mod report;
pub mod shotgun;

use crate::analysis::alignment::{AlignmentConfig, AlignmentMode, SubstitutionMatrix};

// Puntuación tipo nanopore (minimap2 map-ont): los indels de 1 pb son el error más común.
const CONFIG: AlignmentConfig = AlignmentConfig {
    matrix: SubstitutionMatrix {
        match_score: 2,
        mismatch_score: -4,
        full: None,
    },
    gap_open: 4,
    gap_extend: 2,
    mode: AlignmentMode::SemiGlobal,
};

pub use accumulator::analyze_paired_paths;
pub use export::{contigs_note, contigs_to_fasta, cycles_to_csv, to_markdown, variants_to_csv};
pub use report::{
    CycleMetrics, FileConsensus, FileSummary, Histogram, LibraryKind, MAX_TRACKED_CYCLES,
    SequencingFilePair, SequencingOptions, SequencingProgress, SequencingReport, SequencingTotals,
    SequencingWarning, display_names, empty_reads_text, mixed_technologies_text,
    multiple_samples_text, no_quality_text, suspected_phred64_text,
};
pub use shotgun::{ShotgunReference, analyze_shotgun, consensus_sequence, contig_sequence};
