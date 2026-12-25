//! Incremental accumulators for sequencing metrics.

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};

use crate::analysis::alignment;
use crate::analysis::iupac::reverse_complement;
use crate::analysis::sequencing::histogram::{GcHistogram, LengthHistogram, QualityHistogram};
use crate::analysis::sequencing::report::{FileConsensus, PairedConsensus, SequencingReadView};
use crate::analysis::sequencing::{
    CycleMetrics, FileSummary, Histogram, LibraryKind, MAX_TRACKED_CYCLES, SequencingOptions,
    SequencingProgress, SequencingReport, SequencingTotals, SequencingWarning, consensus,
};
use crate::formats::abi::{open_abi, read_base_calls};
use crate::formats::fastq::{FastqReader, FastqRecord, QualityEncoding, open_fastq};
use crate::formats::{ABI_EXTENSIONS, FASTQ_EXTENSIONS};

/// Counters of one file, turned into its `FileSummary`.
#[derive(Default)]
struct FileStats {
    reads: u64,
    bases: u64,
    gc: u64,
    /// A, C, G and T only: the GC denominator (N and IUPAC codes are not called bases).
    acgt: u64,
    n: u64,
    /// Bases with measured quality (all of them unless the file has no quality values).
    q_bases: u64,
    q20: u64,
    q30: u64,
    min_q: Option<u8>,
    max_q: u8,
    sum_error: f64,
    min_length: Option<usize>,
    max_length: usize,
    cycles: CycleStats,
}

/// Counters of one cycle. The quality histogram also gives the reads with measured quality.
#[derive(Clone)]
struct CycleCount {
    a: u64,
    c: u64,
    g: u64,
    t: u64,
    n: u64,
    other: u64,
    sum_error: f64,
    /// Q above 93 goes to the last bin.
    q_hist: [u32; 94],
}

impl Default for CycleCount {
    fn default() -> Self {
        Self {
            a: 0,
            c: 0,
            g: 0,
            t: 0,
            n: 0,
            other: 0,
            sum_error: 0.0,
            q_hist: [0; 94],
        }
    }
}

/// Per-cycle counters; grows with the longest read, up to `MAX_TRACKED_CYCLES`.
#[derive(Default)]
struct CycleStats(Vec<CycleCount>);

impl CycleStats {
    fn add(&mut self, i: usize, base: u8, q: u8, has_quality: bool) {
        if i >= MAX_TRACKED_CYCLES {
            return;
        }
        if i >= self.0.len() {
            self.0.resize_with(i + 1, Default::default);
        }
        let c = &mut self.0[i];
        match base {
            b'A' => c.a += 1,
            b'C' => c.c += 1,
            b'G' => c.g += 1,
            b'T' => c.t += 1,
            b'N' => c.n += 1,
            _ => c.other += 1,
        }
        if has_quality {
            c.sum_error += super::quality::phred_to_error_prob(q);
            c.q_hist[usize::from(q.min(93))] += 1;
        }
    }

    fn merge(&mut self, other: &CycleStats) {
        if other.0.len() > self.0.len() {
            self.0.resize_with(other.0.len(), Default::default);
        }
        for (c, o) in self.0.iter_mut().zip(&other.0) {
            c.a += o.a;
            c.c += o.c;
            c.g += o.g;
            c.t += o.t;
            c.n += o.n;
            c.other += o.other;
            c.sum_error += o.sum_error;
            for (bin, &count) in c.q_hist.iter_mut().zip(&o.q_hist) {
                *bin += count;
            }
        }
    }

    fn metrics(&self) -> Vec<CycleMetrics> {
        self.0
            .iter()
            .enumerate()
            .map(|(i, c)| {
                let q_reads: u64 = c.q_hist.iter().map(|&n| u64::from(n)).sum();
                let error = c.sum_error / q_reads.max(1) as f64;
                // Smallest Q that reaches `percent` of the reads with quality.
                let quantile = |percent: u64| {
                    let rank = (q_reads * percent).div_ceil(100);
                    let mut seen = 0;
                    c.q_hist
                        .iter()
                        .position(|&n| {
                            seen += u64::from(n);
                            seen >= rank
                        })
                        .unwrap_or(0) as u8
                };
                CycleMetrics {
                    cycle: i + 1,
                    reads: c.a + c.c + c.g + c.t + c.n + c.other,
                    a: c.a,
                    c: c.c,
                    g: c.g,
                    t: c.t,
                    n: c.n,
                    other: c.other,
                    mean_q: if q_reads > 0 {
                        super::quality::error_prob_to_phred(error)
                    } else {
                        0.0
                    },
                    fidelity: if q_reads > 0 {
                        (1.0 - error) as f32
                    } else {
                        1.0
                    },
                    q_quantiles: (q_reads > 0).then(|| [10, 25, 50, 75, 90].map(quantile)),
                }
            })
            .collect()
    }
}

/// Phred+64 read as Phred+33 heuristic: at least this many bases with quality...
const PHRED64_MIN_BASES: u64 = 1000;
/// ...a minimum quality of at least this (Phred+64 Q0 reads as Q31)...
const PHRED64_MIN_Q: u8 = 31;
/// ...and a maximum above this (a real Phred+33 file rarely goes past Q50).
const PHRED64_MAX_Q: u8 = 50;

impl FileStats {
    fn suspected_phred64(&self) -> bool {
        self.q_bases >= PHRED64_MIN_BASES
            && self.min_q.is_some_and(|q| q >= PHRED64_MIN_Q)
            && self.max_q > PHRED64_MAX_Q
    }

    fn add(&mut self, sequence: &str, qualities: &[u8], has_quality: bool) {
        let len = sequence.len();
        self.reads += 1;
        self.bases += len as u64;
        self.min_length = Some(self.min_length.map_or(len, |m| m.min(len)));
        self.max_length = self.max_length.max(len);
        for &b in sequence.as_bytes() {
            match b.to_ascii_uppercase() {
                b'G' | b'C' => {
                    self.gc += 1;
                    self.acgt += 1;
                }
                b'A' | b'T' => self.acgt += 1,
                b'N' => self.n += 1,
                _ => {}
            }
        }
        if !has_quality {
            return;
        }
        for &q in qualities {
            self.q_bases += 1;
            self.min_q = Some(self.min_q.map_or(q, |m| m.min(q)));
            self.max_q = self.max_q.max(q);
            self.sum_error += super::quality::phred_to_error_prob(q);
            self.q20 += u64::from(q >= 20);
            self.q30 += u64::from(q >= 30);
        }
    }

    fn summary(&self, path: &Path) -> FileSummary {
        let bases = self.bases as f64;
        let fraction = |count: u64| {
            if self.bases > 0 {
                count as f64 / bases
            } else {
                0.0
            }
        };
        let q_fraction = |count: u64| {
            if self.q_bases > 0 {
                count as f64 / self.q_bases as f64
            } else {
                0.0
            }
        };
        FileSummary {
            path: path.to_path_buf(),
            reads: self.reads,
            bases: self.bases,
            mean_length: if self.reads > 0 {
                bases / self.reads as f64
            } else {
                0.0
            },
            gc_fraction: if self.acgt > 0 {
                self.gc as f64 / self.acgt as f64
            } else {
                0.0
            },
            q30_fraction: q_fraction(self.q30),
            min_length: self.min_length.unwrap_or(0),
            max_length: self.max_length,
            n_fraction: fraction(self.n),
            q20_fraction: q_fraction(self.q20),
            mean_q: if self.q_bases > 0 {
                super::quality::error_prob_to_phred(self.sum_error / self.q_bases as f64)
            } else {
                0.0
            },
            no_quality: self.reads > 0 && self.q_bases == 0,
            cycles: Vec::new(),
        }
    }
}

/// Accumulates metrics across multiple FASTQ files.
pub struct SequencingAccumulator {
    // Global totals
    reads: u64,
    bases: u64,
    min_length: Option<usize>,
    max_length: usize,
    gc_count: u64,
    /// A, C, G and T bases (GC denominator).
    acgt_count: u64,
    n_count: u64,
    empty_reads: u64,
    /// Bases with measured quality (files without quality values do not count).
    q_bases: u64,
    q20_bases: u64,
    q30_bases: u64,
    sum_error_prob: f64,
    cycles: CycleStats,
    // Muestra de lecturas de cada archivo FASTQ (amplicón) para su consenso alineado
    file_samples: Vec<(PathBuf, u64, consensus::ReadSample)>,
    // Histograms
    quality_hist: QualityHistogram,
    length_hist: LengthHistogram,
    gc_hist: GcHistogram,
    // Per-file summaries
    file_summaries: Vec<FileSummary>,
    // Individual ABI reads with raw traces
    read_views: Vec<SequencingReadView>,
    // Warnings
    warnings: Vec<SequencingWarning>,
    // Options
    options: SequencingOptions,
    // Progress tracking
    bytes_processed: u64,
    total_bytes: u64,
    files_completed: usize,
    total_files: usize,
    current_phase: String,
}

impl SequencingAccumulator {
    pub fn new(options: SequencingOptions, paths: &[PathBuf]) -> Self {
        let total_bytes = paths
            .iter()
            .filter_map(|p| std::fs::metadata(p).ok())
            .map(|m| m.len())
            .sum();
        Self {
            reads: 0,
            bases: 0,
            min_length: None,
            max_length: 0,
            gc_count: 0,
            acgt_count: 0,
            n_count: 0,
            empty_reads: 0,
            q_bases: 0,
            q20_bases: 0,
            q30_bases: 0,
            sum_error_prob: 0.0,
            cycles: CycleStats::default(),
            file_samples: Vec::new(),
            quality_hist: QualityHistogram::new(),
            length_hist: LengthHistogram::new(10000),
            gc_hist: GcHistogram::new(),
            file_summaries: Vec::new(),
            read_views: Vec::new(),
            warnings: Vec::new(),
            options,
            bytes_processed: 0,
            total_bytes,
            files_completed: 0,
            total_files: paths.len(),
            current_phase: tr!("Reading", "Leyendo").to_string(),
        }
    }

    /// Pick the reader from the file extension.
    fn process_any(
        &mut self,
        path: &Path,
        cancel: &AtomicBool,
        progress: &mut dyn FnMut(SequencingProgress),
    ) -> Result<(), String> {
        let ext = crate::formats::lowercase_extension(path);

        match ext.as_str() {
            e if FASTQ_EXTENSIONS.contains(&e) => self.process_file(path, cancel, progress),
            e if ABI_EXTENSIONS.contains(&e) => self.process_abi_file(path, cancel, progress),
            _ => Err(trf!(
                "Unsupported format: .{ext}",
                "Formato no soportado: .{ext}"
            )),
        }
    }

    /// Process a single FASTQ file.
    pub fn process_file(
        &mut self,
        path: &Path,
        cancel: &AtomicBool,
        progress: &mut dyn FnMut(SequencingProgress),
    ) -> Result<(), String> {
        self.current_phase = tr!("Reading", "Leyendo").to_string();

        let reader = open_fastq(path).map_err(|e| {
            trf!(
                "Could not open {}: {}",
                "No se pudo abrir {}: {}",
                path.display(),
                e
            )
        })?;
        let mut fastq_reader = FastqReader::new(reader, self.options.quality_encoding);
        fastq_reader.set_path(path);

        let mut record = FastqRecord::default();
        let mut stats = FileStats::default();
        let mut sample = consensus::ReadSample::default();

        while fastq_reader
            .read_into(&mut record)
            .map_err(|e| e.to_string())?
        {
            if cancel.load(Ordering::Relaxed) {
                return Err(tr!("Cancelled", "Cancelado").to_string());
            }

            if record.sequence.is_empty() {
                self.empty_reads += 1;
                continue;
            }
            self.process_record(&record, true, &mut stats.cycles);
            if self.options.library == LibraryKind::Amplicon {
                sample.offer(&record.sequence, &record.qualities);
            }
            stats.add(&record.sequence, &record.qualities, true);
            let file_reads = stats.reads;

            // Report progress periodically
            if file_reads.is_multiple_of(10000) {
                progress(SequencingProgress {
                    files_completed: self.files_completed,
                    total_files: self.total_files,
                    bytes_processed: self.bytes_processed,
                    total_bytes: self.total_bytes,
                    reads_processed: self.reads,
                    phase: self.current_phase.clone(),
                });
            }
        }

        if self.options.quality_encoding == QualityEncoding::Phred33 && stats.suspected_phred64() {
            self.warnings.push(SequencingWarning::SuspectedPhred64 {
                file: path.to_path_buf(),
            });
        }
        self.push_file(&stats, path);
        if self.options.library == LibraryKind::Amplicon && stats.reads > 0 {
            self.file_samples
                .push((path.to_path_buf(), stats.reads, sample));
        }

        // On-disk size, so gzip input also ends at `total_bytes`.
        self.bytes_processed += std::fs::metadata(path).map_or(0, |m| m.len());
        self.files_completed += 1;
        Ok(())
    }

    /// Process a single ABI (Sanger) file.
    pub fn process_abi_file(
        &mut self,
        path: &Path,
        cancel: &AtomicBool,
        progress: &mut dyn FnMut(SequencingProgress),
    ) -> Result<(), String> {
        self.current_phase = tr!("Reading (ABI)", "Leyendo (ABI)").to_string();

        let mut dataset = open_abi(path).map_err(|e| {
            trf!(
                "Could not open {}: {}",
                "No se pudo abrir {}: {}",
                path.display(),
                e
            )
        })?;

        let (sequence, qualities, chromatogram) =
            read_base_calls(&mut *dataset, path).map_err(|e| {
                trf!(
                    "Error reading base calls: {e}",
                    "Error leyendo base calls: {e}"
                )
            })?;

        if cancel.load(Ordering::Relaxed) {
            return Err(tr!("Cancelled", "Cancelado").to_string());
        }

        // Process the single ABI record
        let record = FastqRecord {
            id: path
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("abi_record")
                .to_string(),
            description: String::new(),
            sequence,
            qualities,
        };

        // All Q0 (or no quality column) means the instrument gave no qualities, not bad bases.
        let has_quality = record.qualities.iter().any(|&q| q > 0);
        if !has_quality {
            self.warnings.push(SequencingWarning::NoQualityValues {
                file: path.to_path_buf(),
            });
        }
        let mut stats = FileStats::default();
        self.process_record(&record, has_quality, &mut stats.cycles);

        self.read_views.push(SequencingReadView {
            name: record.id.clone(),
            path: path.to_path_buf(),
            sequence: record.sequence.clone(),
            quality: record.qualities.clone(),
            chromatogram: (!chromatogram.base_positions.is_empty()).then_some(chromatogram),
        });

        stats.add(&record.sequence, &record.qualities, has_quality);
        self.push_file(&stats, path);

        self.bytes_processed += std::fs::metadata(path).map_or(0, |m| m.len());

        // Report progress
        progress(SequencingProgress {
            files_completed: self.files_completed,
            total_files: self.total_files,
            bytes_processed: self.bytes_processed,
            total_bytes: self.total_bytes,
            reads_processed: self.reads,
            phase: self.current_phase.clone(),
        });

        self.files_completed += 1;
        Ok(())
    }

    /// Adds the file to the per-cycle totals; with several files it also keeps its own series.
    fn push_file(&mut self, stats: &FileStats, path: &Path) {
        self.cycles.merge(&stats.cycles);
        let mut summary = stats.summary(path);
        if self.total_files > 1 {
            summary.cycles = stats.cycles.metrics();
        }
        self.file_summaries.push(summary);
    }

    fn process_record(&mut self, record: &FastqRecord, has_quality: bool, cycles: &mut CycleStats) {
        let len = record.sequence.len();
        self.reads += 1;
        self.bases += len as u64;
        self.min_length = Some(self.min_length.map_or(len, |m| m.min(len)));
        self.max_length = self.max_length.max(len);

        self.length_hist.add(len);

        // Count bases and quality
        let mut gc_in_read = 0u64;
        let mut acgt_in_read = 0u64;

        for (i, (&base, &q)) in record
            .sequence
            .as_bytes()
            .iter()
            .zip(record.qualities.iter())
            .enumerate()
        {
            // Base composition
            match base {
                b'C' | b'G' => {
                    self.gc_count += 1;
                    gc_in_read += 1;
                    acgt_in_read += 1;
                }
                b'A' | b'T' => acgt_in_read += 1,
                b'N' => self.n_count += 1,
                _ => {}
            }

            // Quality metrics (not measured when the file has no quality values)
            let p_err = crate::analysis::sequencing::quality::phred_to_error_prob(q);
            if has_quality {
                self.q_bases += 1;
                self.sum_error_prob += p_err;
                if q >= 20 {
                    self.q20_bases += 1;
                }
                if q >= 30 {
                    self.q30_bases += 1;
                }
                self.quality_hist.add(q);
            }

            cycles.add(i, base, q, has_quality);
        }

        self.acgt_count += acgt_in_read;
        // GC histogram per read (G+C over A+C+G+T; a read of only N has no GC)
        if acgt_in_read > 0 {
            let gc_pct = (gc_in_read as f64 / acgt_in_read as f64) * 100.0;
            self.gc_hist.add(gc_pct);
        }
    }

    /// Check if any reads exceeded MAX_TRACKED_CYCLES.
    fn check_cycle_limit(&mut self) {
        if self.empty_reads > 0 {
            self.warnings.push(SequencingWarning::EmptyReads {
                count: self.empty_reads,
            });
        }
        if self.max_length > MAX_TRACKED_CYCLES {
            self.warnings.push(SequencingWarning::CycleLimitExceeded {
                max_tracked: MAX_TRACKED_CYCLES,
                actual_max: self.max_length,
            });
        }
    }

    /// Build the final report.
    pub fn finalize(mut self) -> SequencingReport {
        self.current_phase = tr!("Computing", "Calculando").to_string();
        self.check_cycle_limit();

        let cycles = self.cycles.metrics();

        let mean_length = if self.reads > 0 {
            self.bases as f64 / self.reads as f64
        } else {
            0.0
        };
        let gc_fraction = if self.acgt_count > 0 {
            self.gc_count as f64 / self.acgt_count as f64
        } else {
            0.0
        };
        let n_fraction = if self.bases > 0 {
            self.n_count as f64 / self.bases as f64
        } else {
            0.0
        };
        let mean_q = if self.q_bases > 0 {
            super::quality::error_prob_to_phred(self.sum_error_prob / self.q_bases as f64)
        } else {
            0.0
        };
        let mean_fidelity = if self.q_bases > 0 {
            1.0 - self.sum_error_prob / self.q_bases as f64
        } else {
            1.0
        };
        let estimated_errors = self.sum_error_prob;

        let totals = SequencingTotals {
            reads: self.reads,
            bases: self.bases,
            min_length: self.min_length.unwrap_or(0),
            max_length: self.max_length,
            mean_length,
            gc_fraction,
            n_fraction,
            q20_fraction: if self.q_bases > 0 {
                self.q20_bases as f64 / self.q_bases as f64
            } else {
                0.0
            },
            q30_fraction: if self.q_bases > 0 {
                self.q30_bases as f64 / self.q_bases as f64
            } else {
                0.0
            },
            mean_q,
            mean_fidelity,
            estimated_errors,
        };

        let stem = |f: &FileSummary| {
            f.path
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or(tr!("Sequencing", "Secuenciación"))
                .to_string()
        };
        let dataset_name = match self.file_summaries.as_slice() {
            [] => tr!("Sequencing", "Secuenciación").to_string(),
            [only] => stem(only),
            [first, rest @ ..] => {
                let (name, more) = (stem(first), rest.len());
                trf!("{name} and {more} more", "{name} y {more} más")
            }
        };

        SequencingReport {
            dataset_name,
            files: self.file_summaries,
            totals,
            cycles,
            quality_histogram: Histogram {
                bins: self.quality_hist.bins.to_vec(),
                count: self.quality_hist.total,
            },
            length_histogram: Histogram {
                bins: self
                    .length_hist
                    .bins_1bp
                    .iter()
                    .copied()
                    .chain(self.length_hist.bins_10bp.iter().copied())
                    .collect(),
                count: self.length_hist.total,
            },
            gc_histogram: Histogram {
                bins: self.gc_hist.bins.to_vec(),
                count: self.gc_hist.total,
            },
            warnings: self.warnings,
            consensus: None,
            file_consensuses: Vec::new(),
            reads: self.read_views,
            paired_consensuses: Vec::new(),
            shotgun: None,
        }
    }
}

/// Analyze multiple sequencing files (FASTQ and/or ABI).
pub(super) fn analyze_paths(
    paths: &[PathBuf],
    options: &SequencingOptions,
    cancel: &AtomicBool,
    progress: &mut dyn FnMut(SequencingProgress),
) -> Result<SequencingReport, String> {
    let mut accumulator = SequencingAccumulator::new(options.clone(), paths);
    let mut skipped: Vec<(PathBuf, String)> = Vec::new();

    for path in paths {
        progress(SequencingProgress {
            files_completed: accumulator.files_completed,
            total_files: accumulator.total_files,
            bytes_processed: accumulator.bytes_processed,
            total_bytes: accumulator.total_bytes,
            reads_processed: accumulator.reads,
            phase: tr!("Reading", "Leyendo").to_string(),
        });

        let reads_before = accumulator.reads;
        if let Err(error) = accumulator.process_any(path, cancel, progress) {
            // Solo se omite un archivo que no aportó lecturas; uno roto a mitad ya cuenta en los totales.
            if cancel.load(Ordering::Relaxed) || accumulator.reads != reads_before {
                return Err(error);
            }
            skipped.push((path.clone(), error));
        }

        if cancel.load(Ordering::Relaxed) {
            return Err(tr!("Cancelled", "Cancelado").to_string());
        }
    }

    if accumulator.reads == 0
        && let Some((_, error)) = skipped.first()
    {
        return Err(error.clone());
    }

    progress(SequencingProgress {
        files_completed: accumulator.total_files,
        total_files: accumulator.total_files,
        bytes_processed: accumulator.total_bytes,
        total_bytes: accumulator.total_bytes,
        reads_processed: accumulator.reads,
        phase: tr!("Finishing", "Finalizando").to_string(),
    });

    let samples = std::mem::take(&mut accumulator.file_samples);
    let mut report = accumulator.finalize();
    report
        .warnings
        .extend(skipped.into_iter().map(|(path, error)| {
            // El aviso ya nombra el archivo: se quita el «archivo {ruta}: » del analizador.
            let reason = match error.split_once(&format!("{}: ", path.display())) {
                Some((_, rest)) => rest.to_string(),
                None => error,
            };
            SequencingWarning::FileSkipped { path, reason }
        }));
    // Una muestra y un consenso por archivo FASTQ; mezclarlos fabricaría un consenso que no es de ninguno.
    let many = samples.len() > 1;
    let file_count = samples.len();
    for (path, reads, sample) in samples {
        match consensus::aligned_consensus(sample, cancel) {
            None => return Err(tr!("Cancelled", "Cancelado").to_string()),
            Some(Ok(consensus)) => {
                // shortcut: sin archivo en el aviso, solo se emite con un archivo; con varios se ve en `reads_used`/`reads_sampled` de cada consenso.
                if !many && consensus.reads_used * 10 < consensus.reads_sampled * 9 {
                    report.warnings.push(SequencingWarning::ConsensusPartial {
                        used: consensus.reads_used,
                        sampled: consensus.reads_sampled,
                    });
                }
                report.file_consensuses.push(FileConsensus {
                    path,
                    reads,
                    consensus,
                });
            }
            Some(Err(reason)) => {
                let reason = if many {
                    let name = path.file_name().unwrap_or_default().to_string_lossy();
                    format!("{name}: {reason}")
                } else {
                    reason
                };
                report
                    .warnings
                    .push(SequencingWarning::ConsensusSkipped { reason });
            }
        }
    }
    if many {
        report
            .warnings
            .push(SequencingWarning::MultipleSamples { files: file_count });
    } else {
        report.consensus = report.file_consensuses.first().map(|f| f.consensus.clone());
    }
    Ok(report)
}

/// Analyze paired sequencing files and generate paired consensuses.
pub fn analyze_paired_paths(
    pairs: &[crate::analysis::sequencing::SequencingFilePair],
    options: &SequencingOptions,
    cancel: &AtomicBool,
    progress: &mut dyn FnMut(SequencingProgress),
) -> Result<SequencingReport, String> {
    // First, run the standard analysis on all files
    let all_paths: Vec<PathBuf> = pairs
        .iter()
        .flat_map(|p| {
            let mut v = vec![p.forward.clone()];
            if let Some(rev) = &p.reverse {
                v.push(rev.clone());
            }
            v
        })
        .collect();

    let mut report = analyze_paths(&all_paths, options, cancel, progress)?;

    // Now generate paired consensuses for each pair
    let mut paired_consensuses = Vec::new();

    for pair in pairs {
        if pair.is_paired
            && let Some(reverse_path) = &pair.reverse
        {
            let read_of = |path: &Path| report.reads.iter().find(|read| read.path == path);
            let skipped = report.warnings.iter().any(|warning| {
                matches!(warning, SequencingWarning::FileSkipped { path, .. }
                    if *path == pair.forward || path == reverse_path)
            });
            let result = match (read_of(&pair.forward), read_of(reverse_path)) {
                (Some(forward), Some(reverse)) => paired_consensus(forward, reverse, cancel),
                _ if skipped => Err(tr!(
                    "one of the files was skipped",
                    "se omitió uno de los dos archivos"
                )
                .to_owned()),
                (None, None) => merge_file_consensuses(
                    &report.file_consensuses,
                    &pair.forward,
                    reverse_path,
                    cancel,
                ),
                _ => Err(tr!(
                    "a pair needs two Sanger (.ab1/.abi) or two FASTQ files",
                    "una pareja necesita dos archivos Sanger (.ab1/.abi) o dos FASTQ"
                )
                .to_owned()),
            };
            match result {
                Ok(paired_consensus) => paired_consensuses.push(paired_consensus),
                Err(_) if cancel.load(Ordering::Relaxed) => {
                    return Err(tr!("Cancelled", "Cancelado").to_string());
                }
                Err(reason) => report.warnings.push(SequencingWarning::PairFailed {
                    forward: pair.forward.clone(),
                    reverse: reverse_path.clone(),
                    reason,
                }),
            }
        }
    }

    // The only two files were merged: "no combined consensus is built" would be false.
    if pairs.len() == 1 && paired_consensuses.iter().any(|p| p.from_consensus) {
        report
            .warnings
            .retain(|w| !matches!(w, SequencingWarning::MultipleSamples { .. }));
    }
    report.paired_consensuses = paired_consensuses;
    Ok(report)
}

const MOTT_CUTOFF: f64 = 0.05;
const MIN_TRIMMED_LEN: usize = 20;
/// Solape mínimo (columnas alineadas) y identidad mínima (%) para fusionar F y R.
const MIN_PAIR_OVERLAP: usize = 30;
const MIN_PAIR_IDENTITY: f32 = 80.0;

/// Tramo [inicio, fin) que conserva el recorte de Mott modificado (límite de error 0,05, como phred -trim_alt).
pub(super) fn mott_trim(quality: &[u8], cutoff: f64) -> (usize, usize) {
    let (mut start, mut sum, mut best) = (0, 0.0, 0.0);
    let mut kept = (0, 0);
    for (index, &q) in quality.iter().enumerate() {
        sum += cutoff - crate::analysis::sequencing::quality::phred_to_error_prob(q);
        if sum <= 0.0 {
            sum = 0.0;
            start = index + 1;
        } else if sum > best {
            best = sum;
            kept = (start, index + 1);
        }
    }
    kept
}

fn trimmed(read: &SequencingReadView) -> Result<(&str, Vec<f32>), String> {
    let (start, end) = mott_trim(&read.quality, MOTT_CUTOFF);
    if end - start < MIN_TRIMMED_LEN {
        return Err(trf!(
            "{}: fewer than 20 bases left after quality trimming",
            "{}: quedan menos de 20 bases tras el recorte por calidad",
            read.name
        ));
    }
    let quality = read.quality[start..end].iter().map(|&q| f32::from(q));
    Ok((&read.sequence[start..end], quality.collect()))
}

fn paired_consensus(
    forward: &SequencingReadView,
    reverse: &SequencingReadView,
    cancel: &AtomicBool,
) -> Result<PairedConsensus, String> {
    if forward.sequence == reverse.sequence {
        return Err(tr!(
            "both files contain the same read",
            "los dos archivos contienen la misma lectura"
        )
        .to_owned());
    }
    let (forward_seq, forward_quality) = trimmed(forward)?;
    let (reverse_seq, reverse_quality) = trimmed(reverse)?;
    merge_pair(
        format!("{} + {}", forward.name, reverse.name),
        (forward_seq, &forward_quality),
        (reverse_seq, &reverse_quality),
        cancel,
    )
}

/// Merges the per-file consensuses of a FASTQ pair; their ends are already trimmed by support.
fn merge_file_consensuses(
    files: &[FileConsensus],
    forward: &Path,
    reverse: &Path,
    cancel: &AtomicBool,
) -> Result<PairedConsensus, String> {
    let of = |path: &Path| files.iter().find(|f| f.path == path).map(|f| &f.consensus);
    let (Some(f), Some(r)) = (of(forward), of(reverse)) else {
        return Err(tr!(
            "one of the files has no consensus",
            "uno de los dos archivos no tiene consenso"
        )
        .to_owned());
    };
    let file_name = |p: &Path| {
        p.file_name()
            .unwrap_or_default()
            .to_string_lossy()
            .into_owned()
    };
    let name = format!("{} + {}", file_name(forward), file_name(reverse));
    let merge = |seq: &str, quality: &[f32]| {
        merge_pair(
            name.clone(),
            (&f.sequence, &f.quality),
            (seq, quality),
            cancel,
        )
    };
    let merged = merge(&r.sequence, &r.quality).or_else(|error| {
        // Non-directional libraries: R2 may already be on the forward strand.
        let flipped = reverse_complement(&r.sequence, false);
        let quality: Vec<f32> = r.quality.iter().rev().copied().collect();
        merge(&flipped, &quality).map_err(|_| error)
    })?;
    Ok(PairedConsensus {
        from_consensus: true,
        ..merged
    })
}

/// Aligns F against the reverse complement of R and merges them.
fn merge_pair(
    name: String,
    (forward_seq, forward_quality): (&str, &[f32]),
    (reverse_seq, reverse_quality): (&str, &[f32]),
    cancel: &AtomicBool,
) -> Result<PairedConsensus, String> {
    let reverse_quality: Vec<f32> = reverse_quality.iter().rev().copied().collect();
    let reverse_complement_seq = reverse_complement(reverse_seq, false);

    // Semiglobal: F and R are only expected to share an end, not to align end to end.
    let config = alignment::AlignmentConfig {
        mode: alignment::AlignmentMode::SemiGlobal,
        ..alignment::AlignmentConfig::default()
    };
    let alignment = alignment::align_pairwise_cancellable(
        forward_seq,
        &reverse_complement_seq,
        &config,
        cancel,
    )
    .ok_or(tr!("Alignment cancelled", "Alineamiento cancelado"))?;

    let overlap = alignment.aligned_len();
    let identity = alignment.identity;
    if overlap < MIN_PAIR_OVERLAP || identity < MIN_PAIR_IDENTITY {
        return Err(trf!(
            "forward and reverse reads do not overlap enough ({} bp, {:.0} % identity; at least {} bp and {:.0} % required)",
            "las lecturas directa e inversa no solapan lo suficiente ({} pb, {:.0} % de identidad; se exigen al menos {} pb y {:.0} %)",
            overlap,
            identity,
            MIN_PAIR_OVERLAP,
            MIN_PAIR_IDENTITY
        ));
    }

    let (sequence, quality, coverage, discrepancies) = build_paired_consensus(
        forward_seq,
        forward_quality,
        &reverse_complement_seq,
        &reverse_quality,
        &alignment,
    );

    Ok(PairedConsensus {
        name,
        sequence,
        quality,
        coverage,
        discrepancies,
        overlap_start: alignment.query_start + alignment.target_start,
        overlap_len: overlap,
        overlap_identity: identity,
        from_consensus: false,
    })
}

/// Consenso de F y R complementaria inversa. Devuelve secuencia, calidad, cobertura y nº de
/// discrepancias (mismatches y huecos) dentro del solape.
fn build_paired_consensus(
    fwd_seq: &str,
    fwd_qual: &[f32],
    rev_seq: &str,
    rev_qual: &[f32],
    alignment: &alignment::Alignment,
) -> (String, Vec<f32>, Vec<usize>, usize) {
    let mut seq = String::new();
    let mut qual = Vec::new();
    let mut cov = Vec::new();
    let mut discrepancies = 0;
    let q_at = |qualities: &[f32], pos: usize| qualities.get(pos).copied().unwrap_or(0.0);
    let (fwd_bytes, rev_bytes) = (fwd_seq.as_bytes(), rev_seq.as_bytes());

    // Prefijos no solapados de ambas lecturas (en semiglobal solo uno suele ser no vacío).
    for (pos, &b) in fwd_bytes.iter().enumerate().take(alignment.query_start) {
        seq.push(b as char);
        qual.push(q_at(fwd_qual, pos));
        cov.push(1);
    }
    for (pos, &b) in rev_bytes.iter().enumerate().take(alignment.target_start) {
        seq.push(b as char);
        qual.push(q_at(rev_qual, pos));
        cov.push(1);
    }

    let mut fwd_pos = alignment.query_start;
    let mut rev_pos = alignment.target_start;
    for (&q_char, &t_char) in alignment
        .query_aligned
        .as_bytes()
        .iter()
        .zip(alignment.target_aligned.as_bytes())
    {
        match (q_char != b'-', t_char != b'-') {
            (true, true) => {
                let (fwd_q, rev_q) = (q_at(fwd_qual, fwd_pos), q_at(rev_qual, rev_pos));
                if q_char != t_char {
                    discrepancies += 1;
                }
                // Gana la base de mayor calidad; la discrepancia se cuenta, no se penaliza.
                if fwd_q >= rev_q {
                    seq.push(q_char as char);
                    qual.push(fwd_q);
                } else {
                    seq.push(t_char as char);
                    qual.push(rev_q);
                }
                cov.push(2);
                fwd_pos += 1;
                rev_pos += 1;
            }
            (true, false) => {
                discrepancies += 1;
                seq.push(q_char as char);
                qual.push(q_at(fwd_qual, fwd_pos));
                cov.push(1);
                fwd_pos += 1;
            }
            (false, true) => {
                discrepancies += 1;
                seq.push(t_char as char);
                qual.push(q_at(rev_qual, rev_pos));
                cov.push(1);
                rev_pos += 1;
            }
            (false, false) => {}
        }
    }

    // Colas no solapadas.
    for (pos, &b) in fwd_bytes.iter().enumerate().skip(fwd_pos) {
        seq.push(b as char);
        qual.push(q_at(fwd_qual, pos));
        cov.push(1);
    }
    for (pos, &b) in rev_bytes.iter().enumerate().skip(rev_pos) {
        seq.push(b as char);
        qual.push(q_at(rev_qual, pos));
        cov.push(1);
    }
    (seq, qual, cov, discrepancies)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::fixtures::random_dna;
    use flate2::Compression;
    use flate2::write::GzEncoder;
    use std::io::Write;

    const FASTQ: &str = concat!(
        "@read1\n",
        "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
        "+\n",
        "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n",
        "@read2\n",
        "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
        "+\n",
        "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n",
    );

    fn temporary_path(name: &str) -> PathBuf {
        std::env::temp_dir().join(format!("salas-sequencing-{}-{name}", std::process::id()))
    }

    fn analyze_one(path: &Path) -> Result<SequencingReport, Box<dyn std::error::Error>> {
        let paths = vec![path.to_path_buf()];
        let options = SequencingOptions::default();
        let cancel = AtomicBool::new(false);
        let mut progress = |_progress: SequencingProgress| {};

        analyze_paths(&paths, &options, &cancel, &mut progress)
            .map_err(|error| std::io::Error::new(std::io::ErrorKind::InvalidData, error).into())
    }

    fn assert_two_60_base_reads(report: &SequencingReport) {
        assert_eq!(report.totals.reads, 2);
        assert_eq!(report.totals.bases, 120);
        assert_eq!(report.files.len(), 1);
        assert!(!report.cycles.is_empty());
    }

    #[test]
    fn analyzes_fastq_file() -> Result<(), Box<dyn std::error::Error>> {
        let path = temporary_path("reads.fastq");
        std::fs::write(&path, FASTQ)?;

        let result = analyze_one(&path);
        let _ = std::fs::remove_file(&path);

        assert_two_60_base_reads(&result?);
        Ok(())
    }

    #[test]
    fn zero_length_reads_are_counted_not_fatal() -> Result<(), Box<dyn std::error::Error>> {
        let path = temporary_path("empty-reads.fastq");
        std::fs::write(&path, format!("@empty\n\n+\n\n{FASTQ}"))?;
        let result = analyze_one(&path);
        let _ = std::fs::remove_file(&path);
        let report = result?;
        assert_two_60_base_reads(&report);
        assert_eq!(report.totals.min_length, 60);
        assert!(matches!(
            report.warnings[..],
            [SequencingWarning::EmptyReads { count: 1 }]
        ));
        Ok(())
    }

    #[test]
    #[ignore = "needs /home/guille/Proyectos/secuencias_probar"]
    fn real_lowercase_ab1_gc_matches_file() {
        let path = PathBuf::from("/home/guille/Proyectos/secuencias_probar/sanger/no_smpl1.ab1");
        assert!(path.exists());
        let mut dataset = open_abi(&path).unwrap();
        let (sequence, _, _) = read_base_calls(&mut *dataset, &path).unwrap();
        let gc = sequence
            .bytes()
            .filter(|b| matches!(b, b'G' | b'C'))
            .count();
        assert!(gc > 0);
        let report = analyze_one(&path).unwrap();
        let acgt = sequence.bytes().filter(|b| b"ACGT".contains(b)).count();
        let expected = gc as f64 / acgt as f64;
        assert!((report.totals.gc_fraction - expected).abs() < 1e-9);
        let other: u64 = report.cycles.iter().map(|c| c.other).sum();
        let iupac = sequence.bytes().filter(|b| !b"ACGTN".contains(b)).count() as u64;
        assert!(other <= iupac, "other {other} > iupac {iupac}");
    }

    fn temp_fastq(
        name: &str,
        content: &str,
    ) -> Result<SequencingReport, Box<dyn std::error::Error>> {
        let path = temporary_path(name);
        std::fs::write(&path, content)?;
        let result = analyze_one(&path);
        let _ = std::fs::remove_file(&path);
        result
    }

    /// `reads` reads of 100 bases, every quality character `qual`.
    fn uniform_fastq(reads: usize, qual: char) -> String {
        let (seq, q) = ("ACGT".repeat(25), qual.to_string().repeat(100));
        (0..reads)
            .map(|i| format!("@r{i}\n{seq}\n+\n{q}\n"))
            .collect()
    }

    #[test]
    fn all_zero_quality_warns() {
        let mut stats = FileStats::default();
        stats.add("ACGTN", &[0; 5], false);
        let summary = stats.summary(Path::new("x.ab1"));
        assert!(summary.no_quality);
        assert_eq!((summary.q30_fraction, summary.mean_q), (0.0, 0.0));
        assert_eq!(summary.bases, 5);
        // N is not a called base: GC = 2 / 4.
        assert!((summary.gc_fraction - 0.5).abs() < 1e-9);

        let mut acc = SequencingAccumulator::new(SequencingOptions::default(), &[]);
        let record = FastqRecord {
            id: "r".into(),
            description: String::new(),
            sequence: "ACGT".into(),
            qualities: vec![0; 4],
        };
        let mut cycles = CycleStats::default();
        acc.process_record(&record, false, &mut cycles);
        acc.cycles.merge(&cycles);
        let report = acc.finalize();
        assert_eq!(report.totals.bases, 4);
        assert_eq!(report.totals.q20_fraction, 0.0);
        assert_eq!(report.quality_histogram.count, 0);
        assert_eq!(report.cycles[0].reads, 1);
    }

    #[test]
    #[ignore = "needs /home/guille/Proyectos/secuencias_probar"]
    fn real_310_ab1_has_no_quality() {
        let path = PathBuf::from("/home/guille/Proyectos/secuencias_probar/sanger/310.ab1");
        assert!(path.exists());
        let report = analyze_one(&path).unwrap();
        assert!(report.files[0].no_quality);
        assert!(!report.has_quality());
        assert!(
            report
                .warnings
                .iter()
                .any(|w| matches!(w, SequencingWarning::NoQualityValues { .. }))
        );
    }

    #[test]
    fn phred64_read_as_33_warns() -> Result<(), Box<dyn std::error::Error>> {
        // 'h' is Q40 in Phred+64 and Q71 read as Phred+33.
        let report = temp_fastq("phred64.fastq", &uniform_fastq(12, 'h'))?;
        assert!(
            report
                .warnings
                .iter()
                .any(|w| matches!(w, SequencingWarning::SuspectedPhred64 { .. }))
        );
        Ok(())
    }

    #[test]
    fn chosen_phred64_does_not_warn() -> Result<(), Box<dyn std::error::Error>> {
        // '{' is Q59 in Phred+64.
        let path = temporary_path("chosen64.fastq");
        std::fs::write(&path, uniform_fastq(12, '{'))?;
        let options = SequencingOptions {
            quality_encoding: QualityEncoding::Phred64,
            ..Default::default()
        };
        let cancel = AtomicBool::new(false);
        let report = analyze_paths(std::slice::from_ref(&path), &options, &cancel, &mut |_| {});
        let _ = std::fs::remove_file(&path);
        assert!(report?.warnings.is_empty());
        Ok(())
    }

    #[test]
    fn n50_is_hidden_for_a_single_read() -> Result<(), Box<dyn std::error::Error>> {
        let read = |i| format!("@r{i}\n{}\n+\n{}\n", "A".repeat(1500), "I".repeat(1500));
        assert!(!temp_fastq("one-long.fastq", &read(0))?.show_read_n50());
        assert!(temp_fastq("two-long.fastq", &(read(0) + &read(1)))?.show_read_n50());
        Ok(())
    }

    #[test]
    fn identical_pair_is_reported_as_duplicate() {
        let mut state = 0x1234_5678_9ABC_DEF1;
        let read = sanger_read("f", random_dna(&mut state, 300));
        let error = paired_consensus(&read, &read, &AtomicBool::new(false)).unwrap_err();
        assert!(error.contains("same read"), "{error}");
    }

    #[test]
    fn normal_phred33_does_not_warn_phred64() -> Result<(), Box<dyn std::error::Error>> {
        // Q2 ('#') to Q40 ('I'), enough bases.
        let seq = "ACGT".repeat(25);
        let qual: String = (0..100).map(|i| (b'#' + (i % 39) as u8) as char).collect();
        let content: String = (0..12)
            .map(|i| format!("@r{i}\n{seq}\n+\n{qual}\n"))
            .collect();
        let report = temp_fastq("phred33.fastq", &content)?;
        assert!(
            !report
                .warnings
                .iter()
                .any(|w| matches!(w, SequencingWarning::SuspectedPhred64 { .. }))
        );
        Ok(())
    }

    #[test]
    fn gc_ignores_n_in_the_denominator() -> Result<(), Box<dyn std::error::Error>> {
        let report = temp_fastq("gc-n.fastq", "@r\nGGNNNNNNCC\n+\nIIIIIIIIII\n")?;
        assert!((report.totals.gc_fraction - 1.0).abs() < 1e-9);
        assert!((report.files[0].gc_fraction - 1.0).abs() < 1e-9);
        assert_eq!(report.gc_histogram.bins[100], 1);
        Ok(())
    }

    /// Dos archivos FASTQ de amplicón, cada uno con 6 copias de su plantilla.
    fn two_template_report() -> Result<(SequencingReport, [String; 2]), Box<dyn std::error::Error>>
    {
        let mut state = 0x1234_5678_9ABC_DEF1;
        let templates = [random_dna(&mut state, 100), random_dna(&mut state, 100)];
        let mut paths = Vec::new();
        for (i, template) in templates.iter().enumerate() {
            let path = temporary_path(&format!("sample{i}.fastq"));
            let fastq: String = (0..6)
                .map(|_| format!("@r\n{template}\n+\n{}\n", "I".repeat(100)))
                .collect();
            std::fs::write(&path, fastq)?;
            paths.push(path);
        }
        let result = analyze_paths(
            &paths,
            &SequencingOptions::default(),
            &AtomicBool::new(false),
            &mut |_| {},
        );
        for path in &paths {
            let _ = std::fs::remove_file(path);
        }
        Ok((result?, templates))
    }

    #[test]
    fn two_amplicon_files_give_two_consensuses() -> Result<(), Box<dyn std::error::Error>> {
        let (report, templates) = two_template_report()?;

        assert!(report.consensus.is_none());
        assert_eq!(report.file_consensuses.len(), 2);
        for (file, template) in report.file_consensuses.iter().zip(&templates) {
            assert_eq!(&file.consensus.sequence, template);
            assert_eq!(file.reads, 6);
        }
        assert!(
            report
                .warnings
                .iter()
                .any(|w| matches!(w, SequencingWarning::MultipleSamples { files: 2 }))
        );
        assert!(report.dataset_name.contains("sample0") && report.dataset_name.contains('1'));
        let q30 = &report.files[0];
        assert_eq!((q30.min_length, q30.max_length), (100, 100));
        assert!((q30.q30_fraction - 1.0).abs() < 1e-9);
        Ok(())
    }

    #[test]
    fn single_file_keeps_global_consensus() -> Result<(), Box<dyn std::error::Error>> {
        let read = random_dna(&mut 0x77, 100);
        let report = analyze_reads("single.fastq", &[read.clone(), read.clone(), read.clone()])?;

        let global = report.consensus.as_ref().ok_or("no consensus")?;
        assert_eq!(global.sequence, read);
        assert_eq!(report.file_consensuses.len(), 1);
        assert_eq!(report.file_consensuses[0].consensus.sequence, read);
        assert!(
            !report
                .warnings
                .iter()
                .any(|w| matches!(w, SequencingWarning::MultipleSamples { .. }))
        );
        Ok(())
    }

    #[test]
    fn old_report_json_without_file_consensuses_loads() -> Result<(), Box<dyn std::error::Error>> {
        let (report, _) = two_template_report()?;
        let mut json = serde_json::to_value(&report)?;
        let object = json.as_object_mut().ok_or("not an object")?;
        object.remove("file_consensuses").ok_or("no field")?;
        for file in object["files"].as_array_mut().ok_or("no files")? {
            file.as_object_mut().ok_or("file")?.remove("mean_q");
        }
        let old: SequencingReport = serde_json::from_value(json)?;
        assert!(old.file_consensuses.is_empty());
        assert_eq!(old.files[0].mean_q, 0.0);
        Ok(())
    }

    #[test]
    fn analyzes_gzipped_fastq_file() -> Result<(), Box<dyn std::error::Error>> {
        let path = temporary_path("reads.fastq.gz");
        let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
        encoder.write_all(FASTQ.as_bytes())?;
        std::fs::write(&path, encoder.finish()?)?;

        let result = analyze_one(&path);
        let _ = std::fs::remove_file(&path);

        assert_two_60_base_reads(&result?);
        Ok(())
    }

    #[test]
    fn consensus_quality_averages_error_per_cycle() -> Result<(), Box<dyn std::error::Error>> {
        let path = temporary_path("mean-quality.fastq");
        // Q40 and Q20 reads; the second one is shorter.
        std::fs::write(&path, "@a\nACGT\n+\nIIII\n@b\nAC\n+\n55\n")?;

        let result = analyze_one(&path);
        let _ = std::fs::remove_file(&path);

        let consensus = result?.consensus.ok_or("no consensus")?;
        // Mean error of Q40 and Q20 is 0.00505 (Q22.97), not the Q30 arithmetic mean.
        let expected = [22.97, 22.97, 40.0, 40.0];
        for (q, e) in consensus.quality.iter().zip(expected) {
            assert!((q - e).abs() < 0.05, "{:?}", consensus.quality);
        }
        Ok(())
    }

    fn analyze_reads(
        name: &str,
        reads: &[String],
    ) -> Result<SequencingReport, Box<dyn std::error::Error>> {
        let path = temporary_path(name);
        let fastq: String = reads
            .iter()
            .map(|read| format!("@r\n{read}\n+\n{}\n", "0".repeat(read.len())))
            .collect();
        std::fs::write(&path, fastq)?;

        let result = analyze_one(&path);
        let _ = std::fs::remove_file(&path);
        result
    }

    #[test]
    fn aligned_consensus_recovers_the_template() -> Result<(), Box<dyn std::error::Error>> {
        let mut state = 0x9E37_79B9_7F4A_7C15;
        let template = random_dna(&mut state, 120);
        let mut reads: Vec<String> = (0..22)
            .map(|i| {
                let mut read = template.clone().into_bytes();
                let substituted = (i * 13 + 5) % 120;
                read[substituted] = if read[substituted] == b'A' {
                    b'C'
                } else {
                    b'A'
                };
                read.remove((i * 7 + 3) % 120);
                read.insert((i * 11 + 1) % 119, b'G');
                let mut read: String = read.into_iter().map(char::from).collect();
                if i % 5 == 4 {
                    read = read[10..90].to_string();
                }
                if i % 3 == 2 {
                    read = reverse_complement(&read, false);
                }
                read
            })
            .collect();
        reads.push(format!(
            "{template}{}",
            reverse_complement(&template, false)
        ));
        reads.push(random_dna(&mut state, 120));
        reads.push(random_dna(&mut state, 120));

        let report = analyze_reads("aligned.fastq", &reads)?;

        let consensus = report.consensus.ok_or("no consensus")?;
        assert_eq!(consensus.sequence, template);
        assert_eq!(consensus.reads_used, 23);
        assert_eq!(consensus.reads_sampled, 25);
        assert!(report.warnings.is_empty(), "{:?}", report.warnings);
        let length = consensus.sequence.len();
        assert_eq!(consensus.quality.len(), length);
        assert_eq!(consensus.confidence.len(), length);
        assert_eq!(consensus.coverage.len(), length);
        assert_eq!(consensus.ambiguities.len(), length);
        Ok(())
    }

    #[test]
    fn unrelated_reads_give_no_consensus() -> Result<(), Box<dyn std::error::Error>> {
        let mut state = 0x9E37_79B9_7F4A_7C15;
        let reads: Vec<String> = (0..8).map(|_| random_dna(&mut state, 80)).collect();

        let report = analyze_reads("unrelated.fastq", &reads)?;

        assert!(report.consensus.is_none());
        assert!(matches!(
            &report.warnings[..],
            [SequencingWarning::ConsensusSkipped { reason }] if reason.contains('8')
        ));
        Ok(())
    }

    #[test]
    fn reads_longer_than_the_limit_are_not_sampled() -> Result<(), Box<dyn std::error::Error>> {
        let read = "A".repeat(consensus::MAX_READ_LEN + 1);

        let report = analyze_reads("long.fastq", &[read.clone(), read])?;

        assert!(report.consensus.is_none());
        assert!(matches!(
            report.warnings[..],
            [SequencingWarning::ConsensusSkipped { .. }]
        ));
        Ok(())
    }

    #[test]
    fn abi_run_has_no_run_level_consensus() -> Result<(), Box<dyn std::error::Error>> {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/fixtures/ab1/A_forward.ab1");

        let report = analyze_one(&path)?;

        assert!(report.consensus.is_none());
        assert_eq!(report.reads.len(), 1);
        Ok(())
    }

    #[test]
    fn processed_bytes_match_the_file_size_on_disk() -> Result<(), Box<dyn std::error::Error>> {
        let path = temporary_path("bytes.fastq.gz");
        let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
        encoder.write_all(FASTQ.as_bytes())?;
        std::fs::write(&path, encoder.finish()?)?;
        let abi = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/fixtures/ab1/A_forward.ab1");
        let paths = [path.clone(), abi];

        let mut accumulator = SequencingAccumulator::new(SequencingOptions::default(), &paths);
        let cancel = AtomicBool::new(false);
        for input in &paths {
            accumulator.process_any(input, &cancel, &mut |_| {})?;
        }
        let _ = std::fs::remove_file(&path);

        assert!(accumulator.total_bytes > 0);
        assert_eq!(accumulator.bytes_processed, accumulator.total_bytes);
        Ok(())
    }

    fn analyze_with_bad_file(
        name: &str,
        bad: &str,
    ) -> Result<SequencingReport, Box<dyn std::error::Error>> {
        let paths = [
            temporary_path(&format!("{name}-bad.fastq")),
            temporary_path(&format!("{name}-good.fastq")),
        ];
        std::fs::write(&paths[0], bad)?;
        std::fs::write(&paths[1], FASTQ)?;

        let result = analyze_paths(
            &paths,
            &SequencingOptions::default(),
            &AtomicBool::new(false),
            &mut |_| {},
        );
        for path in &paths {
            let _ = std::fs::remove_file(path);
        }
        Ok(result?)
    }

    fn assert_one_skipped_file(report: &SequencingReport) {
        assert_eq!(report.totals.reads, 2);
        let skipped = report
            .warnings
            .iter()
            .filter(|w| matches!(w, SequencingWarning::FileSkipped { .. }));
        assert_eq!(skipped.count(), 1);
        let directory = std::env::temp_dir().display().to_string();
        assert!(!report.warnings.iter().any(|w| matches!(w,
            SequencingWarning::FileSkipped { reason, .. } if reason.contains(&directory))));
    }

    #[test]
    fn an_empty_file_is_skipped_with_a_warning() -> Result<(), Box<dyn std::error::Error>> {
        assert_one_skipped_file(&analyze_with_bad_file("empty", "")?);
        Ok(())
    }

    #[test]
    fn a_corrupt_first_record_is_skipped() -> Result<(), Box<dyn std::error::Error>> {
        assert_one_skipped_file(&analyze_with_bad_file("corrupt", "not a fastq\n")?);
        Ok(())
    }

    #[test]
    fn only_bad_files_still_fail() -> Result<(), Box<dyn std::error::Error>> {
        let path = temporary_path("only-bad.fastq");
        std::fs::write(&path, "")?;

        let result = analyze_one(&path);
        let _ = std::fs::remove_file(&path);

        assert!(result.is_err());
        Ok(())
    }

    #[test]
    fn mixed_abi_and_fastq_runs_build_the_fastq_consensus() -> Result<(), Box<dyn std::error::Error>>
    {
        let template = random_dna(&mut 0x9E37_79B9_7F4A_7C15, 120);
        let fastq = temporary_path("mixed.fastq");
        std::fs::write(
            &fastq,
            format!("@r\n{template}\n+\n{}\n", "0".repeat(120)).repeat(20),
        )?;
        let abi = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/fixtures/ab1/A_forward.ab1");

        let result = analyze_paths(
            &[abi, fastq.clone()],
            &SequencingOptions::default(),
            &AtomicBool::new(false),
            &mut |_| {},
        );
        let _ = std::fs::remove_file(&fastq);

        let consensus = result?.consensus.ok_or("no consensus")?;
        assert_eq!(consensus.length, 120);
        Ok(())
    }

    #[test]
    fn mott_trim_keeps_the_good_stretch() {
        let mut quality = vec![5, 5];
        quality.extend([40; 30]);
        quality.extend([5, 5]);

        assert_eq!(mott_trim(&quality, 0.05), (2, 32));
        assert_eq!(mott_trim(&[0; 10], 0.05), (0, 0));
    }

    fn sanger_read(name: &str, sequence: String) -> SequencingReadView {
        SequencingReadView {
            name: name.to_owned(),
            path: PathBuf::new(),
            quality: vec![40; sequence.len()],
            sequence,
            chromatogram: None,
        }
    }

    /// Runs a FASTQ pair, each file holding 6 copies of its read.
    fn paired_fastq(name: &str, reads: [&str; 2]) -> Result<SequencingReport, String> {
        let paths = [1, 2].map(|i| temporary_path(&format!("{name}_R{i}.fastq")));
        for (path, read) in paths.iter().zip(reads) {
            let q = "I".repeat(read.len());
            let fastq: String = (0..6).map(|_| format!("@r\n{read}\n+\n{q}\n")).collect();
            std::fs::write(path, fastq).map_err(|e| e.to_string())?;
        }
        let pair = crate::analysis::sequencing::SequencingFilePair::paired(
            paths[0].clone(),
            paths[1].clone(),
        );
        let report = analyze_paired_paths(
            &[pair],
            &SequencingOptions::default(),
            &AtomicBool::new(false),
            &mut |_| {},
        );
        for path in &paths {
            let _ = std::fs::remove_file(path);
        }
        report
    }

    fn assert_merged(report: &SequencingReport, template: &str) {
        let merged = &report.paired_consensuses[0];
        assert_eq!(merged.sequence, template);
        assert!(merged.from_consensus);
        assert!(!report.warnings.iter().any(|w| matches!(
            w,
            SequencingWarning::MultipleSamples { .. } | SequencingWarning::PairFailed { .. }
        )));
    }

    #[test]
    fn paired_fastq_consensuses_merge() -> Result<(), String> {
        let template = random_dna(&mut 0x0DDB_1A5E_5BAD_5EED, 300);
        let r2 = reverse_complement(&template[100..], false);
        let report = paired_fastq("merge", [&template[..200], &r2])?;
        assert_merged(&report, &template);
        Ok(())
    }

    #[test]
    fn paired_fastq_same_orientation_merges() -> Result<(), String> {
        let template = random_dna(&mut 0x0DDB_1A5E_5BAD_5EED, 300);
        let report = paired_fastq("same", [&template[..200], &template[100..]])?;
        assert_merged(&report, &template);
        Ok(())
    }

    #[test]
    fn paired_fastq_without_overlap_warns() -> Result<(), String> {
        let mut state = 0x1234_5678_9ABC_DEF1;
        let (a, b) = (random_dna(&mut state, 150), random_dna(&mut state, 150));
        let report = paired_fastq("apart", [&a, &b])?;
        assert!(report.paired_consensuses.is_empty());
        assert!(report.warnings.iter().any(|w| matches!(
            w,
            SequencingWarning::PairFailed { reason, .. } if reason.contains("do not overlap")
        )));
        Ok(())
    }

    #[test]
    fn non_overlapping_pair_fails() {
        let mut state = 0x1234_5678_9ABC_DEF1;
        let forward = sanger_read("f", random_dna(&mut state, 300));
        let reverse = sanger_read("r", random_dna(&mut state, 300));
        assert!(paired_consensus(&forward, &reverse, &AtomicBool::new(false)).is_err());
    }

    #[test]
    fn short_overlap_recovers_template() -> Result<(), String> {
        let mut state = 0x0DDB_1A5E_5BAD_5EED;
        let template = random_dna(&mut state, 700);
        let forward = sanger_read("f", template[..400].to_owned());
        let reverse = sanger_read("r", reverse_complement(&template[340..], false));
        let consensus = paired_consensus(&forward, &reverse, &AtomicBool::new(false))?;
        assert_eq!(consensus.sequence, template);
        assert_eq!(consensus.discrepancies, 0);
        assert_eq!(consensus.overlap_start, 340);
        Ok(())
    }

    #[test]
    fn one_mismatch_counts_as_one_discrepancy() -> Result<(), String> {
        let mut state = 0xFEED_FACE_CAFE_BEEF;
        let template = random_dna(&mut state, 200);
        let mut flipped = template[100..].to_owned();
        flipped.replace_range(10..11, if &flipped[10..11] == "A" { "C" } else { "A" });
        let forward = sanger_read("f", template[..150].to_owned());
        let reverse = sanger_read("r", reverse_complement(&flipped, false));
        let consensus = paired_consensus(&forward, &reverse, &AtomicBool::new(false))?;
        assert_eq!(consensus.discrepancies, 1);
        Ok(())
    }

    #[test]
    fn paired_reads_keep_iupac_calls() -> Result<(), String> {
        let sequence = "GATTCMGGCATAGCTTACGGATCCAGTTGACACGTAGGCTAACCGTTAGCAATGCGTCAT";
        let read = |name: &str, sequence: String| SequencingReadView {
            name: name.to_owned(),
            path: PathBuf::new(),
            quality: vec![40; sequence.len()],
            sequence,
            chromatogram: None,
        };
        let forward = read("f", sequence.to_owned());
        let reverse = read("r", reverse_complement(&sequence[20..], false));

        let consensus = paired_consensus(&forward, &reverse, &AtomicBool::new(false))?;

        assert_eq!(consensus.sequence, sequence);
        assert_eq!(consensus.coverage, [vec![1; 20], vec![2; 40]].concat());
        Ok(())
    }

    #[test]
    fn paired_fixture_consensus_is_trimmed() -> Result<(), String> {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/ab1");
        let pair = crate::analysis::sequencing::SequencingFilePair::paired(
            root.join("A_forward.ab1"),
            root.join("A_reverse.ab1"),
        );
        let report = analyze_paired_paths(
            &[pair],
            &SequencingOptions::default(),
            &AtomicBool::new(false),
            &mut |_| {},
        )?;

        let consensus = &report.paired_consensuses[0];
        // Sin recortar, el contig mide unas 1063 pb.
        assert!(
            (801..1063).contains(&consensus.sequence.len()),
            "{}",
            consensus.sequence.len()
        );
        assert_eq!(consensus.name, "A_forward + A_reverse");
        Ok(())
    }

    #[test]
    fn paired_ab1_reads_give_a_consensus() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/ab1");
        let pair = crate::analysis::sequencing::SequencingFilePair::paired(
            root.join("A_forward.ab1"),
            root.join("A_reverse.ab1"),
        );
        let report = analyze_paired_paths(
            &[pair],
            &SequencingOptions::default(),
            &AtomicBool::new(false),
            &mut |_| {},
        )
        .expect("analysis");

        assert_eq!(report.paired_consensuses.len(), 1);
        let consensus = &report.paired_consensuses[0];
        assert!(!consensus.sequence.is_empty());
        assert_eq!(consensus.quality.len(), consensus.sequence.len());
        assert_eq!(consensus.coverage.len(), consensus.sequence.len());
        assert!(
            consensus
                .sequence
                .chars()
                .all(|c| "ACGTRYSWKMBDHVN".contains(c))
        );
    }

    fn write_fastq(name: &str, records: &[(&str, &str)]) -> PathBuf {
        let path = std::env::temp_dir().join(format!("salas-cycles-{}-{name}", std::process::id()));
        let text: String = records
            .iter()
            .map(|(seq, qual)| format!("@r\n{seq}\n+\n{qual}\n"))
            .collect();
        std::fs::write(&path, text).unwrap();
        path
    }

    fn analyze(paths: &[PathBuf]) -> SequencingReport {
        let report = analyze_paths(
            paths,
            &SequencingOptions::default(),
            &AtomicBool::new(false),
            &mut |_| {},
        );
        for path in paths {
            let _ = std::fs::remove_file(path);
        }
        report.unwrap()
    }

    #[test]
    fn quantiles_of_a_known_cycle() {
        // One cycle with Q1..=Q10, one read each.
        let records: Vec<(String, String)> = (1..=10u8)
            .map(|q| ("A".to_owned(), char::from(33 + q).to_string()))
            .collect();
        let records: Vec<(&str, &str)> = records
            .iter()
            .map(|(s, q)| (s.as_str(), q.as_str()))
            .collect();

        let report = analyze(&[write_fastq("quantiles.fastq", &records)]);

        assert_eq!(report.cycles[0].q_quantiles, Some([1, 3, 5, 8, 9]));
        assert!(report.files[0].cycles.is_empty());
    }

    #[test]
    fn per_file_cycles_add_up_to_the_total() {
        let a = write_fastq("sum_a.fastq", &[("ACGT", "IIII"), ("AC", "II")]);
        let b = write_fastq("sum_b.fastq", &[("GGGGG", "!!!!!")]);

        let report = analyze(&[a, b]);

        assert_eq!(report.files[0].cycles.len(), 4);
        assert_eq!(report.files[1].cycles.len(), 5);
        assert_eq!(report.cycles.len(), 5);
        for (i, total) in report.cycles.iter().enumerate() {
            let sum = |count: fn(&CycleMetrics) -> u64| -> u64 {
                report
                    .files
                    .iter()
                    .filter_map(|f| f.cycles.get(i))
                    .map(count)
                    .sum()
            };
            assert_eq!(total.reads, sum(|c| c.reads));
            assert_eq!(total.g, sum(|c| c.g));
        }
    }
}
