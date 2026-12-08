//! Incremental accumulators for sequencing metrics.

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};

use crate::analysis::alignment;
use crate::analysis::iupac::reverse_complement;
use crate::analysis::sequencing::histogram::{GcHistogram, LengthHistogram, QualityHistogram};
use crate::analysis::sequencing::report::{PairedConsensus, SequencingReadView};
use crate::analysis::sequencing::{
    CycleMetrics, FileSummary, Histogram, MAX_TRACKED_CYCLES, SequencingOptions,
    SequencingProgress, SequencingReport, SequencingTotals, SequencingWarning, consensus,
};
use crate::formats::abi::{open_abi, read_base_calls};
use crate::formats::fastq::{FastqReader, FastqRecord, open_fastq};

/// Accumulates metrics across multiple FASTQ files.
pub struct SequencingAccumulator {
    // Global totals
    reads: u64,
    bases: u64,
    min_length: Option<usize>,
    max_length: usize,
    gc_count: u64,
    n_count: u64,
    q20_bases: u64,
    q30_bases: u64,
    sum_error_prob: f64,
    // Per-cycle metrics (up to MAX_TRACKED_CYCLES)
    cycle_reads: Vec<u64>,
    cycle_a: Vec<u64>,
    cycle_c: Vec<u64>,
    cycle_g: Vec<u64>,
    cycle_t: Vec<u64>,
    cycle_n: Vec<u64>,
    cycle_other: Vec<u64>,
    cycle_sum_error: Vec<f64>,
    // Muestra de lecturas FASTQ para el consenso alineado
    consensus_sample: consensus::ReadSample,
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
            n_count: 0,
            q20_bases: 0,
            q30_bases: 0,
            sum_error_prob: 0.0,
            cycle_reads: vec![0; MAX_TRACKED_CYCLES],
            cycle_a: vec![0; MAX_TRACKED_CYCLES],
            cycle_c: vec![0; MAX_TRACKED_CYCLES],
            cycle_g: vec![0; MAX_TRACKED_CYCLES],
            cycle_t: vec![0; MAX_TRACKED_CYCLES],
            cycle_n: vec![0; MAX_TRACKED_CYCLES],
            cycle_other: vec![0; MAX_TRACKED_CYCLES],
            cycle_sum_error: vec![0.0; MAX_TRACKED_CYCLES],
            consensus_sample: consensus::ReadSample::default(),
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
        let ext = path
            .extension()
            .map(|e| e.to_string_lossy().to_lowercase())
            .unwrap_or_default();

        match ext.as_str() {
            "fastq" | "fq" | "gz" => self.process_file(path, cancel, progress),
            "ab1" | "abi" => self.process_abi_file(path, cancel, progress),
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
        let mut file_reads = 0u64;
        let mut file_bases = 0u64;
        let mut file_gc = 0u64;
        let mut file_q30 = 0u64;

        while fastq_reader
            .read_into(&mut record)
            .map_err(|e| e.to_string())?
        {
            if cancel.load(Ordering::Relaxed) {
                return Err(tr!("Cancelled", "Cancelado").to_string());
            }

            self.process_record(&record);
            self.consensus_sample
                .offer(&record.sequence, &record.qualities);
            file_reads += 1;
            file_bases += record.sequence.len() as u64;

            // Count GC in this read
            for &b in record.sequence.as_bytes() {
                match b {
                    b'G' | b'C' => file_gc += 1,
                    _ => {}
                }
            }

            // Count Q30 bases in this read
            for &q in &record.qualities {
                if q >= 30 {
                    file_q30 += 1;
                }
            }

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

        self.file_summaries.push(FileSummary {
            path: path.to_path_buf(),
            reads: file_reads,
            bases: file_bases,
            mean_length: if file_reads > 0 {
                file_bases as f64 / file_reads as f64
            } else {
                0.0
            },
            gc_fraction: if file_bases > 0 {
                file_gc as f64 / file_bases as f64
            } else {
                0.0
            },
            q30_fraction: if file_bases > 0 {
                file_q30 as f64 / file_bases as f64
            } else {
                0.0
            },
        });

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

        self.process_record(&record);

        self.read_views.push(SequencingReadView {
            name: record.id.clone(),
            path: path.to_path_buf(),
            sequence: record.sequence.clone(),
            quality: record.qualities.clone(),
            chromatogram: (!chromatogram.base_positions.is_empty()).then_some(chromatogram),
        });

        let file_reads = 1u64;
        let file_bases = record.sequence.len() as u64;

        // Count GC
        let file_gc = record
            .sequence
            .bytes()
            .filter(|&b| matches!(b, b'G' | b'C' | b'g' | b'c'))
            .count() as u64;

        // Count Q30
        let file_q30 = record.qualities.iter().filter(|&&q| q >= 30).count() as u64;

        self.file_summaries.push(FileSummary {
            path: path.to_path_buf(),
            reads: file_reads,
            bases: file_bases,
            mean_length: file_bases as f64,
            gc_fraction: if file_bases > 0 {
                file_gc as f64 / file_bases as f64
            } else {
                0.0
            },
            q30_fraction: if file_bases > 0 {
                file_q30 as f64 / file_bases as f64
            } else {
                0.0
            },
        });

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

    fn process_record(&mut self, record: &FastqRecord) {
        let len = record.sequence.len();
        self.reads += 1;
        self.bases += len as u64;
        self.min_length = Some(self.min_length.map_or(len, |m| m.min(len)));
        self.max_length = self.max_length.max(len);

        self.length_hist.add(len);

        // Count bases and quality
        let mut gc_in_read = 0u64;

        for (i, (&base, &q)) in record
            .sequence
            .as_bytes()
            .iter()
            .zip(record.qualities.iter())
            .enumerate()
        {
            // Base composition
            match base {
                b'A' => {}
                b'C' | b'G' => {
                    self.gc_count += 1;
                    gc_in_read += 1;
                }
                b'T' => {}
                b'N' => self.n_count += 1,
                _ => {}
            }

            // Quality metrics
            let p_err = crate::analysis::sequencing::quality::phred_to_error_prob(q);
            self.sum_error_prob += p_err;
            if q >= 20 {
                self.q20_bases += 1;
            }
            if q >= 30 {
                self.q30_bases += 1;
            }
            self.quality_hist.add(q);

            // Per-cycle metrics (only up to MAX_TRACKED_CYCLES)
            if i < MAX_TRACKED_CYCLES {
                self.cycle_reads[i] += 1;
                self.cycle_sum_error[i] += p_err;
                match base {
                    b'A' => self.cycle_a[i] += 1,
                    b'C' => self.cycle_c[i] += 1,
                    b'G' => self.cycle_g[i] += 1,
                    b'T' => self.cycle_t[i] += 1,
                    b'N' => self.cycle_n[i] += 1,
                    _ => self.cycle_other[i] += 1,
                }
            }
        }

        // GC histogram per read
        if len > 0 {
            let gc_pct = (gc_in_read as f64 / len as f64) * 100.0;
            self.gc_hist.add(gc_pct);
        }
    }

    /// Check if any reads exceeded MAX_TRACKED_CYCLES.
    fn check_cycle_limit(&mut self) {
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

        let cycles: Vec<CycleMetrics> = (0..MAX_TRACKED_CYCLES)
            .take_while(|&i| self.cycle_reads[i] > 0)
            .map(|i| {
                let reads = self.cycle_reads[i];
                let mean_q = if reads > 0 {
                    super::quality::error_prob_to_phred(self.cycle_sum_error[i] / reads as f64)
                } else {
                    0.0
                };
                let fidelity = if reads > 0 {
                    1.0 - self.cycle_sum_error[i] / reads as f64
                } else {
                    1.0
                };
                CycleMetrics {
                    cycle: i + 1,
                    reads,
                    a: self.cycle_a[i],
                    c: self.cycle_c[i],
                    g: self.cycle_g[i],
                    t: self.cycle_t[i],
                    n: self.cycle_n[i],
                    other: self.cycle_other[i],
                    mean_q,
                    fidelity: fidelity as f32,
                }
            })
            .collect();

        let mean_length = if self.reads > 0 {
            self.bases as f64 / self.reads as f64
        } else {
            0.0
        };
        let gc_fraction = if self.bases > 0 {
            self.gc_count as f64 / self.bases as f64
        } else {
            0.0
        };
        let n_fraction = if self.bases > 0 {
            self.n_count as f64 / self.bases as f64
        } else {
            0.0
        };
        let mean_q = if self.bases > 0 {
            super::quality::error_prob_to_phred(self.sum_error_prob / self.bases as f64)
        } else {
            0.0
        };
        let mean_fidelity = if self.bases > 0 {
            1.0 - self.sum_error_prob / self.bases as f64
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
            q20_fraction: if self.bases > 0 {
                self.q20_bases as f64 / self.bases as f64
            } else {
                0.0
            },
            q30_fraction: if self.bases > 0 {
                self.q30_bases as f64 / self.bases as f64
            } else {
                0.0
            },
            mean_q,
            mean_fidelity,
            estimated_errors,
        };

        // Dataset name from first file or tr!("Sequencing", "Secuenciación")
        let dataset_name = self
            .file_summaries
            .first()
            .map(|f| {
                f.path
                    .file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or(tr!("Sequencing", "Secuenciación"))
            })
            .unwrap_or(tr!("Sequencing", "Secuenciación"))
            .to_string();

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
            reads: self.read_views,
            paired_consensuses: Vec::new(),
        }
    }
}

/// Analyze multiple sequencing files (FASTQ and/or ABI).
fn analyze_paths(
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

    let sample = std::mem::take(&mut accumulator.consensus_sample);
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
    // Hay lecturas FASTQ: la muestra solo contiene esas, así que el consenso es válido también junto a archivos ABI.
    if report.totals.reads > report.reads.len() as u64 {
        match consensus::aligned_consensus(sample, cancel) {
            None => return Err(tr!("Cancelled", "Cancelado").to_string()),
            Some(Ok(consensus)) => {
                if consensus.reads_used * 10 < consensus.reads_sampled * 9 {
                    report.warnings.push(SequencingWarning::ConsensusPartial {
                        used: consensus.reads_used,
                        sampled: consensus.reads_sampled,
                    });
                }
                report.consensus = Some(consensus);
            }
            Some(Err(reason)) => report
                .warnings
                .push(SequencingWarning::ConsensusSkipped { reason }),
        }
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
                _ => Err(tr!(
                    "paired consensus is only built for Sanger (.ab1/.abi) pairs",
                    "el consenso pareado solo se calcula para parejas Sanger (.ab1/.abi)"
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

    report.paired_consensuses = paired_consensuses;
    Ok(report)
}

const MOTT_CUTOFF: f64 = 0.05;
const MIN_TRIMMED_LEN: usize = 20;

/// Tramo [inicio, fin) que conserva el recorte de Mott modificado (límite de error 0,05, como phred -trim_alt).
fn mott_trim(quality: &[u8], cutoff: f64) -> (usize, usize) {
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
    let (forward_seq, forward_quality) = trimmed(forward)?;
    let (reverse_seq, mut reverse_quality) = trimmed(reverse)?;

    let reverse_complement_seq = reverse_complement(reverse_seq, false);
    reverse_quality.reverse();

    // Align forward and reverse complement
    let config = alignment::AlignmentConfig::default(); // dna_global
    let alignment = alignment::align_pairwise_cancellable(
        forward_seq,
        &reverse_complement_seq,
        &config,
        cancel,
    )
    .ok_or(tr!("Alignment cancelled", "Alineamiento cancelado"))?;

    // Build consensus from alignment
    let (consensus_seq, consensus_qual, consensus_conf, consensus_cov) = build_paired_consensus(
        forward_seq,
        &forward_quality,
        &vec![1.0; forward_seq.len()],
        &reverse_complement_seq,
        &reverse_quality,
        &vec![1.0; reverse_complement_seq.len()],
        &alignment,
    );

    Ok(PairedConsensus {
        name: format!("{} + {}", forward.name, reverse.name),
        sequence: consensus_seq,
        quality: consensus_qual,
        confidence: consensus_conf,
        coverage: consensus_cov,
    })
}

/// Build consensus from forward and reverse complement alignment.
fn build_paired_consensus(
    fwd_seq: &str,
    fwd_qual: &[f32],
    fwd_conf: &[f32],
    rev_seq: &str,
    rev_qual: &[f32],
    rev_conf: &[f32],
    alignment: &alignment::Alignment,
) -> (String, Vec<f32>, Vec<f32>, Vec<usize>) {
    let mut consensus_seq = String::new();
    let mut consensus_qual = Vec::new();
    let mut consensus_conf = Vec::new();
    let mut consensus_cov = Vec::new();

    let q_aligned = alignment.query_aligned.as_bytes();
    let t_aligned = alignment.target_aligned.as_bytes();
    let midline = alignment.midline.as_bytes();

    let mut fwd_pos = alignment.query_start;
    let mut rev_pos = alignment.target_start;

    for i in 0..q_aligned.len().min(t_aligned.len()).min(midline.len()) {
        let q_char = q_aligned[i] as char;
        let t_char = t_aligned[i] as char;

        if q_char != '-' && t_char != '-' {
            // Match or mismatch - both have bases
            let fwd_base = q_char;
            let rev_base = t_char;

            let fwd_q = if fwd_pos < fwd_qual.len() {
                fwd_qual[fwd_pos]
            } else {
                0.0
            };
            let rev_q = if rev_pos < rev_qual.len() {
                rev_qual[rev_pos]
            } else {
                0.0
            };
            let fwd_c = if fwd_pos < fwd_conf.len() {
                fwd_conf[fwd_pos]
            } else {
                0.0
            };
            let rev_c = if rev_pos < rev_conf.len() {
                rev_conf[rev_pos]
            } else {
                0.0
            };

            // Pick base with higher quality
            let (base, qual, conf) = if fwd_q >= rev_q {
                (fwd_base, fwd_q, fwd_c)
            } else {
                (rev_base, rev_q, rev_c)
            };
            // Si las lecturas discrepan, la base elegida es menos fiable.
            let conf = if fwd_base == rev_base {
                conf
            } else {
                conf * 0.5
            };

            consensus_seq.push(base);
            consensus_qual.push(qual);
            consensus_conf.push(conf);
            consensus_cov.push(2);

            fwd_pos += 1;
            rev_pos += 1;
        } else if q_char != '-' {
            // Insertion in forward (gap in reverse)
            let base = q_char;
            let qual = if fwd_pos < fwd_qual.len() {
                fwd_qual[fwd_pos]
            } else {
                0.0
            };
            let conf = if fwd_pos < fwd_conf.len() {
                fwd_conf[fwd_pos]
            } else {
                0.0
            };
            consensus_seq.push(base);
            consensus_qual.push(qual);
            consensus_conf.push(conf * 0.5); // Lower confidence for single-read
            consensus_cov.push(1);
            fwd_pos += 1;
        } else if t_char != '-' {
            // Deletion in forward (gap in forward, base in reverse)
            let base = t_char;
            let qual = if rev_pos < rev_qual.len() {
                rev_qual[rev_pos]
            } else {
                0.0
            };
            let conf = if rev_pos < rev_conf.len() {
                rev_conf[rev_pos]
            } else {
                0.0
            };
            consensus_seq.push(base);
            consensus_qual.push(qual);
            consensus_conf.push(conf * 0.5); // Lower confidence for single-read
            consensus_cov.push(1);
            rev_pos += 1;
        }
    }

    // Add remaining forward bases
    while fwd_pos < fwd_seq.len() {
        let base = fwd_seq.as_bytes()[fwd_pos] as char;
        let qual = if fwd_pos < fwd_qual.len() {
            fwd_qual[fwd_pos]
        } else {
            0.0
        };
        let conf = if fwd_pos < fwd_conf.len() {
            fwd_conf[fwd_pos]
        } else {
            0.0
        };
        consensus_seq.push(base);
        consensus_qual.push(qual);
        consensus_conf.push(conf * 0.5);
        consensus_cov.push(1);
        fwd_pos += 1;
    }

    // Add remaining reverse bases
    while rev_pos < rev_seq.len() {
        let base = rev_seq.as_bytes()[rev_pos] as char;
        let qual = if rev_pos < rev_qual.len() {
            rev_qual[rev_pos]
        } else {
            0.0
        };
        let conf = if rev_pos < rev_conf.len() {
            rev_conf[rev_pos]
        } else {
            0.0
        };
        consensus_seq.push(base);
        consensus_qual.push(qual);
        consensus_conf.push(conf * 0.5);
        consensus_cov.push(1);
        rev_pos += 1;
    }

    (consensus_seq, consensus_qual, consensus_conf, consensus_cov)
}

#[cfg(test)]
mod tests {
    use super::*;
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
        std::env::temp_dir().join(format!(
            "genotools-sequencing-{}-{name}",
            std::process::id()
        ))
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
    fn consensus_quality_is_the_mean_per_cycle() -> Result<(), Box<dyn std::error::Error>> {
        let path = temporary_path("mean-quality.fastq");
        // Q40 and Q20 reads; the second one is shorter.
        std::fs::write(&path, "@a\nACGT\n+\nIIII\n@b\nAC\n+\n55\n")?;

        let result = analyze_one(&path);
        let _ = std::fs::remove_file(&path);

        let consensus = result?.consensus.ok_or("no consensus")?;
        assert_eq!(consensus.quality, vec![30.0, 30.0, 40.0, 40.0]);
        Ok(())
    }

    fn random_dna(state: &mut u64, len: usize) -> String {
        (0..len)
            .map(|_| {
                *state ^= *state << 13;
                *state ^= *state >> 7;
                *state ^= *state << 17;
                char::from(b"ACGT"[(*state % 4) as usize])
            })
            .collect()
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
        let path =
            PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/ab1/A_forward.ab1");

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
        let abi =
            PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/ab1/A_forward.ab1");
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
        let abi =
            PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/ab1/A_forward.ab1");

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
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/ab1");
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
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/ab1");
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
}
