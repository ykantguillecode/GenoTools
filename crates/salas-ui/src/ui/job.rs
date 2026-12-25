//! Trabajos largos fuera del frame.
//!
//! La interfaz solo inicia el trabajo y consulta el canal con `try_recv`.
//! Los cálculos pesados (alineamientos, MSA, escaneos) viven en un hilo y
//! nunca bloquean el repintado.

use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU32, Ordering};
use std::sync::mpsc::{self, Receiver, TryRecvError};
use std::time::{Duration, Instant};

use crate::analysis::alignment::{self, Alignment, AlignmentConfig};
use crate::analysis::fold::{self, FoldError, Folded};
use crate::analysis::msa::{self, MsaInput, MsaResult};
use crate::analysis::sequencing::reference::{self, ReadAlignment};
use crate::analysis::sequencing::report::SequencingReadView;
use crate::analysis::sequencing::{
    LibraryKind, SequencingOptions, SequencingReport, ShotgunReference, analyze_paired_paths,
    analyze_shotgun,
};
use crate::features::{FeatureLibrary, FeatureMatch, MatchOptions};
use crate::model::{Feature, SeqKind, Sequence, Topology};
use crate::session::{StoredDocument, save_session};
use crate::ui::feature_menu::{FeatureAlignments, compute_feature_alignments_cancellable};
use crate::ui::seqview::DocId;

use crate::analysis::alignment::MAX_DP_CELLS;

/// Límites del MSA progresivo.
pub(crate) const MAX_MSA_SEQUENCES: usize = 32;

pub(crate) struct PairwiseJob {
    pub query: String,
    pub target: String,
    pub config: AlignmentConfig,
    pub query_doc_name: String,
    pub query_doc: Option<DocId>,
    pub query_offset: usize,
    pub target_name: String,
}

pub(crate) struct ReadComparisonJob {
    pub reference_doc: DocId,
    pub reference_name: String,
    pub reference: String,
    pub circular: bool,
    pub reverse_allowed: bool,
    pub reads: Vec<SequencingReadView>,
}

pub(crate) struct MsaJob {
    pub inputs: Vec<MsaInput>,
    pub config: AlignmentConfig,
    /// None = alineador integrado.
    pub engine: Option<&'static crate::analysis::external_align::Aligner>,
}

pub(crate) struct CommonScanJob {
    pub doc: DocId,
    pub revision: u64,
    pub kind: SeqKind,
    pub sequence: String,
    pub circular: bool,
    pub start: usize,
    pub end: usize,
}

pub(crate) struct FindSimilarJob {
    pub name: String,
    pub query: String,
    pub target: String,
    pub target_name: String,
    pub kind: SeqKind,
}

pub(crate) struct FeatureAlignmentsJob {
    pub doc: DocId,
    pub revision: u64,
    pub docs_revision: u64,
    pub feature: Feature,
    pub sequence: Sequence,
    pub docs: Vec<(DocId, String, String, SeqKind)>,
}

pub(crate) struct SequencingJob {
    pub pairs: Vec<crate::ui::sequencing_dialog::SequencingFilePair>,
    pub options: SequencingOptions,
    /// Copy taken at launch: later edits do not shift the mapping.
    pub reference: Option<(DocId, Sequence)>,
}

pub(crate) struct AutosaveJobData {
    pub path: PathBuf,
    pub documents: Vec<StoredDocument>,
    pub active_index: Option<usize>,
    pub ancestors: Vec<crate::session::AncestorBlob>,
}

pub(crate) struct FoldJob {
    pub doc: DocId,
    pub revision: u64,
    pub bases: String,
    pub kind: SeqKind,
    pub temp_c: f64,
    /// Posición de la primera base plegada en el documento.
    pub offset: usize,
}

// Se construye uno por trabajo lanzado: el tamaño no importa.
#[allow(clippy::large_enum_variant)]
pub(crate) enum JobRequest {
    Pairwise(PairwiseJob),
    ReadComparison(ReadComparisonJob),
    Msa(MsaJob),
    CommonScan(CommonScanJob),
    Fold(FoldJob),
    FindSimilar(FindSimilarJob),
    FeatureAlignments(FeatureAlignmentsJob),
    Sequencing(SequencingJob),
    Autosave(AutosaveJobData),
}

impl JobRequest {
    fn label(&self) -> String {
        match self {
            Self::Pairwise(job) => trf!("Aligning “{}”…", "Alineando «{}»…", job.query_doc_name),
            Self::ReadComparison(job) => trf!(
                "Comparing reads to “{}”…",
                "Comparando lecturas con «{}»…",
                job.reference_name
            ),
            Self::Msa(job) => trf!(
                "Aligning {} sequences…",
                "Alineando {} secuencias…",
                job.inputs.len()
            ),
            Self::CommonScan(job) => {
                trf!(
                    "Searching for common features ({})…",
                    "Buscando features comunes ({})…",
                    job.end - job.start
                )
            }
            Self::Fold(job) => trf!(
                "Folding {} nt…",
                "Plegando {} nt…",
                job.bases.chars().count()
            ),
            Self::FindSimilar(job) => trf!("Searching for “{}”…", "Buscando «{}»…", job.name),
            Self::FeatureAlignments(job) => {
                trf!(
                    "Aligning feature “{}”…",
                    "Alineando la feature «{}»…",
                    job.feature.name
                )
            }
            Self::Sequencing(job) => {
                let total_files: usize = job
                    .pairs
                    .iter()
                    .map(|p| if p.is_paired { 2 } else { 1 })
                    .sum();
                trn!(
                    total_files,
                    "Analyzing {} sequencing file…",
                    "Analyzing {} sequencing files…",
                    "Analizando {} archivo de secuenciación…",
                    "Analizando {} archivos de secuenciación…",
                    total_files
                )
            }
            Self::Autosave(_) => tr!("Autosaving session…", "Autoguardando sesión…").to_owned(),
        }
    }
}

pub(crate) enum JobResult {
    Pairwise {
        alignment: Alignment,
        query_doc_name: String,
        query_doc: Option<DocId>,
        query_offset: usize,
        target_name: String,
    },
    ReadComparison {
        reference_doc: DocId,
        reference_name: String,
        reads: Vec<SequencingReadView>,
        alignments: Vec<ReadAlignment>,
        /// Lecturas que no caben en el presupuesto de celdas (no se alinearon).
        skipped: Vec<String>,
    },
    Msa(Result<MsaResult, String>),
    CommonScan {
        doc: DocId,
        revision: u64,
        start: usize,
        end: usize,
        matches: Vec<FeatureMatch>,
    },
    Fold {
        doc: DocId,
        revision: u64,
        offset: usize,
        /// Bases plegadas (los pares se cuentan desde 0 dentro de ellas).
        len: usize,
        result: Result<Vec<Folded>, String>,
    },
    FindSimilar {
        name: String,
        target_name: String,
        best: Option<(Alignment, bool)>,
    },
    FeatureAlignments {
        doc: DocId,
        revision: u64,
        docs_revision: u64,
        feature: Feature,
        alignments: FeatureAlignments,
    },
    Sequencing {
        report: Box<Result<SequencingReport, String>>,
        reference: Option<(DocId, Sequence)>,
    },
    Autosave {
        success: bool,
        error: Option<String>,
    },
    Failed(String),
    Cancelled,
}

pub(crate) struct BackgroundJob {
    rx: Receiver<JobResult>,
    cancel: Arc<AtomicBool>,
    /// Progress 0-100 (updated by worker thread)
    progress: Arc<AtomicU32>,
    label: String,
    started: Instant,
    #[cfg(test)]
    elapsed_override: Option<Duration>,
}

impl BackgroundJob {
    #[cfg(test)]
    pub(crate) fn for_ui_test(label: &str) -> Self {
        let (tx, rx) = mpsc::channel();
        // Mantiene el canal conectado para que el frame no retire el trabajo.
        std::mem::forget(tx);

        Self {
            rx,
            cancel: Arc::new(AtomicBool::new(false)),
            progress: Arc::new(AtomicU32::new(0)),
            label: label.to_owned(),
            started: Instant::now(),
            elapsed_override: Some(Duration::from_secs_f32(1.2)),
        }
    }

    pub(crate) fn start(request: JobRequest) -> Self {
        let (tx, rx) = mpsc::channel();
        let cancel = Arc::new(AtomicBool::new(false));
        let thread_cancel = Arc::clone(&cancel);
        let progress = Arc::new(AtomicU32::new(0));
        let thread_progress = Arc::clone(&progress);
        let label = request.label();

        std::thread::spawn(move || {
            let result = run(request, &thread_cancel, thread_progress);
            let _ = tx.send(result);
        });

        Self {
            rx,
            cancel,
            progress,
            label,
            started: Instant::now(),
            #[cfg(test)]
            elapsed_override: None,
        }
    }

    pub(crate) fn try_recv(&self) -> Option<JobResult> {
        match self.rx.try_recv() {
            Ok(result) => Some(result),
            Err(TryRecvError::Empty) => None,
            Err(TryRecvError::Disconnected) => Some(JobResult::Failed(
                tr!(
                    "The job finished without a result.",
                    "El trabajo terminó sin resultado."
                )
                .to_owned(),
            )),
        }
    }

    pub(crate) fn cancel(&self) {
        self.cancel.store(true, Ordering::Relaxed);
    }

    pub(crate) fn label(&self) -> &str {
        &self.label
    }

    pub(crate) fn elapsed(&self) -> Duration {
        #[cfg(test)]
        if let Some(elapsed) = self.elapsed_override {
            return elapsed;
        }

        self.started.elapsed()
    }

    /// Returns progress as 0.0-1.0, or None if not available.
    pub(crate) fn progress(&self) -> Option<f32> {
        let p = self.progress.load(Ordering::Relaxed);
        if p == 0 { None } else { Some(p as f32 / 100.0) }
    }
}

fn run(request: JobRequest, cancel: &AtomicBool, progress: Arc<AtomicU32>) -> JobResult {
    if cancel.load(Ordering::Relaxed) {
        return JobResult::Cancelled;
    }

    let result = match request {
        JobRequest::Pairwise(job) => run_pairwise(job, cancel, &progress),
        JobRequest::ReadComparison(job) => run_read_comparison(job, cancel, &progress),
        JobRequest::Msa(job) => run_msa(job, cancel, &progress),
        JobRequest::CommonScan(job) => run_common_scan(job, cancel, &progress),
        JobRequest::Fold(job) => run_fold(job, cancel, &progress),
        JobRequest::FindSimilar(job) => run_find_similar(job, cancel, &progress),
        JobRequest::FeatureAlignments(job) => run_feature_alignments(job, cancel, &progress),
        JobRequest::Sequencing(job) => run_sequencing(job, cancel, &progress),
        JobRequest::Autosave(job) => run_autosave(job, cancel, &progress),
    };

    if cancel.load(Ordering::Relaxed) {
        JobResult::Cancelled
    } else {
        result
    }
}

fn run_pairwise(job: PairwiseJob, cancel: &AtomicBool, progress: &Arc<AtomicU32>) -> JobResult {
    let cells = job.query.len().checked_mul(job.target.len());
    if cells.is_none_or(|cells| cells > MAX_DP_CELLS) {
        return JobResult::Failed(trf!(
            "The alignment is too large ({} × {} residues; limit of {} cells). Reduce the selection or align shorter sequences.",
            "El alineamiento es demasiado grande ({} × {} residuos; límite de {} celdas). Reduce la selección o alinea secuencias más cortas.",
            job.query.len(),
            job.target.len(),
            MAX_DP_CELLS
        ));
    }

    progress.store(10, Ordering::Relaxed);
    let Some(alignment) =
        alignment::align_pairwise_cancellable(&job.query, &job.target, &job.config, cancel)
    else {
        return JobResult::Cancelled;
    };
    progress.store(90, Ordering::Relaxed);

    JobResult::Pairwise {
        alignment,
        query_doc_name: job.query_doc_name,
        query_doc: job.query_doc,
        query_offset: job.query_offset,
        target_name: job.target_name,
    }
}

fn run_read_comparison(
    job: ReadComparisonJob,
    cancel: &AtomicBool,
    progress: &Arc<AtomicU32>,
) -> JobResult {
    let ref_len = job.reference.len();
    // shortcut: una lectura que no cabe se salta con aviso; con referencias largas
    // (> ~50 kb) convendría localizar antes la ventana candidata con el índice de k-meros
    // de shotgun/mapper y alinear solo ahí.
    let (reads, skipped): (Vec<_>, Vec<_>) = job
        .reads
        .into_iter()
        .partition(|read| reference::fits_budget(read.sequence.len(), ref_len));
    if reads.is_empty() {
        let read_len = skipped.first().map_or(0, |read| read.sequence.len());
        return JobResult::Failed(trf!(
            "The alignment is too large ({} × {} residues; limit of {} cells). Reduce the selection or align shorter sequences.",
            "El alineamiento es demasiado grande ({} × {} residuos; límite de {} celdas). Reduce la selección o alinea secuencias más cortas.",
            read_len,
            ref_len,
            MAX_DP_CELLS
        ));
    }
    let skipped: Vec<String> = skipped.into_iter().map(|read| read.name).collect();

    let total = reads.len();
    let mut alignments = Vec::with_capacity(total);
    for (index, read) in reads.iter().enumerate() {
        progress.store((5 + 90 * index / total.max(1)) as u32, Ordering::Relaxed);
        let Some(alignment) = reference::align_read_cancellable(
            &read.name,
            &job.reference,
            job.circular,
            &read.sequence,
            &read.quality,
            job.reverse_allowed,
            cancel,
        ) else {
            return JobResult::Cancelled;
        };
        alignments.push(alignment);
    }
    progress.store(95, Ordering::Relaxed);

    JobResult::ReadComparison {
        reference_doc: job.reference_doc,
        reference_name: job.reference_name,
        reads,
        alignments,
        skipped,
    }
}

fn run_msa(job: MsaJob, cancel: &AtomicBool, progress: &Arc<AtomicU32>) -> JobResult {
    if job.inputs.len() > MAX_MSA_SEQUENCES {
        return JobResult::Failed(trf!(
            "The MSA has {} sequences; the limit is {}.",
            "El MSA tiene {} secuencias; el límite es {}.",
            job.inputs.len(),
            MAX_MSA_SEQUENCES
        ));
    }

    progress.store(5, Ordering::Relaxed);
    if let Some(aligner) = job.engine {
        let kind = job.inputs.first().map_or(SeqKind::Dna, |input| input.kind);
        let rows = match crate::analysis::external_align::run(aligner, &job.inputs, cancel) {
            Ok(rows) => rows,
            Err(_) if cancel.load(Ordering::Relaxed) => return JobResult::Cancelled,
            Err(error) => return JobResult::Msa(Err(error)),
        };
        progress.store(90, Ordering::Relaxed);
        let rows = rows
            .into_iter()
            .map(|(name, sequence)| msa::MsaRow { name, sequence })
            .collect();
        return JobResult::Msa(msa::from_aligned(rows, kind).map_err(|e| e.to_string()));
    }
    match msa::progressive_cancellable(&job.inputs, job.config, cancel) {
        Some(Ok(result)) => {
            progress.store(90, Ordering::Relaxed);
            JobResult::Msa(Ok(result))
        }
        Some(Err(error)) => JobResult::Msa(Err(error.to_string())),
        None => JobResult::Cancelled,
    }
}

fn run_common_scan(
    job: CommonScanJob,
    cancel: &AtomicBool,
    progress: &Arc<AtomicU32>,
) -> JobResult {
    if job.start >= job.end || job.sequence.len() < job.end {
        return JobResult::Failed(
            tr!(
                "The search range is empty.",
                "El rango de búsqueda está vacío."
            )
            .to_owned(),
        );
    }

    if job.kind == SeqKind::Protein {
        return JobResult::Failed(
            tr!(
                "The common feature library is for nucleotides.",
                "La biblioteca de features comunes es de nucleótidos."
            )
            .to_owned(),
        );
    }

    progress.store(10, Ordering::Relaxed);
    let len = job.sequence.len();
    // On a circular molecule scanned whole, append the head so a feature
    // crossing the origin appears contiguous.
    let wrap = if job.circular && job.start == 0 && job.end == len {
        let longest = FeatureLibrary::shared()
            .entries()
            .iter()
            .map(|entry| entry.normalized_sequence().len())
            .max()
            .unwrap_or(0);
        longest.saturating_sub(1).min(len)
    } else {
        0
    };
    let target = format!(
        "{}{}",
        &job.sequence[job.start..job.end],
        &job.sequence[..wrap]
    );
    let Some(mut matches) = crate::features::matcher::scan_cancellable(
        FeatureLibrary::shared().entries(),
        &target,
        &MatchOptions::default(),
        cancel,
    ) else {
        return JobResult::Cancelled;
    };
    progress.store(90, Ordering::Relaxed);

    // Hits fully inside the appended head duplicate those at the start.
    matches.retain(|hit| hit.ranges[0].start < job.end - job.start);
    for hit in &mut matches {
        for range in &mut hit.ranges {
            range.start += job.start;
            range.end += job.start;
        }
        if wrap > 0 && hit.ranges[0].end > len {
            let end = hit.ranges[0].end - len;
            hit.ranges[0].end = len;
            hit.ranges.push(0..end);
        }
    }

    JobResult::CommonScan {
        doc: job.doc,
        revision: job.revision,
        start: job.start,
        end: job.end,
        matches,
    }
}

fn run_fold(job: FoldJob, cancel: &AtomicBool, progress: &Arc<AtomicU32>) -> JobResult {
    let result = match fold::fold(&job.bases, job.kind, job.temp_c, cancel, progress) {
        Ok(structures) => Ok(structures),
        Err(FoldError::Cancelled) => return JobResult::Cancelled,
        Err(error) => Err(error.message()),
    };
    JobResult::Fold {
        doc: job.doc,
        revision: job.revision,
        offset: job.offset,
        len: job.bases.chars().count(),
        result,
    }
}

fn run_feature_alignments(
    job: FeatureAlignmentsJob,
    cancel: &AtomicBool,
    progress: &Arc<AtomicU32>,
) -> JobResult {
    progress.store(10, Ordering::Relaxed);
    let Some(alignments) =
        compute_feature_alignments_cancellable(&job.sequence, &job.feature, &job.docs, cancel)
    else {
        return JobResult::Cancelled;
    };
    progress.store(90, Ordering::Relaxed);

    JobResult::FeatureAlignments {
        doc: job.doc,
        revision: job.revision,
        docs_revision: job.docs_revision,
        feature: job.feature,
        alignments,
    }
}

fn run_find_similar(
    job: FindSimilarJob,
    cancel: &AtomicBool,
    progress: &Arc<AtomicU32>,
) -> JobResult {
    if !alignment::local_search_fits(job.query.len(), job.target.len()) {
        return JobResult::Failed(trf!(
            "The query is too long to search for similar regions ({} residues; each candidate window would exceed {} cells). Select a shorter region and use pairwise alignment.",
            "La consulta es demasiado larga para buscar regiones similares ({} residuos; cada ventana candidata superaría {} celdas). Selecciona una región más corta y usa el alineamiento por pares.",
            job.query.len(),
            MAX_DP_CELLS
        ));
    }
    progress.store(10, Ordering::Relaxed);
    let config = match job.kind {
        SeqKind::Protein => AlignmentConfig::protein_local(),
        SeqKind::Dna | SeqKind::Rna => AlignmentConfig::dna_local(),
    };

    let Some(forward) =
        alignment::find_best_local_match_cancellable(&job.query, &job.target, &config, cancel)
    else {
        return JobResult::Cancelled;
    };
    progress.store(50, Ordering::Relaxed);

    let reverse = if job.kind == SeqKind::Protein {
        None
    } else {
        let reverse_query =
            crate::analysis::iupac::reverse_complement(&job.query, job.kind == SeqKind::Rna);
        let Some(reverse) = alignment::find_best_local_match_cancellable(
            &reverse_query,
            &job.target,
            &config,
            cancel,
        ) else {
            return JobResult::Cancelled;
        };
        reverse
    };
    progress.store(90, Ordering::Relaxed);

    let mut best = forward.map(|alignment| (alignment, false));
    if let Some(alignment) = reverse {
        let replace = best
            .as_ref()
            .is_none_or(|(current, _)| alignment_rank(&alignment) > alignment_rank(current));
        if replace {
            best = Some((alignment, true));
        }
    }

    JobResult::FindSimilar {
        name: job.name,
        target_name: job.target_name,
        best,
    }
}

/// Percentage (1-100; 0 means "no progress info") by bytes, falling back to files.
fn sequencing_percent(p: &crate::analysis::sequencing::SequencingProgress) -> u32 {
    let (done, total) = if p.total_bytes > 0 {
        (p.bytes_processed, p.total_bytes)
    } else {
        (p.files_completed as u64, p.total_files as u64)
    };
    if total == 0 {
        return 1;
    }
    (done.min(total) * 100 / total).clamp(1, 100) as u32
}

fn run_sequencing(job: SequencingJob, cancel: &AtomicBool, progress: &Arc<AtomicU32>) -> JobResult {
    let report = match job.options.library {
        LibraryKind::Amplicon => {
            let mut store = |p: crate::analysis::sequencing::SequencingProgress| {
                progress.store(sequencing_percent(&p), Ordering::Relaxed);
            };
            analyze_paired_paths(&job.pairs, &job.options, cancel, &mut store)
        }
        LibraryKind::Shotgun => {
            let mut store = |percent: u32| progress.store(percent, Ordering::Relaxed);
            let reference = job
                .reference
                .as_ref()
                .map(|(_, sequence)| ShotgunReference {
                    name: sequence.name.clone(),
                    residues: sequence.residues.clone(),
                    circular: sequence.topology == Topology::Circular,
                });
            analyze_shotgun(
                &job.pairs,
                &job.options,
                reference.as_ref(),
                cancel,
                &mut store,
            )
        }
    };
    JobResult::Sequencing {
        report: Box::new(report),
        reference: job.reference,
    }
}

fn run_autosave(
    job: AutosaveJobData,
    cancel: &AtomicBool,
    _progress: &Arc<AtomicU32>,
) -> JobResult {
    if cancel.load(Ordering::Relaxed) {
        return JobResult::Cancelled;
    }

    match save_session(&job.path, &job.documents, job.active_index, &job.ancestors) {
        Ok(()) => JobResult::Autosave {
            success: true,
            error: None,
        },
        Err(error) => JobResult::Autosave {
            success: false,
            error: Some(error.to_string()),
        },
    }
}

fn alignment_rank(alignment: &Alignment) -> f32 {
    let query_len = alignment.query.len().max(1);
    let covered = alignment
        .query_end
        .saturating_sub(alignment.query_start)
        .min(query_len);
    alignment.identity * covered as f32 / query_len as f32
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sequencing_percent_uses_bytes_then_files() {
        use crate::analysis::sequencing::SequencingProgress as P;
        let p = |fc, tf, bp, tb| P {
            files_completed: fc,
            total_files: tf,
            bytes_processed: bp,
            total_bytes: tb,
            reads_processed: 0,
            phase: String::new(),
        };
        assert_eq!(sequencing_percent(&p(0, 2, 0, 1000)), 1);
        assert_eq!(sequencing_percent(&p(1, 2, 250, 1000)), 25);
        assert_eq!(sequencing_percent(&p(2, 2, 1000, 1000)), 100);
        assert_eq!(sequencing_percent(&p(1, 4, 0, 0)), 25);
    }
    use crate::model::Strand;

    fn wait_for_result(job: &BackgroundJob) -> JobResult {
        let mut result = None;
        crate::ui::app::tests::wait_until("job did not finish", || {
            result = job.try_recv();
            result.is_some()
        });
        result.unwrap()
    }

    #[test]
    fn pairwise_job_reports_the_dp_limit_instead_of_allocating() {
        let job = BackgroundJob::start(JobRequest::Pairwise(PairwiseJob {
            query: "A".repeat(7_000),
            target: "A".repeat(7_000),
            config: AlignmentConfig::default(),
            query_doc_name: "large".to_owned(),
            query_doc: None,
            query_offset: 0,
            target_name: "large".to_owned(),
        }));

        match wait_for_result(&job) {
            JobResult::Failed(message) => assert!(message.contains("limit")),
            _ => panic!("expected a limit failure"),
        }
    }

    #[test]
    fn msa_job_reports_the_dp_cell_limit() {
        let large = "A".repeat(7_000);
        let inputs = vec![
            MsaInput {
                name: "a".to_owned(),
                sequence: large.clone(),
                kind: SeqKind::Dna,
            },
            MsaInput {
                name: "b".to_owned(),
                sequence: large,
                kind: SeqKind::Dna,
            },
        ];

        let job = BackgroundJob::start(JobRequest::Msa(MsaJob {
            inputs,
            config: AlignmentConfig::dna_global(),
            engine: None,
        }));

        match wait_for_result(&job) {
            JobResult::Msa(Err(message)) => assert!(message.contains("DP cells")),
            _ => panic!("expected a cell-limit failure"),
        }
    }

    #[test]
    fn msa_job_rejects_too_many_sequences() {
        let inputs = (0..=MAX_MSA_SEQUENCES)
            .map(|index| MsaInput {
                name: format!("seq{index}"),
                sequence: "ACGT".to_owned(),
                kind: SeqKind::Dna,
            })
            .collect();

        let job = BackgroundJob::start(JobRequest::Msa(MsaJob {
            inputs,
            config: AlignmentConfig::dna_global(),
            engine: None,
        }));

        match wait_for_result(&job) {
            JobResult::Failed(message) => assert!(message.contains("limit")),
            _ => panic!("expected a sequence-count limit failure"),
        }
    }

    #[test]
    fn common_scan_job_finds_short_features_and_offsets_ranges() {
        let sequence = "TTTTAGGAGGGGGGCCACCATGGAAAA".to_owned();
        let end = sequence.len();

        let job = BackgroundJob::start(JobRequest::CommonScan(CommonScanJob {
            doc: DocId(1),
            revision: 0,
            kind: SeqKind::Dna,
            sequence,
            circular: false,
            start: 2,
            end,
        }));

        let JobResult::CommonScan { matches, .. } = wait_for_result(&job) else {
            panic!("expected scan matches");
        };

        let start_of = |name: &str| {
            matches
                .iter()
                .find(|hit| hit.entry.name == name)
                .unwrap_or_else(|| panic!("{name} not found"))
                .ranges[0]
                .start
        };

        assert_eq!(start_of("Shine-Dalgarno RBS"), 4);
        assert_eq!(start_of("Kozak sequence"), 13);
    }

    #[test]
    fn common_scan_finds_a_feature_crossing_the_origin_of_a_circular_sequence() {
        let t7 = "TAATACGACTCACTATAGGG";
        let sequence = format!("{}ACACACACACACACAC{}", &t7[10..], &t7[..10]);
        let scan = |circular| {
            let job = BackgroundJob::start(JobRequest::CommonScan(CommonScanJob {
                doc: DocId(1),
                revision: 0,
                kind: SeqKind::Dna,
                end: sequence.len(),
                sequence: sequence.clone(),
                circular,
                start: 0,
            }));
            let JobResult::CommonScan { matches, .. } = wait_for_result(&job) else {
                panic!("expected scan matches");
            };
            matches
                .into_iter()
                .filter(|hit| hit.entry.name == "T7 promoter" && hit.strand == Strand::Forward)
                .collect::<Vec<_>>()
        };

        assert!(scan(false).is_empty());
        let found = scan(true);
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].ranges, vec![26..36, 0..10]);
    }

    #[test]
    fn oversized_read_is_skipped_not_fatal() {
        let view = |name: &str, len: usize| SequencingReadView {
            name: name.to_owned(),
            path: Default::default(),
            sequence: "ACGT".repeat(len / 4),
            quality: Vec::new(),
            chromatogram: None,
        };
        let reference = "ACGTTGCAAC".repeat(1000);
        let job = |reads| ReadComparisonJob {
            reference_doc: DocId(1),
            reference_name: "ref".to_owned(),
            reference: reference.clone(),
            circular: false,
            reverse_allowed: false,
            reads,
        };
        let cancel = AtomicBool::new(false);
        let progress = Arc::new(AtomicU32::new(0));
        // 5 000 × 10 000 = 50 M celdas > 40 M: se salta; la pequeña sí se alinea.
        let result = run_read_comparison(
            job(vec![view("huge", 5000), view("ok", 40)]),
            &cancel,
            &progress,
        );
        let JobResult::ReadComparison {
            reads,
            alignments,
            skipped,
            ..
        } = result
        else {
            panic!("el lote no debe fallar");
        };
        assert_eq!((reads.len(), alignments.len()), (1, 1));
        assert_eq!(skipped, ["huge"]);
        // Si ninguna cabe, falla con aviso.
        let result = run_read_comparison(job(vec![view("huge", 5000)]), &cancel, &progress);
        assert!(matches!(result, JobResult::Failed(_)));
    }
}
