use crate::ui::theme::{palette, spacing};
use eframe::egui;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::{Duration, Instant};

use crate::model::{Feature, SeqKind, Sequence};
use crate::report;
use crate::ui::alignment_dialog;
use crate::ui::alignment_dialog::{
    AlignmentDialogState, DialogResult, MsaRequest, PairwiseRequest,
};
use crate::ui::alignment_results_page;
use crate::ui::alignment_results_page::AlignmentResultsState;
use crate::ui::assembly_page::{self, AssemblyAction, AssemblyState};
use crate::ui::cloning_page::{self, CloningAction, CloningState};
use crate::ui::commands::HomeAction;
use crate::ui::feature_menu::{FeatureAlignments, FeatureRequest};
use crate::ui::golden_gate_page::{self, GoldenGateAction, GoldenGateState};
use crate::ui::home;
use crate::ui::job::{
    AutosaveJobData, BackgroundJob, CommonScanJob, FeatureAlignmentsJob, FindSimilarJob, FoldJob,
    JobRequest, JobResult, MsaJob, PairwiseJob,
};
use crate::ui::msa_results_page;
use crate::ui::msa_results_page::MsaResultsState;
use crate::ui::product_parts::{AssemblyPrimerAddition, Candidate, unique_primer_name};
use crate::ui::read_comparison_page::{self, ReadCompareDialogState, ReadComparisonState};
use crate::ui::recombination_page::{self, RecombinationAction, RecombinationState};
use crate::ui::sequencing_dialog::SequencingDialogState;
use crate::ui::sequencing_results_page::SequencingResultsState;
use crate::ui::seqview::{self, DocId, Document, StoredDocumentExt};
use crate::ui::settings;
use crate::ui::settings_window::{self, SettingsDraft};
use crate::ui::toolbar;
use crate::ui::window_frame::WindowFrame;
use crate::ui::{newseq, tabs, titlebar};
use crate::{export, formats};

use crate::session::{self, LoadedSession, SessionSaveError};

mod documents;
mod history;
mod jobs;
mod layout;
mod session_actions;
mod storage;

use self::storage::*;
use crate::config::config_path;

/// Información ligera de los documentos de secuencia para diálogos y
/// análisis entre documentos: identidad del documento, nombre, residuos y tipo.
type SequenceDocInfo = (DocId, String, String, SeqKind);

#[derive(Clone)]
struct CachedFeatureAlignments {
    doc: DocId,
    revision: u64,
    docs_revision: u64,
    feature: Feature,
    alignments: FeatureAlignments,
}

pub enum Tab {
    Home,
    NewSequence,
    Sequence(Box<Document>),
    AlignmentResults(Box<AlignmentResultsState>),
    MsaResults(Box<MsaResultsState>),
    SequencingResults(Box<SequencingResultsState>),
    ReadComparison(Box<ReadComparisonState>),
}

impl Tab {
    pub(crate) fn sequence(document: Document) -> Self {
        Self::Sequence(Box::new(document))
    }

    /// Documento con cambios sin guardar que se perdería con la pestaña.
    fn unsaved_document(&self) -> Option<&Document> {
        match self {
            Self::Sequence(document) if document.is_dirty() => Some(document),
            _ => None,
        }
    }

    fn is_dirty(&self) -> bool {
        self.unsaved_document().is_some()
    }
}

enum Choice {
    Export,
    SaveSession,
    Recover,
    Discard,
    Cancel,
}

enum ExportOutcome {
    Exported,
    Cancelled,
    Failed,
}

struct SaveAllFailure {
    name: String,
    path: PathBuf,
    reason: String,
}

impl Tab {
    pub fn title(&self) -> String {
        match self {
            Self::Home => tr!("Home", "Inicio").to_owned(),

            Self::NewSequence => tr!("New sequence", "Nueva secuencia").to_owned(),

            Self::Sequence(document) => {
                let name = &document.data.sequence.name;

                if document.is_dirty() {
                    format!("{name} •")
                } else {
                    name.clone()
                }
            }

            Self::AlignmentResults(state) => {
                let name = state.query_doc_name.clone();
                trf!("Alignment: {name}", "Alineamiento: {name}")
            }

            Self::MsaResults(state) => {
                let name = state
                    .result
                    .as_ref()
                    .and_then(|result| result.rows.first())
                    .map(|row| row.name.clone())
                    .unwrap_or_else(|| tr!("Multiple", "Múltiple").to_owned());
                trf!("MSA: {name}", "MSA: {name}")
            }

            Self::SequencingResults(state) => {
                let name = &state.report.dataset_name;
                trf!("Sequencing: {name}", "Secuenciación: {name}")
            }

            Self::ReadComparison(state) => {
                let name = &state.reference_name;
                trf!("Reads vs {name}", "Lecturas vs {name}")
            }
        }
    }
}

pub struct Salas {
    pub project_folder: Option<PathBuf>,
    pub recent_files: Vec<PathBuf>,
    pub recent_projects: Vec<PathBuf>,
    pub recent_sessions: Vec<PathBuf>,

    /// Project folder entries and whether each is a folder, read when the folder is opened or refreshed.
    pub project_files: Vec<(PathBuf, bool)>,
    /// Contenido de las subcarpetas desplegadas, cargado al desplegarlas.
    pub project_tree: std::collections::HashMap<PathBuf, Vec<(PathBuf, bool)>>,

    /// Preferencia del panel de proyecto. El auto-colapso la oculta en
    /// ventanas estrechas salvo que el usuario la haya fijado manualmente.
    project_panel_open: bool,
    project_panel_manual_override: bool,

    /// Último título enviado al viewport del sistema, para no repetir el
    /// comando en cada frame.
    window_title: String,
    /// Esquinas redondeadas y fondo transparente; solo lo activa `main`.
    pub rounded_window: bool,

    /// El tamaño inicial se ajusta una sola vez al monitor disponible.
    initial_window_sized: bool,

    /// Títulos de pestañas cacheados; se regeneran solo cuando cambia algo
    /// que pueda alterarlos.
    pub(crate) tab_titles: Vec<String>,
    tab_titles_revision: Option<u64>,

    /// Cache de información de documentos de secuencia.
    ///
    /// Evita clonar todas las secuencias en cada frame. Las revisiones
    /// permiten invalidarla solo cuando cambia el contenido.
    sequence_doc_infos: Arc<Vec<SequenceDocInfo>>,
    sequence_doc_revisions: Vec<u64>,

    /// Trabajo largo en curso (alineamiento, MSA, escaneo o búsqueda).
    background_job: Option<BackgroundJob>,

    /// Resultados de alineamientos de features ya calculados para las
    /// revisiones actuales de los documentos.
    feature_alignment_cache: Vec<CachedFeatureAlignments>,

    /// Ancestros no abiertos (de sesiones cargadas o pestañas cerradas), por uid.
    pub(crate) ancestors: std::collections::HashMap<String, crate::model::DocumentData>,

    pub tabs: Vec<Tab>,
    pub active: usize,

    pub error: Option<String>,

    /// Mensaje informativo, separado de los errores.
    pub notice: Option<String>,

    pub pending_close: Option<usize>,

    /// Sesión que se abrirá cuando el usuario decida qué hacer con los
    /// documentos sin guardar.
    pending_open_session: Option<PathBuf>,

    pub quit_pending: bool,
    pub allow_close: bool,

    /// Ruta de recuperación alternativa para tests de interfaz, de modo
    /// que el autoguardado no escriba en la configuración del usuario.
    #[cfg(test)]
    tests_autosave_path: Option<PathBuf>,

    /// Copia de recuperación disponible al arrancar.
    pub recovery_available: Option<PathBuf>,
    /// La copia de un arranque anterior sigue sin recuperar ni descartar.
    recovery_deferred: bool,
    /// Exportación a la espera de confirmar el aviso: pestaña, destino y texto.
    pending_export: Option<(usize, PathBuf, String)>,
    /// Documentos que faltan por exportar antes de salir; `Some` mientras dura
    /// Salir → Exportar. Un documento solo sale de la cola al exportarse.
    quit_exports: Option<Vec<DocId>>,

    /// Borrador de la ventana de ajustes mientras está abierta.
    settings_window: Option<SettingsDraft>,

    /// Ventana de Ayuda abierta (atajos o Acerca de).
    help_window: Option<crate::ui::help_window::HelpPage>,

    /// Estado efímero del diálogo de overlap extension PCR.
    assembly: AssemblyState,

    /// Estado efímero del diálogo de clonación por restricción.
    cloning: CloningState,

    /// Estado efímero del diálogo Golden Gate.
    golden_gate: GoldenGateState,
    recombination: RecombinationState,

    /// Estado efímero del diálogo de alineamiento.
    alignment_dialog: AlignmentDialogState,
    anneal_dialog: crate::ui::anneal_dialog::AnnealDialogState,
    fusion_dialog: crate::ui::fusion_dialog::FusionDialogState,
    crispr_dialog: crate::ui::crispr_dialog::CrisprDialogState,
    splice_dialog: crate::ui::splice_dialog::SpliceDialogState,

    /// Estado efímero del diálogo de secuenciación.
    sequencing_dialog: SequencingDialogState,

    /// Estado efímero del diálogo «Comparar con una referencia».
    read_compare_dialog: ReadCompareDialogState,
    contig_dialog: crate::ui::contig_dialog::ContigDialogState,

    /// Último autoguardado realizado.
    last_autosave: Option<Instant>,
    autosave_build: Option<AutosaveBuild>,
    autosave_retry_at: Option<Instant>,
    autosave_backoff: Duration,
}

/// Snapshots de autoguardado que se construyen de a un documento por frame,
/// en lugar de clonar toda la sesión en un solo frame.
///
/// La lista de documentos se fija al empezar. Las ediciones que ocurren
/// mientras se captura no reinician el build: cada documento se captura
/// una vez y el progreso ya obtenido se conserva. Es una instantánea de
/// recuperación best-effort, no un corte atómico de toda la sesión.
struct AutosaveBuild {
    path: PathBuf,
    snapshots: Vec<session::StoredDocument>,
    ids: Vec<DocId>,
    next: usize,
}

impl AutosaveBuild {
    fn new(path: PathBuf, documents: &[&Document]) -> Self {
        Self {
            path,
            snapshots: Vec::new(),
            ids: documents.iter().map(|d| d.id).collect(),
            next: 0,
        }
    }

    fn matches_session(&self, documents: &[&Document]) -> bool {
        documents.iter().map(|d| d.id).eq(self.ids.iter().copied())
    }

    fn is_complete(&self) -> bool {
        self.next == self.ids.len()
    }

    /// Captura como máximo un documento. Devuelve `false` si ya terminó.
    fn capture_next(&mut self, documents: &[&Document]) -> bool {
        let Some(document) = documents.get(self.next) else {
            return false;
        };

        self.snapshots
            .push(session::StoredDocument::from_document(document));
        self.next += 1;

        true
    }
}

const AUTOSAVE_BACKOFF_INITIAL: Duration = Duration::from_secs(30);
const AUTOSAVE_BACKOFF_MAX: Duration = Duration::from_secs(300);

impl Salas {
    /// Pestaña actual del documento `id`, si sigue abierto.
    pub(crate) fn document_index(&self, id: DocId) -> Option<usize> {
        self.tabs
            .iter()
            .position(|tab| matches!(tab, Tab::Sequence(document) if document.id == id))
    }

    /// Estado inicial sin tocar disco ni configuración del usuario.
    fn blank() -> Self {
        Self {
            project_folder: None,

            recent_files: Vec::new(),
            recent_projects: Vec::new(),
            recent_sessions: Vec::new(),

            project_files: Vec::new(),
            project_tree: std::collections::HashMap::new(),

            project_panel_open: true,
            project_panel_manual_override: false,

            window_title: String::new(),
            rounded_window: false,
            initial_window_sized: false,

            tab_titles: Vec::new(),
            tab_titles_revision: None,

            sequence_doc_infos: Arc::new(Vec::new()),
            sequence_doc_revisions: Vec::new(),

            background_job: None,

            feature_alignment_cache: Vec::new(),

            ancestors: Default::default(),

            tabs: vec![Tab::Home],

            active: 0,

            error: None,
            notice: None,

            pending_close: None,
            pending_open_session: None,
            quit_pending: false,
            allow_close: false,

            #[cfg(test)]
            tests_autosave_path: None,

            recovery_available: None,
            recovery_deferred: false,
            pending_export: None,
            quit_exports: None,

            settings_window: None,
            help_window: None,

            assembly: AssemblyState::default(),

            cloning: CloningState::default(),
            golden_gate: GoldenGateState::default(),
            recombination: RecombinationState::default(),

            alignment_dialog: AlignmentDialogState::new(),
            anneal_dialog: Default::default(),
            fusion_dialog: Default::default(),
            crispr_dialog: Default::default(),
            splice_dialog: Default::default(),

            sequencing_dialog: SequencingDialogState::new(),

            read_compare_dialog: ReadCompareDialogState::default(),
            contig_dialog: Default::default(),

            last_autosave: None,
            autosave_build: None,
            autosave_retry_at: None,
            autosave_backoff: AUTOSAVE_BACKOFF_INITIAL,
        }
    }

    /// Constructor determinista para tests de interfaz y snapshots.
    ///
    /// No lee listas recientes, sesiones ni copias de recuperación.
    #[cfg(test)]
    pub(crate) fn for_tests() -> Self {
        let mut app = Self::blank();
        // Kittest fija el tamaño del harness; no debe recibir un resize.
        app.initial_window_sized = true;
        app.tests_autosave_path = Some(test_autosave_path());
        app
    }

    /// Ruta usada por el autoguardado, separada en tests para no tocar
    /// la recuperación real del usuario.
    fn autosave_path(&self) -> Option<PathBuf> {
        #[cfg(test)]
        if let Some(path) = &self.tests_autosave_path {
            return Some(path.clone());
        }

        recovery_path()
    }

    fn sequence_file_dialog() -> Option<PathBuf> {
        rfd::FileDialog::new()
            .add_filter(
                tr!("Sequences", "Secuencias"),
                &formats::openable_extensions(),
            )
            .pick_file()
    }
}

#[cfg(test)]
fn test_autosave_path() -> PathBuf {
    use std::sync::atomic::{AtomicUsize, Ordering};

    static NEXT: AtomicUsize = AtomicUsize::new(0);

    std::env::temp_dir().join(format!(
        "salas-test-recovery-{}-{}.grsx",
        std::process::id(),
        NEXT.fetch_add(1, Ordering::Relaxed),
    ))
}

impl Default for Salas {
    fn default() -> Self {
        Self {
            recent_files: load_list(RECENT_FILES),
            recent_projects: load_list(RECENT_PROJECTS),
            recent_sessions: load_recent_sessions(),
            recovery_available: recovery_path().filter(|path| path.exists()),
            ..Self::blank()
        }
    }
}

#[cfg(test)]
pub(crate) mod tests;
#[cfg(test)]
mod ui_tests;
