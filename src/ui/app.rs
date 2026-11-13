use crate::ui::theme::{palette, spacing};
use eframe::egui;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::{Duration, Instant};

use crate::home::{self, HomeAction};
use crate::model::{Feature, SeqKind, Sequence};
use crate::report;
use crate::seqview::{self, Document};
use crate::ui::alignment_dialog;
use crate::ui::alignment_dialog::{
    AlignmentDialogState, DialogResult, MsaRequest, PairwiseRequest,
};
use crate::ui::alignment_results_page;
use crate::ui::alignment_results_page::AlignmentResultsState;
use crate::ui::assembly_page::{self, AssemblyAction, AssemblyPrimerAddition, AssemblyState};
use crate::ui::doc_tabs::DocTab;
use crate::ui::feature_menu::{FeatureAlignments, FeatureRequest};
use crate::ui::job::{
    AutosaveJobData, BackgroundJob, CommonScanJob, FeatureAlignmentsJob, FindSimilarJob,
    JobRequest, JobResult, MsaJob, PairwiseJob,
};
use crate::ui::msa_results_page;
use crate::ui::msa_results_page::MsaResultsState;
use crate::ui::status_bar;
use crate::ui::window_frame::WindowFrame;
use crate::{export, formats, newseq, tabs, titlebar};

use crate::session::{self, LoadedSession, SessionSaveError};

/// Información ligera de los documentos de secuencia para diálogos y
/// análisis entre documentos: índice de pestaña, nombre, residuos y tipo.
type SequenceDocInfo = (usize, String, String, SeqKind);

#[derive(Clone)]
struct CachedFeatureAlignments {
    doc_tab: usize,
    revision: u64,
    docs_revision: u64,
    feature: Feature,
    alignments: FeatureAlignments,
}

pub enum Tab {
    Home,
    NewSequence,
    Sequence(Box<Document>),
    AlignmentResults(AlignmentResultsState),
    MsaResults(MsaResultsState),
}

impl Tab {
    fn sequence(document: Document) -> Self {
        Self::Sequence(Box::new(document))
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
            Self::Home => "Home".to_owned(),

            Self::NewSequence => "New Sequence".to_owned(),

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
                format!("Alignment: {name}")
            }

            Self::MsaResults(state) => {
                let name = state
                    .result
                    .as_ref()
                    .and_then(|result| result.rows.first())
                    .map(|row| row.name.clone())
                    .unwrap_or_else(|| "Multiple".to_owned());
                format!("MSA: {name}")
            }
        }
    }
}

pub struct GeneRs {
    pub project_folder: Option<PathBuf>,
    pub recent_files: Vec<PathBuf>,
    pub recent_projects: Vec<PathBuf>,
    pub recent_sessions: Vec<PathBuf>,

    /// Archivos del proyecto abierto, ordenados y sin ocultos. Se
    /// refresca al abrir la carpeta o bajo petición, nunca por frame.
    pub project_files: Vec<PathBuf>,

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

    /// Copia de recuperación disponible al arrancar.
    pub recovery_available: Option<PathBuf>,
    pending_export: Option<(PathBuf, String)>,

    /// Estado efímero del diálogo de overlap extension PCR.
    assembly: AssemblyState,

    /// Estado efímero del diálogo de alineamiento.
    alignment_dialog: AlignmentDialogState,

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
    document_count: usize,
    active_index: Option<usize>,
    next: usize,
}

impl AutosaveBuild {
    fn new(path: PathBuf, documents: &[&Document], active_index: Option<usize>) -> Self {
        Self {
            path,
            snapshots: Vec::new(),
            document_count: documents.len(),
            active_index,
            next: 0,
        }
    }

    fn matches_session(&self, documents: &[&Document]) -> bool {
        documents.len() == self.document_count
    }

    fn is_complete(&self) -> bool {
        self.next == self.document_count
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

const AUTOSAVE_INTERVAL: Duration = Duration::from_secs(120);
const AUTOSAVE_BACKOFF_INITIAL: Duration = Duration::from_secs(30);
const AUTOSAVE_BACKOFF_MAX: Duration = Duration::from_secs(300);

impl Default for GeneRs {
    fn default() -> Self {
        Self {
            project_folder: None,

            recent_files: load_list("recent_files.txt"),

            recent_projects: load_list("recent_projects.txt"),
            recent_sessions: load_recent_sessions(),

            project_files: Vec::new(),

            sequence_doc_infos: Arc::new(Vec::new()),
            sequence_doc_revisions: Vec::new(),

            background_job: None,

            feature_alignment_cache: Vec::new(),

            tabs: vec![Tab::Home],

            active: 0,

            error: None,
            notice: None,

            pending_close: None,
            pending_open_session: None,
            quit_pending: false,
            allow_close: false,

            recovery_available: recovery_path().filter(|path| path.exists()),
            pending_export: None,

            assembly: AssemblyState::default(),

            alignment_dialog: AlignmentDialogState::new(),

            last_autosave: None,
            autosave_build: None,
            autosave_retry_at: None,
            autosave_backoff: AUTOSAVE_BACKOFF_INITIAL,
        }
    }
}

impl GeneRs {
    fn sequence_file_dialog() -> Option<PathBuf> {
        rfd::FileDialog::new()
            .add_filter(
                "Secuencias",
                &[
                    "fa", "fasta", "fna", "faa", "fas", "gb", "gbk", "genbank", "gbff", "dna",
                ],
            )
            .pick_file()
    }

    pub fn open_sequence(&mut self, path: PathBuf) {
        match formats::read_imported_path(&path) {
            Ok(imported) => {
                if imported.is_empty() {
                    self.error = Some(format!(
                        "{}: el archivo no contiene secuencias.",
                        home::file_name(&path),
                    ));
                    return;
                }

                self.error = None;
                self.notice = None;

                self.recent_files.retain(|candidate| candidate != &path);

                self.recent_files.insert(0, path.clone());

                self.recent_files.truncate(10);

                save_list("recent_files.txt", &self.recent_files);

                let mut import_warnings = Vec::new();
                for imported in imported {
                    import_warnings.extend(imported.sequence.warnings.iter().cloned());
                    let document = if path
                        .extension()
                        .and_then(|value| value.to_str())
                        .is_some_and(|ext| ext.eq_ignore_ascii_case("dna"))
                    {
                        let mut data = crate::model::DocumentData::new(imported.sequence);
                        data.primers = imported.primers;
                        let mut document = Document::from_data(data);
                        document.storage.source = Some(path.clone());
                        document
                    } else {
                        Document::from_import(imported.sequence, path.clone())
                    };

                    self.tabs.push(Tab::sequence(document));
                }

                self.active = self.tabs.len() - 1;
                if !import_warnings.is_empty() {
                    self.notice = Some(format!(
                        "Importación completada con {} advertencias. \
     Puedes consultarlas en el documento correspondiente.",
                        import_warnings.len()
                    ));
                }
            }

            Err(error) => {
                self.error = Some(format!("{}: {error}", home::file_name(&path),));
            }
        }
    }

    fn remember_session(&mut self, path: &PathBuf) {
        if !path.exists() {
            return;
        }
        self.recent_sessions.retain(|candidate| candidate != path);
        self.recent_sessions.insert(0, path.clone());
        self.recent_sessions.truncate(10);
        save_list("recent_sessions.txt", &self.recent_sessions);
    }

    fn autosave_if_needed(&mut self, ctx: &egui::Context) {
        let now = Instant::now();

        // Check if autosave background job completed
        if let Some(job) = self.background_job.take() {
            match job.try_recv() {
                Some(JobResult::Autosave { success, error }) => {
                    if success {
                        self.last_autosave = Some(now);
                        self.autosave_retry_at = None;
                        self.autosave_backoff = AUTOSAVE_BACKOFF_INITIAL;
                    } else if let Some(error) = error {
                        self.notice = Some(format!(
                            "No se pudo autoguardar: {error}. Se reintentará en {} s.",
                            self.autosave_backoff.as_secs(),
                        ));
                        self.autosave_retry_at = Some(now + self.autosave_backoff);
                        self.autosave_backoff =
                            (self.autosave_backoff * 2).min(AUTOSAVE_BACKOFF_MAX);
                    }
                }
                Some(JobResult::Cancelled) => {
                    // Worker was cancelled - treat as retry needed
                    self.autosave_retry_at = Some(now + self.autosave_backoff);
                    self.autosave_backoff = (self.autosave_backoff * 2).min(AUTOSAVE_BACKOFF_MAX);
                }
                Some(other) => {
                    // Put back any unexpected result
                    self.background_job = Some(job);
                    self.handle_job_result(other);
                }
                None => {
                    self.background_job = Some(job);
                }
            }
        }

        if !self.has_unsaved() {
            self.last_autosave = None;
            self.autosave_build = None;
            self.autosave_retry_at = None;
            return;
        }

        if self.background_job.is_some() {
            ctx.request_repaint_after(Duration::from_secs(1));
            return;
        }

        if let Some(retry_at) = self.autosave_retry_at
            && retry_at > now
        {
            ctx.request_repaint_after(retry_at - now);
            return;
        }

        let due = self
            .last_autosave
            .is_none_or(|started| started.elapsed() >= AUTOSAVE_INTERVAL);

        if !due {
            if let Some(started) = self.last_autosave {
                ctx.request_repaint_after(
                    AUTOSAVE_INTERVAL
                        .saturating_sub(started.elapsed())
                        .max(Duration::from_secs(1)),
                );
            }
            return;
        }

        let Some(path) = recovery_path() else {
            return;
        };

        if let Some(mut build) = self.autosave_build.take() {
            let docs = self.session_documents();

            if build.matches_session(&docs) {
                if !build.is_complete() {
                    build.active_index = self.active_session_index();
                    build.capture_next(&docs);

                    self.autosave_build = Some(build);
                    ctx.request_repaint();
                    return;
                }

                if !build.snapshots.is_empty() {
                    let active_index = self.active_session_index();
                    self.background_job = Some(BackgroundJob::start(JobRequest::Autosave(
                        AutosaveJobData {
                            path: build.path,
                            documents: build.snapshots,
                            active_index,
                        },
                    )));
                    ctx.request_repaint_after(Duration::from_secs(1));
                    return;
                }
            }
        }

        let docs = self.session_documents();
        if docs.is_empty() {
            return;
        }

        let active_index = self.active_session_index();
        self.autosave_build = Some(AutosaveBuild::new(path, &docs, active_index));
        ctx.request_repaint();
    }

    fn recovery_dialog(&mut self, ctx: &egui::Context) {
        let Some(path) = self.recovery_available.clone() else {
            return;
        };

        let mut choice = None;

        let modal = egui::Modal::new(egui::Id::NULL.with("recovery_modal")).show(ctx, |ui| {
            ui.set_width(440.0);

            ui.heading("Recuperación disponible");

            ui.add_space(spacing::SP_XS);

            ui.label(
                "Se ha encontrado una copia de recuperación \
             con cambios recientes.",
            );

            ui.add_space(spacing::SP_MD);

            ui.horizontal_wrapped(|ui| {
                if ui.button("Recuperar copia").clicked() {
                    choice = Some(Choice::Recover);
                }

                if ui.button("Descartar copia").clicked() {
                    choice = Some(Choice::Discard);
                }

                if ui.button("Decidir más tarde").clicked() {
                    choice = Some(Choice::Cancel);
                }
            });
        });

        if choice.is_none() && modal.should_close() {
            choice = Some(Choice::Cancel);
        }

        match choice {
            Some(Choice::Recover) => {
                match session::load_session(&path) {
                    Ok(LoadedSession {
                        documents,
                        active_document,
                        ..
                    }) => {
                        self.tabs.retain(|tab| matches!(tab, Tab::Home));

                        for document in documents {
                            self.tabs.push(Tab::sequence(document));
                        }

                        self.active = active_document.map(|index| index + 1).unwrap_or(1);

                        self.notice = Some("Copia de recuperación restaurada.".to_owned());
                    }

                    Err(error) => {
                        self.error = Some(error.to_string());
                    }
                }

                self.recovery_available = None;
            }

            Some(Choice::Discard) => {
                discard_recovery();

                self.recovery_available = None;
            }

            Some(Choice::Cancel) => {
                self.recovery_available = None;
            }

            Some(Choice::Export) | Some(Choice::SaveSession) => {
                // Estas opciones no se ofrecen en el diálogo
                // de recuperación; se mantienen para que el
                // patrón sea exhaustivo.
            }

            None => {}
        }
    }

    /// Solicita abrir una sesión.
    ///
    /// Si hay documentos sin guardar no se descarta nada: la apertura
    /// queda pendiente hasta que el usuario confirme en el diálogo.
    pub fn open_session(&mut self, path: PathBuf) {
        if self.has_unsaved() {
            self.pending_open_session = Some(path);
        } else {
            self.open_session_now(path);
        }
    }

    fn open_session_now(&mut self, path: PathBuf) {
        match session::load_session(&path) {
            Ok(LoadedSession {
                documents,
                active_document,
                ..
            }) => {
                if documents.is_empty() {
                    self.error = Some("La sesión no contiene documentos.".to_owned());

                    return;
                }

                self.error = None;
                self.notice = None;
                self.feature_alignment_cache.clear();

                // Conservamos Home y sustituimos los documentos abiertos
                // por los contenidos en la sesión.
                self.tabs.retain(|tab| matches!(tab, Tab::Home));

                for document in documents {
                    self.tabs.push(Tab::sequence(document));
                }

                self.active = active_document.map(|index| index + 1).unwrap_or(1);

                self.notice = Some(format!(
                    "Sesión abierta: {} documento(s).",
                    self.tabs.len() - 1,
                ));
                self.remember_session(&path);
            }

            Err(error) => {
                self.error = Some(error.to_string());
            }
        }
    }

    /// Aplica la decisión del diálogo que protege documentos sucios al
    /// abrir otra sesión. Está separado de egui para poder probar las tres
    /// decisiones sin simular un modal.
    fn resolve_pending_open_session(&mut self, choice: Choice) {
        let Some(path) = self.pending_open_session.clone() else {
            return;
        };

        match choice {
            Choice::SaveSession => match self.save_session_active(false) {
                Ok(()) => {
                    self.pending_open_session = None;
                    self.open_session_now(path);
                }

                // El usuario canceló el diálogo de guardado: la apertura
                // sigue pendiente para que pueda elegir otra opción.
                Err(SessionSaveError::InvalidSession { .. }) => {}

                Err(error) => {
                    self.error = Some(error.to_string());
                    self.pending_open_session = None;
                }
            },

            Choice::Discard => {
                self.pending_open_session = None;
                self.open_session_now(path);
            }

            Choice::Cancel => {
                self.pending_open_session = None;
            }

            _ => {}
        }
    }

    fn session_documents(&self) -> Vec<&Document> {
        self.tabs
            .iter()
            .filter_map(|tab| match tab {
                Tab::Sequence(document) => Some(document.as_ref()),

                _ => None,
            })
            .collect()
    }

    fn active_session_index(&self) -> Option<usize> {
        let mut index = None;

        for (position, tab) in self.tabs.iter().enumerate() {
            if matches!(tab, Tab::Sequence(_)) && position == self.active {
                index = Some(self.session_documents().len() - 1);
            }
        }

        index
    }

    fn session_dialog(&self, document: Option<&Document>) -> Option<PathBuf> {
        let mut dialog = rfd::FileDialog::new()
            .set_title("Guardar sesión")
            .add_filter("gene-rs session", &["grsx"]);

        let default_name = document
            .map(|document| format!("{}.grsx", document.data.sequence.name,))
            .unwrap_or_else(|| "session.grsx".to_owned());

        dialog = dialog.set_file_name(default_name);

        let directory = document
            .and_then(|document| {
                document
                    .storage
                    .save_path
                    .as_ref()
                    .or(document.storage.source.as_ref())
            })
            .and_then(|path| path.parent());

        if let Some(directory) = directory {
            dialog = dialog.set_directory(directory);
        }

        dialog.add_filter("gene-rs session", &["grsx"]).save_file()
    }

    fn save_session_active(&mut self, choose_new_path: bool) -> Result<(), SessionSaveError> {
        let documents = self.session_documents();

        if documents.is_empty() {
            return Err(SessionSaveError::InvalidSession {
                path: None,
                message: "No hay documentos que guardar.".to_owned(),
            });
        }

        let active_index = self.active_session_index();

        let target = {
            let active_document = active_index.and_then(|index| documents.get(index)).copied();

            let existing_path = active_document
                .and_then(|document| document.storage.save_path.clone())
                .or_else(|| {
                    documents
                        .iter()
                        .find_map(|document| document.storage.save_path.clone())
                });

            if !choose_new_path {
                existing_path.or_else(|| self.session_dialog(active_document))
            } else {
                self.session_dialog(active_document)
            }
        };

        let Some(mut path) = target else {
            return Err(SessionSaveError::InvalidSession {
                path: None,
                message: "Guardado cancelado.".to_owned(),
            });
        };

        if path
            .extension()
            .and_then(|extension| extension.to_str())
            .map(|extension| extension.eq_ignore_ascii_case("grsx"))
            != Some(true)
        {
            path.set_extension("grsx");
        }

        self.write_session(path.clone())?;
        self.remember_session(&path);

        self.error = None;

        self.notice = Some(format!("Sesión guardada en {}.", path.display(),));

        Ok(())
    }

    /// Guarda todos los documentos en una ruta `.grsx` ya decidida.
    ///
    /// No actualiza la lista de sesiones recientes; las pruebas lo usan
    /// para no tocar la configuración del usuario.
    fn write_session(&mut self, path: PathBuf) -> Result<(), SessionSaveError> {
        let active_index = self.active_session_index();
        let document_refs: Vec<&Document> = self.session_documents();

        session::save_session(&path, &document_refs, active_index)?;

        for document in self.tabs.iter_mut().filter_map(|tab| match tab {
            Tab::Sequence(document) => Some(document),

            _ => None,
        }) {
            document.storage.save_path = Some(path.clone());

            document.mark_saved();
        }

        Ok(())
    }

    /// Guardado nativo usado por Ctrl+S y por el menú File.
    fn save_native_active(&mut self, choose_new_path: bool) {
        if let Err(error) = self.try_save_native(choose_new_path) {
            self.error = Some(error.to_string());
        }
    }

    /// Variante que distingue cancelación, éxito y error para los
    /// diálogos de cierre: solo se cierra si el guardado terminó bien.
    fn try_save_native(&mut self, choose_new_path: bool) -> Result<bool, SessionSaveError> {
        match self.save_session_active(choose_new_path) {
            Ok(()) => Ok(true),

            // Cancelar o no tener documentos no es un error visible.
            Err(SessionSaveError::InvalidSession { .. }) => Ok(false),

            Err(error) => Err(error),
        }
    }

    fn save_all(&mut self) {
        let dirty_indices: Vec<usize> = self
            .tabs
            .iter()
            .enumerate()
            .filter_map(|(index, tab)| match tab {
                Tab::Sequence(document) if document.is_dirty() => Some(index),
                _ => None,
            })
            .collect();

        if dirty_indices.is_empty() {
            self.error = None;
            self.notice = Some("Todos los documentos ya están guardados.".to_owned());
            return;
        }

        let mut groups: Vec<(PathBuf, Vec<usize>)> = Vec::new();
        let mut failures = Vec::new();
        let mut saved_count = 0;
        let mut cancelled_count = 0;

        for index in dirty_indices {
            let path = match self.tabs.get(index) {
                Some(Tab::Sequence(document)) => document.storage.save_path.clone(),
                _ => None,
            };

            let path = match path {
                Some(path) => Some(path),
                None => {
                    let document = match self.tabs.get(index) {
                        Some(Tab::Sequence(document)) => document,
                        _ => continue,
                    };

                    self.session_dialog(Some(document))
                }
            };

            let Some(mut path) = path else {
                cancelled_count += 1;
                continue;
            };

            if path
                .extension()
                .and_then(|extension| extension.to_str())
                .map(|extension| extension.eq_ignore_ascii_case("grsx"))
                != Some(true)
            {
                path.set_extension("grsx");
            }

            if let Some((_, indices)) = groups.iter_mut().find(|(candidate, _)| *candidate == path)
            {
                indices.push(index);
            } else {
                groups.push((path, vec![index]));
            }
        }

        for (path, indices) in groups {
            let dirty_indices = indices;
            let session_indices: Vec<usize> = self
                .tabs
                .iter()
                .enumerate()
                .filter_map(|(index, tab)| match tab {
                    Tab::Sequence(document)
                        if document.storage.save_path.as_ref() == Some(&path) =>
                    {
                        Some(index)
                    }
                    _ => None,
                })
                .collect();

            let all_indices = if session_indices.is_empty() {
                dirty_indices.clone()
            } else {
                session_indices
            };

            let documents: Vec<&Document> = all_indices
                .iter()
                .filter_map(|&index| match self.tabs.get(index) {
                    Some(Tab::Sequence(document)) => Some(document.as_ref()),
                    _ => None,
                })
                .collect();
            let active_document = all_indices.iter().position(|&index| index == self.active);

            match session::save_session(&path, &documents, active_document) {
                Ok(()) => {
                    for index in dirty_indices {
                        if let Some(Tab::Sequence(document)) = self.tabs.get_mut(index) {
                            saved_count += 1;
                            document.storage.save_path = Some(path.clone());
                            document.mark_saved();
                        }
                    }
                }
                Err(error) => {
                    for index in dirty_indices {
                        if let Some(Tab::Sequence(document)) = self.tabs.get(index) {
                            failures.push(SaveAllFailure {
                                name: document.data.sequence.name.clone(),
                                path: path.clone(),
                                reason: error.to_string(),
                            });
                        }
                    }
                }
            }
        }

        self.error = None;
        if failures.is_empty() {
            if cancelled_count == 0 {
                self.notice =
                    Some("Todos los documentos modificados se guardaron correctamente.".to_owned());
            } else if saved_count == 0 {
                self.notice = Some("Guardado cancelado.".to_owned());
            } else {
                self.notice = Some(format!(
                    "Se guardaron {saved_count} documento(s); se canceló el guardado de \
                     {cancelled_count}."
                ));
            }
        } else {
            let details = failures
                .iter()
                .map(|failure| {
                    format!(
                        "«{}» en {}: {}",
                        failure.name,
                        failure.path.display(),
                        failure.reason
                    )
                })
                .collect::<Vec<_>>()
                .join("\n");
            if saved_count > 0 {
                self.notice = Some(format!(
                    "Guardado parcial. Fallaron {} documento(s):\n{}",
                    failures.len(),
                    details
                ));
            } else {
                self.error = Some(format!("No se pudo guardar ningún documento:\n{}", details));
                self.notice = None;
            }
        }
    }

    fn unique_document_name(&self, base: &str) -> String {
        let candidate = |suffix: &str| format!("{base} ({suffix})");
        let mut name = candidate("copy");
        let mut number = 2;
        while self.tabs.iter().any(
            |tab| matches!(tab, Tab::Sequence(document) if document.data.sequence.name == name),
        ) {
            name = candidate(&format!("copy {number}"));
            number += 1;
        }
        name
    }

    /// Conserva el nombre elegido y solo añade un sufijo si ya está en uso.
    fn available_document_name(&self, base: &str) -> String {
        let taken = self.tabs.iter().any(
            |tab| matches!(tab, Tab::Sequence(document) if document.data.sequence.name == base),
        );

        if taken {
            self.unique_document_name(base)
        } else {
            base.to_owned()
        }
    }

    fn duplicate_active_document(&mut self) {
        let Some(Tab::Sequence(document)) = self.tabs.get(self.active) else {
            return;
        };
        let name = self.unique_document_name(&document.data.sequence.name);
        let mut duplicate = document.duplicate();
        duplicate.data.sequence.name = name;
        self.tabs.push(Tab::sequence(duplicate));
        self.active = self.tabs.len() - 1;
    }

    fn create_selection_document(&mut self) {
        let Some(Tab::Sequence(document)) = self.tabs.get(self.active) else {
            return;
        };
        let name = self.unique_document_name(&format!("{} selection", document.data.sequence.name));
        let Some(selection) = document.selection_copy(name) else {
            return;
        };
        self.tabs.push(Tab::sequence(selection));
        self.active = self.tabs.len() - 1;
    }

    fn create_versioned_copy(&mut self) {
        let Some(Tab::Sequence(document)) = self.tabs.get(self.active) else {
            return;
        };
        let base = document.data.sequence.name.clone();
        let name = self.unique_versioned_name(&base);
        let mut copy = document.duplicate();
        copy.data.sequence.name = name;
        self.tabs.push(Tab::sequence(copy));
        self.active = self.tabs.len() - 1;
    }

    fn unique_versioned_name(&self, base: &str) -> String {
        for version in 1.. {
            let candidate = format!("{base} v{version}");
            if !self.tabs.iter().any(
                |tab| matches!(tab, Tab::Sequence(document) if document.data.sequence.name == candidate),
            ) {
                return candidate;
            }
        }
        format!("{base} v{}", usize::MAX)
    }

    fn generate_report(&mut self) {
        let Some(Tab::Sequence(document)) = self.tabs.get(self.active) else {
            return;
        };
        let default_name = format!("{}.md", document.data.sequence.name);
        let Some(path) = rfd::FileDialog::new()
            .set_title("Generar informe")
            .set_file_name(default_name)
            .add_filter("Markdown", &["md", "markdown"])
            .save_file()
        else {
            return;
        };
        match report::write_path(&document.data, &path) {
            Ok(destination) => {
                self.error = None;
                self.notice = Some(format!("Informe generado en {}.", destination.display()));
            }
            Err(error) => {
                self.error = Some(format!(
                    "No se pudo escribir el informe «{}»: {error}.",
                    path.display()
                ));
            }
        }
    }

    fn save_versioned_session(&mut self) {
        let Some(source) = self.tabs.get(self.active).and_then(|tab| match tab {
            Tab::Sequence(document) => document.storage.save_path.clone(),
            _ => None,
        }) else {
            self.error = Some("La sesión activa no tiene una ruta de guardado válida.".to_owned());
            return;
        };
        let default_path = next_versioned_path(&source);
        let Some(selected) = rfd::FileDialog::new()
            .set_title("Guardar copia versionada")
            .set_file_name(
                default_path
                    .file_name()
                    .and_then(|value| value.to_str())
                    .unwrap_or("session-v2.grsx"),
            )
            .add_filter("gene-rs session", &["grsx"])
            .save_file()
        else {
            return;
        };
        let destination = next_versioned_path(&selected);
        let mut copies = Vec::new();
        for document in self.session_documents() {
            let mut copy = Document::from_data(document.data.clone());
            copy.storage.source = document.storage.source.clone();
            copy.storage.export_path = document.storage.export_path.clone();
            copy.storage.save_path = Some(destination.clone());
            copy.apply_workspace(&document.workspace());
            copies.push(copy);
        }
        let references = copies.iter().collect::<Vec<_>>();
        match session::save_session(&destination, &references, self.active_session_index()) {
            Ok(()) => {
                self.error = None;
                self.notice = Some(format!(
                    "Copia versionada guardada en {}.",
                    destination.display()
                ));
            }
            Err(error) => {
                self.error = Some(error.to_string());
            }
        }
    }

    fn request_close(&mut self, index: usize) {
        let dirty = matches!(
            self.tabs.get(index),
            Some(Tab::Sequence(document))
                if document.is_dirty()
        );

        if dirty {
            self.pending_close = Some(index);
        } else {
            self.close_tab(index);
        }
    }

    fn unsaved_dialog(&mut self, ctx: &egui::Context) {
        let Some(index) = self.pending_close else {
            return;
        };

        let name = match self.tabs.get(index) {
            Some(Tab::Sequence(document)) => document.data.sequence.name.clone(),

            _ => {
                self.pending_close = None;
                return;
            }
        };

        let mut choice = None;

        let modal = egui::Modal::new(egui::Id::NULL.with("unsaved_modal")).show(ctx, |ui| {
            ui.set_width(430.0);

            ui.heading("Cambios pendientes");

            ui.add_space(spacing::SP_XS);

            ui.label(format!("«{name}» contiene cambios sin guardar.",));

            ui.weak(
                "Guardar conserva la secuencia, las anotaciones, los primers \
                 y las condiciones de PCR en un archivo .grsx. Exportar a \
                 FASTA o GenBank no conserva todos esos datos.",
            );

            ui.add_space(spacing::SP_MD);

            ui.horizontal_wrapped(|ui| {
                if ui.button("Exportar secuencia…").clicked() {
                    choice = Some(Choice::Export);
                }

                if ui.button("Guardar").clicked() {
                    choice = Some(Choice::SaveSession);
                }

                if ui.button("Descartar y cerrar").clicked() {
                    choice = Some(Choice::Discard);
                }

                if ui.button("Cancelar").clicked() {
                    choice = Some(Choice::Cancel);
                }
            });
        });

        if choice.is_none() && modal.should_close() {
            choice = Some(Choice::Cancel);
        }

        match choice {
            Some(Choice::Export) => {
                self.active = index;

                self.export_active(false);

                // Exportar no equivale a guardar el documento.
                // La pestaña permanece abierta.
                self.pending_close = None;
            }

            Some(Choice::Discard) => {
                self.close_tab(index);
                self.pending_close = None;
            }

            Some(Choice::Cancel) => {
                self.pending_close = None;
            }

            Some(Choice::SaveSession) => {
                self.active = index;

                match self.try_save_native(false) {
                    Ok(true) => {
                        self.close_tab(index);
                        self.pending_close = None;
                    }

                    // El usuario canceló el guardado: seguirá abierto
                    // el diálogo para que pueda elegir otra opción.
                    Ok(false) => {}

                    Err(error) => {
                        self.error = Some(error.to_string());

                        self.pending_close = None;
                    }
                }
            }

            Some(Choice::Recover) => {
                // La recuperación solo se ofrece al arrancar.
            }

            None => {}
        }
    }

    fn pending_open_session_dialog(&mut self, ctx: &egui::Context) {
        let Some(path) = self.pending_open_session.clone() else {
            return;
        };

        let names: Vec<String> = self
            .tabs
            .iter()
            .filter_map(|tab| match tab {
                Tab::Sequence(document) if document.is_dirty() => {
                    Some(document.data.sequence.name.clone())
                }

                _ => None,
            })
            .collect();

        if names.is_empty() {
            self.pending_open_session = None;
            self.open_session_now(path);
            return;
        }

        let mut choice = None;

        let modal = egui::Modal::new(egui::Id::NULL.with("open_session_modal")).show(ctx, |ui| {
            ui.set_width(460.0);

            ui.heading("Cambios pendientes");

            ui.add_space(spacing::SP_XS);

            ui.label(format!(
                "Vas a abrir «{}». Estos documentos contienen cambios sin guardar:",
                home::file_name(&path),
            ));

            for name in &names {
                ui.label(format!("• {name}",));
            }

            ui.add_space(spacing::SP_SM);

            ui.weak(
                "Guardar escribe la sesión completa en un archivo .grsx. \
                 Descartar perderá los cambios de los documentos actuales.",
            );

            ui.add_space(spacing::SP_MD);

            ui.horizontal_wrapped(|ui| {
                if ui.button("Guardar y abrir").clicked() {
                    choice = Some(Choice::SaveSession);
                }

                if ui.button("Descartar y abrir").clicked() {
                    choice = Some(Choice::Discard);
                }

                if ui.button("Cancelar").clicked() {
                    choice = Some(Choice::Cancel);
                }
            });
        });

        if choice.is_none() && modal.should_close() {
            choice = Some(Choice::Cancel);
        }

        if let Some(choice) = choice {
            self.resolve_pending_open_session(choice);
        }
    }

    fn assembly_dialog(&mut self, ctx: &egui::Context) {
        if !self.assembly.open {
            return;
        }

        let output = {
            let candidates: Vec<assembly_page::Candidate<'_>> = self
                .tabs
                .iter()
                .enumerate()
                .filter_map(|(tab, value)| match value {
                    Tab::Sequence(document) => Some(assembly_page::Candidate {
                        tab,
                        sequence: &document.data.sequence,
                        source: document.storage.source.clone(),
                        primers: &document.data.primers,
                        reaction: document.data.reaction,
                    }),

                    _ => None,
                })
                .collect();

            assembly_page::show(ctx, &candidates, &mut self.assembly)
        };

        match output {
            Some(AssemblyAction::Create(output)) => {
                let name = self.available_document_name(&output.name);

                let mut document = Document::from_data(output.data);

                document.data.sequence.name = name;

                self.tabs.push(Tab::sequence(document));

                self.active = self.tabs.len() - 1;

                self.error = None;
                self.notice =
                    Some("Producto de ensamblaje abierto en una pestaña nueva.".to_owned());
            }

            Some(AssemblyAction::AddPrimer(addition)) => self.add_assembly_primer(addition),

            None => {}
        }
    }

    fn alignment_dialog(&mut self, ctx: &egui::Context) {
        if !self.alignment_dialog.open {
            return;
        }

        let seq_doc_infos = Arc::clone(&self.sequence_doc_infos);
        let output =
            alignment_dialog::show(ctx, &mut self.alignment_dialog, seq_doc_infos.as_slice());

        if let Some(result) = output {
            if self.background_job.is_some() {
                self.error = Some("Ya hay un trabajo en curso. Espera o cancélalo.".to_owned());
                return;
            }

            match result {
                DialogResult::Pairwise(request) => self.start_pairwise_job(request),
                DialogResult::Multiple(request) => self.start_msa_job(request),
            }
        }
    }

    fn start_pairwise_job(&mut self, request: PairwiseRequest) {
        let query_doc_name = if self.alignment_dialog.use_manual_query {
            self.alignment_dialog
                .manual_query_name
                .clone()
                .unwrap_or_else(|| "Manual Sequence".to_string())
        } else if let Some(idx) = self.alignment_dialog.query_doc {
            self.tabs
                .get(idx)
                .and_then(|tab| match tab {
                    Tab::Sequence(doc) => Some(doc.data.sequence.name.clone()),
                    _ => None,
                })
                .unwrap_or_else(|| "Unknown".to_string())
        } else {
            "Unknown".to_string()
        };

        let job = PairwiseJob {
            query: request.query,
            target: request.target,
            config: request.config,
            query_doc_name,
            query_doc_tab: self.alignment_dialog.query_doc,
            query_offset: request.query_offset,
        };

        self.background_job = Some(BackgroundJob::start(JobRequest::Pairwise(job)));
        self.error = None;
        self.notice = Some("Alineamiento iniciado en segundo plano.".to_owned());
    }

    fn start_msa_job(&mut self, request: MsaRequest) {
        let job = MsaJob {
            inputs: request.sequences,
            config: request.config,
        };

        self.background_job = Some(BackgroundJob::start(JobRequest::Msa(job)));
        self.error = None;
        self.notice = Some("Alineamiento múltiple iniciado en segundo plano.".to_owned());
    }

    /// Inicia el escaneo pendiente del documento, si no hay otro trabajo.
    fn start_pending_common_scan(&mut self, tab_index: usize) {
        if self.background_job.is_some() {
            return;
        }

        let Some(Tab::Sequence(document)) = self.tabs.get_mut(tab_index) else {
            return;
        };

        let Some(scope) = document.view.feature_ui.common.take_scan() else {
            return;
        };

        let len = document.data.sequence.len();
        let (start, end) = match scope {
            crate::ui::common_features::ScanScope::Document => (0, len),
            crate::ui::common_features::ScanScope::Range(range) => {
                (range.start.min(len), range.end.min(len))
            }
        };

        if start >= end {
            document.view.feature_ui.common.message =
                Some("El rango de búsqueda está vacío.".to_owned());
            return;
        }

        if document.data.sequence.kind == SeqKind::Protein {
            document.view.feature_ui.common.message =
                Some("La biblioteca de features comunes es de nucleótidos.".to_owned());
            return;
        }

        let job = CommonScanJob {
            doc_tab: tab_index,
            revision: document.history.version,
            kind: document.data.sequence.kind,
            sequence: document.data.sequence.residues.clone(),
            start,
            end,
        };

        document.view.feature_ui.common.panel_open = true;
        document.view.feature_ui.common.show_on_map = true;
        document.view.feature_ui.common.message = Some("Buscando features comunes…".to_owned());
        self.background_job = Some(BackgroundJob::start(JobRequest::CommonScan(job)));
        self.error = None;
    }

    /// Inicia los alineamientos de la pestaña de propiedades, si hay
    /// una petición pendiente y no hay otro trabajo en curso.
    fn start_pending_feature_alignments(&mut self, tab_index: usize) {
        if self.background_job.is_some() {
            return;
        }

        // La petición puede nacer en este mismo frame después de una edición;
        // refrescamos antes de copiar `docs` y calcular la revisión global.
        self.refresh_sequence_doc_infos();

        let Some((feature, sequence, revision)) =
            self.tabs.get_mut(tab_index).and_then(|tab| match tab {
                Tab::Sequence(document) => {
                    document
                        .view
                        .feature_ui
                        .take_alignments_request()
                        .map(|feature| {
                            (
                                feature,
                                document.data.sequence.clone(),
                                document.history.version,
                            )
                        })
                }
                _ => None,
            })
        else {
            return;
        };

        let docs_revision = self.docs_revision_hash();
        let cached = self
            .feature_alignment_cache
            .iter()
            .find(|cached| {
                cached.doc_tab == tab_index
                    && cached.revision == revision
                    && cached.docs_revision == docs_revision
                    && cached.feature == feature
            })
            .cloned();

        if let Some(cached) = cached {
            if let Some(Tab::Sequence(document)) = self.tabs.get_mut(tab_index) {
                document
                    .view
                    .feature_ui
                    .finish_alignments(&feature, cached.alignments);
            }
            return;
        }

        let docs: Vec<(usize, String, String, SeqKind)> =
            self.sequence_doc_infos.iter().cloned().collect();

        if let Some(Tab::Sequence(document)) = self.tabs.get_mut(tab_index) {
            document.view.feature_ui.begin_alignments(&feature);
        }

        let job = FeatureAlignmentsJob {
            doc_tab: tab_index,
            revision,
            docs_revision,
            feature,
            sequence,
            docs,
        };
        self.background_job = Some(BackgroundJob::start(JobRequest::FeatureAlignments(job)));
        self.error = None;
    }

    fn handle_job_result(&mut self, result: JobResult) {
        match result {
            JobResult::Pairwise {
                alignment,
                query_doc_name,
                query_doc_tab,
                query_offset,
            } => {
                self.tabs
                    .push(Tab::AlignmentResults(AlignmentResultsState::new(
                        alignment,
                        query_doc_name,
                        query_doc_tab,
                        query_offset,
                    )));
                self.active = self.tabs.len() - 1;
                self.error = None;
                self.notice = Some(
                    "Alineamiento completado. Resultados abiertos en una pestaña nueva.".to_owned(),
                );
            }
            JobResult::Msa(Ok(result)) => {
                self.tabs
                    .push(Tab::MsaResults(MsaResultsState::new(result)));
                self.active = self.tabs.len() - 1;
                self.error = None;
                self.notice = Some(
                    "Alineamiento múltiple completado. Resultados abiertos en una pestaña nueva."
                        .to_owned(),
                );
            }
            JobResult::Msa(Err(error)) => {
                self.notice = None;
                self.error = Some(format!("No se pudo alinear: {error}"));
            }
            JobResult::CommonScan {
                doc_tab,
                revision,
                start,
                end,
                matches,
            } => {
                let Some(Tab::Sequence(document)) = self.tabs.get_mut(doc_tab) else {
                    return;
                };

                if document.history.version != revision {
                    document.view.feature_ui.common.message =
                        Some("El documento cambió; descarta el resultado del escaneo.".to_owned());
                    return;
                }

                let count = matches.len();
                document.derived.common_feature_matches = matches;
                document.view.feature_ui.common.panel_open = true;
                document.view.feature_ui.common.show_on_map = true;
                document.view.feature_ui.common.message = Some(format!(
                    "{count} coincidencia(s) en el rango {}..{}.",
                    start + 1,
                    end
                ));
                let name = document.data.sequence.name.clone();
                self.notice = Some(format!(
                    "{count} coincidencia(s) de features comunes en «{name}»."
                ));
                self.error = None;
            }
            JobResult::FeatureAlignments {
                doc_tab,
                revision,
                docs_revision,
                feature,
                alignments,
            } => {
                let docs_changed = self.docs_revision_hash() != docs_revision;
                let Some(Tab::Sequence(document)) = self.tabs.get_mut(doc_tab) else {
                    return;
                };

                if docs_changed || document.history.version != revision {
                    document.view.feature_ui.fail_alignments(
                        &feature,
                        "El documento cambió; vuelve a calcular los alineamientos.".to_owned(),
                    );
                    return;
                }

                let cached_alignments = alignments.clone();
                document
                    .view
                    .feature_ui
                    .finish_alignments(&feature, alignments);

                self.feature_alignment_cache.retain(|cached| {
                    !(cached.doc_tab == doc_tab
                        && cached.revision == revision
                        && cached.docs_revision == docs_revision
                        && cached.feature == feature)
                });
                self.feature_alignment_cache.push(CachedFeatureAlignments {
                    doc_tab,
                    revision,
                    docs_revision,
                    feature,
                    alignments: cached_alignments,
                });
            }
            JobResult::FindSimilar {
                name,
                target_name,
                best,
            } => {
                let Some((alignment, reversed)) = best else {
                    self.notice = None;
                    self.error = Some(format!(
                        "No se encontró una coincidencia local para «{name}» en «{target_name}»."
                    ));
                    return;
                };

                let label = if reversed {
                    format!("{name} (reverse complement)")
                } else {
                    name.clone()
                };
                let target_start = alignment.target_start + 1;
                let target_end = alignment.target_end;
                self.tabs
                    .push(Tab::AlignmentResults(AlignmentResultsState::new(
                        alignment,
                        format!("Feature: {label}"),
                        None,
                        0,
                    )));
                self.active = self.tabs.len() - 1;
                self.error = None;
                self.notice = Some(format!(
                    "Mejor coincidencia local de «{name}» en «{target_name}»: {target_start}..{target_end}."
                ));
            }
            JobResult::Failed(error) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.view.feature_ui.cancel_alignments();
                }
                self.notice = None;
                self.error = Some(error);
            }
            JobResult::Cancelled => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.view.feature_ui.cancel_alignments();
                }
                self.notice = Some("Trabajo cancelado.".to_owned());
            }
            JobResult::Autosave { success, error } => {
                if success {
                    self.last_autosave = Some(Instant::now());
                    self.autosave_retry_at = None;
                    self.autosave_backoff = AUTOSAVE_BACKOFF_INITIAL;
                } else if let Some(error) = error {
                    self.notice = Some(format!(
                        "No se pudo autoguardar: {error}. Se reintentará en {} s.",
                        self.autosave_backoff.as_secs()
                    ));
                    self.autosave_retry_at = Some(Instant::now() + self.autosave_backoff);
                    self.autosave_backoff = (self.autosave_backoff * 2).min(AUTOSAVE_BACKOFF_MAX);
                }
            }
        }
    }

    fn background_job_ui(&mut self, ctx: &egui::Context) {
        if let Some(job) = &self.background_job {
            let mut cancel = false;

            egui::Window::new("Trabajo en curso")
                .collapsible(false)
                .resizable(false)
                .anchor(egui::Align2::CENTER_CENTER, egui::Vec2::ZERO)
                .show(ctx, |ui| {
                    ui.horizontal(|ui| {
                        ui.spinner();
                        ui.label(job.label());
                    });
                    ui.weak(format!("{:.1}s", job.elapsed().as_secs_f32()));
                    if ui.button("Cancelar").clicked() {
                        cancel = true;
                    }
                });

            ctx.request_repaint_after(Duration::from_millis(100));

            if cancel {
                job.cancel();
                self.background_job = None;
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.view.feature_ui.cancel_alignments();
                }
                self.notice = Some("Trabajo cancelado.".to_owned());
                return;
            }
        }

        let Some(job) = self.background_job.take() else {
            return;
        };

        match job.try_recv() {
            Some(result) => self.handle_job_result(result),
            None => self.background_job = Some(job),
        }
    }

    fn handle_feature_request(&mut self, request: FeatureRequest) {
        match request {
            FeatureRequest::Align {
                name,
                sequence,
                kind,
            } => {
                self.alignment_dialog
                    .open_with_query(&name, &sequence, kind);
            }
            FeatureRequest::FindSimilar {
                name,
                sequence,
                kind,
            } => {
                let Some(Tab::Sequence(document)) = self.tabs.get(self.active) else {
                    return;
                };
                let target = document.data.sequence.residues.clone();
                let target_name = document.data.sequence.name.clone();

                if target.is_empty() {
                    self.error = Some("El documento no contiene una secuencia.".to_owned());
                    return;
                }

                if self.background_job.is_some() {
                    self.error = Some("Ya hay un trabajo en curso. Espera o cancélalo.".to_owned());
                    return;
                }

                let job = FindSimilarJob {
                    name,
                    query: sequence,
                    target,
                    target_name,
                    kind,
                };
                self.background_job = Some(BackgroundJob::start(JobRequest::FindSimilar(job)));
                self.error = None;
                self.notice = Some("Buscando coincidencia en segundo plano…".to_owned());
            }
            FeatureRequest::Extract {
                name,
                sequence,
                kind,
            } => {
                let source_name = self
                    .tabs
                    .get(self.active)
                    .and_then(|tab| match tab {
                        Tab::Sequence(document) => Some(document.data.sequence.name.clone()),
                        _ => None,
                    })
                    .unwrap_or_else(|| "document".to_owned());
                let name = self.available_document_name(&format!("{name} extract"));
                let sequence = Sequence {
                    name: name.clone(),
                    description: format!("Extracted from {source_name}"),
                    kind,
                    topology: crate::model::Topology::Linear,
                    residues: sequence,
                    features: Vec::new(),
                    warnings: Vec::new(),
                };

                self.tabs.push(Tab::sequence(Document::new(sequence)));
                self.active = self.tabs.len() - 1;
                self.error = None;
                self.notice = Some(format!("Feature extraída en el documento «{name}»."));
            }
        }
    }

    fn add_assembly_primer(&mut self, addition: AssemblyPrimerAddition) {
        let Some(Tab::Sequence(document)) = self.tabs.get_mut(addition.tab) else {
            return;
        };

        let mut primer = addition.primer;

        let name = assembly_page::unique_primer_name(&document.data.primers, &primer.name);

        primer.name = name.clone();

        document.data.primers.push(primer);

        let document_name = document.data.sequence.name.clone();

        self.error = None;
        self.notice = Some(format!(
            "Primer «{name}» añadido al documento «{document_name}»."
        ));
    }

    fn menu_state(&self) -> titlebar::MenuState {
        let document = match self.tabs.get(self.active) {
            Some(Tab::Sequence(document)) => Some(document),
            _ => None,
        };

        titlebar::MenuState {
            has_doc: document.is_some(),

            can_undo: document.is_some_and(|document| document.history.can_undo()),

            can_redo: document.is_some_and(|document| document.history.can_redo()),

            has_selection: document.is_some_and(|document| document.view.selection().is_some()),

            tab: document.map(|document| document.view.tab),

            tabs: self.tabs.iter().map(Tab::title).collect(),

            active: self.active,
            has_session_path: document.is_some_and(|doc| doc.storage.save_path.is_some()),
            sequence_docs: self
                .tabs
                .iter()
                .filter(|tab| matches!(tab, Tab::Sequence(_)))
                .count(),
        }
    }

    /// Reconstruye la cache de documentos solo si cambió alguno.
    ///
    /// La comprobación es barata: nombre, longitud, tipo y revisión del
    /// historial. Al editar solo se reemplaza la entrada del documento
    /// afectado; los documentos sin cambios conservan sus residuos.
    fn refresh_sequence_doc_infos(&mut self) {
        if self.sequence_doc_infos_are_current() {
            return;
        }

        let documents: Vec<(usize, &Document)> = self
            .tabs
            .iter()
            .enumerate()
            .filter_map(|(index, tab)| match tab {
                Tab::Sequence(document) => Some((index, document.as_ref())),
                _ => None,
            })
            .collect();

        let same_structure = self.sequence_doc_infos.len() == documents.len()
            && self.sequence_doc_revisions.len() == documents.len()
            && self
                .sequence_doc_infos
                .iter()
                .zip(&documents)
                .all(|((cached_index, ..), (index, _))| cached_index == index);

        if !same_structure {
            let mut infos = Vec::with_capacity(documents.len());
            let mut revisions = Vec::with_capacity(documents.len());

            for (index, document) in documents {
                infos.push((
                    index,
                    document.data.sequence.name.clone(),
                    document.data.sequence.residues.clone(),
                    document.data.sequence.kind,
                ));
                revisions.push(document.history.version);
            }

            self.sequence_doc_infos = Arc::new(infos);
            self.sequence_doc_revisions = revisions;
            self.feature_alignment_cache.clear();
            return;
        }

        // Solo la entrada del documento que cambió necesita una copia nueva.
        // Las demás conservan sus `String`, de modo que editar un documento
        // no vuelve a copiar los residuos de toda la sesión.
        let mut updates = Vec::new();

        for (position, ((index, document), revision)) in documents
            .iter()
            .zip(&self.sequence_doc_revisions)
            .enumerate()
        {
            let (_, name, residues, kind) = &self.sequence_doc_infos[position];

            if *name != document.data.sequence.name
                || residues.len() != document.data.sequence.residues.len()
                || *kind != document.data.sequence.kind
                || *revision != document.history.version
            {
                updates.push((
                    position,
                    (
                        *index,
                        document.data.sequence.name.clone(),
                        document.data.sequence.residues.clone(),
                        document.data.sequence.kind,
                    ),
                    document.history.version,
                ));
            }
        }

        drop(documents);

        if updates.is_empty() {
            return;
        }

        let infos = Arc::make_mut(&mut self.sequence_doc_infos);

        for (position, info, revision) in updates {
            infos[position] = info;
            self.sequence_doc_revisions[position] = revision;
        }
    }

    fn docs_revision_hash(&self) -> u64 {
        use std::collections::hash_map::DefaultHasher;
        use std::hash::{Hash, Hasher};

        let mut hasher = DefaultHasher::new();
        self.sequence_doc_revisions.hash(&mut hasher);

        // La dirección de la cache distingue una sesión/documento sustituido
        // aunque las revisiones vuelvan a empezar en cero.
        (Arc::as_ptr(&self.sequence_doc_infos) as usize).hash(&mut hasher);

        for (index, tab) in self.tabs.iter().enumerate() {
            if matches!(tab, Tab::Sequence(_)) {
                index.hash(&mut hasher);
            }
        }

        hasher.finish()
    }

    fn sequence_doc_infos_are_current(&self) -> bool {
        if self.sequence_doc_infos.len() != self.sequence_doc_revisions.len() {
            return false;
        }

        let mut documents = self.tabs.iter().enumerate().filter_map(|(index, tab)| {
            if let Tab::Sequence(document) = tab {
                Some((index, document))
            } else {
                None
            }
        });

        for ((tab, name, residues, kind), revision) in self
            .sequence_doc_infos
            .iter()
            .zip(&self.sequence_doc_revisions)
        {
            let Some((index, document)) = documents.next() else {
                return false;
            };

            if *tab != index
                || *name != document.data.sequence.name
                || residues.len() != document.data.sequence.residues.len()
                || *kind != document.data.sequence.kind
                || *revision != document.history.version
            {
                return false;
            }
        }

        documents.next().is_none()
    }

    pub fn open_project(&mut self, path: PathBuf) {
        self.recent_projects.retain(|candidate| candidate != &path);

        self.recent_projects.insert(0, path.clone());

        self.recent_projects.truncate(10);

        save_list("recent_projects.txt", &self.recent_projects);

        self.project_folder = Some(path.clone());

        match read_project_files(&path) {
            Ok(files) => {
                self.project_files = files;
                self.error = None;
            }
            Err(error) => {
                self.project_files.clear();
                self.error = Some(error);
            }
        }
    }

    fn open_new_tab(&mut self) {
        if let Some(index) = self
            .tabs
            .iter()
            .position(|tab| matches!(tab, Tab::NewSequence))
        {
            self.active = index;
        } else {
            self.tabs.push(Tab::NewSequence);

            self.active = self.tabs.len() - 1;
        }
    }

    fn close_tab(&mut self, index: usize) {
        if index == 0 || index >= self.tabs.len() {
            return;
        }

        self.tabs.remove(index);

        if index < self.active || self.active >= self.tabs.len() {
            self.active = self.active.saturating_sub(1);
        }
    }

    fn create_sequence(&mut self, kind: SeqKind) {
        let document = Document::new(Sequence::new_empty(kind));

        if let Some(tab) = self.tabs.get_mut(self.active) {
            *tab = Tab::sequence(document);
        }
    }

    /// Operación disponible durante la migración:
    /// exporta únicamente la secuencia original.
    ///
    /// No marca el documento completo como guardado.
    fn export_active(&mut self, choose_new_path: bool) -> ExportOutcome {
        let target = {
            let Some(Tab::Sequence(document)) = self.tabs.get(self.active) else {
                return ExportOutcome::Cancelled;
            };

            if !choose_new_path {
                if let Some(path) = &document.storage.export_path {
                    Some(path.clone())
                } else {
                    self.export_dialog(document)
                }
            } else {
                self.export_dialog(document)
            }
        };

        let Some(mut path) = target else {
            return ExportOutcome::Cancelled;
        };

        if path.extension().is_none() {
            path.set_extension("gb");
        }

        if let Some(warning) = Self::export_warning(self.tabs.get(self.active), &path) {
            self.pending_export = Some((path, warning));
            return ExportOutcome::Cancelled;
        }

        self.perform_export(path)
    }

    fn perform_export(&mut self, path: PathBuf) -> ExportOutcome {
        let result = {
            let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) else {
                return ExportOutcome::Cancelled;
            };

            export::write_path(&document.data.sequence, &path).map(|()| {
                document.record_export(path.clone());
            })
        };

        match result {
            Ok(()) => {
                self.error = None;

                self.notice = Some(format!(
                    "Secuencia exportada a {}. \
                     Esta operación no guarda primers, \
                     condiciones de PCR ni el estado de trabajo.",
                    path.display(),
                ));

                ExportOutcome::Exported
            }

            Err(error) => {
                self.error = Some(format!("{}: {error}", home::file_name(&path),));

                ExportOutcome::Failed
            }
        }
    }

    fn export_warning_dialog(&mut self, ctx: &egui::Context) {
        let Some((path, warning)) = self.pending_export.clone() else {
            return;
        };
        let mut choice = None;
        egui::Modal::new(egui::Id::NULL.with("export_warning")).show(ctx, |ui| {
            ui.heading("Información que no se exportará");
            ui.label(warning);
            ui.horizontal(|ui| {
                if ui.button("Continuar").clicked() {
                    choice = Some(true);
                }
                if ui.button("Cancelar").clicked() {
                    choice = Some(false);
                }
            });
        });
        if let Some(continue_export) = choice {
            self.pending_export = None;
            if continue_export {
                self.perform_export(path);
            }
        }
    }

    fn handle_dropped_files(&mut self, ctx: &egui::Context) {
        let dropped = ctx.input(|input| input.raw.dropped_files.clone());
        let Some(file) = dropped.first() else {
            return;
        };
        let path = file.path().to_path_buf();
        if path.as_os_str().is_empty() {
            self.error = Some("El archivo arrastrado no tiene una ruta válida.".to_owned());
            return;
        }
        let extension = path
            .extension()
            .and_then(|value| value.to_str())
            .unwrap_or("")
            .to_ascii_lowercase();
        match extension.as_str() {
            "grsx" => self.open_session(path),
            "fa" | "fasta" | "fna" | "faa" | "fas" | "gb" | "gbk" | "genbank" | "gbff" | "dna" => {
                self.open_sequence(path)
            }
            _ => {
                self.error = Some(format!(
                    "Tipo de archivo no compatible: {}.",
                    home::file_name(&path)
                ));
            }
        }
        if dropped.len() > 1 {
            self.notice = Some("Solo se abrió el primer archivo arrastrado.".to_owned());
        }
    }

    fn export_warning(tab: Option<&Tab>, path: &Path) -> Option<String> {
        let Some(Tab::Sequence(_)) = tab else {
            return None;
        };
        let extension = path
            .extension()
            .and_then(|value| value.to_str())
            .unwrap_or("")
            .to_ascii_lowercase();
        let format = if matches!(extension.as_str(), "fa" | "fasta" | "fna" | "faa" | "fas") {
            "FASTA"
        } else {
            "GenBank"
        };
        let mut lost = vec![
            "primers, sus colores y colas 5′".to_owned(),
            "condiciones de PCR".to_owned(),
            "estado de trabajo".to_owned(),
            "procedencia completa del documento".to_owned(),
        ];
        let preserved = if format == "FASTA" {
            lost.push("anotaciones".to_owned());
            "la secuencia"
        } else {
            "la secuencia y las anotaciones compatibles"
        };
        Some(format!(
            "Exportar a {format} conservará {preserved}, pero no conservará {}.\n\n¿Continuar?",
            lost.join(", ")
        ))
    }

    fn export_dialog(&self, document: &Document) -> Option<PathBuf> {
        let mut dialog = rfd::FileDialog::new()
            .set_title("Exportar secuencia")
            .set_file_name(format!("{}.gb", document.data.sequence.name,))
            .add_filter("GenBank", &["gb", "gbk"])
            .add_filter("FASTA", &["fa", "fasta"]);

        let directory = document
            .storage
            .export_path
            .as_ref()
            .or(document.storage.source.as_ref())
            .and_then(|path| path.parent());

        if let Some(directory) = directory {
            dialog = dialog.set_directory(directory);
        }

        dialog.save_file()
    }

    fn has_unsaved(&self) -> bool {
        self.tabs.iter().any(|tab| {
            matches!(
                tab,
                Tab::Sequence(document)
                    if document.is_dirty()
            )
        })
    }

    fn quit(&mut self, ctx: &egui::Context) {
        self.allow_close = true;
        self.quit_pending = false;

        ctx.send_viewport_cmd(egui::ViewportCommand::Close);
    }

    fn quit_dialog(&mut self, ctx: &egui::Context) {
        if !self.quit_pending {
            return;
        }

        let names: Vec<String> = self
            .tabs
            .iter()
            .filter_map(|tab| match tab {
                Tab::Sequence(document) if document.is_dirty() => {
                    Some(document.data.sequence.name.clone())
                }

                _ => None,
            })
            .collect();

        if names.is_empty() {
            self.quit(ctx);
            return;
        }

        let mut choice = None;

        let modal = egui::Modal::new(egui::Id::NULL.with("quit_modal")).show(ctx, |ui| {
            ui.set_width(460.0);

            ui.heading("Cambios pendientes");

            ui.add_space(spacing::SP_XS);

            ui.label("Estos documentos contienen cambios sin guardar:");

            for name in &names {
                ui.label(format!("• {name}",));
            }

            ui.add_space(spacing::SP_SM);

            ui.weak(
                "Guardar escribe la sesión completa en un archivo .grsx, \
                 incluyendo anotaciones, primers y condiciones de PCR. \
                 Exportar las secuencias no conserva todos esos datos.",
            );

            ui.add_space(spacing::SP_MD);

            ui.horizontal_wrapped(|ui| {
                if ui.button("Exportar secuencias…").clicked() {
                    choice = Some(Choice::Export);
                }

                if ui.button("Guardar").clicked() {
                    choice = Some(Choice::SaveSession);
                }

                if ui.button("Descartar y salir").clicked() {
                    choice = Some(Choice::Discard);
                }

                if ui.button("Cancelar").clicked() {
                    choice = Some(Choice::Cancel);
                }
            });
        });

        if choice.is_none() && modal.should_close() {
            choice = Some(Choice::Cancel);
        }

        match choice {
            Some(Choice::Export) => {
                let previous_active = self.active;

                for index in 0..self.tabs.len() {
                    let dirty = matches!(
                        self.tabs.get(index),
                        Some(Tab::Sequence(document))
                            if document.is_dirty()
                    );

                    if !dirty {
                        continue;
                    }

                    self.active = index;

                    match self.export_active(false) {
                        ExportOutcome::Exported => {}
                        ExportOutcome::Cancelled | ExportOutcome::Failed => {
                            break;
                        }
                    }
                }

                self.active = previous_active.min(self.tabs.len().saturating_sub(1));

                // No cerrar tras una exportación incompleta
                // del contenido de los documentos.
                self.quit_pending = false;
            }

            Some(Choice::SaveSession) => match self.try_save_native(false) {
                Ok(true) => {
                    self.quit(ctx);
                }

                // El usuario canceló el guardado: seguirá abierto el
                // diálogo para que pueda elegir otra opción.
                Ok(false) => {}

                Err(error) => {
                    self.error = Some(error.to_string());

                    self.quit_pending = false;
                }
            },

            Some(Choice::Discard) => {
                self.quit(ctx);
            }

            Some(Choice::Cancel) => {
                self.quit_pending = false;
            }

            Some(Choice::Recover) => {
                // La recuperación solo se ofrece al arrancar.
            }

            None => {}
        }
    }
}

impl eframe::App for GeneRs {
    fn clear_color(&self, _visuals: &egui::Visuals) -> [f32; 4] {
        egui::Rgba::TRANSPARENT.to_array()
    }

    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let mut action = HomeAction::None;

        let mut dismiss_error = false;
        let mut dismiss_notice = false;

        let window_frame = WindowFrame::begin(ui);

        if self.tabs.is_empty() {
            self.tabs.push(Tab::Home);
        }

        self.active = self.active.min(self.tabs.len() - 1);

        self.refresh_sequence_doc_infos();

        let menu_state = self.menu_state();

        let close_clicked = titlebar::show(ui, "gene-rs", &menu_state, &mut action);

        let os_close = ui.input(|input| input.viewport().close_requested());

        if (close_clicked || os_close) && !self.allow_close {
            if self.has_unsaved() {
                if os_close {
                    ui.ctx()
                        .send_viewport_cmd(egui::ViewportCommand::CancelClose);
                }

                self.quit_pending = true;
            } else if close_clicked {
                ui.ctx().send_viewport_cmd(egui::ViewportCommand::Close);
            }
        }

        let (save, save_as, save_session, save_session_as) = ui.input(|input| {
            let pressed = input.modifiers.command && input.key_pressed(egui::Key::S);

            let session = input.modifiers.alt;

            (
                pressed && !input.modifiers.shift && !session,
                pressed && input.modifiers.shift && !session,
                pressed && session && !input.modifiers.shift,
                pressed && session && input.modifiers.shift,
            )
        });

        if save {
            self.save_native_active(false);
        } else if save_as {
            self.save_native_active(true);
        } else if save_session {
            self.save_native_active(false);
        } else if save_session_as {
            self.save_native_active(true);
        }

        // Root panel: Tab bar (above toolbar)
        tabs::show_contents(ui, self, &mut action);

        // Root panel: Toolbar
        home::toolbar_contents(ui, &mut action);

        egui::Panel::left("project_panel")
            .default_size(220.0)
            .frame(egui::Frame::side_top_panel(ui.style()).fill(egui::Color32::TRANSPARENT))
            .show(ui, |ui| {
                home::project_panel(ui, self, &mut action);
            });

        let mut new_document: Option<Document> = None;

        // Central panel: Document content only
        egui::CentralPanel::default()
            .frame(egui::Frame::central_panel(ui.style()).fill(egui::Color32::TRANSPARENT))
            .show(ui, |ui| {
                if let Some(error) = &self.error {
                    ui.horizontal(|ui| {
                        let p = palette(ui);
                        ui.colored_label(p.danger, error);

                        if ui.small_button("×").clicked() {
                            dismiss_error = true;
                        }
                    });
                }

                if let Some(notice) = &self.notice {
                    ui.horizontal_wrapped(|ui| {
                        ui.weak(notice);

                        if ui.small_button("×").clicked() {
                            dismiss_notice = true;
                        }
                    });
                }

                let index = self.active;

                // Check tab type first without holding borrows
                let is_home = matches!(self.tabs.get(index), Some(Tab::Home));
                let is_newseq = matches!(self.tabs.get(index), Some(Tab::NewSequence));
                let is_sequence = matches!(self.tabs.get(index), Some(Tab::Sequence(_)));

                // Check for alignment results tab
                let is_alignment_results =
                    matches!(self.tabs.get(index), Some(Tab::AlignmentResults(_)));
                let is_msa_results = matches!(self.tabs.get(index), Some(Tab::MsaResults(_)));

                if is_home {
                    home::content(ui, self, &mut action);
                } else if is_newseq {
                    newseq::show(ui, &mut action);
                } else if is_sequence {
                    // Now mutably borrow the specific document
                    let mut feature_request = None;
                    if let Some(Tab::Sequence(document)) = self.tabs.get_mut(index) {
                        new_document = seqview::show(ui, document);
                        feature_request = document.view.feature_ui.take_request();
                    }
                    if let Some(request) = feature_request {
                        self.handle_feature_request(request);
                    }

                    if new_document.is_none() {
                        self.start_pending_common_scan(index);
                        self.start_pending_feature_alignments(index);
                    }
                } else if is_alignment_results {
                    // Handle alignment results tab - extract data first to avoid borrow conflicts
                    let (query_doc_tab, query_offset, _close_requested) = {
                        if let Some(Tab::AlignmentResults(state)) = self.tabs.get_mut(index) {
                            let query_doc_tab = state.query_doc_tab;
                            let query_offset = state.query_offset;
                            (query_doc_tab, query_offset, false)
                        } else {
                            (None, 0, false)
                        }
                    };

                    let mut close_tab = false;
                    let mut save_feature_alignment: Option<crate::analysis::alignment::Alignment> =
                        None;

                    if let Some(Tab::AlignmentResults(state)) = self.tabs.get_mut(index) {
                        alignment_results_page::show(
                            ui,
                            state,
                            &mut |alignment, _| {
                                save_feature_alignment = Some(alignment.clone());
                            },
                            &mut || {
                                close_tab = true;
                            },
                        );
                    }

                    // Handle save as feature after the UI call to avoid borrow conflicts
                    if let Some(alignment) = save_feature_alignment
                        && let Some(tab_idx) = query_doc_tab
                        && let Some(Tab::Sequence(doc)) = self.tabs.get_mut(tab_idx)
                    {
                        let len = doc.data.sequence.len();
                        let start = alignment.query_start.saturating_add(query_offset).min(len);
                        let end = alignment.query_end.saturating_add(query_offset).min(len);

                        if start >= end {
                            self.error = Some(
                                "El alineamiento no cubre una región válida del documento query."
                                    .to_owned(),
                            );
                        } else {
                            let feature = crate::model::Feature {
                                name: format!("Alignment: {}", alignment.target),
                                kind: "alignment".to_owned(),
                                strand: crate::model::Strand::Forward,
                                ranges: crate::model::single_range(start..end),
                                qualifiers: vec![
                                    ("target".to_owned(), alignment.target.clone()),
                                    ("identity".to_owned(), format!("{:.1}%", alignment.identity)),
                                    ("score".to_owned(), alignment.score.to_string()),
                                ],
                            };
                            doc.data.sequence.features.push(feature);
                            self.notice = Some("Feature añadida al documento query.".to_owned());
                        }
                    }

                    if close_tab {
                        self.tabs.remove(index);
                        if index < self.active || self.active >= self.tabs.len() {
                            self.active = self.active.saturating_sub(1);
                        }
                    }
                } else if is_msa_results {
                    let mut close_tab = false;
                    if let Some(Tab::MsaResults(state)) = self.tabs.get_mut(index) {
                        msa_results_page::show(ui, state, &mut || {
                            close_tab = true;
                        });
                    }

                    if close_tab {
                        self.tabs.remove(index);
                        if index < self.active || self.active >= self.tabs.len() {
                            self.active = self.active.saturating_sub(1);
                        }
                    }
                }
            });

        // Root panel: Status bar (extract data before central panel ends)
        if let Some(Tab::Sequence(document)) = self.tabs.get(self.active) {
            egui::Panel::bottom("seq_status")
                .frame(egui::Frame::side_top_panel(ui.style()).fill(egui::Color32::TRANSPARENT))
                .show(ui, |ui| {
                    status_bar::show_contents(
                        ui,
                        &document.data.sequence,
                        &document.view,
                        &document.data.reaction,
                    );
                });
        }

        // Check for pending PCR document from the PCR panel
        let mut pcr_document: Option<Document> = None;
        if let Some(Tab::Sequence(doc)) = self.tabs.get_mut(self.active)
            && let Some(doc_data) = doc.derived.pending_pcr_document.take()
        {
            pcr_document = Some(Document::from_data(doc_data));
        }

        if let Some(mut document) = new_document.or(pcr_document) {
            let name = self.unique_document_name(&document.data.sequence.name);

            document.data.sequence.name = name;

            self.tabs.push(Tab::sequence(document));

            self.active = self.tabs.len() - 1;

            self.error = None;
            self.notice = Some("Producto de PCR abierto en una pestaña nueva.".to_owned());
        }

        if dismiss_error {
            self.error = None;
        }

        if dismiss_notice {
            self.notice = None;
        }

        let ctx = ui.ctx().clone();

        self.handle_dropped_files(&ctx);
        self.export_warning_dialog(&ctx);
        self.pending_open_session_dialog(&ctx);
        self.autosave_if_needed(&ctx);

        self.recovery_dialog(&ctx);

        self.unsaved_dialog(&ctx);
        self.quit_dialog(&ctx);

        match action {
            HomeAction::OpenFolder => {
                if let Some(path) = rfd::FileDialog::new().pick_folder() {
                    self.open_project(path);
                }
            }

            HomeAction::OpenFile => {
                if let Some(path) = Self::sequence_file_dialog() {
                    self.open_sequence(path);
                }
            }

            HomeAction::OpenRecentFile(path) => {
                self.open_sequence(path);
            }

            HomeAction::OpenRecentProject(path) => {
                self.open_project(path);
            }

            HomeAction::OpenRecentSession(path) => {
                self.open_session(path);
            }

            HomeAction::RemoveRecentSession(path) => {
                self.recent_sessions.retain(|candidate| candidate != &path);
                save_list("recent_sessions.txt", &self.recent_sessions);
            }

            HomeAction::RefreshProjectFiles => {
                if let Some(folder) = self.project_folder.clone() {
                    match read_project_files(&folder) {
                        Ok(files) => {
                            self.project_files = files;
                            self.error = None;
                        }
                        Err(error) => {
                            self.project_files.clear();
                            self.error = Some(error);
                        }
                    }
                }
            }

            HomeAction::NewSequence => {
                self.open_new_tab();
            }

            HomeAction::OpenAssembly => {
                self.assembly.open();
            }

            HomeAction::OpenAlignmentDialog => {
                self.alignment_dialog.open();
            }

            HomeAction::CreateSequence(kind) => {
                self.create_sequence(kind);
            }

            HomeAction::SelectTab(index) => {
                if index < self.tabs.len() {
                    self.active = index;
                }
            }

            HomeAction::CloseTab(index) => {
                self.request_close(index);
            }

            HomeAction::None => {}

            HomeAction::Export => {
                self.export_active(false);
            }

            HomeAction::Save => {
                self.save_native_active(false);
            }

            HomeAction::SaveAs => {
                self.save_native_active(true);
            }

            HomeAction::SaveAll => {
                self.save_all();
            }

            HomeAction::Undo => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.undo();
                }
            }

            HomeAction::Redo => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.redo();
                }
            }

            HomeAction::Copy => {
                if let Some(Tab::Sequence(document)) = self.tabs.get(self.active) {
                    document.copy_selection(&ctx);
                }
            }

            HomeAction::SelectAll => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.select_all();
                }
            }

            HomeAction::Find => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.open_search();
                }
            }

            HomeAction::SetDocTab(tab) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.view.tab = tab;
                }
            }

            HomeAction::ResetZoom => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.view.zoom = 1.0;
                }
            }

            HomeAction::OpenSession => {
                if let Some(path) = rfd::FileDialog::new()
                    .add_filter("gene-rs session", &["grsx"])
                    .pick_file()
                {
                    self.open_session(path);
                }
            }

            HomeAction::SaveSession => {
                self.save_native_active(false);
            }

            HomeAction::SaveSessionAs => {
                self.save_native_active(true);
            }

            HomeAction::DuplicateDocument => {
                self.duplicate_active_document();
            }

            HomeAction::CreateVersionedCopy => {
                self.create_versioned_copy();
            }

            HomeAction::GenerateReport => {
                self.generate_report();
            }

            HomeAction::SaveVersionedCopy => {
                self.save_versioned_session();
            }

            HomeAction::OpenSelection | HomeAction::CreateFromSelection => {
                self.create_selection_document();
            }

            HomeAction::TogglePcrPanel => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.view.pcr_panel_open = !document.view.pcr_panel_open;
                    if document.view.pcr_panel_open {
                        document.view.tab = DocTab::Map;
                    }
                }
            }

            HomeAction::ToggleGelPanel => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.view.gel_panel_open = !document.view.gel_panel_open;
                    if document.view.gel_panel_open {
                        document.view.tab = DocTab::Map;
                    }
                }
            }

            HomeAction::ToggleCommonFeaturesPanel => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    let open = !document.view.feature_ui.common.panel_open;
                    document.view.feature_ui.common.panel_open = open;
                    if open {
                        document.view.tab = DocTab::Map;
                        if document.derived.common_feature_matches.is_empty() {
                            document
                                .view
                                .feature_ui
                                .common
                                .request_scan(crate::ui::common_features::ScanScope::Document);
                        }
                    }
                }
            }

            HomeAction::ScanCommonFeatures => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.view.tab = DocTab::Map;
                    document.view.feature_ui.common.panel_open = true;
                    document
                        .view
                        .feature_ui
                        .common
                        .request_scan(crate::ui::common_features::ScanScope::Document);
                }
                self.start_pending_common_scan(self.active);
            }

            HomeAction::OpenFeatureLibrary => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.view.tab = DocTab::Map;
                    document.view.feature_ui.common.browser_open = true;
                }
            }
        }

        self.assembly_dialog(&ctx);
        self.alignment_dialog(&ctx);
        self.background_job_ui(&ctx);

        window_frame.finish(ui);
    }
}

fn read_project_files(folder: &Path) -> Result<Vec<PathBuf>, String> {
    let entries = std::fs::read_dir(folder)
        .map_err(|error| format!("No se pudo leer {}: {error}", folder.display()))?;
    let mut files = Vec::new();

    for entry in entries {
        let entry = entry.map_err(|error| {
            format!(
                "No se pudo leer una entrada de {}: {error}",
                folder.display()
            )
        })?;
        let path = entry.path();

        if path.is_file() && !home::file_name(&path).starts_with('.') {
            files.push(path);
        }
    }

    files.sort_by_key(|path| home::file_name(path).to_lowercase());
    Ok(files)
}

fn config_path(name: &str) -> Option<PathBuf> {
    let directory = dirs::config_dir()?.join("gene-rs");

    std::fs::create_dir_all(&directory).ok()?;

    Some(directory.join(name))
}

fn load_list(name: &str) -> Vec<PathBuf> {
    config_path(name)
        .and_then(|path| std::fs::read_to_string(path).ok())
        .map(|text| text.lines().map(PathBuf::from).collect())
        .unwrap_or_default()
}

fn load_recent_sessions() -> Vec<PathBuf> {
    let mut sessions = load_list("recent_sessions.txt");
    sessions.retain(|path| path.exists());
    sessions.truncate(10);
    sessions
}

fn next_versioned_path(path: &Path) -> PathBuf {
    if !path.exists() {
        return path.to_owned();
    }
    let parent = path.parent().unwrap_or_else(|| Path::new("."));
    let stem = path
        .file_stem()
        .and_then(|value| value.to_str())
        .unwrap_or("session");
    let extension = path
        .extension()
        .and_then(|value| value.to_str())
        .unwrap_or("grsx");
    for version in 2.. {
        let candidate = parent.join(format!("{stem}-v{version}.{extension}"));
        if !candidate.exists() {
            return candidate;
        }
    }
    parent.join(format!("{stem}-v{}.{}", usize::MAX, extension))
}

fn save_list(name: &str, list: &[PathBuf]) {
    if let Some(path) = config_path(name) {
        let text: Vec<String> = list.iter().map(|path| path.display().to_string()).collect();

        let _ = std::fs::write(path, text.join("\n"));
    }
}

fn recovery_path() -> Option<PathBuf> {
    let directory = dirs::config_dir()?.join("gene-rs");

    std::fs::create_dir_all(&directory).ok()?;

    Some(directory.join("recovery.grsx"))
}

fn discard_recovery() {
    if let Some(path) = recovery_path() {
        let _ = std::fs::remove_file(path);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::{SystemTime, UNIX_EPOCH};

    #[test]
    fn assembly_product_name_is_preserved_until_a_collision() {
        let mut app = GeneRs::default();

        app.tabs.clear();

        assert_eq!(app.available_document_name("Product"), "Product");

        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = "Product".to_owned();

        app.tabs.push(Tab::sequence(Document::from_data(
            crate::model::DocumentData::new(sequence),
        )));

        assert_eq!(app.available_document_name("Product"), "Product (copy)");

        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = "Other".to_owned();

        app.tabs.push(Tab::sequence(Document::from_data(
            crate::model::DocumentData::new(sequence),
        )));

        assert_eq!(app.available_document_name("Free"), "Free");
        assert_eq!(app.available_document_name("Product"), "Product (copy)");
    }

    #[test]
    fn versioned_path_skips_existing_destinations() {
        let directory = std::env::temp_dir().join(format!(
            "gene-rs-version-{}",
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .map(|value| value.as_nanos())
                .unwrap_or(0)
        ));
        std::fs::create_dir_all(&directory).expect("temporary test directory");
        let source = directory.join("session.grsx");
        let version_two = directory.join("session-v2.grsx");
        std::fs::write(&source, "source").expect("source session");
        std::fs::write(&version_two, "version two").expect("versioned session");

        let version_three = next_versioned_path(&source);

        assert_eq!(version_three, directory.join("session-v3.grsx"));
        std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
    }

    fn temp_dir(label: &str) -> PathBuf {
        let directory = std::env::temp_dir().join(format!(
            "gene-rs-{label}-{}-{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .map(|value| value.as_nanos())
                .unwrap_or(0)
        ));
        std::fs::create_dir_all(&directory).expect("temporary test directory");
        directory
    }

    fn test_document(name: &str) -> Document {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.name = name.to_owned();
        sequence.residues = "ATGCGTAC".to_owned();
        Document::new(sequence)
    }

    #[test]
    fn native_session_save_writes_grsx_and_clears_dirty_state() {
        let directory = temp_dir("native-save");
        let path = directory.join("working.grsx");

        let mut app = GeneRs::default();
        app.tabs.clear();
        app.tabs.push(Tab::sequence(test_document("Working")));
        app.active = 0;

        assert!(app.has_unsaved());

        app.write_session(path.clone())
            .expect("native session save");

        assert!(path.exists());
        assert!(!app.has_unsaved());

        let loaded = session::load_session(&path).expect("reload saved session");
        assert_eq!(loaded.documents.len(), 1);
        assert_eq!(loaded.documents[0].data.sequence.name, "Working");

        std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
    }

    #[test]
    fn opening_a_session_does_not_discard_dirty_documents() {
        let directory = temp_dir("open-session");
        let path = directory.join("incoming.grsx");

        let mut source = GeneRs::default();
        source.tabs.clear();
        source.tabs.push(Tab::sequence(test_document("Incoming")));
        source.active = 0;
        source
            .write_session(path.clone())
            .expect("incoming session fixture");

        let mut app = GeneRs::default();
        app.tabs.clear();
        app.tabs.push(Tab::sequence(test_document("Working")));
        app.active = 0;

        assert!(app.has_unsaved());

        app.open_session(path.clone());

        assert_eq!(app.tabs.len(), 1);
        let Some(Tab::Sequence(document)) = app.tabs.first() else {
            panic!("the working document must remain open");
        };
        assert_eq!(document.data.sequence.name, "Working");
        assert_eq!(app.pending_open_session.as_deref(), Some(path.as_path()));

        app.pending_open_session = None;
        app.open_session_now(path.clone());

        assert_eq!(app.tabs.len(), 1);
        let Some(Tab::Sequence(document)) = app.tabs.first() else {
            panic!("the incoming session must be loaded");
        };
        assert_eq!(document.data.sequence.name, "Incoming");

        std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
    }

    #[test]
    fn opening_session_save_choice_writes_working_session_then_opens_incoming() {
        let directory = temp_dir("open-session-save");
        let working = directory.join("working.grsx");
        let incoming = directory.join("incoming.grsx");

        let mut source = GeneRs::default();
        source.tabs.clear();
        source.tabs.push(Tab::sequence(test_document("Incoming")));
        source.active = 0;
        source
            .write_session(incoming.clone())
            .expect("incoming session fixture");

        let mut app = GeneRs::default();
        app.tabs.clear();
        let mut document = test_document("Working");
        document.storage.save_path = Some(working.clone());
        app.tabs.push(Tab::sequence(document));
        app.active = 0;

        app.open_session(incoming.clone());
        app.resolve_pending_open_session(Choice::SaveSession);

        assert!(working.exists());
        assert_eq!(app.tabs.len(), 1);
        let Some(Tab::Sequence(document)) = app.tabs.first() else {
            panic!("the incoming session must be loaded");
        };
        assert_eq!(document.data.sequence.name, "Incoming");

        std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
    }

    #[test]
    fn opening_session_discard_choice_loads_incoming_without_saving() {
        let directory = temp_dir("open-session-discard");
        let working = directory.join("working.grsx");
        let incoming = directory.join("incoming.grsx");

        let mut source = GeneRs::default();
        source.tabs.clear();
        source.tabs.push(Tab::sequence(test_document("Incoming")));
        source.active = 0;
        source
            .write_session(incoming.clone())
            .expect("incoming session fixture");

        let mut app = GeneRs::default();
        app.tabs.clear();
        let mut document = test_document("Working");
        document.storage.save_path = Some(working.clone());
        app.tabs.push(Tab::sequence(document));
        app.active = 0;

        app.open_session(incoming.clone());
        app.resolve_pending_open_session(Choice::Discard);

        assert!(!working.exists());
        let Some(Tab::Sequence(document)) = app.tabs.first() else {
            panic!("the incoming session must be loaded");
        };
        assert_eq!(document.data.sequence.name, "Incoming");

        std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
    }

    #[test]
    fn opening_session_cancel_choice_keeps_working_document() {
        let directory = temp_dir("open-session-cancel");
        let incoming = directory.join("incoming.grsx");

        let mut source = GeneRs::default();
        source.tabs.clear();
        source.tabs.push(Tab::sequence(test_document("Incoming")));
        source.active = 0;
        source
            .write_session(incoming.clone())
            .expect("incoming session fixture");

        let mut app = GeneRs::default();
        app.tabs.clear();
        app.tabs.push(Tab::sequence(test_document("Working")));
        app.active = 0;

        app.open_session(incoming);
        assert!(app.pending_open_session.is_some());

        app.resolve_pending_open_session(Choice::Cancel);

        assert!(app.pending_open_session.is_none());
        assert!(app.has_unsaved());
        let Some(Tab::Sequence(document)) = app.tabs.first() else {
            panic!("the working document must remain open");
        };
        assert_eq!(document.data.sequence.name, "Working");

        std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
    }

    #[test]
    fn save_all_writes_every_dirty_document_to_the_session() {
        let directory = temp_dir("save-all");
        let path = directory.join("session.grsx");

        let mut app = GeneRs::default();
        app.tabs.clear();

        let mut first = test_document("First");
        first.storage.save_path = Some(path.clone());
        app.tabs.push(Tab::sequence(first));

        let mut second = test_document("Second");
        second.storage.save_path = Some(path.clone());
        app.tabs.push(Tab::sequence(second));

        app.active = 1;
        assert!(app.has_unsaved());

        app.save_all();

        assert!(path.exists());
        assert!(!app.has_unsaved());

        let loaded = session::load_session(&path).expect("reload saved session");
        assert_eq!(loaded.documents.len(), 2);
        assert_eq!(loaded.active_document, Some(1));
        assert_eq!(loaded.documents[0].data.sequence.name, "First");
        assert_eq!(loaded.documents[1].data.sequence.name, "Second");

        std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
    }

    #[test]
    fn autosave_failure_is_reported_without_setting_an_error() {
        let mut app = GeneRs::default();
        app.tabs.clear();
        app.tabs.push(Tab::sequence(test_document("Working")));
        app.active = 0;

        // Un guardado sin documentos falla de inmediato en el worker.
        let active_index = app.active_session_index();
        app.background_job = Some(BackgroundJob::start(JobRequest::Autosave(
            AutosaveJobData {
                path: PathBuf::from("unused-autosave.grsx"),
                documents: Vec::new(),
                active_index,
            },
        )));

        let ctx = egui::Context::default();
        for _ in 0..100 {
            app.autosave_if_needed(&ctx);
            if app
                .notice
                .as_deref()
                .is_some_and(|notice| notice.contains("No se pudo autoguardar"))
            {
                break;
            }
            std::thread::sleep(Duration::from_millis(5));
        }

        assert!(
            app.notice
                .as_deref()
                .is_some_and(|notice| notice.contains("No se pudo autoguardar"))
        );
        assert!(app.error.is_none());
    }

    #[test]
    fn autosave_build_keeps_progress_while_documents_are_edited() {
        let mut app = GeneRs::default();
        app.tabs.clear();

        let mut first = test_document("First");
        first.data.sequence.residues = "AAAA".to_owned();
        app.tabs.push(Tab::sequence(first));

        let mut second = test_document("Second");
        second.data.sequence.residues = "CCCC".to_owned();
        app.tabs.push(Tab::sequence(second));

        app.active = 0;

        let docs = app.session_documents();
        let mut build = AutosaveBuild::new(PathBuf::from("autosave.grsx"), &docs, Some(0));

        assert!(build.capture_next(&docs));
        drop(docs);

        // El primer documento cambia después de haber sido capturado y el
        // segundo cambia antes de serlo. Ninguno de los dos debe reiniciar
        // el build ni descartar el snapshot ya obtenido.
        let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) else {
            panic!("first sequence document");
        };
        document.data.sequence.residues = "GGGG".to_owned();
        document.history.version = document.history.version.wrapping_add(1);

        let Some(Tab::Sequence(document)) = app.tabs.get_mut(1) else {
            panic!("second sequence document");
        };
        document.data.sequence.residues = "TTTT".to_owned();
        document.history.version = document.history.version.wrapping_add(1);

        let docs = app.session_documents();

        assert!(build.matches_session(&docs));
        assert!(!build.is_complete());
        assert!(build.capture_next(&docs));
        assert!(build.is_complete());

        assert_eq!(build.snapshots.len(), 2);
        assert_eq!(build.snapshots[0].data.sequence.residues, "AAAA");
        assert_eq!(build.snapshots[1].data.sequence.residues, "TTTT");
    }

    #[test]
    fn sequence_info_cache_stays_put_until_a_document_changes() {
        let mut app = GeneRs::default();
        app.tabs.clear();

        let mut document = test_document("Cached");
        document.data.sequence.residues = "ATGC".repeat(1024);
        app.tabs.push(Tab::sequence(document));
        app.active = 0;

        app.refresh_sequence_doc_infos();
        let first = Arc::clone(&app.sequence_doc_infos);
        assert_eq!(first.len(), 1);
        assert_eq!(first[0].1, "Cached");

        app.refresh_sequence_doc_infos();
        assert!(Arc::ptr_eq(&first, &app.sequence_doc_infos));

        let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) else {
            panic!("sequence document");
        };
        document.data.sequence.name = "Renamed".to_owned();
        document.history.version = document.history.version.wrapping_add(1);

        app.refresh_sequence_doc_infos();
        assert!(!Arc::ptr_eq(&first, &app.sequence_doc_infos));
        assert_eq!(app.sequence_doc_infos[0].1, "Renamed");
    }

    #[test]
    fn native_save_uses_existing_grsx_path_without_exporting() {
        let directory = temp_dir("native-existing-path");
        let path = directory.join("working.grsx");

        let mut app = GeneRs::default();
        app.tabs.clear();
        let mut document = test_document("Working");
        document.storage.save_path = Some(path.clone());
        app.tabs.push(Tab::sequence(document));
        app.active = 0;

        app.save_native_active(false);

        assert!(path.exists());
        assert!(!app.has_unsaved());
        let Some(Tab::Sequence(document)) = app.tabs.first() else {
            panic!("saved document");
        };
        assert!(document.storage.export_path.is_none());

        std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
    }

    #[test]
    fn export_writes_sequence_without_clearing_dirty_state() {
        let directory = temp_dir("export-not-save");
        let path = directory.join("working.fa");

        let mut app = GeneRs::default();
        app.tabs.clear();
        app.tabs.push(Tab::sequence(test_document("Working")));
        app.active = 0;

        let outcome = app.perform_export(path.clone());

        assert!(matches!(outcome, ExportOutcome::Exported));
        assert!(path.exists());
        assert!(app.has_unsaved());
        let Some(Tab::Sequence(document)) = app.tabs.first() else {
            panic!("exported document");
        };
        assert!(document.storage.save_path.is_none());

        std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
    }

    #[test]
    fn imported_sequence_opens_as_a_document() {
        let directory = temp_dir("import-sequence");
        let path = directory.join("incoming.fa");
        std::fs::write(&path, ">Imported\nACGT\n").unwrap();

        let mut app = GeneRs::default();
        app.tabs.clear();
        app.open_sequence(path);

        let Some(Tab::Sequence(document)) = app.tabs.first() else {
            panic!("imported sequence must open in a document");
        };
        assert_eq!(document.data.sequence.name, "Imported");

        std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
    }

    #[test]
    fn sequence_info_cache_keeps_unchanged_documents_untouched() {
        let mut app = GeneRs::default();
        app.tabs.clear();

        let mut first = test_document("First");
        first.data.sequence.residues = "AAAA".to_owned();
        app.tabs.push(Tab::sequence(first));

        let mut second = test_document("Second");
        second.data.sequence.residues = "CCCC".to_owned();
        app.tabs.push(Tab::sequence(second));

        app.active = 0;
        app.refresh_sequence_doc_infos();
        let untouched = app.sequence_doc_infos[1].2.as_ptr();

        let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) else {
            panic!("first document");
        };
        document.data.sequence.residues = "GGGG".to_owned();
        document.history.version = document.history.version.wrapping_add(1);

        app.refresh_sequence_doc_infos();

        assert_eq!(app.sequence_doc_infos[0].2, "GGGG");
        assert_eq!(app.sequence_doc_infos[1].2, "CCCC");
        assert_eq!(app.sequence_doc_infos[1].2.as_ptr(), untouched);
    }

    fn cached_feature_alignment_fixture() -> (GeneRs, Feature, u64) {
        let mut app = GeneRs::default();
        app.tabs.clear();
        app.tabs.push(Tab::sequence(test_document("Cached")));
        app.active = 0;
        app.refresh_sequence_doc_infos();

        let feature = Feature {
            name: "cached".to_owned(),
            kind: "misc_feature".to_owned(),
            strand: crate::model::Strand::Forward,
            ranges: crate::model::single_range(0..4),
            qualifiers: Vec::new(),
        };

        let (revision, docs_revision) = {
            let Some(Tab::Sequence(document)) = app.tabs.first() else {
                panic!("cached document");
            };
            (document.history.version, app.docs_revision_hash())
        };

        app.feature_alignment_cache.push(CachedFeatureAlignments {
            doc_tab: 0,
            revision,
            docs_revision,
            feature: feature.clone(),
            alignments: FeatureAlignments::default(),
        });

        (app, feature, docs_revision)
    }

    #[test]
    fn feature_alignment_cache_reuses_results_without_starting_a_job() {
        let (mut app, feature, _) = cached_feature_alignment_fixture();

        let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) else {
            panic!("cached document");
        };
        document.view.feature_ui.open_properties(&feature);
        document
            .view
            .feature_ui
            .request_alignments_for_test(&feature);

        app.start_pending_feature_alignments(0);

        assert!(app.background_job.is_none());

        let Some(Tab::Sequence(document)) = app.tabs.first() else {
            panic!("cached document");
        };
        assert!(document.view.feature_ui.has_alignments_for_test());
    }

    #[test]
    fn feature_alignment_cache_invalidates_after_document_edit() {
        let (mut app, feature, docs_before) = cached_feature_alignment_fixture();

        let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) else {
            panic!("cached document");
        };
        document.data.sequence.residues.push('A');
        document.history.version = document.history.version.wrapping_add(1);
        document.view.feature_ui.open_properties(&feature);
        document
            .view
            .feature_ui
            .request_alignments_for_test(&feature);

        app.refresh_sequence_doc_infos();
        assert_ne!(docs_before, app.docs_revision_hash());

        app.start_pending_feature_alignments(0);

        assert!(app.background_job.is_some());

        let Some(Tab::Sequence(document)) = app.tabs.first() else {
            panic!("cached document");
        };
        assert!(!document.view.feature_ui.has_alignments_for_test());
    }

    #[test]
    fn feature_alignment_cache_key_tracks_document_revisions() {
        let mut app = GeneRs::default();
        app.tabs.clear();
        app.tabs.push(Tab::sequence(test_document("First")));
        app.tabs.push(Tab::sequence(test_document("Second")));
        app.active = 0;
        app.refresh_sequence_doc_infos();

        let before = app.docs_revision_hash();

        let Some(Tab::Sequence(document)) = app.tabs.get_mut(1) else {
            panic!("second document");
        };
        document.data.sequence.residues.push('A');
        document.history.version = document.history.version.wrapping_add(1);
        app.refresh_sequence_doc_infos();

        assert_ne!(before, app.docs_revision_hash());
    }

    #[test]
    fn project_files_are_sorted_and_hide_dotfiles() {
        let directory = temp_dir("project-files");
        std::fs::write(directory.join("zeta.fa"), ">z").unwrap();
        std::fs::write(directory.join("Alpha.fa"), ">a").unwrap();
        std::fs::write(directory.join(".hidden.fa"), ">h").unwrap();
        std::fs::create_dir(directory.join("subfolder")).unwrap();

        let files = read_project_files(&directory).expect("project files");
        let names: Vec<String> = files.iter().map(|path| home::file_name(path)).collect();

        assert_eq!(names, vec!["Alpha.fa".to_owned(), "zeta.fa".to_owned()]);

        std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
    }

    #[test]
    fn missing_project_folder_is_reported() {
        let directory = temp_dir("missing-project");
        std::fs::remove_dir_all(&directory).expect("remove temporary directory");

        assert!(read_project_files(&directory).is_err());
    }

    #[test]
    #[ignore = "benchmark manual"]
    fn benchmark_sequence_info_cache_1mb_and_10mb() {
        for size in [1_000_000_usize, 10_000_000] {
            let mut app = GeneRs::default();
            app.tabs.clear();

            let mut sequence = Sequence::new_empty(SeqKind::Dna);
            sequence.name = format!("Benchmark {size}");
            sequence.residues = "ACGT".repeat(size / 4);
            app.tabs.push(Tab::sequence(Document::new(sequence)));
            app.active = 0;

            let first_started = Instant::now();
            app.refresh_sequence_doc_infos();
            let first = first_started.elapsed();

            let idle_started = Instant::now();
            for _ in 0..100 {
                app.refresh_sequence_doc_infos();
            }
            let idle = idle_started.elapsed() / 100;

            println!(
                "cache {size} residuos: primera reconstrucción {first:?}, refresco sin cambios {idle:?}"
            );
        }
    }

    #[test]
    #[ignore = "benchmark manual"]
    fn benchmark_project_folder_5000_files() {
        let directory = temp_dir("bench-5000");
        for index in 0..5_000 {
            std::fs::write(
                directory.join(format!("sequence-{index:05}.fa")),
                ">x\nACGT\n",
            )
            .unwrap();
        }

        let started = Instant::now();
        let files = read_project_files(&directory).expect("project files");
        let elapsed = started.elapsed();

        assert_eq!(files.len(), 5_000);
        println!("lectura y orden de 5000 archivos: {elapsed:?}");

        std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
    }
}
