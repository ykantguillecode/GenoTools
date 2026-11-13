use crate::ui::theme::spacing;
use eframe::egui;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use crate::home::{self, HomeAction};
use crate::model::{DocumentData, SeqKind, Sequence};
use crate::report;
use crate::seqview::{self, Document, DocumentDerived, SeqViewState};
use crate::ui::alignment_dialog;
use crate::ui::alignment_dialog::AlignmentDialogState;
use crate::ui::alignment_results_page;
use crate::ui::alignment_results_page::AlignmentResultsState;
use crate::ui::assembly_page::{self, AssemblyAction, AssemblyPrimerAddition, AssemblyState};
use crate::ui::doc_tabs::DocTab;
use crate::ui::window_frame::WindowFrame;
use crate::{export, formats, newseq, tabs, titlebar};

use crate::session::{self, LoadedSession, SessionSaveError};

pub enum Tab {
    Home,
    NewSequence,
    Sequence(Document),
    AlignmentResults(AlignmentResultsState),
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
        }
    }
}

pub struct GeneRs {
    pub project_folder: Option<PathBuf>,
    pub recent_files: Vec<PathBuf>,
    pub recent_projects: Vec<PathBuf>,
    pub recent_sessions: Vec<PathBuf>,

    pub tabs: Vec<Tab>,
    pub active: usize,

    pub error: Option<String>,

    /// Mensaje informativo, separado de los errores.
    pub notice: Option<String>,

    pub pending_close: Option<usize>,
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
}

const AUTOSAVE_INTERVAL: Duration = Duration::from_secs(120);

impl Default for GeneRs {
    fn default() -> Self {
        Self {
            project_folder: None,

            recent_files: load_list("recent_files.txt"),

            recent_projects: load_list("recent_projects.txt"),
            recent_sessions: load_recent_sessions(),

            tabs: vec![Tab::Home],

            active: 0,

            error: None,
            notice: None,

            pending_close: None,
            quit_pending: false,
            allow_close: false,

            recovery_available: recovery_path().filter(|path| path.exists()),
            pending_export: None,

            assembly: AssemblyState::default(),

            alignment_dialog: AlignmentDialogState::new(),

            last_autosave: None,
        }
    }
}

impl GeneRs {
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

                    self.tabs.push(Tab::Sequence(document));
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

    fn autosave_if_needed(&mut self) {
        if !self.has_unsaved() {
            self.last_autosave = None;

            return;
        }

        let due = self
            .last_autosave
            .map_or(true, |started| started.elapsed() >= AUTOSAVE_INTERVAL);

        if !due {
            return;
        }

        let Some(path) = recovery_path() else {
            return;
        };

        let documents: Vec<&Document> = self.session_documents();

        if documents.is_empty() {
            return;
        }

        let active_index = self.active_session_index();

        match session::save_session(&path, &documents, active_index) {
            Ok(()) => {
                self.last_autosave = Some(Instant::now());
            }

            Err(_) => {
                // No interrumpimos el trabajo por un
                // fallo transitorio de autoguardado.
            }
        }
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
                            self.tabs.push(Tab::Sequence(document));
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

    pub fn open_session(&mut self, path: PathBuf) {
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

                // Conservamos Home y sustituimos los documentos abiertos
                // por los contenidos en la sesión.
                self.tabs.retain(|tab| matches!(tab, Tab::Home));

                for document in documents {
                    self.tabs.push(Tab::Sequence(document));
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

    fn session_documents(&self) -> Vec<&Document> {
        self.tabs
            .iter()
            .filter_map(|tab| match tab {
                Tab::Sequence(document) => Some(document),

                _ => None,
            })
            .collect()
    }

    fn active_session_index(&self) -> Option<usize> {
        let mut index = None;

        for (position, tab) in self.tabs.iter().enumerate() {
            if matches!(tab, Tab::Sequence(_)) {
                if position == self.active {
                    index = Some(self.session_documents().len() - 1);
                }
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

            let existing_path =
                active_document.and_then(|document| document.storage.save_path.clone());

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

        let document_refs: Vec<&Document> = self.session_documents();

        session::save_session(&path, &document_refs, active_index)?;
        self.remember_session(&path);

        for document in self.tabs.iter_mut().filter_map(|tab| match tab {
            Tab::Sequence(document) => Some(document),

            _ => None,
        }) {
            document.storage.save_path = Some(path.clone());

            document.mark_saved();
        }

        self.error = None;

        self.notice = Some(format!("Sesión guardada en {}.", path.display(),));

        Ok(())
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
                if let Some(Tab::Sequence(document)) = self.tabs.get(index) {
                    failures.push(SaveAllFailure {
                        name: document.data.sequence.name.clone(),
                        path: PathBuf::from("(sin destino)"),
                        reason: "guardado cancelado por el usuario".to_owned(),
                    });
                }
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
                    Some(Tab::Sequence(document)) => Some(document),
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
            self.notice =
                Some("Todos los documentos modificados se guardaron correctamente.".to_owned());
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
        self.tabs.push(Tab::Sequence(duplicate));
        self.active = self.tabs.len() - 1;
    }

    fn create_selection_document(&mut self) {
        let Some(Tab::Sequence(document)) = self.tabs.get(self.active) else {
            return;
        };
        let name = self.unique_document_name(&format!("{} selection", document.data.sequence.name));
        let Some(selection) = document.from_selection(name) else {
            return;
        };
        self.tabs.push(Tab::Sequence(selection));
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
        self.tabs.push(Tab::Sequence(copy));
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
                "El guardado completo del documento todavía \
                 no está implementado. Exportar FASTA o GenBank \
                 no conserva los primers ni las condiciones de PCR.",
            );

            ui.add_space(spacing::SP_MD);

            ui.horizontal_wrapped(|ui| {
                if ui.button("Exportar secuencia…").clicked() {
                    choice = Some(Choice::Export);
                }

                if ui.button("Guardar sesión…").clicked() {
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

                match self.save_session_active(true) {
                    Ok(()) => {
                        self.close_tab(index);
                        self.pending_close = None;
                    }

                    Err(SessionSaveError::InvalidSession { .. }) => {
                        self.pending_close = None;
                    }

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

                self.tabs.push(Tab::Sequence(document));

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

        // Collect sequence document info (tab index, name, sequence, kind)
        let seq_doc_infos: Vec<(usize, String, String, SeqKind)> = self.tabs
            .iter()
            .enumerate()
            .filter_map(|(i, tab)| {
                if let Tab::Sequence(doc) = tab {
                    Some((i, doc.data.sequence.name.clone(), doc.data.sequence.residues.clone(), doc.data.sequence.kind))
                } else {
                    None
                }
            })
            .collect();

        let output = alignment_dialog::show(ctx, &mut self.alignment_dialog, &seq_doc_infos);

        if let Some(result) = output {
            // Run the alignment
            let alignment = crate::analysis::alignment::align_pairwise(&result.query, &result.target, &result.config);

            // Get query document name and tab index for "Save as Feature"
            let query_doc_name = if self.alignment_dialog.use_manual_query {
                "Manual Sequence".to_string()
            } else if let Some(idx) = self.alignment_dialog.query_doc {
                self.tabs.get(idx).and_then(|tab| match tab {
                    Tab::Sequence(doc) => Some(doc.data.sequence.name.clone()),
                    _ => None,
                }).unwrap_or_else(|| "Unknown".to_string())
            } else {
                "Unknown".to_string()
            };

            let query_doc_tab = self.alignment_dialog.query_doc;

            // Create new alignment results tab
            let results_state = AlignmentResultsState::new(alignment, query_doc_name, query_doc_tab);
            self.tabs.push(Tab::AlignmentResults(results_state));
            self.active = self.tabs.len() - 1;

            self.error = None;
            self.notice = Some("Alineamiento completado. Resultados abiertos en una pestaña nueva.".to_owned());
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

    pub fn open_project(&mut self, path: PathBuf) {
        self.recent_projects.retain(|candidate| candidate != &path);

        self.recent_projects.insert(0, path.clone());

        self.recent_projects.truncate(10);

        save_list("recent_projects.txt", &self.recent_projects);

        self.project_folder = Some(path);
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
            *tab = Tab::Sequence(document);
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
                "El guardado completo todavía no está implementado. \
                 Puedes exportar las secuencias, pero eso no \
                 conserva todos los datos de los documentos.",
            );

            ui.add_space(spacing::SP_MD);

            ui.horizontal_wrapped(|ui| {
                if ui.button("Exportar secuencias…").clicked() {
                    choice = Some(Choice::Export);
                }

                if ui.button("Guardar sesión…").clicked() {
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

            Some(Choice::SaveSession) => match self.save_session_active(true) {
                Ok(()) => {
                    self.quit(ctx);
                }

                Err(SessionSaveError::InvalidSession { .. }) => {
                    self.quit_pending = false;
                }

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
            self.export_active(false);
        } else if save_as {
            self.export_active(true);
        } else if save_session {
            let _ = self.save_session_active(false);
        } else if save_session_as {
            let _ = self.save_session_active(true);
        }

        egui::Panel::left("project_panel")
            .default_size(220.0)
            .frame(egui::Frame::side_top_panel(ui.style()).fill(egui::Color32::TRANSPARENT))
            .show(ui, |ui| {
                home::project_panel(ui, self, &mut action);
            });

        let mut new_document: Option<Document> = None;

        egui::CentralPanel::default()
            .frame(egui::Frame::central_panel(ui.style()).fill(egui::Color32::TRANSPARENT))
            .show(ui, |ui| {
                tabs::show(ui, self, &mut action);

                home::toolbar(ui, &mut action);

                if let Some(error) = &self.error {
                    ui.horizontal(|ui| {
                        ui.colored_label(egui::Color32::LIGHT_RED, error);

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

                // Collect sequence document info for alignment dialog (names, indices, sequences)
                let seq_doc_infos: Vec<(usize, String, String, SeqKind)> = self.tabs
                    .iter()
                    .enumerate()
                    .filter_map(|(i, tab)| {
                        if let Tab::Sequence(doc) = tab {
                            Some((i, doc.data.sequence.name.clone(), doc.data.sequence.residues.clone(), doc.data.sequence.kind))
                        } else {
                            None
                        }
                    })
                    .collect();

                // Check for alignment results tab
                let is_alignment_results = matches!(self.tabs.get(index), Some(Tab::AlignmentResults(_)));

                if is_home {
                    home::content(ui, self, &mut action);
                } else if is_newseq {
                    newseq::show(ui, &mut action);
                } else if is_sequence {
                    // Now mutably borrow the specific document
                    if let Some(Tab::Sequence(document)) = self.tabs.get_mut(index) {
                        new_document = seqview::show(ui, document, &seq_doc_infos);
                    }
                } else if is_alignment_results {
                    // Handle alignment results tab - extract data first to avoid borrow conflicts
                    let (query_doc_tab, _alignment_clone, _close_requested) = {
                        if let Some(Tab::AlignmentResults(state)) = self.tabs.get_mut(index) {
                            let query_doc_tab = state.query_doc_tab;
                            let alignment_clone = state.alignment.clone();
                            (query_doc_tab, alignment_clone, false)
                        } else {
                            (None, None, false)
                        }
                    };

                    // Need a dummy document for the alignment results page
                    let mut dummy_data = DocumentData::new(Sequence::new_empty(SeqKind::Dna));
                    let mut dummy_view = SeqViewState::new(&dummy_data.sequence);
                    let mut dummy_derived = DocumentDerived::new(&dummy_data.sequence);
                    let marks = crate::search::Marks::empty();

                    let mut close_tab = false;
                    let mut save_feature_alignment: Option<crate::analysis::alignment::Alignment> = None;

                    if let Some(Tab::AlignmentResults(state)) = self.tabs.get_mut(index) {
                        alignment_results_page::show(
                            ui,
                            state,
                            &mut dummy_data,
                            &mut dummy_view,
                            &mut dummy_derived,
                            &marks,
                            &mut |alignment, _| {
                                save_feature_alignment = Some(alignment.clone());
                            },
                            &mut || {
                                close_tab = true;
                            },
                        );
                    }

                    // Handle save as feature after the UI call to avoid borrow conflicts
                    if let Some(alignment) = save_feature_alignment {
                        if let Some(tab_idx) = query_doc_tab {
                            if let Some(Tab::Sequence(doc)) = self.tabs.get_mut(tab_idx) {
                                let feature = crate::model::Feature {
                                    name: format!("Alignment: {}", alignment.target),
                                    kind: "alignment".to_owned(),
                                    strand: crate::model::Strand::Forward,
                                    ranges: vec![alignment.query_start..alignment.query_end],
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
                    }

                    if close_tab {
                        self.tabs.remove(index);
                        if index < self.active || self.active >= self.tabs.len() {
                            self.active = self.active.saturating_sub(1);
                        }
                    }
                }
            });

        // Check for pending PCR document from the PCR panel
        let mut pcr_document: Option<Document> = None;
        if let Some(Tab::Sequence(doc)) = self.tabs.get_mut(self.active) {
            if let Some(doc_data) = doc.derived.pending_pcr_document.take() {
                pcr_document = Some(Document::from_data(doc_data));
            }
        }

        if let Some(mut document) = new_document.or(pcr_document) {
            let name = self.unique_document_name(&document.data.sequence.name);

            document.data.sequence.name = name;

            self.tabs.push(Tab::Sequence(document));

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
        self.autosave_if_needed();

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
                if let Some(path) = rfd::FileDialog::new()
                    .add_filter(
                        "Secuencias",
                        &[
                            "fa", "fasta", "fna", "faa", "fas", "gb", "gbk", "genbank", "gbff",
                            "dna",
                        ],
                    )
                    .pick_file()
                {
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

            HomeAction::Import => {}

            HomeAction::None => {}

            // Compatibilidad con los comandos actuales.
            // El guardado completo llegará en la siguiente fase.
            HomeAction::Save => {
                self.export_active(false);
            }

            HomeAction::SaveAs => {
                self.export_active(true);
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
                if let Err(SessionSaveError::InvalidSession { .. }) =
                    self.save_session_active(false)
                {
                    // El usuario canceló o no hay documentos.
                }
            }

            HomeAction::SaveSessionAs => {
                if let Err(SessionSaveError::InvalidSession { .. }) = self.save_session_active(true)
                {
                    // El usuario canceló o no hay documentos.
                }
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
        }

        self.assembly_dialog(&ctx);
        self.alignment_dialog(&ctx);

        window_frame.finish(ui);
    }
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

        app.tabs.push(Tab::Sequence(Document::from_data(
            crate::model::DocumentData::new(sequence),
        )));

        assert_eq!(app.available_document_name("Product"), "Product (copy)");

        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = "Other".to_owned();

        app.tabs.push(Tab::Sequence(Document::from_data(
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
}
