use eframe::egui;
use std::path::PathBuf;
use std::time::{Duration, Instant};

use crate::home::{self, HomeAction};
use crate::model::{SeqKind, Sequence};
use crate::seqview::{self, Document};
use crate::ui::window_frame::WindowFrame;
use crate::{export, formats, newseq, tabs, titlebar};

use crate::session::{self, LoadedSession, SessionSaveError};

pub enum Tab {
    Home,
    NewSequence,
    Sequence(Document),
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
        }
    }
}

pub struct GeneRs {
    pub project_folder: Option<PathBuf>,
    pub recent_files: Vec<PathBuf>,
    pub recent_projects: Vec<PathBuf>,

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

            tabs: vec![Tab::Home],

            active: 0,

            error: None,
            notice: None,

            pending_close: None,
            quit_pending: false,
            allow_close: false,

            recovery_available: recovery_path().filter(|path| path.exists()),

            last_autosave: None,
        }
    }
}

impl GeneRs {
    pub fn open_sequence(&mut self, path: PathBuf) {
        match formats::read_path(&path) {
            Ok(sequences) => {
                if sequences.is_empty() {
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

                for sequence in sequences {
                    let document = Document::from_import(sequence, path.clone());

                    self.tabs.push(Tab::Sequence(document));
                }

                self.active = self.tabs.len() - 1;
            }

            Err(error) => {
                self.error = Some(format!("{}: {error}", home::file_name(&path),));
            }
        }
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

            ui.add_space(4.0);

            ui.label(
                "Se ha encontrado una copia de recuperación \
             con cambios recientes.",
            );

            ui.add_space(10.0);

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

            ui.add_space(4.0);

            ui.label(format!("«{name}» contiene cambios sin guardar.",));

            ui.weak(
                "El guardado completo del documento todavía \
                 no está implementado. Exportar FASTA o GenBank \
                 no conserva los primers ni las condiciones de PCR.",
            );

            ui.add_space(10.0);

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

            ui.add_space(4.0);

            ui.label("Estos documentos contienen cambios sin guardar:");

            for name in &names {
                ui.label(format!("• {name}",));
            }

            ui.add_space(6.0);

            ui.weak(
                "El guardado completo todavía no está implementado. \
                 Puedes exportar las secuencias, pero eso no \
                 conserva todos los datos de los documentos.",
            );

            ui.add_space(10.0);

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

                if matches!(self.tabs[index], Tab::Home) {
                    home::content(ui, self, &mut action);
                } else if matches!(self.tabs[index], Tab::NewSequence) {
                    newseq::show(ui, &mut action);
                } else if let Tab::Sequence(document) = &mut self.tabs[index] {
                    seqview::show(ui, document);
                }
            });

        if dismiss_error {
            self.error = None;
        }

        if dismiss_notice {
            self.notice = None;
        }

        let ctx = ui.ctx().clone();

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

            HomeAction::NewSequence => {
                self.open_new_tab();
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
        }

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
