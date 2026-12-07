use super::*;
use crate::ui::commands;
use crate::ui::sequencing_results_page;
use std::hash::{Hash, Hasher};

/// 90 % del monitor: casi maximizado, con un margen visible.
pub(super) fn startup_window_size(monitor: egui::Vec2) -> egui::Vec2 {
    egui::vec2((monitor.x * 0.90).max(900.0), (monitor.y * 0.90).max(600.0))
}

impl GenoTools {
    pub(super) fn menu_state(&self) -> titlebar::MenuState<'_> {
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

            tabs: &self.tab_titles,

            active: self.active,
            has_session_path: document.is_some_and(|doc| doc.storage.save_path.is_some()),
            sequence_docs: self
                .tabs
                .iter()
                .filter(|tab| matches!(tab, Tab::Sequence(_)))
                .count(),
            pcr_panel_open: document.is_some_and(|doc| doc.view.pcr_panel_open),
            gel_panel_open: document.is_some_and(|doc| doc.view.gel_panel_open),
            common_features_open: document.is_some_and(|doc| doc.view.feature_ui.common.panel_open),
            project_panel_open: self.project_panel_open,
        }
    }

    /// Firma barata de todo lo que puede cambiar el título de una pestaña.
    /// Evita formatear y clonar los títulos en cada frame.
    /// Devuelve además si alguna pestaña tiene cambios sin guardar.
    fn tab_titles_signature(&self) -> (u64, bool) {
        let mut any_unsaved = false;
        let mut hasher = std::collections::hash_map::DefaultHasher::new();

        (crate::i18n::lang() as u8).hash(&mut hasher);
        self.tabs.len().hash(&mut hasher);

        for tab in &self.tabs {
            match tab {
                Tab::Home => 0u8.hash(&mut hasher),
                Tab::NewSequence => 1u8.hash(&mut hasher),
                Tab::Sequence(document) => {
                    2u8.hash(&mut hasher);
                    document.data.sequence.name.hash(&mut hasher);
                    let dirty = document.is_dirty();
                    any_unsaved |= dirty;
                    dirty.hash(&mut hasher);
                }
                Tab::AlignmentResults(state) => {
                    3u8.hash(&mut hasher);
                    state.query_doc_name.hash(&mut hasher);
                }
                Tab::MsaResults(state) => {
                    4u8.hash(&mut hasher);
                    state
                        .result
                        .as_ref()
                        .and_then(|result| result.rows.first())
                        .map(|row| row.name.as_str())
                        .hash(&mut hasher);
                }
                Tab::SequencingResults(state) => {
                    5u8.hash(&mut hasher);
                    state.report.dataset_name.hash(&mut hasher);
                }
                Tab::SequenceEditor(state) => {
                    6u8.hash(&mut hasher);
                    state.document.data.sequence.name.hash(&mut hasher);
                    let dirty = state.document.is_dirty();
                    any_unsaved |= dirty;
                    dirty.hash(&mut hasher);
                }
            }
        }

        (hasher.finish(), any_unsaved)
    }

    /// Se llama al final del frame, cuando ya se han aplicado todos los
    /// cambios: el autoguardado no puede leer un estado atrasado.
    fn refresh_tab_titles(&mut self, ctx: &egui::Context) -> bool {
        let (signature, any_unsaved) = self.tab_titles_signature();

        if self.tab_titles_revision != Some(signature) || self.tab_titles.len() != self.tabs.len() {
            self.tab_titles = self.tabs.iter().map(Tab::title).collect();
            // Las pestañas ya se dibujaron: hace falta otro frame.
            if self.tab_titles_revision.replace(signature).is_some() {
                ctx.request_repaint();
            }
        }

        any_unsaved
    }

    /// Arranca con una ventana amplia, pero deja margen alrededor para que
    /// no parezca maximizada. Se ejecuta una sola vez, cuando el monitor ya
    /// es conocido.
    fn apply_initial_window_size(&mut self, ctx: &egui::Context) {
        if self.initial_window_sized {
            return;
        }

        let Some(monitor) = ctx.input(|input| input.viewport().monitor_size) else {
            return;
        };

        if monitor.x <= 0.0 || monitor.y <= 0.0 {
            return;
        }

        self.initial_window_sized = true;

        ctx.send_viewport_cmd(egui::ViewportCommand::InnerSize(startup_window_size(
            monitor,
        )));
    }

    /// Auto-colapsa el panel de proyecto en ventanas estrechas. La primera
    /// transición es automática; cualquier ajuste manual del usuario manda
    /// a partir de ese momento.
    fn sync_project_panel(&mut self, available_width: f32) {
        if self.project_panel_manual_override {
            return;
        }

        self.project_panel_open = available_width >= 760.0;
    }

    /// Reconstruye la cache de documentos solo si cambió alguno.
    ///
    /// La comprobación es barata: nombre, longitud, tipo y revisión del
    /// historial. Al editar solo se reemplaza la entrada del documento
    /// afectado; los documentos sin cambios conservan sus residuos.
    pub(super) fn refresh_sequence_doc_infos(&mut self) {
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

    fn settings_dialog(&mut self, ctx: &egui::Context) {
        let Some(draft) = &mut self.settings_window else {
            return;
        };

        match settings_window::show(ctx, draft) {
            settings_window::Outcome::Open => return,
            settings_window::Outcome::Cancel => {}
            settings_window::Outcome::Accept => {
                if let Err(error) = settings::save(&draft.settings) {
                    draft.error = Some(error);
                    return;
                }
                let new = draft.settings.clone();
                let limit = new.recent_limit;
                settings::apply(ctx, &settings::current(), new);

                for (name, list) in [
                    ("recent_files.txt", &mut self.recent_files),
                    ("recent_projects.txt", &mut self.recent_projects),
                    ("recent_sessions.txt", &mut self.recent_sessions),
                ] {
                    if list.len() > limit {
                        list.truncate(limit);
                        save_list(name, list);
                    }
                }
            }
        }

        self.settings_window = None;
        ctx.request_repaint();
    }

    pub(super) fn docs_revision_hash(&self) -> u64 {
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

    pub(super) fn sequence_doc_infos_are_current(&self) -> bool {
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
}

impl eframe::App for GenoTools {
    fn clear_color(&self, visuals: &egui::Visuals) -> [f32; 4] {
        let c = visuals.window_fill;
        [
            c.r() as f32 / 255.0,
            c.g() as f32 / 255.0,
            c.b() as f32 / 255.0,
            c.a() as f32 / 255.0,
        ]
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

        self.apply_initial_window_size(ui.ctx());

        self.refresh_sequence_doc_infos();
        // Solo el primer frame; después la caché llega del final del anterior.
        if self.tab_titles_revision.is_none() {
            self.refresh_tab_titles(ui.ctx());
        }
        self.sync_project_panel(ui.available_width());

        let active_title = self
            .tab_titles
            .get(self.active)
            .cloned()
            .unwrap_or_else(|| "GenoTools".to_owned());
        let window_title = if matches!(self.tabs.get(self.active), Some(Tab::Home)) {
            "GenoTools".to_owned()
        } else {
            format!("{active_title} — GenoTools")
        };

        if self.window_title != window_title {
            ui.ctx()
                .send_viewport_cmd(egui::ViewportCommand::Title(window_title.clone()));
            self.window_title = window_title.clone();
        }

        // El estado solo toma prestados los títulos cacheados; el bloque
        // termina el préstamo antes de mutar el resto de la aplicación.
        let (close_clicked, shortcut_action) = {
            let menu_state = self.menu_state();
            let close_clicked = titlebar::show(ui, &window_title, &menu_state, &mut action);
            toolbar::show(ui, &menu_state, &mut action);
            let typing = ui.ctx().egui_wants_keyboard_input();
            let shortcut_action = commands::shortcut_action(ui.ctx(), &menu_state, typing);

            (close_clicked, shortcut_action)
        };

        let os_close = ui.input(|input| input.viewport().close_requested());

        if (close_clicked || os_close) && !self.allow_close {
            if self.has_unsaved() {
                if os_close {
                    ui.ctx()
                        .send_viewport_cmd(egui::ViewportCommand::CancelClose);
                }

                self.quit_pending = true;
            } else {
                // El botón de cierre de la ventana no pasa por `quit()`.
                self.remove_stale_recovery();
                if close_clicked {
                    ui.ctx().send_viewport_cmd(egui::ViewportCommand::Close);
                }
            }
        }

        if matches!(action, HomeAction::None)
            && let Some(shortcut_action) = shortcut_action
        {
            action = shortcut_action;
        }

        // Root panels, creados antes del contenido central.
        let requested_open = self.project_panel_open;
        let mut panel_open = requested_open;

        egui::Panel::left("project_panel")
            .resizable(true)
            .default_size(220.0)
            .min_size(160.0)
            .max_size(360.0)
            .frame(egui::Frame::side_top_panel(ui.style()).fill(egui::Color32::TRANSPARENT))
            .show_collapsible(ui, &mut panel_open, |ui| {
                home::project_panel(ui, self, &mut action);
            });

        if panel_open != requested_open {
            self.project_panel_open = panel_open;
            self.project_panel_manual_override = true;
        }

        tabs::show(ui, self, &mut action);

        let mut new_document: Option<Document> = None;
        let mut open_sequence: Option<sequencing_results_page::OpenSequenceRequest> = None;

        // Central panel: Document content only
        // Las zonas del documento llegan hasta los bordes.
        let is_document = matches!(self.tabs.get(self.active), Some(Tab::Sequence(_)));
        let mut frame = egui::Frame::central_panel(ui.style()).fill(egui::Color32::TRANSPARENT);
        if is_document {
            frame.inner_margin = egui::Margin::ZERO;
            ui.spacing_mut().item_spacing.y = 0.0;
        }

        egui::CentralPanel::default().frame(frame).show(ui, |ui| {
            if self.error.is_some() || self.notice.is_some() {
                // El documento no tiene margen; los avisos sí.
                let pad = if is_document {
                    crate::ui::theme::spacing::SP_SM as i8
                } else {
                    0
                };
                egui::Frame::new().inner_margin(pad).show(ui, |ui| {
                    if let Some(error) = &self.error {
                        ui.horizontal(|ui| {
                            let p = palette(ui);
                            ui.colored_label(p.danger, error);

                            if crate::ui::layout::icon_button(
                                ui,
                                "×",
                                tr!("Dismiss error", "Descartar error"),
                            )
                            .clicked()
                            {
                                dismiss_error = true;
                            }
                        });
                    }

                    if let Some(notice) = &self.notice {
                        ui.horizontal_wrapped(|ui| {
                            ui.weak(notice);

                            if crate::ui::layout::icon_button(
                                ui,
                                "×",
                                tr!("Dismiss notice", "Descartar aviso"),
                            )
                            .clicked()
                            {
                                dismiss_notice = true;
                            }
                        });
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
            let is_sequence_editor = matches!(self.tabs.get(index), Some(Tab::SequenceEditor(_)));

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
                if let Some(alignment) = save_feature_alignment {
                    self.save_alignment_feature(index, &alignment);
                }

                if close_tab {
                    self.close_tab(index);
                }
            } else if is_msa_results {
                let mut close_tab = false;
                if let Some(Tab::MsaResults(state)) = self.tabs.get_mut(index) {
                    msa_results_page::show(ui, state, &mut || {
                        close_tab = true;
                    });
                }

                if close_tab {
                    self.close_tab(index);
                }
            } else if is_sequence_editor {
                let mut open_as_document = false;
                if let Some(Tab::SequenceEditor(state)) = self.tabs.get_mut(index) {
                    open_as_document = crate::ui::layout::action_button(
                        ui,
                        tr!("Open as document", "Abrir como documento"),
                        crate::ui::layout::ActionKind::Secondary,
                        true,
                    )
                    .clicked();
                    crate::ui::sequence_editor::show(ui, state);
                }
                if open_as_document {
                    self.editor_to_document(index);
                }
            } else {
                // Sequencing results tab
                let mut close_tab = false;
                if let Some(Tab::SequencingResults(state)) = self.tabs.get_mut(index) {
                    sequencing_results_page::show(ui, state, &mut || {
                        close_tab = true;
                    });
                    open_sequence = state.take_open_request();
                }

                if close_tab {
                    self.close_tab(index);
                }
            }
        });

        if let Some(request) = open_sequence {
            self.open_sequence_in_viewer(request);
        }

        // Check for pending PCR document from the PCR panel
        let mut pcr_document: Option<Document> = None;
        if let Some(Tab::Sequence(doc)) = self.tabs.get_mut(self.active)
            && let Some(doc_data) = doc.derived.pending_pcr_document.take()
        {
            pcr_document = Some(Document::from_data(doc_data));
        }

        // Antes de abrir documentos nuevos, que cambian la pestaña activa.
        let document_message = match self.tabs.get_mut(self.active) {
            Some(Tab::Sequence(doc)) => doc.derived.pending_message.take(),
            _ => None,
        };
        // `remove_temp` exige `Default`, por eso el valor va dentro de `Option`.
        let gel_message = ui.ctx().data_mut(|data| {
            data.remove_temp::<Option<Result<String, String>>>(crate::ui::digest_ui::gel_save_id())
                .flatten()
        });

        for message in document_message.into_iter().chain(gel_message) {
            match message {
                Ok(notice) => self.notice = Some(notice),
                Err(error) => self.error = Some(error),
            }
            // El aviso se dibuja antes en el frame: hace falta otro.
            ui.ctx().request_repaint();
        }

        if let Some(mut document) = new_document.or(pcr_document) {
            let name = self.unique_document_name(&document.data.sequence.name);

            document.data.sequence.name = name;

            self.tabs.push(Tab::sequence(document));

            self.active = self.tabs.len() - 1;

            self.error = None;
            self.notice = Some(
                tr!(
                    "PCR product opened in a new tab.",
                    "Producto de PCR abierto en una pestaña nueva."
                )
                .to_owned(),
            );
        }

        if dismiss_error {
            self.error = None;
        }

        if dismiss_notice {
            self.notice = None;
        }

        let ctx = ui.ctx().clone();

        self.handle_dropped_files(&ctx);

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

            HomeAction::OpenSequencingDialog => {
                self.sequencing_dialog.open();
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

            HomeAction::OpenSettings => {
                self.settings_window = Some(SettingsDraft::new(settings::current()));
            }

            HomeAction::Export => {
                self.export_active(false);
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
                    .add_filter(tr!("GenoTools session", "Sesión de GenoTools"), &["grsx"])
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

            HomeAction::Quit => {
                if self.has_unsaved() {
                    self.quit_pending = true;
                } else {
                    self.quit(&ctx);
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

            HomeAction::OpenSelection => {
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

            HomeAction::ToggleProjectPanel => {
                self.project_panel_open = !self.project_panel_open;
                self.project_panel_manual_override = true;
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

        // Después de la acción: un diálogo se dibuja en el mismo frame que lo
        // abre y el teclado queda bloqueado desde el siguiente.
        // Antes que los avisos de cierre: deben quedar por encima.
        self.settings_dialog(&ctx);
        self.export_warning_dialog(&ctx);
        self.pending_open_session_dialog(&ctx);
        self.recovery_dialog(&ctx);
        self.unsaved_dialog(&ctx);
        self.quit_dialog(&ctx);
        self.assembly_dialog(&ctx);
        self.alignment_dialog(&ctx);
        self.sequencing_dialog(&ctx);
        self.background_job_ui(&ctx);

        // Check for "Open in Editor" signal from sequencing results and consume it,
        // so the editor tab is opened only once.
        let editor_signal = egui::Id::unique("open_sequencing_editor");
        if let Some(paired) = ctx.memory(|mem| {
            mem.data
                .get_temp::<crate::analysis::sequencing::PairedConsensus>(editor_signal)
        }) {
            ctx.memory_mut(|mem| {
                mem.data
                    .remove::<crate::analysis::sequencing::PairedConsensus>(editor_signal);
            });
            self.open_sequence_editor(paired);
        }

        let any_unsaved = self.refresh_tab_titles(&ctx);
        self.autosave_if_needed(&ctx, any_unsaved);

        window_frame.finish(ui);
    }
}
