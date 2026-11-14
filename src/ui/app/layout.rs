use super::*;

impl GeneRs {
    pub(super) fn menu_state(&self) -> titlebar::MenuState {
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

        // Root panels, creados antes del contenido central.
        tabs::show(ui, self, &mut action);
        home::toolbar(ui, &mut action);

        egui::Panel::left("project_panel")
            .default_size(220.0)
            .frame(egui::Frame::side_top_panel(ui.style()).fill(egui::Color32::TRANSPARENT))
            .show(ui, |ui| {
                home::project_panel(ui, self, &mut action);
            });

        if let Some(Tab::Sequence(document)) = self.tabs.get(self.active) {
            status_bar::show(
                ui,
                &document.data.sequence,
                &document.view,
                &document.data.reaction,
            );
        }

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
                                name: format!("Alineamiento: {}", alignment.target),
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
