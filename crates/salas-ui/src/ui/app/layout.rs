use super::*;
use crate::ui::codon_tools::{CodonToolsKind, CodonToolsState};
use crate::ui::commands::{self, Command, MenuState};
use crate::ui::mutagenesis::MutagenesisState;
use crate::ui::sequencing_results_page;
use std::hash::{Hash, Hasher};

/// Entrada de la caché de documentos para diálogos y análisis entre documentos.
fn doc_info(document: &Document) -> SequenceDocInfo {
    (
        document.id,
        document.data.sequence.name.clone(),
        document.data.sequence.residues.clone(),
        document.data.sequence.kind,
    )
}

/// La entrada sigue valiendo: mismo documento, nombre, longitud, tipo y revisión.
fn info_matches(info: &SequenceDocInfo, revision: u64, document: &Document) -> bool {
    let (id, name, residues, kind) = info;
    *id == document.id
        && *name == document.data.sequence.name
        && residues.len() == document.data.sequence.residues.len()
        && *kind == document.data.sequence.kind
        && revision == document.history.version
}

/// 90 % del monitor: casi maximizado, con un margen visible.
pub(super) fn startup_window_size(monitor: egui::Vec2) -> egui::Vec2 {
    egui::vec2((monitor.x * 0.90).max(900.0), (monitor.y * 0.90).max(600.0))
}

impl Salas {
    /// Los demás documentos nucleotídicos (candidatos a cDNA), sin copiar residuos.
    fn other_nucleotide_docs(&self) -> impl Iterator<Item = &Document> {
        self.tabs
            .iter()
            .enumerate()
            .filter_map(move |(i, tab)| match tab {
                Tab::Sequence(d)
                    if i != self.active
                        && d.data.sequence.kind != crate::model::SeqKind::Protein =>
                {
                    Some(&**d)
                }
                _ => None,
            })
    }

    pub(super) fn menu_state(&self) -> MenuState<'_> {
        let document = match self.tabs.get(self.active) {
            Some(Tab::Sequence(document)) => Some(document),
            _ => None,
        };

        MenuState {
            has_doc: document.is_some(),

            can_undo: document.is_some_and(|document| document.history.can_undo()),

            can_redo: document.is_some_and(|document| document.history.can_redo()),

            has_selection: document.is_some_and(|document| {
                document
                    .view
                    .selection(document.data.sequence.len())
                    .is_some()
            }),

            tab: document.map(|document| document.view.tab),

            tabs: &self.tab_titles,

            active: self.active,
            has_session_path: document.is_some_and(|doc| doc.storage.save_path.is_some()),
            sequence_docs: self
                .tabs
                .iter()
                .filter(|tab| matches!(tab, Tab::Sequence(_)))
                .count(),
            read_tabs: self
                .tabs
                .iter()
                .filter(|tab| matches!(tab, Tab::SequencingResults(_)))
                .count(),
            other_nucleotide_docs: self.other_nucleotide_docs().count(),
            pcr_panel_open: document.is_some_and(|doc| doc.view.pcr_panel_open),
            gel_panel_open: document.is_some_and(|doc| doc.view.gel_panel_open),
            info_panel_open: document.is_some_and(|doc| doc.view.info_panel_open),
            common_features_open: document.is_some_and(|doc| doc.view.feature_ui.common.panel_open),
            project_panel_open: self.project_panel_open,
            circular: document
                .is_some_and(|doc| doc.data.sequence.topology == crate::model::Topology::Circular),
            nucleotide: document
                .is_some_and(|doc| doc.data.sequence.kind != crate::model::SeqKind::Protein),
            has_origin_target: document.is_some_and(|doc| doc.origin_target().is_some()),
        }
    }

    /// Carriles de los demás documentos para el gel de la pestaña `index`.
    /// Solo se calculan con el gel a la vista y solo para los elegidos.
    fn gel_sources(&self, index: usize) -> Vec<crate::analysis::gel::GelSource> {
        let Some(Tab::Sequence(active)) = self.tabs.get(index) else {
            return Vec::new();
        };
        if !active.view.gel_panel_open && active.view.tab != crate::ui::doc_tabs::DocTab::Digest {
            return Vec::new();
        }
        self.tabs
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != index)
            .filter_map(|(_, tab)| match tab {
                Tab::Sequence(doc) if doc.data.sequence.kind != crate::model::SeqKind::Protein => {
                    let uid = doc.data.uid.clone()?;
                    let (selected, sites): (Vec<usize>, Vec<_>) =
                        // con un análisis pendiente el digest está desfasado: carril sin digerir
                        if active.view.gel_documents.contains(&uid) && doc.pending.is_none() {
                            (
                                doc.view.selected.clone(),
                                doc.derived
                                    .digest
                                    .cuts(doc.data.sequence.methylation)
                                    .cloned()
                                    .collect(),
                            )
                        } else {
                            (Vec::new(), Vec::new())
                        };
                    Some(crate::analysis::gel::GelSource {
                        uid,
                        name: doc.data.sequence.name.clone(),
                        lane: crate::analysis::gel::external_lane(
                            &doc.data.sequence,
                            &selected,
                            &sites,
                        ),
                    })
                }
                _ => None,
            })
            .collect()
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
                Tab::ReadComparison(state) => {
                    6u8.hash(&mut hasher);
                    state.reference_name.hash(&mut hasher);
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

        let documents: Vec<&Document> = self
            .tabs
            .iter()
            .filter_map(|tab| match tab {
                Tab::Sequence(document) => Some(document.as_ref()),
                _ => None,
            })
            .collect();

        let same_structure = self.sequence_doc_infos.len() == documents.len()
            && self.sequence_doc_revisions.len() == documents.len()
            && self
                .sequence_doc_infos
                .iter()
                .zip(&documents)
                .all(|((cached, ..), document)| *cached == document.id);

        if !same_structure {
            let mut infos = Vec::with_capacity(documents.len());
            let mut revisions = Vec::with_capacity(documents.len());

            for document in documents {
                infos.push(doc_info(document));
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

        for (position, (document, revision)) in documents
            .iter()
            .zip(&self.sequence_doc_revisions)
            .enumerate()
        {
            if !info_matches(&self.sequence_doc_infos[position], *revision, document) {
                updates.push((position, doc_info(document), document.history.version));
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
                    (RECENT_FILES, &mut self.recent_files),
                    (RECENT_PROJECTS, &mut self.recent_projects),
                    (RECENT_SESSIONS, &mut self.recent_sessions),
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

        for tab in &self.tabs {
            if let Tab::Sequence(document) = tab {
                document.id.hash(&mut hasher);
            }
        }

        hasher.finish()
    }

    pub(super) fn sequence_doc_infos_are_current(&self) -> bool {
        if self.sequence_doc_infos.len() != self.sequence_doc_revisions.len() {
            return false;
        }

        let mut documents = self.tabs.iter().filter_map(|tab| {
            if let Tab::Sequence(document) = tab {
                Some(document)
            } else {
                None
            }
        });

        for (info, revision) in self
            .sequence_doc_infos
            .iter()
            .zip(&self.sequence_doc_revisions)
        {
            let Some(document) = documents.next() else {
                return false;
            };

            if !info_matches(info, *revision, document) {
                return false;
            }
        }

        documents.next().is_none()
    }
}

impl eframe::App for Salas {
    fn clear_color(&self, visuals: &egui::Visuals) -> [f32; 4] {
        // Ventana redondeada: las esquinas fuera del radio deben quedar transparentes.
        // shortcut: sin compositor en Linux esas esquinas salen negras, añadir detección si molesta.
        if self.rounded_window {
            return [0.0; 4];
        }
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

        let window_frame = WindowFrame::begin(ui, self.rounded_window);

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
            .unwrap_or_else(|| "Salas".to_owned());
        let window_title = if matches!(self.tabs.get(self.active), Some(Tab::Home)) {
            "Salas".to_owned()
        } else {
            format!("{active_title} — Salas")
        };

        if self.window_title != window_title {
            ui.ctx()
                .send_viewport_cmd(egui::ViewportCommand::Title(window_title.clone()));
            self.window_title = window_title.clone();
        }

        // El estado solo toma prestados los títulos cacheados; el bloque
        // termina el préstamo antes de mutar el resto de la aplicación.
        let shortcut_action = {
            let menu_state = self.menu_state();
            titlebar::show(
                ui,
                &window_title,
                &menu_state,
                &mut action,
                window_frame.radius(),
            );
            toolbar::show(ui, &menu_state, &mut action);
            let typing = ui.ctx().egui_wants_keyboard_input();
            commands::shortcut_action(ui.ctx(), &menu_state, typing)
        };

        let os_close = ui.input(|input| input.viewport().close_requested());

        if os_close && !self.allow_close {
            if self.has_unsaved() {
                ui.ctx()
                    .send_viewport_cmd(egui::ViewportCommand::CancelClose);
                self.quit_pending = true;
            } else {
                // El cierre del sistema no pasa por `quit()`.
                self.remove_stale_recovery();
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
            .default_size(207.0)
            .min_size(160.0)
            .max_size(360.0)
            .frame(egui::Frame::side_top_panel(ui.style()).fill(egui::Color32::TRANSPARENT))
            .show_collapsible(ui, &mut panel_open, |ui| {
                // egui toma como ancho del panel el de su contenido: se pinta
                // en un hijo y se reserva solo el hueco, para que el ancho lo
                // fije el asa y nada lo ensanche ni lo encoja.
                let rect = ui.available_rect_before_wrap();
                let mut content = ui.new_child(egui::UiBuilder::new().max_rect(rect));
                home::project_panel(&mut content, self, &mut action);
                ui.expand_to_include_rect(rect);
            });

        if panel_open != requested_open {
            self.project_panel_open = panel_open;
            self.project_panel_manual_override = true;
        }

        tabs::show(ui, self, &mut action);

        let mut new_document: Option<seqview::NewDocument> = None;
        let mut open_sequence: Option<sequencing_results_page::OpenSequenceRequest> = None;
        let mut goto_reference: Option<(DocId, usize)> = None;
        let mut open_consensus: Option<crate::model::Sequence> = None;
        let mut open_contig: Option<crate::model::Sequence> = None;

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
                        ui.horizontal_wrapped(|ui| {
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

            // El `match` no retiene préstamos: cada rama toma `self` por su cuenta.
            match self.tabs.get(index) {
                None => {}
                Some(Tab::Home) => home::content(ui, self, &mut action),
                Some(Tab::NewSequence) => newseq::show(ui, &mut action),
                Some(Tab::Sequence(_)) => {
                    // Now mutably borrow the specific document
                    let mut feature_request = None;
                    let mut history_open = None;
                    let nodes = self.history_nodes(index);
                    let gel_sources = self.gel_sources(index);
                    if let Some(Tab::Sequence(document)) = self.tabs.get_mut(index) {
                        if let Some(nodes) = nodes {
                            document.view.history = nodes;
                        }
                        new_document = seqview::show(ui, document, &gel_sources);
                        feature_request = document.view.feature_ui.take_request();
                        history_open = document.view.history_action.take();
                    }
                    match history_open {
                        Some(crate::ui::history_page::HistoryAction::Open(uid)) => {
                            self.open_history_node(&uid);
                        }
                        Some(crate::ui::history_page::HistoryAction::Trim(depth)) => {
                            self.trim_history(depth);
                        }
                        None => {}
                    }
                    if let Some(request) = feature_request {
                        self.handle_feature_request(request);
                    }

                    if new_document.is_none() {
                        self.start_pending_common_scan(index);
                        self.start_pending_fold(index);
                        self.start_pending_feature_alignments(index);
                    }
                }
                Some(Tab::AlignmentResults(_)) => {
                    let mut output = alignment_results_page::AlignmentOutput::default();

                    if let Some(Tab::AlignmentResults(state)) = self.tabs.get_mut(index) {
                        output = alignment_results_page::show(ui, state);
                    }

                    // Después de dibujar, para no chocar con el préstamo del estado.
                    if let Some(alignment) = output.save_feature {
                        self.save_alignment_feature(index, &alignment);
                    }

                    if output.close {
                        self.close_tab(index);
                    }
                }
                Some(Tab::MsaResults(_)) => {
                    let mut close_tab = false;
                    if let Some(Tab::MsaResults(state)) = self.tabs.get_mut(index) {
                        close_tab = msa_results_page::show(ui, state);
                    }

                    if close_tab {
                        self.close_tab(index);
                    }
                }
                Some(Tab::ReadComparison(_)) => {
                    // Construcción: el documento de nucleótidos más cercano a la izquierda.
                    let (before, rest) = self.tabs.split_at_mut(index);
                    let construct = before.iter().rev().find_map(|tab| match tab {
                        Tab::Sequence(d) if d.data.sequence.kind == SeqKind::Dna => {
                            Some(read_comparison_page::Construct {
                                name: &d.data.sequence.name,
                                residues: &d.data.sequence.residues,
                                circular: d.data.sequence.topology
                                    == crate::model::Topology::Circular,
                            })
                        }
                        _ => None,
                    });
                    let Tab::ReadComparison(state) = &mut rest[0] else {
                        unreachable!()
                    };
                    let close_tab = read_comparison_page::show(ui, state, construct.as_ref());
                    goto_reference = state.take_goto();
                    if close_tab {
                        self.close_tab(index);
                    }
                }
                Some(Tab::SequencingResults(_)) => {
                    let mut close_tab = false;
                    let can_compare = self.sequence_doc_infos.iter().any(|d| d.3 == SeqKind::Dna);
                    if let Some(Tab::SequencingResults(state)) = self.tabs.get_mut(index) {
                        close_tab = sequencing_results_page::show(ui, state, can_compare);
                        open_sequence = state.take_open_request();
                        goto_reference = state.take_goto();
                        open_consensus = state.take_consensus_document();
                        open_contig = state.take_contig_document();
                        if state.take_compare_request() {
                            self.read_compare_dialog.open_for(index);
                        }
                    }

                    if close_tab {
                        self.close_tab(index);
                    }
                }
            }
        });

        if let Some(request) = open_sequence {
            self.open_sequence_in_viewer(request);
        }
        if let Some(sequence) = open_consensus {
            self.open_consensus_document(sequence);
        }
        if let Some(sequence) = open_contig {
            self.open_contig_document(sequence);
        }
        if let Some((doc, position)) = goto_reference {
            self.select_reference_base(doc, position);
        }

        // Antes de abrir documentos nuevos, que cambian la pestaña activa.
        let document_message = match self.tabs.get_mut(self.active) {
            Some(Tab::Sequence(doc)) => doc.derived.pending_message.take(),
            _ => None,
        };
        // `remove_temp` exige `Default`, por eso el valor va dentro de `Option`.
        let gel_message = ui.ctx().data_mut(|data| {
            data.remove_temp::<Option<Result<String, String>>>(crate::ui::png_export::png_save_id())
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

        if let Some(seqview::NewDocument {
            mut document,
            notice,
            as_copy,
        }) = new_document
        {
            if as_copy {
                document.data.sequence.name =
                    self.unique_document_name(&document.data.sequence.name);
            }

            self.adopt_product(document, Some(notice));
            ui.ctx().request_repaint();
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
            HomeAction::Command(Command::OpenFolder) => {
                if let Some(path) = rfd::FileDialog::new().pick_folder() {
                    self.open_project(path);
                }
            }

            HomeAction::Command(Command::OpenFile) => {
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
                save_list(RECENT_SESSIONS, &self.recent_sessions);
            }

            HomeAction::RefreshProjectFiles => {
                if let Some(folder) = self.project_folder.clone() {
                    self.load_project_files(&folder);
                }
            }

            HomeAction::LoadFolder(path) => {
                let mut files = match read_project_files(&path) {
                    Ok(files) => files,
                    Err(error) => {
                        self.error = Some(error);
                        Vec::new()
                    }
                };
                files.truncate(home::MAX_DIR_ENTRIES);
                self.project_tree.insert(path, files);
            }

            HomeAction::Command(Command::NewSequence) => {
                self.open_new_tab();
            }

            HomeAction::Command(Command::OpenAssembly) => {
                self.assembly.open();
            }

            HomeAction::Command(Command::OpenRestrictionCloning) => {
                self.cloning.open();
            }

            HomeAction::Command(Command::OpenGoldenGate) => {
                self.golden_gate.open();
            }

            HomeAction::Command(Command::OpenRecombination) => {
                self.recombination.open();
            }

            HomeAction::Command(Command::OpenAlignmentDialog) => {
                self.alignment_dialog.open();
            }

            HomeAction::Command(Command::OpenAlignmentFile) => {
                self.open_alignment_file();
            }

            HomeAction::Command(Command::AnnealOligos) => {
                self.anneal_dialog.open();
            }

            HomeAction::Command(Command::OpenSequencingDialog) => {
                self.sequencing_dialog.open();
            }

            HomeAction::Command(Command::OpenContigAssembly) => {
                let first = self.sequencing_tabs().first().map(|s| s.0);
                self.contig_dialog.open_for(first);
            }

            HomeAction::CreateSequence(kind) => {
                self.create_sequence(kind);
            }

            HomeAction::SelectTab(index) => {
                if index < self.tabs.len() {
                    self.active = index;
                }
            }

            HomeAction::AddToCollection(name) => self.set_active_collection(&name, true),

            HomeAction::RemoveFromCollection(name) => self.set_active_collection(&name, false),

            HomeAction::CloseTab(index) => {
                self.request_close(index);
            }

            HomeAction::None => {}

            HomeAction::Command(Command::CloseTab) => {
                self.request_close(self.active);
            }

            HomeAction::OpenHelp(page) => {
                self.help_window = Some(page);
            }

            HomeAction::Command(Command::OpenSettings) => {
                self.settings_window = Some(SettingsDraft::new(settings::current()));
            }

            HomeAction::Command(Command::Export) => {
                self.export_active();
            }

            HomeAction::Command(Command::SaveAll) => {
                self.save_all();
            }

            HomeAction::Command(Command::Undo) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.undo();
                }
            }

            HomeAction::Command(Command::Redo) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.redo();
                }
            }

            HomeAction::Command(Command::Copy) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get(self.active) {
                    document.copy_selection(&ctx);
                }
            }

            HomeAction::Command(Command::Cut) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.cut_selection(&ctx);
                }
            }

            HomeAction::Command(Command::Paste) => {
                ctx.send_viewport_cmd(egui::ViewportCommand::RequestPaste);
            }

            HomeAction::Paste(text) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.paste_text(&text);
                }
            }

            HomeAction::Command(Command::SelectAll) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.select_all();
                }
            }

            HomeAction::Command(Command::Find) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.open_search();
                }
            }

            HomeAction::Command(
                command @ (Command::ShowMap
                | Command::ShowSequence
                | Command::ShowFeatures
                | Command::ShowEnzymes
                | Command::ShowPrimers
                | Command::ShowStructure),
            ) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active)
                    && let Some(tab) = command.doc_tab()
                {
                    document.view.tab = tab;
                }
            }

            HomeAction::Command(Command::ResetZoom) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.view.zoom = 1.0;
                }
            }

            HomeAction::Command(Command::OpenSession) => {
                if let Some(path) = rfd::FileDialog::new()
                    .add_filter(
                        tr!("Salas session", "Sesión de Salas"),
                        &[crate::session::SESSION_EXTENSION],
                    )
                    .pick_file()
                {
                    self.open_session(path);
                }
            }

            HomeAction::Command(Command::SaveSession) => {
                self.save_native_active(false);
            }

            HomeAction::Command(Command::SaveSessionAs) => {
                self.save_native_active(true);
            }

            HomeAction::Command(Command::Quit) => {
                if self.has_unsaved() {
                    self.quit_pending = true;
                } else {
                    self.quit(&ctx);
                }
            }

            HomeAction::Command(Command::DuplicateDocument) => {
                self.duplicate_active_document();
            }

            HomeAction::Command(Command::CreateVersionedCopy) => {
                self.create_versioned_copy();
            }

            HomeAction::Command(Command::GenerateReport) => {
                self.generate_report();
            }

            HomeAction::Command(Command::Print) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get(self.active) {
                    let on_sequence = document.view.tab == crate::ui::doc_tabs::DocTab::Sequence;
                    let print = if on_sequence {
                        crate::ui::map_export::print_sequence_to_temp
                    } else {
                        crate::ui::map_export::print_map_to_temp
                    };
                    let result = print(
                        &document.data.sequence.name,
                        &document.view,
                        &document.derived,
                    )
                    .and_then(|path| {
                        open::that(&path).map(|()| path).map_err(|e| {
                            trf!(
                                "Could not open the PDF: {e}",
                                "No se pudo abrir el PDF: {e}"
                            )
                        })
                    });
                    match result {
                        Ok(path) => {
                            self.error = None;
                            // shortcut: la vista Secuencia sale en una sola página alta; paginar si hace falta.
                            self.notice = Some(if on_sequence {
                                trf!(
                                    "Sequence sent to the PDF viewer as a single tall page ({}).",
                                    "Secuencia enviada al visor de PDF en una sola página alta ({}).",
                                    path.display()
                                )
                            } else {
                                trf!(
                                    "Map sent to the PDF viewer ({}).",
                                    "Mapa enviado al visor de PDF ({}).",
                                    path.display()
                                )
                            });
                        }
                        Err(error) => self.error = Some(error),
                    }
                }
            }

            HomeAction::Command(Command::SaveVersionedCopy) => {
                self.save_versioned_session();
            }

            HomeAction::Command(Command::OpenSelection) => {
                self.create_selection_document();
            }

            HomeAction::Command(Command::CreateFeature) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    let n = document.data.sequence.len();
                    if let Some(span) = document.view.selection(n) {
                        document.view.feature_ui.start_create(span.ranges(n));
                    }
                }
            }

            HomeAction::Command(Command::SetOrigin) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active)
                    && let Some(k) = document.origin_target()
                {
                    document.set_origin(k);
                }
            }

            HomeAction::Command(Command::ReverseComplementDocument) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.reverse_complement_document();
                }
            }

            HomeAction::Command(Command::MakeProteinDocument) => {
                self.create_protein_document(false);
            }

            HomeAction::Command(Command::MakeProteinDocumentReverse) => {
                self.create_protein_document(true);
            }

            HomeAction::Command(Command::CheckReadingFrames) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get(self.active) {
                    self.fusion_dialog.open_for(&document.data.sequence);
                }
            }

            HomeAction::Command(Command::OpenCrispr) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get(self.active) {
                    let n = document.data.sequence.len();
                    self.crispr_dialog
                        .open_for(&document.data.sequence, document.view.selection(n));
                }
            }

            HomeAction::Command(Command::AlignCdna) => {
                let others = self
                    .other_nucleotide_docs()
                    .map(|d| {
                        (
                            d.data.sequence.name.clone(),
                            d.data.sequence.residues.clone(),
                        )
                    })
                    .collect();
                if let Some(Tab::Sequence(document)) = self.tabs.get(self.active) {
                    self.splice_dialog
                        .open_for(&document.data.sequence.residues, others);
                }
            }

            HomeAction::Command(Command::OpenMutagenesis) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    let state = MutagenesisState::open_for(document);
                    if let Err(error) = &state {
                        self.error = Some(error.clone());
                    }
                    document.view.mutagenesis = state.ok();
                }
            }

            HomeAction::Command(
                command @ (Command::OpenReverseTranslate | Command::OpenCodonTools),
            ) => {
                let kind = if command == Command::OpenReverseTranslate {
                    CodonToolsKind::ReverseTranslate
                } else {
                    CodonToolsKind::ModifyCodons
                };
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    let state = CodonToolsState::open_for(kind, document);
                    if let Err(error) = &state {
                        self.error = Some(error.clone());
                    }
                    document.view.codon_tools = state.ok();
                }
            }

            HomeAction::Command(Command::TogglePcrPanel) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.view.pcr_panel_open = !document.view.pcr_panel_open;
                    if document.view.pcr_panel_open {
                        document.show_on_map();
                    }
                }
            }

            HomeAction::Command(Command::ToggleGelPanel) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.view.gel_panel_open = !document.view.gel_panel_open;
                    if document.view.gel_panel_open {
                        document.show_on_map();
                    }
                }
            }

            HomeAction::Command(Command::ToggleInfoPanel) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.view.info_panel_open = !document.view.info_panel_open;
                    if document.view.info_panel_open {
                        document.show_on_map();
                    }
                }
            }

            HomeAction::Command(Command::ToggleProjectPanel) => {
                self.project_panel_open = !self.project_panel_open;
                self.project_panel_manual_override = true;
            }

            HomeAction::Command(Command::ToggleCommonFeatures) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    let open = !document.view.feature_ui.common.panel_open;
                    document.view.feature_ui.common.panel_open = open;
                    if open {
                        document.show_on_map();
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

            HomeAction::Command(Command::ScanCommonFeatures) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.show_on_map();
                    document.view.feature_ui.common.panel_open = true;
                    document
                        .view
                        .feature_ui
                        .common
                        .request_scan(crate::ui::common_features::ScanScope::Document);
                }
                self.start_pending_common_scan(self.active);
            }

            HomeAction::Command(Command::OpenFeatureLibrary) => {
                if let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) {
                    document.show_on_map();
                    document.view.feature_ui.common.browser_open = true;
                }
            }
        }

        // Después de la acción: un diálogo se dibuja en el mismo frame que lo
        // abre y el teclado queda bloqueado desde el siguiente.
        // Antes que los avisos de cierre: deben quedar por encima.
        self.settings_dialog(&ctx);
        crate::ui::help_window::show(&ctx, &mut self.help_window);
        self.export_warning_dialog(&ctx);
        self.pending_open_session_dialog(&ctx);
        self.recovery_dialog(&ctx);
        self.unsaved_dialog(&ctx);
        self.quit_dialog(&ctx);
        self.assembly_dialog(&ctx);
        self.cloning_dialog(&ctx);
        self.golden_gate_dialog(&ctx);
        self.recombination_dialog(&ctx);
        self.alignment_dialog(&ctx);
        self.anneal_dialog(&ctx);
        crate::ui::fusion_dialog::show(&ctx, &mut self.fusion_dialog);
        if let Some(features) = crate::ui::crispr_dialog::show(&ctx, &mut self.crispr_dialog)
            && let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active)
        {
            let added = document.add_annotations(features);
            self.notice = Some(trn!(
                added,
                "{} CRISPR guide annotated.",
                "{} CRISPR guides annotated.",
                "{} guía CRISPR anotada.",
                "{} guías CRISPR anotadas.",
                added
            ));
        }
        if let Some(features) = crate::ui::splice_dialog::show(&ctx, &mut self.splice_dialog)
            && let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active)
        {
            let added = document.add_annotations(features);
            self.notice = Some(trn!(
                added,
                "{} exon annotated.",
                "{} exons annotated.",
                "{} exón anotado.",
                "{} exones anotados.",
                added
            ));
        }
        self.sequencing_dialog(&ctx);
        self.read_compare_dialog(&ctx);
        self.contig_dialog(&ctx);
        self.background_job_ui(&ctx);

        let any_unsaved = self.refresh_tab_titles(&ctx);
        self.autosave_if_needed(&ctx, any_unsaved);

        window_frame.finish(ui);
        crate::ui::window_resize::show(&ctx);
    }
}
