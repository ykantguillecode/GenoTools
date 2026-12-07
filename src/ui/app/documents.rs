use super::*;

use crate::ui::layout;
use crate::ui::overlay;
use crate::ui::window_frame::WindowFrame;

pub(crate) fn export_sequences_label() -> &'static str {
    tr!("Export sequences…", "Exportar secuencias…")
}

pub(crate) fn continue_label() -> &'static str {
    tr!("Continue", "Continuar")
}

impl GenoTools {
    pub(super) fn unique_document_name(&self, base: &str) -> String {
        let candidate = |suffix: &str| format!("{base} ({suffix})");
        let mut name = candidate(tr!("copy", "copia"));
        let mut number = 2;
        while self.tabs.iter().any(
            |tab| matches!(tab, Tab::Sequence(document) if document.data.sequence.name == name),
        ) {
            name = candidate(&trf!("copy {number}", "copia {number}"));
            number += 1;
        }
        name
    }

    /// Conserva el nombre elegido y solo añade un sufijo si ya está en uso.
    pub(super) fn available_document_name(&self, base: &str) -> String {
        let taken = self.tabs.iter().any(
            |tab| matches!(tab, Tab::Sequence(document) if document.data.sequence.name == base),
        );

        if taken {
            self.unique_document_name(base)
        } else {
            base.to_owned()
        }
    }

    pub(super) fn duplicate_active_document(&mut self) {
        let Some(Tab::Sequence(document)) = self.tabs.get(self.active) else {
            return;
        };
        let name = self.unique_document_name(&document.data.sequence.name);
        let mut duplicate = document.duplicate();
        duplicate.data.sequence.name = name;
        self.tabs.push(Tab::sequence(duplicate));
        self.active = self.tabs.len() - 1;
    }

    pub(super) fn create_selection_document(&mut self) {
        let Some(Tab::Sequence(document)) = self.tabs.get(self.active) else {
            return;
        };
        let name = self.unique_document_name(&trf!(
            "{} (selection)",
            "{} (selección)",
            document.data.sequence.name
        ));
        let Some(selection) = document.selection_copy(name) else {
            return;
        };
        self.tabs.push(Tab::sequence(selection));
        self.active = self.tabs.len() - 1;
    }

    pub(super) fn create_versioned_copy(&mut self) {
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

    pub(super) fn unique_versioned_name(&self, base: &str) -> String {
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

    pub(super) fn generate_report(&mut self) {
        let Some(Tab::Sequence(document)) = self.tabs.get(self.active) else {
            return;
        };
        let default_name = format!("{}.md", document.data.sequence.name);
        let Some(path) = rfd::FileDialog::new()
            .set_title(tr!("Generate report", "Generar informe"))
            .set_file_name(default_name)
            .add_filter("Markdown", &["md", "markdown"])
            .save_file()
        else {
            return;
        };
        match report::write_path(&document.data, &path) {
            Ok(destination) => {
                self.error = None;
                self.notice = Some(trf!(
                    "Report generated at {}.",
                    "Informe generado en {}.",
                    destination.display()
                ));
            }
            Err(error) => {
                self.error = Some(trf!(
                    "Could not write the report “{}”: {error}.",
                    "No se pudo escribir el informe «{}»: {error}.",
                    path.display()
                ));
            }
        }
    }

    pub(super) fn save_versioned_session(&mut self) {
        let Some(source) = self.tabs.get(self.active).and_then(|tab| match tab {
            Tab::Sequence(document) => document.storage.save_path.clone(),
            _ => None,
        }) else {
            self.error = Some(
                tr!(
                    "The active session has no valid save path.",
                    "La sesión activa no tiene una ruta de guardado válida."
                )
                .to_owned(),
            );
            return;
        };
        let default_path = next_versioned_path(&source);
        let Some(selected) = rfd::FileDialog::new()
            .set_title(tr!("Save versioned copy", "Guardar copia versionada"))
            .set_file_name(
                default_path
                    .file_name()
                    .and_then(|value| value.to_str())
                    .unwrap_or("session-v2.grsx"),
            )
            .add_filter(tr!("GenoTools session", "Sesión de GenoTools"), &["grsx"])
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
                self.notice = Some(trf!(
                    "Versioned copy saved at {}.",
                    "Copia versionada guardada en {}.",
                    destination.display()
                ));
            }
            Err(error) => {
                self.error = Some(error.to_string());
            }
        }
    }
    pub(super) fn open_project(&mut self, path: PathBuf) {
        self.recent_projects.retain(|candidate| candidate != &path);

        self.recent_projects.insert(0, path.clone());

        self.recent_projects
            .truncate(settings::current().recent_limit);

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

    pub(super) fn open_new_tab(&mut self) {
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

    /// Convierte un editor de consenso en un documento sin guardar, en la
    /// misma posición, para que se pueda guardar y exportar.
    pub(super) fn editor_to_document(&mut self, index: usize) {
        if !matches!(self.tabs.get(index), Some(Tab::SequenceEditor(_))) {
            return;
        }
        if let Tab::SequenceEditor(state) = std::mem::replace(&mut self.tabs[index], Tab::Home) {
            let mut document = state.document;
            document.storage.saved_content = None;
            self.tabs[index] = Tab::Sequence(document);
        }
    }

    pub(super) fn convert_dirty_editors(&mut self) {
        for index in 0..self.tabs.len() {
            if self.tabs[index].is_dirty() {
                self.editor_to_document(index);
            }
        }
    }

    /// Anota en el documento query la región cubierta por el alineamiento.
    pub(super) fn save_alignment_feature(
        &mut self,
        results_index: usize,
        alignment: &crate::analysis::alignment::Alignment,
    ) {
        let Some(Tab::AlignmentResults(state)) = self.tabs.get(results_index) else {
            return;
        };
        let Some(tab_idx) = state.query_doc_tab else {
            return;
        };
        let query_offset = state.query_offset;
        let query_name = state.query_doc_name.clone();

        // El índice puede ser antiguo si se cerraron pestañas durante el trabajo.
        if let Some(Tab::Sequence(doc)) = self.tabs.get_mut(tab_idx)
            && doc.data.sequence.name == query_name
        {
            let len = doc.data.sequence.len();
            let start = alignment.query_start.saturating_add(query_offset).min(len);
            let end = alignment.query_end.saturating_add(query_offset).min(len);

            if start >= end {
                self.error = Some(
                    tr!(
                        "The alignment does not cover a valid region of the query document.",
                        "El alineamiento no cubre una región válida del documento query."
                    )
                    .to_owned(),
                );
            } else {
                let feature = crate::model::Feature {
                    name: trf!("Alignment: {}", "Alineamiento: {}", alignment.target),
                    kind: "alignment".to_owned(),
                    strand: crate::model::Strand::Forward,
                    ranges: crate::model::single_range(start..end),
                    qualifiers: vec![
                        ("target".to_owned(), alignment.target.clone()),
                        ("identity".to_owned(), format!("{:.1}%", alignment.identity)),
                        ("score".to_owned(), alignment.score.to_string()),
                    ],
                };
                self.notice = Some(if doc.add_annotation(feature) {
                    tr!(
                        "Feature added to the query document.",
                        "Feature añadida al documento query."
                    )
                    .to_owned()
                } else {
                    tr!(
                        "The feature was already annotated in the query document.",
                        "La feature ya estaba anotada en el documento query."
                    )
                    .to_owned()
                });
            }
        } else {
            self.error = Some(trf!(
                "Feature not added: the query document “{query_name}” is no longer in its tab.",
                "No se añadió la feature: el documento query «{query_name}» ya no está en su pestaña."
            ));
        }
    }

    pub(super) fn close_tab(&mut self, index: usize) {
        if index == 0 || index >= self.tabs.len() {
            return;
        }

        self.tabs.remove(index);

        for tab in &mut self.tabs {
            if let Tab::AlignmentResults(state) = tab {
                state.query_doc_tab = match state.query_doc_tab {
                    Some(query) if query == index => None,
                    Some(query) if query > index => Some(query - 1),
                    other => other,
                };
            }
        }

        if index < self.active || self.active >= self.tabs.len() {
            self.active = self.active.saturating_sub(1);
        }
    }

    pub(super) fn create_sequence(&mut self, kind: SeqKind) {
        let mut sequence = Sequence::new_empty(kind);
        if kind != SeqKind::Protein {
            sequence.topology = settings::current().new_topology;
        }
        let document = Document::new(sequence);

        if let Some(tab) = self.tabs.get_mut(self.active) {
            *tab = Tab::sequence(document);
        }
    }

    /// Operación disponible durante la migración:
    /// exporta únicamente la secuencia original.
    ///
    /// No marca el documento completo como guardado.
    pub(super) fn export_active(&mut self, choose_new_path: bool) -> ExportOutcome {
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
            self.pending_export = Some((self.active, path, warning));
            return ExportOutcome::Cancelled;
        }

        self.perform_export(self.active, path)
    }

    pub(super) fn perform_export(&mut self, index: usize, path: PathBuf) -> ExportOutcome {
        let result = {
            let Some(Tab::Sequence(document)) = self.tabs.get_mut(index) else {
                return ExportOutcome::Cancelled;
            };

            export::write_path(&document.data.sequence, &path).map(|()| {
                document.record_export(path.clone());
            })
        };

        match result {
            Ok(()) => {
                self.error = None;

                self.notice = Some(trf!(
                    "Sequence exported to {}. This does not save primers, PCR conditions or the working state.",
                    "Secuencia exportada a {}. Esta operación no guarda primers, condiciones de PCR ni el estado de trabajo.",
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

    pub(super) fn export_warning_dialog(&mut self, ctx: &egui::Context) {
        let Some((index, path, warning)) = self.pending_export.clone() else {
            return;
        };
        let response = WindowFrame::show_modal(
            ctx,
            egui::Id::NULL.with("export_warning"),
            tr!(
                "Information that will not be exported",
                "Información que no se exportará"
            ),
            overlay::dialog_width(ctx, 460.0),
            |ui| {
                let mut choice = None;
                ui.label(warning);

                ui.add_space(spacing::SP_MD);
                let (continue_clicked, _, secondary) = layout::dialog_action_bar(
                    ui,
                    continue_label(),
                    None,
                    &[tr!("Cancel", "Cancelar")],
                );

                if continue_clicked {
                    choice = Some(true);
                }
                if secondary.first().copied().unwrap_or(false) {
                    choice = Some(false);
                }

                choice
            },
        );

        let mut choice = response.inner;
        if choice.is_none() && response.close_requested {
            choice = Some(false);
        }

        if let Some(continue_export) = choice {
            self.pending_export = None;
            if continue_export {
                self.perform_export(index, path);
            }
        }
    }

    pub(super) fn handle_dropped_files(&mut self, ctx: &egui::Context) {
        let dropped = ctx.input(|input| input.raw.dropped_files.clone());
        let Some(file) = dropped.first() else {
            return;
        };
        let path = file.path().to_path_buf();
        if path.as_os_str().is_empty() {
            self.error = Some(
                tr!(
                    "The dropped file has no valid path.",
                    "El archivo arrastrado no tiene una ruta válida."
                )
                .to_owned(),
            );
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
                self.error = Some(trf!(
                    "Unsupported file type: {}.",
                    "Tipo de archivo no compatible: {}.",
                    home::file_name(&path)
                ));
            }
        }
        if dropped.len() > 1 {
            self.notice = Some(
                tr!(
                    "Only the first dropped file was opened.",
                    "Solo se abrió el primer archivo arrastrado."
                )
                .to_owned(),
            );
        }
    }

    pub(super) fn export_warning(tab: Option<&Tab>, path: &Path) -> Option<String> {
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
            tr!(
                "primers, their colors and 5′ tails",
                "primers, sus colores y colas 5′"
            )
            .to_owned(),
            tr!("PCR conditions", "condiciones de PCR").to_owned(),
            tr!("working state", "estado de trabajo").to_owned(),
            tr!(
                "full document provenance",
                "procedencia completa del documento"
            )
            .to_owned(),
        ];
        let preserved = if format == "FASTA" {
            lost.push(tr!("annotations", "anotaciones").to_owned());
            tr!("the sequence", "la secuencia")
        } else {
            tr!(
                "the sequence and compatible annotations",
                "la secuencia y las anotaciones compatibles"
            )
        };
        Some(trf!(
            "Exporting to {format} will keep {preserved}, but not {}.\n\nContinue?",
            "Exportar a {format} conservará {preserved}, pero no conservará {}.\n\n¿Continuar?",
            lost.join(", ")
        ))
    }

    pub(super) fn export_dialog(&self, document: &Document) -> Option<PathBuf> {
        let mut dialog = rfd::FileDialog::new()
            .set_title(tr!("Export sequence", "Exportar secuencia"))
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

    pub(super) fn has_unsaved(&self) -> bool {
        self.tabs.iter().any(Tab::is_dirty)
    }

    pub(super) fn quit(&mut self, ctx: &egui::Context) {
        self.remove_stale_recovery();
        self.allow_close = true;
        self.quit_pending = false;

        ctx.send_viewport_cmd(egui::ViewportCommand::Close);
    }

    pub(super) fn discard_and_quit(&mut self, ctx: &egui::Context) {
        self.remove_recovery_copy();
        self.quit(ctx);
    }

    pub(super) fn quit_dialog(&mut self, ctx: &egui::Context) {
        if !self.quit_pending {
            return;
        }

        let names: Vec<String> = self
            .tabs
            .iter()
            .filter_map(Tab::unsaved_document)
            .map(|document| document.data.sequence.name.clone())
            .collect();

        if names.is_empty() {
            self.quit(ctx);
            return;
        }

        let response = WindowFrame::show_modal(
            ctx,
            egui::Id::NULL.with("quit_modal"),
            tr!("Unsaved changes", "Cambios pendientes"),
            overlay::dialog_width(ctx, 460.0),
            |ui| {
                let mut choice = None;

                ui.label(tr!(
                    "These documents have unsaved changes:",
                    "Estos documentos contienen cambios sin guardar:"
                ));

                for name in &names {
                    ui.label(format!("• {name}",));
                }

                ui.add_space(spacing::SP_SM);

                ui.weak(
                    tr!("Save writes the whole session to a .grsx file, including annotations, primers and PCR conditions. Exporting the sequences does not keep all of that data.", "Guardar escribe la sesión completa en un archivo .grsx, incluyendo anotaciones, primers y condiciones de PCR. Exportar las secuencias no conserva todos esos datos."),
                );

                ui.add_space(spacing::SP_MD);

                let (save, discard, secondary) = layout::dialog_action_bar(
                    ui,
                    tr!("Save", "Guardar"),
                    Some(tr!("Discard and quit", "Descartar y salir")),
                    &[export_sequences_label(), tr!("Cancel", "Cancelar")],
                );

                if save {
                    choice = Some(Choice::SaveSession);
                }
                if discard {
                    choice = Some(Choice::Discard);
                }
                if secondary.first().copied().unwrap_or(false) {
                    choice = Some(Choice::Export);
                }
                if secondary.get(1).copied().unwrap_or(false) {
                    choice = Some(Choice::Cancel);
                }

                choice
            },
        );

        let mut choice = response.inner;
        if choice.is_none() && response.close_requested {
            choice = Some(Choice::Cancel);
        }

        match choice {
            Some(Choice::Export) => {
                self.convert_dirty_editors();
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

            Some(Choice::SaveSession) => {
                self.convert_dirty_editors();

                match self.try_save_native(false) {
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
                }
            }

            Some(Choice::Discard) => {
                self.discard_and_quit(ctx);
            }

            Some(Choice::Cancel) => {
                self.quit_pending = false;
            }

            // La recuperación solo se ofrece al arrancar.
            Some(Choice::Recover) | None => {}
        }
    }
}
