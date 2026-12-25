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

impl Salas {
    /// Colecciones con algún documento abierto, sin repetir y ordenadas.
    pub(crate) fn collection_names(&self) -> Vec<String> {
        let mut names: Vec<String> = self
            .tabs
            .iter()
            .filter_map(|tab| match tab {
                Tab::Sequence(document) => Some(document.view.collections.iter().cloned()),
                _ => None,
            })
            .flatten()
            .collect();
        names.sort();
        names.dedup();
        names
    }

    /// Pestañas y nombres de los documentos abiertos de una colección.
    pub(crate) fn collection_members(&self, name: &str) -> Vec<(usize, String)> {
        self.tabs
            .iter()
            .enumerate()
            .filter_map(|(index, tab)| match tab {
                Tab::Sequence(document) if document.view.collections.iter().any(|c| c == name) => {
                    Some((index, document.data.sequence.name.clone()))
                }
                _ => None,
            })
            .collect()
    }

    /// El filtro (sin distinguir mayúsculas) coincide con el nombre del
    /// documento o con el de alguna de sus features; vacío admite todo.
    pub(crate) fn collection_member_matches(&self, index: usize, filter: &str) -> bool {
        let filter = filter.trim().to_lowercase();
        let Some(Tab::Sequence(document)) = self.tabs.get(index) else {
            return false;
        };
        filter.is_empty()
            || document.data.sequence.name.to_lowercase().contains(&filter)
            || document
                .data
                .sequence
                .features
                .iter()
                .any(|feature| feature.name.to_lowercase().contains(&filter))
    }

    /// Añade o quita el documento activo de una colección.
    pub(crate) fn set_active_collection(&mut self, name: &str, member: bool) {
        let Some(Tab::Sequence(document)) = self.tabs.get_mut(self.active) else {
            return;
        };
        let mut names = std::mem::take(&mut document.view.collections);
        names.retain(|existing| existing != name.trim());
        if member {
            names.push(name.to_owned());
        }
        document.view.collections = seqview::clean_collections(&names);
    }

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

    /// Traduce la selección (o toda la secuencia) en el marco 1 a un documento de proteína nuevo.
    pub(super) fn create_protein_document(&mut self, reverse: bool) {
        let Some(Tab::Sequence(document)) = self.tabs.get(self.active) else {
            return;
        };
        let sequence = &document.data.sequence;
        if sequence.kind == crate::model::SeqKind::Protein {
            return;
        }
        let bases = match document.view.selection(sequence.len()) {
            Some(span) => sequence.span_residues(span).unwrap_or_default(),
            None => sequence.residues.clone(),
        };
        let bases = if reverse {
            crate::analysis::iupac::reverse_complement(
                &bases,
                sequence.kind == crate::model::SeqKind::Rna,
            )
        } else {
            bases
        };
        let code = &crate::analysis::genetic_code::CODES[document.view.code_idx];
        let protein = crate::analysis::translate::translate_bases(&bases, code, 0);
        let protein = protein.strip_suffix('*').unwrap_or(&protein).to_owned();
        if protein.is_empty() {
            self.error = Some(
                tr!(
                    "Nothing to translate: select at least 3 bases.",
                    "Nada que traducir: selecciona al menos 3 bases."
                )
                .to_owned(),
            );
            return;
        }
        let name = self.available_document_name(&if reverse {
            trf!(
                "{} (protein, reverse)",
                "{} (proteína, inversa)",
                document.data.sequence.name
            )
        } else {
            trf!("{} (protein)", "{} (proteína)", document.data.sequence.name)
        });
        let mut translated = crate::model::Sequence::new_empty(crate::model::SeqKind::Protein);
        translated.name = name;
        translated.residues = protein;
        self.tabs.push(Tab::sequence(Document::new(translated)));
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

    /// Pide un archivo de alineamiento y lo abre en el visor de MSA.
    pub(super) fn open_alignment_file(&mut self) {
        let Some(path) = rfd::FileDialog::new()
            .set_title(tr!("Open alignment file", "Abrir archivo de alineamiento"))
            .add_filter(
                tr!("Alignments", "Alineamientos"),
                &["aln", "fasta", "fa", "fas", "clustal", "phy", "phylip"],
            )
            .pick_file()
        else {
            return;
        };
        self.open_alignment_path(&path);
    }

    pub(super) fn open_alignment_path(&mut self, path: &Path) {
        let result = std::fs::read_to_string(path)
            .map_err(|e| e.to_string())
            .and_then(|text| crate::formats::alignment::parse(&text).map_err(|e| e.to_string()))
            .and_then(|rows| {
                let residues: String = rows.iter().map(|r| r.1.as_str()).collect();
                let kind = crate::formats::fasta::guess_kind(&residues.to_ascii_uppercase());
                let rows = rows
                    .into_iter()
                    .map(|(name, sequence)| crate::analysis::msa::MsaRow { name, sequence })
                    .collect();
                crate::analysis::msa::from_aligned(rows, kind).map_err(|e| e.to_string())
            });
        match result {
            Ok(result) => self.open_tab(
                Tab::MsaResults(Box::new(MsaResultsState::new(result))),
                Some(trf!(
                    "Alignment “{}” opened in a new tab.",
                    "Alineamiento «{}» abierto en una pestaña nueva.",
                    path.display()
                )),
            ),
            Err(error) => {
                self.notice = None;
                self.error = Some(trf!(
                    "Could not open the alignment “{}”: {error}.",
                    "No se pudo abrir el alineamiento «{}»: {error}.",
                    path.display()
                ));
            }
        }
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
            .add_filter(
                tr!("Salas session", "Sesión de Salas"),
                &[session::SESSION_EXTENSION],
            )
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
        match crate::ui::seqview::save_documents(
            &destination,
            &references,
            self.active_session_index(),
            &self.ancestor_closure_of(&references),
        ) {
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
        remember(&mut self.recent_projects, &path, RECENT_PROJECTS);

        self.project_folder = Some(path.clone());

        self.load_project_files(&path);
    }

    pub(super) fn load_project_files(&mut self, folder: &Path) {
        // Las subcarpetas desplegadas se vuelven a leer solas en el siguiente cuadro.
        self.project_tree.clear();
        match read_project_files(folder) {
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

    /// Anota en el documento query la región cubierta por el alineamiento.
    pub(super) fn save_alignment_feature(
        &mut self,
        results_index: usize,
        alignment: &crate::analysis::alignment::Alignment,
    ) {
        let Some(Tab::AlignmentResults(state)) = self.tabs.get(results_index) else {
            return;
        };
        let Some(query_doc) = state.query_doc else {
            return;
        };
        let query_offset = state.query_offset;
        let query_name = state.query_doc_name.clone();
        let target_name = state.target_name.clone();

        // El documento puede haberse cerrado durante el trabajo o cambiado de nombre.
        if let Some(Tab::Sequence(doc)) = self
            .document_index(query_doc)
            .and_then(|i| self.tabs.get_mut(i))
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
                    name: trf!("Alignment: {}", "Alineamiento: {}", target_name),
                    kind: "alignment".to_owned(),
                    strand: crate::model::Strand::Forward,
                    ranges: crate::model::single_range(start..end),
                    qualifiers: vec![
                        ("target".to_owned(), target_name.clone()),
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

        if let Tab::Sequence(document) = &self.tabs[index] {
            let closed = document.id;
            for tab in &mut self.tabs {
                if let Tab::AlignmentResults(state) = tab
                    && state.query_doc == Some(closed)
                {
                    state.query_doc = None;
                }
            }
        }

        if let Tab::Sequence(document) = self.tabs.remove(index) {
            self.keep_if_ancestor(document.data);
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
    pub(super) fn export_active(&mut self) -> ExportOutcome {
        let target = {
            let Some(Tab::Sequence(document)) = self.tabs.get(self.active) else {
                return ExportOutcome::Cancelled;
            };

            document
                .storage
                .export_path
                .clone()
                .or_else(|| self.export_dialog(document))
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

            let with_primers;
            let sequence = if !is_fasta(&path) {
                with_primers =
                    export::with_primer_features(&document.data.sequence, &document.data.primers);
                &with_primers
            } else {
                &document.data.sequence
            };

            export::write_path(sequence, &path).map(|()| {
                document.record_export(path.clone());
                document.id
            })
        };

        match result {
            Ok(exported) => {
                if let Some(queue) = &mut self.quit_exports {
                    queue.retain(|&id| id != exported);
                }
                self.error = None;

                self.notice = Some(if !is_fasta(&path) {
                    trf!(
                        "Sequence exported to {}. Primers are written as primer_bind features; PCR conditions and the working state are not saved.",
                        "Secuencia exportada a {}. Los primers se escriben como features primer_bind; no se guardan las condiciones de PCR ni el estado de trabajo.",
                        path.display(),
                    )
                } else {
                    trf!(
                        "Sequence exported to {}. This does not save primers, PCR conditions or the working state.",
                        "Secuencia exportada a {}. Esta operación no guarda primers, condiciones de PCR ni el estado de trabajo.",
                        path.display(),
                    )
                });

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
            if continue_export
                && matches!(self.perform_export(index, path), ExportOutcome::Exported)
            {
                self.continue_quit_export(ctx);
            } else {
                self.quit_exports = None;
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
        // Con el diálogo de secuenciación abierto, las lecturas van a su lista, no a una pestaña.
        if self.sequencing_dialog.open {
            let reads: Vec<PathBuf> = dropped
                .iter()
                .map(|file| file.path().to_path_buf())
                .filter(|path| {
                    formats::READ_EXTENSIONS.contains(&formats::lowercase_extension(path).as_str())
                })
                .collect();
            if !reads.is_empty() {
                self.sequencing_dialog.add_single_files(reads);
                return;
            }
        }
        let extension = formats::lowercase_extension(&path);
        match extension.as_str() {
            e if e == session::SESSION_EXTENSION => self.open_session(path),
            e if formats::openable_extensions().contains(&e) => self.open_sequence(path),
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
        let extension = formats::lowercase_extension(path);
        let format = if formats::FASTA_EXTENSIONS.contains(&extension.as_str()) {
            "FASTA"
        } else if formats::EMBL_EXTENSIONS.contains(&extension.as_str()) {
            "EMBL"
        } else if formats::GFF3_EXTENSIONS.contains(&extension.as_str()) {
            "GFF3"
        } else {
            "GenBank"
        };
        let mut lost = vec![
            if format == "FASTA" {
                tr!(
                    "primers, their colors and 5′ tails",
                    "primers, sus colores y colas 5′"
                )
            } else {
                tr!(
                    "primer colors, and primers without an exact site",
                    "los colores de los primers y los primers sin sitio exacto"
                )
            }
            .to_owned(),
            tr!("PCR conditions", "condiciones de PCR").to_owned(),
            tr!("working state", "estado de trabajo").to_owned(),
            tr!(
                "full document provenance",
                "procedencia completa del documento"
            )
            .to_owned(),
        ];
        match format {
            "EMBL" => {
                lost.push(tr!("comments and references", "comentarios y referencias").to_owned())
            }
            "GFF3" => {
                lost.push(
                    tr!(
                        "score and source columns (written as placeholders)",
                        "columnas score y source (se escriben vacías)"
                    )
                    .to_owned(),
                );
                lost.push(
                    tr!(
                        "insertion-site annotations",
                        "anotaciones de sitio de inserción"
                    )
                    .to_owned(),
                );
            }
            _ => {}
        }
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
            .set_file_name(format!("{}.gb", document.data.sequence.name,));
        for (name, extensions) in export::EXPORT_FILTERS {
            dialog = dialog.add_filter(*name, extensions);
        }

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

    /// Dos documentos con el mismo destino se pisarían al salir: sin ruta
    /// recordada, la exportación vuelve a preguntar dónde guardar.
    pub(super) fn forget_shared_export_path(&mut self, index: usize) {
        let Some(Tab::Sequence(document)) = self.tabs.get(index) else {
            return;
        };
        let Some(path) = document.storage.export_path.clone() else {
            return;
        };
        let users = self
            .tabs
            .iter()
            .filter(|tab| matches!(tab, Tab::Sequence(d) if d.storage.export_path.as_ref() == Some(&path)))
            .count();
        if users > 1
            && let Some(Tab::Sequence(document)) = self.tabs.get_mut(index)
        {
            document.storage.export_path = None;
        }
    }

    /// Exporta uno a uno los documentos en cola y después sale. Cancelar un
    /// diálogo o fallar una exportación vacía la cola y deja la app abierta.
    fn continue_quit_export(&mut self, ctx: &egui::Context) {
        while let Some(&id) = self.quit_exports.as_ref().and_then(|queue| queue.last()) {
            let Some(index) = self.document_index(id) else {
                if let Some(queue) = &mut self.quit_exports {
                    queue.pop();
                }
                continue;
            };
            self.active = index;
            // Un aviso anterior sin responder no debe pasar por el de este documento.
            self.pending_export = None;
            self.forget_shared_export_path(index);
            match self.export_active() {
                ExportOutcome::Exported => {}
                // El diálogo de aviso vuelve aquí cuando se responde.
                ExportOutcome::Cancelled if self.pending_export.is_some() => return,
                ExportOutcome::Cancelled | ExportOutcome::Failed => {
                    self.quit_exports = None;
                    return;
                }
            }
        }
        if self.quit_exports.take().is_some() {
            self.quit(ctx);
        }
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

        // Una decisión nueva anula la cola de exportación anterior.
        if choice.is_some() {
            self.quit_exports = None;
        }

        match choice {
            Some(Choice::Export) => {
                self.quit_pending = false;
                // Se consume desde el final: primero la pestaña más a la izquierda.
                self.quit_exports = Some(
                    self.tabs
                        .iter()
                        .rev()
                        .filter_map(|tab| match tab {
                            Tab::Sequence(document) if document.is_dirty() => Some(document.id),
                            _ => None,
                        })
                        .collect(),
                );
                self.continue_quit_export(ctx);
            }

            Some(Choice::SaveSession) => {
                match self.save_session_active(false) {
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

fn is_fasta(path: &Path) -> bool {
    formats::FASTA_EXTENSIONS.contains(&formats::lowercase_extension(path).as_str())
}
