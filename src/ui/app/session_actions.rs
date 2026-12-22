use super::*;

use crate::ui::layout;
use crate::ui::overlay;
use crate::ui::sequencing_results_page::OpenSequenceRequest;
use crate::ui::window_frame::WindowFrame;

/// Cada cuánto se guarda la copia de recuperación.
pub(super) fn autosave_interval() -> Duration {
    Duration::from_secs(60 * u64::from(settings::current().autosave_minutes))
}

impl GenoTools {
    pub(super) fn open_sequence(&mut self, path: PathBuf) {
        if let Some(index) = self.tabs.iter().position(
            |tab| matches!(tab, Tab::Sequence(d) if d.storage.source.as_deref() == Some(&*path)),
        ) {
            self.active = index;
            return;
        }

        match formats::read_imported_path(&path) {
            Ok(imported) => {
                if imported.is_empty() {
                    self.error = Some(trf!(
                        "{}: the file contains no sequences.",
                        "{}: el archivo no contiene secuencias.",
                        home::file_name(&path),
                    ));
                    return;
                }

                self.error = None;
                self.notice = None;

                remember(&mut self.recent_files, &path, RECENT_FILES);

                let mut import_warnings = Vec::new();
                for imported in imported {
                    import_warnings.extend(imported.sequence.warnings.iter().cloned());
                    let document = Document::from_import(imported, path.clone());

                    self.tabs.push(Tab::sequence(document));
                }

                self.active = self.tabs.len() - 1;
                if !import_warnings.is_empty() {
                    self.notice = Some(trn!(
                        import_warnings.len(),
                        "Import finished with {} warning. You can review it in its document.",
                        "Import finished with {} warnings. You can review them in their documents.",
                        "Importación completada con {} advertencia. Puedes consultarla en el documento correspondiente.",
                        "Importación completada con {} advertencias. Puedes consultarlas en el documento correspondiente.",
                        import_warnings.len()
                    ));
                }
            }

            Err(error) => {
                self.error = Some(format!("{}: {error}", home::file_name(&path),));
            }
        }
    }

    /// Open a sequence produced by the sequencing results page in the normal
    /// sequence viewer, preserving the requested range name.
    pub(super) fn open_sequence_in_viewer(&mut self, request: OpenSequenceRequest) {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.name = self.available_document_name(&request.name);
        sequence.residues = request.sequence;

        self.tabs.push(Tab::sequence(Document::new(sequence)));
        self.active = self.tabs.len() - 1;
    }

    /// Opens a shotgun consensus as a new document; the reference is not touched.
    pub(super) fn open_consensus_document(&mut self, sequence: Sequence) {
        let n = sequence.residues.bytes().filter(|&b| b == b'N').count();
        let mut notice = tr!(
            "Consensus opened in a new tab.",
            "Consenso abierto en una pestaña nueva."
        )
        .to_owned();
        if n > 0 {
            notice.push(' ');
            notice.push_str(&trn!(
                n,
                "{n} base is N (low coverage).",
                "{n} bases are N (low coverage).",
                "{n} base es N (poca cobertura).",
                "{n} bases son N (poca cobertura).",
                n = n
            ));
        }
        self.adopt_product(Document::new(sequence), Some(notice));
    }

    /// Opens an assembled contig as a new document.
    pub(super) fn open_contig_document(&mut self, sequence: Sequence) {
        let notice = trf!(
            "{} opened in a new tab.",
            "{} abierto en una pestaña nueva.",
            sequence.name
        );
        self.adopt_product(Document::new(sequence), Some(notice));
    }

    pub(super) fn remember_session(&mut self, path: &Path) {
        if !path.exists() {
            return;
        }
        remember(&mut self.recent_sessions, path, RECENT_SESSIONS);
    }

    pub(super) fn autosave_if_needed(&mut self, ctx: &egui::Context, any_unsaved: bool) {
        // Al cerrar tras descartar, no recrear la copia recién borrada.
        if self.allow_close {
            return;
        }

        let now = Instant::now();

        if !any_unsaved {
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

        let interval = autosave_interval();
        let due = self
            .last_autosave
            .is_none_or(|started| started.elapsed() >= interval);

        if !due {
            if let Some(started) = self.last_autosave {
                ctx.request_repaint_after(
                    interval
                        .saturating_sub(started.elapsed())
                        .max(Duration::from_secs(1)),
                );
            }
            return;
        }

        let Some(path) = self.autosave_path() else {
            return;
        };

        if let Some(mut build) = self.autosave_build.take() {
            let docs = self.session_documents();

            if build.matches_session(&docs) {
                if !build.is_complete() {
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
                            ancestors: self.ancestor_closure_of(&docs),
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

        self.autosave_build = Some(AutosaveBuild::new(path, &docs));
        ctx.request_repaint();
    }

    pub(super) fn recovery_dialog(&mut self, ctx: &egui::Context) {
        let Some(path) = self.recovery_available.clone() else {
            return;
        };

        let response = WindowFrame::show_modal(
            ctx,
            egui::Id::NULL.with("recovery_modal"),
            tr!("Recovery available", "Recuperación disponible"),
            overlay::dialog_width(ctx, 440.0),
            |ui| {
                let mut choice = None;

                ui.label(tr!(
                    "A recovery copy with recent changes was found.",
                    "Se ha encontrado una copia de recuperación con cambios recientes."
                ));

                ui.add_space(spacing::SP_MD);

                let (recover, discard, secondary) = layout::dialog_action_bar(
                    ui,
                    tr!("Recover copy", "Recuperar copia"),
                    Some(tr!("Discard copy", "Descartar copia")),
                    &[tr!("Decide later", "Decidir más tarde")],
                );

                if recover {
                    choice = Some(Choice::Recover);
                }
                if discard {
                    choice = Some(Choice::Discard);
                }
                if secondary.first().copied().unwrap_or(false) {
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
            Some(Choice::Recover) => {
                self.restore_recovery(&path);
                self.recovery_available = None;
            }

            Some(Choice::Discard) => {
                if let Some(path) = self.autosave_path() {
                    let _ = std::fs::remove_file(path);
                }

                self.recovery_available = None;
            }

            Some(Choice::Cancel) => {
                self.recovery_deferred = true;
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

    /// Conserva Home y sustituye los documentos abiertos por `documents`; descarta lo que
    /// apuntaba a pestañas anteriores (cierres, exportaciones y el diálogo de comparar lecturas).
    fn replace_documents(
        &mut self,
        documents: impl IntoIterator<Item = Document>,
        active_document: Option<usize>,
    ) {
        self.tabs.retain(|tab| matches!(tab, Tab::Home));
        self.pending_close = None;
        self.pending_export = None;
        self.quit_exports = None;
        self.read_compare_dialog = ReadCompareDialogState::default();
        self.contig_dialog = Default::default();
        self.splice_dialog = Default::default();

        self.tabs.extend(documents.into_iter().map(Tab::sequence));

        self.active = active_document.map(|index| index + 1).unwrap_or(1);
    }

    pub(super) fn restore_recovery(&mut self, path: &Path) {
        match session::load_session(path) {
            Ok(LoadedSession {
                documents,
                active_document,
                ancestors,
                dropped_ancestors,
            }) => {
                self.ancestors = ancestors.into_iter().map(|a| (a.uid, a.data)).collect();
                let documents =
                    documents
                        .into_iter()
                        .map(Document::from_stored)
                        .map(|mut document| {
                            // La copia no es un guardado: el usuario debe decidir.
                            document.storage.saved_content = None;
                            document
                        });
                self.replace_documents(documents, active_document);

                self.notice = Some(
                    tr!(
                        "Recovery copy restored.",
                        "Copia de recuperación restaurada."
                    )
                    .to_owned()
                        + &dropped_ancestors_note(dropped_ancestors),
                );
            }

            Err(error) => {
                self.recovery_deferred = true;
                self.error = Some(error.to_string());
            }
        }
    }

    /// Borra la copia de recuperación cuando ya no queda nada que recuperar.
    pub(super) fn remove_stale_recovery(&self) {
        if !self.has_unsaved() {
            self.remove_recovery_copy();
        }
    }

    /// Borra la copia salvo que el usuario aún no haya decidido sobre ella.
    pub(super) fn remove_recovery_copy(&self) {
        if self.recovery_deferred || self.recovery_available.is_some() {
            return;
        }
        if let Some(path) = self.autosave_path() {
            let _ = std::fs::remove_file(path);
        }
    }

    /// Solicita abrir una sesión.
    ///
    /// Si hay documentos sin guardar no se descarta nada: la apertura
    /// queda pendiente hasta que el usuario confirme en el diálogo.
    pub(super) fn open_session(&mut self, path: PathBuf) {
        if self.has_unsaved() {
            self.pending_open_session = Some(path);
        } else {
            self.open_session_now(path);
        }
    }

    /// Quita de cada gel los carriles cuyo documento ya no está abierto y
    /// devuelve cuántos descartó, para avisar y no perderlos en silencio.
    pub(super) fn prune_gel_lanes(&mut self) -> usize {
        let open: Vec<String> = self
            .tabs
            .iter()
            .filter_map(|tab| match tab {
                Tab::Sequence(doc) => doc.data.uid.clone(),
                _ => None,
            })
            .collect();
        let mut dropped = 0;
        for tab in &mut self.tabs {
            if let Tab::Sequence(doc) = tab {
                let before = doc.view.gel_documents.len();
                doc.view.gel_documents.retain(|uid| open.contains(uid));
                dropped += before - doc.view.gel_documents.len();
            }
        }
        dropped
    }

    pub(super) fn open_session_now(&mut self, path: PathBuf) {
        match session::load_session(&path) {
            Ok(LoadedSession {
                documents,
                active_document,
                ancestors,
                dropped_ancestors,
            }) => {
                if documents.is_empty() {
                    self.error = Some(
                        tr!(
                            "The session contains no documents.",
                            "La sesión no contiene documentos."
                        )
                        .to_owned(),
                    );

                    return;
                }

                self.error = None;
                self.notice = None;
                self.feature_alignment_cache.clear();
                self.ancestors = ancestors.into_iter().map(|a| (a.uid, a.data)).collect();

                // Conservamos Home y sustituimos los documentos abiertos
                // por los contenidos en la sesión.
                self.replace_documents(
                    documents.into_iter().map(Document::from_stored),
                    active_document,
                );

                let dropped_lanes = self.prune_gel_lanes();
                self.notice = Some(
                    trn!(
                        self.tabs.len() - 1,
                        "Session opened: {} document.",
                        "Session opened: {} documents.",
                        "Sesión abierta: {} documento.",
                        "Sesión abierta: {} documentos.",
                        self.tabs.len() - 1
                    ) + &dropped_ancestors_note(dropped_ancestors)
                        + &dropped_lanes_note(dropped_lanes),
                );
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
    pub(super) fn resolve_pending_open_session(&mut self, choice: Choice) {
        let Some(path) = self.pending_open_session.clone() else {
            return;
        };

        match choice {
            Choice::SaveSession => match self.save_session_active(false) {
                Ok(true) => {
                    self.pending_open_session = None;
                    self.open_session_now(path);
                }

                // El usuario canceló el diálogo de guardado: la apertura
                // sigue pendiente para que pueda elegir otra opción.
                Ok(false) => {}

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

    pub(super) fn session_documents(&self) -> Vec<&Document> {
        self.tabs
            .iter()
            .filter_map(|tab| match tab {
                Tab::Sequence(document) => Some(document.as_ref()),

                _ => None,
            })
            .collect()
    }

    pub(super) fn active_session_index(&self) -> Option<usize> {
        let is_document = |tab: &&Tab| matches!(tab, Tab::Sequence(_));
        self.tabs.get(self.active).filter(is_document)?;
        Some(self.tabs[..self.active].iter().filter(is_document).count())
    }

    pub(super) fn session_dialog(&self, document: Option<&Document>) -> Option<PathBuf> {
        #[cfg(test)]
        if let Some(path) = TEST_DIALOG.with(|dialog| dialog.borrow().clone()) {
            return Some(path);
        }

        let mut dialog = rfd::FileDialog::new()
            .set_title(tr!("Save session", "Guardar sesión"))
            .add_filter(
                tr!("GenoTools session", "Sesión de GenoTools"),
                &[session::SESSION_EXTENSION],
            );

        let default_name = document
            .map(|document| {
                format!(
                    "{}.{}",
                    document.data.sequence.name,
                    session::SESSION_EXTENSION
                )
            })
            .unwrap_or_else(|| format!("session.{}", session::SESSION_EXTENSION));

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

        dialog.save_file()
    }

    pub(super) fn save_session_active(
        &mut self,
        choose_new_path: bool,
    ) -> Result<bool, SessionSaveError> {
        let documents = self.session_documents();

        if documents.is_empty() {
            return Ok(false);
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
            return Ok(false);
        };

        with_session_extension(&mut path);

        self.write_session(path.clone())?;
        self.remember_session(&path);

        self.error = None;

        self.notice = Some(trf!(
            "Session saved at {}.",
            "Sesión guardada en {}.",
            path.display(),
        ));

        Ok(true)
    }

    /// Guarda todos los documentos en una ruta `.grsx` ya decidida.
    ///
    /// No actualiza la lista de sesiones recientes; las pruebas lo usan
    /// para no tocar la configuración del usuario.
    pub(super) fn write_session(&mut self, path: PathBuf) -> Result<(), SessionSaveError> {
        let active_index = self.active_session_index();
        let document_refs: Vec<&Document> = self.session_documents();

        crate::ui::seqview::save_documents(
            &path,
            &document_refs,
            active_index,
            &self.ancestor_closure_of(&document_refs),
        )?;

        for document in self.tabs.iter_mut().filter_map(|tab| match tab {
            Tab::Sequence(document) => Some(document),

            _ => None,
        }) {
            document.storage.save_path = Some(path.clone());

            document.mark_saved();
        }

        self.remove_stale_recovery();

        Ok(())
    }

    /// Guardado nativo usado por Ctrl+S y por el menú File.
    pub(super) fn save_native_active(&mut self, choose_new_path: bool) {
        if let Err(error) = self.save_session_active(choose_new_path) {
            self.error = Some(error.to_string());
        }
    }

    pub(super) fn save_all(&mut self) {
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
            self.notice = Some(
                tr!(
                    "All documents are already saved.",
                    "Todos los documentos ya están guardados."
                )
                .to_owned(),
            );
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

            with_session_extension(&mut path);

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

            // Un documento nuevo puede elegir una ruta que ya usan otras
            // pestañas: deben escribirse todas.
            let mut all_indices = session_indices;
            all_indices.extend(&dirty_indices);
            all_indices.sort_unstable();
            all_indices.dedup();

            let documents: Vec<&Document> = all_indices
                .iter()
                .filter_map(|&index| match self.tabs.get(index) {
                    Some(Tab::Sequence(document)) => Some(document.as_ref()),
                    _ => None,
                })
                .collect();
            let active_document = all_indices.iter().position(|&index| index == self.active);

            match crate::ui::seqview::save_documents(
                &path,
                &documents,
                active_document,
                &self.ancestor_closure_of(&documents),
            ) {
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

        self.remove_stale_recovery();

        self.error = None;
        if failures.is_empty() {
            if cancelled_count == 0 {
                self.notice = Some(
                    tr!(
                        "All modified documents were saved.",
                        "Todos los documentos modificados se guardaron correctamente."
                    )
                    .to_owned(),
                );
            } else if saved_count == 0 {
                self.notice = Some(tr!("Save cancelled.", "Guardado cancelado.").to_owned());
            } else {
                self.notice = Some(trn!(
                    saved_count,
                    "{saved_count} document saved; {cancelled_count} cancelled.",
                    "{saved_count} documents saved; {cancelled_count} cancelled.",
                    "Se guardó {saved_count} documento; se canceló el guardado de {cancelled_count}.",
                    "Se guardaron {saved_count} documentos; se canceló el guardado de {cancelled_count}."
                ));
            }
        } else {
            let details = failures
                .iter()
                .map(|failure| {
                    trf!(
                        "“{}” at {}: {}",
                        "«{}» en {}: {}",
                        failure.name,
                        failure.path.display(),
                        failure.reason
                    )
                })
                .collect::<Vec<_>>()
                .join("\n");
            if saved_count > 0 {
                self.notice = Some(trn!(
                    failures.len(),
                    "Partial save. {} document failed:\n{}",
                    "Partial save. {} documents failed:\n{}",
                    "Guardado parcial. Falló {} documento:\n{}",
                    "Guardado parcial. Fallaron {} documentos:\n{}",
                    failures.len(),
                    details
                ));
            } else {
                self.error = Some(trf!(
                    "No document could be saved:\n{}",
                    "No se pudo guardar ningún documento:\n{}",
                    details
                ));
                self.notice = None;
            }
        }
    }
}

// Respuesta fija del diálogo de guardado, para probar sin ventana nativa.
#[cfg(test)]
thread_local! {
    pub(super) static TEST_DIALOG: std::cell::RefCell<Option<PathBuf>> =
        const { std::cell::RefCell::new(None) };
}

/// Aviso (con espacio inicial) de ancestros que la sesión no pudo cargar; vacío si no hubo.
fn dropped_ancestors_note(dropped: usize) -> String {
    if dropped == 0 {
        return String::new();
    }

    trn!(
        dropped,
        " {} ancestor could not be read and was skipped.",
        " {} ancestors could not be read and were skipped.",
        " No se pudo leer {} ancestro y se omitió.",
        " No se pudo leer {} ancestros y se omitieron.",
        dropped
    )
}

fn dropped_lanes_note(count: usize) -> String {
    if count == 0 {
        return String::new();
    }
    format!(
        " {}",
        trn!(
            count,
            "{} gel lane was dropped because its document is missing.",
            "{} gel lanes were dropped because their documents are missing.",
            "Se descartó {} carril del gel porque falta su documento.",
            "Se descartaron {} carriles del gel porque faltan sus documentos.",
            count
        )
    )
}
