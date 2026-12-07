use super::*;

use crate::analysis::sequencing::PairedConsensus;
use crate::ui::layout;
use crate::ui::overlay;
use crate::ui::sequence_editor::SequenceEditorState;
use crate::ui::sequencing_results_page::OpenSequenceRequest;
use crate::ui::window_frame::WindowFrame;

/// Cada cuánto se guarda la copia de recuperación.
pub(super) fn autosave_interval() -> Duration {
    Duration::from_secs(60 * u64::from(settings::current().autosave_minutes))
}

impl GenoTools {
    pub(super) fn open_sequence(&mut self, path: PathBuf) {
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

                self.recent_files.retain(|candidate| candidate != &path);

                self.recent_files.insert(0, path.clone());

                self.recent_files.truncate(settings::current().recent_limit);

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
                        data.reaction = settings::current().reaction;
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

    /// Open a sequence editor tab from a paired consensus result.
    ///
    /// The consensus has no chromatogram of its own, so the editor is opened
    /// without a trace instead of pairing it with the forward read's trace.
    pub(super) fn open_sequence_editor(&mut self, paired: PairedConsensus) {
        let name = trf!(
            "{} (consensus)",
            "{} (consenso)",
            paired.sequence.chars().take(20).collect::<String>()
        );

        let state = SequenceEditorState::from_sequence(paired.sequence, name);

        self.tabs.push(Tab::SequenceEditor(Box::new(state)));
        self.active = self.tabs.len() - 1;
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

    pub(super) fn remember_session(&mut self, path: &PathBuf) {
        if !path.exists() {
            return;
        }
        self.recent_sessions.retain(|candidate| candidate != path);
        self.recent_sessions.insert(0, path.clone());
        self.recent_sessions
            .truncate(settings::current().recent_limit);
        save_list("recent_sessions.txt", &self.recent_sessions);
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
                discard_recovery();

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

    pub(super) fn restore_recovery(&mut self, path: &Path) {
        match session::load_session(path) {
            Ok(LoadedSession {
                documents,
                active_document,
                ..
            }) => {
                self.tabs.retain(|tab| matches!(tab, Tab::Home));

                for mut document in documents {
                    // La copia no es un guardado: el usuario debe decidir.
                    document.storage.saved_content = None;
                    self.tabs.push(Tab::sequence(document));
                }

                self.active = active_document.map(|index| index + 1).unwrap_or(1);

                self.notice = Some(
                    tr!(
                        "Recovery copy restored.",
                        "Copia de recuperación restaurada."
                    )
                    .to_owned(),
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

    pub(super) fn open_session_now(&mut self, path: PathBuf) {
        match session::load_session(&path) {
            Ok(LoadedSession {
                documents,
                active_document,
                ..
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

                // Conservamos Home y sustituimos los documentos abiertos
                // por los contenidos en la sesión.
                self.tabs.retain(|tab| matches!(tab, Tab::Home));

                for document in documents {
                    self.tabs.push(Tab::sequence(document));
                }

                self.active = active_document.map(|index| index + 1).unwrap_or(1);

                self.notice = Some(trn!(
                    self.tabs.len() - 1,
                    "Session opened: {} document.",
                    "Session opened: {} documents.",
                    "Sesión abierta: {} documento.",
                    "Sesión abierta: {} documentos.",
                    self.tabs.len() - 1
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
    pub(super) fn resolve_pending_open_session(&mut self, choice: Choice) {
        let Some(path) = self.pending_open_session.clone() else {
            return;
        };

        if matches!(choice, Choice::SaveSession) {
            self.convert_dirty_editors();
        }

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
            .add_filter(tr!("GenoTools session", "Sesión de GenoTools"), &["grsx"]);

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

        dialog.save_file()
    }

    pub(super) fn save_session_active(
        &mut self,
        choose_new_path: bool,
    ) -> Result<(), SessionSaveError> {
        let documents = self.session_documents();

        if documents.is_empty() {
            return Err(SessionSaveError::InvalidSession {
                path: None,
                message: tr!(
                    "There are no documents to save.",
                    "No hay documentos que guardar."
                )
                .to_owned(),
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
                message: tr!("Save cancelled.", "Guardado cancelado.").to_owned(),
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

        self.notice = Some(trf!(
            "Session saved at {}.",
            "Sesión guardada en {}.",
            path.display(),
        ));

        Ok(())
    }

    /// Guarda todos los documentos en una ruta `.grsx` ya decidida.
    ///
    /// No actualiza la lista de sesiones recientes; las pruebas lo usan
    /// para no tocar la configuración del usuario.
    pub(super) fn write_session(&mut self, path: PathBuf) -> Result<(), SessionSaveError> {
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

        self.remove_stale_recovery();

        Ok(())
    }

    /// Guardado nativo usado por Ctrl+S y por el menú File.
    pub(super) fn save_native_active(&mut self, choose_new_path: bool) {
        if let Err(error) = self.try_save_native(choose_new_path) {
            self.error = Some(error.to_string());
        }
    }

    /// Variante que distingue cancelación, éxito y error para los
    /// diálogos de cierre: solo se cierra si el guardado terminó bien.
    pub(super) fn try_save_native(
        &mut self,
        choose_new_path: bool,
    ) -> Result<bool, SessionSaveError> {
        match self.save_session_active(choose_new_path) {
            Ok(()) => Ok(true),

            // Cancelar o no tener documentos no es un error visible.
            Err(SessionSaveError::InvalidSession { .. }) => Ok(false),

            Err(error) => Err(error),
        }
    }

    pub(super) fn save_all(&mut self) {
        self.convert_dirty_editors();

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
