use super::*;

use crate::ui::job::ReadComparisonJob;
use crate::ui::layout;
use crate::ui::overlay;
use crate::ui::sequencing_dialog;
use crate::ui::sequencing_results_page::SequencingResultsState;
use crate::ui::window_frame::WindowFrame;

impl GenoTools {
    pub(super) fn request_close(&mut self, index: usize) {
        if self.tabs.get(index).is_some_and(Tab::is_dirty) {
            self.pending_close = Some(index);
        } else {
            self.close_tab(index);
        }
    }

    pub(super) fn unsaved_dialog(&mut self, ctx: &egui::Context) {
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

        let response = WindowFrame::show_modal(
            ctx,
            egui::Id::NULL.with("unsaved_modal"),
            tr!("Unsaved changes", "Cambios pendientes"),
            overlay::dialog_width(ctx, 430.0),
            |ui| {
                let mut choice = None;

                ui.label(trf!(
                    "“{name}” has unsaved changes.",
                    "«{name}» contiene cambios sin guardar."
                ));

                ui.weak(
                    tr!("Save keeps the sequence, annotations, primers and PCR conditions in a .grsx file. Exporting to FASTA or GenBank does not keep all of that data.", "Guardar conserva la secuencia, las anotaciones, los primers y las condiciones de PCR en un archivo .grsx. Exportar a FASTA o GenBank no conserva todos esos datos."),
                );

                ui.add_space(spacing::SP_MD);

                let (save, discard, secondary) = layout::dialog_action_bar(
                    ui,
                    tr!("Save", "Guardar"),
                    Some(tr!("Discard and close", "Descartar y cerrar")),
                    &[
                        tr!("Export sequence…", "Exportar secuencia…"),
                        tr!("Cancel", "Cancelar"),
                    ],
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
                self.active = index;

                self.export_active();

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

                match self.save_session_active(false) {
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

            // La recuperación solo se ofrece al arrancar.
            Some(Choice::Recover) | None => {}
        }
    }

    pub(super) fn pending_open_session_dialog(&mut self, ctx: &egui::Context) {
        let Some(path) = self.pending_open_session.clone() else {
            return;
        };

        let names: Vec<String> = self
            .tabs
            .iter()
            .filter_map(Tab::unsaved_document)
            .map(|document| document.data.sequence.name.clone())
            .collect();

        if names.is_empty() {
            self.pending_open_session = None;
            self.open_session_now(path);
            return;
        }

        let response = WindowFrame::show_modal(
            ctx,
            egui::Id::NULL.with("open_session_modal"),
            tr!("Unsaved changes", "Cambios pendientes"),
            overlay::dialog_width(ctx, 460.0),
            |ui| {
                let mut choice = None;

                ui.label(trf!(
                    "You are about to open “{}”. These documents have unsaved changes:",
                    "Vas a abrir «{}». Estos documentos contienen cambios sin guardar:",
                    home::file_name(&path),
                ));

                for name in &names {
                    ui.label(format!("• {name}",));
                }

                ui.add_space(spacing::SP_SM);

                ui.weak(
                    tr!("Save writes the whole session to a .grsx file. Discard loses the changes in the current documents.", "Guardar escribe la sesión completa en un archivo .grsx. Descartar perderá los cambios de los documentos actuales."),
                );

                ui.add_space(spacing::SP_MD);

                let (save, discard, secondary) = layout::dialog_action_bar(
                    ui,
                    tr!("Save and open", "Guardar y abrir"),
                    Some(tr!("Discard and open", "Descartar y abrir")),
                    &[tr!("Cancel", "Cancelar")],
                );

                if save {
                    choice = Some(Choice::SaveSession);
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

        if let Some(choice) = choice {
            self.resolve_pending_open_session(choice);
        }
    }

    pub(super) fn assembly_dialog(&mut self, ctx: &egui::Context) {
        if !self.assembly.open {
            return;
        }

        let output = {
            let candidates = product_candidates(&self.tabs);

            assembly_page::show(ctx, &candidates, &mut self.assembly)
        };

        match output {
            Some(AssemblyAction::Create(output)) => {
                let mut document = Document::from_data(output.data);

                document.data.sequence.name = output.name;

                self.adopt_product(
                    document,
                    Some(
                        tr!(
                            "Assembly product opened in a new tab.",
                            "Producto de ensamblaje abierto en una pestaña nueva."
                        )
                        .to_owned(),
                    ),
                );
            }

            Some(AssemblyAction::AddPrimer(addition)) => self.add_assembly_primer(addition),

            None => {}
        }
    }

    pub(super) fn cloning_dialog(&mut self, ctx: &egui::Context) {
        if !self.cloning.open {
            return;
        }

        let output = {
            let candidates = product_candidates(&self.tabs);

            cloning_page::show(ctx, &candidates, &mut self.cloning)
        };

        if let Some(CloningAction::AddPrimers(additions)) = output {
            for addition in additions {
                self.add_assembly_primer(addition);
            }
            return;
        }

        if let Some(CloningAction::Create(data)) = output {
            let document = Document::from_data(*data);

            self.adopt_product(
                document,
                Some(
                    tr!(
                        "Cloning product opened in a new tab.",
                        "Producto de clonación abierto en una pestaña nueva."
                    )
                    .to_owned(),
                ),
            );
        }
    }

    pub(super) fn golden_gate_dialog(&mut self, ctx: &egui::Context) {
        if !self.golden_gate.open {
            return;
        }

        let output = {
            let candidates = product_candidates(&self.tabs);

            golden_gate_page::show(ctx, &candidates, &mut self.golden_gate)
        };

        if let Some(GoldenGateAction::Create(data)) = output {
            let document = Document::from_data(*data);

            self.adopt_product(
                document,
                Some(
                    tr!(
                        "Golden Gate product opened in a new tab.",
                        "Producto Golden Gate abierto en una pestaña nueva."
                    )
                    .to_owned(),
                ),
            );
        }
    }

    pub(super) fn recombination_dialog(&mut self, ctx: &egui::Context) {
        if !self.recombination.open {
            return;
        }

        let output = {
            let candidates = product_candidates(&self.tabs);

            recombination_page::show(ctx, &candidates, &mut self.recombination)
        };

        if let Some(RecombinationAction::Create(data)) = output {
            let document = Document::from_data(*data);

            self.adopt_product(
                document,
                Some(
                    tr!(
                        "Recombination product opened in a new tab.",
                        "Producto de recombinación abierto en una pestaña nueva."
                    )
                    .to_owned(),
                ),
            );
        }
    }

    pub(super) fn alignment_dialog(&mut self, ctx: &egui::Context) {
        if !self.alignment_dialog.open {
            return;
        }

        let seq_doc_infos = Arc::clone(&self.sequence_doc_infos);
        let output =
            alignment_dialog::show(ctx, &mut self.alignment_dialog, seq_doc_infos.as_slice());

        if let Some(result) = output {
            if self.job_running_error() {
                return;
            }

            match result {
                DialogResult::Pairwise(request) => self.start_pairwise_job(request),
                DialogResult::Multiple(request) => self.start_msa_job(request),
            }
        }
    }

    pub(super) fn anneal_dialog(&mut self, ctx: &egui::Context) {
        if !self.anneal_dialog.open {
            return;
        }

        let primers = match self.tabs.get(self.active) {
            Some(Tab::Sequence(document)) => document.data.primers.clone(),
            _ => Vec::new(),
        };

        if let Some(fragment) =
            crate::ui::anneal_dialog::show(ctx, &mut self.anneal_dialog, &primers)
        {
            let sequence = crate::analysis::cloning::anneal_oligos::annealed_sequence(
                &fragment,
                tr!("Annealed oligos", "Oligos anillados"),
            );

            self.adopt_product(
                Document::new(sequence),
                Some(
                    tr!(
                        "Annealed oligos opened in a new tab. Documents store both strands: the single-stranded overhangs are marked as features.",
                        "Oligos anillados abiertos en una pestaña nueva. Los documentos guardan ambas hebras: los voladizos de hebra sencilla se marcan como features."
                    )
                    .to_owned(),
                ),
            );
        }
    }

    /// (índice de pestaña, nombre) de cada análisis de secuenciación abierto.
    pub(super) fn sequencing_tabs(&self) -> Vec<(usize, String)> {
        self.tabs
            .iter()
            .enumerate()
            .filter_map(|(i, tab)| match tab {
                Tab::SequencingResults(state) => Some((i, state.report.dataset_name.clone())),
                _ => None,
            })
            .collect()
    }

    pub(super) fn contig_dialog(&mut self, ctx: &egui::Context) {
        if !self.contig_dialog.open {
            return;
        }
        let sources = self.sequencing_tabs();
        let Some(tab) = crate::ui::contig_dialog::show(ctx, &mut self.contig_dialog, &sources)
        else {
            return;
        };
        if let Err(error) = self.open_contigs(tab) {
            // El diálogo sigue abierto para mostrar el motivo.
            self.contig_dialog.open = true;
            self.contig_dialog.error = Some(error);
        }
    }

    /// Ensambla las lecturas de la pestaña `tab` en el hilo de la interfaz y abre
    /// los contigs como documentos lineales.
    /// shortcut: ensamblado síncrono (hasta 32 lecturas de 5 kb) y como mucho 8 contigs, mejorar con un job si hace falta más.
    pub(super) fn open_contigs(&mut self, tab: usize) -> Result<(), String> {
        use crate::analysis::sequencing::contig::{ContigRead, assemble};
        use crate::model::{Feature, Sequence, Strand, Topology};

        const MAX_CONTIGS: usize = 8;
        let Some(Tab::SequencingResults(state)) = self.tabs.get(tab) else {
            return Err(tr!(
                "That sequencing analysis is no longer open.",
                "Ese análisis de secuenciación ya no está abierto."
            )
            .to_owned());
        };
        let reads: Vec<ContigRead> = state
            .report
            .reads
            .iter()
            .filter(|read| !read.sequence.is_empty())
            .map(|read| ContigRead {
                name: read.name.clone(),
                sequence: read.sequence.clone(),
                quality: read.quality.clone(),
            })
            .collect();
        let contigs = assemble(&reads).map_err(|e| e.to_string())?;

        let alone = contigs.iter().filter(|c| c.members.len() < 2).count();
        let mut joined: Vec<_> = contigs
            .into_iter()
            .filter(|c| c.members.len() >= 2)
            .collect();
        let skipped = joined.len().saturating_sub(MAX_CONTIGS);
        joined.truncate(MAX_CONTIGS);
        for (n, contig) in joined.iter().enumerate() {
            let mut sequence = Sequence::new_empty(SeqKind::Dna);
            sequence.name = trf!("Contig {}", "Contig {}", n + 1);
            sequence.topology = Topology::Linear;
            sequence.features = contig
                .members
                .iter()
                .filter_map(|(name, offset, rev)| {
                    // shortcut: con nombres repetidos se toma la primera lectura de ese nombre.
                    let len = reads
                        .iter()
                        .find(|r| &r.name == name)?
                        .sequence
                        .trim()
                        .len();
                    let end = (offset + len).min(contig.sequence.len());
                    (*offset < end).then(|| Feature {
                        name: name.clone(),
                        kind: "misc_feature".to_owned(),
                        strand: if *rev {
                            Strand::Reverse
                        } else {
                            Strand::Forward
                        },
                        ranges: vec![*offset..end],
                        qualifiers: Vec::new(),
                    })
                })
                .collect();
            sequence.residues = contig.sequence.clone();
            self.adopt_product(Document::new(sequence), None);
        }

        let mut notice = trn!(
            joined.len(),
            "{} contig opened.",
            "{} contigs opened.",
            "{} contig abierto.",
            "{} contigs abiertos.",
            joined.len()
        );
        if alone > 0 {
            notice.push(' ');
            notice.push_str(&trn!(
                alone,
                "{} read does not overlap any other.",
                "{} reads do not overlap any other.",
                "{} lectura no solapa con ninguna otra.",
                "{} lecturas no solapan con ninguna otra.",
                alone
            ));
        }
        if skipped > 0 {
            notice.push(' ');
            notice.push_str(&trn!(
                skipped,
                "{} more contig was not opened (the limit is {}).",
                "{} more contigs were not opened (the limit is {}).",
                "{} contig más no se abrió (el límite es {}).",
                "{} contigs más no se abrieron (el límite es {}).",
                skipped,
                MAX_CONTIGS
            ));
        }
        self.notice = Some(notice);
        Ok(())
    }

    pub(super) fn read_compare_dialog(&mut self, ctx: &egui::Context) {
        if !self.read_compare_dialog.open {
            return;
        }

        let docs = Arc::clone(&self.sequence_doc_infos);
        let Some(request) =
            read_comparison_page::show_dialog(ctx, &mut self.read_compare_dialog, docs.as_slice())
        else {
            return;
        };

        if self.job_running_error() {
            return;
        }

        let reads: Vec<_> = match self.tabs.get(self.read_compare_dialog.source_tab) {
            Some(Tab::SequencingResults(state)) => state
                .report
                .reads
                .iter()
                .filter(|read| !read.sequence.is_empty())
                .cloned()
                .collect(),
            _ => Vec::new(),
        };
        let reference = docs.iter().find(|d| d.0 == request.reference);
        let circular = self
            .document_index(request.reference)
            .and_then(|i| self.tabs.get(i))
            .is_some_and(|tab| {
                matches!(tab, Tab::Sequence(d) if d.data.sequence.topology == crate::model::Topology::Circular)
            });
        let (Some((_, name, residues, _)), false) = (reference, reads.is_empty()) else {
            self.error = Some(
                tr!(
                    "There are no reads to compare.",
                    "No hay lecturas que comparar."
                )
                .to_owned(),
            );
            return;
        };

        let job = ReadComparisonJob {
            reference_doc: request.reference,
            reference_name: name.clone(),
            reference: residues.clone(),
            circular,
            reverse_allowed: request.reverse,
            reads,
        };
        self.start_job(JobRequest::ReadComparison(job));
        self.notice = Some(
            tr!(
                "Comparison started in the background.",
                "Comparación iniciada en segundo plano."
            )
            .to_owned(),
        );
    }

    /// Activa el documento de referencia y selecciona la base `position` (0-based).
    pub(super) fn select_reference_base(&mut self, doc: DocId, position: usize) {
        let Some(index) = self.document_index(doc) else {
            self.error = Some(
                tr!(
                    "The reference document is no longer open.",
                    "El documento de referencia ya no está abierto."
                )
                .to_owned(),
            );
            return;
        };
        if let Some(Tab::Sequence(document)) = self.tabs.get_mut(index) {
            let last = document.data.sequence.len().saturating_sub(1);
            let at = position.min(last);
            let view = &mut document.view;
            view.select(at, at);
            view.caret = None;
            view.scroll_to = Some(at);
            view.tab = crate::ui::doc_tabs::DocTab::Sequence;
        }
        self.active = index;
    }

    pub(super) fn sequencing_dialog(&mut self, ctx: &egui::Context) {
        if !self.sequencing_dialog.open {
            return;
        }

        let output = sequencing_dialog::show(ctx, &mut self.sequencing_dialog);

        if let Some(request) = output {
            if self.job_running_error() {
                return;
            }

            let job = crate::ui::job::SequencingJob {
                pairs: request.pairs,
                options: request.options,
            };

            self.start_job(JobRequest::Sequencing(job));
            self.notice = Some(
                tr!(
                    "Sequencing analysis started in the background.",
                    "Análisis de secuenciación iniciado en segundo plano."
                )
                .to_owned(),
            );
        }
    }

    pub(super) fn start_pairwise_job(&mut self, request: PairwiseRequest) {
        let doc_name = |doc: Option<DocId>| {
            doc.and_then(|doc| self.document_index(doc))
                .and_then(|i| self.tabs.get(i))
                .and_then(|tab| match tab {
                    Tab::Sequence(doc) => Some(doc.data.sequence.name.clone()),
                    _ => None,
                })
                .unwrap_or_else(|| tr!("Unknown", "Desconocido").to_string())
        };
        let query_doc_name = if self.alignment_dialog.use_manual_query {
            self.alignment_dialog
                .manual_query_name
                .clone()
                .unwrap_or_else(|| tr!("Manual sequence", "Secuencia manual").to_string())
        } else {
            doc_name(self.alignment_dialog.query_doc)
        };
        let target_name = if self.alignment_dialog.use_manual_target {
            tr!("Manual sequence", "Secuencia manual").to_string()
        } else {
            doc_name(self.alignment_dialog.target_doc)
        };

        let job = PairwiseJob {
            query: request.query,
            target: request.target,
            config: request.config,
            query_doc_name,
            query_doc: self.alignment_dialog.query_doc,
            query_offset: request.query_offset,
            target_name,
        };

        self.start_job(JobRequest::Pairwise(job));
        self.notice = Some(
            tr!(
                "Alignment started in the background.",
                "Alineamiento iniciado en segundo plano."
            )
            .to_owned(),
        );
    }

    pub(super) fn start_msa_job(&mut self, request: MsaRequest) {
        let job = MsaJob {
            inputs: request.sequences,
            config: request.config,
        };

        self.start_job(JobRequest::Msa(job));
        self.notice = Some(
            tr!(
                "Multiple alignment started in the background.",
                "Alineamiento múltiple iniciado en segundo plano."
            )
            .to_owned(),
        );
    }

    /// Inicia el escaneo pendiente del documento, si no hay otro trabajo.
    pub(super) fn start_pending_common_scan(&mut self, tab_index: usize) {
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
            document.view.feature_ui.common.message = Some(
                tr!(
                    "The search range is empty.",
                    "El rango de búsqueda está vacío."
                )
                .to_owned(),
            );
            return;
        }

        if document.data.sequence.kind == SeqKind::Protein {
            document.view.feature_ui.common.message = Some(
                tr!(
                    "The common feature library is for nucleotides.",
                    "La biblioteca de features comunes es de nucleótidos."
                )
                .to_owned(),
            );
            return;
        }

        let job = CommonScanJob {
            doc: document.id,
            revision: document.history.version,
            kind: document.data.sequence.kind,
            sequence: document.data.sequence.residues.clone(),
            circular: document.data.sequence.topology == crate::model::Topology::Circular,
            start,
            end,
        };

        document.view.feature_ui.common.panel_open = true;
        document.view.feature_ui.common.show_on_map = true;
        document.view.feature_ui.common.message = Some(
            tr!(
                "Searching for common features…",
                "Buscando features comunes…"
            )
            .to_owned(),
        );
        self.start_job(JobRequest::CommonScan(job));
    }

    /// Inicia el plegamiento pedido en la pestaña Structure, si no hay otro trabajo.
    pub(super) fn start_pending_fold(&mut self, tab_index: usize) {
        if self.background_job.is_some() {
            return;
        }
        let Some(Tab::Sequence(document)) = self.tabs.get_mut(tab_index) else {
            return;
        };
        if !std::mem::take(&mut document.view.structure.request) {
            return;
        }

        let sequence = &document.data.sequence;
        let len = sequence.len();
        let (bases, offset) = match document.view.selection(len) {
            Some(span) => (sequence.span_residues(span), span.start),
            None => (Some(sequence.residues.clone()), 0),
        };
        let Some(bases) = bases else {
            return;
        };
        let job = FoldJob {
            doc: document.id,
            revision: document.history.version,
            bases,
            kind: sequence.kind,
            temp_c: document.view.structure.temp_c,
            offset,
        };
        let structure = &mut document.view.structure;
        structure.running = true;
        structure.message = None;
        self.start_job(JobRequest::Fold(job));
    }

    /// Solo corre un trabajo a la vez: al fallar o cancelarse, ningún plegamiento sigue en curso.
    fn stop_folds(&mut self) {
        for tab in &mut self.tabs {
            if let Tab::Sequence(document) = tab {
                document.view.structure.running = false;
            }
        }
    }

    /// Inicia los alineamientos de la pestaña de propiedades, si hay
    /// una petición pendiente y no hay otro trabajo en curso.
    pub(super) fn start_pending_feature_alignments(&mut self, tab_index: usize) {
        if self.background_job.is_some() {
            return;
        }

        // La petición puede nacer en este mismo frame después de una edición;
        // refrescamos antes de copiar `docs` y calcular la revisión global.
        self.refresh_sequence_doc_infos();

        let Some((doc, feature, sequence, revision)) =
            self.tabs.get_mut(tab_index).and_then(|tab| match tab {
                Tab::Sequence(document) => {
                    document
                        .view
                        .feature_ui
                        .take_alignments_request()
                        .map(|feature| {
                            (
                                document.id,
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
                cached.doc == doc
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

        let docs: Vec<(DocId, String, String, SeqKind)> =
            self.sequence_doc_infos.iter().cloned().collect();

        if let Some(Tab::Sequence(document)) = self.tabs.get_mut(tab_index) {
            document.view.feature_ui.begin_alignments(&feature);
        }

        let job = FeatureAlignmentsJob {
            doc,
            revision,
            docs_revision,
            feature,
            sequence,
            docs,
        };
        self.start_job(JobRequest::FeatureAlignments(job));
    }

    /// Solo corre un trabajo a la vez y `cancel_alignments` ignora los paneles
    /// que no calculan: así se detiene el documento que lo lanzó, no el activo.
    fn cancel_feature_alignments(&mut self) {
        for tab in &mut self.tabs {
            if let Tab::Sequence(document) = tab {
                document.view.feature_ui.cancel_alignments();
            }
        }
    }

    pub(super) fn handle_job_result(&mut self, result: JobResult) {
        match result {
            JobResult::Pairwise {
                alignment,
                query_doc_name,
                query_doc,
                query_offset,
                target_name,
            } => {
                self.open_tab(
                    Tab::AlignmentResults(Box::new(AlignmentResultsState::new(
                        alignment,
                        query_doc_name,
                        query_doc,
                        query_offset,
                        target_name,
                    ))),
                    Some(
                        tr!(
                            "Alignment complete. Results opened in a new tab.",
                            "Alineamiento completado. Resultados abiertos en una pestaña nueva."
                        )
                        .to_owned(),
                    ),
                );
            }
            JobResult::ReadComparison {
                reference_doc,
                reference_name,
                reads,
                alignments,
            } => {
                self.open_tab(
                    Tab::ReadComparison(Box::new(ReadComparisonState::new(
                        reference_doc,
                        reference_name,
                        reads,
                        alignments,
                    ))),
                    Some(
                        tr!(
                            "Comparison complete. Results opened in a new tab.",
                            "Comparación completada. Resultados abiertos en una pestaña nueva."
                        )
                        .to_owned(),
                    ),
                );
            }
            JobResult::Msa(Ok(result)) => {
                self.open_tab(
                    Tab::MsaResults(Box::new(MsaResultsState::new(result))),
                    Some(
                        tr!(
                            "Multiple alignment complete. Results opened in a new tab.",
                            "Alineamiento múltiple completado. Resultados abiertos en una pestaña nueva."
                        )
                        .to_owned(),
                    ),
                );
            }
            JobResult::Msa(Err(error)) => {
                self.notice = None;
                self.error = Some(trf!(
                    "Could not align: {error}",
                    "No se pudo alinear: {error}"
                ));
            }
            JobResult::CommonScan {
                doc,
                revision,
                start,
                end,
                matches,
            } => {
                let Some(Tab::Sequence(document)) =
                    self.document_index(doc).and_then(|i| self.tabs.get_mut(i))
                else {
                    return;
                };

                if document.history.version != revision {
                    document.view.feature_ui.common.message = Some(
                        tr!(
                            "The document changed; discard the scan result.",
                            "El documento cambió; descarta el resultado del escaneo."
                        )
                        .to_owned(),
                    );
                    return;
                }

                let count = matches.len();
                document.derived.common_feature_matches = matches;
                document.view.feature_ui.common.panel_open = true;
                document.view.feature_ui.common.show_on_map = true;
                document.view.feature_ui.common.message = Some(trn!(
                    count,
                    "{count} match in range {}..{}.",
                    "{count} matches in range {}..{}.",
                    "{count} coincidencia en el rango {}..{}.",
                    "{count} coincidencias en el rango {}..{}.",
                    start + 1,
                    end
                ));
                let name = document.data.sequence.name.clone();
                self.notice = Some(trn!(
                    count,
                    "{count} common feature match in “{name}”.",
                    "{count} common feature matches in “{name}”.",
                    "{count} coincidencia de features comunes en «{name}».",
                    "{count} coincidencias de features comunes en «{name}»."
                ));
                self.error = None;
            }
            JobResult::FeatureAlignments {
                doc,
                revision,
                docs_revision,
                feature,
                alignments,
            } => {
                let docs_changed = self.docs_revision_hash() != docs_revision;
                let Some(Tab::Sequence(document)) =
                    self.document_index(doc).and_then(|i| self.tabs.get_mut(i))
                else {
                    return;
                };

                if docs_changed || document.history.version != revision {
                    document.view.feature_ui.fail_alignments(
                        &feature,
                        tr!(
                            "The document changed; calculate the alignments again.",
                            "El documento cambió; vuelve a calcular los alineamientos."
                        )
                        .to_owned(),
                    );
                    return;
                }

                let cached_alignments = alignments.clone();
                document
                    .view
                    .feature_ui
                    .finish_alignments(&feature, alignments);

                self.feature_alignment_cache.retain(|cached| {
                    !(cached.doc == doc
                        && cached.revision == revision
                        && cached.docs_revision == docs_revision
                        && cached.feature == feature)
                });
                self.feature_alignment_cache.push(CachedFeatureAlignments {
                    doc,
                    revision,
                    docs_revision,
                    feature,
                    alignments: cached_alignments,
                });
            }
            JobResult::Fold {
                doc,
                revision,
                offset,
                len,
                result,
            } => {
                let Some(Tab::Sequence(document)) =
                    self.document_index(doc).and_then(|i| self.tabs.get_mut(i))
                else {
                    self.stop_folds();
                    return;
                };
                let state = &mut document.view.structure;
                state.running = false;
                match result {
                    // Un resultado de otra revisión no se guarda: se descarta con un aviso.
                    Ok(_) if document.history.version != revision => {
                        state.message = Some(
                            tr!(
                                "The document changed; fold again.",
                                "El documento cambió; vuelve a plegar."
                            )
                            .to_owned(),
                        );
                    }
                    Ok(structures) => {
                        state.message = None;
                        state.selected = 0;
                        document.view.structure.result =
                            Some(crate::ui::structure_page::StructureResult {
                                revision,
                                offset,
                                len,
                                structures,
                            });
                    }
                    Err(message) => state.message = Some(message),
                }
            }
            JobResult::FindSimilar {
                name,
                target_name,
                best,
            } => {
                let Some((alignment, reversed)) = best else {
                    self.notice = None;
                    self.error = Some(trf!(
                        "No local match for “{name}” was found in “{target_name}”.",
                        "No se encontró una coincidencia local para «{name}» en «{target_name}»."
                    ));
                    return;
                };

                let label = if reversed {
                    trf!(
                        "{name} (reverse complement)",
                        "{name} (complemento inverso)"
                    )
                } else {
                    name.clone()
                };
                let target_start = alignment.target_start + 1;
                let target_end = alignment.target_end;
                self.open_tab(
                    Tab::AlignmentResults(Box::new(AlignmentResultsState::new(
                        alignment,
                        format!("Feature: {label}"),
                        None,
                        0,
                        target_name.clone(),
                    ))),
                    Some(trf!(
                        "Best local match of “{name}” in “{target_name}”: {target_start}..{target_end}.",
                        "Mejor coincidencia local de «{name}» en «{target_name}»: {target_start}..{target_end}."
                    )),
                );
            }
            JobResult::Failed(error) => {
                self.cancel_feature_alignments();
                self.stop_folds();
                self.notice = None;
                self.error = Some(error);
            }
            JobResult::Cancelled => {
                self.cancel_feature_alignments();
                self.stop_folds();
                self.notice = Some(tr!("Job cancelled.", "Trabajo cancelado.").to_owned());
            }
            JobResult::Sequencing(result) => match *result {
                Ok(report) => {
                    self.open_tab(
                        Tab::SequencingResults(Box::new(SequencingResultsState::new(report))),
                        Some(
                            tr!(
                                "Sequencing analysis complete. Results opened in a new tab.",
                                "Análisis de secuenciación completado. Resultados abiertos en una pestaña nueva."
                            )
                            .to_owned(),
                        ),
                    );
                }
                Err(error) => {
                    self.notice = None;
                    self.error = Some(trf!(
                        "Could not analyze: {error}",
                        "No se pudo analizar: {error}"
                    ));
                }
            },
            JobResult::Autosave { success, error } => {
                if success {
                    // El archivo ya es de esta ejecución.
                    self.recovery_deferred = false;
                    // Un guardado posterior al inicio del autoguardado deja la copia obsoleta.
                    self.remove_stale_recovery();
                    self.last_autosave = Some(Instant::now());
                    self.autosave_retry_at = None;
                    self.autosave_backoff = AUTOSAVE_BACKOFF_INITIAL;
                } else if let Some(error) = error {
                    self.notice = Some(trf!(
                        "Could not autosave: {error}. Retrying in {} s.",
                        "No se pudo autoguardar: {error}. Se reintentará en {} s.",
                        self.autosave_backoff.as_secs()
                    ));
                    self.autosave_retry_at = Some(Instant::now() + self.autosave_backoff);
                    self.autosave_backoff = (self.autosave_backoff * 2).min(AUTOSAVE_BACKOFF_MAX);
                }
            }
        }
    }

    /// Un solo trabajo a la vez: avisa y devuelve `true` si ya hay uno en curso.
    fn job_running_error(&mut self) -> bool {
        let running = self.background_job.is_some();
        if running {
            self.error = Some(
                tr!(
                    "A job is already running. Wait for it or cancel it.",
                    "Ya hay un trabajo en curso. Espera o cancélalo."
                )
                .to_owned(),
            );
        }
        running
    }

    fn start_job(&mut self, request: JobRequest) {
        self.background_job = Some(BackgroundJob::start(request));
        self.error = None;
    }

    pub(super) fn background_job_ui(&mut self, ctx: &egui::Context) {
        if let Some(job) = &self.background_job {
            let mut cancel = false;

            egui::Area::new(egui::Id::unique("background_job_card"))
                .anchor(egui::Align2::RIGHT_BOTTOM, egui::vec2(-16.0, -16.0))
                .order(egui::Order::Foreground)
                .show(ctx, |ui| {
                    let p = crate::ui::theme::palette(ui);

                    egui::Frame::popup(ui.style())
                        .fill(p.surface)
                        .stroke(egui::Stroke::new(1.0, p.border_strong))
                        .corner_radius(8)
                        .inner_margin(10)
                        .show(ui, |ui| {
                            ui.set_max_width(320.0);

                            ui.horizontal(|ui| {
                                ui.spinner();
                                ui.strong(job.label());
                            });

                            if let Some(progress) = job.progress() {
                                ui.add_space(4.0);
                                let progress_bar = egui::ProgressBar::new(progress)
                                    .animate(true)
                                    .show_percentage()
                                    .fill(p.success);
                                ui.add(progress_bar);
                            }

                            ui.horizontal(|ui| {
                                ui.weak(format!("{:.1}s", job.elapsed().as_secs_f32()));
                                ui.with_layout(
                                    egui::Layout::right_to_left(egui::Align::Center),
                                    |ui| {
                                        if ui.button(tr!("Cancel", "Cancelar")).clicked() {
                                            cancel = true;
                                        }
                                    },
                                );
                            });
                        });
                });

            ctx.request_repaint_after(Duration::from_millis(100));

            if cancel {
                job.cancel();
                self.background_job = None;
                self.handle_job_result(JobResult::Cancelled);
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

    pub(super) fn handle_feature_request(&mut self, request: FeatureRequest) {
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
                    self.error = Some(
                        tr!(
                            "The document has no sequence.",
                            "El documento no contiene una secuencia."
                        )
                        .to_owned(),
                    );
                    return;
                }

                if self.job_running_error() {
                    return;
                }

                let job = FindSimilarJob {
                    name,
                    query: sequence,
                    target,
                    target_name,
                    kind,
                };
                self.start_job(JobRequest::FindSimilar(job));
                self.notice = Some(
                    tr!(
                        "Searching for a match in the background…",
                        "Buscando coincidencia en segundo plano…"
                    )
                    .to_owned(),
                );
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
                    .unwrap_or_else(|| tr!("document", "documento").to_owned());
                let name =
                    self.available_document_name(&trf!("{name} extract", "{name} (extracto)"));
                let sequence = Sequence {
                    methylation: Default::default(),
                    meta: Default::default(),
                    name: name.clone(),
                    description: trf!("Extracted from {source_name}", "Extraído de {source_name}"),
                    kind,
                    topology: crate::model::Topology::Linear,
                    residues: sequence,
                    features: Vec::new(),
                    warnings: Vec::new(),
                };

                self.open_tab(
                    Tab::sequence(Document::new(sequence)),
                    Some(trf!(
                        "Feature extracted into document “{name}”.",
                        "Feature extraída en el documento «{name}»."
                    )),
                );
            }
        }
    }

    pub(super) fn add_assembly_primer(&mut self, addition: AssemblyPrimerAddition) {
        let Some(Tab::Sequence(document)) = self
            .document_index(addition.doc)
            .and_then(|i| self.tabs.get_mut(i))
        else {
            return;
        };

        let mut primer = addition.primer;

        let name = unique_primer_name(&document.data.primers, &primer.name);

        primer.name = name.clone();

        let primers_before = document.data.primers.clone();
        let topology_before = document.data.sequence.topology;
        let meta_before = document.data.sequence.meta.clone();

        document.data.primers.push(primer);

        document.history.record_meta_change(
            &document.data,
            primers_before,
            topology_before,
            meta_before,
        );

        let document_name = document.data.sequence.name.clone();

        self.error = None;
        self.notice = Some(trf!(
            "Primer “{name}” added to document “{document_name}”.",
            "Primer «{name}» añadido al documento «{document_name}»."
        ));
    }
}

/// Los documentos de secuencia abiertos, como partes para los diálogos de producto.
fn product_candidates(tabs: &[Tab]) -> Vec<Candidate<'_>> {
    tabs.iter()
        .filter_map(|tab| match tab {
            Tab::Sequence(document) => Some(Candidate {
                doc: document.id,
                sequence: &document.data.sequence,
                source: document.storage.source.clone(),
                primers: &document.data.primers,
                reaction: document.data.reaction,
                revision: document.history.version,
            }),
            _ => None,
        })
        .collect()
}
