//! Comparación de lecturas Sanger con una referencia: diálogo y pestaña de resultados.

use crate::analysis::sequencing::reference::{
    self, Diff, ReadAlignment, align_read_cancellable, diffs_to_csv,
};
use crate::analysis::sequencing::report::SequencingReadView;
use crate::model::SeqKind;
use crate::ui::alignment_results_page::{export_text, show_alignment_viewer};
use crate::ui::layout::{ActionKind, action_bar, action_button, section_header};
use crate::ui::sequence_editor::{self, SequenceEditorState};
use crate::ui::seqview::DocId;
use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame::{self, WindowFrame};
use eframe::egui::{self, RichText, Ui};
use std::sync::atomic::AtomicBool;

const LIST_HEIGHT: f32 = 150.0;
const VIEWER_HEIGHT: f32 = 140.0;
const TRACE_HEIGHT: f32 = 270.0;

// ---------------------------------------------------------------- diálogo

/// Estado del diálogo que elige la referencia.
#[derive(Default)]
pub struct ReadCompareDialogState {
    pub open: bool,
    /// Pestaña de secuenciación que origina la comparación.
    pub source_tab: usize,
    pub reference: Option<DocId>,
    pub reverse: bool,
}

/// Referencia elegida y si se busca también el complemento inverso.
pub struct ReadCompareRequest {
    pub reference: DocId,
    pub reverse: bool,
}

impl ReadCompareDialogState {
    pub fn open_for(&mut self, source_tab: usize) {
        *self = Self {
            open: true,
            source_tab,
            reference: None,
            reverse: true,
        };
    }
}

pub fn show_dialog(
    ctx: &egui::Context,
    state: &mut ReadCompareDialogState,
    docs: &[(DocId, String, String, SeqKind)],
) -> Option<ReadCompareRequest> {
    if !state.open {
        return None;
    }
    let mut result = None;
    let width = (ctx.content_rect().width() - 40.0).clamp(320.0, 420.0);
    let enter = window_frame::enter_is_free(ctx);

    let response = WindowFrame::show_modal(
        ctx,
        egui::Id::NULL.with("read_compare_dialog"),
        tr!("Compare to reference", "Comparar con una referencia"),
        width,
        |ui| {
            ui.label(tr!("Reference sequence", "Secuencia de referencia"));
            ui.add_space(spacing::SP_XS);
            egui::ScrollArea::vertical()
                .max_height(180.0)
                .auto_shrink([false, true])
                .show(ui, |ui| {
                    for (id, name, residues, _) in docs.iter().filter(|d| d.3 == SeqKind::Dna) {
                        let label = trf!("{} ({} bp)", "{} ({} pb)", name, residues.len());
                        ui.radio_value(&mut state.reference, Some(*id), label);
                    }
                });
            ui.add_space(spacing::SP_SM);
            ui.checkbox(
                &mut state.reverse,
                tr!(
                    "Also search the reverse complement",
                    "Buscar también el complemento inverso"
                ),
            );
            ui.add_space(spacing::SP_MD);
            ui.separator();
            ui.add_space(spacing::SP_SM);

            let chosen = state.reference.is_some();
            let reason = (!chosen).then_some(tr!("Choose a reference.", "Elige una referencia."));
            let (clicked, secondary) = action_bar(
                ui,
                tr!("Compare", "Comparar"),
                reason,
                &[tr!("Cancel", "Cancelar")],
            );
            if (clicked || (enter && chosen))
                && let Some(reference) = state.reference
            {
                result = Some(ReadCompareRequest {
                    reference,
                    reverse: state.reverse,
                });
                state.open = false;
            }
            if secondary.first().copied().unwrap_or(false) {
                state.open = false;
            }
        },
    );
    if response.close_requested {
        state.open = false;
    }
    result
}

// ---------------------------------------------------------------- pestaña

fn label_of<'a>(
    labels: &'a [(String, std::path::PathBuf)],
    i: usize,
    fallback: &'a str,
) -> &'a str {
    labels.get(i).map_or(fallback, |(label, _)| label.as_str())
}

/// Construcción (documento nucleótido) contra la que se verifica la lectura.
pub struct Construct<'a> {
    pub name: &'a str,
    pub residues: &'a str,
    pub circular: bool,
}

pub struct ReadComparisonState {
    pub reference_doc: DocId,
    pub reference_name: String,
    pub reads: Vec<ReadAlignment>,
    /// Nombre, secuencia y calidad de cada lectura, para volver a alinearla.
    inputs: Vec<(String, String, Vec<u8>)>,
    /// Etiqueta y ruta completa de cada lectura (con carpeta si hay nombres repetidos).
    labels: Vec<(String, std::path::PathBuf)>,
    /// Vista con el cromatograma de cada lectura, si lo tiene.
    editors: Vec<Option<SequenceEditorState>>,
    pub selected_read: usize,
    pub selected: Option<usize>,
    scroll_to_selected: bool,
    goto: Option<usize>,
    status: Option<String>,
    error: Option<String>,
}

impl ReadComparisonState {
    pub fn new(
        reference_doc: DocId,
        reference_name: String,
        reads: Vec<SequencingReadView>,
        alignments: Vec<ReadAlignment>,
    ) -> Self {
        let inputs = reads
            .iter()
            .map(|r| (r.name.clone(), r.sequence.clone(), r.quality.clone()))
            .collect();
        let names: Vec<String> = reads.iter().map(|r| r.name.clone()).collect();
        let paths: Vec<std::path::PathBuf> = reads.iter().map(|r| r.path.clone()).collect();
        let labels = crate::ui::sequencing_results_page::read_labels(&names, &paths)
            .into_iter()
            .zip(paths)
            .collect();
        let editors = reads
            .into_iter()
            .map(|read| {
                let chromatogram = read.chromatogram.filter(|c| !c.base_positions.is_empty())?;
                Some(SequenceEditorState::from_read(
                    chromatogram,
                    read.sequence,
                    read.quality,
                    read.name,
                ))
            })
            .collect();
        let mut state = Self {
            reference_doc,
            reference_name,
            reads: alignments,
            inputs,
            labels,
            editors,
            selected_read: 0,
            selected: None,
            scroll_to_selected: false,
            goto: None,
            status: None,
            error: None,
        };
        state.select_read(0);
        state
    }

    pub fn select_read(&mut self, read: usize) {
        self.selected_read = read.min(self.reads.len().saturating_sub(1));
        let any = self
            .reads
            .get(self.selected_read)
            .is_some_and(|r| !r.diffs.is_empty());
        self.select(any.then_some(0));
    }

    pub fn select(&mut self, index: Option<usize>) {
        self.selected = index;
        self.scroll_to_selected = true;
        self.focus_trace();
    }

    /// Mueve la selección `delta` discrepancias, sin salirse de la lista.
    pub fn step(&mut self, delta: isize) {
        let len = self
            .reads
            .get(self.selected_read)
            .map_or(0, |r| r.diffs.len());
        if len == 0 {
            return;
        }
        let next = self
            .selected
            .map_or(0, |i| i.saturating_add_signed(delta).min(len - 1));
        self.select(Some(next));
    }

    /// Centra el electroferograma en la base de la lectura de la discrepancia.
    fn focus_trace(&mut self) {
        let (Some(ra), Some(Some(editor))) = (
            self.reads.get(self.selected_read),
            self.editors.get_mut(self.selected_read),
        ) else {
            return;
        };
        let Some(read_pos) = self
            .selected
            .and_then(|i| ra.diffs.get(i))
            .and_then(|d| d.read_pos)
        else {
            return;
        };
        let len = editor.document.data.sequence.residues.len();
        // `read_pos` indexa la lectura orientada; el cromatograma está en la original.
        let index = if ra.reverse {
            len.checked_sub(read_pos + 1)
        } else {
            Some(read_pos)
        };
        if let Some(index) = index.filter(|&i| i < len) {
            let view = &mut editor.document.view;
            view.select(index, index);
            view.caret = None;
            view.scroll_to = Some(index);
            view.scroll_center = true;
        }
    }

    /// Alinea la lectura elegida contra la construcción (sin cancelación: el
    /// presupuesto de celdas se comprueba antes).
    /// shortcut: se ejecuta en el hilo de la interfaz, mover a un trabajo si el presupuesto sube.
    pub fn verify_against(&self, construct: &Construct) -> Result<ReadAlignment, String> {
        let (name, sequence, quality) = self.inputs.get(self.selected_read).ok_or_else(|| {
            tr!("No reads to compare.", "No hay lecturas que comparar.").to_owned()
        })?;
        if !reference::fits_budget(sequence.len(), construct.residues.len()) {
            return Err(trf!(
                "The alignment is too large ({} × {} residues; limit of {} cells). Reduce the selection or align shorter sequences.",
                "El alineamiento es demasiado grande ({} × {} residuos; límite de {} celdas). Reduce la selección o alinea secuencias más cortas.",
                sequence.len(),
                construct.residues.len(),
                crate::analysis::alignment::MAX_DP_CELLS
            ));
        }
        align_read_cancellable(
            name,
            construct.residues,
            construct.circular,
            sequence,
            quality,
            true,
            &AtomicBool::new(false),
        )
        .ok_or_else(|| tr!("Cancelled.", "Cancelado.").to_owned())
    }

    /// Base de la referencia que el usuario pidió seleccionar en su documento.
    pub fn take_goto(&mut self) -> Option<(DocId, usize)> {
        self.goto.take().map(|pos| (self.reference_doc, pos))
    }
}

fn kind_label(diff: &Diff) -> &'static str {
    match diff.kind() {
        "insertion" => tr!("insertion", "inserción"),
        "deletion" => tr!("deletion", "deleción"),
        _ => tr!("substitution", "sustitución"),
    }
}

fn base(b: Option<u8>) -> String {
    b.filter(|&b| b != 0)
        .map_or_else(|| "–".to_owned(), |b| (b as char).to_string())
}

/// Dibuja la pestaña. Devuelve `true` al pedir cerrarla.
pub fn show(ui: &mut Ui, state: &mut ReadComparisonState, construct: Option<&Construct>) -> bool {
    let mut close = false;
    let p = palette(ui);

    ui.horizontal(|ui| {
        ui.heading(
            RichText::new(tr!("Comparison to reference", "Comparación con referencia"))
                .size(20.0)
                .color(p.fg),
        );
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if crate::ui::layout::svg_action(
                ui,
                crate::ui::icons::close(),
                tr!("Close tab", "Cerrar pestaña"),
            )
            .clicked()
            {
                close = true;
            }
        });
    });
    let Some(ra) = state.reads.get(state.selected_read) else {
        ui.weak(tr!("No reads to compare.", "No hay lecturas que comparar."));
        return close;
    };
    ui.add_space(spacing::SP_XS);
    ui.weak(trf!(
        "Reference: {} ({} bp)",
        "Referencia: {} ({} pb)",
        state.reference_name,
        ra.alignment.target.len()
    ));
    ui.add_space(spacing::SP_SM);

    let mut new_read = None;
    let mut new_diff = None;
    let mut step = 0isize;
    let mut export = false;
    let mut verify = false;

    egui::ScrollArea::vertical()
        .auto_shrink([false, false])
        .show(ui, |ui| {
            ui.set_max_width(ui.available_width());
            ui.spacing_mut().item_spacing.y = spacing::SP_SM;

            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = spacing::SP_SM;
                if state.reads.len() > 1 {
                    ui.label(tr!("Read", "Lectura"));
                    egui::ComboBox::from_id_salt("read_comparison_read")
                        .selected_text(label_of(&state.labels, state.selected_read, &ra.read_name))
                        .show_ui(ui, |ui| {
                            for (i, other) in state.reads.iter().enumerate() {
                                let mut response = ui.selectable_label(
                                    i == state.selected_read,
                                    label_of(&state.labels, i, &other.read_name),
                                );
                                if let Some((_, path)) = state.labels.get(i)
                                    && !path.as_os_str().is_empty()
                                {
                                    response = response.on_hover_text(path.display().to_string());
                                }
                                if response.clicked() {
                                    new_read = Some(i);
                                }
                            }
                        });
                } else {
                    ui.label(RichText::new(&ra.read_name).strong());
                }
            });

            let a = &ra.alignment;
            let orientation = if ra.reverse {
                tr!("reverse complement", "complemento inverso")
            } else {
                tr!("forward", "directa")
            };
            ui.label(format!(
                "{} · {} · {}",
                orientation,
                trf!("Identity {:.1} %", "Identidad {:.1} %", a.identity),
                trf!(
                    "Reference {}–{}",
                    "Referencia {}–{}",
                    a.target_start + 1,
                    a.target_end
                )
            ));
            if ra.trimmed != (0, ra.read_len) {
                ui.weak(trf!(
                    "Aligned read bases {}–{} of {} (low-quality ends trimmed)",
                    "Bases alineadas de la lectura {}–{} de {} (extremos de baja calidad recortados)",
                    ra.trimmed.0 + 1,
                    ra.trimmed.1,
                    ra.read_len
                ));
            }
            let (s, i, d) = (ra.substitutions(), ra.insertions(), ra.deletions());
            ui.weak(format!(
                "{} · {} · {}",
                trn!(
                    s,
                    "{s} substitution",
                    "{s} substitutions",
                    "{s} sustitución",
                    "{s} sustituciones"
                ),
                trn!(
                    i,
                    "{i} insertion",
                    "{i} insertions",
                    "{i} inserción",
                    "{i} inserciones"
                ),
                trn!(d, "{d} deletion", "{d} deletions", "{d} deleción", "{d} deleciones"),
            ));
            if ra.crosses_origin_possible {
                ui.add(
                    egui::Label::new(
                        RichText::new(tr!(
                            "The reference is circular; a read crossing the origin is not aligned across it.",
                            "La referencia es circular; una lectura que cruce el origen no se alinea a través del origen."
                        ))
                        .color(p.warning),
                    )
                    .wrap(),
                );
            }

            ui.add_space(spacing::SP_XS);
            section_header(ui, tr!("Discrepancies", "Discrepancias"));
            ui.horizontal_wrapped(|ui| {
                ui.spacing_mut().item_spacing.x = spacing::SP_SM;
                let n = ra.diffs.len();
                let at = state.selected;
                let previous = tr!("Previous", "Anterior");
                if action_button(ui, previous, ActionKind::Secondary, at.is_some_and(|i| i > 0))
                    .clicked()
                {
                    step = -1;
                }
                if action_button(
                    ui,
                    tr!("Next", "Siguiente"),
                    ActionKind::Secondary,
                    n > 0 && at.is_none_or(|i| i + 1 < n),
                )
                .clicked()
                {
                    step = 1;
                }
                if action_button(
                    ui,
                    tr!("Select in reference", "Seleccionar en la referencia"),
                    ActionKind::Secondary,
                    at.is_some(),
                )
                .clicked()
                    && let Some(diff) = at.and_then(|i| ra.diffs.get(i))
                {
                    state.goto = Some(diff.ref_pos);
                }
                let csv = tr!("Export discrepancies (CSV)…", "Exportar discrepancias (CSV)…");
                if action_button(ui, csv, ActionKind::Secondary, n > 0).clicked() {
                    export = true;
                }
                let verify_label = tr!(
                    "Verify against this construct…",
                    "Verificar contra esta construcción…"
                );
                let hint = construct.map_or(
                    tr!(
                        "Open a nucleotide document first.",
                        "Abre antes un documento de nucleótidos."
                    ),
                    |_| {
                        tr!(
                            "Align this read to the open construct and export the report.",
                            "Alinea esta lectura con la construcción abierta y exporta el informe."
                        )
                    },
                );
                if action_button(ui, verify_label, ActionKind::Secondary, construct.is_some())
                    .on_hover_text(hint)
                    .on_disabled_hover_text(hint)
                    .clicked()
                {
                    verify = true;
                }
                if let Some(i) = at {
                    ui.weak(format!("{} / {}", i + 1, n));
                }
            });

            if ra.diffs.is_empty() {
                ui.weak(tr!(
                    "No discrepancies over the aligned range.",
                    "Sin discrepancias en el rango alineado."
                ));
            } else {
                egui::ScrollArea::vertical()
                    .id_salt("read_comparison_diffs")
                    .max_height(LIST_HEIGHT)
                    .auto_shrink([false, true])
                    .show(ui, |ui| {
                        egui::Grid::new("read_comparison_grid")
                            .striped(true)
                            .num_columns(5)
                            .spacing([spacing::SP_LG, spacing::SP_XS])
                            .show(ui, |ui| {
                                for title in [
                                    tr!("Position", "Posición"),
                                    tr!("Reference", "Referencia"),
                                    tr!("Read", "Lectura"),
                                    tr!("Quality", "Calidad"),
                                    tr!("Type", "Tipo"),
                                ] {
                                    ui.label(RichText::new(title).color(p.fg_muted));
                                }
                                ui.end_row();
                                for (i, diff) in ra.diffs.iter().enumerate() {
                                    let selected = state.selected == Some(i);
                                    let response = ui
                                        .selectable_label(selected, (diff.ref_pos + 1).to_string());
                                    if response.clicked() {
                                        new_diff = Some(i);
                                    }
                                    if selected && state.scroll_to_selected {
                                        response.scroll_to_me(None);
                                    }
                                    ui.monospace(base(Some(diff.ref_base)));
                                    ui.monospace(base(diff.read_base));
                                    ui.label(
                                        diff.quality
                                            .map_or_else(String::new, |q| trf!("Q{}", "Q{}", q)),
                                    );
                                    ui.label(kind_label(diff));
                                    ui.end_row();
                                }
                            });
                    });
            }

            ui.add_space(spacing::SP_XS);
            section_header(ui, tr!("Alignment", "Alineamiento"));
            ui.allocate_ui(egui::vec2(ui.available_width(), VIEWER_HEIGHT), |ui| {
                show_alignment_viewer(ui, &ra.alignment, 0);
            });

            ui.add_space(spacing::SP_XS);
            section_header(ui, tr!("Chromatogram", "Electroferograma"));
            if let Some(Some(editor)) = state.editors.get_mut(state.selected_read) {
                egui::Frame::new()
                    .fill(p.surface)
                    .stroke(egui::Stroke::new(1.0, p.border))
                    .corner_radius(4.0)
                    .inner_margin(spacing::SP_SM)
                    .show(ui, |ui| {
                        ui.set_max_width(ui.available_width());
                        ui.set_height(TRACE_HEIGHT);
                        sequence_editor::show(ui, editor);
                    });
            } else {
                ui.weak(tr!(
                    "This read has no electropherogram.",
                    "Esta lectura no tiene electroferograma."
                ));
            }

            if let Some(status) = &state.status {
                ui.weak(status);
            }
            if let Some(error) = &state.error {
                ui.colored_label(p.danger, error);
            }
        });

    state.scroll_to_selected = false;
    if let Some(read) = new_read {
        state.select_read(read);
    }
    if let Some(i) = new_diff {
        state.select(Some(i));
    }
    if step != 0 {
        state.step(step);
    }
    if verify && let Some(construct) = construct {
        match state.verify_against(construct) {
            Ok(ra) => {
                let csv = diffs_to_csv(&ra);
                let stem = format!("{}_vs_{}", ra.read_name, construct.name);
                export_text(
                    tr!(
                        "Verify against construct",
                        "Verificar contra la construcción"
                    ),
                    &stem,
                    "verification",
                    "csv",
                    "CSV",
                    &["csv"],
                    &csv,
                    &mut state.status,
                    &mut state.error,
                );
            }
            Err(error) => state.error = Some(error),
        }
    }
    if export && let Some(ra) = state.reads.get(state.selected_read) {
        let csv = diffs_to_csv(ra);
        let stem = format!("{}_discrepancies", ra.read_name);
        export_text(
            tr!("Export discrepancies", "Exportar discrepancias"),
            &stem,
            "discrepancies",
            "csv",
            "CSV",
            &["csv"],
            &csv,
            &mut state.status,
            &mut state.error,
        );
    }
    close
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::sequencing::reference::align_read;

    pub(crate) const REFERENCE: &str = "AAAACCCCGGGGTTTTAAAACCCC";

    /// Lectura con dos sustituciones (posiciones 0-based 6 y 10 de la referencia).
    pub(crate) fn two_diff_state() -> ReadComparisonState {
        let mut read: Vec<u8> = REFERENCE.as_bytes()[4..20].to_vec();
        read[2] = b'A';
        read[6] = b'A';
        let read = String::from_utf8(read).unwrap();
        let ra = align_read("read1", REFERENCE, false, &read, &[30; 16], true);
        assert_eq!(ra.diffs.len(), 2);
        let view = SequencingReadView {
            name: "read1".to_owned(),
            path: Default::default(),
            sequence: read,
            quality: vec![30; 16],
            chromatogram: None,
        };
        ReadComparisonState::new(DocId(1), "ref".to_owned(), vec![view], vec![ra])
    }

    #[test]
    fn next_and_previous_move_the_selection() {
        let mut state = two_diff_state();
        assert_eq!(state.selected, Some(0));
        state.step(1);
        assert_eq!(state.selected, Some(1));
        state.step(1);
        assert_eq!(state.selected, Some(1), "no pasa del final");
        state.step(-1);
        assert_eq!(state.selected, Some(0));
    }

    #[test]
    fn csv_lists_both_discrepancies() {
        let state = two_diff_state();
        let csv = diffs_to_csv(&state.reads[0]);
        assert_eq!(csv.lines().count(), 3);
        assert!(csv.contains("7,C,3,A,30,substitution"));
        assert!(csv.contains("11,G,7,A,30,substitution"));
    }

    use egui_kittest::kittest::{NodeT, Queryable};

    fn harness_disabled(construct: Option<Construct<'static>>) -> bool {
        let mut state = two_diff_state();
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(900.0, 700.0))
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui(move |ui| {
                show(ui, &mut state, construct.as_ref());
            });
        harness.run();
        harness
            .get_by_label("Verify against this construct…")
            .accesskit_node()
            .is_disabled()
    }

    fn shows_trimmed_range(trimmed: Option<(usize, usize)>) -> bool {
        let mut state = two_diff_state();
        if let Some(trimmed) = trimmed {
            state.reads[0].trimmed = trimmed;
        }
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(900.0, 700.0))
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui(move |ui| {
                show(ui, &mut state, None);
            });
        harness.run();
        harness
            .query_by_label_contains("Aligned read bases")
            .is_some()
    }

    #[test]
    fn trimmed_range_is_shown() {
        assert!(shows_trimmed_range(Some((2, 14))));
    }

    #[test]
    fn untrimmed_read_shows_no_range() {
        assert!(!shows_trimmed_range(None));
    }

    fn construct_with_one_change() -> String {
        let mut c = REFERENCE.as_bytes().to_vec();
        c[6] = b'A';
        String::from_utf8(c).unwrap()
    }

    #[test]
    fn verify_against_active_document_reports_one_substitution() {
        let state = two_diff_state();
        let residues = construct_with_one_change();
        let construct = Construct {
            name: "construct",
            residues: &residues,
            circular: false,
        };
        let ra = state.verify_against(&construct).unwrap();
        assert_eq!(ra.diffs.len(), 1);
        assert_eq!(ra.substitutions(), 1);
        assert!(diffs_to_csv(&ra).contains("11,G,7,A,30,substitution"));
    }

    #[test]
    fn verify_is_disabled_without_a_nucleotide_document() {
        assert!(harness_disabled(None));
        let enabled = harness_disabled(Some(Construct {
            name: "c",
            residues: REFERENCE,
            circular: false,
        }));
        assert!(!enabled);
    }

    #[test]
    fn verify_respects_the_budget_check() {
        let state = two_diff_state();
        let huge = "A".repeat(3_000_000);
        let construct = Construct {
            name: "huge",
            residues: &huge,
            circular: false,
        };
        assert!(state.verify_against(&construct).is_err());
    }
}
