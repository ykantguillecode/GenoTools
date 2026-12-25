//! Diálogo modal que lista las guías SpCas9 de un documento y anota las elegidas.

use eframe::egui;

use crate::analysis::crispr::{Efficiency, Guide, find_guides, guide_feature};
use crate::model::{Feature, Sequence, Span};
use crate::ui::theme::spacing;
use crate::ui::window_frame::{DialogResponse, WindowFrame};

pub struct CrisprDialogState {
    pub open: bool,
    pub only_selection: bool,
    pub min_gc: f32,
    pub max_gc: f32,
    pub unique_only: bool,
    /// Cada guía con si cabe entera en la selección que había al abrir.
    pub guides: Vec<(Guide, bool)>,
    has_selection: bool,
    len: usize,
}

impl Default for CrisprDialogState {
    fn default() -> Self {
        Self {
            open: false,
            only_selection: false,
            min_gc: 40.0,
            max_gc: 80.0,
            unique_only: false,
            guides: Vec::new(),
            has_selection: false,
            len: 0,
        }
    }
}

impl CrisprDialogState {
    pub fn open_for(&mut self, sequence: &Sequence, selection: Option<Span>) {
        let n = sequence.len();
        let guides = find_guides(sequence)
            .into_iter()
            .map(|g| {
                let inside = selection.is_some_and(|s| g.within(s, n));
                (g, inside)
            })
            .collect();
        *self = Self {
            open: true,
            only_selection: selection.is_some(),
            guides,
            has_selection: selection.is_some(),
            len: sequence.len(),
            ..Self::default()
        };
    }

    fn visible(&self) -> impl Iterator<Item = &Guide> {
        self.guides
            .iter()
            .filter(|(g, inside)| {
                (!self.only_selection || *inside)
                    && g.gc >= self.min_gc
                    && g.gc <= self.max_gc
                    && (!self.unique_only || g.seed_hits == 0)
            })
            .map(|(g, _)| g)
    }

    fn features(&self) -> Vec<Feature> {
        self.visible()
            .enumerate()
            .map(|(i, g)| guide_feature(g, &format!("sgRNA {}", i + 1), self.len))
            .collect()
    }
}

fn efficiency_text(e: Efficiency) -> String {
    format!("{:.0}", e.score * 100.0)
}

/// Devuelve las features a anotar cuando el usuario acepta.
pub fn show(ctx: &egui::Context, state: &mut CrisprDialogState) -> Option<Vec<Feature>> {
    if !state.open {
        return None;
    }
    let width = (ctx.content_rect().width() - 40.0).clamp(380.0, 620.0);
    let mut accepted = None;
    let response: DialogResponse<()> = WindowFrame::show_modal(
        ctx,
        egui::Id::NULL.with("crispr_dialog"),
        tr!("CRISPR guides (SpCas9, NGG)", "Guías CRISPR (SpCas9, NGG)"),
        width,
        |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.add_enabled(
                    state.has_selection,
                    egui::Checkbox::new(
                        &mut state.only_selection,
                        tr!("Only in selection", "Solo en la selección"),
                    ),
                );
                ui.checkbox(
                    &mut state.unique_only,
                    tr!("Only unique seeds", "Solo semillas únicas"),
                );
            });
            ui.horizontal_wrapped(|ui| {
                ui.label(tr!("GC % from", "GC % desde"));
                ui.add(egui::DragValue::new(&mut state.min_gc).range(0.0..=100.0));
                ui.label(tr!("to", "hasta"));
                ui.add(egui::DragValue::new(&mut state.max_gc).range(0.0..=100.0));
            });
            ui.weak(tr!(
                "Efficiency: Doench 2014 Rule Set 1 (0-100 %); \"—\" when the 30-nt context is incomplete.",
                "Eficiencia: Doench 2014 Rule Set 1 (0-100 %); «—» si falta contexto de 30 nt."
            ));
            ui.add_space(spacing::SP_SM);
            let shown = state.visible().count();
            if shown == 0 {
                ui.weak(tr!("No guides match.", "Ninguna guía coincide."));
            }
            egui::ScrollArea::vertical()
                .max_height(300.0)
                .show(ui, |ui| {
                    egui::Grid::new("crispr_guides")
                        .striped(true)
                        .show(ui, |ui| {
                            for h in [
                                tr!("Position", "Posición"),
                                tr!("Strand", "Hebra"),
                                tr!("Guide", "Guía"),
                                "PAM",
                                "GC %",
                                tr!("Eff. %", "Efic. %"),
                                tr!("Sites", "Sitios"),
                            ] {
                                ui.strong(h);
                            }
                            ui.end_row();
                            for g in state.visible() {
                                ui.label((g.start + 1).to_string());
                                ui.label(g.strand.symbol());
                                ui.monospace(&g.guide);
                                ui.monospace(&g.pam);
                                ui.label(format!("{:.0}", g.gc));
                                ui.label(g.efficiency.map_or("—".to_owned(), efficiency_text));
                                ui.label((g.seed_hits + 1).to_string());
                                ui.end_row();
                            }
                        });
                });
            ui.separator();
            ui.add_space(spacing::SP_SM);
            ui.horizontal(|ui| {
                ui.add_enabled_ui(shown > 0, |ui| {
                    if crate::ui::layout::primary_action(
                        ui,
                        &trn!(
                            shown,
                            "Annotate {} guide",
                            "Annotate {} guides",
                            "Anotar {} guía",
                            "Anotar {} guías",
                            shown
                        ),
                    ) {
                        accepted = Some(state.features());
                    }
                });
                if ui.button(tr!("Close", "Cerrar")).clicked() {
                    state.open = false;
                }
            });
        },
    );
    if response.close_requested || accepted.is_some() {
        state.open = false;
    }
    accepted
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::SeqKind;
    use crate::ui::seqview::Document;
    use egui_kittest::kittest::Queryable;

    /// GC bajo (A/T) y alto (G/C) con PAM AGG, en hebra superior.
    fn sequence() -> Sequence {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = format!("{}AGG{}CGG", "AT".repeat(10), "GC".repeat(10));
        seq
    }

    fn harness(state: CrisprDialogState) -> egui_kittest::Harness<'static, CrisprDialogState> {
        egui_kittest::Harness::builder()
            .with_size(egui::vec2(700.0, 600.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, state: &mut CrisprDialogState| {
                    let _ = show(ui.ctx(), state);
                },
                state,
            )
    }

    #[test]
    fn the_dialog_filters_guides_by_gc() {
        let mut state = CrisprDialogState::default();
        state.open_for(&sequence(), None);
        assert_eq!(
            state.visible().count(),
            0,
            "default 40-80 hides GC 0 and 100"
        );
        state.min_gc = 0.0;
        state.max_gc = 100.0;
        assert!(state.visible().count() >= 2);
        state.min_gc = 90.0;
        state.max_gc = 100.0;
        assert_eq!(state.visible().count(), 1);
        state.min_gc = 0.0;
        state.max_gc = 10.0;
        assert!(state.visible().all(|g| g.gc <= 10.0));
        state.min_gc = 0.0;
        state.max_gc = 100.0;
        assert_eq!(state.features()[0].name, "sgRNA 1");
    }

    #[test]
    fn adding_guides_annotates_the_document_once() {
        let mut document = Document::new(sequence());
        let mut state = CrisprDialogState::default();
        state.open_for(&document.data.sequence, None);
        state.min_gc = 0.0;
        state.max_gc = 100.0;
        let features = state.features();
        assert!(!features.is_empty());
        let before = document.data.sequence.features.len();
        for f in features.iter().cloned() {
            assert!(document.add_annotation(f));
        }
        assert_eq!(
            document.data.sequence.features.len(),
            before + features.len()
        );
        assert!(!document.add_annotation(features[0].clone()));
        assert_eq!(
            document.data.sequence.features.len(),
            before + features.len()
        );
    }

    #[test]
    fn added_guides_can_be_undone() {
        let mut document = Document::new(sequence());
        let mut state = CrisprDialogState::default();
        state.open_for(&document.data.sequence, None);
        state.min_gc = 0.0;
        state.max_gc = 100.0;
        let before = document.data.sequence.features.clone();
        for f in state.features() {
            document.add_annotation(f);
        }
        assert_ne!(document.data.sequence.features, before);
        while document.data.sequence.features != before {
            let n = document.data.sequence.features.len();
            document.undo();
            assert!(document.data.sequence.features.len() < n);
        }
    }

    #[test]
    fn crispr_dialog_switches_to_spanish() {
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        let mut state = CrisprDialogState::default();
        state.open_for(&sequence(), None);
        let mut harness = harness(state);
        harness.run();
        harness.get_by_label_contains("Eficiencia: Doench 2014");
        harness.get_by_label("Posición");
        crate::i18n::set_lang(crate::i18n::Lang::En);
    }

    #[test]
    fn the_score_replaces_the_no_score_notice() {
        crate::i18n::set_lang(crate::i18n::Lang::En);
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "CTGAAGAAAAACACGGCAGCAGCAGGGAGT".to_owned();
        let mut state = CrisprDialogState::default();
        state.open_for(&seq, None);
        state.min_gc = 0.0;
        state.max_gc = 100.0;
        let g = state
            .guides
            .iter()
            .find(|(g, _)| g.start == 4)
            .map(|(g, _)| g.clone())
            .unwrap();
        let expected = efficiency_text(g.efficiency.expect("30-nt context"));
        assert_eq!(expected, "78");
        let mut harness = harness(state);
        harness.run();
        harness.get_by_label_contains("Efficiency: Doench 2014");
        assert!(
            harness
                .query_by_label_contains("No efficiency score")
                .is_none()
        );
        harness.get_by_label("Eff. %");
        harness.get_by_label(&expected);
        // las guías sin contexto (bordes de la secuencia lineal) muestran «—»
        assert!(harness.get_all_by_label("—").count() >= 1);
    }
}
