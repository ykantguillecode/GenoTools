//! Diálogo modal que lista el marco de lectura de cada pareja de partes de una fusión.

use eframe::egui::{self, RichText};

use crate::analysis::fusion::{FramePair, check_frames};
use crate::model::Sequence;
use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame::{DialogResponse, WindowFrame};

#[derive(Default)]
pub struct FusionDialogState {
    pub open: bool,
    pub pairs: Vec<FramePair>,
}

impl FusionDialogState {
    pub fn open_for(&mut self, sequence: &Sequence) {
        *self = Self {
            open: true,
            pairs: check_frames(sequence),
        };
    }
}

pub fn show(ctx: &egui::Context, state: &mut FusionDialogState) {
    if !state.open {
        return;
    }
    let width = (ctx.content_rect().width() - 40.0).clamp(360.0, 520.0);
    let response: DialogResponse<()> = WindowFrame::show_modal(
        ctx,
        egui::Id::NULL.with("fusion_dialog"),
        tr!("Reading frames of fusions", "Marcos de lectura de fusiones"),
        width,
        |ui| {
            if state.pairs.is_empty() {
                ui.weak(tr!(
                    "No consecutive CDS, mat_peptide or sig_peptide features on the same strand.",
                    "No hay features CDS, mat_peptide o sig_peptide consecutivas en la misma hebra."
                ));
            }
            for pair in &state.pairs {
                ui.horizontal_wrapped(|ui| {
                    ui.label(format!("{} → {}", pair.upstream, pair.downstream));
                    let (text, color) = if pair.offset == 0 {
                        (tr!("in frame", "en marco").to_owned(), palette(ui).success)
                    } else {
                        (
                            trn!(
                                pair.offset,
                                "out of frame by {} base",
                                "out of frame by {} bases",
                                "fuera de marco por {} base",
                                "fuera de marco por {} bases",
                                pair.offset
                            ),
                            palette(ui).danger,
                        )
                    };
                    ui.label(RichText::new(text).color(color));
                });
                if pair.overlap > 0 {
                    ui.label(
                        RichText::new(trn!(
                            pair.overlap,
                            "The parts overlap by {} base.",
                            "The parts overlap by {} bases.",
                            "Las partes solapan {} base.",
                            "Las partes solapan {} bases.",
                            pair.overlap
                        ))
                        .color(palette(ui).danger),
                    );
                }
                if let Some(codon) = pair.stop_before {
                    ui.label(
                        RichText::new(trf!(
                            "Stop codon at codon {} of {}.",
                            "Codón de stop en el codón {} de {}.",
                            codon + 1,
                            pair.upstream
                        ))
                        .color(palette(ui).danger),
                    );
                }
                ui.add_space(spacing::SP_SM);
            }
            ui.separator();
            ui.add_space(spacing::SP_SM);
            if crate::ui::layout::primary_action(ui, tr!("Close", "Cerrar")) {
                state.open = false;
            }
        },
    );
    if response.close_requested {
        state.open = false;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{Feature, SeqKind, Strand};
    use egui_kittest::kittest::Queryable;

    fn part(name: &str, range: std::ops::Range<usize>) -> Feature {
        Feature {
            name: name.into(),
            kind: "CDS".into(),
            strand: Strand::Forward,
            ranges: vec![range],
            qualifiers: Vec::new(),
        }
    }

    #[test]
    fn fusion_dialog_lists_each_pair() {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "GCT".repeat(10);
        seq.features = vec![part("a", 0..9), part("b", 9..18), part("c", 19..28)];
        let mut state = FusionDialogState::default();
        state.open_for(&seq);
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(700.0, 600.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, state: &mut FusionDialogState| show(ui.ctx(), state),
                state,
            );
        harness.run();
        harness.get_by_label_contains("a → b");
        harness.get_by_label("in frame");
        harness.get_by_label_contains("b → c");
        harness.get_by_label("out of frame by 1 base");
        harness.get_all_by_label("Close").last().unwrap().click();
        harness.run();
        assert!(!harness.state().open);
    }
}
