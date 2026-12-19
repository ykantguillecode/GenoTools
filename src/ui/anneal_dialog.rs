//! Diálogo modal para anillar dos oligos en un fragmento bicatenario.

use eframe::egui::{self, RichText};

use crate::analysis::cloning::anneal_oligos::{MIN_OVERLAP, anneal_oligos};
use crate::analysis::cloning::ends::DsFragment;
use crate::analysis::iupac::complement;
use crate::model::primer::Primer;
use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame::{DialogResponse, WindowFrame};

#[derive(Default)]
pub struct AnnealDialogState {
    pub open: bool,
    pub top: String,
    pub bottom: String,
}

impl AnnealDialogState {
    pub fn open(&mut self) {
        *self = Self {
            open: true,
            ..Self::default()
        };
    }
}

/// Campo de oligo con selector de primer del documento activo (si lo hay).
fn oligo_field(ui: &mut egui::Ui, label: &str, text: &mut String, primers: &[Primer], id: &str) {
    ui.label(label);
    ui.horizontal(|ui| {
        ui.add(
            egui::TextEdit::singleline(text)
                .font(egui::TextStyle::Monospace)
                .desired_width(300.0),
        );
        if !primers.is_empty() {
            egui::ComboBox::from_id_salt(id)
                .selected_text(tr!("Primer…", "Primer…"))
                .show_ui(ui, |ui| {
                    for primer in primers {
                        if ui.selectable_label(false, &primer.name).clicked() {
                            *text = primer.sequence.clone();
                        }
                    }
                });
        }
    });
}

/// Devuelve el fragmento cuando se pulsa Crear.
pub fn show(
    ctx: &egui::Context,
    state: &mut AnnealDialogState,
    primers: &[Primer],
) -> Option<DsFragment> {
    if !state.open {
        return None;
    }
    let mut result = None;
    let width = (ctx.content_rect().width() - 40.0).clamp(360.0, 500.0);

    let response: DialogResponse<()> = WindowFrame::show_modal(
        ctx,
        egui::Id::NULL.with("anneal_dialog"),
        tr!("Anneal two oligos", "Anillar dos oligos"),
        width,
        |ui| {
            oligo_field(
                ui,
                tr!("Top oligo (5'→3')", "Oligo superior (5'→3')"),
                &mut state.top,
                primers,
                "anneal_top_primer",
            );
            ui.add_space(spacing::SP_SM);
            oligo_field(
                ui,
                tr!("Bottom oligo (5'→3')", "Oligo inferior (5'→3')"),
                &mut state.bottom,
                primers,
                "anneal_bottom_primer",
            );
            ui.add_space(spacing::SP_MD);

            let outcome = anneal_oligos(&state.top, &state.bottom);
            match &outcome {
                Ok(f) => {
                    let top_seq = &f.residues[f.top.clone()];
                    let bottom_seq: String = f.residues[f.bottom.clone()]
                        .chars()
                        .map(|c| complement(c, false))
                        .collect();
                    let line = |pad: usize, s: &str| format!("{}{s}", " ".repeat(pad));
                    ui.label(
                        RichText::new(format!(
                            "5' {}\n3' {}",
                            line(f.top.start, top_seq),
                            line(f.bottom.start, &bottom_seq)
                        ))
                        .monospace(),
                    );
                    ui.label(trf!(
                        "Ends: {} / {}",
                        "Extremos: {} / {}",
                        f.five_end().label(),
                        f.three_end().label()
                    ));
                    ui.label(
                        RichText::new(tr!(
                            "Documents store both strands: the single-stranded overhangs are marked as features.",
                            "Los documentos guardan ambas hebras: los voladizos de hebra sencilla se marcan como features."
                        ))
                        .color(palette(ui).warning),
                    );
                }
                Err(message) if !state.top.trim().is_empty() || !state.bottom.trim().is_empty() => {
                    ui.label(RichText::new(message).color(palette(ui).warning));
                }
                Err(_) => {
                    ui.weak(trf!(
                        "Enter both oligos (at least {} complementary nt).",
                        "Introduce los dos oligos (al menos {} nt complementarios).",
                        MIN_OVERLAP
                    ));
                }
            }

            ui.add_space(spacing::SP_MD);
            ui.separator();
            ui.add_space(spacing::SP_SM);
            let reason = outcome.as_ref().err().map(|_| {
                tr!(
                    "Enter two oligos that anneal.",
                    "Introduce dos oligos que se anillen."
                )
            });
            let (clicked, secondary) = crate::ui::layout::action_bar(
                ui,
                tr!("Create", "Crear"),
                reason,
                &[tr!("Cancel", "Cancelar")],
            );
            if clicked && let Ok(f) = outcome {
                result = Some(f);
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::cloning::anneal_oligos::annealed_sequence;
    use crate::model::{SeqKind, Topology};
    use egui_kittest::kittest::Queryable;

    #[test]
    fn anneal_dialog_creates_a_linear_dna_document() {
        let mut state = AnnealDialogState::default();
        state.open();
        state.top = "GATCAAAGGG".to_owned();
        state.bottom = "GATCCCCTTT".to_owned();
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(700.0, 600.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, (state, out): &mut (AnnealDialogState, Option<DsFragment>)| {
                    if let Some(f) = show(ui.ctx(), state, &[]) {
                        *out = Some(f);
                    }
                },
                (state, None),
            );
        harness.run();
        harness.get_by_label_contains("Documents store both strands");

        crate::i18n::set_lang(crate::i18n::Lang::Es);
        harness.run();
        harness.get_by_label_contains("Los documentos guardan ambas hebras");
        harness.get_by_label("Crear");
        crate::i18n::set_lang(crate::i18n::Lang::En);
        harness.run();

        harness.get_by_label("Create").click();
        harness.run();
        let (state, out) = harness.state();
        assert!(!state.open);
        let seq = annealed_sequence(out.as_ref().expect("fragmento"), "annealed");
        assert_eq!(seq.kind, SeqKind::Dna);
        assert_eq!(seq.topology, Topology::Linear);
        assert_eq!(seq.residues, "GATCAAAGGGGATC");
        assert_eq!(seq.features.len(), 2);
    }
}
