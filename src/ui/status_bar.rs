//! Barra de estado: selección, GC y Tm.

use eframe::egui::{self, Color32};

use crate::analysis::tm::{self, TmParams};
use crate::model::{SeqKind, Sequence};
use crate::ui::seqview::{SeqViewState, TM_MAX_LEN, TM_MIN_LEN};
use crate::ui::shortcuts;

/// Render the status bar content (without Panel::bottom).
/// Call this inside a root Panel::bottom for proper layout.
pub fn show_contents(
    ui: &mut egui::Ui,
    sequence: &Sequence,
    view: &SeqViewState,
    reaction: &TmParams,
) {
    ui.add_space(2.0);

    let selection = view.selection().and_then(|(lo, hi)| {
        sequence
            .residues
            .get(lo..=hi)
            .map(|selected| (lo, hi, selected))
    });

    match selection {
        Some((lo, hi, selected)) => {
            let length = hi - lo + 1;

            let mut text = trf!(
                "Selection: {}..{} ({} {})",
                "Selección: {}..{} ({} {})",
                lo + 1,
                hi + 1,
                length,
                sequence.kind.unit(),
            );

            if sequence.kind != SeqKind::Protein {
                let gc = selected
                    .bytes()
                    .filter(|base| matches!(base, b'G' | b'C' | b'g' | b'c'))
                    .count();

                text.push_str(&format!(" · GC {:.1}%", gc as f64 * 100.0 / length as f64,));

                if sequence.kind == SeqKind::Dna
                    && (TM_MIN_LEN..=TM_MAX_LEN).contains(&length)
                    && let Some(thermo) =
                        tm::thermo(selected, reaction).filter(|value| value.tm.is_finite())
                {
                    text.push_str(&format!(" · Tm {:.1} °C", thermo.tm));
                    if thermo.self_complementary {
                        text.push_str(tr!(" · self-complementary", " · autocomplementaria"));
                    }
                }
            }

            ui.label(text);
        }

        None => {
            ui.weak(selection_hint(ui.ctx()));
        }
    }

    ui.add_space(2.0);
}

/// Panel raíz de estado; debe llamarse antes del CentralPanel.
pub fn show(ui: &mut egui::Ui, sequence: &Sequence, view: &SeqViewState, reaction: &TmParams) {
    egui::Panel::bottom("seq_status")
        .frame(egui::Frame::side_top_panel(ui.style()).fill(Color32::TRANSPARENT))
        .show(ui, |ui| {
            show_contents(ui, sequence, view, reaction);
        });
}

fn selection_hint(ctx: &egui::Context) -> String {
    trf!(
        "Click or drag to select · {} all · {} copy · Esc clear",
        "Clic o arrastra para seleccionar · {} todo · {} copiar · Esc quitar",
        ctx.format_shortcut(&shortcuts::SELECT_ALL),
        ctx.format_shortcut(&shortcuts::COPY),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use eframe::egui::os::OperatingSystem;
    use egui_kittest::{Harness, kittest::Queryable};

    #[test]
    fn hint_uses_the_shortcuts_of_the_operating_system() {
        let hint = |os| {
            let mut harness = Harness::builder()
                .with_size(egui::vec2(800.0, 100.0))
                .with_os(os)
                .with_context_setup(crate::ui::fonts::setup)
                .build_ui(|ui| {
                    show_contents(
                        ui,
                        &Sequence::new_empty(SeqKind::Dna),
                        &SeqViewState::new(&Sequence::new_empty(SeqKind::Dna)),
                        &TmParams::default(),
                    );
                });
            harness.run();
            harness
        };

        let nix = hint(OperatingSystem::Nix);
        nix.get_by_label_contains("Ctrl+A all · Ctrl+C copy");

        let mac = hint(OperatingSystem::Mac);
        mac.get_by_label_contains("⌘A all · ⌘C copy");
        assert!(mac.query_by_label_contains("Ctrl").is_none());
    }

    #[test]
    fn status_bar_switches_to_spanish() {
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        let ctx = egui::Context::default();
        assert!(selection_hint(&ctx).starts_with("Clic o arrastra"));
        assert_eq!(crate::ui::display_panel::display_label(), "Visualización");
    }
}
