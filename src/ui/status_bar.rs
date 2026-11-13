//! Barra de estado: selección, GC y Tm.

use eframe::egui::{self, Color32};

use crate::analysis::tm::{self, TmParams};
use crate::model::{SeqKind, Sequence};
use crate::ui::seqview::{SeqViewState, TM_MAX_LEN, TM_MIN_LEN};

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

            let mut text = format!(
                "Selected: {}..{} ({} {})",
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
                    && let Some(temperature) =
                        tm::tm(selected, reaction).filter(|value| value.is_finite())
                {
                    text.push_str(&format!(" · Tm {temperature:.1} °C",));
                }
            }

            ui.label(text);
        }

        None => {
            ui.weak(
                "Clic o arrastra para seleccionar · \
             Ctrl+A todo · Ctrl+C copiar · Esc quitar",
            );
        }
    }

    ui.add_space(2.0);
}

/// Backward-compatible wrapper that creates its own Panel::bottom.
/// Deprecated: use show_contents inside a root panel instead.
pub fn show(ui: &mut egui::Ui, sequence: &Sequence, view: &SeqViewState, reaction: &TmParams) {
    egui::Panel::bottom("seq_status")
        .frame(egui::Frame::side_top_panel(ui.style()).fill(Color32::TRANSPARENT))
        .show(ui, |ui| {
            show_contents(ui, sequence, view, reaction);
        });
}
