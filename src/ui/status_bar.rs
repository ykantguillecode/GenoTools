//! Barra de estado inferior: selección, GC y Tm.

use eframe::egui::{self, Color32};

use crate::analysis::tm;
use crate::model::{SeqKind, Sequence};
use crate::ui::seqview::{SeqViewState, TM_MAX_LEN, TM_MIN_LEN};

pub fn show(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState) {
    egui::Panel::bottom("seq_status")
        .frame(egui::Frame::side_top_panel(ui.style()).fill(Color32::TRANSPARENT))
        .show(ui, |ui| {
            ui.add_space(2.0);

            match view.selection() {
                Some((lo, hi)) => {
                    let n = hi - lo + 1;
                    let mut text = format!(
                        "Selected: {}..{} ({} {})",
                        lo + 1,
                        hi + 1,
                        n,
                        seq.kind.unit()
                    );

                    if seq.kind != SeqKind::Protein {
                        let selected = &seq.residues[lo..=hi];
                        let gc = selected
                            .bytes()
                            .filter(|c| matches!(c, b'G' | b'C' | b'g' | b'c'))
                            .count();

                        text.push_str(&format!(
                            " · GC {:.1}%",
                            gc as f64 * 100.0 / n as f64
                        ));

                        // El modelo implementado es de ADN, no de dúplex de ARN.
                        if seq.kind == SeqKind::Dna
                            && (TM_MIN_LEN..=TM_MAX_LEN).contains(&n)
                        {
                            if let Some(t) = tm::tm(selected, &view.reaction) {
                                text.push_str(&format!(" · Tm {t:.1} °C"));
                            }
                        }
                    }

                    ui.label(text);
                }
                None => {
                    ui.weak(
                        "Clic o arrastra para seleccionar · Ctrl+A todo · \
                         Ctrl+C copiar · Esc quitar",
                    );
                }
            }

            ui.add_space(2.0);
        });
}