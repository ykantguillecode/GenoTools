//! Barra de búsqueda flotante (Ctrl+F), junto al selector de pestañas.

use eframe::egui::{self, Pos2, vec2};

use crate::search::Mode;
use crate::ui::seqview::Document;

pub fn show(ui: &mut egui::Ui, doc: &mut Document, origin: Pos2) {
    if ui.input(|i| i.modifiers.command && i.key_pressed(egui::Key::F)) {
        doc.search.open = true;
        doc.search.focus = true;
    }
    if !doc.search.open {
        return;
    }

    // Recalcular resultados cuando hace falta (y no hay un análisis pendiente).
    if doc.search.dirty && doc.pending.is_none() {
        let from = doc
            .view
            .selection()
            .map(|s| s.0)
            .or(doc.view.caret)
            .unwrap_or(0);
        doc.search.refresh(&doc.seq, &doc.view.digest, from);
        if doc.search.jump {
            doc.search.jump = false;
            if let Some(i) = doc.search.current {
                doc.goto_hit(i);
            }
        }
    }

    let ctx = ui.ctx().clone();
    let id = ui.make_persistent_id("search_bar");
    let (mut close, mut changed) = (false, false);
    let mut step: Option<bool> = None;

    egui::Area::new(id)
        .order(egui::Order::Foreground)
        .fixed_pos(origin + vec2(320.0, 10.0))
        .show(&ctx, |ui| {
            egui::Frame::popup(ui.style()).show(ui, |ui| {
                ui.horizontal(|ui| {
                    for (m, label) in [
                        (Mode::Sequence, "Sequence"),
                        (Mode::Enzyme, "Enzyme"),
                        (Mode::Feature, "Feature"),
                    ] {
                        if ui
                            .selectable_value(&mut doc.search.mode, m, label)
                            .changed()
                        {
                            changed = true;
                        }
                    }
                });
                ui.horizontal(|ui| {
                    let te = ui.add(
                        egui::TextEdit::singleline(&mut doc.search.query)
                            .hint_text("Search…")
                            .desired_width(190.0),
                    );
                    if doc.search.focus {
                        te.request_focus();
                        doc.search.focus = false;
                    }
                    if te.changed() {
                        changed = true;
                    }
                    if te.lost_focus() {
                        let (enter, esc, shift) = ui.input(|i| {
                            (
                                i.key_pressed(egui::Key::Enter),
                                i.key_pressed(egui::Key::Escape),
                                i.modifiers.shift,
                            )
                        });
                        if enter {
                            step = Some(!shift);
                            te.request_focus();
                        }
                        if esc {
                            close = true;
                        }
                    }

                    if ui.small_button("↑").clicked() {
                        step = Some(false);
                    }
                    if ui.small_button("↓").clicked() {
                        step = Some(true);
                    }
                    let info = match doc.search.current {
                        Some(i) => format!("{}/{}", i + 1, doc.search.hits.len()),
                        None if doc.search.query.trim().is_empty() => String::new(),
                        None => "No matches".to_owned(),
                    };
                    ui.weak(info);
                    if ui.small_button("×").clicked() {
                        close = true;
                    }
                });
            });
        });

    if changed {
        doc.search.dirty = true;
        doc.search.jump = true;
        ui.ctx().request_repaint();
    }
    if let Some(forward) = step {
        if let Some(i) = doc.search.step(forward) {
            doc.goto_hit(i);
        }
    }
    if close {
        doc.search.open = false;
    }
}
