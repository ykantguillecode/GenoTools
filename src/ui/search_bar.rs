//! Barra de búsqueda flotante.

use eframe::egui::{self, Pos2, vec2};

use crate::search::Mode;
use crate::ui::seqview::Document;

pub fn show(ui: &mut egui::Ui, document: &mut Document, origin: Pos2) {
    if ui.input(|input| input.modifiers.command && input.key_pressed(egui::Key::F)) {
        document.search.open = true;
        document.search.focus = true;
    }

    if !document.search.open {
        return;
    }

    if document.search.dirty && document.pending.is_none() {
        let from = document
            .view
            .selection()
            .map(|selection| selection.0)
            .or(document.view.caret)
            .unwrap_or(0);

        document.search.refresh(
            &document.derived.display_sequence,
            &document.derived.digest,
            from,
        );

        if document.search.jump {
            document.search.jump = false;

            if let Some(index) = document.search.current {
                document.goto_hit(index);
            }
        }
    }

    let ctx = ui.ctx().clone();

    let id = ui.make_persistent_id("search_bar");

    let mut close = false;
    let mut changed = false;
    let mut step = None;

    egui::Area::new(id)
        .order(egui::Order::Foreground)
        .fixed_pos(origin + vec2(320.0, 10.0))
        .show(&ctx, |ui| {
            egui::Frame::popup(ui.style()).show(ui, |ui| {
                ui.horizontal(|ui| {
                    for (mode, label) in [
                        (Mode::Sequence, "Sequence"),
                        (Mode::Enzyme, "Enzyme"),
                        (Mode::Feature, "Feature"),
                    ] {
                        if ui
                            .selectable_value(&mut document.search.mode, mode, label)
                            .changed()
                        {
                            changed = true;
                        }
                    }
                });

                ui.horizontal(|ui| {
                    let edit = ui.add(
                        egui::TextEdit::singleline(&mut document.search.query)
                            .hint_text("Search…")
                            .desired_width(190.0),
                    );

                    if document.search.focus {
                        edit.request_focus();
                        document.search.focus = false;
                    }

                    if edit.changed() {
                        changed = true;
                    }

                    if edit.lost_focus() {
                        let (enter, escape, shift) = ui.input(|input| {
                            (
                                input.key_pressed(egui::Key::Enter),
                                input.key_pressed(egui::Key::Escape),
                                input.modifiers.shift,
                            )
                        });

                        if enter {
                            step = Some(!shift);
                            edit.request_focus();
                        }

                        if escape {
                            close = true;
                        }
                    }

                    if ui.small_button("↑").clicked() {
                        step = Some(false);
                    }

                    if ui.small_button("↓").clicked() {
                        step = Some(true);
                    }

                    let info = match document.search.current {
                        Some(index) => {
                            format!("{}/{}", index + 1, document.search.hits.len(),)
                        }

                        None if document.search.query.trim().is_empty() => String::new(),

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
        document.search.dirty = true;
        document.search.jump = true;

        ui.ctx().request_repaint();
    }

    if let Some(forward) = step {
        if let Some(index) = document.search.step(forward) {
            document.goto_hit(index);
        }
    }

    if close {
        document.search.open = false;
    }
}
