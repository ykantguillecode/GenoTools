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

    if ui.input(|input| input.key_pressed(egui::Key::Escape)) {
        document.search.open = false;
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

    // El ancla fija no debe salirse de la ventana en tamaños pequeños.
    let screen = ctx.content_rect();
    let desired = origin + vec2(320.0, 10.0);
    let position = egui::Pos2::new(
        desired
            .x
            .min(screen.right() - 340.0)
            .max(screen.left() + 8.0),
        desired
            .y
            .min(screen.bottom() - 180.0)
            .max(screen.top() + 8.0),
    );

    let mut close = false;
    let mut changed = false;
    let mut step = None;

    egui::Area::new(id)
        .order(egui::Order::Foreground)
        .fixed_pos(position)
        .show(&ctx, |ui| {
            egui::Frame::popup(ui.style()).show(ui, |ui| {
                ui.horizontal(|ui| {
                    for (mode, label) in [
                        (Mode::Sequence, "Secuencia"),
                        (Mode::Enzyme, "Enzima"),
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
                            .hint_text("Buscar…")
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
                            let direction = document
                                .search
                                .hits
                                .get(index)
                                .map(|hit| if hit.forward { "→" } else { "←" })
                                .unwrap_or_default();
                            format!("{}/{} {direction}", index + 1, document.search.hits.len(),)
                        }

                        None if document.search.query.trim().is_empty() => String::new(),

                        None => "Sin coincidencias".to_owned(),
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

    if let Some(forward) = step
        && let Some(index) = document.search.step(forward)
    {
        document.goto_hit(index);
    }

    if close {
        document.search.open = false;
    }
}
