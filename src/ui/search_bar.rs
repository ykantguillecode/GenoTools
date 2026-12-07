//! Barra de búsqueda flotante.

use eframe::egui::{self, Pos2, vec2};

use crate::search::Mode;
use crate::ui::layout::icon_button;
use crate::ui::overlay;
use crate::ui::seqview::Document;

pub fn show(ui: &mut egui::Ui, document: &mut Document, origin: Pos2) {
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
    let width = overlay::constrained_width(&ctx, 380.0);
    let position = origin + vec2(320.0, 10.0);

    let mut close = false;
    let mut changed = false;
    let mut step = None;
    let mut open = true;

    overlay::popup(&ctx, id, position)
        .width(width)
        .open_bool(&mut open)
        .accessible_name(tr!("Search in document", "Buscar en el documento"))
        .show(|ui| {
            ui.set_min_width(width.min(320.0));

            ui.horizontal(|ui| {
                for (mode, label) in [
                    (Mode::Sequence, tr!("Sequence", "Secuencia")),
                    (Mode::Enzyme, tr!("Enzyme", "Enzima")),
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
                        .hint_text(tr!("Search…", "Buscar…"))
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

                if icon_button(ui, "↑", tr!("Previous match", "Coincidencia anterior")).clicked()
                {
                    step = Some(false);
                }

                if icon_button(ui, "↓", tr!("Next match", "Coincidencia siguiente")).clicked() {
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

                    None => tr!("No matches", "Sin coincidencias").to_owned(),
                };

                ui.weak(info);

                if icon_button(ui, "×", tr!("Close search", "Cerrar búsqueda")).clicked() {
                    close = true;
                }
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

    if close || !open {
        document.search.open = false;
    }
}
