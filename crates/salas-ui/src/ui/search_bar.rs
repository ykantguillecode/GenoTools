//! Barra de búsqueda flotante.

use eframe::egui::{self, Rect, pos2};

use crate::analysis::search::Mode;
use crate::model::SeqKind;
use crate::ui::icons;
use crate::ui::layout::{SMALL_BUTTON, svg_action, svg_button, tip};
use crate::ui::overlay;
use crate::ui::seqview::Document;
use crate::ui::theme::spacing;

pub fn show(ui: &mut egui::Ui, document: &mut Document, view_rect: Rect) {
    if !document.search.open {
        return;
    }

    document.refresh_search();

    let ctx = ui.ctx().clone();

    let id = ui.make_persistent_id("search_bar");
    let width = overlay::constrained_width(&ctx, 380.0);
    // Arriba a la derecha de la vista central.
    let position = pos2(
        (view_rect.right() - width - spacing::SP_XL).max(view_rect.left()),
        view_rect.top() + spacing::SP_SM,
    );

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
                let mut modes = vec![
                    (Mode::Sequence, tr!("Sequence", "Secuencia")),
                    (Mode::Enzyme, tr!("Enzyme", "Enzima")),
                    (Mode::Feature, tr!("Feature", "Feature")),
                ];
                if !document.data.primers.is_empty() {
                    modes.push((Mode::Primer, tr!("Primer", "Primer")));
                }
                for (mode, label) in modes {
                    if ui
                        .selectable_value(&mut document.search.mode, mode, label)
                        .changed()
                    {
                        changed = true;
                    }
                }
            });

            if document.search.mode == Mode::Sequence
                && document.derived.display_sequence.kind == SeqKind::Protein
            {
                ui.weak(tr!(
                    "Protein search: exact text, one strand, no IUPAC codes.",
                    "Búsqueda en proteínas: texto exacto, una hebra, sin códigos IUPAC."
                ));
            }

            ui.horizontal(|ui| {
                // La búsqueda en proteínas es texto exacto, sin códigos ambiguos.
                let hint = if document.search.mode == Mode::Sequence
                    && document.derived.display_sequence.kind == SeqKind::Protein
                {
                    tr!("Exact residues…", "Residuos exactos…")
                } else {
                    tr!("Search…", "Buscar…")
                };
                let edit = ui.add(
                    egui::TextEdit::singleline(&mut document.search.query)
                        .hint_text(hint)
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

                if svg_action(
                    ui,
                    icons::arrow_up(),
                    tr!("Previous match", "Coincidencia anterior"),
                )
                .clicked()
                {
                    step = Some(false);
                }

                if svg_action(
                    ui,
                    icons::arrow_down(),
                    tr!("Next match", "Coincidencia siguiente"),
                )
                .clicked()
                {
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

                    None if not_a_sequence(
                        &document.search.query,
                        document.search.mode,
                        document.derived.display_sequence.kind,
                    ) =>
                    {
                        tr!(
                            "Not a valid sequence; use Feature search for names",
                            "No es una secuencia válida; usa la búsqueda de features para nombres"
                        )
                        .to_owned()
                    }

                    None => tr!("No matches", "Sin coincidencias").to_owned(),
                };

                ui.weak(info);

                let label = tr!("Close search", "Cerrar búsqueda");
                if tip(
                    svg_button(ui, icons::close(), label, SMALL_BUTTON, true, false),
                    label,
                )
                .clicked()
                {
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

/// Letras que no son bases: la consulta era un nombre, no una secuencia.
fn not_a_sequence(query: &str, mode: Mode, kind: SeqKind) -> bool {
    mode == Mode::Sequence
        && kind != SeqKind::Protein
        && crate::model::edit::sanitize(kind, query).len()
            != query.chars().filter(|c| !c.is_whitespace()).count()
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui_kittest::kittest::Queryable;

    #[test]
    fn names_typed_in_sequence_mode_are_flagged() {
        assert!(not_a_sequence("lacZ", Mode::Sequence, SeqKind::Dna));
        assert!(!not_a_sequence("AC GT", Mode::Sequence, SeqKind::Dna));
        assert!(!not_a_sequence("lacZ", Mode::Feature, SeqKind::Dna));
    }

    #[test]
    fn primer_mode_appears_only_with_primers() {
        let mut doc = Document::new(crate::model::Sequence::new_empty(SeqKind::Dna));
        doc.search.open = true;
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(700.0, 400.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, doc: &mut Document| {
                    let rect = ui.max_rect();
                    show(ui, doc, rect);
                },
                doc,
            );
        harness.run();
        harness.get_by_label("Feature");
        assert!(harness.query_by_label("Primer").is_none());

        harness
            .state_mut()
            .data
            .primers
            .push(crate::model::primer::Primer {
                name: "p".to_owned(),
                sequence: "ACGTAC".to_owned(),
                tail_len: 0,
                color: None,
            });
        harness.run();
        harness.get_by_label("Primer");
    }

    #[test]
    fn protein_search_shows_its_limit() {
        let note = "Protein search: exact text, one strand, no IUPAC codes.";
        let build = |kind| {
            let mut doc = Document::new(crate::model::Sequence::new_empty(kind));
            doc.search.open = true;
            let mut harness = egui_kittest::Harness::builder()
                .with_size(egui::vec2(700.0, 400.0))
                .with_context_setup(crate::ui::fonts::setup)
                .with_accessibility_check(false)
                .build_ui_state(
                    |ui, doc: &mut Document| {
                        let rect = ui.max_rect();
                        show(ui, doc, rect);
                    },
                    doc,
                );
            harness.run();
            harness
        };
        build(SeqKind::Protein).get_by_label(note);
        assert!(build(SeqKind::Dna).query_by_label(note).is_none());
    }
}
