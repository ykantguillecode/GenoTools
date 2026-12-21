//! Panel Info: metadatos editables del documento (a la derecha del mapa).

use crate::model::{SeqKind, Sequence};
use crate::ui::seqview::SeqViewState;

fn line(ui: &mut egui::Ui, label: &str, value: &mut String) {
    let label = ui.label(label);
    ui.add(egui::TextEdit::singleline(value).desired_width(f32::INFINITY))
        .labelled_by(label.id);
}

fn multiline(ui: &mut egui::Ui, label: &str, value: &mut String, rows: usize) {
    let label = ui.label(label);
    ui.add(
        egui::TextEdit::multiline(value)
            .desired_rows(rows)
            .desired_width(f32::INFINITY),
    )
    .labelled_by(label.id);
}

/// Dibuja el panel. `created` es la fecha de `provenance`, si la hay: no se inventa ninguna.
// shortcut: every keystroke is its own undo step, group typing if undo gets noisy
pub(crate) fn show(
    ui: &mut egui::Ui,
    seq: &mut Sequence,
    view: &mut SeqViewState,
    created: Option<&str>,
) {
    let panel_width = (ui.available_width() * 0.4).min(280.0);
    let mut open = view.info_panel_open;

    egui::Panel::right("info_panel")
        .exact_size(panel_width)
        .resizable(true)
        .show_separator_line(true)
        .show_collapsible(ui, &mut open, |ui| {
            egui::ScrollArea::vertical()
                .id_salt("info_panel_scroll")
                .show(ui, |ui| {
                    ui.label(
                        egui::RichText::new(tr!("Info", "Información"))
                            .family(crate::ui::fonts::bold()),
                    );
                    ui.separator();

                    ui.label(trf!(
                        "{} · {} · {}",
                        "{} · {} · {}",
                        match seq.kind {
                            SeqKind::Dna => "DNA",
                            SeqKind::Rna => "RNA",
                            SeqKind::Protein => tr!("Protein", "Proteína"),
                        },
                        seq.len(),
                        if seq.kind == SeqKind::Protein {
                            "aa"
                        } else {
                            "bp"
                        }
                    ));
                    if let Some(created) = created.filter(|c| !c.is_empty()) {
                        ui.weak(trf!("Created: {}", "Creado: {}", created));
                    }

                    line(ui, tr!("Name", "Nombre"), &mut seq.name);
                    line(ui, tr!("Accession", "Accession"), &mut seq.meta.accession);
                    line(ui, tr!("Author", "Autor"), &mut seq.meta.author);
                    line(ui, tr!("Host", "Huésped"), &mut seq.meta.host);
                    multiline(
                        ui,
                        tr!("Description", "Descripción"),
                        &mut seq.description,
                        3,
                    );
                    multiline(ui, tr!("Comment", "Comentario"), &mut seq.meta.comment, 5);
                });
        });

    view.info_panel_open = open;
}
