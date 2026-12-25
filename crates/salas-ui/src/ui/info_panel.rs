//! Panel Info: metadatos editables del documento (a la derecha del mapa).

use crate::model::{SeqKind, Sequence};
use crate::ui::seqview::SeqViewState;

fn line(ui: &mut egui::Ui, label: &str, value: &mut String) -> egui::Response {
    let label = ui.label(label);
    ui.add(egui::TextEdit::singleline(value).desired_width(f32::INFINITY))
        .labelled_by(label.id)
}

/// Un nombre vacío no vale: al soltar el foco se vuelve al último nombre válido.
fn settle_name(name: &mut String, last_valid: &str) {
    if name.trim().is_empty() {
        *name = last_valid.to_owned();
    }
}

fn name_line(ui: &mut egui::Ui, label: &str, name: &mut String) {
    let response = line(ui, label, name);
    let key = response.id;
    if !name.trim().is_empty() {
        // mientras se escribe se permite vaciar el campo; se recuerda el último nombre bueno
        ui.data_mut(|d| d.insert_temp(key, name.clone()));
    } else if !response.has_focus() {
        let last = ui.data(|d| d.get_temp::<String>(key)).unwrap_or_default();
        settle_name(name, &last);
    }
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

/// «ADN · 2686 · pb».
fn summary(seq: &Sequence) -> String {
    let kind = match seq.kind {
        SeqKind::Dna => "DNA",
        SeqKind::Rna => "RNA",
        SeqKind::Protein => tr!("Protein", "Proteína"),
    };
    format!("{kind} · {} · {}", seq.len(), seq.kind.unit())
}

#[cfg(test)]
#[allow(clippy::items_after_test_module)]
mod tests {
    use super::{settle_name, summary};
    use crate::model::{SeqKind, Sequence};

    #[test]
    fn the_summary_unit_follows_the_language() {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "ACGT".to_owned();
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        assert_eq!(summary(&seq), "DNA · 4 · pb");
        crate::i18n::set_lang(crate::i18n::Lang::En);
        assert_eq!(summary(&seq), "DNA · 4 · bp");
    }

    #[test]
    fn an_empty_name_goes_back_to_the_last_valid_one() {
        let mut name = "  ".to_owned();
        settle_name(&mut name, "pUC19");
        assert_eq!(name, "pUC19");
        let mut name = "pX".to_owned();
        settle_name(&mut name, "pUC19");
        assert_eq!(name, "pX");
    }
}

/// Dibuja el panel. `created` es la fecha de `provenance`, si la hay: no se inventa ninguna.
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

                    ui.label(summary(seq));
                    if let Some(created) = created.filter(|c| !c.is_empty()) {
                        ui.weak(trf!("Created: {}", "Creado: {}", created));
                    }

                    name_line(ui, tr!("Name", "Nombre"), &mut seq.name);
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
