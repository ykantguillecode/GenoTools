//! Piezas que comparten los diálogos de producto (ensamblaje, clonación, Golden Gate, recombinación).

use std::path::PathBuf;

use eframe::egui;

use crate::analysis::tm::TmParams;
use crate::model::Sequence;
use crate::model::primer::Primer;
use crate::ui::overlay;
use crate::ui::seqview::DocId;

/// Documento de secuencia disponible para el ensamblaje.
pub(crate) struct Candidate<'a> {
    pub doc: DocId,

    pub sequence: &'a Sequence,

    pub source: Option<PathBuf>,

    pub primers: &'a [Primer],

    pub reaction: TmParams,

    pub revision: u64,
}

/// Primer interno que el usuario ha decidido añadir a un documento de entrada.
pub(crate) struct AssemblyPrimerAddition {
    pub doc: DocId,

    pub primer: Primer,
}

/// Nombre único para añadir un primer a un documento de entrada.
pub(crate) fn unique_primer_name(existing: &[Primer], base: &str) -> String {
    if !existing.iter().any(|primer| primer.name == base) {
        return base.to_owned();
    }

    let mut copy = 2;

    loop {
        let name = format!("{base} ({copy})");

        if !existing.iter().any(|primer| primer.name == name) {
            return name;
        }

        copy += 1;
    }
}

pub(crate) fn find<'a, 'b>(
    candidates: &'a [Candidate<'b>],
    doc: Option<DocId>,
) -> Option<&'a Candidate<'b>> {
    candidates.iter().find(|c| Some(c.doc) == doc)
}

/// Abre el diálogo: limpia el error y repone el nombre por defecto si quedó vacío.
pub(crate) fn open_dialog(
    open: &mut bool,
    create_error: &mut Option<String>,
    name: &mut String,
    default_name: &str,
) {
    *open = true;
    *create_error = None;

    if name.trim().is_empty() {
        *name = default_name.to_owned();
    }
}

/// Nombre del producto: el escrito sin espacios sobrantes o el de por defecto.
pub(crate) fn product_name(entered: &str, default_name: &str) -> String {
    match entered.trim() {
        "" => default_name.to_owned(),
        trimmed => trimmed.to_owned(),
    }
}

/// Altura del pie del diálogo en el frame anterior: el pie envuelve sus mensajes,
/// así que el cuerpo reserva lo que ocupó.
pub(crate) struct FooterHeight {
    id: egui::Id,
    last: f32,
}

impl FooterHeight {
    pub(crate) fn load(ctx: &egui::Context, modal_id: egui::Id) -> Self {
        let id = modal_id.with("footer_height");
        let last = ctx.data(|data| data.get_temp(id)).unwrap_or(100.0);
        Self { id, last }
    }

    pub(crate) fn max_body(&self, ctx: &egui::Context) -> f32 {
        (overlay::body_max_height(ctx) - self.last).max(80.0)
    }

    /// Guarda la altura de este frame; `top` es el cursor al empezar el pie.
    pub(crate) fn store(&self, ui: &egui::Ui, top: f32) {
        let height = ui.cursor().top() - top;
        if height != self.last {
            ui.data_mut(|data| data.insert_temp(self.id, height));
            ui.ctx().request_repaint();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn primer_names_get_a_unique_suffix_in_the_source_document() {
        let existing = [Primer {
            name: "Left_R_j1".to_owned(),
            sequence: "AAAA".to_owned(),
            tail_len: 0,
            color: None,
        }];

        assert_eq!(unique_primer_name(&existing, "Left_R_j1"), "Left_R_j1 (2)",);

        assert_eq!(unique_primer_name(&existing, "Other"), "Other");
    }

    #[test]
    fn product_name_falls_back_to_the_default() {
        assert_eq!(product_name("  ", "Default"), "Default");
        assert_eq!(product_name(" Mine ", "Default"), "Mine");
    }
}
