//! Componentes compartidos de la interfaz.

use eframe::egui::{RichText, Ui};

/// Texto de ayuda discreto, con el token de texto secundario.
pub fn help_text(ui: &mut Ui, text: &str) {
    let p = crate::ui::theme::palette(ui);
    ui.label(RichText::new(text).size(11.0).color(p.fg_subtle));
}
