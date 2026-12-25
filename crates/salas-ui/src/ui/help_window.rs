//! Ventanas del menú Ayuda: atajos de teclado y "Acerca de".

use eframe::egui::{self, Context, RichText};

use crate::ui::commands::{self, MenuEntry};
use crate::ui::theme::spacing;
use crate::ui::window_frame::WindowFrame;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HelpPage {
    Shortcuts,
    About,
}

/// Cita que piden los datos de enzimas (REBASE).
const ENZYME_CITATION: &str = "Roberts et al., Nucleic Acids Res. 2010;38:D234";

/// Comandos con atajo, en el orden de los menús, con el atajo ya formateado.
pub fn shortcut_rows(ctx: &Context) -> Vec<(&'static str, String)> {
    commands::MENU_ENTRIES
        .into_iter()
        .flat_map(|(_, entries)| entries)
        .filter_map(|entry| match entry {
            MenuEntry::Command(command) => {
                let label = crate::ui::titlebar::shortcut_label(ctx, *command);
                (!label.is_empty()).then(|| (command.label(), label))
            }
            MenuEntry::Separator => None,
        })
        .collect()
}

/// Dibuja la ventana abierta; la pone a `None` al cerrarla.
pub fn show(ctx: &Context, page: &mut Option<HelpPage>) {
    let Some(current) = *page else {
        return;
    };
    let mut open = true;
    let (title, id) = match current {
        HelpPage::Shortcuts => (
            tr!("Keyboard shortcuts", "Atajos de teclado"),
            "help_shortcuts",
        ),
        HelpPage::About => (tr!("About Salas", "Acerca de Salas"), "help_about"),
    };

    WindowFrame::show_window(
        ctx,
        egui::Id::NULL.with(id),
        title,
        360.0,
        None,
        false,
        &mut open,
        |ui| match current {
            HelpPage::Shortcuts => {
                egui::Grid::new("help_shortcut_grid")
                    .num_columns(2)
                    .spacing([spacing::SP_LG, spacing::SP_XS])
                    .show(ui, |ui| {
                        for (label, shortcut) in shortcut_rows(ui.ctx()) {
                            ui.label(label);
                            ui.label(RichText::new(shortcut).monospace());
                            ui.end_row();
                        }
                    });
            }
            HelpPage::About => {
                ui.label(RichText::new("Salas").strong());
                ui.label(trf!("Version {}", "Versión {}", env!("CARGO_PKG_VERSION")));
                ui.label(tr!(
                    "Named after Margarita Salas (1938–2019), Spanish biochemist who worked on the φ29 DNA polymerase.",
                    "Lleva el nombre de Margarita Salas (1938–2019), bioquímica española que trabajó con la ADN polimerasa de φ29."
                ));
                ui.label(tr!(
                    "Free software under the GNU General Public License (GPL).",
                    "Software libre bajo la Licencia Pública General de GNU (GPL)."
                ));
                ui.add_space(spacing::SP_SM);
                ui.label(trf!(
                    "Restriction enzyme data: {}.",
                    "Datos de enzimas de restricción: {}.",
                    ENZYME_CITATION
                ));
            }
        },
    );

    if !open {
        *page = None;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::i18n::{self, Lang};
    use egui_kittest::Harness;
    use egui_kittest::kittest::Queryable;

    fn harness(page: HelpPage) -> Harness<'static, Option<HelpPage>> {
        Harness::builder()
            .with_size(egui::vec2(600.0, 600.0))
            .with_os(egui::os::OperatingSystem::Nix)
            .with_accessibility_check(false)
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui_state(
                |ui, state: &mut Option<HelpPage>| show(ui.ctx(), state),
                Some(page),
            )
    }

    #[test]
    fn help_window_lists_every_command_with_a_shortcut() {
        for lang in Lang::ALL {
            i18n::set_lang(lang);
            let mut h = harness(HelpPage::Shortcuts);
            h.run();
            let rows = shortcut_rows(&h.ctx);
            assert!(rows.len() >= 18, "{} filas", rows.len());
            for (label, shortcut) in rows {
                assert!(
                    h.query_by_label(label).is_some(),
                    "falta {label} ({lang:?})"
                );
                assert!(h.query_by_label(&shortcut).is_some(), "falta {shortcut}");
            }
        }
        i18n::set_lang(Lang::default());
    }

    #[test]
    fn help_window_closes_with_escape() {
        for lang in Lang::ALL {
            i18n::set_lang(lang);
            let mut h = harness(HelpPage::About);
            h.run();
            assert_eq!(*h.state(), Some(HelpPage::About));
            h.key_press(egui::Key::Escape);
            h.run();
            assert_eq!(*h.state(), None, "{lang:?}");
        }
        i18n::set_lang(Lang::default());
    }
}
