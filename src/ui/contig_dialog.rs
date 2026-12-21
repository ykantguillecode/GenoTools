//! Diálogo modal que elige la pestaña de secuenciación cuyas lecturas se ensamblan en contigs.

use eframe::egui::{self, RichText};

use crate::ui::layout::action_bar;
use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame::{self, WindowFrame};

#[derive(Default)]
pub struct ContigDialogState {
    pub open: bool,
    pub source_tab: Option<usize>,
    pub error: Option<String>,
}

impl ContigDialogState {
    pub fn open_for(&mut self, first_source: Option<usize>) {
        *self = Self {
            open: true,
            source_tab: first_source,
            error: None,
        };
    }
}

/// `sources`: (índice de pestaña, nombre) de cada pestaña de secuenciación.
/// Devuelve la pestaña elegida al pulsar «Ensamblar».
pub fn show(
    ctx: &egui::Context,
    state: &mut ContigDialogState,
    sources: &[(usize, String)],
) -> Option<usize> {
    if !state.open {
        return None;
    }
    let mut result = None;
    let width = (ctx.content_rect().width() - 40.0).clamp(320.0, 420.0);
    let enter = window_frame::enter_is_free(ctx);

    let response = WindowFrame::show_modal(
        ctx,
        egui::Id::NULL.with("contig_dialog"),
        tr!("Assemble contigs", "Ensamblar contigs"),
        width,
        |ui| {
            if sources.is_empty() {
                ui.weak(tr!(
                    "Open a sequencing analysis first: its reads are what gets assembled.",
                    "Abre antes un análisis de secuenciación: se ensamblan sus lecturas."
                ));
            } else {
                ui.label(tr!("Reads from", "Lecturas de"));
                ui.add_space(spacing::SP_XS);
                egui::ScrollArea::vertical()
                    .max_height(180.0)
                    .auto_shrink([false, true])
                    .show(ui, |ui| {
                        for (index, name) in sources {
                            ui.radio_value(&mut state.source_tab, Some(*index), name);
                        }
                    });
            }
            if let Some(error) = &state.error {
                ui.add_space(spacing::SP_SM);
                ui.label(RichText::new(error).color(palette(ui).danger));
            }
            ui.add_space(spacing::SP_MD);
            ui.separator();
            ui.add_space(spacing::SP_SM);

            let chosen = state
                .source_tab
                .filter(|t| sources.iter().any(|(i, _)| i == t));
            let reason = chosen.is_none().then_some(tr!(
                "Choose a sequencing analysis.",
                "Elige un análisis de secuenciación."
            ));
            let (clicked, secondary) = action_bar(
                ui,
                tr!("Assemble", "Ensamblar"),
                reason,
                &[tr!("Cancel", "Cancelar")],
            );
            if (clicked || (enter && chosen.is_some()))
                && let Some(tab) = chosen
            {
                result = Some(tab);
                state.open = false;
            }
            if secondary.first().copied().unwrap_or(false) {
                state.open = false;
            }
        },
    );
    if response.close_requested {
        state.open = false;
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui_kittest::kittest::{NodeT, Queryable};

    fn harness(state: ContigDialogState) -> egui_kittest::Harness<'static, ContigDialogState> {
        egui_kittest::Harness::builder()
            .with_size(egui::vec2(700.0, 500.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, state: &mut ContigDialogState| {
                    show(ui.ctx(), state, &[]);
                },
                state,
            )
    }

    #[test]
    fn the_dialog_needs_a_sequencing_tab() {
        let mut state = ContigDialogState::default();
        state.open_for(None);
        let mut harness = harness(state);
        harness.run();
        harness.get_by_label_contains("Open a sequencing analysis first");
        assert!(
            harness
                .get_by_label("Assemble")
                .accesskit_node()
                .is_disabled()
        );
    }

    #[test]
    fn contig_dialog_switches_to_spanish() {
        let mut state = ContigDialogState::default();
        state.open_for(None);
        let mut harness = harness(state);
        harness.run();
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        harness.run();
        harness.get_by_label("Ensamblar");
        harness.get_by_label_contains("Abre antes un análisis");
        crate::i18n::set_lang(crate::i18n::Lang::En);
        harness.run();
    }
}
