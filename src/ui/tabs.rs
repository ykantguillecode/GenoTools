use crate::ui::theme::spacing;
use eframe::egui;

use crate::app::{GeneRs, Tab};
use crate::home::HomeAction;

/// Render the tab bar content (without Panel::top).
/// Call this inside a root Panel::top for proper layout.
pub fn show_contents(ui: &mut egui::Ui, app: &GeneRs, action: &mut HomeAction) {
    ui.add_space(spacing::SP_XS);
    egui::ScrollArea::horizontal()
        .id_salt("document_tabs_scroll")
        .auto_shrink([false, true])
        .show(ui, |ui| {
            ui.horizontal(|ui| {
                for (i, tab) in app.tabs.iter().enumerate() {
                    let resp = ui.selectable_label(i == app.active, tab.title());
                    if resp.clicked() {
                        *action = HomeAction::SelectTab(i);
                    }
                    if !matches!(tab, Tab::Home)
                        && (resp.middle_clicked() || ui.small_button("×").clicked())
                    {
                        *action = HomeAction::CloseTab(i);
                    }
                    ui.add_space(spacing::SP_SM);
                }
                if ui
                    .small_button("+")
                    .on_hover_text("Nueva secuencia")
                    .clicked()
                {
                    *action = HomeAction::NewSequence;
                }
            });
        });
    ui.add_space(spacing::SP_XS);
}

/// Panel raíz de pestañas; debe llamarse antes del CentralPanel.
pub fn show(ui: &mut egui::Ui, app: &GeneRs, action: &mut HomeAction) {
    egui::Panel::top("tab_bar")
        .frame(egui::Frame::NONE)
        .show(ui, |ui| {
            show_contents(ui, app, action);
        });
}
