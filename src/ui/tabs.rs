use crate::ui::theme::spacing;
use eframe::egui;

use crate::app::{GeneRs, Tab};
use crate::home::HomeAction;

pub fn show(ui: &mut egui::Ui, app: &GeneRs, action: &mut HomeAction) {
    egui::Panel::top("tab_bar").show(ui, |ui| {
        ui.add_space(spacing::SP_XS);
        ui.horizontal(|ui| {
            for (i, tab) in app.tabs.iter().enumerate() {
                let resp = ui.selectable_label(i == app.active, tab.title());
                if resp.clicked() {
                    *action = HomeAction::SelectTab(i);
                }
                if !matches!(tab, Tab::Home) {
                    if resp.middle_clicked() || ui.small_button("×").clicked() {
                        *action = HomeAction::CloseTab(i);
                    }
                }
                ui.add_space(spacing::SP_SM);
            }
            if ui.small_button("+").on_hover_text("New sequence").clicked() {
                *action = HomeAction::NewSequence;
            }
        });
        ui.add_space(spacing::SP_XS);
    });
}
