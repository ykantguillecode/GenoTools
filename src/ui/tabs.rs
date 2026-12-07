use crate::ui::layout::icon_button;
use crate::ui::theme::spacing;
use eframe::egui;

use crate::app::{GenoTools, Tab};
use crate::home::HomeAction;
use crate::ui::commands::Command;

/// Render the tab bar content (without Panel::top).
/// Call this inside a root Panel::top for proper layout.
pub fn show_contents(ui: &mut egui::Ui, app: &GenoTools, action: &mut HomeAction) {
    ui.add_space(spacing::SP_XS);

    let last_active_id = ui.make_persistent_id("tabs_last_active");
    let mut active_response = None;

    egui::ScrollArea::horizontal()
        .id_salt("document_tabs_scroll")
        .auto_shrink([false, true])
        .show(ui, |ui| {
            ui.horizontal(|ui| {
                for (i, tab) in app.tabs.iter().enumerate() {
                    // Respaldo para una pestaña que aún no está en la caché.
                    let title = app
                        .tab_titles
                        .get(i)
                        .map_or_else(|| tab.title().into(), std::borrow::Cow::from);
                    let resp = ui.selectable_label(i == app.active, title);
                    if resp.clicked() {
                        *action = HomeAction::SelectTab(i);
                    }
                    if i == app.active {
                        active_response = Some(resp.clone());
                    }
                    if !matches!(tab, Tab::Home)
                        && (resp.middle_clicked()
                            || icon_button(ui, "×", Command::CloseTab.label()).clicked())
                    {
                        *action = HomeAction::CloseTab(i);
                    }
                    ui.add_space(spacing::SP_SM);
                }
                if icon_button(ui, "+", Command::NewSequence.label()).clicked() {
                    *action = HomeAction::NewSequence;
                }
            });
        });

    if let Some(response) = active_response {
        let previous = ui.data(|data| data.get_temp::<usize>(last_active_id));
        if previous != Some(app.active) {
            response.scroll_to_me(Some(egui::Align::Center));
            ui.data_mut(|data| data.insert_temp(last_active_id, app.active));
        }
    }

    ui.add_space(spacing::SP_XS);
}

/// Panel raíz de pestañas; debe llamarse antes del CentralPanel.
pub fn show(ui: &mut egui::Ui, app: &GenoTools, action: &mut HomeAction) {
    egui::Panel::top("tab_bar")
        .frame(egui::Frame::NONE)
        .show(ui, |ui| {
            show_contents(ui, app, action);
        });
}
