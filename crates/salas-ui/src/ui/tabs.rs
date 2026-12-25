use crate::ui::icons;
use crate::ui::layout::{DOC_TABS_H, SMALL_BUTTON, svg_button};
use crate::ui::theme::{palette, spacing};
use eframe::egui;

use crate::ui::app::{Salas, Tab};
use crate::ui::commands::Command;
use crate::ui::commands::HomeAction;

pub(crate) fn all_tabs_label() -> &'static str {
    tr!("All tabs", "Todas las pestañas")
}

fn title(app: &Salas, i: usize) -> String {
    // Respaldo para una pestaña que aún no está en la caché.
    app.tab_titles
        .get(i)
        .cloned()
        .unwrap_or_else(|| app.tabs[i].title())
}

fn close_button(ui: &mut egui::Ui, label: &str) -> bool {
    crate::ui::layout::tip(
        svg_button(ui, icons::close(), label, SMALL_BUTTON, true, false),
        label,
    )
    .clicked()
}

/// Lista de pestañas para cuando no caben en la barra.
fn overflow_menu(ui: &mut egui::Ui, app: &Salas, action: &mut HomeAction) {
    egui::ScrollArea::vertical().show(ui, |ui| {
        for (i, tab) in app.tabs.iter().enumerate() {
            ui.horizontal(|ui| {
                let name = title(app, i);
                if !matches!(tab, Tab::Home) {
                    let label = trf!("Close {name}", "Cerrar {name}");
                    if close_button(ui, &label) {
                        *action = HomeAction::CloseTab(i);
                    }
                } else {
                    ui.add_space(SMALL_BUTTON + ui.spacing().item_spacing.x);
                }
                if ui
                    .add(egui::Button::new(name).selected(i == app.active))
                    .clicked()
                {
                    *action = HomeAction::SelectTab(i);
                }
            });
        }
    });
}

fn strip(ui: &mut egui::Ui, app: &Salas, action: &mut HomeAction) {
    let p = palette(ui);
    let last_active_id = ui.make_persistent_id("tabs_last_active");
    let overflow_id = ui.make_persistent_id("tabs_overflow");
    let overflowed: bool = ui.data(|data| data.get_temp(overflow_id)).unwrap_or(false);
    let full_width = ui.available_width();

    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
        if overflowed {
            let image = egui::Image::new(icons::more())
                .tint(p.fg)
                .fit_to_exact_size(egui::Vec2::splat(SMALL_BUTTON - spacing::SP_XS));
            let (response, _) = egui::containers::menu::MenuButton::from_button(
                egui::Button::image(image).frame_when_inactive(false),
            )
            .ui(ui, |ui| overflow_menu(ui, app, action));
            response.widget_info(|| {
                egui::WidgetInfo::labeled(egui::Role::Button, true, all_tabs_label())
            });
            response.on_hover_text(all_tabs_label());
        }

        let mut active_response = None;
        let scroll = egui::ScrollArea::horizontal()
            .id_salt("document_tabs_scroll")
            .auto_shrink([false, true])
            .scroll_bar_visibility(egui::scroll_area::ScrollBarVisibility::AlwaysHidden)
            .show(ui, |ui| {
                ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                    for (i, tab) in app.tabs.iter().enumerate() {
                        let name = title(app, i);
                        let selected = i == app.active;
                        let color = if selected { p.fg } else { p.fg_muted };
                        let resp = ui.add(
                            egui::Button::new(egui::RichText::new(&name).color(color))
                                .frame_when_inactive(false),
                        );
                        resp.widget_info(|| {
                            egui::WidgetInfo::selected(egui::Role::Button, true, selected, &name)
                        });
                        if resp.clicked() {
                            *action = HomeAction::SelectTab(i);
                        }
                        if selected && matches!(tab, Tab::Sequence(_)) {
                            resp.context_menu(|ui| {
                                crate::ui::home::collection_menu(ui, app, action)
                            });
                        }
                        if selected {
                            ui.painter().hline(
                                resp.rect.x_range(),
                                resp.rect.bottom() + 1.0,
                                egui::Stroke::new(2.0, p.accent),
                            );
                            active_response = Some(resp.clone());
                        }
                        if !matches!(tab, Tab::Home)
                            && (resp.middle_clicked()
                                || close_button(ui, Command::CloseTab.label()))
                        {
                            *action = HomeAction::CloseTab(i);
                        }
                        ui.add_space(spacing::SP_SM);
                    }
                    let new = Command::NewSequence.label();
                    if crate::ui::layout::svg_action(ui, icons::plus(), new).clicked() {
                        *action = HomeAction::Command(Command::NewSequence);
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

        // Contra el ancho total: así el botón `⋯` no provoca parpadeo.
        let overflows = scroll.content_size.x > full_width;
        if overflows != overflowed {
            ui.data_mut(|data| data.insert_temp(overflow_id, overflows));
            ui.ctx().request_repaint();
        }
    });
}

/// Pestañas de documento, solo sobre el área de documentos.
pub fn show(ui: &mut egui::Ui, app: &Salas, action: &mut HomeAction) {
    let frame = egui::Frame::new()
        .fill(palette(ui).bg)
        .inner_margin(egui::Margin::symmetric(spacing::SP_SM as i8, 0));
    egui::Panel::top("tab_bar")
        .frame(frame)
        .exact_size(DOC_TABS_H)
        .show(ui, |ui| strip(ui, app, action));
}
