//! Barra superior: los comandos de `commands::TOOLBAR` como iconos.

use eframe::egui;

use crate::ui::commands::{self, Command, HomeAction, MenuEntry, MenuState};
use crate::ui::layout::{TOOL_BUTTON, TOOLBAR_H, svg_button};
use crate::ui::theme::{palette, spacing};

pub fn show(ui: &mut egui::Ui, st: &MenuState<'_>, action: &mut HomeAction) {
    let p = palette(ui);
    let margin = egui::Margin::symmetric(
        spacing::SP_SM as i8,
        ((TOOLBAR_H - TOOL_BUTTON) / 2.0) as i8,
    );

    egui::Panel::top("toolbar")
        .frame(egui::Frame::new().fill(p.bg).inner_margin(margin))
        .show(ui, |ui| {
            ui.spacing_mut().item_spacing = egui::vec2(spacing::SP_XS, spacing::SP_XS);
            // En ventanas muy estrechas los iconos pasan a otra fila.
            ui.horizontal_wrapped(|ui| {
                ui.set_row_height(TOOL_BUTTON);
                for entry in commands::TOOLBAR {
                    match entry {
                        MenuEntry::Separator => divider(ui),
                        MenuEntry::Command(command) => button(ui, *command, st, action),
                    }
                }
                // Ajustes queda en el extremo derecho de la última fila.
                let gap = ui.available_size_before_wrap().x - TOOL_BUTTON - spacing::SP_XS;
                if gap > 0.0 {
                    ui.add_space(gap);
                }
                button(ui, Command::OpenSettings, st, action);
            });
        });
}

fn divider(ui: &mut egui::Ui) {
    let (rect, _) = ui.allocate_exact_size(
        egui::vec2(spacing::SP_SM, TOOL_BUTTON),
        egui::Sense::hover(),
    );
    ui.painter().vline(
        rect.center().x,
        rect.y_range().shrink(spacing::SP_SM),
        egui::Stroke::new(1.0, palette(ui).divider),
    );
}

fn button(ui: &mut egui::Ui, command: Command, st: &MenuState<'_>, action: &mut HomeAction) {
    let Some(icon) = command.icon() else {
        return;
    };
    let hint = match command.shortcut() {
        Some(shortcut) => format!(
            "{} ({})",
            command.label(),
            ui.ctx().format_shortcut(&shortcut)
        ),
        None => command.label().to_owned(),
    };
    let response = crate::ui::layout::tip(
        svg_button(
            ui,
            icon,
            command.label(),
            TOOL_BUTTON,
            command.enabled(st),
            command.selected(st).unwrap_or(false),
        ),
        &hint,
    )
    .on_disabled_hover_text(&hint);

    if response.clicked() {
        *action = command.action(st);
    }
}
