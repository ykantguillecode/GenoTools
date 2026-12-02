use crate::ui::theme::palette;
use eframe::egui::{
    self, Align, Align2, Color32, FontId, KeyboardShortcut, Layout, PointerButton, Rect, Sense,
    ViewportCommand, vec2,
};

use crate::home::HomeAction;
use crate::seqview::DocTab;
use crate::ui::commands::{self, Command, MenuEntry};
use crate::ui::layout::ellipsis_galley;

const HEIGHT: f32 = 32.0;
const MENU_LEFT: f32 = 84.0;

/// macOS traffic light colors from theme
fn traffic_colors(p: &crate::ui::theme::Palette) -> [Color32; 3] {
    [p.danger, p.warning, p.success]
}

/// Lo que los menús necesitan saber del estado de la aplicación.
pub struct MenuState<'a> {
    pub has_doc: bool,
    pub can_undo: bool,
    pub can_redo: bool,
    pub has_selection: bool,
    pub tab: Option<DocTab>,
    pub tabs: &'a [String],
    pub active: usize,
    pub has_session_path: bool,
    pub sequence_docs: usize,
    pub pcr_panel_open: bool,
    pub gel_panel_open: bool,
    pub common_features_open: bool,
    pub project_panel_open: bool,
}

/// Devuelve true si se ha pedido cerrar la aplicación (botón rojo o File → Quit).
pub fn show(ui: &mut egui::Ui, title: &str, st: &MenuState<'_>, action: &mut HomeAction) -> bool {
    let p = palette(ui);
    let mut close = false;
    egui::Panel::top("title_bar")
        .frame(egui::Frame::side_top_panel(ui.style()).fill(Color32::TRANSPARENT))
        .show(ui, |ui| {
            let (rect, bar) =
                ui.allocate_exact_size(vec2(ui.available_width(), HEIGHT), Sense::click_and_drag());

            // Accessibility: draggable title bar
            bar.widget_info(|| {
                egui::WidgetInfo::labeled(
                    egui::Role::TitleBar,
                    true,
                    "Barra de título (doble clic para maximizar, arrastrar para mover)",
                )
            });

            let compact = rect.width() < 560.0;

            if !compact && rect.width() >= 820.0 {
                let max_width = (rect.width() * 0.28).clamp(140.0, 280.0);
                let title_galley =
                    ellipsis_galley(ui, title, FontId::proportional(13.0), p.fg_muted, max_width);
                let pos = egui::pos2(
                    rect.right() - 14.0 - title_galley.size().x,
                    rect.center().y - title_galley.size().y / 2.0,
                );
                ui.painter().galley(pos, title_galley, p.fg_muted);
            }

            let maximized = ui.input(|i| i.viewport().maximized.unwrap_or(false));
            if bar.double_clicked() {
                ui.ctx()
                    .send_viewport_cmd(ViewportCommand::Maximized(!maximized));
            }
            if bar.drag_started_by(PointerButton::Primary) {
                ui.ctx().send_viewport_cmd(ViewportCommand::StartDrag);
            }

            close = traffic_lights(ui, rect, maximized, true);

            let menu_rect = Rect::from_min_max(
                rect.left_top() + vec2(MENU_LEFT, 0.0),
                rect.right_bottom() - vec2(if compact { 8.0 } else { 110.0 }, 0.0),
            );
            ui.scope_builder(
                egui::UiBuilder::new()
                    .max_rect(menu_rect)
                    .layout(Layout::left_to_right(Align::Center)),
                |ui| {
                    if compact {
                        // En ventanas estrechas los siete menús no caben:
                        // un único botón los agrupa como submenús.
                        ui.menu_button("Menú", |ui| {
                            if menus(ui, st, action) {
                                close = true;
                            }
                        });
                    } else {
                        egui::MenuBar::new().ui(ui, |ui| {
                            if menus(ui, st, action) {
                                close = true;
                            }
                        });
                    }
                },
            );
        });
    close
}

fn item(ui: &mut egui::Ui, label: &str, shortcut: Option<KeyboardShortcut>, enabled: bool) -> bool {
    let mut b = egui::Button::new(label);
    if let Some(shortcut) = shortcut {
        b = b.shortcut_text(ui.ctx().format_shortcut(&shortcut));
    }
    ui.add_enabled(enabled, b).clicked()
}

fn check_item(ui: &mut egui::Ui, label: &str, selected: bool, enabled: bool) -> bool {
    ui.add_enabled(enabled, egui::Button::new(label).selected(selected))
        .clicked()
}

/// Dibuja los menús; devuelve true si se ha elegido Quit.
fn menus(ui: &mut egui::Ui, st: &MenuState<'_>, action: &mut HomeAction) -> bool {
    let mut quit = false;

    ui.menu_button("Archivo", |ui| {
        quit |= menu_entries(ui, commands::FILE_MENU, st, action);
    });

    ui.menu_button("Editar", |ui| {
        quit |= menu_entries(ui, commands::EDIT_MENU, st, action);
    });

    ui.menu_button("Documento", |ui| {
        quit |= menu_entries(ui, commands::DOCUMENT_MENU, st, action);
    });

    ui.menu_button("Ver", |ui| {
        quit |= menu_entries(ui, commands::VIEW_MENU, st, action);
    });

    ui.menu_button("Análisis", |ui| {
        quit |= menu_entries(ui, commands::ANALYSIS_MENU, st, action);
    });

    ui.menu_button("Ventana", |ui| {
        for (i, name) in st.tabs.iter().enumerate() {
            if check_item(ui, name, i == st.active, true) {
                *action = HomeAction::SelectTab(i);
            }
        }
    });

    ui.menu_button("Ayuda", |ui| {
        ui.label(format!("GenoTools {}", env!("CARGO_PKG_VERSION")));
    });

    quit
}

fn menu_entries(
    ui: &mut egui::Ui,
    entries: &[MenuEntry],
    st: &MenuState<'_>,
    action: &mut HomeAction,
) -> bool {
    let mut quit = false;

    for entry in entries {
        match entry {
            MenuEntry::Separator => {
                ui.separator();
            }
            MenuEntry::Command(command) => {
                let command = *command;
                let enabled = command.enabled(st);
                let clicked = if let Some(selected) = command.selected(st) {
                    check_item(ui, command.label(), selected, enabled)
                } else {
                    item(ui, command.label(), command.shortcut(), enabled)
                };

                if clicked {
                    if command == Command::Quit {
                        quit = true;
                    } else {
                        *action = command.action(st);
                    }
                }
            }
        }
    }

    quit
}

fn traffic_lights(ui: &mut egui::Ui, bar: Rect, maximized: bool, show_maximize: bool) -> bool {
    let p = palette(ui);
    let mut close = false;
    let radius = 6.0;
    let gap = 20.0;
    let start = bar.left_center() + vec2(18.0, 0.0);
    let count = if show_maximize { 3 } else { 2 };

    let group = Rect::from_min_max(
        start - vec2(radius + 4.0, HEIGHT / 2.0),
        start + vec2(gap * (count - 1) as f32 + radius + 4.0, HEIGHT / 2.0),
    );
    let group_hovered = ui.rect_contains_pointer(group);

    let colors = traffic_colors(&p);
    let labels = ["Cerrar", "Minimizar", "Maximizar"];
    let glyphs = ["×", "–", "+"];

    for i in 0..count {
        let center = start + vec2(gap * i as f32, 0.0);
        let hit = Rect::from_center_size(center, vec2(16.0, 16.0));
        let resp = ui.interact(hit, ui.scope_id().with(("traffic", i)), Sense::click());
        let color = colors[i];
        let label = labels[i];
        let glyph = glyphs[i];
        let fill = if resp.is_pointer_button_down_on() {
            color.gamma_multiply(0.7)
        } else {
            color
        };
        ui.painter().circle_filled(center, radius, fill);
        if resp.has_focus() {
            ui.painter()
                .circle_stroke(center, radius + 2.0, egui::Stroke::new(2.0, p.link));
        }

        // Accessibility: mark as button with label
        resp.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, label));

        if group_hovered {
            ui.painter().text(
                center,
                Align2::CENTER_CENTER,
                glyph,
                FontId::proportional(11.0),
                p.fg,
            );
        }

        if resp.clicked()
            || (resp.has_focus()
                && (ui.input(|i| i.key_pressed(egui::Key::Enter))
                    || ui.input(|i| i.key_pressed(egui::Key::Space))))
        {
            let ctx = ui.ctx();
            match i {
                0 => close = true,
                1 => ctx.send_viewport_cmd(ViewportCommand::Minimized(true)),
                _ => ctx.send_viewport_cmd(ViewportCommand::Maximized(!maximized)),
            }
        }
    }
    close
}

/// Barra de título para diálogos embebidos en la ventana principal.
///
/// No dibuja maximizar/restaurar: esos diálogos no son ventanas del sistema.
/// Devuelve true cuando se pulsa el botón de cerrar.
pub fn dialog_header(ui: &mut egui::Ui, title: &str) -> bool {
    let p = palette(ui);
    let (rect, _) = ui.allocate_exact_size(vec2(ui.available_width(), HEIGHT), Sense::hover());
    let close = traffic_lights(ui, rect, false, false);

    let title_rect = Rect::from_min_max(
        rect.left_top() + vec2(MENU_LEFT, 0.0),
        rect.right_bottom() - vec2(MENU_LEFT, 0.0),
    );

    if title_rect.width() > 0.0 {
        ui.painter().with_clip_rect(title_rect).text(
            title_rect.center(),
            Align2::CENTER_CENTER,
            title,
            FontId::proportional(13.0),
            p.fg_muted,
        );
    }

    close
}

/// Barra compartida para ventanas secundarias, sin menús de aplicación.
/// Devuelve true cuando se pulsa el botón rojo.
pub fn show_dialog(ui: &mut egui::Ui, title: &str) -> bool {
    let p = palette(ui);
    let mut close = false;

    egui::Panel::top("dialog_title_bar")
        .frame(egui::Frame::side_top_panel(ui.style()).fill(Color32::TRANSPARENT))
        .show(ui, |ui| {
            let (rect, bar) =
                ui.allocate_exact_size(vec2(ui.available_width(), HEIGHT), Sense::click_and_drag());

            // Accessibility: draggable dialog title bar
            bar.widget_info(|| {
                egui::WidgetInfo::labeled(
                    egui::Role::TitleBar,
                    true,
                    "Barra de título del diálogo (arrastrar para mover)",
                )
            });

            if bar.drag_started_by(PointerButton::Primary) {
                ui.ctx().send_viewport_cmd(ViewportCommand::StartDrag);
            }

            // Mismo dibujo que en la ventana principal, sin maximizar.
            close = traffic_lights(ui, rect, false, false);

            // Reserva una zona simétrica para no invadir los controles.
            let title_rect = Rect::from_min_max(
                rect.left_top() + vec2(MENU_LEFT, 0.0),
                rect.right_bottom() - vec2(MENU_LEFT, 0.0),
            );

            if title_rect.width() > 0.0 {
                ui.painter().with_clip_rect(title_rect).text(
                    title_rect.center(),
                    Align2::CENTER_CENTER,
                    title,
                    FontId::proportional(13.0),
                    p.fg_muted,
                );
            }
        });

    close
}
