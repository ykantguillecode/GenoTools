use crate::ui::theme::palette;
use eframe::egui::{
    self, Align, Align2, Color32, FontId, Layout, PointerButton, Rect, Sense, ViewportCommand, vec2,
};

use crate::ui::commands::{self, Command, HomeAction, MenuEntry, MenuState};
use crate::ui::help_window::HelpPage;
use crate::ui::icons;
use crate::ui::layout::{SMALL_BUTTON, TITLEBAR_H, ellipsis_galley, svg_button};
use crate::ui::theme::spacing;

const HEIGHT: f32 = TITLEBAR_H;
const MENU_LEFT: f32 = 84.0;

// Colores fijos de los semáforos de macOS y Linux. No salen del tema: los del tema (danger, warning, success)
// daban tonos apagados y distintos entre claro y oscuro.
const TRAFFIC_COLORS: [Color32; 3] = [
    Color32::from_rgb(0xFF, 0x5F, 0x57),
    Color32::from_rgb(0xFE, 0xBC, 0x2E),
    Color32::from_rgb(0x28, 0xC8, 0x40),
];
const TRAFFIC_GLYPH: Color32 = Color32::from_rgb(0x4A, 0x2A, 0x25);

/// Ancho de cada botón de ventana de Windows y color de «cerrar» al pasar el ratón.
const WIN_BUTTON_W: f32 = 46.0;
const WIN_CLOSE_HOVER: Color32 = Color32::from_rgb(0xE8, 0x11, 0x23);
const WIN_CLOSE_PRESSED: Color32 = Color32::from_rgb(0xF1, 0x70, 0x7A);

#[derive(Clone, Copy, PartialEq)]
enum WinButton {
    Minimize,
    Maximize,
    Close,
}

/// Orden de los botones de ventana en Windows.
const WIN_BUTTONS: [WinButton; 3] = [WinButton::Minimize, WinButton::Maximize, WinButton::Close];

impl WinButton {
    fn label(self, maximized: bool) -> &'static str {
        match self {
            WinButton::Minimize => minimize_label(),
            WinButton::Maximize if maximized => restore_label(),
            WinButton::Maximize => maximize_label(),
            WinButton::Close => close_label(),
        }
    }

    /// Ejecuta la acción; devuelve true si es «cerrar» (lo gestiona quien llama).
    fn run(self, ui: &egui::Ui, maximized: bool) -> bool {
        match self {
            WinButton::Minimize => ui.ctx().send_viewport_cmd(ViewportCommand::Minimized(true)),
            WinButton::Maximize => ui
                .ctx()
                .send_viewport_cmd(ViewportCommand::Maximized(!maximized)),
            WinButton::Close => return true,
        }
        false
    }
}

/// En Windows los botones de ventana van a la derecha con iconos propios; en el resto, semáforos a la izquierda.
fn windows_chrome(ctx: &egui::Context) -> bool {
    ctx.os() == egui::os::OperatingSystem::Windows
}

#[derive(Clone, Copy)]
pub(crate) enum Menu {
    File,
    Edit,
    View,
    Features,
    Actions,
    Tools,
    Window,
    Help,
}

pub(crate) const MENUS: [Menu; 8] = [
    Menu::File,
    Menu::Edit,
    Menu::View,
    Menu::Features,
    Menu::Actions,
    Menu::Tools,
    Menu::Window,
    Menu::Help,
];

/// Ancho aproximado (por exceso) de unos botones de menú en línea.
fn menus_width(ui: &egui::Ui, titles: &[&str]) -> f32 {
    titles
        .iter()
        .map(|title| {
            let font = egui::TextStyle::Button.resolve(ui.style());
            let galley = ui
                .painter()
                .layout_no_wrap((*title).to_owned(), font, Color32::WHITE);
            galley.size().x + spacing::SP_MD
        })
        .sum()
}

pub(crate) fn menu_title(menu: Menu) -> &'static str {
    match menu {
        Menu::File => tr!("File", "Archivo"),
        Menu::Edit => tr!("Edit", "Editar"),
        Menu::View => tr!("View", "Ver"),
        Menu::Features => tr!("Features", "Features"),
        Menu::Actions => tr!("Actions", "Acciones"),
        Menu::Tools => tr!("Tools", "Herramientas"),
        Menu::Window => tr!("Window", "Ventana"),
        Menu::Help => tr!("Help", "Ayuda"),
    }
}

/// Botón que agrupa los menús en ventanas estrechas.
pub(crate) fn compact_menu_label() -> &'static str {
    tr!("Menu", "Menú")
}

pub(crate) fn close_label() -> &'static str {
    tr!("Close", "Cerrar")
}

pub(crate) fn minimize_label() -> &'static str {
    tr!("Minimize", "Minimizar")
}

pub(crate) fn maximize_label() -> &'static str {
    tr!("Maximize", "Maximizar")
}

pub(crate) fn restore_label() -> &'static str {
    tr!("Restore", "Restaurar")
}

/// El botón rojo y File → Quit piden cerrar con `Command::Quit`.
pub fn show(
    ui: &mut egui::Ui,
    title: &str,
    st: &MenuState<'_>,
    action: &mut HomeAction,
    window_radius: u8,
) {
    let p = palette(ui);
    let mut frame = egui::Frame::side_top_panel(ui.style()).fill(p.bg);
    // Con ventana redondeada (>4) la barra sigue la curva de las esquinas superiores.
    if window_radius > 4 {
        frame = frame.corner_radius(egui::CornerRadius {
            nw: window_radius,
            ne: window_radius,
            sw: 0,
            se: 0,
        });
    }
    let margin = frame.inner_margin;
    egui::Panel::top("title_bar").frame(frame).show(ui, |ui| {
        let (rect, bar) =
            ui.allocate_exact_size(vec2(ui.available_width(), HEIGHT), Sense::click_and_drag());

        // Accessibility: draggable title bar
        bar.widget_info(|| {
            egui::WidgetInfo::labeled(
                egui::Role::TitleBar,
                true,
                tr!(
                    "Title bar (double-click to maximize, drag to move)",
                    "Barra de título (doble clic para maximizar, arrastrar para mover)"
                ),
            )
        });

        let windows = windows_chrome(ui.ctx());
        let left_inset = if windows { spacing::SP_SM } else { MENU_LEFT };
        let right_inset = if windows {
            WIN_BUTTON_W * WIN_BUTTONS.len() as f32
        } else {
            0.0
        };

        let full = menus_width(ui, &MENUS.map(menu_title));
        let compact = rect.width() < left_inset + right_inset + full + spacing::SP_SM;
        let used = if compact {
            menus_width(ui, &[compact_menu_label()])
        } else {
            full
        };

        // El título ocupa lo que dejen libre los menús.
        let left = rect.left() + left_inset + used + spacing::SP_LG;
        let room = (rect.right() - right_inset - spacing::SP_MD - left).min(280.0);
        if room >= 80.0 {
            let galley = ellipsis_galley(ui, title, FontId::proportional(13.0), p.fg_muted, room);
            let pos = egui::pos2(
                rect.right() - right_inset - spacing::SP_MD - galley.size().x,
                rect.center().y - galley.size().y / 2.0,
            );
            ui.painter().galley(pos, galley, p.fg_muted);
        }

        let maximized = ui.input(|i| i.viewport().maximized.unwrap_or(false));
        if bar.double_clicked() {
            WinButton::Maximize.run(ui, maximized);
        }
        if bar.drag_started_by(PointerButton::Primary) {
            ui.ctx().send_viewport_cmd(ViewportCommand::StartDrag);
        }

        // Unix: los semáforos (a la izquierda) reciben el foco primero.
        let mut close = !windows && traffic_lights(ui, rect, maximized);

        let menu_rect = Rect::from_min_max(
            rect.left_top() + vec2(left_inset, 0.0),
            rect.right_bottom() - vec2(right_inset + spacing::SP_SM, 0.0),
        );
        ui.scope_builder(
            egui::UiBuilder::new()
                .max_rect(menu_rect)
                .layout(Layout::left_to_right(Align::Center)),
            |ui| {
                if compact {
                    // En ventanas estrechas los ocho menús no caben:
                    // un único botón los agrupa como submenús.
                    ui.menu_button(compact_menu_label(), |ui| {
                        menus(ui, st, action);
                    });
                } else {
                    egui::MenuBar::new().ui(ui, |ui| {
                        menus(ui, st, action);
                    });
                }
            },
        );

        // Windows: los botones (a la derecha) van tras los menús para que Tab llegue antes a los menús.
        // `rect` es el interior del panel: se amplía con su margen para tocar el borde real.
        let outer = Rect::from_min_max(
            rect.min - margin.left_top(),
            rect.max + margin.right_bottom(),
        );
        close |= windows && windows_controls(ui, outer, maximized);
        if close {
            *action = HomeAction::Command(Command::Quit);
        }
    });
}

/// Clic, o Enter/Espacio con el foco: activa un botón de ventana.
fn activated(ui: &egui::Ui, resp: &egui::Response) -> bool {
    resp.clicked()
        || (resp.has_focus()
            && ui.input(|i| i.key_pressed(egui::Key::Enter) || i.key_pressed(egui::Key::Space)))
}

pub(crate) fn shortcut_label(ctx: &egui::Context, command: Command) -> String {
    [command.shortcut(), command.alt_shortcut()]
        .into_iter()
        .flatten()
        .map(|shortcut| ctx.format_shortcut(&shortcut))
        .collect::<Vec<_>>()
        .join(" · ")
}

fn item(ui: &mut egui::Ui, command: Command, enabled: bool) -> bool {
    let mut b = egui::Button::new(command.label());
    if command.shortcut().is_some() {
        b = b.shortcut_text(shortcut_label(ui.ctx(), command));
    }
    ui.add_enabled(enabled, b).clicked()
}

fn check_item(ui: &mut egui::Ui, label: &str, selected: bool, enabled: bool) -> bool {
    ui.add_enabled(enabled, egui::Button::new(label).selected(selected))
        .clicked()
}

/// Dibuja los menús.
fn menus(ui: &mut egui::Ui, st: &MenuState<'_>, action: &mut HomeAction) {
    for (menu, entries) in commands::MENU_ENTRIES {
        ui.menu_button(menu_title(menu), |ui| {
            menu_entries(ui, entries, st, action);
        });
    }

    ui.menu_button(menu_title(Menu::Window), |ui| {
        for (i, name) in st.tabs.iter().enumerate() {
            if check_item(ui, name, i == st.active, true) {
                *action = HomeAction::SelectTab(i);
            }
        }
    });

    ui.menu_button(menu_title(Menu::Help), |ui| {
        if ui
            .button(tr!("Keyboard shortcuts…", "Atajos de teclado…"))
            .clicked()
        {
            *action = HomeAction::OpenHelp(HelpPage::Shortcuts);
        }
        if ui
            .button(tr!("About GenoTools", "Acerca de GenoTools"))
            .clicked()
        {
            *action = HomeAction::OpenHelp(HelpPage::About);
        }
    });
}

fn menu_entries(
    ui: &mut egui::Ui,
    entries: &[MenuEntry],
    st: &MenuState<'_>,
    action: &mut HomeAction,
) {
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
                    item(ui, command, enabled)
                };

                if clicked {
                    *action = command.action(st);
                }
            }
        }
    }
}

fn traffic_lights(ui: &mut egui::Ui, bar: Rect, maximized: bool) -> bool {
    let p = palette(ui);
    let mut close = false;
    let radius = 6.0;
    let gap = 20.0;
    let start = bar.left_center() + vec2(18.0, 0.0);
    let count = TRAFFIC_COLORS.len();

    let group = Rect::from_min_max(
        start - vec2(radius + 4.0, HEIGHT / 2.0),
        start + vec2(gap * (count - 1) as f32 + radius + 4.0, HEIGHT / 2.0),
    );
    let group_hovered = ui.rect_contains_pointer(group);

    let buttons = [WinButton::Close, WinButton::Minimize, WinButton::Maximize];
    let glyphs = ["×", "–", "+"];

    for i in 0..count {
        let center = start + vec2(gap * i as f32, 0.0);
        let hit = Rect::from_center_size(center, vec2(16.0, 16.0));
        let resp = ui.interact(
            hit,
            ui.scope_id().with(("traffic", i)),
            Sense::click_and_drag(),
        );
        let color = TRAFFIC_COLORS[i];
        let button = buttons[i];
        let label = button.label(maximized);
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
                TRAFFIC_GLYPH,
            );
        }

        if activated(ui, &resp) {
            close |= button.run(ui, maximized);
        }
    }
    close
}

/// Botones de ventana al estilo de Windows: minimizar, maximizar o restaurar y cerrar, pegados al borde derecho.
fn windows_controls(ui: &mut egui::Ui, bar: Rect, maximized: bool) -> bool {
    let p = palette(ui);
    let mut close = false;

    for (i, button) in WIN_BUTTONS.into_iter().enumerate() {
        let label = button.label(maximized);
        let rect = Rect::from_min_size(
            egui::pos2(
                bar.right() - WIN_BUTTON_W * (WIN_BUTTONS.len() - i) as f32,
                bar.top(),
            ),
            vec2(WIN_BUTTON_W, HEIGHT),
        );
        let resp = ui.interact(
            rect,
            ui.scope_id().with(("window_control", i)),
            Sense::click_and_drag(),
        );
        resp.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, label));
        let resp = resp.on_hover_text(label);

        let is_close = button == WinButton::Close;
        let (fill, glyph) = if resp.is_pointer_button_down_on() {
            if is_close {
                (Some(WIN_CLOSE_PRESSED), Color32::WHITE)
            } else {
                (Some(p.fg.gamma_multiply(0.2)), p.fg)
            }
        } else if resp.hovered() {
            if is_close {
                (Some(WIN_CLOSE_HOVER), Color32::WHITE)
            } else {
                (Some(p.fg.gamma_multiply(0.12)), p.fg)
            }
        } else {
            (None, p.fg)
        };
        if let Some(fill) = fill {
            ui.painter()
                .rect_filled(rect, egui::CornerRadius::ZERO, fill);
        }
        if resp.has_focus() {
            ui.painter().rect_stroke(
                rect.shrink(2.0),
                egui::CornerRadius::ZERO,
                egui::Stroke::new(1.5, p.link),
                egui::StrokeKind::Inside,
            );
        }

        let c = rect.center();
        let stroke = egui::Stroke::new(1.0, glyph);
        let painter = ui.painter();
        match button {
            WinButton::Minimize => {
                painter.line_segment([c + vec2(-5.0, 0.5), c + vec2(5.0, 0.5)], stroke);
            }
            WinButton::Maximize if maximized => {
                painter.rect_stroke(
                    Rect::from_min_size(c + vec2(-5.0, -3.0), vec2(8.0, 8.0)),
                    egui::CornerRadius::ZERO,
                    stroke,
                    egui::StrokeKind::Inside,
                );
                painter.line_segment([c + vec2(-3.0, -3.0), c + vec2(-3.0, -5.0)], stroke);
                painter.line_segment([c + vec2(-3.0, -5.0), c + vec2(5.0, -5.0)], stroke);
                painter.line_segment([c + vec2(5.0, -5.0), c + vec2(5.0, 3.0)], stroke);
                painter.line_segment([c + vec2(5.0, 3.0), c + vec2(3.0, 3.0)], stroke);
            }
            WinButton::Maximize => {
                painter.rect_stroke(
                    Rect::from_center_size(c, vec2(10.0, 10.0)),
                    egui::CornerRadius::ZERO,
                    stroke,
                    egui::StrokeKind::Inside,
                );
            }
            WinButton::Close => {
                painter.line_segment([c + vec2(-5.0, -5.0), c + vec2(5.0, 5.0)], stroke);
                painter.line_segment([c + vec2(-5.0, 5.0), c + vec2(5.0, -5.0)], stroke);
            }
        }

        if activated(ui, &resp) {
            close |= button.run(ui, maximized);
        }
    }
    close
}

/// Barra de título para diálogos embebidos: título a la izquierda y cerrar.
///
/// Devuelve true cuando se pulsa el botón de cerrar.
pub fn dialog_header(ui: &mut egui::Ui, title: &str) -> bool {
    let p = palette(ui);
    let (rect, _) = ui.allocate_exact_size(vec2(ui.available_width(), HEIGHT), Sense::hover());

    let button = Rect::from_center_size(
        egui::pos2(
            rect.right() - spacing::SP_SM - SMALL_BUTTON / 2.0,
            rect.center().y,
        ),
        vec2(SMALL_BUTTON, SMALL_BUTTON),
    );
    let left = rect.left() + spacing::SP_MD;
    let room = button.left() - spacing::SP_SM - left;
    let galley = ellipsis_galley(ui, title, FontId::proportional(13.0), p.fg, room);
    let pos = egui::pos2(left, rect.center().y - galley.size().y / 2.0);
    ui.painter().galley(pos, galley, p.fg);

    ui.scope_builder(egui::UiBuilder::new().max_rect(button), |ui| {
        svg_button(ui, icons::close(), close_label(), SMALL_BUTTON, true, false)
            .on_hover_text(close_label())
            .clicked()
    })
    .inner
}

#[cfg(test)]
mod tests {
    use super::*;
    use eframe::egui::os::OperatingSystem;
    use egui_kittest::kittest::Queryable;

    fn harness(os: OperatingSystem, width: f32, maximized: bool) -> egui_kittest::Harness<'static> {
        let mut action = HomeAction::None;
        let st = MenuState::default();
        let mut harness = egui_kittest::Harness::builder()
            .with_size(vec2(width, 120.0))
            .with_os(os)
            .with_accessibility_check(false)
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui(move |ui| show(ui, "doc", &st, &mut action, 4));
        if maximized {
            harness
                .input_mut()
                .viewports
                .entry(egui::ViewportId::ROOT)
                .or_default()
                .maximized = Some(true);
        }
        harness.run();
        harness
    }

    #[test]
    fn windows_puts_the_window_buttons_on_the_right_and_unix_on_the_left() {
        for (os, right) in [
            (OperatingSystem::Windows, true),
            (OperatingSystem::Nix, false),
            (OperatingSystem::Mac, false),
        ] {
            let harness = harness(os, 900.0, false);
            for label in [minimize_label(), maximize_label()] {
                assert!(harness.query_by_label(label).is_some(), "{label}");
            }
            let x = harness.get_by_label(close_label()).rect().center().x;
            assert_eq!(x > 800.0, right, "{os:?} {x}");
            assert_eq!(x < 100.0, !right, "{os:?} {x}");
        }
    }

    #[test]
    fn windows_buttons_fit_in_the_bar_without_overlapping() {
        for width in [600.0, 300.0] {
            let harness = harness(OperatingSystem::Windows, width, false);
            let min = harness.get_by_label(minimize_label()).rect();
            let max = harness.get_by_label(maximize_label()).rect();
            let close = harness.get_by_label(close_label()).rect();
            assert!(min.right() <= max.left() && max.right() <= close.left());
            // El Harness deja 8 px de margen propio; «Cerrar» debe tocar ese borde, no el interior del panel (16 px).
            assert!(
                (close.right() - (width - 8.0)).abs() < 0.5,
                "{width}: {close:?}"
            );
            let menu = harness
                .query_by_label(compact_menu_label())
                .or_else(|| harness.query_by_label(menu_title(Menu::Help)));
            let menu = menu.expect("menu").rect();
            assert!(menu.right() <= min.left(), "{width}: {menu:?} {min:?}");
        }
    }

    #[test]
    fn maximized_window_offers_restore_instead_of_maximize() {
        for os in [OperatingSystem::Windows, OperatingSystem::Nix] {
            let harness = harness(os, 900.0, true);
            assert!(harness.query_by_label(restore_label()).is_some(), "{os:?}");
            assert!(harness.query_by_label(maximize_label()).is_none(), "{os:?}");
        }
    }

    #[test]
    fn redo_shows_both_shortcuts() {
        let ctx = egui::Context::default();
        ctx.set_os(OperatingSystem::Nix);

        assert_eq!(shortcut_label(&ctx, Command::Redo), "Ctrl+Y · Ctrl+Shift+Z");
    }
}
