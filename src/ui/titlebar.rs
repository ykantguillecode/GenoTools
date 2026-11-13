use crate::ui::theme::palette;
use eframe::egui::{
    self, Align, Align2, Color32, FontId, Layout, PointerButton, Rect, Sense, ViewportCommand, vec2,
};

use crate::home::HomeAction;
use crate::seqview::DocTab;

const HEIGHT: f32 = 32.0;
const MENU_LEFT: f32 = 84.0;

/// macOS traffic light colors from theme
fn traffic_colors(p: &crate::ui::theme::Palette) -> [Color32; 3] {
    [p.danger, p.warning, p.success]
}

/// Lo que los menús necesitan saber del estado de la aplicación.
pub struct MenuState {
    pub has_doc: bool,
    pub can_undo: bool,
    pub can_redo: bool,
    pub has_selection: bool,
    pub tab: Option<DocTab>,
    pub tabs: Vec<String>,
    pub active: usize,
    pub has_session_path: bool,
    pub sequence_docs: usize,
}

/// Devuelve true si se ha pedido cerrar la aplicación (botón rojo o File → Quit).
pub fn show(ui: &mut egui::Ui, title: &str, st: &MenuState, action: &mut HomeAction) -> bool {
    let p = palette(ui);
    let mut close = false;
    egui::Panel::top("title_bar")
        .frame(egui::Frame::side_top_panel(ui.style()).fill(Color32::TRANSPARENT))
        .show(ui, |ui| {
            let (rect, bar) =
                ui.allocate_exact_size(vec2(ui.available_width(), HEIGHT), Sense::click_and_drag());

            ui.painter().text(
                rect.right_center() - vec2(14.0, 0.0),
                Align2::RIGHT_CENTER,
                title,
                FontId::proportional(13.0),
                p.fg_muted,
            );

            let maximized = ui.input(|i| i.viewport().maximized.unwrap_or(false));
            if bar.double_clicked() {
                ui.ctx()
                    .send_viewport_cmd(ViewportCommand::Maximized(!maximized));
            }
            if bar.drag_started_by(PointerButton::Primary) {
                ui.ctx().send_viewport_cmd(ViewportCommand::StartDrag);
            }

            close = traffic_lights(ui, rect, maximized);

            let menu_rect = Rect::from_min_max(
                rect.left_top() + vec2(MENU_LEFT, 0.0),
                rect.right_bottom() - vec2(110.0, 0.0),
            );
            ui.scope_builder(
                egui::UiBuilder::new()
                    .max_rect(menu_rect)
                    .layout(Layout::left_to_right(Align::Center)),
                |ui| {
                    egui::MenuBar::new().ui(ui, |ui| {
                        if menus(ui, st, action) {
                            close = true;
                        }
                    });
                },
            );
        });
    close
}

fn item(ui: &mut egui::Ui, label: &str, shortcut: &str, enabled: bool) -> bool {
    let mut b = egui::Button::new(label);
    if !shortcut.is_empty() {
        b = b.shortcut_text(shortcut);
    }
    ui.add_enabled(enabled, b).clicked()
}

fn check_item(ui: &mut egui::Ui, label: &str, selected: bool, enabled: bool) -> bool {
    ui.add_enabled(enabled, egui::Button::new(label).selected(selected))
        .clicked()
}

/// Dibuja los menús; devuelve true si se ha elegido Quit.
fn menus(ui: &mut egui::Ui, st: &MenuState, action: &mut HomeAction) -> bool {
    let mut quit = false;

    ui.menu_button("File", |ui| {
        // Guardar actúa sobre la sesión completa, no solo sobre la
        // pestaña activa; por eso también está disponible desde Home.
        let can_save = st.sequence_docs >= 1;

        if item(ui, "New Sequence", "", true) {
            *action = HomeAction::NewSequence;
        }
        if item(ui, "Open File…", "", true) {
            *action = HomeAction::OpenFile;
        }
        if item(ui, "Open Session…", "", true) {
            *action = HomeAction::OpenSession;
        }
        if item(ui, "Open Folder…", "", true) {
            *action = HomeAction::OpenFolder;
        }
        ui.separator();
        if item(ui, "Save", "Ctrl+S", can_save) {
            *action = HomeAction::Save;
        }
        if item(ui, "Save As…", "Ctrl+Shift+S", can_save) {
            *action = HomeAction::SaveAs;
        }
        if item(ui, "Save All", "", can_save) {
            *action = HomeAction::SaveAll;
        }
        if item(ui, "Export Sequence…", "", st.has_doc) {
            *action = HomeAction::Export;
        }
        ui.separator();

        if item(ui, "Save Session", "Ctrl+Alt+S", can_save) {
            *action = HomeAction::SaveSession;
        }

        if item(ui, "Save Session As…", "Ctrl+Alt+Shift+S", can_save) {
            *action = HomeAction::SaveSessionAs;
        }
        ui.separator();
        if item(ui, "Close Tab", "", st.active != 0) {
            *action = HomeAction::CloseTab(st.active);
        }
        if item(ui, "Quit", "", true) {
            quit = true;
        }
    });

    ui.menu_button("Edit", |ui| {
        if item(ui, "Undo", "Ctrl+Z", st.can_undo) {
            *action = HomeAction::Undo;
        }
        if item(ui, "Redo", "Ctrl+Y", st.can_redo) {
            *action = HomeAction::Redo;
        }
        ui.separator();
        if item(ui, "Copy", "Ctrl+C", st.has_selection) {
            *action = HomeAction::Copy;
        }
        if item(ui, "Select All", "Ctrl+A", st.has_doc) {
            *action = HomeAction::SelectAll;
        }
        ui.separator();
        if item(ui, "Find…", "Ctrl+F", st.has_doc) {
            *action = HomeAction::Find;
        }
        ui.separator();
        if item(ui, "Duplicate Document", "", st.has_doc) {
            *action = HomeAction::DuplicateDocument;
        }
        if item(ui, "Open Selection in New Tab", "", st.has_selection) {
            *action = HomeAction::OpenSelection;
        }
        if item(ui, "Create Document from Selection", "", st.has_selection) {
            *action = HomeAction::CreateFromSelection;
        }
        ui.separator();
        if item(ui, "Create Versioned Copy", "", st.has_doc) {
            *action = HomeAction::CreateVersionedCopy;
        }
        if item(ui, "Generate Report…", "", st.has_doc) {
            *action = HomeAction::GenerateReport;
        }
        if item(ui, "Save Versioned Copy…", "", st.has_session_path) {
            *action = HomeAction::SaveVersionedCopy;
        }
    });

    ui.menu_button("View", |ui| {
        for (tab, name) in [
            (DocTab::Map, "Map"),
            (DocTab::Sequence, "Sequence"),
            (DocTab::Enzymes, "Enzymes"),
            (DocTab::Primers, "Primers"),
        ] {
            if check_item(ui, name, st.tab == Some(tab), st.has_doc) {
                *action = HomeAction::SetDocTab(tab);
            }
        }
        ui.separator();
        if item(ui, "Reset Zoom", "", st.has_doc) {
            *action = HomeAction::ResetZoom;
        }
    });

    ui.menu_button("Actions", |ui| {
        if item(ui, "PCR", "", st.has_doc) {
            *action = HomeAction::TogglePcrPanel;
        }
        if item(ui, "Gel", "", st.has_doc) {
            *action = HomeAction::ToggleGelPanel;
        }
        if item(ui, "Overlap Extension PCR", "", st.sequence_docs >= 2) {
            *action = HomeAction::OpenAssembly;
        }
    });

    ui.menu_button("Tools", |ui| {
        if item(ui, "Align Sequences…", "", st.sequence_docs >= 1) {
            *action = HomeAction::OpenAlignmentDialog;
        }
        ui.separator();
        if item(ui, "Common Features Panel", "", st.sequence_docs >= 1) {
            *action = HomeAction::ToggleCommonFeaturesPanel;
        }
        if item(ui, "Scan for Common Features", "", st.sequence_docs >= 1) {
            *action = HomeAction::ScanCommonFeatures;
        }
        if item(ui, "Feature Library…", "", st.sequence_docs >= 1) {
            *action = HomeAction::OpenFeatureLibrary;
        }
    });

    ui.menu_button("Window", |ui| {
        for (i, name) in st.tabs.iter().enumerate() {
            if check_item(ui, name, i == st.active, true) {
                *action = HomeAction::SelectTab(i);
            }
        }
    });

    ui.menu_button("Help", |ui| {
        ui.label(format!("gene-rs {}", env!("CARGO_PKG_VERSION")));
    });

    quit
}

fn traffic_lights(ui: &mut egui::Ui, bar: Rect, maximized: bool) -> bool {
    let p = palette(ui);
    let mut close = false;
    let radius = 6.0;
    let gap = 20.0;
    let start = bar.left_center() + vec2(18.0, 0.0);

    let group = Rect::from_min_max(
        start - vec2(radius + 4.0, HEIGHT / 2.0),
        start + vec2(gap * 2.0 + radius + 4.0, HEIGHT / 2.0),
    );
    let group_hovered = ui.rect_contains_pointer(group);

    let colors = traffic_colors(&p);
    let labels = ["Close", "Minimize", "Maximize"];
    let glyphs = ["×", "–", "+"];

    for (i, (color, label, glyph)) in colors
        .iter()
        .zip(labels)
        .zip(glyphs)
        .map(|((c, l), g)| (c, l, g))
        .enumerate()
    {
        let center = start + vec2(gap * i as f32, 0.0);
        let hit = Rect::from_center_size(center, vec2(16.0, 16.0));
        let resp = ui.interact(hit, ui.scope_id().with(("traffic", i)), Sense::click());
        let fill = if resp.is_pointer_button_down_on() {
            color.gamma_multiply(0.7)
        } else {
            *color
        };
        ui.painter().circle_filled(center, radius, fill);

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

        if resp.clicked() {
            let ctx = ui.ctx();
            match i {
                0 => close = true,
                1 => ctx.send_viewport_cmd(ViewportCommand::Minimized(true)),
                _ => ctx.send_viewport_cmd(ViewportCommand::Maximized(!maximized)),
            }
        }

        // Keyboard activation: Enter/Space
        if resp.has_focus()
            && (ui.input(|i| i.key_pressed(egui::Key::Enter))
                || ui.input(|i| i.key_pressed(egui::Key::Space)))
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

            let maximized = ui.input(|i| i.viewport().maximized.unwrap_or(false));

            if bar.double_clicked() {
                ui.ctx()
                    .send_viewport_cmd(ViewportCommand::Maximized(!maximized));
            }

            if bar.drag_started_by(PointerButton::Primary) {
                ui.ctx().send_viewport_cmd(ViewportCommand::StartDrag);
            }

            // Mismo dibujo y comportamiento que en la ventana principal.
            close = traffic_lights(ui, rect, maximized);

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
