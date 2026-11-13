//! Layout helpers — reusable spatial patterns for consistent screens.
//!
//! These are thin wrappers around egui primitives that enforce the
//! spacing tokens and alignment rules from egui-layout skill.

use crate::ui::theme::spacing;
use eframe::egui::{self, Align, FontId, Layout, RichText, Stroke, Ui, Vec2};

/// Centered column with max width — for forms, dialogs, reading panes.
/// Use `max_width` 480-560 for forms, 680-800 for reading content.
pub fn centered_column(ui: &mut Ui, max_width: f32, add_contents: impl FnOnce(&mut Ui)) {
    let available = ui.available_width();
    let width = available.min(max_width);

    ui.vertical_centered_justified(|ui| {
        ui.set_width(width);
        add_contents(ui);
    });
}

/// Form grid: 2-column label/field layout with right-aligned labels.
/// Usage:
/// ```ignore
/// form_grid(ui, |ui| {
///     ui.label("Field:");
///     ui.text_edit_singleline(&mut value);
///     ui.end_row();
///     // ...
/// });
/// ```
pub fn form_grid(ui: &mut Ui, add_contents: impl FnOnce(&mut Ui)) {
    egui::Grid::new(ui.next_auto_id())
        .num_columns(2)
        .spacing([spacing::SP_MD, spacing::SP_SM])
        .striped(false)
        .show(ui, |ui| {
            add_contents(ui);
        });
}

/// Flat card frame — single Frame, no nesting.
/// Use for grouping related controls with a subtle background.
pub fn card(ui: &mut Ui, add_contents: impl FnOnce(&mut Ui)) {
    let p = crate::ui::theme::palette(ui);
    egui::Frame::new()
        .fill(p.surface)
        .stroke(Stroke::new(1.0, p.border))
        .corner_radius(4)
        .inner_margin(spacing::SP_MD)
        .show(ui, add_contents);
}

/// Action bar: primary action first (for RTL), then secondary actions.
/// Returns (primary_clicked, secondary_clicked_indices).
pub fn action_bar(ui: &mut Ui, primary: &str, secondary: &[&str]) -> (bool, Vec<bool>) {
    let p = crate::ui::theme::palette(ui);

    ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
        ui.spacing_mut().item_spacing.x = spacing::SP_SM;

        // Secondary actions (added first = appear on right)
        let mut secondary_clicked = Vec::with_capacity(secondary.len());
        for label in secondary.iter().rev() {
            let resp = ui.add(
                egui::Button::new(RichText::new(*label).color(p.fg))
                    .fill(p.surface)
                    .stroke(Stroke::new(1.0, p.border))
                    .corner_radius(4),
            );
            secondary_clicked.push(resp.clicked());
        }

        // Primary action (added last = appears on left in RTL)
        let primary_resp = ui.add(
            egui::Button::new(RichText::new(primary).color(p.on_accent))
                .fill(p.accent)
                .stroke(Stroke::NONE)
                .corner_radius(4),
        );

        (
            primary_resp.clicked(),
            secondary_clicked.into_iter().rev().collect(),
        )
    })
    .inner
}

/// Simplified action bar — just a primary button (for dialogs with one action).
pub fn primary_action(ui: &mut Ui, label: &str) -> bool {
    let p = crate::ui::theme::palette(ui);
    ui.add(
        egui::Button::new(RichText::new(label).color(p.on_accent))
            .fill(p.accent)
            .stroke(Stroke::NONE)
            .corner_radius(4),
    )
    .clicked()
}

/// Secondary action button (flat, bordered).
pub fn secondary_action(ui: &mut Ui, label: &str) -> bool {
    let p = crate::ui::theme::palette(ui);
    ui.add(
        egui::Button::new(RichText::new(label).color(p.fg))
            .fill(p.surface)
            .stroke(Stroke::new(1.0, p.border))
            .corner_radius(4),
    )
    .clicked()
}

/// Text/subtle action button.
pub fn text_action(ui: &mut Ui, label: &str) -> bool {
    let p = crate::ui::theme::palette(ui);
    ui.add(
        egui::Button::new(RichText::new(label).color(p.fg_muted))
            .fill(egui::Color32::TRANSPARENT)
            .stroke(Stroke::NONE)
            .corner_radius(4),
    )
    .clicked()
}

/// List row: fixed height (24-32px), icon + main text + muted meta on right.
/// Returns response for click handling.
pub fn list_row(
    ui: &mut Ui,
    icon: Option<egui::WidgetText>,
    main_text: &str,
    meta_text: Option<&str>,
    selected: bool,
) -> egui::Response {
    let p = crate::ui::theme::palette(ui);
    let row_height = 28.0;

    let (rect, mut resp) = ui.allocate_exact_size(
        Vec2::new(ui.available_width(), row_height),
        egui::Sense::click(),
    );

    // Accessibility: mark as selectable list item
    resp.widget_info(|| egui::WidgetInfo::labeled(egui::Role::ListItem, true, main_text));

    if selected {
        ui.painter().rect_filled(rect, 4.0, p.selection);
    } else if resp.hovered() {
        ui.painter().rect_filled(rect, 4.0, p.surface_hover);
    }

    let mut x = rect.left() + spacing::SP_SM;
    let center_y = rect.center().y;

    if let Some(icon_widget) = icon {
        let galley = ui.painter().layout_no_wrap(
            icon_widget.text().to_string(),
            FontId::proportional(16.0),
            p.fg,
        );
        let icon_rect = egui::Rect::from_min_size(
            egui::Pos2::new(x, center_y - galley.size().y / 2.0),
            galley.size(),
        );
        ui.painter().galley(icon_rect.min, galley.clone(), p.fg);
        x += galley.size().x + spacing::SP_SM;
    }

    // Main text. The selection background is a tint, so primary text is
    // readable on it in both themes; `on_accent` is only for solid accent
    // fills.
    let main_galley =
        ui.painter()
            .layout_no_wrap(main_text.to_string(), FontId::proportional(14.0), p.fg);
    let main_rect = egui::Rect::from_min_size(
        egui::Pos2::new(x, center_y - main_galley.size().y / 2.0),
        main_galley.size(),
    );
    ui.painter().galley(main_rect.min, main_galley, p.fg);

    // Meta text (right-aligned)
    if let Some(meta) = meta_text {
        let meta_galley =
            ui.painter()
                .layout_no_wrap(meta.to_string(), FontId::proportional(11.0), p.fg_muted);
        let meta_rect = egui::Rect::from_min_size(
            egui::Pos2::new(
                rect.right() - spacing::SP_SM - meta_galley.size().x,
                center_y - meta_galley.size().y / 2.0,
            ),
            meta_galley.size(),
        );
        ui.painter().galley(meta_rect.min, meta_galley, p.fg_muted);
    }

    // Keyboard activation: Enter/Space
    if resp.has_focus()
        && (ui.input(|i| i.key_pressed(egui::Key::Enter))
            || ui.input(|i| i.key_pressed(egui::Key::Space)))
    {
        resp.mark_changed();
    }

    resp
}

/// Empty state: centered message + single action.
/// Use when a list/collection has no items.
pub fn empty_state(
    ui: &mut Ui,
    message: &str,
    action_label: Option<&str>,
    on_action: Option<impl FnOnce(&mut Ui)>,
) {
    let p = crate::ui::theme::palette(ui);

    ui.vertical_centered(|ui| {
        ui.add_space(spacing::SP_XL);
        ui.label(RichText::new(message).size(14.0).color(p.fg_muted));
        if let (Some(label), Some(action)) = (action_label, on_action) {
            ui.add_space(spacing::SP_MD);
            ui.horizontal(|ui| {
                if ui
                    .add(
                        egui::Button::new(RichText::new(label).color(p.on_accent))
                            .fill(p.accent)
                            .stroke(Stroke::NONE)
                            .corner_radius(4),
                    )
                    .clicked()
                {
                    action(ui);
                }
            });
        }
        ui.add_space(spacing::SP_XL);
    });
}

/// Section header: strong label, not heading.
pub fn section_header(ui: &mut Ui, text: &str) {
    let p = crate::ui::theme::palette(ui);
    ui.label(RichText::new(text).strong().size(14.0).color(p.fg));
}

/// Small/muted section header.
pub fn section_subheader(ui: &mut Ui, text: &str) {
    let p = crate::ui::theme::palette(ui);
    ui.label(RichText::new(text).size(12.0).color(p.fg_muted));
}

/// Divider with optional label.
pub fn divider(ui: &mut Ui, label: Option<&str>) {
    let p = crate::ui::theme::palette(ui);
    ui.add_space(spacing::SP_XS);
    ui.horizontal(|ui| {
        let rect = ui
            .allocate_exact_size(Vec2::new(ui.available_width(), 1.0), egui::Sense::hover())
            .0;
        ui.painter().line_segment(
            [rect.left_top(), rect.right_top()],
            Stroke::new(1.0, p.divider),
        );
        if let Some(text) = label {
            ui.add_space(spacing::SP_SM);
            ui.label(RichText::new(text).size(11.0).color(p.fg_subtle));
            ui.add_space(spacing::SP_SM);
            let rect2 = ui
                .allocate_exact_size(Vec2::new(ui.available_width(), 1.0), egui::Sense::hover())
                .0;
            ui.painter().line_segment(
                [rect2.left_top(), rect2.right_top()],
                Stroke::new(1.0, p.divider),
            );
        }
    });
    ui.add_space(spacing::SP_XS);
}

/// Two-column equal split.
pub fn two_columns(ui: &mut Ui, left: impl FnOnce(&mut Ui), right: impl FnOnce(&mut Ui)) {
    ui.columns(2, |cols| {
        left(&mut cols[0]);
        right(&mut cols[1]);
    });
}

/// Three-column equal split.
pub fn three_columns(
    ui: &mut Ui,
    c1: impl FnOnce(&mut Ui),
    c2: impl FnOnce(&mut Ui),
    c3: impl FnOnce(&mut Ui),
) {
    ui.columns(3, |cols| {
        c1(&mut cols[0]);
        c2(&mut cols[1]);
        c3(&mut cols[2]);
    });
}

/// Responsive panel: collapses to vertical stack below ~700px available width.
pub fn responsive_panel(
    ui: &mut Ui,
    min_sidebar_width: f32,
    sidebar: impl FnOnce(&mut Ui),
    main: impl FnOnce(&mut Ui),
) {
    let available = ui.available_width();
    if available < 700.0 {
        // Stack vertically
        ui.vertical(|ui| {
            sidebar(ui);
            ui.add_space(spacing::SP_MD);
            main(ui);
        });
    } else {
        // Side-by-side
        ui.horizontal(|ui| {
            let sidebar_width = available.max(min_sidebar_width).min(320.0);
            ui.allocate_ui(Vec2::new(sidebar_width, ui.available_height()), |ui| {
                sidebar(ui);
            });
            ui.add_space(spacing::SP_MD);
            ui.allocate_ui(
                Vec2::new(ui.available_width(), ui.available_height()),
                |ui| {
                    main(ui);
                },
            );
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ui::theme::Palette;

    /// Compone un color con alfa premultiplicado sobre un fondo opaco.
    fn blend(over: egui::Color32, under: egui::Color32) -> egui::Color32 {
        let alpha = over.a() as f32 / 255.0;
        let channel =
            |over: u8, under: u8| (over as f32 + under as f32 * (1.0 - alpha)).round() as u8;
        egui::Color32::from_rgb(
            channel(over.r(), under.r()),
            channel(over.g(), under.g()),
            channel(over.b(), under.b()),
        )
    }

    fn luminance(color: egui::Color32) -> f32 {
        fn linear(channel: u8) -> f32 {
            let value = channel as f32 / 255.0;
            if value <= 0.04045 {
                value / 12.92
            } else {
                ((value + 0.055) / 1.055).powf(2.4)
            }
        }

        0.2126 * linear(color.r()) + 0.7152 * linear(color.g()) + 0.0722 * linear(color.b())
    }

    fn contrast(first: egui::Color32, second: egui::Color32) -> f32 {
        let first = luminance(first);
        let second = luminance(second);
        let (lighter, darker) = if first > second {
            (first, second)
        } else {
            (second, first)
        };
        (lighter + 0.05) / (darker + 0.05)
    }

    #[test]
    fn selected_row_text_has_adequate_contrast_in_both_themes() {
        for palette in [Palette::DARK, Palette::LIGHT] {
            let background = blend(palette.selection, palette.surface);
            let ratio = contrast(palette.fg, background);

            assert!(
                ratio >= 4.5,
                "selected row text contrast is only {ratio:.2}:1 for {palette:?}"
            );
        }
    }
}
