//! Layout helpers — reusable spatial patterns for consistent screens.
//!
//! These are thin wrappers around egui primitives that enforce the
//! spacing tokens and alignment rules from egui-layout skill.

use crate::ui::theme::{palette, spacing};
use eframe::egui::{
    self, Align, Color32, FontId, Layout, RichText, Stroke, Ui, Vec2,
    text::{LayoutJob, TextFormat, TextWrapping},
};
use std::sync::Arc;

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

/// A custom widget is activated by a pointer click or by Enter/Space while it
/// has focus. Custom widgets report the keyboard path with `mark_changed()`;
/// callers must accept both signals or keyboard activation is silently lost.
pub fn activated(response: &egui::Response) -> bool {
    response.clicked() || response.changed()
}

/// Small icon-only button with a real accessible name and a tooltip.
///
/// The visible glyph stays compact, but screen readers and kittest queries see
/// the action name instead of “×” or “↑”.
pub fn icon_button(ui: &mut Ui, glyph: &str, label: &str) -> egui::Response {
    let response = ui.small_button(glyph).on_hover_text(label);

    response.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, label));

    response
}

/// Large toolbar button: icon above label, fixed size (64×52).
/// Used in Home toolbar for main actions (New, Open, Import).
pub fn toolbar_button(
    ui: &mut Ui,
    icon: egui::ImageSource<'static>,
    label: &str,
) -> egui::Response {
    let p = crate::ui::theme::palette(ui);
    let size = egui::vec2(64.0, 52.0);
    let (rect, mut response) = ui.allocate_exact_size(size, egui::Sense::click());

    // Accessibility: mark as button with label
    response.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, label));

    if ui.is_rect_visible(rect) {
        let bg = if response.hovered() || response.is_pointer_button_down_on() {
            p.surface_hover
        } else {
            p.surface
        };

        ui.painter().rect_filled(rect, 4.0, bg);
        ui.painter().rect_stroke(
            rect,
            4.0,
            egui::Stroke::new(1.0, p.border),
            egui::StrokeKind::Outside,
        );
        if response.has_focus() {
            ui.painter().rect_stroke(
                rect.shrink(1.0),
                4.0,
                egui::Stroke::new(2.0, p.link),
                egui::StrokeKind::Inside,
            );
        }

        let color = if response.hovered() { p.fg } else { p.fg_muted };

        let icon_rect = egui::Rect::from_center_size(
            rect.center_top() + egui::vec2(0.0, 18.0),
            egui::vec2(22.0, 22.0),
        );
        egui::Image::new(icon).tint(color).paint_at(ui, icon_rect);

        ui.painter().text(
            rect.center_bottom() - egui::vec2(0.0, 11.0),
            egui::Align2::CENTER_CENTER,
            label,
            egui::FontId::proportional(12.0),
            color,
        );
    }

    // Keyboard activation: Enter/Space
    if response.has_focus()
        && (ui.input(|i| i.key_pressed(egui::Key::Enter))
            || ui.input(|i| i.key_pressed(egui::Key::Space)))
    {
        response.mark_changed();
    }

    response
}

/// Visual weight of a dialog action.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ActionKind {
    Primary,
    Destructive,
    Secondary,
}

/// Botón de acción de diálogo con jerarquía visual explícita.
pub fn action_button(ui: &mut Ui, label: &str, kind: ActionKind, enabled: bool) -> egui::Response {
    let p = crate::ui::theme::palette(ui);

    let button = match kind {
        ActionKind::Primary => egui::Button::new(RichText::new(label).color(p.on_accent))
            .fill(p.accent)
            .stroke(Stroke::NONE),
        ActionKind::Destructive => egui::Button::new(RichText::new(label).color(p.danger))
            .fill(p.surface)
            .stroke(Stroke::new(1.0, p.danger)),
        ActionKind::Secondary => egui::Button::new(RichText::new(label).color(p.fg))
            .fill(p.surface)
            .stroke(Stroke::new(1.0, p.border)),
    };

    ui.add_enabled(enabled, button.corner_radius(4))
}

/// Barra de acciones de diálogo.
///
/// La acción primaria queda en el extremo derecho, la destructiva a su
/// izquierda y las secundarias a la izquierda de ambas. Devuelve
/// `(primaria, destructiva, secundarias)` en el orden en que se pasan.
pub fn dialog_action_bar(
    ui: &mut Ui,
    primary: &str,
    destructive: Option<&str>,
    secondary: &[&str],
) -> (bool, bool, Vec<bool>) {
    ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
        ui.spacing_mut().item_spacing.x = spacing::SP_SM;

        // En RTL el primer widget queda más a la derecha.
        let primary = action_button(ui, primary, ActionKind::Primary, true).clicked();

        let destructive = destructive
            .is_some_and(|label| action_button(ui, label, ActionKind::Destructive, true).clicked());

        let secondary = secondary
            .iter()
            .map(|label| action_button(ui, label, ActionKind::Secondary, true).clicked())
            .collect();

        (primary, destructive, secondary)
    })
    .inner
}

/// Action bar for dialogs with only primary and secondary actions.
/// Returns (primary_clicked, secondary_clicked_indices).
pub fn action_bar(ui: &mut Ui, primary: &str, secondary: &[&str]) -> (bool, Vec<bool>) {
    let (primary, _, secondary) = dialog_action_bar(ui, primary, None, secondary);
    (primary, secondary)
}

/// Simplified action bar — just a primary button (for dialogs with one action).
pub fn primary_action(ui: &mut Ui, label: &str) -> bool {
    crate::ui::theme::primary_button(ui, label).clicked()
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

/// Compone una sola línea con ellipsis cuando no cabe en `max_width`.
///
/// Se usa tanto en filas de lista como en el título de la ventana para que
/// los nombres largos no invadan los metadatos ni los menús.
pub fn ellipsis_galley(
    ui: &Ui,
    text: &str,
    font_id: FontId,
    color: Color32,
    max_width: f32,
) -> Arc<egui::Galley> {
    let mut job = LayoutJob::single_section(
        text.to_owned(),
        TextFormat {
            font_id,
            color,
            ..Default::default()
        },
    );
    job.wrap = TextWrapping {
        max_width: max_width.max(0.0),
        max_rows: 1,
        break_anywhere: true,
        overflow_character: Some('…'),
    };
    ui.painter().layout_job(job)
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
    if resp.has_focus() {
        ui.painter().rect_stroke(
            rect.shrink(1.0),
            4.0,
            egui::Stroke::new(2.0, p.link),
            egui::StrokeKind::Inside,
        );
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

    // Metadatos a la derecha. Se calculan antes que el texto principal para
    // reservarles su ancho y truncar el nombre con ellipsis.
    let meta_galley = meta_text.map(|meta| {
        ui.painter()
            .layout_no_wrap(meta.to_string(), FontId::proportional(11.0), p.fg_muted)
    });
    let text_right = meta_galley
        .as_ref()
        .map_or(rect.right() - spacing::SP_SM, |meta| {
            rect.right() - spacing::SP_SM - meta.size().x - spacing::SP_XS
        });

    // Main text. The selection background is a tint, so primary text is
    // readable on it in both themes; `on_accent` is only for solid accent
    // fills.
    let main_galley = ellipsis_galley(
        ui,
        main_text,
        FontId::proportional(14.0),
        p.fg,
        text_right - x,
    );
    let main_rect = egui::Rect::from_min_size(
        egui::Pos2::new(x, center_y - main_galley.size().y / 2.0),
        main_galley.size(),
    );
    ui.painter().galley(main_rect.min, main_galley, p.fg);

    if let Some(meta_galley) = meta_galley {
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
        }
        ui.add_space(spacing::SP_XL);
    });
}

/// Section header: strong label, not heading.
pub fn section_header(ui: &mut Ui, text: &str) {
    let p = crate::ui::theme::palette(ui);
    ui.label(
        RichText::new(text)
            .family(crate::ui::fonts::bold())
            .size(14.0)
            .color(p.fg),
    );
}

/// Consistent collapsible header with id_salt for persistence.
/// Use instead of raw CollapsingHeader to ensure consistent open/close state.
pub fn collapsing_header(
    ui: &mut Ui,
    title: &str,
    id_salt: &str,
    default_open: bool,
    add_contents: impl FnOnce(&mut Ui),
) {
    egui::CollapsingHeader::new(title)
        .id_salt(id_salt)
        .default_open(default_open)
        .show(ui, add_contents);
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

/// Consistent modal/dialog frame.
/// Use for dialog contents to ensure consistent padding, background, and border.
#[allow(dead_code)]
pub fn modal_frame(ui: &mut Ui, add_contents: impl FnOnce(&mut Ui)) {
    let p = palette(ui);
    egui::Frame::new()
        .fill(p.bg)
        .stroke(Stroke::new(1.0, p.border_strong))
        .corner_radius(6.0)
        .inner_margin(spacing::SP_LG)
        .show(ui, add_contents);
}

/// Export actions row: primary buttons that open save dialogs.
/// `actions` is a slice of (label, save_dialog_closure).
/// The closure should return Some(path) if user confirmed, None if cancelled.
#[allow(dead_code)]
pub fn export_actions(ui: &mut Ui, actions: &[(&str, &dyn Fn() -> Option<std::path::PathBuf>)]) {
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = spacing::SP_SM;
        for (label, save_dialog) in actions {
            if primary_action(ui, label) {
                let _ = save_dialog();
            }
        }
    });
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
