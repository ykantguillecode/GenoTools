//! Layout helpers — reusable spatial patterns for consistent screens.
//!
//! These are thin wrappers around egui primitives that enforce the app's
//! spacing tokens and alignment conventions.

use crate::ui::theme::spacing;
use eframe::egui::{
    self, Align, Color32, FontId, Layout, RichText, Stroke, Ui, Vec2,
    text::{LayoutJob, TextFormat, TextWrapping},
};
use std::sync::Arc;

pub const SETTINGS_SIDEBAR_W: f32 = 160.0;
pub const TITLEBAR_H: f32 = 32.0;
pub const TOOLBAR_H: f32 = 36.0;
pub const TOOL_BUTTON: f32 = 32.0;
pub const DOC_TABS_H: f32 = 30.0;
pub const DOC_HEADER_H: f32 = 32.0;
pub const VIEW_TABS_H: f32 = 28.0;
pub const MINIMAP_H: f32 = 22.0;
pub const INFO_BAR_H: f32 = 24.0;
pub const SIDE_STRIP_W: f32 = 36.0;
/// Side strip buttons; six of them must fit a 600×400 window.
pub const STRIP_BUTTON: f32 = 28.0;
/// Small icon buttons inside tabs and rows.
pub const SMALL_BUTTON: f32 = 20.0;
/// Botones de icono de cabeceras y filas (`svg_action`): icono de 15 px.
pub const ACTION_BUTTON: f32 = 24.0;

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

/// SVG icon-only button; `label` is its accessible name. Callers add the tooltip.
pub fn svg_button(
    ui: &mut Ui,
    icon: egui::ImageSource<'static>,
    label: &str,
    side: f32,
    enabled: bool,
    selected: bool,
) -> egui::Response {
    let p = crate::ui::theme::palette(ui);
    let tint = if enabled { p.fg } else { p.fg_subtle };
    // Solo ACTION_BUTTON (svg_action) usa icono más grande (legible sin agrandar la fila).
    let icon_side = (side * if side == ACTION_BUTTON { 0.62 } else { 0.56 }).round();
    let image = egui::Image::new(icon)
        .tint(tint)
        .fit_to_exact_size(Vec2::splat(icon_side));

    // Sin `ui.scope`: un ui hijo impediría que la barra salte de fila.
    let previous = ui.spacing().clone();
    ui.spacing_mut().button_padding = Vec2::splat((side - icon_side) / 2.0);
    ui.spacing_mut().interact_size = Vec2::splat(side);
    // Con animaciones, el fondo de hover lo pinta `motion` (interpolado) en vez de egui (instantáneo).
    let animate = enabled && !selected && crate::ui::motion::enabled(ui.ctx());
    let hover_bg = ui.visuals().widgets.hovered.weak_bg_fill;
    let previous_visuals = animate.then(|| ui.visuals().clone());
    let bg_slot = animate.then(|| ui.painter().add(egui::Shape::Noop));
    if animate {
        ui.visuals_mut().widgets.hovered.weak_bg_fill = Color32::TRANSPARENT;
    }
    let response = ui.add_enabled(
        enabled,
        egui::Button::image(image)
            .selected(selected)
            .frame_when_inactive(selected)
            .min_size(Vec2::splat(side)),
    );
    *ui.spacing_mut() = previous;
    if let (Some(visuals), Some(slot)) = (previous_visuals, bg_slot) {
        *ui.visuals_mut() = visuals;
        let t = crate::ui::motion::hover_t(ui, &response);
        let bg = crate::ui::motion::lerp_color(Color32::TRANSPARENT, hover_bg, t);
        ui.painter().set(
            slot,
            egui::Shape::rect_filled(
                response.rect,
                ui.visuals().widgets.hovered.corner_radius,
                bg,
            ),
        );
    }

    response
        .widget_info(|| egui::WidgetInfo::selected(egui::Role::Button, enabled, selected, label));

    response
}

/// Botón pequeño de solo icono; `label` (ya traducido) es el nombre accesible y el tooltip.
pub fn svg_action(ui: &mut Ui, icon: egui::ImageSource<'static>, label: &str) -> egui::Response {
    tip(
        svg_button(ui, icon, label, ACTION_BUTTON, true, false),
        label,
    )
}

/// Tooltip de un botón de icono; no se muestra si el usuario desactivó los tooltips.
pub fn tip(response: egui::Response, text: &str) -> egui::Response {
    if crate::ui::settings::show_tooltips() {
        response.on_hover_text(text)
    } else {
        response
    }
}

/// Altura de las filas de lista; más baja con «filas compactas».
pub fn row_height(compact: bool) -> f32 {
    if compact { 20.0 } else { 24.0 }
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
/// With a `disabled_reason` the primary button is disabled and explains why.
/// Returns (primary_clicked, secondary_clicked_indices).
pub fn action_bar(
    ui: &mut Ui,
    primary: &str,
    disabled_reason: Option<&str>,
    secondary: &[&str],
) -> (bool, Vec<bool>) {
    ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
        ui.spacing_mut().item_spacing.x = spacing::SP_SM;

        let mut response =
            action_button(ui, primary, ActionKind::Primary, disabled_reason.is_none());
        if let Some(reason) = disabled_reason {
            response = response.on_disabled_hover_text(reason);
        }

        let secondary = secondary
            .iter()
            .map(|label| action_button(ui, label, ActionKind::Secondary, true).clicked())
            .collect();

        (response.clicked(), secondary)
    })
    .inner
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
    let height = row_height(crate::ui::settings::compact_rows());
    list_row_sized(ui, icon, main_text, meta_text, selected, height)
}

/// `list_row` con altura explícita (la vista previa de ajustes usa el borrador).
pub fn list_row_sized(
    ui: &mut Ui,
    icon: Option<egui::WidgetText>,
    main_text: &str,
    meta_text: Option<&str>,
    selected: bool,
    row_height: f32,
) -> egui::Response {
    let p = crate::ui::theme::palette(ui);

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

#[cfg(test)]
mod svg_action_tests {
    use super::*;
    use egui_kittest::kittest::Queryable as _;

    #[test]
    fn svg_action_has_accessible_label() {
        let harness = egui_kittest::Harness::new_ui(|ui| {
            crate::ui::fonts::setup(ui.ctx());
            svg_action(ui, crate::ui::icons::refresh(), "Refresh");
        });
        harness.get_by_label("Refresh");
    }

    #[test]
    fn compact_rows_reduces_row_height() {
        let height = |compact: bool| {
            crate::ui::settings::set_current(crate::ui::settings::Settings {
                compact_rows: compact,
                ..Default::default()
            });
            let mut got = 0.0;
            let mut harness = egui_kittest::Harness::new_ui(|ui| {
                got = list_row(ui, None, "row", Some("meta"), false).rect.height();
            });
            harness.run();
            drop(harness);
            got
        };
        let (normal, compact) = (height(false), height(true));
        crate::ui::settings::set_current(crate::ui::settings::Settings::default());
        assert!(compact < normal, "{compact} < {normal}");
        assert_eq!((normal, compact), (row_height(false), row_height(true)));
    }
}
