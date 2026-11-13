//! Standardized widgets — thin wrappers enforcing consistent look & validation.
//!
//! All widgets read colors/strokes from the theme. No hardcoded values.

use crate::ui::theme::spacing;
use eframe::egui::{self, Color32, RichText, Stroke, Ui};

/// Validated text field — shows inline error when validation fails.
/// Returns (response, is_valid).
pub fn validated_text_field(
    ui: &mut Ui,
    label: &str,
    value: &mut String,
    validator: impl FnOnce(&str) -> Result<(), String>,
) -> (egui::Response, bool) {
    let p = crate::ui::theme::palette(ui);

    ui.horizontal(|ui| {
        ui.add_space(spacing::SP_SM);
        ui.label(RichText::new(label).size(13.0).color(p.fg_muted));
        ui.add_space(spacing::SP_SM);

        let resp = ui.add(
            egui::TextEdit::singleline(value)
                .desired_width(f32::INFINITY)
                .margin(egui::Vec2::new(spacing::SP_SM, spacing::SP_XS)),
        );

        let mut is_valid = true;
        if (resp.lost_focus() || ui.input(|i| i.key_pressed(egui::Key::Enter)))
            && let Err(msg) = validator(value.as_str())
        {
            is_valid = false;
            ui.label(RichText::new(msg).size(11.0).color(p.danger));
        }

        if !is_valid {
            ui.painter().rect_stroke(
                resp.rect.expand(1.0),
                4.0,
                Stroke::new(1.5, p.danger),
                egui::StrokeKind::Outside,
            );
        }

        (resp, is_valid)
    })
    .inner
}

/// Combo box with label — consistent sizing.
pub fn combo_box<T: PartialEq + Clone>(
    ui: &mut Ui,
    label: &str,
    value: &mut T,
    options: &[(T, &str)],
    width: f32,
) -> egui::Response {
    let p = crate::ui::theme::palette(ui);

    ui.horizontal(|ui| {
        ui.add_space(spacing::SP_SM);
        ui.label(RichText::new(label).size(13.0).color(p.fg_muted));
        ui.add_space(spacing::SP_SM);

        let current_label = options
            .iter()
            .find(|(v, _)| v == value)
            .map(|(_, l)| *l)
            .unwrap_or("");

        egui::ComboBox::from_id_salt(ui.next_auto_id())
            .width(width)
            .selected_text(current_label)
            .show_ui(ui, |ui| {
                for (opt_val, opt_label) in options {
                    ui.selectable_value(value, opt_val.clone(), *opt_label);
                }
            })
            .response
    })
    .inner
}

/// Checkbox row: label + checkbox + optional help text (muted, right-aligned).
pub fn checkbox_row(
    ui: &mut Ui,
    label: &str,
    value: &mut bool,
    help: Option<&str>,
) -> egui::Response {
    let p = crate::ui::theme::palette(ui);

    ui.horizontal(|ui| {
        ui.add_space(spacing::SP_SM);
        let resp = ui.checkbox(value, "");
        ui.label(RichText::new(label).size(13.0).color(p.fg));
        if let Some(h) = help {
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                ui.label(RichText::new(h).size(11.0).color(p.fg_subtle));
            });
        }
        resp
    })
    .inner
}

/// Number input with stepper — clamps to range, shows unit suffix.
pub fn number_input(
    ui: &mut Ui,
    label: &str,
    value: &mut f64,
    range: std::ops::RangeInclusive<f64>,
    step: f64,
    unit: &str,
    decimals: usize,
) -> egui::Response {
    let p = crate::ui::theme::palette(ui);

    ui.horizontal(|ui| {
        ui.add_space(spacing::SP_SM);
        ui.label(RichText::new(label).size(13.0).color(p.fg_muted));
        ui.add_space(spacing::SP_SM);

        ui.add(
            egui::DragValue::new(value)
                .speed(step)
                .range(range)
                .suffix(unit)
                .custom_formatter(move |v, _| format!("{:.prec$}{}", v, unit, prec = decimals))
                .custom_parser(move |s| {
                    let s = s.trim_end_matches(unit).trim();
                    s.parse::<f64>().ok()
                }),
        )
    })
    .inner
}

/// Integer number input with stepper.
pub fn int_input(
    ui: &mut Ui,
    label: &str,
    value: &mut i64,
    range: std::ops::RangeInclusive<i64>,
    step: i64,
    unit: &str,
) -> egui::Response {
    let p = crate::ui::theme::palette(ui);

    ui.horizontal(|ui| {
        ui.add_space(spacing::SP_SM);
        ui.label(RichText::new(label).size(13.0).color(p.fg_muted));
        ui.add_space(spacing::SP_SM);

        ui.add(
            egui::DragValue::new(value)
                .speed(step as f64)
                .range(range)
                .suffix(unit),
        )
    })
    .inner
}

/// File picker row — label + path display + "Browse" button.
/// `on_browse` should open a native dialog and return the selected path.
pub fn file_picker(
    ui: &mut Ui,
    label: &str,
    path: &mut Option<std::path::PathBuf>,
    on_browse: impl FnOnce() -> Option<std::path::PathBuf>,
) -> egui::Response {
    let p = crate::ui::theme::palette(ui);

    ui.horizontal(|ui| {
        ui.add_space(spacing::SP_SM);
        ui.label(RichText::new(label).size(13.0).color(p.fg_muted));
        ui.add_space(spacing::SP_SM);

        let display = path
            .as_ref()
            .and_then(|p| p.file_name())
            .and_then(|n| n.to_str())
            .unwrap_or("No file selected");

        let resp = ui.add(
            egui::Button::new(RichText::new(display).size(12.0).color(p.fg_muted))
                .fill(p.surface)
                .stroke(Stroke::new(1.0, p.border))
                .corner_radius(4)
                .sense(egui::Sense::click()),
        );

        if resp.clicked()
            && let Some(selected) = on_browse()
        {
            *path = Some(selected);
        }

        if path.is_some() {
            ui.add_space(spacing::SP_XS);
            if ui.small_button("✕").on_hover_text("Clear").clicked() {
                *path = None;
            }
        }

        resp
    })
    .inner
}

/// Toast banner — transient message at top of content area.
/// Call each frame while `visible` is true; returns false when dismissed.
pub fn toast(
    ui: &mut Ui,
    message: &str,
    kind: ToastKind,
    visible: &mut bool,
    on_dismiss: Option<impl FnOnce()>,
) -> bool {
    if !*visible {
        return false;
    }

    let p = crate::ui::theme::palette(ui);
    let (bg, icon, icon_color) = match kind {
        ToastKind::Info => (p.accent, "ℹ", p.on_accent),
        ToastKind::Success => (p.success, "✓", p.on_accent),
        ToastKind::Warning => (p.warning, "⚠", Color32::BLACK),
        ToastKind::Error => (p.danger, "✕", p.on_accent),
    };

    let dismissed = ui
        .horizontal(|ui| {
            ui.add_space(spacing::SP_MD);
            ui.label(RichText::new(icon).size(16.0).color(icon_color).strong());
            ui.add_space(spacing::SP_SM);
            ui.label(RichText::new(message).size(13.0).color(icon_color));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui.small_button("✕").on_hover_text("Dismiss").clicked() {
                    *visible = false;
                    if let Some(f) = on_dismiss {
                        f();
                    }
                    true
                } else {
                    false
                }
            })
            .inner
        })
        .inner;

    ui.painter().rect_filled(
        ui.min_rect()
            .expand2(egui::Vec2::new(spacing::SP_MD, spacing::SP_SM)),
        4.0,
        bg,
    );

    dismissed
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ToastKind {
    Info,
    Success,
    Warning,
    Error,
}

/// Labeled separator — section header with trailing line.
pub fn labeled_separator(ui: &mut Ui, text: &str) {
    let p = crate::ui::theme::palette(ui);
    ui.add_space(spacing::SP_SM);
    ui.horizontal(|ui| {
        ui.label(RichText::new(text).strong().size(13.0).color(p.fg));
        ui.add_space(spacing::SP_SM);
        let rect = ui
            .allocate_exact_size(
                egui::Vec2::new(ui.available_width(), 1.0),
                egui::Sense::hover(),
            )
            .0;
        ui.painter().line_segment(
            [rect.left_top(), rect.right_top()],
            Stroke::new(1.0, p.divider),
        );
    });
    ui.add_space(spacing::SP_XS);
}

/// Inline help text (muted, small).
pub fn help_text(ui: &mut Ui, text: &str) {
    let p = crate::ui::theme::palette(ui);
    ui.label(RichText::new(text).size(11.0).color(p.fg_subtle));
}

/// Inline error text (danger, small).
pub fn error_text(ui: &mut Ui, text: &str) {
    let p = crate::ui::theme::palette(ui);
    ui.label(RichText::new(text).size(11.0).color(p.danger));
}

/// Read-only code/monospace block with copy button.
pub fn code_block(ui: &mut Ui, text: &str, label: Option<&str>) {
    let p = crate::ui::theme::palette(ui);
    egui::Frame::new()
        .fill(p.code_bg)
        .stroke(Stroke::new(1.0, p.border))
        .corner_radius(4)
        .inner_margin(spacing::SP_MD)
        .show(ui, |ui| {
            if let Some(l) = label {
                ui.horizontal(|ui| {
                    ui.label(RichText::new(l).size(11.0).color(p.fg_muted));
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui.small_button("Copy").clicked() {
                            ui.ctx().copy_text(text.to_string());
                        }
                    });
                });
                ui.add_space(spacing::SP_XS);
            }
            ui.add(
                egui::Label::new(
                    RichText::new(text)
                        .size(12.0)
                        .family(egui::FontFamily::Monospace)
                        .color(p.fg),
                )
                .selectable(true)
                .wrap(),
            );
        });
}
