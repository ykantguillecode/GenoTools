use eframe::egui::{self, Align2, Color32, FontId, Sense, Stroke, StrokeKind};

use crate::model::SeqKind;
use crate::ui::commands::{Command, HomeAction};
use crate::ui::icons;
use crate::ui::layout::activated;

const CARD: f32 = 150.0;
const GAP: f32 = 10.0;

pub(crate) fn dna_card_label() -> &'static str {
    tr!("+ DNA file", "+ archivo de ADN")
}

pub fn show(ui: &mut egui::Ui, action: &mut HomeAction) {
    let total_w = CARD * 3.0 + GAP * 2.0;
    let pad = ((ui.available_width() - total_w) / 2.0).max(0.0);
    let top = ((ui.available_height() - CARD - 60.0) / 2.0).max(0.0);

    ui.add_space(top);

    ui.horizontal_wrapped(|ui| {
        ui.add_space(pad);
        ui.spacing_mut().item_spacing.x = GAP;
        if activated(&card(
            ui,
            icons::dna(),
            dna_card_label(),
            Color32::from_rgb(220, 70, 60),
        )) {
            *action = HomeAction::CreateSequence(SeqKind::Dna);
        }
        if activated(&card(
            ui,
            icons::rna(),
            tr!("+ RNA file", "+ archivo de ARN"),
            Color32::from_rgb(60, 180, 90),
        )) {
            *action = HomeAction::CreateSequence(SeqKind::Rna);
        }
        if activated(&card(
            ui,
            icons::protein(),
            tr!("+ protein file", "+ archivo de proteína"),
            Color32::from_rgb(70, 170, 210),
        )) {
            *action = HomeAction::CreateSequence(SeqKind::Protein);
        }
    });

    ui.add_space(14.0);
    ui.horizontal(|ui| {
        ui.add_space(pad);
        ui.weak(tr!(
            "Would you rather open a file?",
            "¿Prefieres abrir un archivo?"
        ));
        if ui.link(tr!("Open", "Abrir")).clicked() {
            *action = HomeAction::Command(Command::OpenFile);
        }
    });
}

fn card(
    ui: &mut egui::Ui,
    icon: egui::ImageSource<'static>,
    label: &str,
    color: Color32,
) -> egui::Response {
    let (rect, mut resp) = ui.allocate_exact_size(egui::vec2(CARD, CARD), Sense::click());

    // Accessibility: mark as button with label
    resp.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, label));

    if ui.is_rect_visible(rect) {
        let radius = egui::CornerRadius::same(4);
        if resp.hovered() {
            ui.painter()
                .rect_filled(rect, radius, color.gamma_multiply(0.10));
        }
        ui.painter()
            .rect_stroke(rect, radius, Stroke::new(1.0, color), StrokeKind::Inside);
        if resp.has_focus() {
            ui.painter().rect_stroke(
                rect.shrink(1.0),
                radius,
                Stroke::new(2.0, crate::ui::theme::palette(ui).link),
                StrokeKind::Inside,
            );
        }

        let icon_rect = egui::Rect::from_center_size(
            rect.center() - egui::vec2(0.0, 14.0),
            egui::vec2(48.0, 48.0),
        );
        egui::Image::new(icon).tint(color).paint_at(ui, icon_rect);

        ui.painter().text(
            rect.center() + egui::vec2(0.0, 40.0),
            Align2::CENTER_CENTER,
            label,
            FontId::proportional(14.0),
            ui.visuals().text_color(),
        );
    }

    // Keyboard activation: Enter/Space
    if resp.has_focus()
        && (ui.input(|i| i.key_pressed(egui::Key::Enter))
            || ui.input(|i| i.key_pressed(egui::Key::Space)))
    {
        resp.mark_changed();
    }

    resp.on_hover_cursor(egui::CursorIcon::PointingHand)
}
