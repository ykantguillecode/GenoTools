use eframe::egui::{
    self, Align2, Color32, FontId, PointerButton, Rect, Sense, ViewportCommand, vec2,
};

const HEIGHT: f32 = 32.0;

pub fn show(ui: &mut egui::Ui, title: &str) {
    egui::Panel::top("title_bar").show(ui, |ui| {
        let (rect, bar) = ui.allocate_exact_size(
            vec2(ui.available_width(), HEIGHT),
            Sense::click_and_drag(),
        );

        ui.painter().text(
            rect.center(),
            Align2::CENTER_CENTER,
            title,
            FontId::proportional(13.0),
            ui.visuals().weak_text_color(),
        );

        let maximized = ui.input(|i| i.viewport().maximized.unwrap_or(false));
        if bar.double_clicked() {
            ui.ctx()
                .send_viewport_cmd(ViewportCommand::Maximized(!maximized));
        }
        if bar.drag_started_by(PointerButton::Primary) {
            ui.ctx().send_viewport_cmd(ViewportCommand::StartDrag);
        }

        traffic_lights(ui, rect, maximized);
    });
}

fn traffic_lights(ui: &mut egui::Ui, bar: Rect, maximized: bool) {
    let radius = 6.0;
    let gap = 20.0;
    let start = bar.left_center() + vec2(18.0, 0.0);

    let group = Rect::from_min_max(
        start - vec2(radius + 4.0, HEIGHT / 2.0),
        start + vec2(gap * 2.0 + radius + 4.0, HEIGHT / 2.0),
    );
    let group_hovered = ui.rect_contains_pointer(group);

    let buttons = [
        (Color32::from_rgb(255, 95, 87), "×"),
        (Color32::from_rgb(254, 188, 46), "–"),
        (Color32::from_rgb(40, 200, 64), "+"),
    ];

    for (i, (color, glyph)) in buttons.iter().enumerate() {
        let center = start + vec2(gap * i as f32, 0.0);
        let hit = Rect::from_center_size(center, vec2(16.0, 16.0));
        let resp = ui.interact(hit, ui.scope_id().with(("traffic", i)), Sense::click());
        let fill = if resp.is_pointer_button_down_on() {
            color.gamma_multiply(0.7)
        } else {
            *color
        };
        ui.painter().circle_filled(center, radius, fill);

        if group_hovered {
            ui.painter().text(
                center,
                Align2::CENTER_CENTER,
                glyph,
                FontId::proportional(11.0),
                Color32::from_black_alpha(160),
            );
        }

        if resp.clicked() {
            let ctx = ui.ctx();
            match i {
                0 => ctx.send_viewport_cmd(ViewportCommand::Close),
                1 => ctx.send_viewport_cmd(ViewportCommand::Minimized(true)),
                _ => ctx.send_viewport_cmd(ViewportCommand::Maximized(!maximized)),
            }
        }
    }
}