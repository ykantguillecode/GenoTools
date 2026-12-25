//! Transiciones de interfaz baratas: egui solo repinta mientras el valor cambia.
//! Con las animaciones desactivadas (ajuste o tests) devuelven 0.0/1.0 sin animar.

use eframe::egui::{self, Color32};

pub const FAST: f32 = 0.08;
pub const BASE: f32 = 0.16;

// Los tests de interfaz no deben capturar estados intermedios: apagado por defecto.
#[cfg(test)]
thread_local! {
    static TEST_ON: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

pub fn enabled(_ctx: &egui::Context) -> bool {
    #[cfg(test)]
    if !TEST_ON.get() {
        return false;
    }
    super::settings::animations()
}

fn t(ctx: &egui::Context, id: egui::Id, on: bool, time: f32) -> f32 {
    if enabled(ctx) {
        ctx.animate_bool_with_time(id, on, time)
    } else {
        f32::from(on)
    }
}

pub fn hover_t(ui: &egui::Ui, resp: &egui::Response) -> f32 {
    t(ui.ctx(), resp.id.with("hover_t"), resp.hovered(), FAST)
}

pub fn toggle_t(ctx: &egui::Context, id: egui::Id, on: bool) -> f32 {
    t(ctx, id, on, BASE)
}

pub fn lerp_color(a: Color32, b: Color32, t: f32) -> Color32 {
    a.lerp_to_gamma(b, t.clamp(0.0, 1.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn motion_is_instant_when_disabled() {
        let ctx = egui::Context::default();
        let id = egui::Id::unique("x");
        assert!(!enabled(&ctx));
        assert_eq!(toggle_t(&ctx, id, true), 1.0);
        assert_eq!(toggle_t(&ctx, id, false), 0.0);

        TEST_ON.set(true);
        assert!(enabled(&ctx));
        TEST_ON.set(false);
    }

    #[test]
    fn lerp_color_endpoints() {
        let (a, b) = (
            Color32::from_rgb(10, 20, 30),
            Color32::from_rgb(200, 100, 50),
        );
        assert_eq!(lerp_color(a, b, 0.0), a);
        assert_eq!(lerp_color(a, b, 1.0), b);
        assert_eq!(lerp_color(a, b, 7.0), b);
    }
}
