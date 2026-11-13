//! Fondo y borde compartidos por las ventanas personalizadas.

use eframe::egui;

pub struct WindowFrame {
    rect: egui::Rect,
    radius: u8,
    maximized: bool,
}

impl WindowFrame {
    /// Dibuja el fondo antes que los paneles y el contenido.
    pub fn begin(ui: &mut egui::Ui) -> Self {
        let maximized = ui.input(|i| {
            i.viewport().maximized.unwrap_or(false) || i.viewport().fullscreen.unwrap_or(false)
        });

        // Theme uses 4px radius (0 when maximized)
        let radius = if maximized { 0 } else { 4 };
        let rect = ui.max_rect();

        ui.painter().rect_filled(
            rect,
            egui::CornerRadius::same(radius),
            ui.visuals().panel_fill,
        );

        Self {
            rect,
            radius,
            maximized,
        }
    }

    /// Dibuja el borde al terminar, por encima del contenido.
    pub fn finish(&self, ui: &egui::Ui) {
        if self.maximized {
            return;
        }

        let color = ui.visuals().widgets.noninteractive.bg_stroke.color;

        ui.ctx()
            .layer_painter(egui::LayerId::new(
                egui::Order::Foreground,
                egui::Id::unique("shared_window_border"),
            ))
            .rect_stroke(
                self.rect,
                egui::CornerRadius::same(self.radius),
                egui::Stroke::new(1.0, color),
                egui::StrokeKind::Inside,
            );
    }
}
