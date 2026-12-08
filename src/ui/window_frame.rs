//! Fondo y borde compartidos por las ventanas personalizadas.

use eframe::egui;

use crate::ui::titlebar;

const DIALOG_BODY_PADDING: f32 = 12.0;

/// Respuesta de un diálogo modal con el marco personalizado.
pub struct DialogResponse<T> {
    pub inner: T,
    pub close_requested: bool,
    /// Para los diálogos que no deben descartarse con un clic fuera.
    pub backdrop_clicked: bool,
}

pub struct WindowFrame {
    rect: egui::Rect,
    radius: u8,
    maximized: bool,
}

/// Enter runs a dialog's primary action only when no control or popup would
/// take it. Call it before drawing the dialog fields.
pub fn enter_is_free(ctx: &egui::Context) -> bool {
    ctx.memory(|memory| memory.focused().is_none())
        && !egui::Popup::is_any_open(ctx)
        && ctx.input(|input| input.key_pressed(egui::Key::Enter))
}

/// True when the pointer is over this floating window and no modal covers it.
/// The views behind stay usable, so their Enter and Escape must not reach it.
pub fn is_front_window(ui: &egui::Ui) -> bool {
    let ctx = ui.ctx();
    ctx.memory(|memory| memory.top_modal_layer().is_none())
        && ctx
            .pointer_latest_pos()
            .and_then(|position| ctx.layer_id_at(position))
            == Some(ui.layer_id())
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

    /// Superficie compartida por los diálogos embebidos.
    ///
    /// Reproduce el fondo, el borde y el radio de la ventana principal.
    fn dialog_surface(ctx: &egui::Context) -> egui::Frame {
        let style = ctx.global_style();
        let visuals = &style.visuals;

        egui::Frame::new()
            .fill(visuals.panel_fill)
            .stroke(egui::Stroke::new(
                1.0,
                visuals.widgets.noninteractive.bg_stroke.color,
            ))
            .corner_radius(4.0)
    }

    fn dialog_body<T>(
        ui: &mut egui::Ui,
        width: f32,
        add_contents: impl FnOnce(&mut egui::Ui) -> T,
    ) -> T {
        egui::Frame::new()
            .inner_margin(DIALOG_BODY_PADDING)
            .show(ui, |ui| {
                ui.set_width(width);
                ui.set_max_width(width);
                add_contents(ui)
            })
            .inner
    }

    /// Muestra un diálogo modal con la barra de título de la ventana principal.
    ///
    /// La barra solo ofrece cerrar: el diálogo forma parte de la ventana
    /// principal.
    pub fn show_modal<T>(
        ctx: &egui::Context,
        id: egui::Id,
        title: &str,
        width: f32,
        add_contents: impl FnOnce(&mut egui::Ui) -> T,
    ) -> DialogResponse<T> {
        let mut close_requested = false;
        let mut inner = None;

        let modal = egui::Modal::new(id)
            .frame(Self::dialog_surface(ctx))
            .show(ctx, |ui| {
                ui.set_width(width + DIALOG_BODY_PADDING * 2.0);
                ui.set_max_width(width + DIALOG_BODY_PADDING * 2.0);
                close_requested = titlebar::dialog_header(ui, title);

                inner = Some(Self::dialog_body(ui, width, add_contents));
            });

        DialogResponse {
            inner: inner.expect("el diálogo modal siempre ejecuta su contenido"),
            close_requested: close_requested || modal.should_close(),
            backdrop_clicked: modal.backdrop_response.clicked(),
        }
    }

    /// Muestra una ventana flotante embebida con el mismo marco.
    ///
    /// `width` es el ancho útil del contenido. La barra de título añade el
    /// cierre.
    #[allow(clippy::too_many_arguments)]
    pub fn show_window<T>(
        ctx: &egui::Context,
        id: egui::Id,
        title: &str,
        width: f32,
        height: Option<f32>,
        resizable: bool,
        open: &mut bool,
        add_contents: impl FnOnce(&mut egui::Ui) -> T,
    ) -> Option<T> {
        if !*open {
            return None;
        }

        let mut close_requested = false;
        let mut inner = None;
        let outer_width = width + DIALOG_BODY_PADDING * 2.0;

        let mut window = egui::Window::new(title)
            .id(id)
            .title_bar(false)
            .collapsible(false)
            .resizable(resizable)
            .default_width(outer_width)
            .max_width(outer_width)
            .frame(Self::dialog_surface(ctx))
            .pivot(egui::Align2::CENTER_CENTER)
            .default_pos(ctx.content_rect().center());

        if let Some(height) = height {
            window = window.default_height(height).max_height(height);
        }

        window.show(ctx, |ui| {
            ui.set_width(outer_width);
            close_requested = titlebar::dialog_header(ui, title);
            // Checked before the body: Escape in a field only leaves the field.
            let escape = is_front_window(ui)
                && ui.memory(|memory| memory.focused().is_none())
                && !egui::Popup::is_any_open(ui.ctx());
            inner = Some(Self::dialog_body(ui, width, add_contents));
            close_requested |=
                escape && ui.input_mut(|i| i.consume_key(egui::Modifiers::NONE, egui::Key::Escape));
        });

        if close_requested {
            *open = false;
        }

        if *open { inner } else { None }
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

#[cfg(test)]
mod tests {
    use super::*;
    use egui_kittest::Harness;
    use egui_kittest::kittest::Queryable;

    #[test]
    fn window_header_close_closes_the_window() {
        let mut harness = Harness::builder()
            .with_size(egui::vec2(600.0, 400.0))
            .with_context_setup(egui_extras::install_image_loaders)
            .build_ui_state(
                |ui, open: &mut bool| {
                    WindowFrame::show_window(
                        ui.ctx(),
                        egui::Id::unique("test_dialog"),
                        "Prueba",
                        320.0,
                        Some(240.0),
                        false,
                        open,
                        |ui| {
                            ui.label("Contenido de prueba");
                        },
                    );
                },
                true,
            );

        harness.run();
        harness
            .get_all_by_label(crate::ui::titlebar::close_label())
            .last()
            .expect("el diálogo debe exponer Cerrar")
            .click();
        harness.run();

        assert!(!*harness.state());
    }
}
