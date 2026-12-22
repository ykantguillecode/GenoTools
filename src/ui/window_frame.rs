//! Fondo y borde compartidos por las ventanas personalizadas.

use eframe::egui;

use crate::ui::titlebar;

const DIALOG_BODY_PADDING: f32 = 12.0;
const ROUNDED_WINDOW_RADIUS: u8 = 10;

/// Respuesta de un diálogo modal con el marco personalizado.
pub struct DialogResponse<T> {
    pub inner: T,
    /// Cabecera o Escape; un clic fuera no descarta lo escrito.
    pub close_requested: bool,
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

fn front_id(layer: egui::LayerId) -> egui::Id {
    layer.id.with("keyboard_front")
}

/// True when this floating window may take Enter and Escape. The views behind
/// stay usable, so their keys must not reach it.
pub fn is_front_window(ui: &egui::Ui) -> bool {
    ui.data(|data| data.get_temp(front_id(ui.layer_id())))
        .unwrap_or(false)
}

/// A floating window drawn last frame owns the keyboard, so Escape is not for
/// the view behind.
pub fn window_takes_keys(ctx: &egui::Context) -> bool {
    let owner: Option<egui::LayerId> = ctx
        .data(|data| data.get_temp(egui::Id::unique("keyboard_owner")))
        .flatten();
    let frame = ctx.cumulative_frame_nr();

    owner.is_some_and(|layer| {
        ctx.data(|data| {
            data.get_temp::<(u64, u64, Option<egui::Id>)>(layer.id.with("keyboard_seen"))
        })
        .is_some_and(|(last, ..)| last + 1 >= frame)
    })
}

/// The keyboard belongs to the window last opened, clicked or focused; hovering
/// is not enough. Returns whether Escape is free: Escape
/// that leaves a field must not close the window too.
fn track_keyboard(ui: &egui::Ui) -> bool {
    let ctx = ui.ctx();
    let layer = ui.layer_id();
    let owner_id = egui::Id::unique("keyboard_owner");
    let seen_id = layer.id.with("keyboard_seen");
    let frame = ctx.cumulative_frame_nr();
    let focus = ctx.memory(|memory| memory.focused());
    let seen: Option<(u64, u64, Option<egui::Id>)> = ctx.data(|data| data.get_temp(seen_id));
    let (opened, previous_focus) = match seen {
        Some((last, opened, previous)) if last + 1 >= frame => (opened, previous),
        _ => (frame, focus),
    };
    // Not on the opening frame: the key that opened the window is not for it.
    let appearing = opened == frame;
    let mut owner: Option<egui::LayerId> = ctx.data(|data| data.get_temp(owner_id)).flatten();

    if appearing {
        owner = Some(layer);
    } else if !egui::Popup::is_any_open(ctx) {
        let pressed = ctx.input(|input| {
            input
                .pointer
                .any_pressed()
                .then(|| input.pointer.interact_pos())
                .flatten()
        });
        if let Some(position) = pressed {
            owner = ctx.layer_id_at(position);
        } else if focus != previous_focus
            && let Some(response) = focus.and_then(|id| ctx.read_response(id))
        {
            owner = Some(response.layer_id);
        }
    }

    let front = !appearing
        && ctx.memory(|memory| memory.top_modal_layer().is_none())
        && owner == Some(layer);

    ctx.data_mut(|data| {
        data.insert_temp(owner_id, owner);
        data.insert_temp(seen_id, (frame, opened, focus));
        data.insert_temp(front_id(layer), front);
    });

    focus.is_none() && previous_focus.is_none()
}

/// Radio de las esquinas de la ventana principal: 0 maximizada o a pantalla completa.
pub fn window_corner_radius(rounded: bool, maximized: bool, fullscreen: bool) -> u8 {
    match (maximized || fullscreen, rounded) {
        (true, _) => 0,
        (false, true) => ROUNDED_WINDOW_RADIUS,
        (false, false) => 4,
    }
}

impl WindowFrame {
    pub fn radius(&self) -> u8 {
        self.radius
    }

    /// Dibuja el fondo antes que los paneles y el contenido.
    pub fn begin(ui: &mut egui::Ui, rounded: bool) -> Self {
        let (maximized, fullscreen) = ui.input(|i| {
            (
                i.viewport().maximized.unwrap_or(false),
                i.viewport().fullscreen.unwrap_or(false),
            )
        });
        let radius = window_corner_radius(rounded, maximized, fullscreen);
        let maximized = maximized || fullscreen;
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
            .corner_radius(visuals.window_corner_radius)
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
            close_requested: close_requested
                || (modal.should_close() && !modal.backdrop_response.clicked()),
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
            let escape_free = track_keyboard(ui);
            let escape = is_front_window(ui) && escape_free && !egui::Popup::is_any_open(ui.ctx());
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
    fn corner_radius_is_zero_when_maximized_or_fullscreen() {
        assert_eq!(window_corner_radius(true, false, false), 10);
        assert_eq!(window_corner_radius(true, true, false), 0);
        assert_eq!(window_corner_radius(true, false, true), 0);
        assert_eq!(window_corner_radius(false, false, false), 4);
    }

    #[test]
    fn rounded_begin_paints_with_radius() {
        let context = egui::Context::default();
        let mut radius = 0;
        let mut output = context.run_ui(egui::RawInput::default(), |ui| {
            radius = WindowFrame::begin(ui, true).radius();
        });
        output.textures_delta.clear();
        assert_eq!(radius, 10);
    }

    #[test]
    fn modal_keeps_a_stable_area_across_frames() {
        let context = egui::Context::default();
        let id = egui::Id::NULL.with("stable_modal");

        for frame in 0..4 {
            let mut output = context.run_ui(egui::RawInput::default(), |ui| {
                WindowFrame::show_modal(ui.ctx(), id, "Prueba", 200.0, |ui| {
                    // Cambia el contenido para no depender de un layout fijo.
                    ui.label(if frame == 1 {
                        "Contenido más largo"
                    } else {
                        "x"
                    });
                });
            });
            output.textures_delta.clear();
            assert!(
                context.memory(|memory| memory.area_rect(id)).is_some(),
                "the modal lost its area in frame {frame}",
            );
        }
    }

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

    #[test]
    fn keyboard_reaches_the_window_but_not_from_the_view_behind() {
        // (open, times the window took Enter, text of its field)
        let mut harness = Harness::builder()
            .with_size(egui::vec2(600.0, 400.0))
            .with_context_setup(egui_extras::install_image_loaders)
            .build_ui_state(
                |ui, (open, enters, text): &mut (bool, usize, String)| {
                    let _ = ui.button("Behind");
                    WindowFrame::show_window(
                        ui.ctx(),
                        egui::Id::unique("keys_dialog"),
                        "Keys",
                        200.0,
                        Some(160.0),
                        false,
                        open,
                        |ui| {
                            let enter = is_front_window(ui) && enter_is_free(ui.ctx());
                            let label = ui.label("Field").id;
                            ui.text_edit_singleline(text).labelled_by(label);
                            *enters += usize::from(enter);
                        },
                    );
                },
                (true, 0, String::new()),
            );
        harness.run();

        // The pointer never entered the window.
        harness.key_press(egui::Key::Enter);
        harness.run();
        assert_eq!(harness.state().1, 1);

        // Using the view behind takes the keyboard away.
        harness.get_by_label("Behind").click();
        harness.run();
        harness.remove_cursor();
        for key in [egui::Key::Escape, egui::Key::Enter, egui::Key::Escape] {
            harness.key_press(key);
            harness.run();
        }
        assert!(harness.state().0);
        assert_eq!(harness.state().1, 1);

        // The pointer resting over the window does not take it back.
        let over = harness.get_by_label("Field").rect().center();
        harness.hover_at(over);
        harness.run();
        for key in [egui::Key::Enter, egui::Key::Escape] {
            harness.key_press(key);
            harness.run();
        }
        assert!(harness.state().0);
        assert_eq!(harness.state().1, 1);
        harness.remove_cursor();
        harness.run();

        // Focusing a field brings it back; Escape first only leaves the field.
        harness
            .get_by_role(egui::accesskit::Role::TextInput)
            .focus();
        harness.run();
        harness.key_press(egui::Key::Escape);
        harness.run();
        assert!(harness.state().0);
        harness.key_press(egui::Key::Escape);
        harness.run();
        assert!(!harness.state().0);
    }

    #[test]
    fn modal_backdrop_click_does_not_request_close() {
        let mut harness = Harness::builder()
            .with_size(egui::vec2(600.0, 400.0))
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui_state(
                |ui, closed: &mut bool| {
                    let response = WindowFrame::show_modal(
                        ui.ctx(),
                        egui::Id::unique("test_modal"),
                        "Prueba",
                        320.0,
                        |ui| {
                            ui.label("Contenido de prueba");
                        },
                    );
                    *closed |= response.close_requested;
                },
                false,
            );
        harness.run();

        let backdrop = egui::pos2(3.0, 200.0);
        harness.hover_at(backdrop);
        harness.run();
        harness.drag_at(backdrop);
        harness.run();
        harness.drop_at(backdrop);
        harness.run();
        assert!(!*harness.state());

        harness.key_press(egui::Key::Escape);
        harness.run();
        assert!(*harness.state());
    }
}
