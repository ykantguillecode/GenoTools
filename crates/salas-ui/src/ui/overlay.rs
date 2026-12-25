//! Popups flotantes compartidos.
//!
//! `egui::Popup` ya resuelve el anclaje, el cambio de lado cerca de los
//! bordes, Escape y el clic fuera. Este módulo añade los límites de tamaño
//! que necesitan los overlays de la aplicación y mantiene una única
//! definición de margen y comportamiento.

use eframe::egui::{self, Context, Id, LayerId, Order, Popup, PopupAnchor, PopupCloseBehavior};

/// Margen mínimo entre un overlay y el borde útil de la ventana.
pub const VIEWPORT_MARGIN: f32 = 8.0;

/// Popup anclado a un widget, rectángulo o posición.
///
/// El popup se coloca automáticamente del lado que quepa y se cierra con
/// Escape o al pulsar fuera de él.
pub fn popup(ctx: &Context, id: Id, anchor: impl Into<PopupAnchor>) -> Popup<'static> {
    Popup::new(id, ctx.clone(), anchor, LayerId::new(Order::Foreground, id))
        .kind(egui::PopupKind::Popup)
        .close_behavior(PopupCloseBehavior::CloseOnClickOutside)
}

/// Ancho que puede ocupar un overlay sin salirse de la ventana.
pub fn constrained_width(ctx: &Context, preferred: f32) -> f32 {
    let available = (ctx.content_rect().width() - 2.0 * VIEWPORT_MARGIN).max(1.0);
    preferred.min(available).max(1.0)
}

/// Altura máxima disponible para el contenido de un overlay.
pub fn max_height(ctx: &Context) -> f32 {
    (ctx.content_rect().height() - 2.0 * VIEWPORT_MARGIN).max(1.0)
}

/// Altura útil para un cuerpo con cabecera, botones o separadores.
pub fn body_max_height(ctx: &Context) -> f32 {
    (max_height(ctx) - 64.0).max(120.0)
}

/// Ancho de un diálogo modal, limitado al viewport actual.
pub fn dialog_width(ctx: &Context, preferred: f32) -> f32 {
    let available = (ctx.content_rect().width() - 48.0).max(280.0);
    preferred.min(available)
}

/// Alto de una ventana o diálogo, limitado al viewport actual.
pub fn dialog_height(ctx: &Context, preferred: f32) -> f32 {
    let available = (ctx.content_rect().height() - 64.0).max(200.0);
    preferred.min(available)
}

/// Alto útil para el contenido de una ventana con barra de título.
pub fn window_body_height(ctx: &Context, preferred_window: f32) -> f32 {
    (dialog_height(ctx, preferred_window) - 48.0).max(120.0)
}

/// Alto de un popup anclado, dejando sitio para su cabecera y el viewport.
pub fn popup_body_height(ctx: &Context, anchor: egui::Pos2) -> f32 {
    let below = (ctx.content_rect().bottom() - anchor.y - 96.0).max(120.0);

    below.min(body_max_height(ctx))
}
