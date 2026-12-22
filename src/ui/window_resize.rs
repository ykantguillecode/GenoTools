//! Redimensionado de la ventana sin decoraciones: franjas invisibles en los bordes.
use eframe::egui::{self, CursorIcon, Pos2, Rect, ResizeDirection as Dir};

/// Grosor de la franja de agarre de los bordes.
pub(crate) const GRIP: f32 = 5.0;
/// Lado de las esquinas (más grande que el grosor, para acertar con el ratón).
const CORNER: f32 = 12.0;

#[cfg(test)]
fn zone_at(pos: Pos2, rect: Rect) -> Option<Dir> {
    if !rect.contains(pos) {
        return None;
    }
    let (l, r) = (pos.x - rect.left(), rect.right() - pos.x);
    let (t, b) = (pos.y - rect.top(), rect.bottom() - pos.y);
    let (west, east, north, south) = (l < CORNER, r < CORNER, t < CORNER, b < CORNER);
    let corner = (west || east) && (north || south);
    if !corner && l.min(r).min(t).min(b) >= GRIP {
        return None;
    }
    Some(match (west, east, north, south) {
        (true, _, true, _) => Dir::NorthWest,
        (_, true, true, _) => Dir::NorthEast,
        (true, _, _, true) => Dir::SouthWest,
        (_, true, _, true) => Dir::SouthEast,
        _ if l < GRIP => Dir::West,
        _ if r < GRIP => Dir::East,
        _ if t < GRIP => Dir::North,
        _ => Dir::South,
    })
}

fn cursor_for(dir: Dir) -> CursorIcon {
    match dir {
        Dir::East | Dir::West => CursorIcon::ResizeHorizontal,
        Dir::North | Dir::South => CursorIcon::ResizeVertical,
        Dir::NorthWest | Dir::SouthEast => CursorIcon::ResizeNwSe,
        Dir::NorthEast | Dir::SouthWest => CursorIcon::ResizeNeSw,
    }
}

/// Rect de cada una de las 8 zonas, dentro de `r`.
fn zones(r: Rect) -> [(Dir, Rect); 8] {
    let (g, c) = (GRIP, CORNER);
    let at =
        |x: f32, y: f32, w: f32, h: f32| Rect::from_min_size(Pos2::new(x, y), egui::vec2(w, h));
    let (w, h) = (r.width(), r.height());
    [
        (Dir::NorthWest, at(r.left(), r.top(), c, c)),
        (Dir::NorthEast, at(r.right() - c, r.top(), c, c)),
        (Dir::SouthWest, at(r.left(), r.bottom() - c, c, c)),
        (Dir::SouthEast, at(r.right() - c, r.bottom() - c, c, c)),
        (Dir::North, at(r.left() + c, r.top(), w - 2.0 * c, g)),
        (Dir::South, at(r.left() + c, r.bottom() - g, w - 2.0 * c, g)),
        (Dir::West, at(r.left(), r.top() + c, g, h - 2.0 * c)),
        (Dir::East, at(r.right() - g, r.top() + c, g, h - 2.0 * c)),
    ]
}

/// Dibuja las franjas de agarre (invisibles) al final del frame, encima de todo.
pub(crate) fn show(ctx: &egui::Context) {
    let maximized = ctx.input(|i| {
        i.viewport().maximized.unwrap_or(false) || i.viewport().fullscreen.unwrap_or(false)
    });
    if maximized {
        return;
    }
    // shortcut: BeginResize no existe en macOS con decorations(false) (winit no lo
    // soporta); allí no hace nada. Mejorar con un resize manual vía InnerSize.
    for (dir, rect) in zones(ctx.content_rect()) {
        let resp = egui::Area::new(egui::Id::NULL.with(("window_resize", dir as u8)))
            .order(egui::Order::Foreground)
            .fixed_pos(rect.min)
            .show(ctx, |ui| {
                ui.allocate_response(rect.size(), egui::Sense::drag())
            })
            .inner;
        if resp.hovered() || resp.dragged() {
            ctx.set_cursor_icon(cursor_for(dir));
        }
        if resp.drag_started() {
            ctx.send_viewport_cmd(egui::ViewportCommand::BeginResize(dir));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn r() -> Rect {
        Rect::from_min_size(Pos2::ZERO, egui::vec2(400.0, 300.0))
    }

    #[test]
    fn zone_at_covers_eight_zones() {
        let z = |x, y| zone_at(Pos2::new(x, y), r());
        assert_eq!(z(1.0, 1.0), Some(Dir::NorthWest));
        assert_eq!(z(399.0, 1.0), Some(Dir::NorthEast));
        assert_eq!(z(1.0, 299.0), Some(Dir::SouthWest));
        assert_eq!(z(399.0, 299.0), Some(Dir::SouthEast));
        assert_eq!(z(200.0, 1.0), Some(Dir::North));
        assert_eq!(z(200.0, 299.0), Some(Dir::South));
        assert_eq!(z(1.0, 150.0), Some(Dir::West));
        assert_eq!(z(399.0, 150.0), Some(Dir::East));
        // Esquina más grande que el grosor: a 8 px del borde sigue siendo esquina...
        assert_eq!(z(1.0, 8.0), Some(Dir::NorthWest));
        // ...pero dentro del interior (más allá de GRIP en ambos ejes) no hay zona.
        assert_eq!(z(20.0, 20.0), None);
        assert_eq!(z(200.0, 150.0), None);
        assert_eq!(z(-1.0, 150.0), None);
        assert_eq!(z(401.0, 150.0), None);
    }

    #[test]
    fn zones_match_zone_at() {
        for (dir, rect) in zones(r()) {
            assert_eq!(zone_at(rect.center(), r()), Some(dir));
        }
    }

    fn cursor_at(maximized: bool, pos: Pos2) -> CursorIcon {
        let mut h = egui_kittest::Harness::builder()
            .with_size([400.0, 300.0])
            .build_ui(|ui| show(ui.ctx()));
        h.input_mut()
            .viewports
            .get_mut(&egui::ViewportId::ROOT)
            .expect("viewport raíz")
            .maximized = Some(maximized);
        h.run();
        h.hover_at(pos);
        h.run_steps(3);
        h.output().platform_output.cursor_icon
    }

    #[test]
    fn cursor_changes_at_left_edge() {
        assert_eq!(
            cursor_at(false, Pos2::new(2.0, 150.0)),
            CursorIcon::ResizeHorizontal
        );
        assert_ne!(
            cursor_at(false, Pos2::new(200.0, 150.0)),
            CursorIcon::ResizeHorizontal
        );
    }

    #[test]
    fn no_zones_when_maximized() {
        assert_ne!(
            cursor_at(true, Pos2::new(2.0, 150.0)),
            CursorIcon::ResizeHorizontal
        );
    }
}
