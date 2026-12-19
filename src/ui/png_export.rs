//! Guardar en PNG lo que hay en pantalla (gel, mapa) y los avisos del resultado.

use eframe::egui::{self, Pos2, Rect, vec2};

/// Id temporal con el resultado de «Guardar PNG…», que consume la aplicación.
pub(crate) fn png_save_id() -> egui::Id {
    egui::Id::unique("gel_save_result")
}

pub(crate) type SaveMessage =
    fn(&std::path::Path, Option<Result<(), image::ImageError>>) -> Result<String, String>;

/// Pide el nombre del archivo y guarda `rect` (lo que hay en pantalla) como PNG; el resultado
/// llega a la aplicación por `png_save_id`.
pub(crate) fn save_png(ctx: &egui::Context, rect: Rect, default_name: &str, message: SaveMessage) {
    let Some(path) = rfd::FileDialog::new()
        .add_filter("PNG", &["png"])
        .set_file_name(default_name)
        .save_file()
    else {
        return;
    };
    let path = if path.extension().is_none() {
        path.with_extension("png")
    } else {
        path
    };
    screenshot_png(ctx, rect, path, message);
}

/// Guarda `rect` (lo que hay en pantalla) como PNG en `path`, sin pedir nombre.
pub(crate) fn screenshot_png(
    ctx: &egui::Context,
    rect: Rect,
    path: std::path::PathBuf,
    message: SaveMessage,
) {
    let ctx = ctx.clone();
    let pixels_per_point = ctx.pixels_per_point();
    let callback = egui::ScreenshotCallback::new({
        let ctx = ctx.clone();
        move |shot| {
            let screen = Rect::from_min_size(
                Pos2::ZERO,
                vec2(
                    shot.width() as f32 / pixels_per_point,
                    shot.height() as f32 / pixels_per_point,
                ),
            )
            .shrink(1.0);

            // shortcut: a figure wider than the window cannot be saved, render it
            // off-screen if users hit it.
            let written = screen.contains_rect(rect).then(|| {
                let image = shot.region(&rect, Some(pixels_per_point));

                image::save_buffer(
                    &path,
                    image.as_raw(),
                    image.width() as u32,
                    image.height() as u32,
                    image::ColorType::Rgba8,
                )
            });

            ctx.data_mut(|data| {
                data.insert_temp(png_save_id(), Some(message(&path, written)));
            });

            ctx.request_repaint();
        }
    });

    ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(callback));
}

/// `written` es `None` si el gel no se veía y no se intentó escribir.
pub(crate) fn gel_save_message<E: std::fmt::Display>(
    path: &std::path::Path,
    written: Option<Result<(), E>>,
) -> Result<String, String> {
    match written {
        Some(Ok(())) => Ok(trf!(
            "Gel saved to {}",
            "Gel guardado en {}",
            path.display()
        )),
        Some(Err(error)) => Err(trf!(
            "Could not save the gel: {error}",
            "No se pudo guardar el gel: {error}"
        )),
        None => Err(tr!(
            "The whole gel must be visible to save it. Scroll or enlarge the window and try again.",
            "El gel tiene que verse entero para guardarlo. Desplázate o amplía la ventana y vuelve a intentarlo."
        )
        .to_owned()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gel_save_messages_follow_the_language() {
        let path = std::path::Path::new("/tmp/g.png");

        assert_eq!(
            gel_save_message::<&str>(path, Some(Ok(()))),
            Ok("Gel saved to /tmp/g.png".to_owned()),
        );
        assert_eq!(
            gel_save_message::<&str>(path, None),
            Err(
                "The whole gel must be visible to save it. Scroll or enlarge the window and try again."
                    .to_owned()
            ),
        );
        assert_eq!(
            gel_save_message(path, Some(Err("disco lleno"))),
            Err("Could not save the gel: disco lleno".to_owned()),
        );

        crate::i18n::set_lang(crate::i18n::Lang::Es);
        assert_eq!(
            gel_save_message::<&str>(path, Some(Ok(()))),
            Ok("Gel guardado en /tmp/g.png".to_owned()),
        );
        assert_eq!(
            gel_save_message::<&str>(path, None),
            Err("El gel tiene que verse entero para guardarlo. Desplázate o amplía la ventana y vuelve a intentarlo.".to_owned()),
        );
        crate::i18n::set_lang(crate::i18n::Lang::En);
    }
}
