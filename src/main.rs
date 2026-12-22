#![cfg_attr(all(windows, not(debug_assertions)), windows_subsystem = "windows")]

#[macro_use]
mod i18n;

mod analysis;
mod config;
mod export;
mod features;
mod formats;
mod model;
mod report;
mod services;
mod session;
mod time;
mod ui;

use eframe::egui;

fn app_icon() -> egui::IconData {
    let img = image::load_from_memory(include_bytes!("../assets/logo/salas-256.png"))
        .expect("el logo embebido es un PNG válido")
        .into_rgba8();
    let (width, height) = img.dimensions();
    egui::IconData {
        rgba: img.into_raw(),
        width,
        height,
    }
}

fn main() -> eframe::Result {
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            // Arranque amplio; el primer frame lo ajusta al 90 % del monitor.
            .with_inner_size([1400.0, 900.0])
            .with_min_inner_size([900.0, 600.0])
            .with_decorations(false)
            .with_transparent(true)
            .with_app_id("salas") // = StartupWMClass del .desktop
            .with_icon(app_icon()),
        ..Default::default()
    };
    eframe::run_native(
        "Salas",
        options,
        Box::new(|cc| {
            ui::fonts::setup(&cc.egui_ctx);
            ui::theme::setup_text_styles(&cc.egui_ctx);
            // Install dark + light visuals, then let the settings decide.
            cc.egui_ctx.set_visuals_of(
                egui::Theme::Dark,
                ui::theme::visuals_for_theme(ui::theme::Theme::Dark),
            );
            cc.egui_ctx.set_visuals_of(
                egui::Theme::Light,
                ui::theme::visuals_for_theme(ui::theme::Theme::Light),
            );
            ui::theme::apply_rounding(&cc.egui_ctx);
            let (user_settings, warning) = ui::settings::load();
            let choice = user_settings.theme;
            ui::settings::set_current(user_settings);
            ui::settings::apply_theme(&cc.egui_ctx, choice);
            ui::theme::watch_system_theme(cc.egui_ctx.clone());
            egui_extras::install_image_loaders(&cc.egui_ctx);
            let mut app = ui::app::Salas::default();
            app.notice = warning;
            app.rounded_window = true;
            Ok(Box::new(app))
        }),
    )
}

#[cfg(test)]
mod tests {
    #[test]
    fn app_icon_is_256_rgba() {
        let icon = super::app_icon();
        assert_eq!((icon.width, icon.height), (256, 256));
        assert_eq!(icon.rgba.len(), 256 * 256 * 4);
    }
}
