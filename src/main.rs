mod analysis;
mod export;
mod features;
mod formats;
mod model;
mod report;
mod services;
mod session;
mod time;
mod ui;

// Rutas antiguas, para no tocar los `use crate::...` de los demás archivos.
// Se irán quitando a medida que se actualicen los imports.
use analysis::{genetic_code, orf, orf_score, restriction, search};
use services::blast;
use ui::{app, feature_menu, fonts, home, icons, mapview, newseq, seqview, tabs, theme, titlebar};

use eframe::egui;

fn main() -> eframe::Result {
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            // Arranque amplio; el primer frame lo ajusta al 90 % del monitor.
            .with_inner_size([1400.0, 900.0])
            .with_min_inner_size([900.0, 600.0])
            .with_decorations(false)
            .with_transparent(true),
        ..Default::default()
    };
    eframe::run_native(
        "gene-rs",
        options,
        Box::new(|cc| {
            fonts::setup(&cc.egui_ctx);
            theme::setup_text_styles(&cc.egui_ctx);
            // Install dark + light visuals, then let system preference decide.
            cc.egui_ctx.set_visuals_of(
                egui::Theme::Dark,
                theme::visuals_for_theme(theme::Theme::Dark),
            );
            cc.egui_ctx.set_visuals_of(
                egui::Theme::Light,
                theme::visuals_for_theme(theme::Theme::Light),
            );
            cc.egui_ctx.set_theme(egui::ThemePreference::System);
            egui_extras::install_image_loaders(&cc.egui_ctx);
            Ok(Box::new(app::GeneRs::default()))
        }),
    )
}
