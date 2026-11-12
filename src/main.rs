#![allow(dead_code)]

mod analysis;
mod export;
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
use ui::{app, feature_menu, fonts, home, icons, mapview, newseq, seqview, tabs, titlebar};

use eframe::egui;

fn main() -> eframe::Result {
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_inner_size([900.0, 600.0])
            .with_min_inner_size([600.0, 400.0])
            .with_decorations(false)
            .with_transparent(true),
        ..Default::default()
    };
    eframe::run_native(
        "gene-rs",
        options,
        Box::new(|cc| {
            fonts::setup(&cc.egui_ctx);
            egui_extras::install_image_loaders(&cc.egui_ctx);
            Ok(Box::new(app::GeneRs::default()))
        }),
    )
}
