#![allow(dead_code)]

mod app;
mod fonts;
mod home;
mod icons;
mod formats;
mod newseq;
mod tabs;
mod titlebar;
mod model;
mod seqview;
mod restriction;
mod digest;
mod digest_ui;
mod mapview;
mod orf;
mod genetic_code;
mod export;
mod search;
mod translate;
mod translate_ui;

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