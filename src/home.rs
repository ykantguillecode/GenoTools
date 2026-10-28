use eframe::egui::{self, RichText};
use std::path::PathBuf;

use crate::app::GeneRs;

pub enum HomeAction {
    None,
    OpenFolder,
    OpenFile,
    NewSequence,
    Import,
    OpenRecentFile(PathBuf),
    OpenRecentProject(PathBuf),
}

fn file_name(p: &PathBuf) -> String {
    p.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| p.display().to_string())
}

pub fn project_panel(ui: &mut egui::Ui, app: &GeneRs, action: &mut HomeAction) {
    match &app.project_folder {
        None => {
            ui.label(RichText::new("No folder opened").strong());
            ui.small("Project files and subfolders will be shown here");
            ui.add_space(12.0);
            let open = egui::Button::new(RichText::new("Open Folder...").color(egui::Color32::WHITE))
                .fill(egui::Color32::from_rgb(0, 102, 255))
                .min_size(egui::vec2(ui.available_width(), 32.0));
            if ui.add(open).clicked() {
                *action = HomeAction::OpenFolder;
            }
            ui.add_space(6.0);
            ui.vertical_centered(|ui| {
                if ui.link("Open File...").clicked() {
                    *action = HomeAction::OpenFile;
                }
            });
        }
        Some(folder) => {
            ui.label(RichText::new(file_name(folder)).strong());
            ui.separator();
            if let Ok(entries) = std::fs::read_dir(folder) {
                for e in entries.flatten() {
                    let path = e.path();
                    if path.is_file() && ui.selectable_label(false, file_name(&path)).clicked() {
                        *action = HomeAction::OpenRecentFile(path);
                    }
                }
            }
        }
    }
}

pub fn central(ui: &mut egui::Ui, app: &GeneRs, action: &mut HomeAction) {
    egui::Panel::top("toolbar").show(ui, |ui| {
        ui.horizontal(|ui| {
            if ui.button("📄 New").clicked() {
                *action = HomeAction::NewSequence;
            }
            if ui.button("📂 Open").clicked() {
                *action = HomeAction::OpenFile;
            }
            if ui.button("⬇ Import").clicked() {
                *action = HomeAction::Import;
            }
        });
    });

    egui::ScrollArea::vertical().show(ui, |ui| {
        ui.vertical_centered(|ui| {
            ui.add_space(30.0);
            ui.label(RichText::new("gene-rs").size(40.0).strong());
            ui.small(format!("Version {}", env!("CARGO_PKG_VERSION")));
            ui.add_space(30.0);
        });

        ui.columns(2, |cols| {
            cols[0].label(RichText::new("Recent projects").size(18.0).strong());
            if app.recent_projects.is_empty() {
                cols[0].weak("—");
            }
            for p in &app.recent_projects {
                if cols[0].link(format!("📁 {}", file_name(p))).on_hover_text(p.display().to_string()).clicked() {
                    *action = HomeAction::OpenRecentProject(p.clone());
                }
            }

            cols[1].label(RichText::new("Recent files").size(18.0).strong());
            if app.recent_files.is_empty() {
                cols[1].weak("—");
            }
            for p in &app.recent_files {
                if cols[1].link(file_name(p)).on_hover_text(p.display().to_string()).clicked() {
                    *action = HomeAction::OpenRecentFile(p.clone());
                }
            }
        });

        ui.add_space(24.0);
        egui::CollapsingHeader::new("What's New").show(ui, |ui| {
            ui.label("Primera versión de gene-rs.");
        });
        egui::CollapsingHeader::new("Get Started with gene-rs")
            .default_open(true)
            .show(ui, |ui| {
                ui.label("Abre una carpeta de proyecto o crea una secuencia nueva.");
            });
    });
}