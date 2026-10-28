use eframe::egui::{self, Align2, FontId, RichText, Sense};
use std::path::PathBuf;

use crate::app::GeneRs;
use crate::icons;
use crate::model::SeqKind;

pub enum HomeAction {
    None,
    OpenFolder,
    OpenFile,
    NewSequence,
    CreateSequence(SeqKind),
    Import,
    OpenRecentFile(PathBuf),
    OpenRecentProject(PathBuf),
    SelectTab(usize),
    CloseTab(usize),
}

pub fn file_name(p: &PathBuf) -> String {
    p.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| p.display().to_string())
}

fn toolbar_button(
    ui: &mut egui::Ui,
    icon: egui::ImageSource<'static>,
    label: &str,
) -> egui::Response {
    let size = egui::vec2(64.0, 52.0);
    let (rect, response) = ui.allocate_exact_size(size, Sense::click());

    if ui.is_rect_visible(rect) {
        let visuals = ui.style().interact(&response);

        if response.hovered() || response.is_pointer_button_down_on() {
            ui.painter()
                .rect_filled(rect, visuals.corner_radius, visuals.bg_fill);
        }

        let color = visuals.fg_stroke.color;
        let icon_rect = egui::Rect::from_center_size(
            rect.center_top() + egui::vec2(0.0, 18.0),
            egui::vec2(22.0, 22.0),
        );
        egui::Image::new(icon).tint(color).paint_at(ui, icon_rect);

        ui.painter().text(
            rect.center_bottom() - egui::vec2(0.0, 11.0),
            Align2::CENTER_CENTER,
            label,
            FontId::proportional(12.0),
            color,
        );
    }
    response
}

pub fn project_panel(ui: &mut egui::Ui, app: &GeneRs, action: &mut HomeAction) {
    match &app.project_folder {
        None => {
            ui.label(RichText::new("No folder opened").strong());
            ui.small("Project files and subfolders will be shown here");
            ui.add_space(12.0);
            let open =
                egui::Button::new(RichText::new("Open Folder...").color(egui::Color32::WHITE))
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

pub fn toolbar(ui: &mut egui::Ui, action: &mut HomeAction) {
    egui::Panel::top("toolbar").show(ui, |ui| {
        ui.add_space(8.0);
        ui.horizontal(|ui| {
            ui.add_space(8.0);
            ui.spacing_mut().item_spacing.x = 6.0;
            if toolbar_button(ui, icons::new(), "New").clicked() {
                *action = HomeAction::NewSequence;
            }
            if toolbar_button(ui, icons::open(), "Open").clicked() {
                *action = HomeAction::OpenFile;
            }
            if toolbar_button(ui, icons::import(), "Import").clicked() {
                *action = HomeAction::Import;
            }
        });
        ui.add_space(8.0);
    });
}

pub fn content(ui: &mut egui::Ui, app: &GeneRs, action: &mut HomeAction) {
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
                if cols[0]
                    .link(format!("📁 {}", file_name(p)))
                    .on_hover_text(p.display().to_string())
                    .clicked()
                {
                    *action = HomeAction::OpenRecentProject(p.clone());
                }
            }

            cols[1].label(RichText::new("Recent files").size(18.0).strong());
            if app.recent_files.is_empty() {
                cols[1].weak("—");
            }
            for p in &app.recent_files {
                if cols[1]
                    .link(file_name(p))
                    .on_hover_text(p.display().to_string())
                    .clicked()
                {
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