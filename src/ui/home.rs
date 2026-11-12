use crate::app::GeneRs;
use crate::icons;
use crate::model::SeqKind;
use crate::seqview::DocTab;
use eframe::egui::{self, Align2, FontId, RichText, Sense};
use std::path::PathBuf;

pub enum HomeAction {
    None,
    OpenFolder,
    OpenFile,
    OpenSession,
    NewSequence,
    CreateSequence(SeqKind),
    OpenAssembly,
    Import,
    OpenRecentFile(PathBuf),
    OpenRecentProject(PathBuf),
    OpenRecentSession(PathBuf),
    RemoveRecentSession(PathBuf),
    SelectTab(usize),
    CloseTab(usize),
    Save,
    SaveAs,
    SaveAll,
    SaveSession,
    SaveSessionAs,
    DuplicateDocument,
    CreateVersionedCopy,
    GenerateReport,
    SaveVersionedCopy,
    OpenSelection,
    CreateFromSelection,
    Undo,
    Redo,
    Copy,
    SelectAll,
    Find,
    SetDocTab(DocTab),
    ResetZoom,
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
        Some(folder) => folder_view(ui, app, folder, action),
    }
}

const SG_TITLE: egui::Color32 = egui::Color32::from_rgb(70, 175, 235);
const SG_SELECTED: egui::Color32 = egui::Color32::from_rgb(20, 105, 235);

fn folder_view(ui: &mut egui::Ui, app: &GeneRs, folder: &PathBuf, action: &mut HomeAction) {
    // Texto del buscador, guardado en la memoria temporal de egui
    let search_id = ui.make_persistent_id("project_search");
    let mut search: String = ui.data(|d| d.get_temp(search_id)).unwrap_or_default();

    let text_color = ui.visuals().text_color();
    let weak_color = ui.visuals().weak_text_color();
    let field_bg = ui.visuals().extreme_bg_color;
    let hover_bg = ui.visuals().widgets.hovered.weak_bg_fill;

    // Título + menú
    ui.add_space(4.0);
    ui.horizontal(|ui| {
        ui.label(RichText::new(file_name(folder)).size(18.0).color(SG_TITLE));
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            let _ = ui.add(egui::Button::new("⋮").frame(false));
        });
    });
    ui.add_space(8.0);

    // Buscador
    egui::Frame::new()
        .fill(field_bg)
        .stroke(egui::Stroke::new(1.0, SG_TITLE))
        .corner_radius(6)
        .inner_margin(egui::Margin::symmetric(8, 5))
        .show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.label(RichText::new("🔍").color(weak_color));
                ui.add(
                    egui::TextEdit::singleline(&mut search)
                        .hint_text("Search and filter files")
                        .frame(egui::Frame::NONE)
                        .desired_width(f32::INFINITY),
                );
            });
        });
    ui.add_space(8.0);

    // Archivos de la carpeta (sin ocultos), ordenados por nombre
    let mut files: Vec<PathBuf> = std::fs::read_dir(folder)
        .map(|rd| {
            rd.flatten()
                .map(|e| e.path())
                .filter(|p| p.is_file() && !file_name(p).starts_with('.'))
                .collect()
        })
        .unwrap_or_default();
    files.sort_by_key(|p| file_name(p).to_lowercase());

    // Archivo "activo": el que coincide con el nombre de la pestaña abierta
    let active_path = match app.tabs.get(app.active) {
        Some(crate::app::Tab::Sequence(d)) => d.storage.source.clone(),
        _ => None,
    };
    let needle = search.to_lowercase();

    egui::ScrollArea::vertical().show(ui, |ui| {
        for path in &files {
            let name = file_name(path);
            if !needle.is_empty() && !name.to_lowercase().contains(&needle) {
                continue;
            }
            let selected = active_path.as_ref() == Some(path);

            let (rect, resp) =
                ui.allocate_exact_size(egui::vec2(ui.available_width(), 30.0), Sense::click());
            if selected {
                ui.painter().rect_filled(rect, 6.0, SG_SELECTED);
            } else if resp.hovered() {
                ui.painter().rect_filled(rect, 6.0, hover_bg);
            }
            let (fg, icon) = if selected {
                (egui::Color32::WHITE, egui::Color32::WHITE)
            } else {
                (text_color, egui::Color32::from_rgb(235, 100, 125))
            };
            let font = FontId::proportional(14.0);
            ui.painter().text(
                rect.left_center() + egui::vec2(10.0, 0.0),
                Align2::LEFT_CENTER,
                "🧬",
                font.clone(),
                icon,
            );
            ui.painter().text(
                rect.left_center() + egui::vec2(34.0, 0.0),
                Align2::LEFT_CENTER,
                &name,
                font,
                fg,
            );
            if resp.clicked() {
                *action = HomeAction::OpenRecentFile(path.clone());
            }
        }
    });

    ui.data_mut(|d| d.insert_temp(search_id, search));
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

            if toolbar_button(ui, icons::import(), "Session").clicked() {
                *action = HomeAction::OpenSession;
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

        ui.add_space(18.0);
        ui.label(RichText::new("Recent Sessions").size(18.0).strong());
        if app.recent_sessions.is_empty() {
            ui.weak("—");
        }
        for path in &app.recent_sessions {
            ui.horizontal(|ui| {
                let available = path.exists();
                let label = if available {
                    file_name(path)
                } else {
                    format!("{} (unavailable)", file_name(path))
                };
                if ui
                    .add_enabled(available, egui::Button::new(label))
                    .clicked()
                {
                    *action = HomeAction::OpenRecentSession(path.clone());
                }
                if ui
                    .small_button("×")
                    .on_hover_text("Remove from Recent Sessions")
                    .clicked()
                {
                    *action = HomeAction::RemoveRecentSession(path.clone());
                }
            });
        }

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
