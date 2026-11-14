use crate::app::GeneRs;
use crate::icons;
use crate::model::SeqKind;
use crate::seqview::DocTab;
use crate::ui::components::help_text;
use crate::ui::layout::{centered_column, empty_state, primary_action, section_header};
use crate::ui::theme::{palette, spacing};
use eframe::egui::{self, Align2, FontId, RichText, Sense, StrokeKind};
use std::path::{Path, PathBuf};

pub enum HomeAction {
    None,
    OpenFolder,
    OpenFile,
    OpenSession,
    NewSequence,
    CreateSequence(SeqKind),
    OpenAssembly,
    OpenAlignmentDialog,
    OpenRecentFile(PathBuf),
    OpenRecentProject(PathBuf),
    OpenRecentSession(PathBuf),
    RemoveRecentSession(PathBuf),
    RefreshProjectFiles,
    SelectTab(usize),
    CloseTab(usize),
    Save,
    SaveAs,
    SaveAll,
    Export,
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
    TogglePcrPanel,
    ToggleGelPanel,
    ToggleCommonFeaturesPanel,
    ScanCommonFeatures,
    OpenFeatureLibrary,
}

pub fn file_name(p: &Path) -> String {
    p.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| p.display().to_string())
}

fn toolbar_button(
    ui: &mut egui::Ui,
    icon: egui::ImageSource<'static>,
    label: &str,
) -> egui::Response {
    let p = palette(ui);
    let size = egui::vec2(64.0, 52.0);
    let (rect, mut response) = ui.allocate_exact_size(size, Sense::click());

    // Accessibility: mark as button with label
    response.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, label));

    if ui.is_rect_visible(rect) {
        let bg = if response.hovered() || response.is_pointer_button_down_on() {
            p.surface_hover
        } else {
            p.surface
        };

        ui.painter().rect_filled(rect, 4.0, bg);
        ui.painter().rect_stroke(
            rect,
            4.0,
            egui::Stroke::new(1.0, p.border),
            StrokeKind::Outside,
        );
        if response.has_focus() {
            ui.painter().rect_stroke(
                rect.shrink(1.0),
                4.0,
                egui::Stroke::new(2.0, p.link),
                StrokeKind::Inside,
            );
        }

        let color = if response.hovered() { p.fg } else { p.fg_muted };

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

    // Keyboard activation: Enter/Space
    if response.has_focus()
        && (ui.input(|i| i.key_pressed(egui::Key::Enter))
            || ui.input(|i| i.key_pressed(egui::Key::Space)))
    {
        response.mark_changed();
    }

    response
}

pub fn project_panel(ui: &mut egui::Ui, app: &GeneRs, action: &mut HomeAction) {
    let p = palette(ui);
    match &app.project_folder {
        None => {
            centered_column(ui, 400.0, |ui| {
                ui.add_space(spacing::SP_XL);
                ui.label(
                    RichText::new("Sin carpeta abierta")
                        .size(20.0)
                        .family(crate::ui::fonts::bold())
                        .color(p.fg),
                );
                ui.add_space(spacing::SP_SM);
                help_text(
                    ui,
                    "Aquí aparecerán los archivos y subcarpetas del proyecto.",
                );
                ui.add_space(spacing::SP_LG);
                if primary_action(ui, "Abrir carpeta…") {
                    *action = HomeAction::OpenFolder;
                }
                ui.add_space(spacing::SP_SM);
                if ui.link("Abrir archivo…").clicked() {
                    *action = HomeAction::OpenFile;
                }
                ui.add_space(spacing::SP_XL);
            });
        }
        Some(folder) => folder_view(ui, app, folder, action),
    }
}

fn folder_view(ui: &mut egui::Ui, app: &GeneRs, folder: &Path, action: &mut HomeAction) {
    // Texto del buscador, guardado en la memoria temporal de egui
    let search_id = ui.make_persistent_id("project_search");
    let mut search: String = ui.data(|d| d.get_temp(search_id)).unwrap_or_default();

    let p = palette(ui);

    // Título + menú
    ui.add_space(spacing::SP_XS);
    ui.horizontal(|ui| {
        ui.add(
            egui::Label::new(RichText::new(file_name(folder)).size(18.0).color(p.link)).truncate(),
        );
    });

    ui.horizontal(|ui| {
        if ui
            .small_button("Actualizar")
            .on_hover_text("Actualizar archivos del proyecto")
            .clicked()
        {
            *action = HomeAction::RefreshProjectFiles;
        }
        if let Some(parent) = folder.parent()
            && ui
                .small_button("Subir")
                .on_hover_text("Carpeta superior")
                .clicked()
        {
            *action = HomeAction::OpenRecentProject(parent.to_path_buf());
        }
    });
    ui.add_space(spacing::SP_SM);

    // Buscador
    egui::Frame::new()
        .fill(p.surface)
        .stroke(egui::Stroke::new(1.0, p.border))
        .corner_radius(4)
        .inner_margin(egui::Margin::symmetric(
            spacing::SP_SM as i8,
            spacing::SP_XS as i8,
        ))
        .show(ui, |ui| {
            ui.add(
                egui::TextEdit::singleline(&mut search)
                    .hint_text("Buscar y filtrar archivos")
                    .frame(egui::Frame::NONE)
                    .desired_width(f32::INFINITY),
            );
        });
    ui.add_space(spacing::SP_SM);

    // Archivos cacheados por la aplicación; abrir la carpeta o pulsar
    // refrescar es lo que vuelve a leer el disco.
    let files = &app.project_files;

    // Archivo "activo": el que coincide con el nombre de la pestaña abierta
    let active_path = match app.tabs.get(app.active) {
        Some(crate::app::Tab::Sequence(d)) => d.storage.source.clone(),
        _ => None,
    };
    let needle = search.to_lowercase();

    egui::ScrollArea::vertical().show(ui, |ui| {
        for path in files {
            let name = file_name(path);
            if !needle.is_empty() && !name.to_lowercase().contains(&needle) {
                continue;
            }
            let selected = active_path.as_ref() == Some(path);
            let is_dir = path.is_dir();

            let resp =
                crate::ui::layout::list_row(ui, None, &name, is_dir.then_some("Carpeta"), selected);
            if resp.clicked() {
                *action = if is_dir {
                    HomeAction::OpenRecentProject(path.clone())
                } else {
                    HomeAction::OpenRecentFile(path.clone())
                };
            }
        }
    });

    ui.data_mut(|d| d.insert_temp(search_id, search));
}

/// Render the toolbar content (without Panel::top).
/// Call this inside a root Panel::top for proper layout.
pub fn toolbar_contents(ui: &mut egui::Ui, action: &mut HomeAction) {
    ui.add_space(spacing::SP_SM);
    ui.horizontal(|ui| {
        ui.add_space(spacing::SP_SM);
        ui.spacing_mut().item_spacing.x = spacing::SP_XS;
        if toolbar_button(ui, icons::new(), "Nueva").clicked() {
            *action = HomeAction::NewSequence;
        }
        if toolbar_button(ui, icons::open(), "Abrir").clicked() {
            *action = HomeAction::OpenFile;
        }
        if toolbar_button(ui, icons::import(), "Sesión").clicked() {
            *action = HomeAction::OpenSession;
        }
    });
    ui.add_space(spacing::SP_SM);
}

/// Panel raíz de la toolbar; debe llamarse antes del CentralPanel.
pub fn toolbar(ui: &mut egui::Ui, action: &mut HomeAction) {
    egui::Panel::top("toolbar")
        .frame(egui::Frame::NONE)
        .show(ui, |ui| {
            toolbar_contents(ui, action);
        });
}

pub fn content(ui: &mut egui::Ui, app: &GeneRs, action: &mut HomeAction) {
    egui::ScrollArea::vertical().show(ui, |ui| {
        centered_column(ui, 600.0, |ui| {
            ui.add_space(spacing::SP_2XL);
            ui.label(
                RichText::new("gene-rs")
                    .size(40.0)
                    .family(crate::ui::fonts::bold()),
            );
            ui.add_space(spacing::SP_XS);
            ui.label(
                RichText::new(format!("Versión {}", env!("CARGO_PKG_VERSION")))
                    .size(14.0)
                    .color(palette(ui).fg_muted),
            );
            ui.add_space(spacing::SP_2XL);

            // Recent projects
            section_header(ui, "Proyectos recientes");
            ui.add_space(spacing::SP_XS);
            if app.recent_projects.is_empty() {
                empty_state(
                    ui,
                    "Sin proyectos recientes",
                    Some("Abrir carpeta…"),
                    Some(|_ui: &mut egui::Ui| {
                        *action = HomeAction::OpenFolder;
                    }),
                );
            } else {
                for p in &app.recent_projects {
                    if ui
                        .add(
                            egui::Button::new(RichText::new(file_name(p)).size(14.0))
                                .fill(palette(ui).surface)
                                .stroke(egui::Stroke::new(1.0, palette(ui).border))
                                .corner_radius(4)
                                .sense(egui::Sense::click()),
                        )
                        .on_hover_text(p.display().to_string())
                        .clicked()
                    {
                        *action = HomeAction::OpenRecentProject(p.clone());
                    }
                    ui.add_space(spacing::SP_XS);
                }
            }

            ui.add_space(spacing::SP_LG);
            section_header(ui, "Archivos recientes");
            ui.add_space(spacing::SP_XS);
            if app.recent_files.is_empty() {
                empty_state(
                    ui,
                    "Sin archivos recientes",
                    Some("Abrir archivo…"),
                    Some(|_ui: &mut egui::Ui| {
                        *action = HomeAction::OpenFile;
                    }),
                );
            } else {
                for p in &app.recent_files {
                    if ui
                        .add(
                            egui::Button::new(RichText::new(file_name(p)).size(14.0))
                                .fill(palette(ui).surface)
                                .stroke(egui::Stroke::new(1.0, palette(ui).border))
                                .corner_radius(4)
                                .sense(egui::Sense::click()),
                        )
                        .on_hover_text(p.display().to_string())
                        .clicked()
                    {
                        *action = HomeAction::OpenRecentFile(p.clone());
                    }
                    ui.add_space(spacing::SP_XS);
                }
            }

            ui.add_space(spacing::SP_LG);
            section_header(ui, "Sesiones recientes");
            ui.add_space(spacing::SP_XS);
            if app.recent_sessions.is_empty() {
                empty_state(
                    ui,
                    "Sin sesiones recientes",
                    None,
                    None::<fn(&mut egui::Ui)>,
                );
            } else {
                for path in &app.recent_sessions {
                    ui.horizontal(|ui| {
                        let resp = ui.add(
                            egui::Button::new(RichText::new(file_name(path)).size(14.0))
                                .fill(palette(ui).surface)
                                .stroke(egui::Stroke::new(1.0, palette(ui).border))
                                .corner_radius(4),
                        );
                        if resp.clicked() {
                            *action = HomeAction::OpenRecentSession(path.clone());
                        }
                        ui.add_space(spacing::SP_SM);
                        if ui
                            .small_button("×")
                            .on_hover_text("Quitar de sesiones recientes")
                            .clicked()
                        {
                            *action = HomeAction::RemoveRecentSession(path.clone());
                        }
                    });
                    ui.add_space(spacing::SP_XS);
                }
            }

            ui.add_space(spacing::SP_XL);
            egui::CollapsingHeader::new("Novedades").show(ui, |ui| {
                ui.label("Primera versión de gene-rs.");
            });
            egui::CollapsingHeader::new("Primeros pasos con gene-rs")
                .default_open(true)
                .show(ui, |ui| {
                    ui.label("Abre una carpeta de proyecto o crea una secuencia nueva.");
                });
        });
    });
}
