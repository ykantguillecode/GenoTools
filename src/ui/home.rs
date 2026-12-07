use crate::app::GenoTools;
use crate::icons;
use crate::model::SeqKind;
use crate::seqview::DocTab;
use crate::ui::components::help_text;
use crate::ui::layout::{
    activated, centered_column, collapsing_header, empty_state, icon_button, primary_action,
    section_header, toolbar_button,
};
use crate::ui::theme::{palette, spacing};
use eframe::egui::{self, RichText};
use std::path::{Path, PathBuf};

pub enum HomeAction {
    OpenSettings,
    None,
    OpenFolder,
    OpenFile,
    OpenSession,
    NewSequence,
    CreateSequence(SeqKind),
    OpenAssembly,
    OpenAlignmentDialog,
    OpenSequencingDialog,
    OpenRecentFile(PathBuf),
    OpenRecentProject(PathBuf),
    OpenRecentSession(PathBuf),
    RemoveRecentSession(PathBuf),
    RefreshProjectFiles,
    SelectTab(usize),
    CloseTab(usize),
    SaveAll,
    Export,
    SaveSession,
    SaveSessionAs,
    Quit,
    DuplicateDocument,
    CreateVersionedCopy,
    GenerateReport,
    SaveVersionedCopy,
    OpenSelection,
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
    ToggleProjectPanel,
    ScanCommonFeatures,
    OpenFeatureLibrary,
}

pub fn file_name(p: &Path) -> String {
    p.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| p.display().to_string())
}

pub fn project_panel(ui: &mut egui::Ui, app: &GenoTools, action: &mut HomeAction) {
    let Some(folder) = &app.project_folder else {
        let p = palette(ui);
        centered_column(ui, 320.0, |ui| {
            ui.add_space(spacing::SP_XL);
            ui.label(
                RichText::new("Sin carpeta abierta")
                    .size(18.0)
                    .family(crate::ui::fonts::bold())
                    .color(p.fg),
            );
            ui.add_space(spacing::SP_XS);
            help_text(
                ui,
                "Abre una carpeta para explorar aquí sus archivos y subcarpetas.",
            );
        });
        return;
    };

    folder_view(ui, app, folder, action);
}

fn folder_view(ui: &mut egui::Ui, app: &GenoTools, folder: &Path, action: &mut HomeAction) {
    // Texto del buscador, guardado en la memoria temporal de egui
    let search_id = ui.make_persistent_id("project_search");
    let mut search: String = ui.data(|d| d.get_temp(search_id)).unwrap_or_default();

    let p = palette(ui);

    // Título + menú
    ui.add_space(spacing::SP_XS);
    ui.horizontal(|ui| {
        let title_width = (ui.available_width() - 28.0).max(0.0);
        ui.add_sized(
            [title_width, 22.0],
            egui::Label::new(RichText::new(file_name(folder)).size(18.0).color(p.link)).truncate(),
        );
        if icon_button(ui, "«", "Ocultar panel de proyecto").clicked() {
            *action = HomeAction::ToggleProjectPanel;
        }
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
            if activated(&resp) {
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
        if activated(&toolbar_button(ui, icons::new(), "Nueva")) {
            *action = HomeAction::NewSequence;
        }
        if activated(&toolbar_button(ui, icons::open(), "Abrir")) {
            *action = HomeAction::OpenFile;
        }
        if activated(&toolbar_button(ui, icons::import(), "Sesión")) {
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

fn project_dashboard(ui: &mut egui::Ui, app: &GenoTools, folder: &Path, action: &mut HomeAction) {
    let p = palette(ui);

    egui::ScrollArea::vertical().show(ui, |ui| {
        centered_column(ui, 600.0, |ui| {
            ui.add_space(spacing::SP_XL);
            ui.label(RichText::new("Proyecto").size(13.0).color(p.fg_muted));
            ui.add_space(spacing::SP_XS);
            ui.label(
                RichText::new(file_name(folder))
                    .size(32.0)
                    .family(crate::ui::fonts::bold()),
            );
            ui.add(
                egui::Label::new(
                    RichText::new(folder.display().to_string())
                        .size(13.0)
                        .color(p.fg_muted),
                )
                .truncate(),
            )
            .on_hover_text(folder.display().to_string());
            ui.add_space(spacing::SP_SM);
            help_text(
                ui,
                "El panel de proyecto muestra los archivos y carpetas de este directorio.",
            );
            ui.add_space(spacing::SP_MD);

            ui.horizontal_wrapped(|ui| {
                if primary_action(ui, "Abrir archivo…") {
                    *action = HomeAction::OpenFile;
                }
                if ui.button("Nueva secuencia").clicked() {
                    *action = HomeAction::NewSequence;
                }
                if ui.button("Actualizar archivos").clicked() {
                    *action = HomeAction::RefreshProjectFiles;
                }
            });

            ui.add_space(spacing::SP_SM);
            help_text(
                ui,
                &format!(
                    "{} entrada(s) en el proyecto, sin contar archivos ocultos.",
                    app.project_files.len()
                ),
            );

            ui.add_space(spacing::SP_LG);
            section_header(ui, "Archivos recientes");
            ui.add_space(spacing::SP_XS);
            if app.recent_files.is_empty() {
                help_text(ui, "Todavía no hay archivos abiertos recientemente.");
            } else {
                for path in app.recent_files.iter().take(6) {
                    if ui
                        .add(
                            egui::Button::new(RichText::new(file_name(path)).size(14.0))
                                .fill(p.surface)
                                .stroke(egui::Stroke::new(1.0, p.border))
                                .corner_radius(4),
                        )
                        .on_hover_text(path.display().to_string())
                        .clicked()
                    {
                        *action = HomeAction::OpenRecentFile(path.clone());
                    }
                    ui.add_space(spacing::SP_XS);
                }
            }

            ui.add_space(spacing::SP_LG);
            section_header(ui, "Sesiones recientes");
            ui.add_space(spacing::SP_XS);
            if app.recent_sessions.is_empty() {
                help_text(ui, "Todavía no hay sesiones recientes.");
            } else {
                for path in app.recent_sessions.iter().take(6) {
                    if ui
                        .add(
                            egui::Button::new(RichText::new(file_name(path)).size(14.0))
                                .fill(p.surface)
                                .stroke(egui::Stroke::new(1.0, p.border))
                                .corner_radius(4),
                        )
                        .on_hover_text(path.display().to_string())
                        .clicked()
                    {
                        *action = HomeAction::OpenRecentSession(path.clone());
                    }
                    ui.add_space(spacing::SP_XS);
                }
            }

            ui.add_space(spacing::SP_XL);
        });
    });
}

pub fn content(ui: &mut egui::Ui, app: &GenoTools, action: &mut HomeAction) {
    if let Some(folder) = &app.project_folder {
        project_dashboard(ui, app, folder, action);
        return;
    }

    egui::ScrollArea::vertical().show(ui, |ui| {
        centered_column(ui, 600.0, |ui| {
            ui.add_space(spacing::SP_2XL);
            ui.label(
                RichText::new("GenoTools")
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
                        if icon_button(ui, "×", "Quitar de sesiones recientes").clicked() {
                            *action = HomeAction::RemoveRecentSession(path.clone());
                        }
                    });
                    ui.add_space(spacing::SP_XS);
                }
            }

            ui.add_space(spacing::SP_XL);
            collapsing_header(ui, "Novedades", "home_changelog_open", false, |ui| {
                ui.label("Primera versión de GenoTools.");
            });
            collapsing_header(
                ui,
                "Primeros pasos con GenoTools",
                "home_getting_started_open",
                true,
                |ui| {
                    ui.label("Abre una carpeta de proyecto o crea una secuencia nueva.");
                },
            );
        });
    });
}
