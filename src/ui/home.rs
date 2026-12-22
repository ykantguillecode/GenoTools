use crate::ui::app::{GenoTools, Tab};
use crate::ui::commands::{Command, HomeAction};
use crate::ui::components::help_text;
use crate::ui::icons;
use crate::ui::layout::{
    SMALL_BUTTON, activated, icon_button, list_row, section_header, svg_button,
};
use crate::ui::theme::{palette, spacing};
use eframe::egui::{self, RichText};
use std::path::{Path, PathBuf};

pub(crate) fn no_folder_label() -> &'static str {
    tr!("No folder open", "Sin carpeta abierta")
}

pub(crate) fn project_label() -> &'static str {
    tr!("Project", "Proyecto")
}

pub fn file_name(p: &Path) -> String {
    p.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| p.display().to_string())
}

/// Menú de la pestaña activa: pertenencia a cada colección y colección nueva.
pub fn collection_menu(ui: &mut egui::Ui, app: &GenoTools, action: &mut HomeAction) {
    let Some(Tab::Sequence(document)) = app.tabs.get(app.active) else {
        return;
    };
    ui.label(tr!("Collections", "Colecciones"));
    for name in app.collection_names() {
        let mut member = document.view.collections.contains(&name);
        if ui.checkbox(&mut member, &name).changed() {
            *action = if member {
                HomeAction::AddToCollection(name)
            } else {
                HomeAction::RemoveFromCollection(name)
            };
            ui.close();
        }
    }
    let id = ui.make_persistent_id("tab_collection_new");
    let mut text: String = ui.data(|d| d.get_temp(id)).unwrap_or_default();
    let edit = ui.add(
        egui::TextEdit::singleline(&mut text).hint_text(tr!("New collection", "Nueva colección")),
    );
    let name = text.trim().to_owned();
    if edit.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter)) && !name.is_empty() {
        *action = HomeAction::AddToCollection(name);
        text.clear();
        ui.close();
    }
    ui.data_mut(|d| d.insert_temp(id, text));
}

/// Colecciones: etiquetas de los documentos abiertos. No se pinta mientras
/// no haya ninguna (la primera se crea en el menú contextual de la pestaña).
pub fn collections_section(ui: &mut egui::Ui, app: &GenoTools, action: &mut HomeAction) {
    let names = app.collection_names();
    let active = match app.tabs.get(app.active) {
        Some(Tab::Sequence(document)) => Some(document),
        _ => None,
    };
    if names.is_empty() {
        return;
    }

    let filter_id = ui.make_persistent_id("collection_filter");
    let mut filter: String = ui.data(|d| d.get_temp(filter_id)).unwrap_or_default();

    ui.add_space(spacing::SP_SM);
    section_header(ui, tr!("Collections", "Colecciones"));
    ui.add(
        egui::TextEdit::singleline(&mut filter)
            .hint_text(tr!(
                "Filter by document or feature",
                "Filtrar por documento o feature"
            ))
            .desired_width(f32::INFINITY),
    );

    for name in &names {
        let members = app.collection_members(name);
        let shown: Vec<&(usize, String)> = members
            .iter()
            .filter(|(index, _)| app.collection_member_matches(*index, &filter))
            .collect();
        if !filter.trim().is_empty() && shown.is_empty() {
            continue;
        }
        egui::CollapsingHeader::new(format!("{name} ({})", members.len()))
            .id_salt(("collection", name))
            .show(ui, |ui| {
                for (index, doc_name) in &shown {
                    if list_row(ui, None, doc_name, None, *index == app.active).clicked() {
                        *action = HomeAction::SelectTab(*index);
                    }
                }
                if let Some(document) = active {
                    let member = document.view.collections.contains(name);
                    let label = if member {
                        tr!("Remove active document", "Quitar el documento activo")
                    } else {
                        tr!("Add active document", "Añadir el documento activo")
                    };
                    if crate::ui::layout::text_action(ui, label) {
                        *action = if member {
                            HomeAction::RemoveFromCollection(name.clone())
                        } else {
                            HomeAction::AddToCollection(name.clone())
                        };
                    }
                }
            });
    }

    ui.data_mut(|d| {
        d.insert_temp(filter_id, filter);
    });
    ui.add_space(spacing::SP_SM);
}

pub fn project_panel(ui: &mut egui::Ui, app: &GenoTools, action: &mut HomeAction) {
    collections_section(ui, app, action);
    let Some(folder) = &app.project_folder else {
        ui.add_space(spacing::SP_SM);
        section_header(ui, no_folder_label());
        ui.add_space(spacing::SP_XS);
        help_text(
            ui,
            tr!(
                "Open a folder to browse its files and subfolders here.",
                "Abre una carpeta para explorar aquí sus archivos y subcarpetas."
            ),
        );
        if crate::ui::layout::text_action(ui, Command::OpenFolder.label()) {
            *action = HomeAction::Command(Command::OpenFolder);
        }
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
        if icon_button(
            ui,
            "«",
            tr!("Hide project panel", "Ocultar panel de proyecto"),
        )
        .clicked()
        {
            *action = HomeAction::Command(Command::ToggleProjectPanel);
        }
    });

    ui.horizontal(|ui| {
        if ui
            .small_button(tr!("Refresh", "Actualizar"))
            .on_hover_text(tr!(
                "Refresh project files",
                "Actualizar archivos del proyecto"
            ))
            .clicked()
        {
            *action = HomeAction::RefreshProjectFiles;
        }
        if let Some(parent) = folder.parent()
            && ui
                .small_button(tr!("Up", "Subir"))
                .on_hover_text(tr!("Parent folder", "Carpeta superior"))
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
                    .hint_text(tr!("Filter files", "Filtrar archivos"))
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
        Some(crate::ui::app::Tab::Sequence(d)) => d.storage.source.clone(),
        _ => None,
    };
    let needle = search.to_lowercase();
    // Un clic selecciona; doble clic o Enter abren.
    let picked_id = ui.make_persistent_id("project_selected");
    let picked: Option<PathBuf> = ui.data(|d| d.get_temp(picked_id));

    egui::ScrollArea::vertical().show(ui, |ui| {
        for (path, is_dir) in files {
            let is_dir = *is_dir;
            let name = file_name(path);
            if !needle.is_empty() && !name.to_lowercase().contains(&needle) {
                continue;
            }
            let selected = picked.as_ref().or(active_path.as_ref()) == Some(path);

            let resp = list_row(
                ui,
                None,
                &name,
                is_dir.then_some(tr!("Folder", "Carpeta")),
                selected,
            );
            if resp.clicked() {
                ui.data_mut(|d| d.insert_temp(picked_id, path.clone()));
            }
            if resp.double_clicked() || resp.changed() {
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

const TWO_COLUMNS_FROM: f32 = 760.0;

/// Página de inicio: acciones para abrir y lo abierto recientemente.
pub fn content(ui: &mut egui::Ui, app: &GenoTools, action: &mut HomeAction) {
    egui::ScrollArea::vertical().show(ui, |ui| {
        let two = ui.available_width() >= TWO_COLUMNS_FROM;
        let width = ui.available_width().min(if two { 880.0 } else { 480.0 });
        ui.vertical_centered(|ui| {
            ui.allocate_ui_with_layout(
                egui::vec2(width, 0.0),
                egui::Layout::top_down(egui::Align::Min),
                |ui| {
                    ui.set_width(width);
                    ui.add_space(spacing::SP_XL);
                    header(ui, app);
                    ui.add_space(spacing::SP_XL);
                    if two {
                        ui.columns(2, |columns| {
                            open_actions(&mut columns[0], app, action);
                            recent(&mut columns[1], app, action);
                        });
                    } else {
                        open_actions(ui, app, action);
                        ui.add_space(spacing::SP_LG);
                        recent(ui, app, action);
                    }
                    ui.add_space(spacing::SP_XL);
                },
            );
        });
    });
}

fn header(ui: &mut egui::Ui, app: &GenoTools) {
    let muted = palette(ui).fg_muted;
    let title = |text: String| {
        RichText::new(text)
            .size(22.0)
            .family(crate::ui::fonts::bold())
    };
    if let Some(folder) = &app.project_folder {
        ui.label(RichText::new(project_label()).color(muted));
        ui.add(egui::Label::new(title(file_name(folder))).truncate());
        let path = folder.display().to_string();
        ui.add(egui::Label::new(RichText::new(&path).color(muted)).truncate())
            .on_hover_text(path);
    } else {
        ui.horizontal(|ui| {
            ui.add(
                egui::Image::new(icons::logo())
                    .fit_to_exact_size(egui::Vec2::splat(44.0))
                    .alt_text(tr!("GenoTools logo", "Logotipo de GenoTools")),
            );
            ui.vertical(|ui| {
                ui.label(title("GenoTools".to_owned()));
                let version = env!("CARGO_PKG_VERSION");
                ui.label(
                    RichText::new(trf!("Version {version}", "Versión {version}")).color(muted),
                );
            });
        });
    }
}

fn open_actions(ui: &mut egui::Ui, app: &GenoTools, action: &mut HomeAction) {
    section_header(ui, tr!("Open", "Abrir"));
    ui.add_space(spacing::SP_XS);
    for command in [
        Command::NewSequence,
        Command::OpenFile,
        Command::OpenFolder,
        Command::OpenSession,
    ] {
        // Con un proyecto abierto no se repite "Abrir carpeta".
        if command == Command::OpenFolder && app.project_folder.is_some() {
            continue;
        }
        if activated(&list_row(ui, None, command.label(), None, false)) {
            *action = HomeAction::Command(command);
        }
    }
}

fn recent_row(ui: &mut egui::Ui, path: &Path) -> bool {
    let response =
        list_row(ui, None, &file_name(path), None, false).on_hover_text(path.display().to_string());
    activated(&response)
}

fn recent(ui: &mut egui::Ui, app: &GenoTools, action: &mut HomeAction) {
    if app.recent_files.is_empty()
        && app.recent_sessions.is_empty()
        && app.recent_projects.is_empty()
    {
        section_header(ui, tr!("Recent", "Recientes"));
        ui.add_space(spacing::SP_XS);
        help_text(
            ui,
            tr!(
                "Files, folders and sessions you open will be listed here.",
                "Aquí aparecerán los archivos, carpetas y sesiones que abras."
            ),
        );
        return;
    }

    let section = |ui: &mut egui::Ui, title: &str, paths: &[PathBuf]| {
        if !paths.is_empty() {
            section_header(ui, title);
            ui.add_space(spacing::SP_XS);
        }
        !paths.is_empty()
    };

    if section(
        ui,
        tr!("Recent files", "Archivos recientes"),
        &app.recent_files,
    ) {
        for path in &app.recent_files {
            if recent_row(ui, path) {
                *action = HomeAction::OpenRecentFile(path.clone());
            }
        }
        ui.add_space(spacing::SP_MD);
    }

    if section(
        ui,
        tr!("Recent sessions", "Sesiones recientes"),
        &app.recent_sessions,
    ) {
        for path in &app.recent_sessions {
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let remove = tr!(
                    "Remove from recent sessions",
                    "Quitar de sesiones recientes"
                );
                if svg_button(ui, icons::close(), remove, SMALL_BUTTON, true, false)
                    .on_hover_text(remove)
                    .clicked()
                {
                    *action = HomeAction::RemoveRecentSession(path.clone());
                }
                if recent_row(ui, path) {
                    *action = HomeAction::OpenRecentSession(path.clone());
                }
            });
        }
        ui.add_space(spacing::SP_MD);
    }

    // La carpeta ya abierta tiene su panel; no se listan otras encima.
    if app.project_folder.is_none()
        && section(
            ui,
            tr!("Recent projects", "Proyectos recientes"),
            &app.recent_projects,
        )
    {
        for path in &app.recent_projects {
            if recent_row(ui, path) {
                *action = HomeAction::OpenRecentProject(path.clone());
            }
        }
    }
}
