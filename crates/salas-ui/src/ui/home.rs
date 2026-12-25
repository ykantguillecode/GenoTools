use crate::ui::app::{Salas, Tab};
use crate::ui::commands::{Command, HomeAction};
use crate::ui::components::help_text;
use crate::ui::icons;
use crate::ui::layout::{
    ACTION_BUTTON, SMALL_BUTTON, activated, icon_button, list_row, section_header, svg_action,
    svg_button,
};
use crate::ui::motion::lerp_color;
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
pub fn collection_menu(ui: &mut egui::Ui, app: &Salas, action: &mut HomeAction) {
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
pub fn collections_section(ui: &mut egui::Ui, app: &Salas, action: &mut HomeAction) {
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
        // `CollapsingHeader` no trunca: se le pasa el texto ya cortado.
        let title = crate::ui::layout::ellipsis_galley(
            ui,
            &format!("{name} ({})", members.len()),
            egui::TextStyle::Button.resolve(ui.style()),
            egui::Color32::PLACEHOLDER,
            ui.available_width() - ui.spacing().indent,
        );
        egui::CollapsingHeader::new(title)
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

pub fn project_panel(ui: &mut egui::Ui, app: &Salas, action: &mut HomeAction) {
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
        ui.add_space(spacing::SP_XS);
        let p = palette(ui);
        let icon = egui::Image::new(icons::folder_open())
            .tint(p.fg)
            .fit_to_exact_size(egui::vec2(14.0, 14.0));
        if ui
            .add(egui::Button::image_and_text(
                icon,
                Command::OpenFolder.label(),
            ))
            .clicked()
        {
            *action = HomeAction::Command(Command::OpenFolder);
        }
        return;
    };

    folder_view(ui, app, folder, action);
}

/// Clase de archivo para el color del icono del explorador.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum FileKind {
    Folder,
    /// GenBank, EMBL y SnapGene.
    Annotated,
    /// FASTA y FASTQ.
    Sequence,
    /// GFF/GTF y trazas ABI.
    Track,
    Session,
    Other,
}

/// Icono y clase de una entrada; función pura sobre el nombre (el `.gz` se ignora).
pub(crate) fn file_look(path: &Path, is_dir: bool) -> (egui::ImageSource<'static>, FileKind) {
    if is_dir {
        return (icons::folder(), FileKind::Folder);
    }
    let mut extension = crate::formats::lowercase_extension(path);
    if extension == "gz"
        && let Some(stem) = path.file_stem()
    {
        extension = crate::formats::lowercase_extension(Path::new(stem));
    }
    let kind = match extension.as_str() {
        "gb" | "gbk" | "gbff" | "genbank" | "embl" | "dna" => FileKind::Annotated,
        "fa" | "fasta" | "fna" | "ffn" | "faa" | "fas" | "fastq" | "fq" => FileKind::Sequence,
        "gff" | "gff3" | "gtf" | "ab1" | "abi" => FileKind::Track,
        "grsx" => FileKind::Session,
        _ => FileKind::Other,
    };
    (icons::file(), kind)
}

/// Color del icono por clase; sale de la paleta del tema y solo tiñe el icono.
fn kind_color(kind: FileKind, p: &crate::ui::theme::Palette) -> egui::Color32 {
    match kind {
        FileKind::Folder => lerp_color(p.fg_muted, p.accent, 0.5),
        FileKind::Annotated => p.accent,
        FileKind::Sequence => p.success,
        FileKind::Track => p.warning,
        FileKind::Session => p.link,
        FileKind::Other => p.fg_muted,
    }
}

/// Altura de las filas del árbol; más baja con «filas compactas».
fn row_height() -> f32 {
    if crate::ui::settings::compact_rows() {
        18.0
    } else {
        22.0
    }
}
const INDENT: f32 = 12.0;
// shortcut: lectura síncrona de directorios al desplegar; profundidad y entradas
// acotadas, subir los límites o leer en un hilo si hay carpetas enormes o en red.
const MAX_TREE_DEPTH: usize = 8;
pub(crate) const MAX_DIR_ENTRIES: usize = 2000;

struct TreeRow<'a> {
    depth: usize,
    path: &'a Path,
    is_dir: bool,
    /// `Some(abierta)` si la carpeta se puede desplegar.
    expandable: Option<bool>,
    selected: bool,
    name: &'a str,
    meta: Option<&'a str>,
}

fn tree_row(ui: &mut egui::Ui, row: &TreeRow) -> egui::Response {
    let p = palette(ui);
    let (rect, resp) = ui.allocate_exact_size(
        egui::vec2(ui.available_width(), row_height()),
        egui::Sense::click(),
    );
    let label = match (row.is_dir, row.expandable) {
        (true, Some(true)) => trf!("{}, folder, expanded", "{}, carpeta, desplegada", row.name),
        (true, _) => trf!("{}, folder, collapsed", "{}, carpeta, plegada", row.name),
        _ => row.name.to_owned(),
    };
    resp.widget_info(|| {
        egui::WidgetInfo::selected(egui::Role::TreeItem, true, row.selected, &label)
    });

    let hover = crate::ui::motion::hover_t(ui, &resp);
    let bg = if row.selected {
        p.selection
    } else {
        lerp_color(egui::Color32::TRANSPARENT, p.surface_hover, hover)
    };
    ui.painter().rect_filled(rect, 4.0, bg);
    if resp.has_focus() {
        ui.painter().rect_stroke(
            rect.shrink(1.0),
            4.0,
            egui::Stroke::new(2.0, p.link),
            egui::StrokeKind::Inside,
        );
    }

    let mut x = rect.left() + spacing::SP_XS + row.depth as f32 * INDENT;
    let cy = rect.center().y;
    let slot = |x: f32, side: f32| {
        egui::Rect::from_center_size(egui::pos2(x + side / 2.0, cy), egui::vec2(side, side))
    };
    if let Some(open) = row.expandable {
        let chevron = if open {
            icons::chevron_down()
        } else {
            icons::chevron_right()
        };
        egui::Image::new(chevron)
            .tint(p.fg_muted)
            .fit_to_exact_size(egui::vec2(12.0, 12.0))
            .paint_at(ui, slot(x, 12.0));
    }
    x += 14.0;
    let (mut icon, kind) = file_look(row.path, row.is_dir);
    if row.is_dir && row.expandable == Some(true) {
        icon = icons::folder_open();
    }
    egui::Image::new(icon)
        .tint(kind_color(kind, &p))
        .fit_to_exact_size(egui::vec2(14.0, 14.0))
        .paint_at(ui, slot(x, 14.0));
    x += 14.0 + spacing::SP_XS + 2.0;

    let meta = row.meta.map(|meta| {
        ui.painter().layout_no_wrap(
            meta.to_owned(),
            egui::FontId::proportional(11.0),
            p.fg_subtle,
        )
    });
    let mut right = rect.right() - spacing::SP_XS;
    if let Some(meta) = &meta {
        right -= meta.size().x;
        let pos = egui::pos2(right, cy - meta.size().y / 2.0);
        ui.painter().galley(pos, meta.clone(), p.fg_subtle);
        right -= spacing::SP_XS;
    }
    let text = crate::ui::layout::ellipsis_galley(
        ui,
        row.name,
        egui::FontId::proportional(13.5),
        p.fg,
        right - x,
    );
    let pos = egui::pos2(x, cy - text.size().y / 2.0);
    ui.painter().galley(pos, text, p.fg);
    resp
}

/// Estado que `folder_view` comparte con cada fila del árbol.
struct TreeCtx<'a> {
    app: &'a Salas,
    selected: Option<PathBuf>,
    picked_id: egui::Id,
}

fn show_entries(
    ui: &mut egui::Ui,
    tree: &mut TreeCtx,
    entries: &[(PathBuf, bool)],
    depth: usize,
    action: &mut HomeAction,
) {
    for (path, is_dir) in entries {
        let name = file_name(path);
        let expandable = (*is_dir && depth < MAX_TREE_DEPTH).then(|| {
            egui::collapsing_header::CollapsingState::load_with_default_open(
                ui.ctx(),
                ui.make_persistent_id(("project_tree", path)),
                false,
            )
            .is_open()
        });
        let resp = tree_row(
            ui,
            &TreeRow {
                depth,
                path,
                is_dir: *is_dir,
                expandable,
                selected: tree.selected.as_ref() == Some(path),
                name: &name,
                meta: None,
            },
        );
        let enter = resp.has_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
        if resp.clicked() || enter {
            ui.data_mut(|d| d.insert_temp(tree.picked_id, path.clone()));
        }
        if resp.double_clicked() {
            *action = if *is_dir {
                HomeAction::OpenRecentProject(path.clone())
            } else {
                HomeAction::OpenRecentFile(path.clone())
            };
        } else if !*is_dir && enter {
            *action = HomeAction::OpenRecentFile(path.clone());
        }
        if expandable.is_none() {
            continue;
        }
        let id = ui.make_persistent_id(("project_tree", path));
        let mut state =
            egui::collapsing_header::CollapsingState::load_with_default_open(ui.ctx(), id, false);
        let key = resp.has_focus().then(|| {
            ui.input(|i| {
                (
                    i.key_pressed(egui::Key::ArrowRight),
                    i.key_pressed(egui::Key::ArrowLeft),
                )
            })
        });
        if (resp.clicked() && !resp.double_clicked()) || (enter && *is_dir) {
            state.toggle(ui);
        } else if let Some((right, left)) = key {
            if right {
                state.set_open(true);
            } else if left {
                state.set_open(false);
            }
        }
        if state.is_open() && !tree.app.project_tree.contains_key(path) {
            if matches!(action, HomeAction::None) {
                *action = HomeAction::LoadFolder(path.clone());
            }
            ui.ctx().request_repaint();
        }
        state.show_body_unindented(ui, |ui| match tree.app.project_tree.get(path) {
            Some(children) if children.is_empty() => {
                let (rect, _) = ui.allocate_exact_size(
                    egui::vec2(ui.available_width(), row_height()),
                    egui::Sense::hover(),
                );
                ui.painter().text(
                    egui::pos2(
                        rect.left() + spacing::SP_XS + (depth + 1) as f32 * INDENT + 28.0,
                        rect.center().y,
                    ),
                    egui::Align2::LEFT_CENTER,
                    tr!("Empty", "Vacía"),
                    egui::FontId::proportional(12.0),
                    palette(ui).fg_subtle,
                );
            }
            Some(children) => show_entries(ui, tree, children, depth + 1, action),
            None => {}
        });
        state.store(ui.ctx());
    }
}

/// Entradas ya cargadas cuyo nombre contiene `needle`, con su ruta relativa.
// shortcut: solo busca en carpetas ya cargadas (desplegadas alguna vez), sin leer
// disco; indexar en segundo plano si se quiere buscar en todo el proyecto.
fn filter_matches(app: &Salas, root: &Path, needle: &str) -> Vec<(PathBuf, bool, String)> {
    let mut out = Vec::new();
    let mut stack: Vec<&[(PathBuf, bool)]> = vec![&app.project_files];
    while let Some(entries) = stack.pop() {
        for (path, is_dir) in entries {
            if file_name(path).to_lowercase().contains(needle) {
                let parent = path
                    .parent()
                    .and_then(|parent| parent.strip_prefix(root).ok())
                    .map(|parent| parent.display().to_string())
                    .unwrap_or_default();
                out.push((path.clone(), *is_dir, parent));
            }
            if *is_dir && let Some(children) = app.project_tree.get(path) {
                stack.push(children);
            }
        }
    }
    out.sort_by_key(|(path, is_dir, _)| (!*is_dir, path.clone()));
    out.truncate(MAX_DIR_ENTRIES);
    out
}

fn folder_view(ui: &mut egui::Ui, app: &Salas, folder: &Path, action: &mut HomeAction) {
    // Texto del buscador, guardado en la memoria temporal de egui
    let search_id = ui.make_persistent_id("project_search");
    let mut search: String = ui.data(|d| d.get_temp(search_id)).unwrap_or_default();

    let p = palette(ui);

    // Título + menú
    ui.add_space(spacing::SP_XS);
    // El botón se coloca primero y el título se trunca en lo que sobra.
    ui.allocate_ui_with_layout(
        egui::vec2(ui.available_width(), 22.0),
        egui::Layout::right_to_left(egui::Align::Center),
        |ui| {
            if icon_button(
                ui,
                "«",
                tr!("Hide project panel", "Ocultar panel de proyecto"),
            )
            .clicked()
            {
                *action = HomeAction::Command(Command::ToggleProjectPanel);
            }
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                let title = RichText::new(file_name(folder)).size(18.0).color(p.link);
                ui.add(egui::Label::new(title).truncate());
            });
        },
    );

    ui.horizontal(|ui| {
        if svg_action(ui, icons::refresh(), tr!("Refresh", "Actualizar")).clicked() {
            *action = HomeAction::RefreshProjectFiles;
        }
        let parent = folder.parent();
        let up = tr!("Parent folder", "Carpeta superior");
        let response = svg_button(
            ui,
            icons::arrow_up(),
            up,
            ACTION_BUTTON,
            parent.is_some(),
            false,
        );
        crate::ui::layout::tip(response.clone(), up);
        if response.clicked()
            && let Some(parent) = parent
        {
            *action = HomeAction::OpenRecentProject(parent.to_path_buf());
        }
        if svg_action(
            ui,
            icons::folder_open(),
            tr!("Change project folder", "Cambiar carpeta del proyecto"),
        )
        .clicked()
        {
            *action = HomeAction::Command(Command::OpenFolder);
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

    // Archivo "activo": el que coincide con el nombre de la pestaña abierta
    let active_path = match app.tabs.get(app.active) {
        Some(crate::ui::app::Tab::Sequence(d)) => d.storage.source.clone(),
        _ => None,
    };
    let needle = search.trim().to_lowercase();
    // Un clic selecciona; doble clic o Enter abren.
    let picked_id = ui.make_persistent_id("project_selected");
    let picked: Option<PathBuf> = ui.data(|d| d.get_temp(picked_id));
    let mut tree = TreeCtx {
        app,
        selected: picked.or(active_path),
        picked_id,
    };

    egui::ScrollArea::vertical().show(ui, |ui| {
        if app.project_files.is_empty() {
            help_text(ui, tr!("This folder is empty.", "Esta carpeta está vacía."));
        } else if needle.is_empty() {
            show_entries(ui, &mut tree, &app.project_files, 0, action);
        } else {
            let matches = filter_matches(app, folder, &needle);
            if matches.is_empty() {
                help_text(ui, tr!("No matching files.", "Ningún archivo coincide."));
            }
            for (path, is_dir, parent) in &matches {
                let name = file_name(path);
                let resp = tree_row(
                    ui,
                    &TreeRow {
                        depth: 0,
                        path,
                        is_dir: *is_dir,
                        expandable: None,
                        selected: tree.selected.as_ref() == Some(path),
                        name: &name,
                        meta: (!parent.is_empty()).then_some(parent.as_str()),
                    },
                );
                if resp.clicked() {
                    ui.data_mut(|d| d.insert_temp(picked_id, path.clone()));
                }
                if resp.double_clicked() {
                    *action = if *is_dir {
                        HomeAction::OpenRecentProject(path.clone())
                    } else {
                        HomeAction::OpenRecentFile(path.clone())
                    };
                }
            }
        }
    });

    ui.data_mut(|d| d.insert_temp(search_id, search));
}

const TWO_COLUMNS_FROM: f32 = 760.0;

/// Página de inicio: acciones para abrir y lo abierto recientemente.
pub fn content(ui: &mut egui::Ui, app: &Salas, action: &mut HomeAction) {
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

fn header(ui: &mut egui::Ui, app: &Salas) {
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
                    .alt_text(tr!("Salas logo", "Logotipo de Salas")),
            );
            ui.vertical(|ui| {
                ui.label(title("Salas".to_owned()));
                let version = env!("CARGO_PKG_VERSION");
                ui.label(
                    RichText::new(trf!("Version {version}", "Versión {version}")).color(muted),
                );
            });
        });
    }
}

fn open_actions(ui: &mut egui::Ui, app: &Salas, action: &mut HomeAction) {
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

fn recent(ui: &mut egui::Ui, app: &Salas, action: &mut HomeAction) {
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
                if crate::ui::layout::tip(
                    svg_button(ui, icons::close(), remove, SMALL_BUTTON, true, false),
                    remove,
                )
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
