use eframe::egui::{
    self, Align2, Color32, FontId, Pos2, Rect, Sense, scroll_area::ScrollBarVisibility, vec2,
};

use crate::analysis::gel::{
    Agarose, Band, Ladder, Lane, LaneKind, bands_of, build_lanes, last_base, make_lane,
    product_lane, range_of,
};
use crate::analysis::iupac::revcomp;
use crate::analysis::methylation::{self, Effect, Host};
use crate::analysis::restriction::{ENZYMES, Enzyme, Site};
use crate::model::{SeqKind, Sequence, Topology};
use crate::ui::doc_tabs::DocTab;
use crate::ui::seqview::{DocumentDerived, SeqViewState};
use crate::ui::settings::{self, EnzymeSet};
use crate::ui::theme::{palette, spacing};

// El gel imita una foto: sus colores no dependen del tema.
const GEL_BG: Color32 = Color32::from_rgb(20, 22, 26);
const GEL_WELL: Color32 = Color32::from_gray(8);
const GEL_LABEL: Color32 = Color32::from_gray(150);
const GEL_LANE_LABEL: Color32 = Color32::from_gray(210);
const GEL_SELECTION: Color32 = Color32::from_rgb(255, 200, 0);

/// Id temporal con el resultado de «Guardar PNG…», que consume la aplicación.
pub(crate) fn png_save_id() -> egui::Id {
    egui::Id::unique("gel_save_result")
}

type SaveMessage =
    fn(&std::path::Path, Option<Result<(), image::ImageError>>) -> Result<String, String>;

/// Pide el nombre del archivo y guarda `rect` (lo que hay en pantalla) como PNG; el resultado
/// llega a la aplicación por `png_save_id`.
pub(crate) fn save_png(ctx: &egui::Context, rect: Rect, default_name: &str, message: SaveMessage) {
    let Some(path) = rfd::FileDialog::new()
        .add_filter("PNG", &["png"])
        .set_file_name(default_name)
        .save_file()
    else {
        return;
    };
    let path = if path.extension().is_none() {
        path.with_extension("png")
    } else {
        path
    };
    screenshot_png(ctx, rect, path, message);
}

/// Guarda `rect` (lo que hay en pantalla) como PNG en `path`, sin pedir nombre.
pub(crate) fn screenshot_png(
    ctx: &egui::Context,
    rect: Rect,
    path: std::path::PathBuf,
    message: SaveMessage,
) {
    let ctx = ctx.clone();
    let pixels_per_point = ctx.pixels_per_point();
    let callback = egui::ScreenshotCallback::new({
        let ctx = ctx.clone();
        move |shot| {
            let screen = Rect::from_min_size(
                Pos2::ZERO,
                vec2(
                    shot.width() as f32 / pixels_per_point,
                    shot.height() as f32 / pixels_per_point,
                ),
            )
            .shrink(1.0);

            // shortcut: a figure wider than the window cannot be saved, render it
            // off-screen if users hit it.
            let written = screen.contains_rect(rect).then(|| {
                let image = shot.region(&rect, Some(pixels_per_point));

                image::save_buffer(
                    &path,
                    image.as_raw(),
                    image.width() as u32,
                    image.height() as u32,
                    image::ColorType::Rgba8,
                )
            });

            ctx.data_mut(|data| {
                data.insert_temp(png_save_id(), Some(message(&path, written)));
            });

            ctx.request_repaint();
        }
    });

    ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(callback));
}

/// `written` es `None` si el gel no se veía y no se intentó escribir.
fn gel_save_message<E: std::fmt::Display>(
    path: &std::path::Path,
    written: Option<Result<(), E>>,
) -> Result<String, String> {
    match written {
        Some(Ok(())) => Ok(trf!(
            "Gel saved to {}",
            "Gel guardado en {}",
            path.display()
        )),
        Some(Err(error)) => Err(trf!(
            "Could not save the gel: {error}",
            "No se pudo guardar el gel: {error}"
        )),
        None => Err(tr!(
            "The whole gel must be visible to save it. Scroll or enlarge the window and try again.",
            "El gel tiene que verse entero para guardarlo. Desplázate o amplía la ventana y vuelve a intentarlo."
        )
        .to_owned()),
    }
}

fn matches_query(enzyme: &Enzyme, query: &str) -> bool {
    query.is_empty()
        || enzyme.name.to_uppercase().contains(query)
        || enzyme.site.contains(query)
        || revcomp(&enzyme.site).contains(query)
}

fn analysis_available(sequence: &Sequence, derived: &DocumentDerived) -> bool {
    sequence.kind != SeqKind::Protein && !sequence.is_empty() && !derived.digest.counts.is_empty()
}

// ---------- Enzymes ----------

/// Conjuntos integrados: se calculan del catálogo y del digesto, sin datos.
const BUILTIN_SETS: [&str; 4] = [
    "builtin:single",
    "builtin:long",
    "builtin:blunt",
    "builtin:iis",
];

fn set_label(id: &str) -> &str {
    match id {
        "builtin:single" => tr!("Single cutters", "Cortadores únicos"),
        "builtin:long" => tr!("Recognition 6+ bp", "Reconocimiento de 6+ pb"),
        "builtin:blunt" => tr!("Blunt cutters", "Extremos romos"),
        "builtin:iis" => tr!("Type IIS", "Tipo IIS"),
        user => user,
    }
}

/// Un conjunto desconocido (por ejemplo, borrado) no filtra nada.
fn in_set(set: Option<&str>, user: &[EnzymeSet], index: usize, counts: &[usize]) -> bool {
    let enzyme = &ENZYMES[index];
    match set {
        None => true,
        Some("builtin:single") => counts.get(index) == Some(&1),
        Some("builtin:long") => enzyme.specific_len() >= 6,
        Some("builtin:blunt") => enzyme.top == enzyme.bottom,
        Some("builtin:iis") => enzyme.type_iis(),
        Some(name) => user
            .iter()
            .find(|set| set.name == name)
            .is_none_or(|set| set.enzymes.iter().any(|e| e == enzyme.name)),
    }
}

/// Devuelve `true` si cambió el huésped de metilación (hay que rehacer el análisis).
pub(crate) fn enzymes_page(
    ui: &mut egui::Ui,
    sequence: &mut Sequence,
    view: &mut SeqViewState,
    derived: &DocumentDerived,
) -> bool {
    if !analysis_available(sequence, derived) {
        ui.weak(tr!(
            "There is no restriction analysis for this sequence.",
            "No hay análisis de restricción para esta secuencia."
        ));
        return false;
    }

    let enzymes = &*ENZYMES;

    let mut host_changed = false;
    let mut user_sets = settings::current().enzyme_sets;
    let mut select_clicked = false;
    let mut delete_set = false;
    let mut save_name = None;
    let mut export_set = false;
    let mut import_set = false;
    let notice_id = ui.scope_id().with("enzyme_set_notice");

    ui.horizontal_wrapped(|ui| {
        ui.label(tr!("Host methylation", "Metilación del huésped"));
        egui::ComboBox::from_id_salt("methylation_host")
            .width(190.0)
            .selected_text(sequence.methylation.label())
            .show_ui(ui, |ui| {
                for host in Host::ALL {
                    host_changed |= ui
                        .selectable_value(&mut sequence.methylation, host, host.label())
                        .changed();
                }
            });

        let known: Option<String> = view
            .enzyme_set
            .as_deref()
            .filter(|id| BUILTIN_SETS.contains(id) || user_sets.iter().any(|set| set.name == *id))
            .map(str::to_owned);
        egui::ComboBox::from_id_salt("enzyme_set")
            .width(140.0)
            .selected_text(
                known
                    .as_deref()
                    .map_or(tr!("All enzymes", "Todas las enzimas"), set_label),
            )
            .show_ui(ui, |ui| {
                ui.selectable_value(
                    &mut view.enzyme_set,
                    None,
                    tr!("All enzymes", "Todas las enzimas"),
                );
                for id in BUILTIN_SETS {
                    ui.selectable_value(&mut view.enzyme_set, Some(id.to_owned()), set_label(id));
                }
                for set in &user_sets {
                    ui.selectable_value(&mut view.enzyme_set, Some(set.name.clone()), &set.name);
                }
            });
        select_clicked = ui
            .button(tr!("Select for digest", "Seleccionar para digestión"))
            .clicked();
        let name_id = ui.scope_id().with("enzyme_set_name");
        let mut name: String = ui
            .data_mut(|data| data.get_temp(name_id))
            .unwrap_or_default();
        ui.add(
            egui::TextEdit::singleline(&mut name)
                .hint_text(tr!("Set name…", "Nombre del conjunto…"))
                .desired_width(110.0),
        );
        ui.data_mut(|data| data.insert_temp(name_id, name.clone()));
        let name = name.trim();
        // shortcut: a full list (32) refuses new names silently, add a message when sets get managed elsewhere.
        let can_save = !name.is_empty()
            && !name.starts_with("builtin:")
            && !view.selected.is_empty()
            && (user_sets.len() < settings::MAX_ENZYME_SETS
                || user_sets.iter().any(|set| set.name == name));
        if ui
            .add_enabled(
                can_save,
                egui::Button::new(tr!(
                    "Save selection as set…",
                    "Guardar selección como conjunto…"
                )),
            )
            .clicked()
        {
            save_name = Some(name.to_owned());
        }
        let user_chosen = known
            .as_deref()
            .is_some_and(|id| !BUILTIN_SETS.contains(&id));
        delete_set = ui
            .add_enabled(
                user_chosen,
                egui::Button::new(tr!("Delete set", "Borrar conjunto")),
            )
            .clicked();
        export_set = ui
            .add_enabled(
                known.is_some(),
                egui::Button::new(tr!("Export set…", "Exportar conjunto…")),
            )
            .clicked();
        import_set = ui
            .button(tr!("Import set…", "Importar conjunto…"))
            .clicked();
    });
    if let Some(notice) = ui.data(|data| data.get_temp::<(bool, String)>(notice_id)) {
        let p = palette(ui);
        ui.label(egui::RichText::new(notice.1).small().color(if notice.0 {
            p.warning
        } else {
            p.fg_muted
        }));
    }
    ui.label(
        egui::RichText::new(trf!(
            "Blocked sites stay on the map, greyed. {} enzymes have data (Promega; Roberts et al. 2010, NAR 38:D234); enzymes not listed are not modelled.",
            "Los sitios bloqueados siguen en el mapa, en gris. {} enzimas tienen datos (Promega; Roberts et al. 2010, NAR 38:D234); los no listados no se modelan.",
            methylation::shipped_len()
        ))
        .small()
        .color(palette(ui).fg_muted),
    );

    let n = sequence.len();

    let mut pick = None;
    let mut toggled = None;

    ui.horizontal(|ui| {
        ui.add(
            egui::TextEdit::singleline(&mut view.enzyme_query)
                .hint_text(tr!("Search enzyme or site…", "Buscar enzima o sitio…"))
                .desired_width(220.0),
        );

        if !view.enzyme_query.is_empty()
            && crate::ui::layout::icon_button(
                ui,
                "×",
                tr!("Clear enzyme search", "Limpiar búsqueda de enzimas"),
            )
            .clicked()
        {
            view.enzyme_query.clear();
        }

        ui.checkbox(
            &mut view.show_all_enzymes,
            tr!("Include non-cutting enzymes", "Incluir enzimas sin corte"),
        );
    });

    let query = view.enzyme_query.trim().to_uppercase();

    let mut rows: Vec<usize> = (0..enzymes.len())
        .filter(|&index| {
            let count = derived.digest.counts.get(index).copied().unwrap_or(0);

            (view.show_all_enzymes || count > 0)
                && matches_query(&enzymes[index], &query)
                && in_set(
                    view.enzyme_set.as_deref(),
                    &user_sets,
                    index,
                    &derived.digest.counts,
                )
        })
        .collect();

    if select_clicked {
        view.selected = rows.clone();
    }
    if export_set && let Some(id) = view.enzyme_set.as_deref() {
        let set = EnzymeSet {
            name: set_label(id).to_owned(),
            enzymes: (0..enzymes.len())
                .filter(|&i| in_set(Some(id), &user_sets, i, &derived.digest.counts))
                .map(|i| enzymes[i].name.to_owned())
                .collect(),
        };
        let notice = export_set_file(&set);
        ui.data_mut(|data| data.insert_temp(notice_id, notice));
    }
    if import_set {
        let notice = match import_set_file(&mut user_sets) {
            Some((name, notice)) => {
                if name.is_some() {
                    store_sets(&user_sets);
                    view.enzyme_set = name;
                }
                notice
            }
            None => ui
                .data(|data| data.get_temp::<(bool, String)>(notice_id))
                .unwrap_or_default(),
        };
        ui.data_mut(|data| data.insert_temp(notice_id, notice));
    }
    if delete_set && let Some(name) = view.enzyme_set.take() {
        user_sets.retain(|set| set.name != name);
        store_sets(&user_sets);
    }
    if let Some(name) = save_name {
        let enzymes = view
            .selected
            .iter()
            .map(|&i| enzymes[i].name.to_owned())
            .collect();
        user_sets.retain(|set| set.name != name);
        user_sets.push(EnzymeSet {
            name: name.clone(),
            enzymes,
        });
        store_sets(&user_sets);
        view.enzyme_set = Some(name);
    }

    rows.sort_by_key(|&index| {
        (
            derived.digest.counts.get(index).copied().unwrap_or(0),
            enzymes[index].name,
        )
    });

    if rows.is_empty() {
        ui.weak(tr!("No enzyme matches.", "Ningún enzima coincide."));
    } else {
        ui.weak(trn!(
            rows.len(),
            "{} enzyme",
            "{} enzymes",
            "{} enzima",
            "{} enzimas",
            rows.len()
        ));

        egui::ScrollArea::vertical()
            .id_salt("enzyme_list_scroll")
            .auto_shrink([false, false])
            .scroll_bar_visibility(ScrollBarVisibility::AlwaysVisible)
            .show(ui, |ui| {
                // Una pasada por los sitios en lugar de filtrarlos en cada fila.
                let mut by_enzyme: Vec<Vec<&Site>> = vec![Vec::new(); enzymes.len()];
                for site in &derived.digest.sites {
                    if let Some(group) = by_enzyme.get_mut(site.enzyme) {
                        group.push(site);
                    }
                }

                egui::Grid::new("enz_grid").striped(true).show(ui, |ui| {
                    for title in [
                        tr!("Digest", "Digesto"),
                        tr!("Enzyme", "Enzima"),
                        tr!("Site", "Sitio"),
                        tr!("Ends", "Extremos"),
                        tr!("Cuts", "Cortes"),
                        tr!("Methylation", "Metilación"),
                        tr!("Positions", "Posiciones"),
                    ] {
                        ui.label(egui::RichText::new(title).family(crate::ui::fonts::bold()));
                    }

                    ui.end_row();

                    for index in rows {
                        let enzyme = &enzymes[index];

                        let sites = &by_enzyme[index];

                        let mut selected = view.selected.contains(&index);

                        if ui.checkbox(&mut selected, "").changed() {
                            toggled = Some(index);
                        }

                        if ui.link(enzyme.name).clicked()
                            && let Some(site) = sites.first()
                        {
                            pick = Some(site.span());
                        }

                        ui.monospace(&enzyme.site);
                        ui.label(enzyme.ends());
                        let host = sequence.methylation;
                        let blocks: Vec<_> = sites
                            .iter()
                            .map(|site| derived.digest.block(site, host))
                            .collect();
                        let blocked = blocks
                            .iter()
                            .filter(|b| matches!(b, Some((_, Effect::Blocked))))
                            .count();
                        if blocked == 0 {
                            ui.label(sites.len().to_string());
                        } else {
                            ui.label(trf!(
                                "{} ({} blocked)",
                                "{} ({} bloqueados)",
                                sites.len() - blocked,
                                blocked
                            ));
                        }

                        if !methylation::knows(enzyme.name) {
                            ui.weak(tr!("not modelled", "no modelado"));
                        } else if let Some((m, _)) =
                            blocks.iter().flatten().find(|(_, e)| *e == Effect::Blocked)
                        {
                            ui.label(trf!(
                                "{} blocked by {}",
                                "{} bloqueados por {}",
                                blocked,
                                m.label()
                            ));
                        } else if let Some(text) =
                            methylation::reason(blocks.iter().flatten().next().copied())
                        {
                            ui.label(text);
                        } else {
                            ui.label("—");
                        }

                        let positions = if sites.is_empty() {
                            "—".to_owned()
                        } else if sites.len() <= 6 {
                            sites
                                .iter()
                                .map(|site| {
                                    (if site.top_cut == 0 { n } else { site.top_cut }).to_string()
                                })
                                .collect::<Vec<_>>()
                                .join(", ")
                        } else {
                            "…".to_owned()
                        };

                        ui.label(positions);
                        ui.end_row();
                    }
                });
            });
    }

    if let Some(index) = toggled {
        if let Some(position) = view
            .selected
            .iter()
            .position(|&candidate| candidate == index)
        {
            view.selected.remove(position);
        } else {
            view.selected.push(index);
        }
    }

    if let Some(span) = pick {
        view.select_span(span, n);
        view.caret = None;
    }

    host_changed
}

/// Texto plano: un comentario con el nombre y una enzima por línea.
fn set_to_text(set: &EnzymeSet) -> String {
    let mut text = format!("# GenoTools enzyme set: {}\n", set.name);
    for name in &set.enzymes {
        text.push_str(name);
        text.push('\n');
    }
    text
}

/// Devuelve (conocidas con la grafía del catálogo, sin duplicar y en orden; desconocidas).
fn parse_set_text(text: &str) -> (Vec<String>, Vec<String>) {
    let (mut known, mut unknown) = (Vec::<String>::new(), Vec::<String>::new());
    let lines = text.lines().map(str::trim).filter(|l| !l.starts_with('#'));
    for token in lines.flat_map(|l| l.split(|c: char| c == ',' || c.is_whitespace())) {
        if token.is_empty() {
            continue;
        }
        let (list, name) = match ENZYMES.iter().find(|e| e.name.eq_ignore_ascii_case(token)) {
            Some(e) => (&mut known, e.name),
            None => (&mut unknown, token),
        };
        if !list.iter().any(|n| n == name) {
            list.push(name.to_owned());
        }
    }
    (known, unknown)
}

/// Escribe el conjunto en un archivo elegido; devuelve (es_aviso, mensaje).
fn export_set_file(set: &EnzymeSet) -> (bool, String) {
    let Some(path) = rfd::FileDialog::new()
        .add_filter("Text", &["txt"])
        .set_file_name(format!("{}.txt", set.name.replace(['/', '\\', ':'], "_")))
        .save_file()
    else {
        return Default::default();
    };
    match std::fs::write(&path, set_to_text(set)) {
        Ok(()) => (
            false,
            trf!("Set saved to {}", "Conjunto guardado en {}", path.display()),
        ),
        Err(e) => (
            true,
            trf!(
                "Could not write {}: {}",
                "No se pudo escribir {}: {}",
                path.display(),
                e
            ),
        ),
    }
}

/// `None` si se cancela el diálogo; si no, (nombre del conjunto creado, (es_aviso, mensaje)).
fn import_set_file(user_sets: &mut Vec<EnzymeSet>) -> Option<(Option<String>, (bool, String))> {
    let path = rfd::FileDialog::new()
        .add_filter("Text", &["txt"])
        .pick_file()?;
    let text = match std::fs::read_to_string(&path) {
        Ok(text) => text,
        Err(e) => {
            let msg = trf!(
                "Could not read {}: {}",
                "No se pudo leer {}: {}",
                path.display(),
                e
            );
            return Some((None, (true, msg)));
        }
    };
    let name = path
        .file_stem()
        .map_or_else(String::new, |s| s.to_string_lossy().trim().to_owned());
    let (enzymes, unknown) = parse_set_text(&text);
    Some(apply_import(user_sets, name, enzymes, unknown))
}

fn apply_import(
    user_sets: &mut Vec<EnzymeSet>,
    name: String,
    enzymes: Vec<String>,
    unknown: Vec<String>,
) -> (Option<String>, (bool, String)) {
    let full = user_sets.len() >= settings::MAX_ENZYME_SETS
        && !user_sets.iter().any(|set| set.name == name);
    if name.is_empty() || name.starts_with("builtin:") || full || enzymes.is_empty() {
        let msg = tr!(
            "Nothing imported: the file needs a usable name, at least one known enzyme and room for a new set.",
            "No se importó nada: el archivo necesita un nombre válido, alguna enzima conocida y hueco para un conjunto nuevo."
        );
        return (None, (true, msg.to_owned()));
    }
    let count = enzymes.len();
    user_sets.retain(|set| set.name != name);
    user_sets.push(EnzymeSet {
        name: name.clone(),
        enzymes,
    });
    let msg = if unknown.is_empty() {
        trf!(
            "Imported {} enzymes into \"{}\".",
            "Importadas {} enzimas en «{}».",
            count,
            name
        )
    } else {
        trf!(
            "Imported {} enzymes into \"{}\"; unknown names skipped: {}.",
            "Importadas {} enzimas en «{}»; nombres desconocidos omitidos: {}.",
            count,
            name,
            unknown.join(", ")
        )
    };
    (Some(name), (!unknown.is_empty(), msg))
}

fn store_sets(sets: &[EnzymeSet]) {
    let mut current = settings::current();
    current.enzyme_sets = sets.to_vec();
    let current = current.sanitized();
    settings::set_current(current.clone());
    if let Err(error) = settings::save(&current) {
        eprintln!("{error}");
    }
}

// ---------- Digest ----------

pub(crate) fn digest_page(
    ui: &mut egui::Ui,
    sequence: &Sequence,
    view: &mut SeqViewState,
    derived: &mut DocumentDerived,
) {
    derived.pcr_state.retain_for_template(sequence);

    let has_pcr_lanes = !derived.pcr_state.lanes().is_empty();

    if !analysis_available(sequence, derived) && !has_pcr_lanes {
        ui.weak(tr!(
            "There is no restriction analysis for this sequence.",
            "No hay análisis de restricción para esta secuencia."
        ));
        return;
    }

    if view.selected.is_empty() && !has_pcr_lanes {
        ui.weak(tr!(
            "No enzymes chosen for the digest yet.",
            "Aún no hay enzimas elegidos para la digestión."
        ));

        let choose = trf!(
            "Choose them in the {} tab",
            "Elegirlos en la pestaña {}",
            DocTab::Enzymes.label()
        );
        if ui.link(choose).clicked() {
            view.tab = DocTab::Enzymes;
        }

        return;
    }

    let enzymes = &*ENZYMES;

    let n = sequence.len();

    let mut remove = None;
    let mut remove_pcr = None;
    let mut clear = false;
    let mut pick = None;

    ui.horizontal_wrapped(|ui| {
        for &index in &view.selected {
            if let Some(enzyme) = enzymes.get(index)
                && ui.small_button(format!("{} ×", enzyme.name)).clicked()
            {
                remove = Some(index);
            }
        }

        if ui.small_button(tr!("Clear", "Limpiar")).clicked() {
            clear = true;
        }
    });

    if !derived.pcr_state.lanes().is_empty() {
        ui.horizontal_wrapped(|ui| {
            ui.label("PCR:");

            for (index, lane) in derived.pcr_state.lanes().iter().enumerate() {
                if ui.small_button(format!("{} ×", lane.label)).clicked() {
                    remove_pcr = Some(index);
                }
            }
        });
    }

    ui.horizontal_wrapped(|ui| {
        ui.label(tr!("Ladder:", "Marcador:"));

        egui::ComboBox::from_id_salt("ladder_combo")
            .selected_text(view.ladder.label())
            .show_ui(ui, |ui| {
                for ladder in Ladder::ALL {
                    ui.selectable_value(&mut view.ladder, ladder, ladder.label());
                }
            });

        ui.label(tr!("Agarose:", "Agarosa:"));

        egui::ComboBox::from_id_salt("agarose_combo")
            .selected_text(view.agarose.label())
            .show_ui(ui, |ui| {
                for agarose in Agarose::ALL {
                    ui.selectable_value(&mut view.agarose, agarose, agarose.label());
                }
            });

        ui.checkbox(&mut view.show_uncut, tr!("Uncut", "Sin digerir"));

        if ui.button(tr!("Save PNG…", "Guardar PNG…")).clicked() {
            // `Some(None)`: el gel está dibujado pero no se ve entero.
            let rect: Option<Option<Rect>> =
                ui.data(|data| data.get_temp(egui::Id::NULL.with("gel_rect")));

            if rect == Some(None) {
                let message = gel_save_message::<std::io::Error>(std::path::Path::new(""), None);
                ui.data_mut(|data| data.insert_temp(png_save_id(), Some(message)));
                ui.ctx().request_repaint();
            }

            if let Some(Some(rect)) = rect {
                save_png(ui.ctx(), rect, "gel.png", gel_save_message);
            }
        }
    });

    let all_blocked = {
        let chosen = |s: &&Site| view.selected.contains(&s.enzyme);
        derived.digest.sites.iter().filter(chosen).count() > 0
            && derived
                .digest
                .cuts(sequence.methylation)
                .filter(chosen)
                .count()
                == 0
    };
    if all_blocked {
        ui.colored_label(
            ui.visuals().warn_fg_color,
            tr!(
                "Every site of the chosen enzymes is blocked by the host methylation, so nothing is cut.",
                "Todos los sitios de los enzimas elegidos están bloqueados por la metilación del huésped, así que no se corta nada."
            ),
        );
        if !has_pcr_lanes {
            return;
        }
    }

    let lanes = gel_lanes(sequence, view, derived);

    let ladder = view.ladder;

    let agarose = view.agarose;

    ui.add_space(spacing::SP_XS);

    ui.label(tr!(
        "Fragment sizes (bp), largest first · click to select",
        "Tamaños de fragmentos (pb), de mayor a menor · clic para seleccionar"
    ));

    egui::ScrollArea::vertical()
        .id_salt("digest_page_scroll")
        .auto_shrink([false, false])
        .scroll_bar_visibility(ScrollBarVisibility::AlwaysVisible)
        .show(ui, |ui| {
            egui::ScrollArea::horizontal()
                .id_salt("digest_h_scroll")
                .scroll_bar_visibility(ScrollBarVisibility::AlwaysVisible)
                .show(ui, |ui| {
                    ui.horizontal_top(|ui| {
                        let rows = lanes.iter().map(|lane| lane.frags.len()).max().unwrap_or(0);

                        egui::Grid::new("frag_grid").striped(true).show(ui, |ui| {
                            ui.label(egui::RichText::new("#").family(crate::ui::fonts::bold()));

                            for lane in &lanes {
                                ui.label(
                                    egui::RichText::new(&lane.label)
                                        .family(crate::ui::fonts::bold()),
                                );
                            }

                            ui.end_row();
                            ui.label("");

                            for lane in &lanes {
                                let note = match lane.kind {
                                    _ if lane.intact_circle => tr!(
                                        "uncut circle: not drawn",
                                        "círculo intacto: no se dibuja"
                                    )
                                    .to_owned(),
                                    LaneKind::Uncut => tr!("uncut", "sin digerir").to_owned(),
                                    LaneKind::Pcr => "PCR".to_owned(),
                                    LaneKind::Digest => {
                                        trn!(
                                            lane.cuts,
                                            "{} cut",
                                            "{} cuts",
                                            "{} corte",
                                            "{} cortes",
                                            lane.cuts
                                        )
                                    }
                                };

                                ui.weak(note);
                            }

                            ui.end_row();

                            for row in 0..rows {
                                ui.weak((row + 1).to_string());

                                for lane in &lanes {
                                    match lane.frags.get(row) {
                                        Some(fragment) => {
                                            let response = ui
                                                .link(fragment.len.to_string())
                                                .on_hover_text(format!(
                                                    "{}..{}",
                                                    fragment.start + 1,
                                                    last_base(fragment, n,),
                                                ));

                                            if response.clicked() {
                                                pick = Some(range_of(fragment, n));
                                            }
                                        }

                                        None => {
                                            ui.label("");
                                        }
                                    }
                                }

                                ui.end_row();
                            }
                        });

                        ui.add_space(spacing::SP_LG);

                        let (picked, gel_rect) = gel(ui, &lanes, ladder, agarose, n, f32::INFINITY);

                        let visible = ui.clip_rect().contains_rect(gel_rect).then_some(gel_rect);

                        ui.data_mut(|data| {
                            data.insert_temp(egui::Id::NULL.with("gel_rect"), visible);
                        });

                        if picked.is_some() {
                            pick = picked;
                        }
                    });
                });
        });

    if let Some(index) = remove_pcr {
        derived.pcr_state.remove_lane(index);
    }

    if clear {
        view.selected.clear();
    } else if let Some(index) = remove {
        view.selected.retain(|&candidate| candidate != index);
    }

    if let Some((start, end)) = pick {
        view.select(start, end);
        view.caret = None;
    }
}

// ---------- Gel ----------

pub(crate) fn gel_lanes(
    sequence: &Sequence,
    view: &SeqViewState,
    derived: &DocumentDerived,
) -> Vec<Lane> {
    let selected: Vec<usize> = view
        .selected
        .iter()
        .copied()
        .filter(|&index| index < ENZYMES.len())
        .collect();

    let n = sequence.len();
    let circular = sequence.topology == Topology::Circular;

    let sites: Vec<Site> = derived.digest.cuts(sequence.methylation).cloned().collect();
    let mut lanes = build_lanes(sequence, &selected, &sites);

    if view.show_uncut {
        let mut lane = make_lane(
            tr!("Uncut", "Sin digerir").to_owned(),
            n,
            circular,
            Vec::new(),
        );
        lane.kind = LaneKind::Uncut;
        lanes.insert(0, lane);
    }

    for lane in derived.pcr_state.lanes() {
        if let Some(gel_lane) = product_lane(
            lane.label.clone(),
            n,
            lane.template_start,
            lane.span_len,
            lane.product_len,
        ) {
            lanes.push(gel_lane);
        }
    }

    lanes
}

pub(crate) fn gel(
    ui: &mut egui::Ui,
    lanes: &[Lane],
    ladder: Ladder,
    agarose: Agarose,
    n: usize,
    max_width: f32,
) -> (Option<(usize, usize)>, Rect) {
    let lane_width = 44.0;
    let gap = 10.0;
    let left = 44.0;

    let width = left + (lanes.len() + 1) as f32 * (lane_width + gap) + 70.0;

    let (rect, response) =
        ui.allocate_exact_size(vec2(width.min(max_width), 340.0), Sense::click());

    // Accessibility: clickable gel for band selection
    response.widget_info(|| {
        egui::WidgetInfo::labeled(
            egui::Role::ListItem,
            true,
            tr!("Electrophoresis gel", "Gel de electroforesis"),
        )
    });

    let painter = ui.painter_at(rect);

    painter.rect_filled(rect, egui::CornerRadius::same(4), GEL_BG);

    let top = rect.top() + 24.0;

    let height = rect.height() - 48.0;

    let y_of = |size: usize| top + agarose.pos(size) * height;

    let lane_x = |index: usize| rect.left() + left + index as f32 * (lane_width + gap);

    let samples: Vec<Vec<Band>> = lanes
        .iter()
        .map(|lane| {
            if lane.intact_circle {
                Vec::new()
            } else {
                bands_of(lane, n)
            }
        })
        .collect();

    let mut hot = None;

    if let Some(position) = response.hover_pos() {
        for (index, bands) in samples.iter().enumerate() {
            let x = lane_x(index + 1);

            if position.x >= x && position.x <= x + lane_width {
                hot = bands
                    .iter()
                    .enumerate()
                    .map(|(band_index, band)| (band_index, (y_of(band.size) - position.y).abs()))
                    .filter(|&(_, distance)| distance <= 5.0)
                    .min_by(|a, b| a.1.total_cmp(&b.1))
                    .map(|(band_index, _)| (index, band_index));
            }
        }
    }

    let small = FontId::monospace(9.0);

    let label_font = FontId::monospace(10.0);

    for index in 0..=lanes.len() {
        let well = Rect::from_min_size(
            Pos2::new(lane_x(index), rect.top() + 8.0),
            vec2(lane_width, 6.0),
        );

        painter.rect_filled(well, egui::CornerRadius::same(1), GEL_WELL);
    }

    let mut last_y = f32::MIN;

    for &size in ladder.bands() {
        let y = y_of(size);

        let alpha = (80.0 + 150.0 * ladder.intensity(size)) as u8;

        painter.rect_filled(
            Rect::from_min_size(Pos2::new(lane_x(0), y - 1.0), vec2(lane_width, 2.5)),
            egui::CornerRadius::ZERO,
            Color32::from_white_alpha(alpha),
        );

        if y - last_y >= 10.5 {
            painter.text(
                Pos2::new(lane_x(0) - 4.0, y),
                Align2::RIGHT_CENTER,
                size.to_string(),
                label_font.clone(),
                GEL_LABEL,
            );

            last_y = y;
        }
    }

    painter.text(
        Pos2::new(lane_x(0) + lane_width / 2.0, rect.bottom() - 10.0),
        Align2::CENTER_CENTER,
        tr!("Ladder", "Marcador"),
        small.clone(),
        GEL_LABEL,
    );

    for (index, lane) in lanes.iter().enumerate() {
        let x = lane_x(index + 1);

        if lane.intact_circle {
            painter.text(
                Pos2::new(x + lane_width / 2.0, rect.center().y),
                Align2::CENTER_CENTER,
                tr!("circular", "circular"),
                small.clone(),
                GEL_LABEL,
            );
        }

        for (band_index, band) in samples[index].iter().enumerate() {
            let y = y_of(band.size);

            let alpha = (70.0 + 185.0 * band.mass.sqrt()).min(255.0) as u8;

            let band_rect = Rect::from_min_size(
                Pos2::new(x, y - 1.0),
                vec2(lane_width, 2.5 + (band.count - 1) as f32 * 1.5),
            );

            painter.rect_filled(
                band_rect,
                egui::CornerRadius::ZERO,
                Color32::from_white_alpha(alpha),
            );

            if hot == Some((index, band_index)) {
                painter.rect_stroke(
                    band_rect.expand(2.0),
                    egui::CornerRadius::same(2),
                    egui::Stroke::new(1.0, GEL_SELECTION),
                    egui::StrokeKind::Outside,
                );
            }
        }

        painter.text(
            Pos2::new(x + lane_width / 2.0, rect.bottom() - 10.0),
            Align2::CENTER_CENTER,
            &lane.label,
            small.clone(),
            GEL_LANE_LABEL,
        );

        if index + 1 == lanes.len() {
            let mut last_y = f32::MIN;

            for band in &samples[index] {
                let y = y_of(band.size);

                if y - last_y >= 11.0 {
                    let text = if band.count > 1 {
                        format!("{} ×{}", band.size, band.count,)
                    } else {
                        band.size.to_string()
                    };

                    painter.text(
                        Pos2::new(x + lane_width + 4.0, y),
                        Align2::LEFT_CENTER,
                        text,
                        label_font.clone(),
                        GEL_LANE_LABEL,
                    );

                    last_y = y;
                }
            }
        }
    }

    let mut picked = None;

    if let Some((index, band_index)) = hot {
        let band = &samples[index][band_index];

        let count = if band.count > 1 {
            format!(" ×{}", band.count)
        } else {
            String::new()
        };

        response.clone().on_hover_text(trf!(
            "{} bp{}\n{}..{}",
            "{} pb{}\n{}..{}",
            band.size,
            count,
            band.range.0 + 1,
            band.range.1 + 1,
        ));

        if response.clicked() {
            picked = Some(band.range);
        }
    }

    (picked, rect)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::provenance::fingerprint;
    use crate::model::{DocumentData, SeqKind, Sequence};
    use crate::ui::pcr_page::PcrLane;
    use crate::ui::seqview::Document;

    #[test]
    fn gel_save_messages_follow_the_language() {
        let path = std::path::Path::new("/tmp/g.png");

        assert_eq!(
            gel_save_message::<&str>(path, Some(Ok(()))),
            Ok("Gel saved to /tmp/g.png".to_owned()),
        );
        assert_eq!(
            gel_save_message::<&str>(path, None),
            Err(
                "The whole gel must be visible to save it. Scroll or enlarge the window and try again."
                    .to_owned()
            ),
        );
        assert_eq!(
            gel_save_message(path, Some(Err("disco lleno"))),
            Err("Could not save the gel: disco lleno".to_owned()),
        );

        crate::i18n::set_lang(crate::i18n::Lang::Es);
        assert_eq!(
            gel_save_message::<&str>(path, Some(Ok(()))),
            Ok("Gel guardado en /tmp/g.png".to_owned()),
        );
        assert_eq!(
            gel_save_message::<&str>(path, None),
            Err("El gel tiene que verse entero para guardarlo. Desplázate o amplía la ventana y vuelve a intentarlo.".to_owned()),
        );
        crate::i18n::set_lang(crate::i18n::Lang::En);
    }

    fn pcr_only_document(topology: Topology) -> Document {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.name = "Template".to_owned();
        sequence.residues = "AAAACCCCGGGG".to_owned();
        sequence.topology = topology;

        let mut document = Document::from_data(DocumentData::new(sequence));

        document.view.selected.clear();

        let template_fingerprint = fingerprint(&document.data.sequence.residues);
        let template_topology = document.data.sequence.topology;
        let template_kind = document.data.sequence.kind;

        document.derived.pcr_state.add_lane(PcrLane {
            label: "PCR 5".to_owned(),
            template_start: 4,
            span_len: 8,
            product_len: 8,
            template_fingerprint,
            template_topology,
            template_kind,
        });

        document
    }

    fn render(document: &mut Document) -> egui::FullOutput {
        let context = egui::Context::default();
        crate::ui::fonts::setup(&context);

        let mut output = context.run_ui(egui::RawInput::default(), |context| {
            egui::CentralPanel::default().show(context, |ui| {
                digest_page(
                    ui,
                    &document.data.sequence,
                    &mut document.view,
                    &mut document.derived,
                );
            });
        });

        output.textures_delta.clear();

        output
    }

    fn visible_text(output: &egui::FullOutput) -> String {
        fn collect(shape: &egui::epaint::Shape, parts: &mut Vec<String>) {
            match shape {
                egui::epaint::Shape::Text(text) => {
                    parts.push(text.galley.job.text.clone());
                }

                egui::epaint::Shape::Vec(shapes) => {
                    for shape in shapes {
                        collect(shape, parts);
                    }
                }

                _ => {}
            }
        }

        let mut parts = Vec::new();

        for clipped in &output.shapes {
            collect(&clipped.shape, &mut parts);
        }

        parts.join("\n")
    }

    #[test]
    fn pcr_only_lanes_render_without_enzymes_selected() {
        let mut document = pcr_only_document(Topology::Linear);

        assert!(document.view.selected.is_empty());

        let output = render(&mut document);
        let text = visible_text(&output);

        assert!(
            text.contains("PCR 5"),
            "the PCR lane was not rendered; text: {text:?}",
        );

        assert!(
            text.contains("Fragment sizes"),
            "the digest table and gel did not render; text: {text:?}",
        );

        assert!(
            !text.contains("No enzymes chosen"),
            "the page stopped at the enzyme prompt; text: {text:?}",
        );
    }

    #[test]
    fn an_uncut_circle_is_labelled_instead_of_drawn_as_a_band() {
        let mut document = pcr_only_document(Topology::Circular);
        document.view.show_uncut = true;

        let text = visible_text(&render(&mut document));

        assert!(text.contains("circular"), "text: {text:?}");
        assert!(text.contains("uncut circle: not drawn"), "text: {text:?}");
    }

    #[test]
    fn only_a_wholly_visible_gel_can_be_saved() {
        for (width, height, whole) in [(1000.0, 700.0, true), (600.0, 300.0, false)] {
            let mut document = pcr_only_document(Topology::Linear);
            let context = egui::Context::default();
            let input = egui::RawInput {
                screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(width, height))),
                ..Default::default()
            };

            for _ in 0..3 {
                let mut output = context.run_ui(input.clone(), |ui| {
                    egui::CentralPanel::default().show(ui, |ui| {
                        digest_page(
                            ui,
                            &document.data.sequence,
                            &mut document.view,
                            &mut document.derived,
                        );
                    });
                });
                output.textures_delta.clear();
            }

            let stored: Option<Option<Rect>> =
                context.data(|data| data.get_temp(egui::Id::NULL.with("gel_rect")));
            assert_eq!(stored.map(|rect| rect.is_some()), Some(whole));
        }
    }

    #[test]
    fn all_sites_blocked_reports_instead_of_fragments() {
        use crate::analysis::methylation::{Host, Table, set_test_table};
        set_test_table(
            Table::from_json(r#"{"entries":[{"enzyme":"ClaI","dam":"blocked","source":"test"}]}"#)
                .unwrap(),
        );
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "AAGATCGATAAAAAAA".to_owned();
        sequence.methylation = Host::EcoliDamDcm;
        let mut document = Document::from_data(DocumentData::new(sequence));
        document.derived.digest =
            crate::analysis::restriction::Digest::analyse(&document.data.sequence);
        document.view.selected = vec![ENZYMES.iter().position(|e| e.name == "ClaI").unwrap()];
        let text = visible_text(&render(&mut document));
        assert!(text.contains("blocked by the host methylation"), "{text:?}");
        assert!(!text.contains("Fragment sizes"), "{text:?}");
        document.data.sequence.methylation = Host::None;
        let text = visible_text(&render(&mut document));
        assert!(text.contains("Fragment sizes"), "{text:?}");
    }

    fn enzymes_text(host: crate::analysis::methylation::Host, enzyme: &str) -> String {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "AAGATCGATAAAAAAA".to_owned();
        sequence.methylation = host;
        let mut document = Document::from_data(DocumentData::new(sequence));
        document.derived.digest =
            crate::analysis::restriction::Digest::analyse(&document.data.sequence);
        document.view.enzyme_query = enzyme.to_owned();
        let context = egui::Context::default();
        crate::ui::fonts::setup(&context);
        let mut output = context.run_ui(egui::RawInput::default(), |context| {
            egui::CentralPanel::default().show(context, |ui| {
                enzymes_page(
                    ui,
                    &mut document.data.sequence,
                    &mut document.view,
                    &document.derived,
                );
            });
        });
        output.textures_delta.clear();
        visible_text(&output)
    }

    #[test]
    fn enzymes_page_marks_a_blocked_site_with_its_methylase() {
        use crate::analysis::methylation::{Host, Table, set_test_table};
        set_test_table(
            Table::from_json(r#"{"entries":[{"enzyme":"ClaI","dam":"blocked","source":"test"}]}"#)
                .unwrap(),
        );
        let text = enzymes_text(Host::EcoliDamDcm, "ClaI");
        assert!(text.contains("1 blocked by Dam"), "{text:?}");
        assert!(text.contains("0 (1 blocked)"), "{text:?}");
        let text = enzymes_text(Host::None, "ClaI");
        assert!(!text.contains("blocked"), "{text:?}");
    }

    #[test]
    fn methylation_strings_are_translated() {
        use crate::analysis::methylation::{Host, Table, set_test_table};
        set_test_table(
            Table::from_json(r#"{"entries":[{"enzyme":"ClaI","dam":"blocked","source":"test"}]}"#)
                .unwrap(),
        );
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        let text = enzymes_text(Host::EcoliDamDcm, "ClaI");
        crate::i18n::set_lang(crate::i18n::Lang::En);
        assert!(text.contains("bloqueado"), "{text:?}");
        assert!(!text.contains("blocked by"), "{text:?}");
    }

    #[test]
    fn enzymes_page_says_not_modelled_for_an_enzyme_without_data() {
        use crate::analysis::methylation::{Host, Table, set_test_table};
        set_test_table(Table::from_json(r#"{"entries":[]}"#).unwrap());
        let text = enzymes_text(Host::EcoliDamDcm, "ClaI");
        assert!(text.contains("not modelled"), "{text:?}");
    }

    #[test]
    fn host_selector_changes_the_document_and_requests_analysis() {
        use egui_kittest::Harness;
        use egui_kittest::kittest::Queryable;
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "AAGATCGATAAAAAAA".to_owned();
        let derived = DocumentDerived::new(&sequence);
        let view = SeqViewState::new(&sequence);
        let mut harness = Harness::builder()
            .with_size(egui::vec2(700.0, 500.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, (sequence, view, derived, requested): &mut (_, _, _, bool)| {
                    *requested |= enzymes_page(ui, sequence, view, derived);
                },
                (sequence, view, derived, false),
            );
        harness.run();
        assert_eq!(harness.state().0.methylation, Host::None);
        harness.get_by_value(Host::None.label()).click();
        harness.run();
        harness.get_by_label(Host::EcoliDamDcm.label()).click();
        harness.run();
        assert_eq!(harness.state().0.methylation, Host::EcoliDamDcm);
        assert!(harness.state().3);
    }

    fn set_page_harness(
        sequence: Sequence,
        view: SeqViewState,
    ) -> egui_kittest::Harness<'static, (Sequence, SeqViewState, DocumentDerived)> {
        let mut derived = DocumentDerived::new(&sequence);
        derived.digest = crate::analysis::restriction::Digest::analyse(&sequence);
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(1100.0, 500.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, (sequence, view, derived): &mut (_, _, _)| {
                    enzymes_page(ui, sequence, view, derived);
                },
                (sequence, view, derived),
            );
        harness.run();
        harness
    }

    #[test]
    fn builtin_single_cutter_set_filters_the_table() {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        // ClaI corta una vez; GATC (DpnII, MboI...) corta dos.
        sequence.residues = "AAATCGATAAGATCAAGATCAAAA".to_owned();
        let mut view = SeqViewState::new(&sequence);
        let mut derived = DocumentDerived::new(&sequence);
        derived.digest = crate::analysis::restriction::Digest::analyse(&sequence);
        let counts = &derived.digest.counts;
        let index = |name: &str| ENZYMES.iter().position(|e| e.name == name).unwrap();
        assert_eq!(counts[index("ClaI")], 1);
        assert!(counts[index("MboI")] >= 2);
        assert!(in_set(Some("builtin:single"), &[], index("ClaI"), counts));
        assert!(!in_set(Some("builtin:single"), &[], index("MboI"), counts));

        view.enzyme_set = Some("builtin:single".to_owned());
        let harness = set_page_harness(sequence, view);
        let text = visible_text_of(&harness);
        assert!(text.contains("ClaI") && !text.contains("MboI"), "{text:?}");
    }

    fn visible_text_of(
        harness: &egui_kittest::Harness<'static, (Sequence, SeqViewState, DocumentDerived)>,
    ) -> String {
        use egui_kittest::kittest::NodeT;
        harness
            .root()
            .children_recursive()
            .filter_map(|node| {
                node.accesskit_node()
                    .value()
                    .or(node.accesskit_node().label())
            })
            .collect::<Vec<_>>()
            .join("|")
    }

    #[test]
    fn user_set_selects_its_enzymes_for_the_digest() {
        use egui_kittest::kittest::Queryable;
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "AAATCGATAAGATCAAGATCAAAA".to_owned();
        let mut current = settings::current();
        current.enzyme_sets = vec![EnzymeSet {
            name: "mine".to_owned(),
            enzymes: vec!["ClaI".to_owned()],
        }];
        settings::set_current(current);
        let mut view = SeqViewState::new(&sequence);
        view.enzyme_set = Some("mine".to_owned());
        let mut harness = set_page_harness(sequence, view);
        harness.get_by_label("Select for digest").click();
        harness.run();
        let clai = ENZYMES.iter().position(|e| e.name == "ClaI").unwrap();
        assert_eq!(harness.state().1.selected, vec![clai]);
    }

    #[test]
    fn set_text_round_trips() {
        let set = EnzymeSet {
            name: "mine".to_owned(),
            enzymes: vec!["EcoRI".to_owned(), "BamHI".to_owned()],
        };
        let text = set_to_text(&set);
        assert!(text.starts_with("# GenoTools enzyme set: mine\n"));
        assert_eq!(parse_set_text(&text), (set.enzymes, vec![]));
    }

    #[test]
    fn set_import_reports_unknown_names_and_keeps_the_rest() {
        let (known, unknown) = parse_set_text("ecori, Nope\nBAMHI EcoRI\nzzz");
        assert_eq!(known, vec!["EcoRI", "BamHI"]);
        assert_eq!(unknown, vec!["Nope", "zzz"]);
        let mut sets = Vec::new();
        let (name, (warn, msg)) = apply_import(&mut sets, "imp".to_owned(), known, unknown);
        assert_eq!(name.as_deref(), Some("imp"));
        assert!(warn && msg.contains("Nope, zzz"));
        assert_eq!(sets[0].enzymes, vec!["EcoRI", "BamHI"]);
    }

    #[test]
    fn set_import_ignores_comments_and_blank_lines() {
        let (known, unknown) = parse_set_text("# c\n\n  EcoRI  \n   # x\n\nHindIII\n");
        assert_eq!(known, vec!["EcoRI", "HindIII"]);
        assert!(unknown.is_empty());
    }
}
