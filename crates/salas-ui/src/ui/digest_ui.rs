use eframe::egui::{
    self, Align2, Color32, FontId, Pos2, Rect, Sense, scroll_area::ScrollBarVisibility, vec2,
};

use crate::analysis::digest::Fragment;
use crate::analysis::gel::{
    Agarose, Band, GelSource, Ladder, Lane, LaneKind, bands_of, build_lanes, last_base, make_lane,
    product_lane, range_of,
};
use crate::analysis::iupac::revcomp;
use crate::analysis::methylation::{self, Effect, Host};
use crate::analysis::restriction::{self, ENZYMES, Enzyme, Site};
use crate::model::{SeqKind, Sequence, Topology};
use crate::ui::doc_tabs::DocTab;
use crate::ui::png_export::{gel_save_message, png_save_id, save_png};
use crate::ui::seqview::{DocumentDerived, SeqViewState};
use crate::ui::settings::{self, EnzymeSet};
use crate::ui::theme::{palette, spacing};

// El gel imita una foto: sus colores no dependen del tema.
const GEL_BG: Color32 = Color32::from_rgb(20, 22, 26);
const GEL_WELL: Color32 = Color32::from_gray(8);
const GEL_LABEL: Color32 = Color32::from_gray(150);
const GEL_LANE_LABEL: Color32 = Color32::from_gray(210);
const GEL_SELECTION: Color32 = Color32::from_rgb(255, 200, 0);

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
/// Los ids se guardan en los ajustes: no se cambian.
#[derive(Clone, Copy)]
enum Builtin {
    Single,
    Long,
    Blunt,
    Iis,
}

impl Builtin {
    const ALL: [Builtin; 4] = [Builtin::Single, Builtin::Long, Builtin::Blunt, Builtin::Iis];

    fn id(self) -> &'static str {
        match self {
            Builtin::Single => "builtin:single",
            Builtin::Long => "builtin:long",
            Builtin::Blunt => "builtin:blunt",
            Builtin::Iis => "builtin:iis",
        }
    }

    fn parse(id: &str) -> Option<Builtin> {
        Builtin::ALL.into_iter().find(|set| set.id() == id)
    }

    fn label(self) -> &'static str {
        match self {
            Builtin::Single => tr!("Single cutters", "Cortadores únicos"),
            Builtin::Long => tr!("Recognition 6+ bp", "Reconocimiento de 6+ pb"),
            Builtin::Blunt => tr!("Blunt cutters", "Extremos romos"),
            Builtin::Iis => tr!("Type IIS", "Tipo IIS"),
        }
    }

    fn contains(
        self,
        enzyme: &crate::analysis::restriction::Enzyme,
        count: Option<&usize>,
    ) -> bool {
        match self {
            Builtin::Single => count == Some(&1),
            Builtin::Long => enzyme.specific_len() >= 6,
            Builtin::Blunt => enzyme.top == enzyme.bottom,
            Builtin::Iis => enzyme.type_iis(),
        }
    }
}

const SUPPLIER_PREFIX: &str = "supplier:";

pub(crate) fn set_label(id: &str) -> &str {
    match Builtin::parse(id) {
        Some(set) => set.label(),
        None => id.strip_prefix(SUPPLIER_PREFIX).unwrap_or(id),
    }
}

/// Proveedores únicos y ordenados de los metadatos del usuario.
pub(crate) fn supplier_sets() -> Vec<String> {
    let mut all: Vec<String> = settings::current()
        .enzyme_meta
        .into_iter()
        .flat_map(|m| m.suppliers)
        .collect();
    all.sort();
    all.dedup();
    all
}

/// Un conjunto desconocido (por ejemplo, borrado) no filtra nada.
fn in_set(set: Option<&str>, user: &[EnzymeSet], index: usize, counts: &[usize]) -> bool {
    let enzyme = &ENZYMES[index];
    match set {
        None => true,
        Some(name) => match Builtin::parse(name) {
            Some(builtin) => builtin.contains(enzyme, counts.get(index)),
            None if name.starts_with(SUPPLIER_PREFIX) => settings::enzyme_meta(enzyme.name)
                .is_some_and(|m| {
                    m.suppliers
                        .iter()
                        .any(|s| s == &name[SUPPLIER_PREFIX.len()..])
                }),
            None => user
                .iter()
                .find(|set| set.name == name)
                .is_none_or(|set| set.enzymes.iter().any(|e| e == enzyme.name)),
        },
    }
}

/// (enzimas del conjunto que cortan, enzimas del conjunto).
pub(crate) fn set_counts(
    set: Option<&str>,
    user: &[EnzymeSet],
    counts: &[usize],
) -> (usize, usize) {
    (0..ENZYMES.len())
        .filter(|&i| in_set(set, user, i, counts))
        .fold((0, 0), |(cut, total), i| {
            (
                cut + usize::from(counts.get(i).is_some_and(|&c| c > 0)),
                total + 1,
            )
        })
}

const POSITIONS_SHOWN: usize = 6;
const POSITIONS_HOVER: usize = 200;

/// Hasta `cap` posiciones de corte; las demás solo se cuentan.
fn positions_text(sites: &[&Site], n: usize, cap: usize) -> String {
    let mut text = sites
        .iter()
        .take(cap)
        .map(|site| site.display_cut(n).to_string())
        .collect::<Vec<_>>()
        .join(", ");
    if sites.len() > cap {
        text += &trf!(", and {} more", " y {} más", sites.len() - cap);
    }
    text
}

/// Devuelve `true` si cambió el huésped de metilación (hay que rehacer el análisis).
pub(crate) fn enzymes_page(
    ui: &mut egui::Ui,
    sequence: &mut Sequence,
    view: &mut SeqViewState,
    derived: &DocumentDerived,
) -> bool {
    if sequence.len() > crate::ui::seqview::RESTRICTION_LIMIT {
        ui.weak(crate::ui::seqview::restriction_off_text());
        return false;
    }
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
            .filter(|id| {
                Builtin::parse(id).is_some()
                    || user_sets.iter().any(|set| set.name == *id)
                    || id.starts_with(SUPPLIER_PREFIX)
            })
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
                for set in Builtin::ALL {
                    ui.selectable_value(
                        &mut view.enzyme_set,
                        Some(set.id().to_owned()),
                        set.label(),
                    );
                }
                for set in &user_sets {
                    ui.selectable_value(&mut view.enzyme_set, Some(set.name.clone()), &set.name);
                }
                let suppliers = supplier_sets();
                if suppliers.is_empty() {
                    ui.weak(tr!(
                        "No supplier sets: add suppliers in Settings > enzyme data",
                        "Sin conjuntos por proveedor: añade proveedores en Ajustes > datos de enzima"
                    ));
                }
                for name in suppliers {
                    ui.selectable_value(
                        &mut view.enzyme_set,
                        Some(format!("{SUPPLIER_PREFIX}{name}")),
                        &name,
                    );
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
            .is_some_and(|id| Builtin::parse(id).is_none());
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
            && crate::ui::layout::svg_action(
                ui,
                crate::ui::icons::close(),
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
                let mut notice = notice;
                if name.is_some() {
                    notice = store_sets(&user_sets).unwrap_or(notice);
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
        if let Some(failed) = store_sets(&user_sets) {
            ui.data_mut(|data| data.insert_temp(notice_id, failed));
        }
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
        if let Some(failed) = store_sets(&user_sets) {
            ui.data_mut(|data| data.insert_temp(notice_id, failed));
        }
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

                        let iso = enzyme_info_note(enzyme.name);
                        let link = ui.link(enzyme.name);
                        if link.clicked()
                            && let Some(site) = sites.first()
                        {
                            pick = Some(site.span());
                        }
                        link.on_hover_text(iso);

                        ui.monospace(&enzyme.site);
                        ui.label(enzyme.ends());
                        let host = sequence.methylation;
                        // Sin huésped no hay bloqueos: no se recorre cada sitio en cada frame.
                        let blocks: Vec<_> = sites
                            .iter()
                            .filter(|_| host != Host::None)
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

                        if sites.is_empty() {
                            ui.label("—");
                        } else if sites.len() <= POSITIONS_SHOWN {
                            ui.label(positions_text(sites, n, POSITIONS_SHOWN));
                        } else {
                            ui.label(format!(
                                "{}, … (+{})",
                                positions_text(&sites[..POSITIONS_SHOWN], n, POSITIONS_SHOWN),
                                sites.len() - POSITIONS_SHOWN
                            ))
                            .on_hover_ui(|ui| {
                                ui.label(positions_text(sites, n, POSITIONS_HOVER));
                            });
                        }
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
    let mut text = format!("# Salas enzyme set: {}\n", set.name);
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
    match crate::export::write_atomically(&path, set_to_text(set).as_bytes()) {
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

/// Guarda los conjuntos; si no se pudo escribir, devuelve el aviso (es_aviso, mensaje).
fn store_sets(sets: &[EnzymeSet]) -> Option<(bool, String)> {
    let mut current = settings::current();
    current.enzyme_sets = sets.to_vec();
    let current = current.sanitized();
    settings::set_current(current.clone());
    settings::save(&current).err().map(|error| (true, error))
}

// ---------- Digest ----------

pub(crate) fn digest_page(
    ui: &mut egui::Ui,
    sequence: &Sequence,
    view: &mut SeqViewState,
    derived: &mut DocumentDerived,
    extra: &[GelSource],
) {
    view.pcr_state.retain_for_template(sequence);

    let has_pcr_lanes = !view.pcr_state.lanes().is_empty();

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

    if !view.pcr_state.lanes().is_empty() {
        ui.horizontal_wrapped(|ui| {
            ui.label(tr!("PCR:", "PCR:"));

            for (index, lane) in view.pcr_state.lanes().iter().enumerate() {
                if ui.small_button(format!("{} ×", lane.label)).clicked() {
                    remove_pcr = Some(index);
                }
            }
        });
    }

    ui.horizontal_wrapped(|ui| {
        ui.label(tr!("Ladder:", "Marcador:"));

        ladder_combo(ui, "ladder_combo", &mut view.ladder);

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

    let lanes = gel_lanes(sequence, view, derived, extra);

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
                                    LaneKind::External => {
                                        tr!("other document", "otro documento").to_owned()
                                    }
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
                                                .on_hover_text(fragment_span(fragment, lane.len));

                                            // Un fragmento de otro documento no es una región de este.
                                            if response.clicked() && lane.kind != LaneKind::External
                                            {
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

                        let (picked, gel_rect) = gel(ui, &lanes, ladder, agarose, f32::INFINITY);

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
        view.pcr_state.remove_lane(index);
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
    extra: &[GelSource],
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

    for lane in view.pcr_state.lanes() {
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

    // Solo los documentos que el usuario eligió; el resto de `extra` es solo la lista.
    lanes.extend(
        extra
            .iter()
            .filter(|source| view.gel_documents.contains(&source.uid))
            .map(|source| source.lane.clone()),
    );

    lanes
}

/// Recorta `text` con «…» hasta que quepa en `max_width`, para que las etiquetas de carriles vecinos no se pisen.
fn fit_label(painter: &egui::Painter, text: &str, font: &egui::FontId, max_width: f32) -> String {
    let width = |t: &str| {
        painter
            .layout_no_wrap(t.to_owned(), font.clone(), Color32::WHITE)
            .size()
            .x
    };
    if width(text) <= max_width {
        return text.to_owned();
    }
    let mut chars: Vec<char> = text.chars().collect();
    while !chars.is_empty() {
        chars.pop();
        let candidate = format!("{}…", chars.iter().collect::<String>());
        if width(&candidate) <= max_width {
            return candidate;
        }
    }
    String::new()
}

/// Escalera válida: una `User(i)` borrada de los ajustes vuelve a la de fábrica.
fn resolve_ladder(l: Ladder) -> Ladder {
    match l {
        Ladder::User(i) if usize::from(i) >= settings::with_ladders(<[_]>::len) => {
            Ladder::default()
        }
        l => l,
    }
}

pub(crate) fn ladder_label(l: Ladder) -> String {
    match resolve_ladder(l) {
        Ladder::User(i) => settings::with_ladders(|ls| ls[usize::from(i)].name.clone()),
        l => l.label().to_owned(),
    }
}

pub(crate) fn ladder_bands(l: Ladder) -> std::borrow::Cow<'static, [usize]> {
    match resolve_ladder(l) {
        Ladder::User(i) => settings::with_ladders(|ls| ls[usize::from(i)].bands.clone().into()),
        l => l.bands().into(),
    }
}

/// Las de fábrica más una `User(i)` por escalera guardada.
pub(crate) fn ladders() -> Vec<Ladder> {
    let n = settings::with_ladders(<[_]>::len).min(settings::MAX_LADDERS);
    Ladder::ALL
        .into_iter()
        .chain((0..n as u8).map(Ladder::User))
        .collect()
}

pub(crate) fn ladder_combo(ui: &mut egui::Ui, id: &str, current: &mut Ladder) {
    egui::ComboBox::from_id_salt(id)
        .selected_text(ladder_label(*current))
        .show_ui(ui, |ui| {
            for ladder in ladders() {
                ui.selectable_value(current, ladder, ladder_label(ladder));
            }
        });
}

pub(crate) fn gel(
    ui: &mut egui::Ui,
    lanes: &[Lane],
    ladder: Ladder,
    agarose: Agarose,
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
            egui::Role::Canvas,
            true,
            trn!(
                lanes.len(),
                "Electrophoresis gel, {} lane, ladder {}",
                "Electrophoresis gel, {} lanes, ladder {}",
                "Gel de electroforesis, {} carril, marcador {}",
                "Gel de electroforesis, {} carriles, marcador {}",
                lanes.len(),
                ladder_label(ladder)
            ),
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
                bands_of(lane)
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

    for &size in ladder_bands(ladder).iter() {
        let y = y_of(size);

        let alpha = (80.0 + 150.0 * resolve_ladder(ladder).intensity(size)) as u8;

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
            fit_label(&painter, &lane.label, &small, lane_width + gap - 2.0),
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

        // Una banda de otro documento no se puede seleccionar aquí.
        if response.clicked() && lanes[index].kind != LaneKind::External {
            picked = Some(band.range);
        }
    }

    (picked, rect)
}

/// Texto de la información de enzima con sus isoesquizómeros del catálogo.
pub(crate) fn isoschizomer_note(name: &str) -> String {
    let iso = restriction::isoschizomers(name);
    if iso.is_empty() {
        tr!(
            "Isoschizomers: none in the catalog",
            "Isoesquizómeros: ninguno en el catálogo"
        )
        .to_owned()
    } else {
        trf!("Isoschizomers: {}", "Isoesquizómeros: {}", iso.join(", "))
    }
}

/// Información de enzima: isoesquizómeros más los datos que escribió el usuario, si los hay.
pub(crate) fn enzyme_info_note(name: &str) -> String {
    let mut text = isoschizomer_note(name);
    if let Some(m) = settings::enzyme_meta(name) {
        let mut parts = Vec::new();
        if !m.suppliers.is_empty() {
            parts.push(trf!(
                "Suppliers: {}",
                "Proveedores: {}",
                m.suppliers.join(", ")
            ));
        }
        if !m.buffer.is_empty() {
            parts.push(trf!("Buffer: {}", "Buffer: {}", m.buffer));
        }
        if !m.temperature.is_empty() {
            parts.push(trf!("Temperature: {}", "Temperatura: {}", m.temperature));
        }
        if m.star {
            parts.push(tr!("Star activity: yes", "Actividad estrella: sí").to_owned());
        }
        if !m.blocked.is_empty() {
            parts.push(trf!(
                "Blocked by: {}",
                "Bloqueada por: {}",
                m.blocked.join(", ")
            ));
        }
        if !parts.is_empty() {
            text.push('\n');
            text.push_str(&parts.join("\n"));
            text.push('\n');
            text.push_str(tr!(
                "(user-entered data, not verified by Salas)",
                "(datos del usuario, no verificados por Salas)"
            ));
        }
    }
    text
}

/// `inicio..fin` (base 1) de un fragmento de un documento de longitud `len`.
fn fragment_span(fragment: &Fragment, len: usize) -> String {
    format!("{}..{}", fragment.start + 1, last_base(fragment, len))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::provenance::fingerprint;
    use crate::model::{DocumentData, SeqKind, Sequence};
    use crate::ui::pcr_page::PcrLane;
    use crate::ui::seqview::Document;

    fn with_user_ladder(name: &str, bands: &[usize]) {
        settings::set_current(
            settings::Settings {
                ladders: vec![settings::GelLadder {
                    name: name.to_owned(),
                    bands: bands.to_vec(),
                }],
                ..Default::default()
            }
            .sanitized(),
        );
    }

    #[test]
    fn user_ladder_bands_are_sorted_and_deduplicated() {
        with_user_ladder(" mine ", &[500, 3000, 500, 0, 1500]);
        assert_eq!(&*ladder_bands(Ladder::User(0)), &[3000, 1500, 500]);
        assert_eq!(ladder_label(Ladder::User(0)), "mine");
        settings::set_current(Default::default());
    }

    #[test]
    fn a_deleted_user_ladder_falls_back_to_the_default() {
        settings::set_current(Default::default());
        assert_eq!(&*ladder_bands(Ladder::User(3)), Ladder::default().bands());
        assert_eq!(ladder_label(Ladder::User(3)), Ladder::default().label());
    }

    #[test]
    fn the_gel_combo_lists_a_user_ladder() {
        with_user_ladder("mine", &[2000, 1000]);
        assert_eq!(ladders().len(), Ladder::ALL.len() + 1);
        assert!(ladders().last() == Some(&Ladder::User(0)));
        assert_eq!(ladder_label(Ladder::User(0)), "mine");
        egui_kittest::Harness::builder()
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, l: &mut Ladder| ladder_combo(ui, "t", l),
                Ladder::User(0),
            )
            .run();
        settings::set_current(Default::default());
    }

    #[test]
    fn the_enzyme_row_shows_user_metadata() {
        assert!(!enzyme_info_note("EcoRI").contains("Suppliers"));
        settings::set_current(settings::Settings {
            enzyme_meta: vec![settings::EnzymeMeta {
                name: "EcoRI".to_owned(),
                suppliers: vec!["Acme".to_owned()],
                buffer: "B1".to_owned(),
                star: true,
                ..Default::default()
            }],
            ..Default::default()
        });
        let note = enzyme_info_note("EcoRI");
        assert!(note.contains("Acme") && note.contains("B1") && note.contains("user"));
        settings::set_current(Default::default());
    }

    #[test]
    fn fit_label_truncates_long_labels_and_keeps_short_ones() {
        let font = egui::FontId::proportional(12.0);
        egui_kittest::Harness::new_ui(|ui| {
            let painter = ui.painter().clone();
            let width = |t: &str| {
                painter
                    .layout_no_wrap(t.to_owned(), font.clone(), Color32::WHITE)
                    .size()
                    .x
            };
            assert_eq!(fit_label(&painter, "PCR 1", &font, 500.0), "PCR 1");
            let long = "Una etiqueta de carril muy larga";
            let fitted = fit_label(&painter, long, &font, 60.0);
            assert!(fitted.ends_with('…') && fitted != long, "{fitted}");
            assert!(width(&fitted) <= 60.0);
        })
        .run();
    }

    #[test]
    fn an_external_fragment_that_wraps_ends_at_its_own_length() {
        let fragment = Fragment {
            start: 30,
            end: 0,
            len: 20,
        };
        assert_eq!(fragment_span(&fragment, 50), "31..50");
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

        document.view.pcr_state.add_lane(PcrLane {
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
                    &[],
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
                            &[],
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
        let _table = set_test_table(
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
        let _table = set_test_table(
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
        let _table = set_test_table(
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
        let _table = set_test_table(Table::from_json(r#"{"entries":[]}"#).unwrap());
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
    fn builtin_set_ids_are_stable() {
        let ids: Vec<&str> = Builtin::ALL.iter().map(|set| set.id()).collect();
        assert_eq!(
            ids,
            [
                "builtin:single",
                "builtin:long",
                "builtin:blunt",
                "builtin:iis"
            ]
        );
        for set in Builtin::ALL {
            assert!(Builtin::parse(set.id()).is_some());
        }
        assert!(Builtin::parse("builtin:other").is_none());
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

    #[test]
    fn set_counts_counts_only_enzymes_in_the_set() {
        let index = |name: &str| ENZYMES.iter().position(|e| e.name == name).unwrap();
        let mut counts = vec![0; ENZYMES.len()];
        counts[index("ClaI")] = 1;
        counts[index("MboI")] = 2;
        let user = [EnzymeSet {
            name: "mine".into(),
            enzymes: vec!["ClaI".into(), "MboI".into(), "EcoRI".into()],
        }];
        assert_eq!(set_counts(Some("mine"), &user, &counts), (2, 3));
        assert_eq!(set_counts(Some("builtin:single"), &[], &counts), (1, 1));
        assert_eq!(set_counts(None, &[], &counts), (2, ENZYMES.len()));
    }

    fn with_suppliers() {
        let meta = |n: &str, s: &[&str]| settings::EnzymeMeta {
            name: n.into(),
            suppliers: s.iter().map(|x| (*x).to_owned()).collect(),
            ..Default::default()
        };
        settings::set_current(settings::Settings {
            enzyme_meta: vec![meta("ClaI", &["Zeta", "Acme"]), meta("MboI", &["Acme"])],
            ..settings::Settings::default()
        });
    }

    #[test]
    fn supplier_set_contains_only_its_enzymes() {
        with_suppliers();
        let index = |name: &str| ENZYMES.iter().position(|e| e.name == name).unwrap();
        let (c, t) = (Some("supplier:Zeta"), vec![0; ENZYMES.len()]);
        assert!(in_set(c, &[], index("ClaI"), &t));
        assert!(!in_set(c, &[], index("MboI"), &t));
        assert_eq!(set_label("supplier:Zeta"), "Zeta");
    }

    #[test]
    fn supplier_sets_come_from_the_metadata() {
        with_suppliers();
        assert_eq!(supplier_sets(), ["Acme", "Zeta"]);
    }

    #[test]
    fn no_metadata_means_no_supplier_sets() {
        settings::set_current(settings::Settings::default());
        assert!(supplier_sets().is_empty());
    }

    #[test]
    fn set_counts_works_for_a_supplier_set() {
        with_suppliers();
        let index = |name: &str| ENZYMES.iter().position(|e| e.name == name).unwrap();
        let mut counts = vec![0; ENZYMES.len()];
        counts[index("ClaI")] = 1;
        assert_eq!(set_counts(Some("supplier:Acme"), &[], &counts), (1, 2));
    }

    #[test]
    fn set_counts_is_zero_without_sites() {
        let counts = vec![0; ENZYMES.len()];
        assert_eq!(set_counts(Some("builtin:single"), &[], &counts), (0, 0));
        let (cut, total) = set_counts(Some("builtin:long"), &[], &counts);
        assert!(cut == 0 && total > 0);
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
        assert!(text.starts_with("# Salas enzyme set: mine\n"));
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

    #[test]
    fn positions_beyond_six_are_counted() {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "AAATCGATAA".repeat(9);
        let mut view = SeqViewState::new(&sequence);
        view.enzyme_query = "ClaI".to_owned();
        let mut derived = DocumentDerived::new(&sequence);
        derived.digest = crate::analysis::restriction::Digest::analyse(&sequence);
        let sites: Vec<&Site> = derived
            .digest
            .sites
            .iter()
            .filter(|s| ENZYMES[s.enzyme].name == "ClaI")
            .collect();
        assert_eq!(positions_text(&sites, 90, 2), "4, 14, and 7 more");
        let text = visible_text_of(&set_page_harness(sequence, view));
        assert!(text.contains("4, 14, 24, 34, 44, 54, … (+3)"), "{text:?}");
    }

    #[test]
    fn enzymes_page_names_the_size_limit() {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "A".repeat(crate::ui::seqview::RESTRICTION_LIMIT + 1);
        let mut document = Document::from_data(DocumentData::new(sequence));
        let mut text = |lang| {
            crate::i18n::set_lang(lang);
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
        };
        let en = text(crate::i18n::Lang::En);
        let es = text(crate::i18n::Lang::Es);
        crate::i18n::set_lang(crate::i18n::Lang::En);
        assert!(en.contains("off above 6000000 bp"), "{en}");
        assert!(es.contains("por encima de 6000000 pb"), "{es}");
    }
    use egui_kittest::kittest::Queryable;

    fn external_source(uid: &str) -> GelSource {
        let mut other = Sequence::new_empty(SeqKind::Dna);
        other.name = "Other".to_owned();
        other.residues = "A".repeat(40);
        GelSource {
            uid: uid.to_owned(),
            name: "Other".to_owned(),
            lane: crate::analysis::gel::external_lane(&other, &[], &[]),
        }
    }

    #[test]
    fn clicking_an_external_band_does_not_change_this_document() {
        let mut document = pcr_only_document(Topology::Linear);
        document.view.gel_documents = vec!["x".to_owned()];
        let extra = [external_source("x")];
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(1100.0, 500.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, (document, extra): &mut (Document, [GelSource; 1])| {
                    digest_page(
                        ui,
                        &document.data.sequence,
                        &mut document.view,
                        &mut document.derived,
                        extra,
                    );
                },
                (document, extra),
            );
        harness.run();
        // El carril externo mide 40 pb; el de PCR, 8.
        harness.get_by_label("40").click();
        harness.run();
        assert_eq!(harness.state().0.view.selection(12), None);
        harness.get_by_label("8").click();
        harness.run();
        assert!(harness.state().0.view.selection(12).is_some());
    }

    #[test]
    fn the_gel_panel_lists_the_other_open_documents() {
        let document = pcr_only_document(Topology::Linear);
        let extra = [external_source("x")];
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(900.0, 500.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, (document, extra): &mut (Document, [GelSource; 1])| {
                    crate::ui::map_panels::show_gel_panel(
                        ui,
                        &document.data.sequence,
                        &mut document.view,
                        &mut document.derived,
                        extra,
                    );
                },
                (document, extra),
            );
        harness.state_mut().0.view.gel_panel_open = true;
        harness.run();
        harness.get_by_label("Other documents").click();
        harness.run();
        harness.get_by_label("Other").click();
        harness.run();
        assert_eq!(harness.state().0.view.gel_documents, ["x"]);
    }

    #[test]
    fn the_gel_canvas_names_its_lanes() {
        use egui_kittest::kittest::Queryable;
        crate::i18n::set_lang(crate::i18n::Lang::En);
        let lanes = vec![
            crate::analysis::gel::make_lane("a".into(), 1000, false, vec![400]),
            crate::analysis::gel::make_lane("b".into(), 1000, false, vec![]),
        ];
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(500.0, 400.0))
            .with_accessibility_check(false)
            .build_ui(move |ui| {
                gel(ui, &lanes, Ladder::OneKbPlus, Agarose::P10, 450.0);
            });
        harness.run();
        harness.get_by_label_contains("Electrophoresis gel, 2 lanes, ladder 1 Kb Plus");
    }
}
