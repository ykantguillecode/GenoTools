use eframe::egui::{self, scroll_area::ScrollBarVisibility, Align2, Color32, FontId, Pos2, Rect, Sense, vec2};
use std::collections::BTreeMap;

use crate::digest::{fragments, Fragment};
use crate::model::{SeqKind, Sequence, Topology};
use crate::restriction::{revcomp, Enzyme, Site, ENZYMES};
use crate::seqview::{DocTab, SeqViewState, TOP_PAD};

// ---------- Ladders ----------

#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub enum Ladder {
    #[default]
    OneKb,
    HundredBp,
    LambdaHindIII,
    GeneRuler1kb,
    GeneRuler100Plus,
    OneKbPlus,
}

impl Ladder {
    pub const ALL: [Ladder; 6] = [
        Ladder::OneKb,
        Ladder::HundredBp,
        Ladder::LambdaHindIII,
        Ladder::GeneRuler1kb,
        Ladder::GeneRuler100Plus,
        Ladder::OneKbPlus,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Ladder::OneKb => "1 kb",
            Ladder::HundredBp => "100 bp",
            Ladder::LambdaHindIII => "Lambda/HindIII",
            Ladder::GeneRuler1kb => "GeneRuler 1 kb",
            Ladder::GeneRuler100Plus => "GeneRuler 100 bp Plus",
            Ladder::OneKbPlus => "1 Kb Plus (20 bands)",
        }
    }

    /// Tamaños de banda de mayor a menor.
    fn bands(self) -> &'static [usize] {
        match self {
            Ladder::OneKb => &[10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 500],
            Ladder::HundredBp => {
                &[1517, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100]
            }
            Ladder::LambdaHindIII => &[23130, 9416, 6557, 4361, 2322, 2027, 564, 125],
            Ladder::GeneRuler1kb => &[
                10000, 8000, 6000, 5000, 4000, 3500, 3000, 2500, 2000, 1500, 1000, 750, 500, 250,
            ],
            Ladder::GeneRuler100Plus => &[
                3000, 2000, 1500, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100,
            ],
            Ladder::OneKbPlus => &[
                12000, 11000, 10000, 9000, 8000, 7000, 6000, 5000, 4000, 3000, 2000, 1650, 1000,
                850, 650, 500, 400, 300, 200, 100,
            ],
        }
    }

    /// Brillo relativo 0..1 de cada banda (las de referencia brillan más).
    fn intensity(self, size: usize) -> f32 {
        let bright = |yes: bool| if yes { 1.0 } else { 0.55 };
        match self {
            Ladder::OneKb => bright(size == 3000),
            Ladder::HundredBp => bright(size == 500 || size == 1000),
            Ladder::LambdaHindIII => (size as f32 / 23130.0).sqrt().clamp(0.3, 1.0),
            Ladder::GeneRuler1kb => bright(matches!(size, 6000 | 3000 | 1000)),
            Ladder::GeneRuler100Plus => bright(size == 1000 || size == 500),
            Ladder::OneKbPlus => bright(size == 1650),
        }
    }
}

// ---------- Agarosa ----------

#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub enum Agarose {
    P07,
    #[default]
    P10,
    P15,
    P20,
}

impl Agarose {
    pub const ALL: [Agarose; 4] = [Agarose::P07, Agarose::P10, Agarose::P15, Agarose::P20];

    pub fn label(self) -> &'static str {
        match self {
            Agarose::P07 => "0.7 %",
            Agarose::P10 => "1.0 %",
            Agarose::P15 => "1.5 %",
            Agarose::P20 => "2.0 %",
        }
    }

    /// Rango de resolución típico aproximado (pb).
    fn range(self) -> (f32, f32) {
        match self {
            Agarose::P07 => (800.0, 12000.0),
            Agarose::P10 => (500.0, 10000.0),
            Agarose::P15 => (200.0, 3000.0),
            Agarose::P20 => (100.0, 2000.0),
        }
    }

    /// Posición normalizada: 0 = pocillo, 1 = frente. Lineal en log10(tamaño);
    /// la escala va de 2×máximo a mínimo/2, así que no depende de las muestras.
    fn pos(self, size: usize) -> f32 {
        let (lo, hi) = self.range();
        let (top, bottom) = (hi * 2.0, lo / 2.0);
        ((top.log10() - (size as f32).max(1.0).log10()) / (top.log10() - bottom.log10()))
            .clamp(0.0, 1.0)
    }
}

// ---------- Carriles de digestión ----------

struct Lane {
    label: String,
    cuts: usize,
    frags: Vec<Fragment>, // ordenados de mayor a menor
}

fn make_lane(label: String, n: usize, circular: bool, mut cuts: Vec<usize>) -> Lane {
    cuts.sort_unstable();
    cuts.dedup();
    if !circular {
        cuts.retain(|&c| c > 0 && c < n);
    }
    let mut frags = fragments(n, circular, &cuts);
    frags.sort_by(|a, b| b.len.cmp(&a.len).then(a.start.cmp(&b.start)));
    Lane { label, cuts: cuts.len(), frags }
}

/// Un carril por enzima elegido (digestión simple) y, con 2 o más, uno combinado.
fn build_lanes(seq: &Sequence, view: &SeqViewState) -> Vec<Lane> {
    let enzymes = &*ENZYMES;
    let n = seq.len();
    let circular = seq.topology == Topology::Circular;
    let mut lanes = Vec::new();

    for &i in &view.selected {
        let cuts: Vec<usize> = view
            .digest
            .sites
            .iter()
            .filter(|s| s.enzyme == i)
            .map(|s| s.top_cut)
            .collect();
        lanes.push(make_lane(enzymes[i].name.to_owned(), n, circular, cuts));
    }

    if view.selected.len() >= 2 {
        let cuts: Vec<usize> = view
            .digest
            .sites
            .iter()
            .filter(|s| view.selected.contains(&s.enzyme))
            .map(|s| s.top_cut)
            .collect();
        lanes.push(make_lane("All".to_owned(), n, circular, cuts));
    }
    lanes
}

fn matches_query(e: &Enzyme, q: &str) -> bool {
    q.is_empty()
        || e.name.to_uppercase().contains(q)
        || e.site.contains(q)
        || revcomp(&e.site).contains(q)
}

fn analysis_available(seq: &Sequence, view: &SeqViewState) -> bool {
    seq.kind != SeqKind::Protein && !view.digest.counts.is_empty()
}

// ---------- Pestaña Enzymes ----------

pub fn enzymes_page(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState) {
    ui.add_space(TOP_PAD);
    if !analysis_available(seq, view) {
        ui.weak("No hay análisis de restricción para esta secuencia.");
        return;
    }

    let enzymes = &*ENZYMES;
    let n = seq.len();
    let mut pick: Option<(usize, usize)> = None;
    let mut toggled: Option<usize> = None;

    ui.horizontal(|ui| {
        ui.add(
            egui::TextEdit::singleline(&mut view.enzyme_query)
                .hint_text("Search enzyme or site…")
                .desired_width(220.0),
        );
        if !view.enzyme_query.is_empty() && ui.small_button("×").clicked() {
            view.enzyme_query.clear();
        }
        ui.checkbox(&mut view.show_all_enzymes, "Include non-cutters");
    });

    let q = view.enzyme_query.trim().to_uppercase();
    let mut rows: Vec<usize> = (0..enzymes.len())
        .filter(|&i| {
            (view.show_all_enzymes || view.digest.counts[i] > 0) && matches_query(&enzymes[i], &q)
        })
        .collect();
    rows.sort_by_key(|&i| (view.digest.counts[i], enzymes[i].name));

    if rows.is_empty() {
        ui.weak("Ningún enzima coincide.");
    } else {
        ui.weak(format!("{} enzimas", rows.len()));

        egui::ScrollArea::vertical()
            .id_salt("enzyme_list_scroll")
            .auto_shrink([false, false])
            .scroll_bar_visibility(ScrollBarVisibility::AlwaysVisible)
            .show(ui, |ui| {
                egui::Grid::new("enz_grid").striped(true).show(ui, |ui| {
                    for h in ["Digest", "Enzyme", "Site", "Ends", "Cuts", "Positions"] {
                        ui.strong(h);
                    }
                    ui.end_row();

                    for i in rows {
                        let e = &enzymes[i];
                        let sites: Vec<&Site> =
                            view.digest.sites.iter().filter(|s| s.enzyme == i).collect();

                        let mut on = view.selected.contains(&i);
                        if ui.checkbox(&mut on, "").changed() {
                            toggled = Some(i);
                        }
                        if ui.link(e.name).clicked() {
                            if let Some(s) = sites.first() {
                                pick = Some((s.start, (s.start + s.len - 1).min(n - 1)));
                            }
                        }
                        ui.monospace(&e.site);
                        ui.label(e.ends());
                        ui.label(sites.len().to_string());
                        let pos = if sites.is_empty() {
                            "—".to_owned()
                        } else if sites.len() <= 6 {
                            sites
                                .iter()
                                .map(|s| (if s.top_cut == 0 { n } else { s.top_cut }).to_string())
                                .collect::<Vec<_>>()
                                .join(", ")
                        } else {
                            "…".to_owned()
                        };
                        ui.label(pos);
                        ui.end_row();
                    }
                });
            });
    }

    if let Some(i) = toggled {
        if let Some(p) = view.selected.iter().position(|&x| x == i) {
            view.selected.remove(p);
        } else {
            view.selected.push(i);
        }
    }
    if let Some((a, b)) = pick {
        view.anchor = Some(a);
        view.head = b;
    }
}

fn last_base(f: &Fragment, n: usize) -> usize {
    if f.end == 0 { n } else { f.end }
}

fn range_of(f: &Fragment, n: usize) -> (usize, usize) {
    let wraps = f.end <= f.start;
    (f.start, if wraps { n - 1 } else { f.end - 1 })
}

// ---------- Pestaña Digest ----------

pub fn digest_page(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState) {
    ui.add_space(TOP_PAD);
    
    if !analysis_available(seq, view) {
        ui.weak("No hay análisis de restricción para esta secuencia.");
        return;
    }
    if view.selected.is_empty() {
        ui.weak("Aún no hay enzimas elegidos para la digestión.");
        if ui.link("Elegirlos en la pestaña Enzymes").clicked() {
            view.tab = DocTab::Enzymes;
        }
        return;
    }

    let enzymes = &*ENZYMES;
    let n = seq.len();
    let circular = seq.topology == Topology::Circular;
    let mut remove: Option<usize> = None;
    let mut clear = false;
    let mut pick: Option<(usize, usize)> = None;

    ui.horizontal_wrapped(|ui| {
        for &i in &view.selected {
            if ui.small_button(format!("{} ×", enzymes[i].name)).clicked() {
                remove = Some(i);
            }
        }
        if ui.small_button("Clear").clicked() {
            clear = true;
        }
    });

    let msg: Option<String> = ui.data(|d| d.get_temp(egui::Id::NULL.with("gel_msg")));
    ui.horizontal_wrapped(|ui| {
        ui.label("Ladder:");
        egui::ComboBox::from_id_salt("ladder_combo")
            .selected_text(view.ladder.label())
            .show_ui(ui, |ui| {
                for l in Ladder::ALL {
                    ui.selectable_value(&mut view.ladder, l, l.label());
                }
            });
        ui.label("Agarose:");
        egui::ComboBox::from_id_salt("agarose_combo")
            .selected_text(view.agarose.label())
            .show_ui(ui, |ui| {
                for a in Agarose::ALL {
                    ui.selectable_value(&mut view.agarose, a, a.label());
                }
            });
        ui.checkbox(&mut view.show_uncut, "Uncut");
                if ui.button("Save PNG…").clicked() {
            let rect: Option<Rect> = ui.data(|d| d.get_temp(egui::Id::NULL.with("gel_rect")));
            if let Some(rect) = rect {
                if let Some(path) = rfd::FileDialog::new()
                    .add_filter("PNG", &["png"])
                    .set_file_name("gel.png")
                    .save_file()
                {
                    let path = if path.extension().is_none() {
                        path.with_extension("png")
                    } else {
                        path
                    };
                    let ctx = ui.ctx().clone();
                    let ppp = ctx.pixels_per_point();
                    let callback = egui::ScreenshotCallback::new(move |shot| {
                        // Un píxel de margen por los redondeos de region().
                        let screen = Rect::from_min_size(
                            Pos2::ZERO,
                            vec2(shot.width() as f32 / ppp, shot.height() as f32 / ppp),
                        )
                        .shrink(1.0);
                        let r = rect.intersect(screen);
                        let msg = if r.width() < 1.0 || r.height() < 1.0 {
                            "The gel is outside the window".to_owned()
                        } else {
                            let sub = shot.region(&r, Some(ppp));
                            match image::save_buffer(
                                &path,
                                sub.as_raw(),
                                sub.width() as u32,
                                sub.height() as u32,
                                image::ColorType::Rgba8,
                            ) {
                                Ok(()) => format!("Saved {}", path.display()),
                                Err(e) => format!("Could not save: {e}"),
                            }
                        };
                        ctx.data_mut(|d| d.insert_temp(egui::Id::NULL.with("gel_msg"), msg));
                        ctx.request_repaint();
                    });
                    ui.ctx()
                        .send_viewport_cmd(egui::ViewportCommand::Screenshot(callback));
                }
            }
        }
        if let Some(m) = &msg {
            ui.weak(m);
        }
    });

    let mut lanes = build_lanes(seq, view);
    if view.show_uncut {
        lanes.insert(0, make_lane("Uncut".to_owned(), n, circular, Vec::new()));
    }
    let ladder = view.ladder;
    let agarose = view.agarose;

    ui.add_space(4.0);
    ui.label("Fragment sizes (bp), de mayor a menor · clic para seleccionar");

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
                        let rows = lanes.iter().map(|l| l.frags.len()).max().unwrap_or(0);

                        egui::Grid::new("frag_grid").striped(true).show(ui, |ui| {
                            ui.strong("#");
                            for l in &lanes {
                                ui.strong(&l.label);
                            }
                            ui.end_row();

                            ui.label("");
                            for l in &lanes {
                                let t = if l.cuts == 0 {
                                    "uncut".to_owned()
                                } else {
                                    format!("{} cuts", l.cuts)
                                };
                                ui.weak(t);
                            }
                            ui.end_row();

                            for r in 0..rows {
                                ui.weak((r + 1).to_string());
                                for l in &lanes {
                                    match l.frags.get(r) {
                                        Some(f) => {
                                            let resp = ui.link(f.len.to_string()).on_hover_text(
                                                format!("{}..{}", f.start + 1, last_base(f, n)),
                                            );
                                            if resp.clicked() {
                                                pick = Some(range_of(f, n));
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

                        ui.add_space(16.0);
                        let (picked, gel_rect) = gel(ui, &lanes, ladder, agarose, n);
                        let visible = gel_rect.intersect(ui.clip_rect());
                        ui.data_mut(|d| d.insert_temp(egui::Id::NULL.with("gel_rect"), visible));
                        if picked.is_some() {
                            pick = picked;
                        }
                    });
                });
        });

    if clear {
        view.selected.clear();
    } else if let Some(i) = remove {
        view.selected.retain(|&x| x != i);
    }
    if let Some((a, b)) = pick {
        view.anchor = Some(a);
        view.head = b;
    }
}

/// Recoge la captura pedida con "Save PNG…", recorta el gel y la guarda.

// ---------- Gel ----------

/// Banda de un carril: fragmentos del mismo tamaño agrupados.
struct Band {
    size: usize,
    count: usize,
    mass: f32,
    range: (usize, usize),
}

fn bands_of(lane: &Lane, n: usize) -> Vec<Band> {
    let total: usize = lane.frags.iter().map(|f| f.len).sum::<usize>().max(1);
    let mut map: BTreeMap<usize, (usize, (usize, usize))> = BTreeMap::new();
    for f in &lane.frags {
        map.entry(f.len).or_insert((0, range_of(f, n))).0 += 1;
    }
    map.into_iter()
        .rev()
        .map(|(size, (count, range))| Band {
            size,
            count,
            mass: (size * count) as f32 / total as f32,
            range,
        })
        .collect()
}

/// Gel virtual. Devuelve el rango de la banda pulsada y el rectángulo del gel.
fn gel(
    ui: &mut egui::Ui,
    lanes: &[Lane],
    ladder: Ladder,
    agarose: Agarose,
    n: usize,
) -> (Option<(usize, usize)>, Rect) {
    let lane_w = 44.0;
    let gap = 10.0;
    let left = 44.0;
    let width = left + (lanes.len() + 1) as f32 * (lane_w + gap) + 70.0;

    let (rect, resp) = ui.allocate_exact_size(vec2(width, 340.0), Sense::click());
    let p = ui.painter_at(rect);
    p.rect_filled(rect, egui::CornerRadius::same(4), Color32::from_rgb(20, 22, 26));

    let top = rect.top() + 24.0;
    let height = rect.height() - 48.0;
    let y_of = |size: usize| top + agarose.pos(size) * height;
    let lane_x = |k: usize| rect.left() + left + k as f32 * (lane_w + gap);

    let samples: Vec<Vec<Band>> = lanes.iter().map(|l| bands_of(l, n)).collect();

    // Banda bajo el puntero (carril, índice).
    let mut hot: Option<(usize, usize)> = None;
    if let Some(h) = resp.hover_pos() {
        for (k, bands) in samples.iter().enumerate() {
            let x = lane_x(k + 1);
            if h.x >= x && h.x <= x + lane_w {
                hot = bands
                    .iter()
                    .enumerate()
                    .map(|(bi, b)| (bi, (y_of(b.size) - h.y).abs()))
                    .filter(|&(_, d)| d <= 5.0)
                    .min_by(|a, b| a.1.total_cmp(&b.1))
                    .map(|(bi, _)| (k, bi));
            }
        }
    }

    let small = FontId::monospace(9.0);
    let label_font = FontId::monospace(10.0);
    let dim = Color32::from_gray(150);

    for k in 0..=lanes.len() {
        let well = Rect::from_min_size(Pos2::new(lane_x(k), rect.top() + 8.0), vec2(lane_w, 6.0));
        p.rect_filled(well, egui::CornerRadius::same(1), Color32::from_gray(8));
    }

    // Marcador.
    let mut last_y = f32::MIN;
    for &size in ladder.bands() {
        let y = y_of(size);
        let alpha = (80.0 + 150.0 * ladder.intensity(size)) as u8;
        p.rect_filled(
            Rect::from_min_size(Pos2::new(lane_x(0), y - 1.0), vec2(lane_w, 2.5)),
            egui::CornerRadius::ZERO,
            Color32::from_white_alpha(alpha),
        );
        if y - last_y >= 10.5 {
            p.text(
                Pos2::new(lane_x(0) - 4.0, y),
                Align2::RIGHT_CENTER,
                size.to_string(),
                label_font.clone(),
                dim,
            );
            last_y = y;
        }
    }
    p.text(
        Pos2::new(lane_x(0) + lane_w / 2.0, rect.bottom() - 10.0),
        Align2::CENTER_CENTER,
        "Ladder",
        small.clone(),
        dim,
    );

    // Muestras.
    for (k, lane) in lanes.iter().enumerate() {
        let x = lane_x(k + 1);
        for (bi, b) in samples[k].iter().enumerate() {
            let y = y_of(b.size);
            let alpha = (70.0 + 185.0 * b.mass.sqrt()).min(255.0) as u8;
            let band = Rect::from_min_size(
                Pos2::new(x, y - 1.0),
                vec2(lane_w, 2.5 + (b.count - 1) as f32 * 1.5),
            );
            p.rect_filled(band, egui::CornerRadius::ZERO, Color32::from_white_alpha(alpha));
            if hot == Some((k, bi)) {
                p.rect_stroke(
                    band.expand(2.0),
                    egui::CornerRadius::same(2),
                    egui::Stroke::new(1.0, Color32::from_rgb(255, 200, 0)),
                    egui::StrokeKind::Outside,
                );
            }
        }
        p.text(
            Pos2::new(x + lane_w / 2.0, rect.bottom() - 10.0),
            Align2::CENTER_CENTER,
            &lane.label,
            small.clone(),
            Color32::from_gray(210),
        );

        // Etiquetas de tamaño solo junto al último carril, para no saturar.
        if k + 1 == lanes.len() {
            let mut last_y = f32::MIN;
            for b in &samples[k] {
                let y = y_of(b.size);
                if y - last_y >= 11.0 {
                    let text = if b.count > 1 {
                        format!("{} ×{}", b.size, b.count)
                    } else {
                        b.size.to_string()
                    };
                    p.text(
                        Pos2::new(x + lane_w + 4.0, y),
                        Align2::LEFT_CENTER,
                        text,
                        label_font.clone(),
                        Color32::from_gray(210),
                    );
                    last_y = y;
                }
            }
        }
    }

    // Información y selección al pasar o pulsar una banda.
    let mut picked = None;
    if let Some((k, bi)) = hot {
        let b = &samples[k][bi];
        let count = if b.count > 1 { format!(" ×{}", b.count) } else { String::new() };
        resp.clone().on_hover_text(format!(
            "{} bp{}\n{}..{}",
            b.size,
            count,
            b.range.0 + 1,
            b.range.1 + 1
        ));
        if resp.clicked() {
            picked = Some(b.range);
        }
    }
    (picked, rect)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ladders_are_sorted_and_complete() {
        for l in Ladder::ALL {
            assert!(l.bands().windows(2).all(|w| w[0] > w[1]), "{}", l.label());
        }
        assert_eq!(Ladder::GeneRuler1kb.bands().len(), 14);
        assert_eq!(Ladder::GeneRuler100Plus.bands().len(), 14);
        assert_eq!(Ladder::OneKbPlus.bands().len(), 20);
    }

    #[test]
    fn larger_fragments_run_less() {
        for a in Agarose::ALL {
            assert!(a.pos(5000) < a.pos(1000));
            assert!(a.pos(1000) < a.pos(500));
        }
    }
}