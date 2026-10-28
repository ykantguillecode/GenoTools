use eframe::egui::{self, Align2, Color32, FontId, Pos2, Rect, Sense, Stroke, vec2};
use std::collections::BTreeMap;

use crate::digest::fragments;
use crate::model::{Sequence, Topology};
use crate::restriction::{Site, ENZYMES};
use crate::seqview::SeqViewState;

/// Tabla de todos los enzimas que cortan, con casilla para incluirlos en la digestión.
pub fn restriction_table(ui: &mut egui::Ui, n: usize, view: &mut SeqViewState) {
    let enzymes = &*ENZYMES;
    let mut pick: Option<(usize, usize)> = None;
    let mut toggled: Option<usize> = None;

    egui::CollapsingHeader::new("Restriction sites").show(ui, |ui| {
        let mut rows: Vec<usize> = (0..enzymes.len())
            .filter(|&i| view.digest.counts[i] > 0)
            .collect();
        rows.sort_by_key(|&i| (view.digest.counts[i], enzymes[i].name));

        egui::ScrollArea::vertical().max_height(220.0).show(ui, |ui| {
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
                    let pos = if sites.len() <= 6 {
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
    });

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

/// Panel de digestión: enzimas elegidos, fragmentos y gel virtual.
pub fn digest_panel(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState) {
    let enzymes = &*ENZYMES;
    let mut remove: Option<usize> = None;
    let mut clear = false;
    let mut pick: Option<(usize, usize)> = None;

    let title = if view.selected.is_empty() {
        "Digest".to_owned()
    } else {
        format!("Digest ({} enzymes)", view.selected.len())
    };

    egui::CollapsingHeader::new(title).show(ui, |ui| {
        if view.selected.is_empty() {
            ui.weak("Marca enzimas en la columna «Digest» de «Restriction sites».");
            return;
        }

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

        let circular = seq.topology == Topology::Circular;
        let cuts: Vec<usize> = view
            .digest
            .sites
            .iter()
            .filter(|s| view.selected.contains(&s.enzyme))
            .map(|s| s.top_cut)
            .collect();
        let frags = fragments(seq.len(), circular, &cuts);
        let uncut = circular && cuts.is_empty();

        ui.add_space(4.0);
        if uncut {
            ui.weak("Ningún enzima corta: molécula circular intacta.");
        } else {
            ui.label(format!(
                "{} cortes → {} fragmentos ({} bp en total)",
                cuts.len(),
                frags.len(),
                seq.len()
            ));
        }

        ui.horizontal_top(|ui| {
            egui::Grid::new("frag_grid").striped(true).show(ui, |ui| {
                for h in ["#", "Start", "End", "Length (bp)"] {
                    ui.strong(h);
                }
                ui.end_row();

                for (k, f) in frags.iter().enumerate() {
                    let last_base = if f.end == 0 { seq.len() } else { f.end };
                    if ui.link((k + 1).to_string()).clicked() {
                        let wraps = f.end <= f.start;
                        let b = if wraps { seq.len() - 1 } else { f.end - 1 };
                        pick = Some((f.start, b));
                    }
                    ui.label((f.start + 1).to_string());
                    ui.label(last_base.to_string());
                    ui.monospace(f.len.to_string());
                    ui.end_row();
                }
            });

            ui.add_space(16.0);
            let sizes: Vec<usize> = frags.iter().map(|f| f.len).collect();
            gel(ui, &sizes);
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

/// Gel virtual: escalera genérica a la izquierda y fragmentos a la derecha.
/// La migración es lineal en log10(tamaño); la intensidad crece con la masa.
fn gel(ui: &mut egui::Ui, sizes: &[usize]) {
    const LADDER: [usize; 10] = [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 500];

    let (rect, _) = ui.allocate_exact_size(vec2(240.0, 280.0), Sense::hover());
    let p = ui.painter_at(rect);
    p.rect_filled(rect, egui::CornerRadius::same(4), Color32::from_rgb(20, 22, 26));

    let inner = rect.shrink2(vec2(10.0, 18.0));
    let largest = sizes.iter().copied().max().unwrap_or(1000) as f32;
    let smallest = sizes.iter().copied().min().unwrap_or(500) as f32;
    let max_s = 12000f32.max(largest * 1.2);
    let min_s = 100f32.min(smallest * 0.8).max(1.0);
    let span = max_s.log10() - min_s.log10();
    let y_of = |size: usize| {
        let t = (max_s.log10() - (size as f32).max(min_s).min(max_s).log10()) / span;
        inner.top() + t * inner.height()
    };

    let lane_w = 62.0;
    let ladder_x = inner.left() + 38.0;
    let sample_x = ladder_x + lane_w + 24.0;
    let label_font = FontId::monospace(10.0);
    let label_color = Color32::from_gray(150);

    for x in [ladder_x, sample_x] {
        let well = Rect::from_min_size(Pos2::new(x, rect.top() + 6.0), vec2(lane_w, 6.0));
        p.rect_filled(well, egui::CornerRadius::same(1), Color32::from_gray(8));
    }

    for size in LADDER {
        let y = y_of(size);
        p.rect_filled(
            Rect::from_min_size(Pos2::new(ladder_x, y - 1.0), vec2(lane_w, 2.5)),
            egui::CornerRadius::ZERO,
            Color32::from_gray(170),
        );
        p.text(
            Pos2::new(ladder_x - 4.0, y),
            Align2::RIGHT_CENTER,
            size.to_string(),
            label_font.clone(),
            label_color,
        );
    }

    let total: usize = sizes.iter().sum::<usize>().max(1);
    let mut grouped: BTreeMap<usize, usize> = BTreeMap::new();
    for &s in sizes {
        *grouped.entry(s).or_insert(0) += 1;
    }

    let mut last_label_y = f32::MIN;
    for (&size, &count) in grouped.iter().rev() {
        let y = y_of(size);
        let mass = (size * count) as f32 / total as f32;
        let alpha = (70.0 + 185.0 * mass.sqrt()).min(255.0) as u8;
        p.rect_filled(
            Rect::from_min_size(
                Pos2::new(sample_x, y - 1.0),
                vec2(lane_w, 2.5 + (count - 1) as f32 * 1.5),
            ),
            egui::CornerRadius::ZERO,
            Color32::from_white_alpha(alpha),
        );
        if y - last_label_y >= 11.0 {
            let text = if count > 1 { format!("{size} ×{count}") } else { size.to_string() };
            p.text(
                Pos2::new(sample_x + lane_w + 4.0, y),
                Align2::LEFT_CENTER,
                text,
                label_font.clone(),
                Color32::from_gray(210),
            );
            last_label_y = y;
        }
    }

    p.text(
        Pos2::new(ladder_x + lane_w / 2.0, rect.bottom() - 8.0),
        Align2::CENTER_CENTER,
        "Ladder",
        label_font.clone(),
        label_color,
    );
    p.text(
        Pos2::new(sample_x + lane_w / 2.0, rect.bottom() - 8.0),
        Align2::CENTER_CENTER,
        "Digest",
        label_font,
        label_color,
    );
    let _ = Stroke::NONE;
}