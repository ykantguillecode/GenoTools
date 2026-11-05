use crate::feature_menu::selection_feature;
use crate::model::{SeqKind, Sequence, Strand, Topology};
use crate::restriction::ENZYMES;
use crate::search::Marks;
use crate::seqview::{HIDDEN, SeqViewState, display_color, draw_codon_letters, feature_tip};
use eframe::egui::{
    self, Align2, Color32, FontId, Painter, Pos2, Rect, Sense, Shape, Stroke, vec2,
};
use std::f32::consts::{FRAC_PI_2, TAU};

const BAND_W: f32 = 14.0;
const BAND_GAP: f32 = 3.0;
const MAX_LABELS: usize = 120;
const MIN_SPAN_BP: f32 = 30.0; // máximo zoom: unas 30 bases en pantalla
const SEQ_ROW: f32 = 18.0; // alto de cada hebra
const MIN_PX_PER_BASE: f32 = 9.0; // zoom mínimo para mostrar letras

/// Punto de entrada: elige el mapa circular o el lineal según la topología.
/// Circular solo cuando la secuencia es circular y no hay zoom; con zoom, siempre lineal.
pub fn show(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState, marks: &Marks) {
    if seq.topology == Topology::Circular && view.zoom <= 1.0 {
        show_circular(ui, seq, view, marks);
    } else {
        show_linear(ui, seq, view, marks);
    }
}

fn nice_step(len: usize) -> usize {
    let target = (len as f32 / 10.0).max(1.0);
    let mag = 10f32.powf(target.log10().floor());
    for m in [1.0, 2.0, 5.0, 10.0] {
        if m * mag >= target {
            return ((m * mag) as usize).max(1);
        }
    }
    ((10.0 * mag) as usize).max(1)
}

fn base_color(b: u8) -> Color32 {
    match b {
        b'A' => Color32::from_rgb(100, 200, 120),
        b'T' | b'U' => Color32::from_rgb(235, 105, 105),
        b'G' => Color32::from_rgb(240, 185, 75),
        b'C' => Color32::from_rgb(95, 155, 240),
        _ => Color32::GRAY,
    }
}

fn comp_byte(b: u8, rna: bool) -> u8 {
    match b {
        b'A' => {
            if rna {
                b'U'
            } else {
                b'T'
            }
        }
        b'T' | b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        x => x,
    }
}

// ======================= Mapa lineal =======================

fn show_linear(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState, marks: &Marks) {
    let n = seq.len();
    let n_f = n as f32;
    let circular = seq.topology == Topology::Circular;
    let (rect, resp) = ui.allocate_exact_size(ui.available_size(), Sense::click_and_drag());
    let p = ui.painter_at(rect);

    let left = rect.left() + 40.0;
    let w = (rect.width() - 80.0).max(100.0);

    // ---- Zoom (rueda / Ctrl+rueda / pellizco) y desplazamiento ----
    let max_zoom = (n_f / MIN_SPAN_BP).max(1.0);
    view.zoom = view.zoom.clamp(1.0, max_zoom);

    if resp.hovered() {
        let (f, hover, scroll_x) = ui.input(|i| {
            (
                (i.smooth_scroll_delta.y * 0.004).exp() * i.zoom_delta(),
                i.pointer.hover_pos(),
                i.smooth_scroll_delta.x,
            )
        });
        let span = n_f / view.zoom;
        if (f - 1.0).abs() > 1e-4 {
            let fx = hover.map_or(0.5, |h| ((h.x - left) / w).clamp(0.0, 1.0));
            let anchor_pos = view.view_start + fx * span;
            view.zoom = (view.zoom * f).clamp(1.0, max_zoom);
            view.view_start = anchor_pos - fx * (n_f / view.zoom);
            ui.ctx().request_repaint();
        }
        let span = n_f / view.zoom;
        view.view_start -= scroll_x / w * span;
    }
    if resp.dragged_by(egui::PointerButton::Middle) {
        let dx = ui.input(|i| i.pointer.delta().x);
        view.view_start -= dx / w * (n_f / view.zoom);
    }

    let span = n_f / view.zoom;
    view.view_start = if circular {
        view.view_start.rem_euclid(n_f)
    } else {
        view.view_start.clamp(0.0, (n_f - span).max(0.0))
    };
    let vs = view.view_start;

    // Coordenadas: xr convierte una posición "desenrollada" en x de pantalla.
    // En circulares cada elemento se dibuja en tres copias (-n, 0, +n).
    let xr = |pos: f32| left + w * (pos - vs) / span;
    let base_at = |x: f32| {
        let pos = vs + (x - left) / w * span;
        if circular {
            (pos.rem_euclid(n_f) as usize).min(n - 1)
        } else {
            pos.clamp(0.0, n_f - 1.0) as usize
        }
    };
    let shifts_all = [-n_f, 0.0, n_f];
    let shifts: &[f32] = if circular {
        &shifts_all
    } else {
        &shifts_all[1..2]
    };

    let y_bar = rect.center().y - 20.0;
    let show_bases = seq.kind != SeqKind::Protein && w / span >= MIN_PX_PER_BASE;
    let seq_top = y_bar + 24.0;
    let feat_top = if show_bases {
        seq_top + 2.0 * SEQ_ROW + 12.0
    } else {
        y_bar + 36.0
    };
    let lane_y = |lane: usize| feat_top + lane as f32 * (BAND_W + BAND_GAP);

    let text_color = ui.visuals().text_color();
    let weak = ui.visuals().weak_text_color();
    let sel_bg = ui.visuals().selection.bg_fill;
    let panel_bg = ui.visuals().panel_fill;
    let accent = Color32::from_rgb(0, 120, 200);
    let small = FontId::proportional(10.0);
    let font = FontId::proportional(13.0);

    let sel = view.anchor.map(|a| (a.min(view.head), a.max(view.head)));
    let hit_bg = Color32::from_rgba_unmultiplied(255, 200, 0, 90);
    let draw_marks = |y0: f32, y1: f32| {
        for &sh in shifts {
            let hi_f = vs + span - sh;
            if hi_f <= 0.0 {
                continue;
            }
            let lo = (vs - sh).max(0.0) as usize;
            let hi = (hi_f.ceil() as usize + 1).min(n);
            for (s, e) in marks.overlapping(lo, hi).take(3000) {
                let xa = xr(s as f32 + sh);
                let xb = xr(e as f32 + sh).max(xa + 2.0);
                p.rect_filled(
                    Rect::from_min_max(Pos2::new(xa, y0), Pos2::new(xb, y1)),
                    egui::CornerRadius::ZERO,
                    hit_bg,
                );
            }
        }
    };
    draw_marks(y_bar - 8.0, y_bar + 8.0);
    // Selección sobre la barra.
    if let Some((lo, hi)) = sel {
        for &sh in shifts {
            let xa = xr(lo as f32 + sh);
            let xb = xr((hi + 1) as f32 + sh).max(xa + 2.0);
            p.rect_filled(
                Rect::from_min_max(Pos2::new(xa, y_bar - 7.0), Pos2::new(xb, y_bar + 7.0)),
                egui::CornerRadius::ZERO,
                sel_bg,
            );
        }
    }

    // Columna vertebral: con tapas en lineales, continua en circulares.
    if circular {
        p.line_segment(
            [
                Pos2::new(rect.left(), y_bar),
                Pos2::new(rect.right(), y_bar),
            ],
            Stroke::new(3.0, text_color),
        );
    } else {
        p.line_segment(
            [Pos2::new(xr(0.0), y_bar), Pos2::new(xr(n_f), y_bar)],
            Stroke::new(3.0, text_color),
        );
        for x in [xr(0.0), xr(n_f)] {
            p.line_segment(
                [Pos2::new(x, y_bar - 6.0), Pos2::new(x, y_bar + 6.0)],
                Stroke::new(2.0, text_color),
            );
        }
    }

    // Marcas de posición del tramo visible (en circulares, módulo n).
    let step = nice_step(span.ceil() as usize).max(1);
    let mut t = (vs as usize / step) * step;
    while (t as f32) <= vs + span && (circular || t <= n) {
        let x = xr(t as f32);
        let shown = if circular { t % n } else { t };
        p.line_segment(
            [Pos2::new(x, y_bar), Pos2::new(x, y_bar + 6.0)],
            Stroke::new(1.0, text_color),
        );
        p.text(
            Pos2::new(x, y_bar + 8.0),
            Align2::CENTER_TOP,
            shown.to_string(),
            small.clone(),
            weak,
        );
        t += step;
    }

    // Secuencia en doble hebra con sitios de reconocimiento y cortes.
    if show_bases {
        let res = seq.residues.as_bytes();
        let bot_y = seq_top + SEQ_ROW;
        let end_y = bot_y + SEQ_ROW;
        let i0 = vs.floor() as usize;
        let i1 = (vs + span).ceil() as usize + 1;
        let i1 = if circular { i1 } else { i1.min(res.len()) };
        let rna = !res.is_empty()
            && (i0..i1).any(|u| {
                let c = res[u % res.len()];
                c == b'U' || c == b'u'
            });

        if let Some((lo, hi)) = sel {
            for &sh in shifts {
                p.rect_filled(
                    Rect::from_min_max(
                        Pos2::new(xr(lo as f32 + sh), seq_top),
                        Pos2::new(xr((hi + 1) as f32 + sh), end_y),
                    ),
                    egui::CornerRadius::ZERO,
                    sel_bg,
                );
            }
        }
        draw_marks(seq_top, end_y);

        let enzymes = &*ENZYMES;
        let site_fill = accent.gamma_multiply(0.30);
        for s in &view.digest.sites {
            if !view.site_visible(s.enzyme, enzymes[s.enzyme].specific_len()) {
                continue;
            }
            for &sh in shifts {
                let xa = xr(s.start as f32 + sh);
                let xb = xr((s.start + s.len) as f32 + sh);
                if xb < rect.left() || xa > rect.right() {
                    continue;
                }
                p.rect_filled(
                    Rect::from_min_max(Pos2::new(xa, seq_top), Pos2::new(xb, end_y)),
                    egui::CornerRadius::ZERO,
                    site_fill,
                );
            }
        }

        let mono = FontId::monospace(13.0);
        for u in i0..i1 {
            let idx = if circular { u % n } else { u };
            if idx >= res.len() {
                continue;
            }
            let raw = res[idx];
            let b = raw.to_ascii_uppercase();
            let c = comp_byte(b, rna);
            let c_shown = if raw.is_ascii_lowercase() {
                c.to_ascii_lowercase()
            } else {
                c
            };
            let cx = (xr(u as f32) + xr((u + 1) as f32)) / 2.0;
            p.text(
                Pos2::new(cx, seq_top + SEQ_ROW / 2.0),
                Align2::CENTER_CENTER,
                (raw as char).to_string(),
                mono.clone(),
                base_color(b),
            );
            p.text(
                Pos2::new(cx, bot_y + SEQ_ROW / 2.0),
                Align2::CENTER_CENTER,
                (c_shown as char).to_string(),
                mono.clone(),
                base_color(c),
            );
        }

        let tiny = FontId::proportional(10.0);
        let (rx, ly) = (left + w + 6.0, left - 6.0);
        p.text(
            Pos2::new(ly, seq_top + SEQ_ROW / 2.0),
            Align2::RIGHT_CENTER,
            "5'",
            tiny.clone(),
            weak,
        );
        p.text(
            Pos2::new(rx, seq_top + SEQ_ROW / 2.0),
            Align2::LEFT_CENTER,
            "3'",
            tiny.clone(),
            weak,
        );
        p.text(
            Pos2::new(ly, bot_y + SEQ_ROW / 2.0),
            Align2::RIGHT_CENTER,
            "3'",
            tiny.clone(),
            weak,
        );
        p.text(
            Pos2::new(rx, bot_y + SEQ_ROW / 2.0),
            Align2::LEFT_CENTER,
            "5'",
            tiny,
            weak,
        );

        let cut = Stroke::new(1.5, Color32::from_rgb(235, 80, 80));
        for s in &view.digest.sites {
            if !view.site_visible(s.enzyme, enzymes[s.enzyme].specific_len()) {
                continue;
            }
            for &sh in shifts {
                let (xt, xb) = (xr(s.top_cut as f32 + sh), xr(s.bottom_cut as f32 + sh));
                if xt.max(xb) < rect.left() || xt.min(xb) > rect.right() {
                    continue;
                }
                p.line_segment([Pos2::new(xt, seq_top - 2.0), Pos2::new(xt, bot_y)], cut);
                p.line_segment([Pos2::new(xb, bot_y), Pos2::new(xb, end_y + 2.0)], cut);
                if s.top_cut != s.bottom_cut {
                    p.line_segment([Pos2::new(xt, bot_y), Pos2::new(xb, bot_y)], cut);
                }
            }
        }
    }

    // Features en carriles.
    for (i, f) in seq.features.iter().enumerate() {
        let lane = view.lanes[i];
        if lane == HIDDEN {
            continue;
        }
        let (y0, y1) = (lane_y(lane), lane_y(lane) + BAND_W);
        let ym = (y0 + y1) / 2.0;
        let color = display_color(f);
        for g in &f.ranges {
            if g.start >= g.end {
                continue;
            }
            for &sh in shifts {
                let x0 = xr(g.start as f32 + sh);
                let x1 = xr(g.end as f32 + sh).max(x0 + 2.0);
                if x1 < rect.left() || x0 > rect.right() {
                    continue;
                }
                let tip = ((y1 - y0) / 2.0).min(x1 - x0);
                let q = Pos2::new;

                let pts = match f.strand {
                    Strand::Forward if g.end == f.end() => vec![
                        q(x0, y0),
                        q(x1 - tip, y0),
                        q(x1, ym),
                        q(x1 - tip, y1),
                        q(x0, y1),
                    ],
                    Strand::Reverse if g.start == f.start() => vec![
                        q(x0 + tip, y0),
                        q(x1, y0),
                        q(x1, y1),
                        q(x0 + tip, y1),
                        q(x0, ym),
                    ],
                    _ => vec![q(x0, y0), q(x1, y0), q(x1, y1), q(x0, y1)],
                };
                p.add(Shape::convex_polygon(pts, color, Stroke::NONE));

                let vx0 = x0.max(rect.left());
                let vx1 = x1.min(rect.right());
                let label_w = p
                    .layout_no_wrap(f.name.clone(), small.clone(), Color32::BLACK)
                    .size()
                    .x;
                if label_w + 6.0 < (vx1 - vx0) - tip {
                    p.text(
                        Pos2::new(vx0 + 3.0, ym),
                        Align2::LEFT_CENTER,
                        &f.name,
                        small.clone(),
                        Color32::from_black_alpha(220),
                    );
                }
            }
        }
        // Aminoácidos sobre la barra cuando cada codón es lo bastante ancho.
        if 3.0 * w / span >= 14.0 {
            for &sh in shifts {
                let hi_f = vs + span - sh;
                if hi_f <= 0.0 {
                    continue;
                }
                let lo = (vs - sh).max(0.0) as usize;
                let hi = (hi_f.ceil() as usize + 1).min(n);
                let cx_of = |pos: usize| xr(pos as f32 + sh + 0.5);
                draw_codon_letters(
                    &p,
                    f,
                    lo,
                    hi,
                    &cx_of,
                    (y0 + y1) / 2.0,
                    BAND_W / 2.0,
                    &small,
                    w / span,
                );
            }
        }
    }

    // ---- Enzimas: marca + línea guía + etiqueta, sin cruces ----
    struct Item {
        x: f32,
        text: String,
        site: usize,
    }
    struct Placed {
        x: f32,
        a: f32,
        b: f32,
        row: usize,
        text: String,
        site: usize,
        size: egui::Vec2,
    }

    let enzymes = &*ENZYMES;
    let mut items: Vec<Item> = Vec::new();
    'sites: for (si, s) in view.digest.sites.iter().enumerate() {
        let e = &enzymes[s.enzyme];
        if !view.site_visible(s.enzyme, e.specific_len()) {
            continue;
        }
        let pos = if s.top_cut == 0 { n } else { s.top_cut };
        for &sh in shifts {
            let x = xr(s.top_cut as f32 + sh);
            if x < rect.left() || x > rect.right() {
                continue;
            }
            items.push(Item {
                x,
                text: format!("{} ({})", e.name, pos),
                site: si,
            });
            if items.len() >= MAX_LABELS {
                break 'sites;
            }
        }
    }
    items.sort_by(|a, b| b.x.total_cmp(&a.x));

    let row_h = 18.0;
    let max_rows =
        (((y_bar - 30.0 - rect.top() - 10.0) / row_h).floor() as isize).clamp(1, 14) as usize;
    let mut placed: Vec<Placed> = Vec::new();

    for it in &items {
        p.line_segment(
            [Pos2::new(it.x, y_bar - 7.0), Pos2::new(it.x, y_bar + 7.0)],
            Stroke::new(1.5, accent),
        );

        let size = p
            .layout_no_wrap(it.text.clone(), font.clone(), text_color)
            .size();
        let wl = size.x + 6.0;
        let (a, b) = if it.x + 2.0 + wl <= rect.right() - 4.0 {
            (it.x + 2.0, it.x + 2.0 + wl)
        } else {
            (it.x - 2.0 - wl, it.x - 2.0)
        };

        let fits = |r: usize| {
            placed.iter().all(|q| {
                if q.row == r && a < q.b + 4.0 && q.a < b + 4.0 {
                    return false;
                }
                if q.row < r && q.a - 0.5 < it.x && it.x < q.b + 2.0 {
                    return false;
                }
                if q.row > r && a - 0.5 < q.x && q.x < b + 2.0 {
                    return false;
                }
                true
            })
        };
        if let Some(row) = (0..max_rows).find(|&r| fits(r)) {
            placed.push(Placed {
                x: it.x,
                a,
                b,
                row,
                text: it.text.clone(),
                site: it.site,
                size,
            });
        }
    }

    for q in &placed {
        let y = y_bar - 30.0 - q.row as f32 * row_h;
        p.line_segment(
            [Pos2::new(q.x, y_bar - 7.0), Pos2::new(q.x, y)],
            Stroke::new(1.0, accent),
        );
    }
    let mut label_rects: Vec<(Rect, usize)> = Vec::new();
    for q in &placed {
        let y = y_bar - 30.0 - q.row as f32 * row_h;
        let r_text = Rect::from_min_size(Pos2::new(q.a + 3.0, y - q.size.y / 2.0), q.size);
        let site = &view.digest.sites[q.site];
        let selected = sel == Some((site.start, (site.start + site.len - 1).min(n - 1)));

        let color = if selected {
            p.rect_filled(
                r_text.expand2(vec2(4.0, 1.0)),
                egui::CornerRadius::same(4),
                accent,
            );
            Color32::WHITE
        } else {
            p.rect_filled(
                r_text.expand2(vec2(3.0, 1.0)),
                egui::CornerRadius::same(3),
                panel_bg,
            );
            accent
        };
        p.text(
            Pos2::new(q.a + 3.0, y),
            Align2::LEFT_CENTER,
            &q.text,
            font.clone(),
            color,
        );
        label_rects.push((r_text, q.site));
    }

    // Título e indicador de zoom.
    p.text(
        Pos2::new(rect.center().x, rect.bottom() - 22.0),
        Align2::CENTER_CENTER,
        format!("{}  ·  {} {}", seq.name, n, seq.kind.unit()),
        FontId::proportional(15.0),
        text_color,
    );
    if view.zoom > 1.001 {
        p.text(
            Pos2::new(rect.right() - 10.0, rect.top() + 8.0),
            Align2::RIGHT_TOP,
            format!("{:.1}×", view.zoom),
            small.clone(),
            weak,
        );

        let track = Rect::from_min_size(Pos2::new(left, rect.bottom() - 10.0), vec2(w, 6.0));
        p.rect_filled(track, 3.0, weak.gamma_multiply(0.25));
        let tw = (w * span / n_f).max(14.0);
        let tx = (left + w * vs / n_f).min(left + w - tw);
        p.rect_filled(
            Rect::from_min_size(Pos2::new(tx, track.top()), vec2(tw, 6.0)),
            3.0,
            weak,
        );

        let tr = ui.interact(
            track.expand2(vec2(0.0, 5.0)),
            ui.scope_id().with("map_track"),
            Sense::click_and_drag(),
        );
        if tr.dragged() {
            view.view_start += tr.drag_delta().x / w * n_f;
        } else if tr.clicked() {
            if let Some(pp) = tr.interact_pointer_pos() {
                view.view_start = (pp.x - left) / w * n_f - span / 2.0;
            }
        }
    }

    // Interacción (solo botón primario; el central desplaza).
    if let Some(pp) = resp.interact_pointer_pos() {
        let base = base_at(pp.x).min(n - 1);
        if resp.drag_started_by(egui::PointerButton::Primary) {
            view.anchor = Some(base);
            view.head = base;
        } else if resp.dragged_by(egui::PointerButton::Primary) {
            view.head = base;
        } else if resp.clicked() {
            let from_label = label_rects
                .iter()
                .find(|(r, _)| r.contains(pp))
                .map(|(_, si)| {
                    let s = &view.digest.sites[*si];
                    (s.start, (s.start + s.len - 1).min(n - 1))
                });
            let from_feature = seq
                .features
                .iter()
                .enumerate()
                .find(|(i, f)| {
                    let lane = view.lanes[*i];
                    lane != HIDDEN
                        && pp.y >= lane_y(lane)
                        && pp.y <= lane_y(lane) + BAND_W
                        && f.ranges.iter().any(|g| g.contains(&base))
                })
                .map(|(_, f)| (f.start(), f.end().saturating_sub(1).max(f.start())));
            let from_seq = (show_bases && pp.y >= seq_top && pp.y <= seq_top + 2.0 * SEQ_ROW)
                .then_some((base, base));

            match from_label.or(from_feature).or(from_seq) {
                Some((a, b)) => {
                    view.anchor = Some(a);
                    view.head = b;
                }
                None => view.anchor = None,
            }
        }
    }
    if let Some(pp) = resp.hover_pos() {
        let base = base_at(pp.x).min(n - 1);
        let hovered = seq.features.iter().enumerate().find(|(i, f)| {
            let lane = view.lanes[*i];
            lane != HIDDEN
                && pp.y >= lane_y(lane)
                && pp.y <= lane_y(lane) + BAND_W
                && f.ranges.iter().any(|g| g.contains(&base))
        });
        if let Some((_, f)) = hovered {
            let _ = resp.clone().on_hover_text(feature_tip(f));
            if resp.secondary_clicked() {
                view.feature_ui.open_menu(f, pp);
            }
        } else if resp.secondary_clicked() {
            if let Some((lo, hi)) = view.selection() {
                if (lo..=hi).contains(&base) {
                    view.feature_ui.open_menu(&selection_feature(lo, hi), pp);
                }
            }
        }
    }
}

// ======================= Mapa circular =======================

struct EnzLabel {
    theta: f32,
    text: String,
    site: usize, // índice en view.digest.sites
    right: bool,
    y: f32,
    rect: Rect,
}

/// Ángulo de una posición (límite entre bases): 0 arriba, creciendo en sentido horario.
fn ang(pos: usize, len: usize) -> f32 {
    -FRAC_PI_2 + TAU * pos as f32 / len as f32
}

fn pt(c: Pos2, r: f32, a: f32) -> Pos2 {
    c + vec2(a.cos(), a.sin()) * r
}

fn arc(c: Pos2, r: f32, a0: f32, a1: f32) -> Vec<Pos2> {
    let steps = (((a1 - a0).abs() / 0.03).ceil() as usize).max(2);
    (0..=steps)
        .map(|i| pt(c, r, a0 + (a1 - a0) * i as f32 / steps as f32))
        .collect()
}

fn pos_of(c: Pos2, p: Pos2, len: usize) -> usize {
    let d = p - c;
    let a = (d.y.atan2(d.x) + FRAC_PI_2).rem_euclid(TAU);
    (((a / TAU) * len as f32) as usize).min(len - 1)
}

/// Ángulo del texto para que siga la tangente sin quedar boca abajo.
fn tangent(theta: f32) -> f32 {
    if theta.sin() <= 0.0 {
        theta + FRAC_PI_2
    } else {
        theta - FRAC_PI_2
    }
}

fn rotated_text(p: &Painter, center: Pos2, text: &str, font: FontId, color: Color32, angle: f32) {
    let galley = p.layout_no_wrap(text.to_owned(), font, color);
    let half = galley.size() * 0.5;
    let (s, c) = angle.sin_cos();
    let off = vec2(half.x * c - half.y * s, half.x * s + half.y * c);
    p.add(egui::epaint::TextShape::new(center - off, galley, color).with_angle(angle));
}

/// Empuja las etiquetas para que no se solapen verticalmente.
fn spread(ys: &mut [f32], gap: f32, min: f32, max: f32) {
    let n = ys.len();
    for i in 0..n {
        let lo = if i == 0 { min } else { ys[i - 1] + gap };
        if ys[i] < lo {
            ys[i] = lo;
        }
    }
    for i in (0..n).rev() {
        let hi = if i == n - 1 { max } else { ys[i + 1] - gap };
        if ys[i] > hi {
            ys[i] = hi;
        }
    }
}

fn show_circular(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState, marks: &Marks) {
    let n = seq.len();
    let (rect, resp) = ui.allocate_exact_size(ui.available_size(), Sense::click_and_drag());
    let p = ui.painter_at(rect);

    let center = rect.center();
    if resp.hovered() {
        let f = ui.input(|i| (i.smooth_scroll_delta.y * 0.004).exp() * i.zoom_delta());
        if f > 1.001 {
            let base = ui
                .input(|i| i.pointer.hover_pos())
                .map_or(0, |pp| pos_of(center, pp, n));
            view.zoom = f.max(1.15);
            view.view_start = base as f32 - n as f32 / view.zoom / 2.0;
            ui.ctx().request_repaint();
        }
    }
    let r = ((rect.width() * 0.5 - 170.0).min(rect.height() * 0.5 - 50.0)).max(60.0);

    let text_color = ui.visuals().text_color();
    let weak = ui.visuals().weak_text_color();
    let sel_bg = ui.visuals().selection.bg_fill;
    let accent = Color32::from_rgb(0, 120, 200);
    let small = FontId::proportional(10.0);
    let lane_r = |lane: usize| r - 12.0 - lane as f32 * (BAND_W + BAND_GAP) - BAND_W / 2.0;

    let sel = view.anchor.map(|a| (a.min(view.head), a.max(view.head)));

    if let Some((lo, hi)) = sel {
        p.add(Shape::line(
            arc(center, r, ang(lo, n), ang(hi + 1, n)),
            Stroke::new(10.0, sel_bg),
        ));
    }
    let hit_bg = Color32::from_rgba_unmultiplied(255, 200, 0, 90);
    for (s, e) in marks.overlapping(0, n).take(3000) {
        p.add(Shape::line(
            arc(center, r, ang(s, n), ang(e, n)),
            Stroke::new(10.0, hit_bg),
        ));
    }

    p.circle_stroke(center, r, Stroke::new(2.5, text_color));
    let step = nice_step(n);
    let mut t = 0;
    while t < n {
        let th = ang(t, n);
        let len = if t == 0 { 10.0 } else { 5.0 };
        p.line_segment(
            [pt(center, r, th), pt(center, r + len, th)],
            Stroke::new(1.5, text_color),
        );
        if t > 0 {
            rotated_text(
                &p,
                pt(center, r + 17.0, th),
                &t.to_string(),
                small.clone(),
                weak,
                tangent(th),
            );
        }
        t += step;
    }

    for (i, f) in seq.features.iter().enumerate() {
        let lane = view.lanes[i];
        if lane == HIDDEN {
            continue;
        }
        let rm = lane_r(lane);
        let color = display_color(f);
        for g in &f.ranges {
            if g.start >= g.end {
                continue;
            }
            let (a0, a1) = (ang(g.start, n), ang(g.end, n));
            let tip = (BAND_W / rm).min((a1 - a0) * 0.6);
            let head_fwd = f.strand == Strand::Forward && g.end == f.end();
            let head_rev = f.strand == Strand::Reverse && g.start == f.start();
            let (b0, b1) = if head_fwd {
                (a0, a1 - tip)
            } else if head_rev {
                (a0 + tip, a1)
            } else {
                (a0, a1)
            };

            p.add(Shape::line(
                arc(center, rm, b0, b1),
                Stroke::new(BAND_W, color),
            ));

            let head = |base: f32, tip_a: f32| {
                Shape::convex_polygon(
                    vec![
                        pt(center, rm + BAND_W / 2.0 + 2.0, base),
                        pt(center, rm, tip_a),
                        pt(center, rm - BAND_W / 2.0 - 2.0, base),
                    ],
                    color,
                    Stroke::NONE,
                )
            };
            if head_fwd {
                p.add(head(a1 - tip, a1));
            }
            if head_rev {
                p.add(head(a0 + tip, a0));
            }

            let label_w = p
                .layout_no_wrap(f.name.clone(), small.clone(), Color32::BLACK)
                .size()
                .x;
            if label_w + 6.0 < (b1 - b0).abs() * rm {
                let mid = (b0 + b1) / 2.0;
                rotated_text(
                    &p,
                    pt(center, rm, mid),
                    &f.name,
                    small.clone(),
                    Color32::from_black_alpha(220),
                    tangent(mid),
                );
            }
        }
    }

    p.text(
        center - vec2(0.0, 10.0),
        Align2::CENTER_CENTER,
        &seq.name,
        FontId::proportional(20.0),
        text_color,
    );
    p.text(
        center + vec2(0.0, 14.0),
        Align2::CENTER_CENTER,
        format!("{} {}", n, seq.kind.unit()),
        FontId::proportional(13.0),
        weak,
    );

    let enzymes = &*ENZYMES;
    let mut labels: Vec<EnzLabel> = Vec::new();
    for (si, s) in view.digest.sites.iter().enumerate() {
        let e = &enzymes[s.enzyme];
        let shown = view.site_visible(s.enzyme, e.specific_len());
        if !shown {
            continue;
        }
        if labels.len() >= MAX_LABELS {
            break;
        }
        let theta = ang(s.top_cut, n);
        let pos = if s.top_cut == 0 { n } else { s.top_cut };
        labels.push(EnzLabel {
            theta,
            text: format!("{} ({})", e.name, pos),
            site: si,
            right: theta.cos() >= 0.0,
            y: center.y + (r + 34.0) * theta.sin(),
            rect: Rect::NOTHING,
        });
    }

    let font = FontId::proportional(13.0);
    for side in [true, false] {
        let mut idx: Vec<usize> = (0..labels.len())
            .filter(|&i| labels[i].right == side)
            .collect();
        idx.sort_by(|&a, &b| labels[a].y.total_cmp(&labels[b].y));
        let mut ys: Vec<f32> = idx.iter().map(|&i| labels[i].y).collect();
        spread(&mut ys, 17.0, rect.top() + 12.0, rect.bottom() - 12.0);

        let x_label = center.x + if side { r + 60.0 } else { -(r + 60.0) };
        for (k, &i) in idx.iter().enumerate() {
            labels[i].y = ys[k];
            let l = &labels[i];
            let site = &view.digest.sites[l.site];
            let selected = sel == Some((site.start, (site.start + site.len - 1).min(n - 1)));

            let size = p
                .layout_no_wrap(l.text.clone(), font.clone(), text_color)
                .size();
            let origin = Pos2::new(
                if side { x_label } else { x_label - size.x },
                l.y - size.y / 2.0,
            );
            let r_text = Rect::from_min_size(origin, size);

            let edge = Pos2::new(x_label + if side { -4.0 } else { 4.0 }, l.y);
            p.add(Shape::line(
                vec![pt(center, r, l.theta), pt(center, r + 26.0, l.theta), edge],
                Stroke::new(1.0, accent),
            ));

            let color = if selected {
                p.rect_filled(
                    r_text.expand2(vec2(4.0, 1.0)),
                    egui::CornerRadius::same(4),
                    accent,
                );
                Color32::WHITE
            } else {
                accent
            };
            p.text(
                Pos2::new(x_label, l.y),
                if side {
                    Align2::LEFT_CENTER
                } else {
                    Align2::RIGHT_CENTER
                },
                &l.text,
                font.clone(),
                color,
            );
            labels[i].rect = r_text;
        }
    }

    if let Some(pp) = resp.interact_pointer_pos() {
        let base = pos_of(center, pp, n);
        if resp.drag_started() {
            view.anchor = Some(base);
            view.head = base;
        } else if resp.dragged() {
            view.head = base;
        } else if resp.clicked() {
            let from_label = labels.iter().find(|l| l.rect.contains(pp)).map(|l| {
                let s = &view.digest.sites[l.site];
                (s.start, (s.start + s.len - 1).min(n - 1))
            });

            let d = (pp - center).length();
            let from_feature = seq
                .features
                .iter()
                .enumerate()
                .find(|(i, f)| {
                    let lane = view.lanes[*i];
                    lane != HIDDEN
                        && (d - lane_r(lane)).abs() <= BAND_W / 2.0 + 3.0
                        && f.ranges.iter().any(|g| g.contains(&base))
                })
                .map(|(_, f)| (f.start(), f.end().saturating_sub(1).max(f.start())));

            match from_label.or(from_feature) {
                Some((a, b)) => {
                    view.anchor = Some(a);
                    view.head = b;
                }
                None => view.anchor = None,
            }
        }
    }
    if let Some(pp) = resp.hover_pos() {
        let base = pos_of(center, pp, n);
        let d = (pp - center).length();
        let hovered = seq.features.iter().enumerate().find(|(i, f)| {
            let lane = view.lanes[*i];
            lane != HIDDEN
                && (d - lane_r(lane)).abs() <= BAND_W / 2.0 + 3.0
                && f.ranges.iter().any(|g| g.contains(&base))
        });
        if let Some((_, f)) = hovered {
            let _ = resp.clone().on_hover_text(feature_tip(f));
            if resp.secondary_clicked() {
                view.feature_ui.open_menu(f, pp);
            }
        } else if resp.secondary_clicked() {
            if let Some((lo, hi)) = view.selection() {
                if (lo..=hi).contains(&base) {
                    view.feature_ui.open_menu(&selection_feature(lo, hi), pp);
                }
            }
        }
    }
}
