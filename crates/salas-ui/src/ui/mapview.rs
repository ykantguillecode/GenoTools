//! Mapas lineal y circular.
//!
//! La secuencia recibida es la representación visual.
//! Los análisis y carriles pertenecen a DocumentDerived.

use std::f32::consts::{FRAC_PI_2, TAU};

use crate::ui::theme::palette;
use eframe::egui::{
    self, Align2, Color32, FontId, Painter, Pos2, Rect, Sense, Shape, Stroke, vec2,
};

use crate::analysis::iupac;
use crate::analysis::layout::HIDDEN;
use crate::analysis::methylation::{self, Effect, Methylase};
use crate::analysis::restriction::{Digest, ENZYMES, cut_label};
use crate::analysis::search::Marks;
use crate::model::{SeqKind, Sequence, Span, Strand, Topology};
use crate::ui::colors::{base_color, display_color};
use crate::ui::common_features;
use crate::ui::feature_draw::{CodonStyle, draw_codon_letters, feature_tip};
use crate::ui::feature_draw::{INSERTION_REACH, draw_insertion, feature_hit};
use crate::ui::feature_menu::selection_feature_ranges;
use crate::ui::map_panels::{show_gc_panel, show_gel_panel, show_pcr_panel};
use crate::ui::seqview::{DocumentDerived, RESTRICTION_LIMIT, SeqViewState, restriction_off_text};
use crate::ui::shortcuts;

/// Id temporal con el rectángulo del mapa en pantalla, para «Guardar mapa como…» (PNG).
pub(crate) fn map_rect_id() -> egui::Id {
    egui::Id::NULL.with("map_rect")
}

/// `written` es `None` si el mapa no se veía entero y no se intentó escribir.
pub(crate) fn map_save_message<E: std::fmt::Display>(
    path: &std::path::Path,
    written: Option<Result<(), E>>,
) -> Result<String, String> {
    match written {
        Some(Ok(())) => Ok(trf!(
            "Map saved to {}",
            "Mapa guardado en {}",
            path.display()
        )),
        Some(Err(error)) => Err(trf!(
            "Could not save the map: {error}",
            "No se pudo guardar el mapa: {error}"
        )),
        None => Err(tr!(
            "The whole map must be visible to save it. Enlarge the window and try again.",
            "El mapa tiene que verse entero para guardarlo. Amplía la ventana y vuelve a intentarlo."
        )
        .to_owned()),
    }
}

pub(crate) const BAND_W: f32 = 14.0;
pub(crate) const BAND_GAP: f32 = 3.0;
const MAX_LABELS: usize = 120;
const MIN_SPAN_BP: f32 = 30.0;
const SEQ_ROW: f32 = 18.0;
const MIN_PX_PER_BASE: f32 = 9.0;

pub(crate) fn show(
    ui: &mut egui::Ui,
    seq: &Sequence,
    view: &mut SeqViewState,
    derived: &mut DocumentDerived,
    marks: &Marks,
    primers: &[crate::model::primer::Primer],
    reaction: &crate::analysis::tm::TmParams,
    extra_lanes: &[crate::analysis::gel::GelSource],
) {
    if seq.is_empty() {
        ui.weak(tr!("Empty sequence.", "Secuencia vacía."));
        return;
    }

    // Right Gel panel (must be created before central content)
    if view.gel_panel_open {
        show_gel_panel(ui, seq, view, derived, extra_lanes);
    }

    // Bottom PCR panel (must be created before central content)
    if view.pcr_panel_open {
        show_pcr_panel(ui, seq, view, derived, primers, reaction);
    }

    if view.gc_panel_open && seq.kind != SeqKind::Protein {
        show_gc_panel(ui, seq, view);
    }

    if view.feature_ui.common.panel_open {
        common_features::panel(ui, view, derived);
    }

    draw(ui, seq, view, derived, marks);
}

/// Main map view: circular or linear map in the remaining central space.
pub(crate) fn draw(
    ui: &mut egui::Ui,
    seq: &Sequence,
    view: &mut SeqViewState,
    derived: &DocumentDerived,
    marks: &Marks,
) {
    if seq.topology == Topology::Circular && view.zoom <= 1.0 {
        show_circular(ui, seq, view, derived, marks);
    } else {
        show_linear(ui, seq, view, derived, marks);
    }
}

// ---------- Bottom PCR Panel ----------

/// Zoom with `MIN_SPAN_BP` bases across the map.
pub(crate) fn max_zoom(len: usize) -> f32 {
    (len as f32 / MIN_SPAN_BP).max(1.0)
}

pub(crate) fn nice_step(len: usize) -> usize {
    let target = (len as f32 / 10.0).max(1.0);

    let magnitude = 10f32.powf(target.log10().floor());

    for multiplier in [1.0, 2.0, 5.0, 10.0] {
        if multiplier * magnitude >= target {
            return (multiplier * magnitude) as usize;
        }
    }

    ((10.0 * magnitude) as usize).max(1)
}

/// Ancho bruto (px) por debajo del cual un feature lineal se acumula por columna en vez de dibujarse.
const DENSE_PX: f32 = 1.5;

/// Columnas de 1 px de un carril con el color del feature más ancho que cae en cada una.
struct LaneDensity {
    left: f32,
    cols: Vec<Option<(Color32, u16)>>,
}

impl LaneDensity {
    fn new(left: f32, width: f32) -> Self {
        Self {
            left,
            cols: vec![None; width.max(1.0).ceil() as usize + 1],
        }
    }

    fn add(&mut self, x0: f32, x1: f32, color: Color32) {
        let weight = ((x1 - x0).max(0.0) * 1000.0) as u16;
        let col = (x0 - self.left).floor();
        if col < 0.0 || col as usize >= self.cols.len() {
            return;
        }
        let slot = &mut self.cols[col as usize];
        if slot.is_none_or(|(_, w)| weight > w) {
            *slot = Some((color, weight));
        }
    }

    fn paint(&self, painter: &egui::Painter, y0: f32, y1: f32) {
        for (i, col) in self.cols.iter().enumerate() {
            if let Some((color, _)) = col {
                let x = self.left + i as f32;
                painter.rect_filled(
                    Rect::from_min_max(Pos2::new(x, y0), Pos2::new(x + 1.0, y1)),
                    egui::CornerRadius::ZERO,
                    *color,
                );
            }
        }
    }
}

fn feature_lane(derived: &DocumentDerived, index: usize) -> usize {
    derived.lanes.get(index).copied().unwrap_or(HIDDEN)
}

// ---------- Puntero (común a ambos mapas) ----------

#[allow(clippy::too_many_arguments)]
fn map_pointer(
    response: &egui::Response,
    view: &mut SeqViewState,
    seq: &Sequence,
    derived: &DocumentDerived,
    n: usize,
    circular: bool,
    base_at: impl Fn(Pos2) -> usize,
    in_lane: impl Fn(Pos2, usize) -> bool,
    near_insertion: impl Fn(Pos2, usize) -> bool,
    label_at: impl Fn(Pos2) -> Option<Span>,
    sequence_at: impl Fn(Pos2, usize) -> Option<(usize, usize)>,
) {
    let hit = |position: Pos2, base: usize| {
        feature_hit(
            &seq.features,
            |index| in_lane(position, index),
            base,
            |at| near_insertion(position, at),
        )
    };

    if let Some(position) = response.interact_pointer_pos() {
        let base = base_at(position);

        if response.drag_started_by(egui::PointerButton::Primary) {
            let feature_to_drag = seq
                .features
                .iter()
                .enumerate()
                .find(|(index, feature)| {
                    in_lane(position, *index)
                        && feature.ranges.iter().any(|range| range.contains(&base))
                })
                .filter(|(index, _)| *index < derived.annotation_count);

            if let Some((index, feature)) = feature_to_drag {
                view.feature_ui
                    .begin_feature_drag(index, feature.ranges.clone(), base);
            } else {
                view.select(base, base);
                view.caret = None;
            }
        } else if response.dragged_by(egui::PointerButton::Primary) {
            if view.feature_ui.is_dragging_feature() {
                view.feature_ui.drag_feature_to(base, n);
            } else {
                view.drag_head_to(base, n, circular);
            }
        } else if response.drag_stopped_by(egui::PointerButton::Primary) {
            view.feature_ui.drag_feature_to(base, n);
            view.feature_ui.end_feature_drag();
        } else if response.clicked() {
            let from_label = label_at(position);

            let from_feature = hit(position, base);

            let from_sequence = sequence_at(position, base);

            if let Some(span) = from_label {
                view.select_span(span, n);
                view.caret = None;
            } else if let Some((index, feature)) = from_feature {
                view.select_feature(feature, seq.len());
                view.feature_ui.open_properties_at(Some(index), feature);
            } else if let Some((start, end)) = from_sequence {
                view.select(start, end);
                view.caret = None;
            } else {
                view.clear_selection();
            }
        }
    }

    if response.drag_stopped_by(egui::PointerButton::Primary) {
        view.feature_ui.end_feature_drag();
    }

    if let Some(position) = response.hover_pos() {
        let base = base_at(position);

        let hovered = hit(position, base);

        if let Some((index, feature)) = hovered {
            let _ = response.clone().on_hover_text(feature_tip(feature, seq));

            if response.double_clicked() {
                view.feature_ui.open_properties_at(Some(index), feature);
            }

            if response.secondary_clicked() {
                view.feature_ui.open_menu(feature, position);
            }
        } else if response.secondary_clicked()
            && let Some(ranges) = view.selection(n).map(|span| span.ranges(n))
            && ranges.iter().any(|range| range.contains(&base))
        {
            view.feature_ui
                .open_menu(&selection_feature_ranges(ranges), position);
        }
    }
}

// ---------- Mapa lineal ----------

/// Pixel x of `pos` when `start..start + span` fills `left..left + width`; subtracts in f64 so it holds past 2^24 bases.
fn map_x(left: f32, width: f32, start: f64, span: f64, pos: f64) -> f32 {
    left + (width as f64 * (pos - start) / span) as f32
}

fn show_linear(
    ui: &mut egui::Ui,
    seq: &Sequence,
    view: &mut SeqViewState,
    derived: &DocumentDerived,
    marks: &Marks,
) {
    let n = seq.len();
    let n_f = n as f64;
    let circular = seq.topology == Topology::Circular;

    let (rect, response) = ui.allocate_exact_size(ui.available_size(), Sense::click_and_drag());
    ui.data_mut(|data| data.insert_temp(map_rect_id(), rect));

    // Accessibility: clickable map for pan/zoom
    feature_keys(ui.ctx(), &response, seq, derived, view);
    response.widget_info(|| {
        egui::WidgetInfo::labeled(egui::Role::Canvas, true, map_summary(seq, derived, view))
    });

    let painter = ui.painter_at(rect);

    let left = rect.left() + 40.0;

    let width = (rect.width() - 80.0).max(100.0);

    let max_zoom = max_zoom(n);

    view.zoom = view.zoom.clamp(1.0, max_zoom);

    if response.hovered() {
        let (factor, hover, scroll_x) = ui.input(|input| {
            (
                (input.smooth_scroll_delta.y * 0.004).exp() * input.zoom_delta(),
                input.pointer.hover_pos(),
                input.smooth_scroll_delta.x,
            )
        });

        let span = n_f / view.zoom as f64;

        if (factor - 1.0).abs() > 1e-4 {
            let fraction = hover.map_or(0.5, |position| {
                ((position.x - left) / width).clamp(0.0, 1.0)
            });

            let anchor = view.view_start + fraction as f64 * span;

            view.zoom = (view.zoom * factor).clamp(1.0, max_zoom);

            view.view_start = anchor - fraction as f64 * (n_f / view.zoom as f64);

            ui.ctx().request_repaint();
        }

        view.view_start -= (scroll_x / width) as f64 * (n_f / view.zoom as f64);
    }

    if response.dragged_by(egui::PointerButton::Middle) {
        let delta = ui.input(|input| input.pointer.delta().x);

        view.view_start -= (delta / width) as f64 * (n_f / view.zoom as f64);
    }

    let span = n_f / view.zoom as f64;

    view.view_start = if circular {
        view.view_start.rem_euclid(n_f)
    } else {
        view.view_start.clamp(0.0, (n_f - span).max(0.0))
    };

    let visible_start = view.view_start;

    let x_of = |position: f64| map_x(left, width, visible_start, span, position);

    let base_at = |x: f32| {
        let position = visible_start + ((x - left) / width) as f64 * span;

        if circular {
            (position.rem_euclid(n_f) as usize).min(n - 1)
        } else {
            position.clamp(0.0, n_f - 1.0) as usize
        }
    };

    let all_shifts = [-n_f, 0.0, n_f];

    let shifts: &[f64] = if circular {
        &all_shifts
    } else {
        &all_shifts[1..2]
    };

    let bar_y = rect.center().y - 20.0;

    let show_bases = seq.kind != SeqKind::Protein && width / span as f32 >= MIN_PX_PER_BASE;

    let sequence_top = bar_y + 24.0;

    let features_top = if show_bases {
        sequence_top + 2.0 * SEQ_ROW + 12.0
    } else {
        bar_y + 36.0
    };

    let lane_y = |lane: usize| features_top + lane as f32 * (BAND_W + BAND_GAP);

    let p = palette(ui);
    let text_color = ui.visuals().text_color();

    let weak = ui.visuals().weak_text_color();

    let selection_bg = ui.visuals().selection.bg_fill;

    let panel_bg = ui.visuals().panel_fill;

    let accent = p.accent;

    let small = FontId::proportional(10.0);

    let font = FontId::proportional(13.0);

    let selection = view.selection(n);

    let hit_bg = Color32::from_rgba_premultiplied(255, 200, 0, 90);

    let draw_marks = |y0: f32, y1: f32| {
        for &shift in shifts {
            let high = visible_start + span - shift;

            if high <= 0.0 {
                continue;
            }

            let lo = (visible_start - shift).max(0.0) as usize;

            let hi = (high.ceil() as usize + 1).min(n);

            for (start, end) in marks.overlapping(lo, hi).take(3000) {
                let x0 = x_of(start as f64 + shift);

                let x1 = x_of(end as f64 + shift).max(x0 + 2.0);

                painter.rect_filled(
                    Rect::from_min_max(Pos2::new(x0, y0), Pos2::new(x1, y1)),
                    egui::CornerRadius::ZERO,
                    hit_bg,
                );
            }
        }
    };

    draw_marks(bar_y - 8.0, bar_y + 8.0);

    for range in selection.into_iter().flat_map(|span| span.ranges(n)) {
        for &shift in shifts {
            let x0 = x_of(range.start as f64 + shift);

            let x1 = x_of(range.end as f64 + shift).max(x0 + 2.0);

            painter.rect_filled(
                Rect::from_min_max(Pos2::new(x0, bar_y - 7.0), Pos2::new(x1, bar_y + 7.0)),
                egui::CornerRadius::ZERO,
                selection_bg,
            );
        }
    }

    if circular {
        painter.line_segment(
            [
                Pos2::new(rect.left(), bar_y),
                Pos2::new(rect.right(), bar_y),
            ],
            Stroke::new(3.0, text_color),
        );
    } else {
        painter.line_segment(
            [Pos2::new(x_of(0.0), bar_y), Pos2::new(x_of(n_f), bar_y)],
            Stroke::new(3.0, text_color),
        );

        for x in [x_of(0.0), x_of(n_f)] {
            painter.line_segment(
                [Pos2::new(x, bar_y - 6.0), Pos2::new(x, bar_y + 6.0)],
                Stroke::new(2.0, text_color),
            );
        }
    }

    let step = nice_step(span.ceil() as usize).max(1);

    let mut tick = (visible_start as usize / step) * step;

    while tick as f64 <= visible_start + span && (circular || tick <= n) {
        let x = x_of(tick as f64);

        let shown = if circular { tick % n } else { tick };

        painter.line_segment(
            [Pos2::new(x, bar_y), Pos2::new(x, bar_y + 6.0)],
            Stroke::new(1.0, text_color),
        );

        painter.text(
            Pos2::new(x, bar_y + 8.0),
            Align2::CENTER_TOP,
            shown.to_string(),
            small.clone(),
            weak,
        );

        tick += step;
    }

    if show_bases {
        let residues = seq.residues.as_bytes();

        let bottom_y = sequence_top + SEQ_ROW;

        let end_y = bottom_y + SEQ_ROW;

        let first = visible_start.floor() as usize;

        let last = (visible_start + span).ceil() as usize + 1;

        let last = if circular {
            last
        } else {
            last.min(residues.len())
        };

        let rna = seq.kind == SeqKind::Rna;

        for range in selection.into_iter().flat_map(|span| span.ranges(n)) {
            for &shift in shifts {
                painter.rect_filled(
                    Rect::from_min_max(
                        Pos2::new(x_of(range.start as f64 + shift), sequence_top),
                        Pos2::new(x_of(range.end as f64 + shift), end_y),
                    ),
                    egui::CornerRadius::ZERO,
                    selection_bg,
                );
            }
        }

        draw_marks(sequence_top, end_y);

        let enzymes = &*ENZYMES;

        let site_fill = accent.gamma_multiply(0.30);

        for site in &derived.digest.sites {
            if !view.site_visible(derived, site.enzyme, enzymes[site.enzyme].specific_len()) {
                continue;
            }

            for &shift in shifts {
                let x0 = x_of(site.start as f64 + shift);

                let x1 = x_of((site.start + site.len) as f64 + shift);

                if x1 < rect.left() || x0 > rect.right() {
                    continue;
                }

                painter.rect_filled(
                    Rect::from_min_max(Pos2::new(x0, sequence_top), Pos2::new(x1, end_y)),
                    egui::CornerRadius::ZERO,
                    site_fill,
                );
            }
        }

        let mono = FontId::monospace(13.0);

        for unwrapped in first..last {
            let index = if circular { unwrapped % n } else { unwrapped };

            let Some(&raw) = residues.get(index) else {
                continue;
            };

            let base = raw.to_ascii_uppercase();

            let complementary = iupac::complement(base as char, rna) as u8;

            let shown_complement = if raw.is_ascii_lowercase() {
                complementary.to_ascii_lowercase()
            } else {
                complementary
            };

            let center_x = (x_of(unwrapped as f64) + x_of((unwrapped + 1) as f64)) / 2.0;

            painter.text(
                Pos2::new(center_x, sequence_top + SEQ_ROW / 2.0),
                Align2::CENTER_CENTER,
                (raw as char).to_string(),
                mono.clone(),
                base_color(base, &p),
            );

            painter.text(
                Pos2::new(center_x, bottom_y + SEQ_ROW / 2.0),
                Align2::CENTER_CENTER,
                (shown_complement as char).to_string(),
                mono.clone(),
                base_color(complementary, &p),
            );
        }

        let tiny = FontId::proportional(10.0);

        for (x, align, top_label, bottom_label) in [
            (left - 6.0, Align2::RIGHT_CENTER, "5'", "3'"),
            (left + width + 6.0, Align2::LEFT_CENTER, "3'", "5'"),
        ] {
            painter.text(
                Pos2::new(x, sequence_top + SEQ_ROW / 2.0),
                align,
                top_label,
                tiny.clone(),
                weak,
            );

            painter.text(
                Pos2::new(x, bottom_y + SEQ_ROW / 2.0),
                align,
                bottom_label,
                tiny.clone(),
                weak,
            );
        }

        let cut_stroke = Stroke::new(1.5, p.danger);

        for site in &derived.digest.sites {
            if !view.site_visible(derived, site.enzyme, enzymes[site.enzyme].specific_len()) {
                continue;
            }

            for &shift in shifts {
                let top_x = x_of(site.top_cut as f64 + shift);

                let bottom = unwrapped_bottom(site.top_cut, site.bottom_cut, n, circular);

                let bottom_x = x_of(bottom + shift);

                if top_x.max(bottom_x) < rect.left() || top_x.min(bottom_x) > rect.right() {
                    continue;
                }

                painter.line_segment(
                    [
                        Pos2::new(top_x, sequence_top - 2.0),
                        Pos2::new(top_x, bottom_y),
                    ],
                    cut_stroke,
                );

                painter.line_segment(
                    [
                        Pos2::new(bottom_x, bottom_y),
                        Pos2::new(bottom_x, end_y + 2.0),
                    ],
                    cut_stroke,
                );

                if site.top_cut != site.bottom_cut {
                    painter.line_segment(
                        [Pos2::new(top_x, bottom_y), Pos2::new(bottom_x, bottom_y)],
                        cut_stroke,
                    );
                }
            }
        }
    }

    let mut dense: std::collections::HashMap<usize, LaneDensity> = Default::default();

    for (index, feature) in seq.features.iter().enumerate() {
        let lane = feature_lane(derived, index);

        if lane == HIDDEN {
            continue;
        }

        let y0 = lane_y(lane);

        let y1 = y0 + BAND_W;

        let middle_y = (y0 + y1) / 2.0;

        let color = display_color(feature);

        for range in &feature.ranges {
            if range.is_empty() {
                for &shift in shifts {
                    let x = x_of(range.start as f64 + shift);
                    draw_insertion(&painter, Pos2::new(x, y0 - 3.0), Pos2::new(x, y1), color);
                }
                continue;
            }

            for &shift in shifts {
                let x0 = x_of(range.start as f64 + shift);

                let x1 = x_of(range.end as f64 + shift);

                if x1 < rect.left() || x0 > rect.right() {
                    continue;
                }

                if x1 - x0 < DENSE_PX {
                    // Un feature menor que un píxel no se dibuja solo: se acumula por columna.
                    dense
                        .entry(lane)
                        .or_insert_with(|| LaneDensity::new(left, width))
                        .add(x0, x1, color);
                    continue;
                }

                let tip = ((y1 - y0) / 2.0).min(x1 - x0);

                let point = Pos2::new;

                let points = match feature.strand {
                    Strand::Forward if tip > 0.0 && Some(range.end) == feature.head(seq.len()) => {
                        vec![
                            point(x0, y0),
                            point(x1 - tip, y0),
                            point(x1, middle_y),
                            point(x1 - tip, y1),
                            point(x0, y1),
                        ]
                    }

                    Strand::Reverse
                        if tip > 0.0 && Some(range.start) == feature.head(seq.len()) =>
                    {
                        vec![
                            point(x0 + tip, y0),
                            point(x1, y0),
                            point(x1, y1),
                            point(x0 + tip, y1),
                            point(x0, middle_y),
                        ]
                    }

                    _ => vec![point(x0, y0), point(x1, y0), point(x1, y1), point(x0, y1)],
                };

                if view.focus_feature == Some(index) {
                    painter.add(Shape::closed_line(
                        points.clone(),
                        Stroke::new(2.0, ui.visuals().strong_text_color()),
                    ));
                }

                painter.add(Shape::convex_polygon(points, color, Stroke::NONE));

                let visible_x0 = x0.max(rect.left());

                let visible_x1 = x1.min(rect.right());

                let label_width = painter
                    .layout_no_wrap(feature.name.clone(), small.clone(), Color32::BLACK)
                    .size()
                    .x;

                if label_width + 6.0 < visible_x1 - visible_x0 - tip {
                    painter.text(
                        Pos2::new(visible_x0 + 3.0, middle_y),
                        Align2::LEFT_CENTER,
                        &feature.name,
                        small.clone(),
                        Color32::from_black_alpha(220),
                    );
                }
            }
        }

        if 3.0 * width / span as f32 >= 14.0 {
            for &shift in shifts {
                let high = visible_start + span - shift;

                if high <= 0.0 {
                    continue;
                }

                let lo = (visible_start - shift).max(0.0) as usize;

                let hi = (high.ceil() as usize + 1).min(n);

                let center_of = |position: usize| x_of(position as f64 + shift + 0.5);

                draw_codon_letters(
                    &painter,
                    feature,
                    lo,
                    hi,
                    CodonStyle {
                        cx_of: &center_of,
                        ym: middle_y,
                        half_h: BAND_W / 2.0,
                        font: &small,
                        cw: width / span as f32,
                    },
                );
            }
        }
    }

    for (lane, density) in &dense {
        let y0 = lane_y(*lane);
        density.paint(&painter, y0 + 3.0, y0 + BAND_W - 3.0);
    }

    if let Some((index, ranges)) = view.feature_ui.drag_preview() {
        let lane = feature_lane(derived, index);

        if lane != HIDDEN {
            let y0 = lane_y(lane);
            let y1 = y0 + BAND_W;
            let preview = Color32::from_rgba_unmultiplied(accent.r(), accent.g(), accent.b(), 110);

            for range in ranges {
                if range.start >= range.end {
                    continue;
                }

                for &shift in shifts {
                    let x0 = x_of(range.start as f64 + shift);
                    let x1 = x_of(range.end as f64 + shift).max(x0 + 2.0);

                    if x1 < rect.left() || x0 > rect.right() {
                        continue;
                    }

                    let preview_rect = Rect::from_min_max(
                        Pos2::new(x0.max(rect.left()), y0),
                        Pos2::new(x1.min(rect.right()), y1),
                    );

                    painter.rect_filled(preview_rect, egui::CornerRadius::same(2), preview);
                    painter.rect_stroke(
                        preview_rect,
                        egui::CornerRadius::same(2),
                        Stroke::new(1.0, accent),
                        egui::StrokeKind::Inside,
                    );
                }
            }
        }
    }

    if view.feature_ui.common.show_on_map {
        let y = (features_top - 8.0).max(rect.top() + 2.0);

        for hit in &derived.common_feature_matches {
            let color = common_features::match_color(&hit.entry.feature_type);

            for range in &hit.ranges {
                if range.start >= range.end {
                    continue;
                }

                for &shift in shifts {
                    let x0 = x_of(range.start as f64 + shift);
                    let x1 = x_of(range.end as f64 + shift).max(x0 + 2.0);

                    if x1 < rect.left() || x0 > rect.right() {
                        continue;
                    }

                    let left = x0.max(rect.left());
                    let right = x1.min(rect.right());
                    let stroke = Stroke::new(2.0, color);

                    painter.line_segment([Pos2::new(left, y), Pos2::new(right, y)], stroke);
                    painter.line_segment([Pos2::new(left, y), Pos2::new(left, y + 5.0)], stroke);
                    painter.line_segment([Pos2::new(right, y), Pos2::new(right, y + 5.0)], stroke);
                }
            }
        }
    }

    let visible: Vec<usize> = (0..derived.digest.sites.len())
        .filter(|&index| {
            let site = &derived.digest.sites[index];
            view.site_visible(derived, site.enzyme, ENZYMES[site.enzyme].specific_len())
                && shifts.iter().any(|&shift| {
                    let x = x_of(site.top_cut as f64 + shift);
                    x >= rect.left() && x <= rect.right()
                })
        })
        .collect();

    // Marca para todos los cortes; si son muchos, una por columna de píxel.
    let thin = visible.len() > MAX_LABELS;
    let mut columns = std::collections::HashSet::new();
    for &index in &visible {
        for &shift in shifts {
            let x = x_of(derived.digest.sites[index].top_cut as f64 + shift);
            if x >= rect.left() && x <= rect.right() && (!thin || columns.insert(x.round() as i32))
            {
                painter.line_segment(
                    [Pos2::new(x, bar_y - 7.0), Pos2::new(x, bar_y + 7.0)],
                    Stroke::new(1.5, accent),
                );
            }
        }
    }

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

    for site_index in label_candidates(&visible, &derived.digest, MAX_LABELS) {
        let site = &derived.digest.sites[site_index];
        let text = cut_label(enzymes[site.enzyme].name, site.top_cut, n);

        for &shift in shifts {
            let x = x_of(site.top_cut as f64 + shift);

            if x < rect.left() || x > rect.right() {
                continue;
            }

            items.push(Item {
                x,
                text: text.clone(),
                site: site_index,
            });
        }
    }

    items.sort_by(|a, b| b.x.total_cmp(&a.x));

    let row_height = 18.0;

    let too_long = seq.len() > RESTRICTION_LIMIT && view.layers.restriction;

    let head = if too_long || visible.len() > MAX_LABELS {
        row_height
    } else {
        0.0
    };

    let max_rows = (((bar_y - 30.0 - rect.top() - 10.0 - head) / row_height).floor() as isize)
        .clamp(1, 14) as usize;

    let mut placed: Vec<Placed> = Vec::new();

    for item in &items {
        let size = painter
            .layout_no_wrap(item.text.clone(), font.clone(), text_color)
            .size();

        let label_width = size.x + 6.0;

        let (a, b) = if item.x + 2.0 + label_width <= rect.right() - 4.0 {
            (item.x + 2.0, item.x + 2.0 + label_width)
        } else {
            (item.x - 2.0 - label_width, item.x - 2.0)
        };

        let fits = |row: usize| {
            placed.iter().all(|other| {
                if other.row == row && a < other.b + 4.0 && other.a < b + 4.0 {
                    return false;
                }

                if other.row < row && other.a - 0.5 < item.x && item.x < other.b + 2.0 {
                    return false;
                }

                if other.row > row && a - 0.5 < other.x && other.x < b + 2.0 {
                    return false;
                }

                true
            })
        };

        if let Some(row) = (0..max_rows).find(|&row| fits(row)) {
            placed.push(Placed {
                x: item.x,
                a,
                b,
                row,
                text: item.text.clone(),
                site: item.site,
                size,
            });
        }
    }

    if too_long {
        notice(&painter, rect, restriction_off_text(), weak);
    } else if visible.len() > MAX_LABELS {
        notice(
            &painter,
            rect,
            cuts_labelled_text(placed.len(), visible.len()),
            weak,
        );
    }

    for label in &placed {
        let y = bar_y - 30.0 - label.row as f32 * row_height;

        painter.line_segment(
            [Pos2::new(label.x, bar_y - 7.0), Pos2::new(label.x, y)],
            Stroke::new(1.0, accent),
        );
    }

    let mut label_rects: Vec<(Rect, usize)> = Vec::new();

    for label in &placed {
        let y = bar_y - 30.0 - label.row as f32 * row_height;

        let text_rect =
            Rect::from_min_size(Pos2::new(label.a + 3.0, y - label.size.y / 2.0), label.size);

        let site = &derived.digest.sites[label.site];

        let selected = selection == Some(site.span());

        let look = label_look(
            derived.digest.block(site, seq.methylation),
            accent,
            p.fg_muted,
        );

        let color = if selected {
            painter.rect_filled(
                text_rect.expand2(vec2(4.0, 1.0)),
                egui::CornerRadius::same(4),
                accent,
            );

            Color32::WHITE
        } else {
            painter.rect_filled(
                text_rect.expand2(vec2(3.0, 1.0)),
                egui::CornerRadius::same(3),
                panel_bg,
            );

            look.0
        };

        painter.text(
            Pos2::new(label.a + 3.0, y),
            Align2::LEFT_CENTER,
            &label.text,
            font.clone(),
            color,
        );

        if let Some(reason) = look.1 {
            ui.interact(
                text_rect,
                ui.scope_id().with(("site_reason", label.site)),
                Sense::hover(),
            )
            .on_hover_text(reason);
        }

        label_rects.push((text_rect, label.site));
    }

    painter.text(
        Pos2::new(rect.center().x, rect.bottom() - 22.0),
        Align2::CENTER_CENTER,
        format!("{}  ·  {} {}", seq.name, n, seq.kind.unit(),),
        FontId::proportional(15.0),
        text_color,
    );

    if view.zoom > 1.001 {
        painter.text(
            Pos2::new(rect.right() - 10.0, rect.top() + 8.0),
            Align2::RIGHT_TOP,
            format!("{:.1}×", view.zoom),
            small.clone(),
            weak,
        );

        let track = Rect::from_min_size(Pos2::new(left, rect.bottom() - 10.0), vec2(width, 6.0));

        painter.rect_filled(track, 3.0, weak.gamma_multiply(0.25));

        let thumb_width = (width as f64 * span / n_f).max(14.0) as f32;

        let thumb_x =
            (left + (width as f64 * visible_start / n_f) as f32).min(left + width - thumb_width);

        painter.rect_filled(
            Rect::from_min_size(Pos2::new(thumb_x, track.top()), vec2(thumb_width, 6.0)),
            3.0,
            weak,
        );

        let track_response = ui.interact(
            track.expand2(vec2(0.0, 5.0)),
            ui.scope_id().with("map_track"),
            Sense::click_and_drag(),
        );

        if track_response.dragged() {
            view.view_start += (track_response.drag_delta().x / width) as f64 * n_f;
        } else if track_response.clicked()
            && let Some(position) = track_response.interact_pointer_pos()
        {
            view.view_start = ((position.x - left) / width) as f64 * n_f - span / 2.0;
        }
    }

    map_pointer(
        &response,
        view,
        seq,
        derived,
        n,
        false,
        |position| base_at(position.x).min(n - 1),
        |position, index| {
            let lane = feature_lane(derived, index);
            lane != HIDDEN && position.y >= lane_y(lane) && position.y <= lane_y(lane) + BAND_W
        },
        |position, at| {
            shifts
                .iter()
                .any(|&shift| (position.x - x_of(at as f64 + shift)).abs() <= INSERTION_REACH)
        },
        |position| {
            label_rects
                .iter()
                .find(|(rect, _)| rect.contains(position))
                .map(|(_, index)| derived.digest.sites[*index].span())
        },
        |position, base| {
            (show_bases && position.y >= sequence_top && position.y <= sequence_top + 2.0 * SEQ_ROW)
                .then_some((base, base))
        },
    );
}

/// Sitios (índices, en orden de posición) que se rotulan cuando no caben `cap`:
/// primero las enzimas que menos cortan.
fn label_candidates(visible: &[usize], digest: &Digest, cap: usize) -> Vec<usize> {
    let mut chosen = visible.to_vec();
    if chosen.len() > cap {
        chosen.select_nth_unstable_by_key(cap, |&i| (digest.counts[digest.sites[i].enzyme], i));
        chosen.truncate(cap);
        chosen.sort_unstable();
    }
    chosen
}

/// Corte inferior a menos de media vuelta del superior, para no cruzar toda la vista.
fn unwrapped_bottom(top: usize, bottom: usize, n: usize, circular: bool) -> f64 {
    let (t, b, n) = (top as f64, bottom as f64, n as f64);
    if circular && b - t > n / 2.0 {
        b - n
    } else if circular && t - b > n / 2.0 {
        b + n
    } else {
        b
    }
}

fn cuts_labelled_text(labelled: usize, total: usize) -> String {
    trf!(
        "{} of {} cuts labelled; zoom in or filter the enzymes",
        "{} de {} cortes rotulados; amplía o filtra las enzimas",
        labelled,
        total
    )
}

fn notice(painter: &egui::Painter, rect: Rect, text: String, color: Color32) {
    painter.text(
        rect.left_top() + vec2(10.0, 8.0),
        Align2::LEFT_TOP,
        text,
        FontId::proportional(12.0),
        color,
    );
}

// ---------- Mapa circular ----------

struct EnzLabel {
    theta: f32,
    text: String,
    site: usize,
    right: bool,
    y: f32,
    rect: Rect,
}

fn ang(position: usize, len: usize) -> f32 {
    -FRAC_PI_2 + TAU * position as f32 / len as f32
}

fn pt(center: Pos2, radius: f32, angle: f32) -> Pos2 {
    center + vec2(angle.cos(), angle.sin()) * radius
}

fn arc(center: Pos2, radius: f32, start: f32, end: f32) -> Vec<Pos2> {
    let steps = (((end - start).abs() / 0.03).ceil() as usize).max(2);

    (0..=steps)
        .map(|index| {
            pt(
                center,
                radius,
                start + (end - start) * index as f32 / steps as f32,
            )
        })
        .collect()
}

fn pos_of(center: Pos2, position: Pos2, len: usize) -> usize {
    let delta = position - center;

    let angle = (delta.y.atan2(delta.x) + FRAC_PI_2).rem_euclid(TAU);

    ((angle / TAU * len as f32) as usize).min(len - 1)
}

/// Whether `position` is within reach of the boundary `at`, measured along the
/// circle through the pointer (pixels, so it works at any sequence length).
fn near_angle(center: Pos2, position: Pos2, at: usize, len: usize) -> bool {
    let radius = (position - center).length();
    pt(center, radius, ang(at, len)).distance(position) <= INSERTION_REACH
}

fn tangent(theta: f32) -> f32 {
    if theta.sin() <= 0.0 {
        theta + FRAC_PI_2
    } else {
        theta - FRAC_PI_2
    }
}

fn rotated_text(
    painter: &Painter,
    center: Pos2,
    text: &str,
    font: FontId,
    color: Color32,
    angle: f32,
) {
    let galley = painter.layout_no_wrap(text.to_owned(), font, color);

    let half = galley.size() * 0.5;

    let (sin, cos) = angle.sin_cos();

    let offset = vec2(half.x * cos - half.y * sin, half.x * sin + half.y * cos);

    painter.add(egui::epaint::TextShape::new(center - offset, galley, color).with_angle(angle));
}

/// Labels longer than this arc (rad) are curved glyph by glyph; shorter ones stay straight.
const CURVED_LABEL_MIN_ARC: f32 = 0.25;
/// Curved labels per frame; each glyph is its own galley, so this bounds the cost.
const MAX_CURVED_LABELS: usize = 150;

/// Angle of each glyph centre for glyph centres `advances` px from the text start,
/// the text starting at angle `start` and running clockwise at `radius`.
fn glyph_angles(advances: &[f32], radius: f32, start: f32) -> Vec<f32> {
    advances.iter().map(|x| start + x / radius).collect()
}

/// Like `glyph_angles` for text of `width` px centred on angle `mid`; on the
/// bottom half the text reads counter-clockwise, so the glyph order reverses.
fn label_angles(advances: &[f32], width: f32, radius: f32, mid: f32) -> Vec<f32> {
    let start = mid - width / (2.0 * radius);
    if mid.sin() <= 0.0 {
        glyph_angles(advances, radius, start)
    } else {
        let flipped: Vec<f32> = advances.iter().map(|x| width - x).collect();
        glyph_angles(&flipped, radius, start)
    }
}

/// Paints `text` along the arc `start..end`, one rotated galley per glyph.
/// Returns false (painting nothing) when it does not fit on the arc.
fn arc_text(
    painter: &Painter,
    center: Pos2,
    radius: f32,
    start: f32,
    end: f32,
    text: &str,
    font: FontId,
    color: Color32,
) -> bool {
    let galley = painter.layout_no_wrap(text.to_owned(), font.clone(), color);
    let Some(row) = galley.rows.first() else {
        return false;
    };
    let width = galley.size().x;
    if width > (end - start).abs() * radius {
        return false;
    }
    let centres: Vec<f32> = row
        .glyphs
        .iter()
        .map(|g| g.pos.x + g.advance_width * 0.5)
        .collect();
    let mid = (start + end) / 2.0;
    let turn = tangent(mid) - mid;
    for (glyph, theta) in row
        .glyphs
        .iter()
        .zip(label_angles(&centres, width, radius, mid))
    {
        if !glyph.chr.is_whitespace() {
            rotated_text(
                painter,
                pt(center, radius, theta),
                &glyph.chr.to_string(),
                font.clone(),
                color,
                theta + turn,
            );
        }
    }
    true
}

fn spread(positions: &mut [f32], gap: f32, min: f32, max: f32) {
    let count = positions.len();

    for index in 0..count {
        let low = if index == 0 {
            min
        } else {
            positions[index - 1] + gap
        };

        if positions[index] < low {
            positions[index] = low;
        }
    }

    for index in (0..count).rev() {
        let high = if index == count - 1 {
            max
        } else {
            positions[index + 1] - gap
        };

        if positions[index] > high {
            positions[index] = high;
        }
    }
}

fn show_circular(
    ui: &mut egui::Ui,
    seq: &Sequence,
    view: &mut SeqViewState,
    derived: &DocumentDerived,
    marks: &Marks,
) {
    let n = seq.len();

    let (rect, response) = ui.allocate_exact_size(ui.available_size(), Sense::click_and_drag());
    ui.data_mut(|data| data.insert_temp(map_rect_id(), rect));

    // Accessibility: clickable map for pan/zoom
    feature_keys(ui.ctx(), &response, seq, derived, view);
    response.widget_info(|| {
        egui::WidgetInfo::labeled(egui::Role::Canvas, true, map_summary(seq, derived, view))
    });

    let painter = ui.painter_at(rect);

    let center = rect.center();

    if response.hovered() {
        let factor =
            ui.input(|input| (input.smooth_scroll_delta.y * 0.004).exp() * input.zoom_delta());

        if factor > 1.001 {
            let base = ui
                .input(|input| input.pointer.hover_pos())
                .map_or(0, |position| pos_of(center, position, n));

            view.zoom = factor.max(1.15);

            view.view_start = base as f64 - n as f64 / view.zoom as f64 / 2.0;

            ui.ctx().request_repaint();
        }
    }

    let p = palette(ui);
    // The 60 px floor yields to the view size, so side panels never clip the circle.
    let radius = ((rect.width() * 0.5 - 170.0).min(rect.height() * 0.5 - 50.0))
        .max(60.0)
        .min((rect.size().min_elem() * 0.5 - 30.0).max(20.0));

    let text_color = ui.visuals().text_color();

    let weak = ui.visuals().weak_text_color();

    let selection_bg = ui.visuals().selection.bg_fill;

    let accent = p.accent;

    let small = FontId::proportional(10.0);

    // Con muchos carriles (p. ej. fago lambda) las bandas se estrechan para dejar libre
    // el 30 % interior; si no, los carriles internos colapsarían hacia el centro.
    let band_scale = ((radius - 12.0) * 0.7
        / (derived.n_lanes.max(1) as f32 * (BAND_W + BAND_GAP)))
        .clamp(0.25, 1.0);
    let band_w = BAND_W * band_scale;
    let band_gap = BAND_GAP * band_scale;
    let lane_radius =
        |lane: usize| radius - 12.0 - lane as f32 * (band_w + band_gap) - band_w / 2.0;

    let selection = view.selection(n);

    for range in selection.into_iter().flat_map(|span| span.ranges(n)) {
        painter.add(Shape::line(
            arc(center, radius, ang(range.start, n), ang(range.end, n)),
            Stroke::new(10.0, selection_bg),
        ));
    }

    let hit_bg = Color32::from_rgba_premultiplied(255, 200, 0, 90);

    for (start, end) in marks.overlapping(0, n).take(3000) {
        painter.add(Shape::line(
            arc(center, radius, ang(start, n), ang(end, n)),
            Stroke::new(10.0, hit_bg),
        ));
    }

    painter.circle_stroke(center, radius, Stroke::new(2.5, text_color));

    let step = nice_step(n).max(1);

    let mut tick = 0;

    while tick < n {
        let theta = ang(tick, n);

        let tick_len = if tick == 0 { 10.0 } else { 5.0 };

        painter.line_segment(
            [
                pt(center, radius, theta),
                pt(center, radius + tick_len, theta),
            ],
            Stroke::new(1.5, text_color),
        );

        if tick > 0 {
            rotated_text(
                &painter,
                pt(center, radius + 17.0, theta),
                &tick.to_string(),
                small.clone(),
                weak,
                tangent(theta),
            );
        }

        tick += step;
    }

    let mut curved = 0;

    for (index, feature) in seq.features.iter().enumerate() {
        let lane = feature_lane(derived, index);

        if lane == HIDDEN {
            continue;
        }

        let middle_radius = lane_radius(lane);

        let color = display_color(feature);

        for range in &feature.ranges {
            if range.is_empty() {
                let theta = ang(range.start, n);
                draw_insertion(
                    &painter,
                    pt(center, middle_radius + band_w / 2.0 + 3.0, theta),
                    pt(center, middle_radius - band_w / 2.0, theta),
                    color,
                );
                continue;
            }

            let start = ang(range.start, n);

            let end = ang(range.end, n);

            let tip = (band_w / middle_radius).min((end - start) * 0.6);

            let forward_head = tip > 0.0
                && feature.strand == Strand::Forward
                && Some(range.end) == feature.head(n);

            let reverse_head = tip > 0.0
                && feature.strand == Strand::Reverse
                && Some(range.start) == feature.head(n);

            let (body_start, body_end) = if forward_head {
                (start, end - tip)
            } else if reverse_head {
                (start + tip, end)
            } else {
                (start, end)
            };

            if (end - start) * middle_radius < DENSE_PX {
                // Subpíxel: un trazo radial de 1 px en vez de un arco degenerado.
                painter.line_segment(
                    [
                        pt(center, middle_radius - band_w / 2.0 + 3.0, start),
                        pt(center, middle_radius + band_w / 2.0 - 3.0, start),
                    ],
                    Stroke::new(1.0, color),
                );
                continue;
            }

            painter.add(Shape::line(
                arc(center, middle_radius, body_start, body_end),
                Stroke::new(band_w, color),
            ));

            if view.focus_feature == Some(index) {
                let ring = Stroke::new(2.0, ui.visuals().strong_text_color());
                for radius in [middle_radius - band_w / 2.0, middle_radius + band_w / 2.0] {
                    painter.add(Shape::line(arc(center, radius, start, end), ring));
                }
            }

            let head = |base: f32, tip_angle: f32| {
                Shape::convex_polygon(
                    vec![
                        pt(center, middle_radius + band_w / 2.0 + 2.0, base),
                        pt(center, middle_radius, tip_angle),
                        pt(center, middle_radius - band_w / 2.0 - 2.0, base),
                    ],
                    color,
                    Stroke::NONE,
                )
            };

            if forward_head {
                painter.add(head(end - tip, end));
            }

            if reverse_head {
                painter.add(head(start + tip, start));
            }

            let label_width = painter
                .layout_no_wrap(feature.name.clone(), small.clone(), Color32::BLACK)
                .size()
                .x;

            if label_width + 6.0 < (body_end - body_start).abs() * middle_radius {
                let middle = (body_start + body_end) / 2.0;

                let label_color = Color32::from_black_alpha(220);
                let wide = (body_end - body_start).abs() > CURVED_LABEL_MIN_ARC;
                if wide
                    && curved < MAX_CURVED_LABELS
                    && arc_text(
                        &painter,
                        center,
                        middle_radius,
                        body_start,
                        body_end,
                        &feature.name,
                        small.clone(),
                        label_color,
                    )
                {
                    curved += 1;
                } else {
                    rotated_text(
                        &painter,
                        pt(center, middle_radius, middle),
                        &feature.name,
                        small.clone(),
                        label_color,
                        tangent(middle),
                    );
                }
            }
        }
    }

    if let Some((index, ranges)) = view.feature_ui.drag_preview() {
        let lane = feature_lane(derived, index);

        if lane != HIDDEN {
            let radius = lane_radius(lane);
            let preview = Color32::from_rgba_unmultiplied(accent.r(), accent.g(), accent.b(), 110);

            for range in ranges {
                if range.start >= range.end {
                    continue;
                }

                painter.add(Shape::line(
                    arc(center, radius, ang(range.start, n), ang(range.end, n)),
                    Stroke::new(band_w, preview),
                ));
            }
        }
    }

    if view.feature_ui.common.show_on_map {
        let match_radius = (radius - 4.0).max(1.0);

        for hit in &derived.common_feature_matches {
            let color = common_features::match_color(&hit.entry.feature_type);

            for range in &hit.ranges {
                if range.start >= range.end {
                    continue;
                }

                painter.add(Shape::line(
                    arc(center, match_radius, ang(range.start, n), ang(range.end, n)),
                    Stroke::new(4.0, color),
                ));
            }
        }
    }

    // El título solo si cabe dentro de las bandas; la cabecera ya da el nombre.
    let free_radius = radius - 12.0 - derived.n_lanes as f32 * (band_w + band_gap);
    let name = painter.layout_no_wrap(seq.name.clone(), FontId::proportional(20.0), text_color);
    if name.size().x / 2.0 <= free_radius {
        painter.galley(
            center - vec2(name.size().x / 2.0, 10.0 + name.size().y / 2.0),
            name,
            text_color,
        );

        painter.text(
            center + vec2(0.0, 14.0),
            Align2::CENTER_CENTER,
            format!("{} {}", n, seq.kind.unit(),),
            FontId::proportional(13.0),
            weak,
        );
    }

    let enzymes = &*ENZYMES;

    let visible: Vec<usize> = (0..derived.digest.sites.len())
        .filter(|&index| {
            let site = &derived.digest.sites[index];
            view.site_visible(derived, site.enzyme, enzymes[site.enzyme].specific_len())
        })
        .collect();

    // Rótulos que caben a cada lado sin salirse del lienzo (filas de 17 px); si sobran
    // cortes, el aviso ocupa la primera franja.
    let rows = |head: f32| {
        (((rect.height() - 20.0 - head) / 17.0).max(0.0) as usize + 1).min(MAX_LABELS / 2)
    };
    let right_count = visible
        .iter()
        .filter(|&&index| ang(derived.digest.sites[index].top_cut, n).cos() >= 0.0)
        .count();
    let too_long = seq.len() > RESTRICTION_LIMIT && view.layers.restriction;
    let overflows = right_count.max(visible.len() - right_count) > rows(0.0);
    let head = if overflows || too_long { 18.0 } else { 0.0 };
    let cap = rows(head);
    let mut labels: Vec<EnzLabel> = Vec::new();

    for right_side in [true, false] {
        let side: Vec<usize> = visible
            .iter()
            .copied()
            .filter(|&index| {
                (ang(derived.digest.sites[index].top_cut, n).cos() >= 0.0) == right_side
            })
            .collect();

        for index in label_candidates(&side, &derived.digest, cap) {
            let site = &derived.digest.sites[index];
            let theta = ang(site.top_cut, n);

            labels.push(EnzLabel {
                theta,
                text: cut_label(enzymes[site.enzyme].name, site.top_cut, n),
                site: index,
                right: right_side,
                y: center.y + (radius + 34.0) * theta.sin(),
                rect: Rect::NOTHING,
            });
        }
    }

    let capped = labels.len() < visible.len();

    let font = FontId::proportional(13.0);

    let widest_label = labels
        .iter()
        .map(|label| {
            painter
                .layout_no_wrap(label.text.clone(), font.clone(), text_color)
                .size()
                .x
        })
        .fold(0.0, f32::max);

    // Cut labels are worse than none; the sites stay in the Enzymes view.
    if rect.width() * 0.5 < radius + widest_label + 24.0 {
        labels.clear();
    }

    // Marca radial corta (una por píxel) para los cortes que se quedan sin rótulo.
    if capped {
        let labelled: std::collections::HashSet<usize> =
            labels.iter().map(|label| label.site).collect();
        let mut pixels = std::collections::HashSet::new();
        for &index in visible.iter().filter(|&i| !labelled.contains(i)) {
            let theta = ang(derived.digest.sites[index].top_cut, n);
            if pixels.insert((theta * radius).round() as i32) {
                painter.line_segment(
                    [pt(center, radius, theta), pt(center, radius + 6.0, theta)],
                    Stroke::new(1.0, accent),
                );
            }
        }
    }

    if too_long {
        notice(&painter, rect, restriction_off_text(), weak);
    } else if capped {
        notice(
            &painter,
            rect,
            cuts_labelled_text(labels.len(), visible.len()),
            weak,
        );
    }

    let label_offset =
        (radius + 60.0).min((rect.width() * 0.5 - widest_label - 8.0).max(radius + 16.0));

    for right_side in [true, false] {
        let mut indices: Vec<usize> = (0..labels.len())
            .filter(|&index| labels[index].right == right_side)
            .collect();

        indices.sort_by(|&a, &b| labels[a].y.total_cmp(&labels[b].y));

        let mut positions: Vec<f32> = indices.iter().map(|&index| labels[index].y).collect();

        spread(
            &mut positions,
            17.0,
            rect.top() + 12.0 + head,
            rect.bottom() - 12.0,
        );

        let label_x = center.x
            + if right_side {
                label_offset
            } else {
                -label_offset
            };

        for (position_index, &index) in indices.iter().enumerate() {
            labels[index].y = positions[position_index];

            let label = &labels[index];

            let site = &derived.digest.sites[label.site];

            let selected = selection == Some(site.span());

            let look = label_look(
                derived.digest.block(site, seq.methylation),
                accent,
                p.fg_muted,
            );

            let size = painter
                .layout_no_wrap(label.text.clone(), font.clone(), text_color)
                .size();

            let origin = Pos2::new(
                if right_side {
                    label_x
                } else {
                    label_x - size.x
                },
                label.y - size.y / 2.0,
            );

            let text_rect = Rect::from_min_size(origin, size);

            let edge = Pos2::new(label_x + if right_side { -4.0 } else { 4.0 }, label.y);

            painter.add(Shape::line(
                vec![
                    pt(center, radius, label.theta),
                    pt(center, radius + 26.0, label.theta),
                    edge,
                ],
                Stroke::new(1.0, accent),
            ));

            let color = if selected {
                painter.rect_filled(
                    text_rect.expand2(vec2(4.0, 1.0)),
                    egui::CornerRadius::same(4),
                    accent,
                );

                Color32::WHITE
            } else {
                look.0
            };

            painter.text(
                Pos2::new(label_x, label.y),
                if right_side {
                    Align2::LEFT_CENTER
                } else {
                    Align2::RIGHT_CENTER
                },
                &label.text,
                font.clone(),
                color,
            );

            if let Some(reason) = look.1 {
                ui.interact(
                    text_rect,
                    ui.scope_id().with(("site_reason", label.site)),
                    Sense::hover(),
                )
                .on_hover_text(reason);
            }

            labels[index].rect = text_rect;
        }
    }

    map_pointer(
        &response,
        view,
        seq,
        derived,
        n,
        true,
        |position| pos_of(center, position, n),
        |position, index| {
            let lane = feature_lane(derived, index);
            lane != HIDDEN
                && ((position - center).length() - lane_radius(lane)).abs() <= band_w / 2.0 + 3.0
        },
        |position, at| near_angle(center, position, at, n),
        |position| {
            labels
                .iter()
                .find(|label| label.rect.contains(position))
                .map(|label| derived.digest.sites[label.site].span())
        },
        |_, _| None,
    );
}

/// Colour del rótulo de un sitio y motivo (hover): bloqueado en gris, dañado atenuado.
fn label_look(
    block: Option<(Methylase, Effect)>,
    accent: Color32,
    muted: Color32,
) -> (Color32, Option<String>) {
    let color = match block {
        Some((_, Effect::Blocked)) => muted,
        Some((_, Effect::Impaired)) => accent.gamma_multiply(0.55),
        _ => accent,
    };
    (color, methylation::reason(block))
}

/// Visible features (index into `seq.features`) ordered by start.
fn focus_order(seq: &Sequence, derived: &DocumentDerived) -> Vec<usize> {
    let mut order: Vec<usize> = (0..seq.features.len())
        .filter(|&index| feature_lane(derived, index) != HIDDEN)
        .collect();
    order.sort_by_key(|&index| seq.features[index].start());
    order
}

/// Alt+arrows walk the features, Enter selects (as a click does), Esc clears.
/// Gated on the canvas having focus, not on `keyboard_taken`: a focused canvas
/// makes `egui_wants_keyboard_input` true, and a TextEdit cannot share its focus.
fn feature_keys(
    ctx: &egui::Context,
    response: &egui::Response,
    seq: &Sequence,
    derived: &DocumentDerived,
    view: &mut SeqViewState,
) {
    let order = focus_order(seq, derived);
    if view
        .focus_feature
        .is_some_and(|index| !order.contains(&index))
    {
        view.focus_feature = None;
    }
    if !response.has_focus() || shortcuts::modal_open(ctx) || order.is_empty() {
        return;
    }
    if view.focus_feature.is_some() {
        // Without this egui drops the focus on Esc before we see the key.
        ctx.memory_mut(|memory| {
            memory.set_focus_lock_filter(
                response.id,
                egui::EventFilter {
                    escape: true,
                    ..Default::default()
                },
            )
        });
    }
    let current = view
        .focus_feature
        .and_then(|f| order.iter().position(|&i| i == f));
    let (next, prev, enter, esc) = ctx.input_mut(|input| {
        let alt = egui::Modifiers::ALT;
        (
            input.consume_key(alt, egui::Key::ArrowRight),
            input.consume_key(alt, egui::Key::ArrowLeft),
            current.is_some() && input.consume_key(egui::Modifiers::NONE, egui::Key::Enter),
            current.is_some() && input.consume_key(egui::Modifiers::NONE, egui::Key::Escape),
        )
    });
    let count = order.len();
    if next {
        view.focus_feature = Some(order[current.map_or(0, |i| (i + 1) % count)]);
    } else if prev {
        view.focus_feature = Some(order[current.map_or(count - 1, |i| (i + count - 1) % count)]);
    } else if esc {
        view.focus_feature = None;
    } else if enter && let Some(index) = view.focus_feature {
        let feature = &seq.features[index];
        view.select_feature(feature, seq.len());
        view.feature_ui.open_properties_at(Some(index), feature);
    }
}

/// Canvas summary plus, with a focused feature, "feature i of n: name, a–b" (1-based).
fn map_summary(seq: &Sequence, derived: &DocumentDerived, view: &SeqViewState) -> String {
    let mut text = view.canvas_summary(map_label(), seq);
    let order = focus_order(seq, derived);
    if let Some(focus) = view.focus_feature
        && let Some(position) = order.iter().position(|&i| i == focus)
    {
        let feature = &seq.features[focus];
        text.push_str(&trf!(
            ", feature {} of {}: {}, {}–{}",
            ", elemento {} de {}: {}, {}–{}",
            position + 1,
            order.len(),
            feature.name,
            feature.start() + 1,
            feature.end()
        ));
    }
    text
}

fn map_label() -> &'static str {
    tr!(
        "Sequence map (drag to pan, scroll to zoom)",
        "Mapa de secuencia (arrastrar para navegar, rueda para zoom)"
    )
}

#[cfg(test)]
mod tests {
    #[test]
    fn map_x_separates_adjacent_bases_at_250_mb() {
        let start = 250_000_000.0;
        let a = map_x(0.0, 1000.0, start, 100.0, start + 40.0);
        let b = map_x(0.0, 1000.0, start, 100.0, start + 41.0);
        assert_eq!((a, b), (400.0, 410.0));
    }

    use super::*;

    #[test]
    fn arc_text_advances_by_arc_length() {
        let a = glyph_angles(&[0.0, 10.0, 20.0], 100.0, 1.0);
        assert!((a[1] - a[0] - 0.1).abs() < 1e-6 && (a[2] - a[1] - 0.1).abs() < 1e-6);
    }

    #[test]
    fn glyph_angles_reverse_on_the_bottom_half() {
        let adv = [5.0, 15.0, 25.0];
        let top = label_angles(&adv, 30.0, 100.0, -FRAC_PI_2);
        let bottom = label_angles(&adv, 30.0, 100.0, FRAC_PI_2);
        assert!(top[0] < top[1] && top[1] < top[2]);
        assert!(bottom[0] > bottom[1] && bottom[1] > bottom[2]);
        assert!((bottom[1] - FRAC_PI_2).abs() < 1e-6);
    }

    #[test]
    fn circular_label_is_curved() {
        use egui::epaint::Shape;
        let text = "curved label";
        let glyphs = text.chars().filter(|c| !c.is_whitespace()).count();
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(400.0, 400.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui(|ui| {
                let painter = ui.painter().clone();
                let fits = arc_text(
                    &painter,
                    egui::pos2(200.0, 200.0),
                    150.0,
                    -2.0,
                    -1.0,
                    text,
                    FontId::proportional(11.0),
                    Color32::BLACK,
                );
                assert!(fits);
                let shapes = ui.ctx().graphics(|g| {
                    g.get(painter.layer_id()).map_or(0, |list| {
                        list.all_entries()
                            .filter(|s| matches!(s.shape, Shape::Text(_)))
                            .count()
                    })
                });
                assert_eq!(shapes, glyphs);
            });
        harness.run();
    }

    #[test]
    fn lane_density_merges_adjacent_subpixel_features() {
        let mut d = LaneDensity::new(10.0, 100.0);
        d.add(20.1, 20.4, Color32::RED);
        d.add(20.5, 20.9, Color32::RED);
        d.add(30.0, 30.2, Color32::RED);
        assert_eq!(d.cols.iter().flatten().count(), 2);
    }

    #[test]
    fn lane_density_keeps_the_widest_colour() {
        let mut d = LaneDensity::new(0.0, 10.0);
        d.add(3.0, 3.2, Color32::RED);
        d.add(3.1, 3.9, Color32::BLUE);
        d.add(3.5, 3.6, Color32::GREEN);
        assert_eq!(d.cols[3].unwrap().0, Color32::BLUE);
    }

    fn map_shapes(
        residues: String,
        circular: bool,
        zoom: f32,
        view_start: f64,
    ) -> (Vec<egui::epaint::Shape>, Rect) {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = residues;
        if circular {
            seq.topology = Topology::Circular;
        }
        let mut document = crate::ui::seqview::Document::new(seq);
        document.view.filter = crate::ui::settings::EnzymeFilter::All;
        document.view.zoom = zoom;
        document.view.view_start = view_start;
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(600.0, 400.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, document: &mut crate::ui::seqview::Document| {
                    draw(
                        ui,
                        &document.data.sequence,
                        &mut document.view,
                        &document.derived,
                        &Marks::empty(),
                    );
                },
                document,
            );
        harness.run();
        let shapes = harness.output().shapes.iter().map(|c| c.shape.clone());
        let rect = harness
            .ctx
            .data(|data| data.get_temp::<Rect>(map_rect_id()))
            .unwrap();
        (shapes.collect(), rect)
    }

    fn texts(shapes: &[egui::epaint::Shape]) -> Vec<(String, Rect)> {
        shapes
            .iter()
            .filter_map(|shape| match shape {
                egui::epaint::Shape::Text(t) => {
                    Some((t.galley.job.text.clone(), shape.visual_bounding_rect()))
                }
                _ => None,
            })
            .collect()
    }

    /// 200 kb con un EcoRI cada 50 bases.
    fn dense() -> String {
        format!("GAATTC{}", "A".repeat(44)).repeat(4_000)
    }

    #[test]
    fn label_candidates_prefer_rare_cutters() {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = format!("{}ATCGATAAAA", "GAATTCAAAA".repeat(5));
        let digest = Digest::analyse(&seq);
        let all: Vec<usize> = (0..digest.sites.len()).collect();
        let chosen = label_candidates(&all, &digest, 1);
        assert_eq!(chosen.len(), 1);
        let count = |i: usize| digest.counts[digest.sites[i].enzyme];
        assert!(all.iter().all(|&i| count(chosen[0]) <= count(i)));
        assert_eq!(label_candidates(&all, &digest, all.len()), all);
    }

    #[test]
    fn dense_linear_map_marks_the_whole_length() {
        let (shapes, rect) = map_shapes(dense(), false, 1.0, 0.0);
        // El mapa lineal va de left+40 a right-40; las marcas miden 14 px.
        let from = rect.right() - 40.0 - 0.1 * (rect.width() - 80.0);
        let marks = shapes
            .iter()
            .filter(|shape| {
                matches!(shape, egui::epaint::Shape::LineSegment { points, .. }
                    if (points[1].y - points[0].y - 14.0).abs() < 0.1 && points[0].x > from)
            })
            .count();
        assert!(marks > 20, "{marks}");
        assert!(
            texts(&shapes)
                .iter()
                .any(|(t, _)| t.contains("cuts labelled"))
        );
    }

    #[test]
    fn circular_labels_stay_inside_the_canvas() {
        let (shapes, rect) = map_shapes(dense(), true, 1.0, 0.0);
        let texts = texts(&shapes);
        let labels: Vec<_> = texts
            .iter()
            .filter(|(t, _)| t.starts_with("EcoRI ("))
            .collect();
        assert!(!labels.is_empty());
        assert!(
            labels
                .iter()
                .all(|(_, r)| r.top() >= rect.top() - 1.0 && r.bottom() <= rect.bottom() + 1.0)
        );
        assert!(texts.iter().any(|(t, _)| t.contains("cuts labelled")));
    }

    #[test]
    fn cut_across_the_origin_is_not_drawn_across_the_map() {
        assert_eq!(unwrapped_bottom(98, 2, 100, true), 102.0);
        assert_eq!(unwrapped_bottom(2, 98, 100, true), -2.0);
        assert_eq!(unwrapped_bottom(98, 2, 100, false), 2.0);
        // EcoRI empieza 3 bases antes del origen: cortes en 98 y 2.
        let residues = format!("TTC{}GAA", "A".repeat(94));
        let (shapes, rect) = map_shapes(residues, true, 4.0, -10.0);
        let longest = shapes
            .iter()
            .filter_map(|shape| match shape {
                egui::epaint::Shape::LineSegment { points, stroke }
                    if stroke.width == 1.5 && points[0].y == points[1].y =>
                {
                    Some((points[1].x - points[0].x).abs())
                }
                _ => None,
            })
            .fold(0.0, f32::max);
        assert!(longest > 0.0 && longest < rect.width() / 2.0, "{longest}");
    }

    #[test]
    fn map_names_the_size_limit() {
        for circular in [false, true] {
            let residues = "A".repeat(RESTRICTION_LIMIT + 1);
            let (shapes, _) = map_shapes(residues, circular, 1.0, 0.0);
            assert!(
                texts(&shapes)
                    .iter()
                    .any(|(t, _)| *t == restriction_off_text())
            );
        }
    }

    #[test]
    fn circular_insertions_are_hit_by_pixel_distance() {
        let center = Pos2::new(100.0, 100.0);
        // At 100 kb a base spans far less than a pixel.
        let site = pt(center, 80.0, ang(25_000, 100_000));
        let near = |dy: f32| near_angle(center, site + vec2(0.0, dy), 25_000, 100_000);
        assert!(near(0.0) && near(3.5) && !near(6.0));
    }

    #[test]
    fn blocked_site_label_is_greyed() {
        let (accent, muted) = (Color32::RED, Color32::GRAY);
        let look = |b| label_look(b, accent, muted);
        assert_eq!(look(None), (accent, None));
        let (c, why) = look(Some((Methylase::Dam, Effect::Blocked)));
        assert_eq!(c, muted);
        assert!(why.unwrap().contains("Dam"));
        let (c, why) = look(Some((Methylase::Dcm, Effect::Impaired)));
        assert!(c != accent && c != muted && why.is_some());
    }
}

#[cfg(test)]
mod save_tests {
    use super::*;

    #[test]
    fn map_save_messages_follow_the_language() {
        let path = std::path::Path::new("/tmp/m.png");
        assert_eq!(
            map_save_message::<std::io::Error>(path, Some(Ok(()))),
            Ok("Map saved to /tmp/m.png".to_owned())
        );
        assert_eq!(
            map_save_message::<std::io::Error>(path, Some(Err(std::io::Error::other("boom")))),
            Err("Could not save the map: boom".to_owned())
        );
        assert_eq!(
            map_save_message::<std::io::Error>(path, None),
            Err(
                "The whole map must be visible to save it. Enlarge the window and try again."
                    .to_owned()
            )
        );

        crate::i18n::set_lang(crate::i18n::Lang::Es);
        assert_eq!(
            map_save_message::<std::io::Error>(path, Some(Ok(()))),
            Ok("Mapa guardado en /tmp/m.png".to_owned())
        );
        assert_eq!(
            map_save_message::<std::io::Error>(path, None),
            Err("El mapa tiene que verse entero para guardarlo. Amplía la ventana y vuelve a intentarlo.".to_owned())
        );
        crate::i18n::set_lang(crate::i18n::Lang::En);
    }

    #[test]
    fn the_map_canvas_exposes_a_label() {
        use egui_kittest::kittest::Queryable;
        let mut seq = Sequence::new_empty(crate::model::SeqKind::Dna);
        seq.residues = "ACGTACGTAC".repeat(5);
        let document = crate::ui::seqview::Document::new(seq);
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(600.0, 400.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, document: &mut crate::ui::seqview::Document| {
                    let crate::ui::seqview::Document {
                        data,
                        view,
                        derived,
                        ..
                    } = document;
                    show(
                        ui,
                        &data.sequence,
                        view,
                        derived,
                        &Marks::empty(),
                        &[],
                        &data.reaction,
                        &[],
                    );
                },
                document,
            );
        harness.run();
        assert!(harness.query_by_label_contains("Sequence map").is_some());
    }
}

#[cfg(test)]
mod feature_nav_tests {
    use super::*;
    use crate::ui::seqview::Document;
    use egui_kittest::kittest::{NodeT, Queryable};

    fn feature(name: &str, range: std::ops::Range<usize>) -> crate::model::Feature {
        crate::model::Feature {
            name: name.to_owned(),
            kind: "gene".to_owned(),
            strand: Strand::Forward,
            ranges: vec![range],
            qualifiers: Vec::new(),
        }
    }

    fn harness(circular: bool) -> egui_kittest::Harness<'static, Document> {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "ACGTACGTAC".repeat(10);
        if circular {
            seq.topology = Topology::Circular;
        }
        // Out of order on purpose: navigation follows the start, not the list.
        seq.features = vec![
            feature("beta", 40..50),
            feature("alpha", 5..15),
            feature("gamma", 70..90),
        ];
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(600.0, 400.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, document: &mut Document| {
                    let Document {
                        data,
                        view,
                        derived,
                        ..
                    } = document;
                    show(
                        ui,
                        &data.sequence,
                        view,
                        derived,
                        &Marks::empty(),
                        &[],
                        &data.reaction,
                        &[],
                    );
                },
                Document::new(seq),
            );
        harness.run();
        harness.get_by_label_contains("Sequence map").focus();
        harness.run();
        harness
    }

    fn alt(harness: &mut egui_kittest::Harness<'static, Document>, key: egui::Key) {
        harness.key_press_modifiers(egui::Modifiers::ALT, key);
        harness.run();
    }

    fn focused(harness: &egui_kittest::Harness<'static, Document>) -> Option<usize> {
        harness.state().view.focus_feature
    }

    #[test]
    fn alt_arrow_walks_the_features_of_the_map() {
        for circular in [false, true] {
            let mut h = harness(circular);
            assert_eq!(focused(&h), None);
            alt(&mut h, egui::Key::ArrowRight);
            assert_eq!(focused(&h), Some(1), "alpha starts first");
            alt(&mut h, egui::Key::ArrowRight);
            assert_eq!(focused(&h), Some(0));
            alt(&mut h, egui::Key::ArrowLeft);
            assert_eq!(focused(&h), Some(1));
            h.key_press(egui::Key::Escape);
            h.run();
            assert_eq!(focused(&h), None);
        }
    }

    #[test]
    fn alt_arrow_wraps_around() {
        let mut h = harness(false);
        alt(&mut h, egui::Key::ArrowLeft);
        assert_eq!(
            focused(&h),
            Some(2),
            "from nothing, Alt+Left lands on the last"
        );
        alt(&mut h, egui::Key::ArrowRight);
        assert_eq!(focused(&h), Some(1), "past the last comes the first");
        alt(&mut h, egui::Key::ArrowLeft);
        assert_eq!(focused(&h), Some(2));
    }

    #[test]
    fn the_focused_feature_is_announced() {
        let mut h = harness(false);
        alt(&mut h, egui::Key::ArrowRight);
        assert!(
            h.query_by_label_contains("feature 1 of 3: alpha, 6–15")
                .is_some(),
            "{:?}",
            h.state().view.focus_feature
        );
    }

    #[test]
    fn enter_selects_the_focused_feature() {
        let mut h = harness(false);
        alt(&mut h, egui::Key::ArrowRight);
        alt(&mut h, egui::Key::ArrowRight);
        h.key_press(egui::Key::Enter);
        h.run();
        let n = h.state().data.sequence.len();
        assert_eq!(
            h.state().view.selection(n),
            Some(Span { start: 40, len: 10 })
        );
    }

    #[test]
    fn without_feature_focus_the_map_label_is_unchanged() {
        let h = harness(false);
        let node = h.get_by_label_contains("Sequence map");
        let label = node.accesskit_node().label().unwrap_or_default();
        assert!(!label.contains("feature "), "{label}");
        let document = &h.state();
        assert_eq!(
            label,
            document
                .view
                .canvas_summary(map_label(), &document.data.sequence)
        );
    }
}
