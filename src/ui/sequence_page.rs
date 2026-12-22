//! Pestaña Sequence:
//! bases, restricción, anotaciones y primers.

use std::sync::Arc;

use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame;
use eframe::egui::{self, Align2, FontId, Pos2, Rect, Sense, Stroke, vec2};

use crate::analysis::genetic_code::CODES;
use crate::analysis::restriction::{ENZYMES, cut_label};
use crate::analysis::search::Marks;
use crate::model::{DocumentData, Feature, SeqKind, Sequence};
use crate::ui::chromatogram_viewer::ChromatogramViewer;
use crate::ui::colors::display_color;
use crate::ui::colors::{base_color, charge_color, hydropathy_color};
use crate::ui::edit_input::{self, EditCmd};
use crate::ui::feature_draw::{INSERTION_REACH, feature_hit, feature_tip};
use crate::ui::feature_menu;
use crate::ui::layout::MINIMAP_H;
use crate::ui::primers_page::{matched_primer_tooltip, search_controls};
use crate::ui::sequence_viewer::{
    GROUP_SIZE, Metrics, PrimerLayout, SCROLL_CAP, SequenceBlock, bar_offset, bar_to_top,
    draw_features, draw_frames, draw_primers_with_mismatches, draw_ruler, draw_strands,
    primer_lane_counts, reveal,
};
use crate::ui::seqview::{BaseColors, DocumentDerived, SeqViewState};
use crate::ui::shortcuts;

/// Feature on the lane under `position`, shared by click, hover and menu.
fn feature_under<'a>(
    metrics: &Metrics,
    origin: Pos2,
    top: f64,
    position: Pos2,
    seq: &'a Sequence,
    derived: &DocumentDerived,
) -> Option<&'a Feature> {
    let (base, lane) = metrics.hit(origin, top, position);
    let lane = lane?;
    let start = base / metrics.bpl * metrics.bpl;
    let row = SequenceBlock {
        start,
        end: (start + metrics.bpl).min(metrics.len),
        left: origin.x + metrics.gutter,
        top: origin.y,
        cell_width: metrics.cw,
        row_height: metrics.row_h,
    };

    feature_hit(
        &seq.features,
        |index| derived.lanes.get(index).copied() == Some(lane),
        base,
        |at| {
            row.insertion_x(at, seq.len())
                .is_some_and(|x| (position.x - x).abs() <= INSERTION_REACH)
        },
    )
    .map(|(_, feature)| feature)
}

// ---------- Minimapa ----------

fn minimap_base(x: f32, bar: Rect, len: usize) -> usize {
    let fraction = f64::from((x - bar.left()) / bar.width().max(1.0)).clamp(0.0, 1.0);
    ((fraction * len as f64) as usize).min(len.saturating_sub(1))
}

/// Toda la secuencia en una barra: features, tramo visible y salto por clic.
pub(crate) fn minimap(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState) {
    let p = palette(ui);
    egui::Panel::bottom("sequence_minimap")
        .exact_size(MINIMAP_H)
        .resizable(false)
        .frame(
            egui::Frame::new()
                .fill(p.surface)
                .inner_margin(egui::Margin::symmetric(spacing::SP_SM as i8, 0)),
        )
        .show(ui, |ui| {
            let (rect, response) =
                ui.allocate_exact_size(ui.available_size(), Sense::click_and_drag());
            let label = tr!("Sequence minimap", "Minimapa de la secuencia");
            response.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Slider, true, label));

            let bar = rect.shrink2(vec2(0.0, spacing::SP_XS));
            let len = seq.len();
            let x_of = |base: usize| bar.left() + (base as f64 / len as f64) as f32 * bar.width();

            if let Some(position) = response.interact_pointer_pos() {
                view.scroll_to = Some(minimap_base(position.x, bar, len));
                view.scroll_center = true;
                ui.ctx().request_repaint();
            }

            let painter = ui.painter();
            painter.rect_filled(bar, 2.0, p.surface_hover);

            // Un color por columna: dibujar cuesta según el ancho, no según
            // el número de features.
            let mut columns = vec![None; bar.width().max(1.0) as usize];
            let last = columns.len() - 1;
            let scale = columns.len() as f64 / len as f64;
            let column = |base: usize| (base as f64 * scale) as usize;
            if view.layers.annotations {
                for feature in seq.features.iter().filter(|f| f.kind != "source") {
                    let color = display_color(feature);
                    for range in &feature.ranges {
                        let start = column(range.start).min(last);
                        let end = column(range.end).clamp(start + 1, last + 1);
                        columns[start..end].fill(Some(color));
                    }
                }
            }
            let mut start = 0;
            for run in columns.chunk_by(|a, b| a == b) {
                if let Some(color) = run[0] {
                    let x = bar.left() + start as f32;
                    painter.rect_filled(
                        Rect::from_x_y_ranges(x..=x + run.len() as f32, bar.y_range().shrink(3.0)),
                        0.0,
                        color,
                    );
                }
                start += run.len();
            }

            let (first, end) = view.visible_bases;
            let left = x_of(first.min(len)).min(bar.right() - 4.0);
            let right = x_of(end.min(len)).max(left + 4.0);
            painter.rect_stroke(
                Rect::from_x_y_ranges(left..=right, bar.y_range()),
                2.0,
                Stroke::new(1.5, p.fg),
                egui::StrokeKind::Inside,
            );

            let _ = response.on_hover_text(label);
        });
}

// ---------- Página ----------

pub(crate) fn show(
    ui: &mut egui::Ui,
    data: &mut DocumentData,
    view: &mut SeqViewState,
    derived: &mut DocumentDerived,
    marks: &Marks,
    mut chromatogram: Option<&mut ChromatogramViewer>,
) -> Option<EditCmd> {
    let command = edit_input::read(ui, &data.sequence, view);

    if data.sequence.is_empty() {
        ui.weak(trf!(
            "Empty sequence · type bases or paste a sequence ({}).",
            "Secuencia vacía · escribe bases o pega una secuencia ({}).",
            ui.ctx().format_shortcut(&shortcuts::PASTE),
        ));

        return command;
    }

    // La copia Arc no clona la secuencia.
    // Mantiene estable el conjunto de features
    // durante el dibujo del fotograma.
    let sequence = Arc::clone(&derived.display_sequence);

    let seq = sequence.as_ref();

    let unit = seq.kind.unit();

    ui.horizontal_wrapped(|ui| {
        ui.weak(trf!(
            "Coordinates: 1–{} {}",
            "Coordenadas: 1–{} {}",
            seq.len(),
            unit
        ));

        if seq.kind != SeqKind::Protein {
            ui.separator();

            ui.weak(trf!("Topology: {}", "Topología: {}", seq.topology.label()));
        }

        ui.separator();

        ui.weak(tr!("1-based numbering", "Numeración base 1"));
    });

    if seq.kind == SeqKind::Dna && !data.primers.is_empty() {
        search_controls(ui, &mut view.primers, &data.primers);
    }

    ui.add_space(6.0);

    let (copy, select_all, escape) = if shortcuts::keyboard_taken(ui.ctx()) {
        (false, false, false)
    } else {
        ui.input(|input| {
            (
                input
                    .events
                    .iter()
                    .any(|event| matches!(event, egui::Event::Copy)),
                input.modifiers.command && input.key_pressed(egui::Key::A),
                input.key_pressed(egui::Key::Escape),
            )
        })
    };
    // Escape that closes a floating window keeps the selection.
    let escape = escape && !window_frame::window_takes_keys(ui.ctx());

    if select_all {
        view.select(0, seq.len() - 1);
        view.caret = None;
    }

    if escape {
        view.clear_selection();
        view.caret = None;
    }

    if copy
        && let Some(span) = view.selection(seq.len())
        && let Some(selected) = data.sequence.span_residues(span)
    {
        ui.ctx().copy_text(selected);
    }

    let font = FontId::monospace(14.0);
    let small = FontId::monospace(11.0);

    // Compute layout parameters needed for rendering (always needed)
    let probe = ui.painter().layout_no_wrap(
        "0000000000".to_owned(),
        font.clone(),
        ui.visuals().text_color(),
    );

    let cw = probe.size().x / 10.0;
    let row_h = probe.size().y;

    let probe_small = ui.painter().layout_no_wrap(
        "0000000000".to_owned(),
        small.clone(),
        ui.visuals().text_color(),
    );

    let small_cw = probe_small.size().x / 10.0;

    let ruler_h = probe_small.size().y.ceil() + 12.0;

    let double = seq.kind != SeqKind::Protein;

    let n_rows = if double { 2 } else { 1 };

    let lane_h = (row_h * 0.95).ceil();

    let max_tail_len = data
        .primers
        .iter()
        .map(|primer| primer.tail().chars().count())
        .max()
        .unwrap_or(0);

    let tail_margin = if max_tail_len > 0 {
        max_tail_len as f32 * cw + 10.0
    } else {
        0.0
    };

    let gutter = (seq.len().to_string().len() + 2) as f32 * cw + tail_margin;

    let width = ui.available_width();

    let groups = (((width - gutter - tail_margin - cw) / cw + 1.0) / (GROUP_SIZE + 1) as f32)
        .floor()
        .max(1.0) as usize;

    let enzymes = &*ENZYMES;

    let mut top_cuts: Vec<(usize, usize)> = Vec::new();

    let mut bottom_cuts: Vec<usize> = Vec::new();

    for site in &derived.digest.sites {
        let enzyme = &enzymes[site.enzyme];

        if !view.site_visible(derived, site.enzyme, enzyme.specific_len()) {
            continue;
        }

        top_cuts.push((site.top_cut, site.enzyme));

        bottom_cuts.push(site.bottom_cut);
    }

    top_cuts.sort_by_key(|cut| cut.0);

    bottom_cuts.sort_unstable();

    let enz_on = !top_cuts.is_empty();

    let enz_row_h = (row_h * 0.85).ceil();

    let enz_h = if enz_on { 2.0 * enz_row_h + 2.0 } else { 0.0 };

    let primer_results =
        derived
            .primer_sites
            .search_results(&data.sequence, &data.primers, &view.primers);

    let primer_marks = &primer_results.marks;

    let (forward_lanes, reverse_lanes) = primer_lane_counts(primer_marks);

    let primer_lane_h = probe_small.size().y.ceil() * 2.0 + row_h.ceil() + 14.0;

    let forward_h = forward_lanes as f32 * primer_lane_h;

    let reverse_h = reverse_lanes as f32 * primer_lane_h;

    let chromatogram_h = chromatogram
        .as_ref()
        .map(|viewer| viewer.total_height() + 4.0)
        .unwrap_or(0.0);

    let frames: Vec<i8> = if double {
        view.frames.frames().to_vec()
    } else {
        Vec::new()
    };

    let frames_h = frames.len() as f32 * row_h;

    let bpl = groups * GROUP_SIZE;

    // `top_cuts` is sorted, so the rows come out sorted for the binary searches.
    let mut enz_blocks: Vec<usize> = top_cuts
        .iter()
        .map(|cut| (cut.0 / bpl).min(seq.len().div_ceil(bpl).saturating_sub(1)))
        .collect();

    enz_blocks.dedup();

    let metrics = Metrics {
        cw,
        row_h,
        lane_h,

        block_h: 0.0,

        gutter,
        ruler_h,
        enz_h,
        enz_blocks,

        bpl,

        n_rows,

        n_lanes: derived.n_lanes,

        len: seq.len(),

        forward_h,
        reverse_h,
        chromatogram_h,
        frames,
        frames_h,
    }
    .finish();

    let total = metrics.block_top(metrics.n_blocks());
    let area = ui.available_rect_before_wrap();
    let h = (area.height() as f64).max(64.0);
    // Por encima de SCROLL_CAP la ScrollArea es solo una barra (offset f32); la posición real es `view.scroll_top` (f64).
    // shortcut: en modo virtual los saltos no se animan, no hay rebote elástico y un píxel de barra son muchas bases; mejorar si alguien lo pide.
    let is_virtual = total > SCROLL_CAP;

    if is_virtual {
        if let Some(position) = view.scroll_to.take() {
            let block = position.min(metrics.len - 1) / metrics.bpl;
            view.scroll_top = reveal(
                view.scroll_top,
                h,
                metrics.block_top(block),
                metrics.block_height(block) as f64,
                std::mem::take(&mut view.scroll_center),
            );
            ui.ctx().request_repaint();
        }

        if ui.is_enabled() && ui.rect_contains_pointer(area) {
            view.scroll_top -=
                ui.input_mut(|i| std::mem::take(&mut i.smooth_scroll_delta.y)) as f64;
        }

        view.scroll_top = view.scroll_top.clamp(0.0, total - h);
    }

    let bar = bar_offset(view.scroll_top, total, h);
    let top = if is_virtual {
        view.scroll_top.round()
    } else {
        0.0
    };
    let origin_y = area.min.y;

    let p = palette(ui);
    let tick_color = p.warning; // Restriction sites use warning (semantic: annotation/attention)
    let scheme = view.base_colors;
    let letter_colors = (scheme != BaseColors::Off
        && BaseColors::for_kind(seq.kind).contains(&scheme))
    .then(|| {
        let p = &p;
        move |letter: u8| {
            let letter = letter.to_ascii_uppercase();
            match scheme {
                BaseColors::Hydrophobicity => hydropathy_color(letter, p),
                BaseColors::Charge => charge_color(letter, p),
                _ => base_color(letter, p),
            }
        }
    });

    let mut scroll_area = egui::ScrollArea::vertical().auto_shrink([false, false]);

    if is_virtual {
        scroll_area = scroll_area
            .vertical_scroll_offset(bar)
            .scroll_source(egui::scroll_area::ScrollSource::SCROLL_BAR);
    }

    let out = scroll_area.show_viewport(ui, |ui, viewport| {
        let (rect, response) = ui.allocate_exact_size(
            vec2(width, total.min(SCROLL_CAP) as f32),
            Sense::click_and_drag(),
        );
        // Modo normal: el origen real del contenido y `top == 0.0` (misma fórmula, mismos bits).
        let origin = if is_virtual {
            Pos2::new(rect.min.x, origin_y)
        } else {
            rect.min
        };
        if !is_virtual {
            view.scroll_top = viewport.min.y as f64;
        }
        response.widget_info(|| {
            egui::WidgetInfo::labeled(
                egui::Role::Canvas,
                true,
                view.canvas_summary(tr!("Sequence view", "Vista de secuencia"), seq),
            )
        });

        if let Some(position) = view.scroll_to.take() {
            let block = position.min(metrics.len - 1) / metrics.bpl;

            let target = Rect::from_min_size(
                Pos2::new(rect.min.x, rect.min.y + metrics.block_top(block) as f32),
                vec2(width, metrics.block_height(block)),
            );

            if std::mem::take(&mut view.scroll_center) {
                ui.scroll_to_rect_animation(
                    target,
                    Some(egui::Align::Center),
                    egui::style::ScrollAnimation::none(),
                );
            } else {
                ui.scroll_to_rect(target, None);
            }

            ui.ctx().request_repaint();
        }

        if response.hovered() {
            ui.ctx().set_cursor_icon(egui::CursorIcon::Text);
        }

        let under = |position: Pos2| feature_under(&metrics, origin, top, position, seq, derived);

        if let Some(position) = response.interact_pointer_pos() {
            let (base, _) = metrics.hit(origin, top, position);

            if response.drag_started() {
                view.select(base, base);
                view.caret = None;
            } else if response.dragged() {
                view.head = base;
            } else if response.clicked() {
                match under(position) {
                    Some(feature) => view.select_feature(feature, sequence.len()),

                    None => {
                        view.clear_selection();

                        view.caret = Some(metrics.boundary(origin, top, position));
                    }
                }
            }
        }

        let text_left = rect.min.x + metrics.gutter;

        if let Some(position) = response.hover_pos() {
            if let Some(feature) = under(position) {
                let _ = response.clone().on_hover_text(feature_tip(feature, seq));
            }

            if metrics.chromatogram_h > 0.0 {
                let chrom_rect = Rect::from_min_size(
                    Pos2::new(
                        rect.min.x,
                        origin.y + (0.0 - top) as f32 + metrics.chromatogram_top(0),
                    ),
                    vec2(width, metrics.chromatogram_h),
                );

                if chrom_rect.contains(position)
                    && let Some(viewer) = chromatogram.as_deref_mut()
                    && let Some(hit) = viewer.hit_test(
                        chrom_rect,
                        &SequenceBlock {
                            start: 0,
                            end: seq.len(),
                            left: text_left,
                            top: origin.y + (0.0 - top) as f32 + metrics.sequence_top(0),
                            cell_width: metrics.cw,
                            row_height: metrics.row_h,
                        },
                        &metrics,
                        position,
                    )
                {
                    let info = trf!(
                        "Position: {} | Base: {} | Quality: {} | Traces: A={} C={} G={} T={}",
                        "Posición: {} | Base: {} | Calidad: {} | Traces: A={} C={} G={} T={}",
                        hit.base_index + 1,
                        hit.called_base
                            .map(|c| c.to_string())
                            .unwrap_or("-".to_string()),
                        hit.quality
                            .map(|q| q.to_string())
                            .unwrap_or("-".to_string()),
                        hit.trace_values.0,
                        hit.trace_values.1,
                        hit.trace_values.2,
                        hit.trace_values.3
                    );

                    let _ = response.clone().on_hover_text(info);
                }
            }
        }

        if response.secondary_clicked()
            && let Some(position) = response.interact_pointer_pos().or(response.hover_pos())
        {
            let (base, _) = metrics.hit(origin, top, position);

            if let Some(feature) = under(position) {
                view.feature_ui.open_menu(feature, position);
            } else if let Some(ranges) =
                view.selection(seq.len()).map(|span| span.ranges(seq.len()))
                && ranges.iter().any(|range| range.contains(&base))
            {
                view.feature_ui
                    .open_menu(&feature_menu::selection_feature_ranges(ranges), position);
            }
        }

        let selection = view
            .selection(seq.len())
            .map(|span| span.ranges(seq.len()))
            .unwrap_or_default();

        let weak = ui.visuals().weak_text_color();

        let text_color = ui.visuals().text_color();

        let selection_bg = ui.visuals().selection.bg_fill;

        let hit_bg = p.warning.gamma_multiply(0.25); // Semantic warning color with transparency

        let (view_top, view_bottom) = if is_virtual {
            (top, top + viewport.height() as f64)
        } else {
            (viewport.min.y as f64, viewport.max.y as f64)
        };

        let first = metrics.block_at(view_top);

        let last = metrics.block_at(view_bottom) + 1;

        let visible = (first * metrics.bpl, (last * metrics.bpl).min(metrics.len));
        if view.visible_bases != visible {
            view.visible_bases = visible;
            // El minimapa se dibuja antes que esta vista.
            ui.ctx().request_repaint();
        }

        for block_index in first..last {
            let block_start = block_index * metrics.bpl;

            let block_end = (block_start + metrics.bpl).min(metrics.len);

            let block_y = origin.y + (metrics.block_top(block_index) - top) as f32;

            let sequence_y = block_y + metrics.sequence_top(block_index);

            let block = SequenceBlock {
                start: block_start,

                end: block_end,

                left: text_left,

                top: sequence_y,

                cell_width: metrics.cw,

                row_height: metrics.row_h,
            };

            if metrics.chromatogram_h > 0.0 {
                let chrom_rect = Rect::from_min_size(
                    Pos2::new(rect.min.x, block_y + metrics.chromatogram_top(block_index)),
                    vec2(width, metrics.chromatogram_h),
                );

                if let Some(viewer) = chromatogram.as_deref_mut() {
                    viewer.draw(ui, chrom_rect, &block, &metrics);
                }
            }

            let painter = ui.painter();

            draw_ruler(painter, &block, block_y, metrics.ruler_h, &small, weak);

            for (start, end) in marks.overlapping(block_start, block_end) {
                let start = start.max(block_start);

                let end = end.min(block_end);

                if start >= end {
                    continue;
                }

                painter.rect_filled(
                    Rect::from_min_max(
                        Pos2::new(metrics.x_of(text_left, start - block_start), sequence_y),
                        Pos2::new(
                            metrics.x_end(text_left, end - block_start),
                            sequence_y + metrics.n_rows as f32 * metrics.row_h,
                        ),
                    ),
                    egui::CornerRadius::ZERO,
                    hit_bg,
                );
            }

            for range in &selection {
                let start = range.start.max(block_start);

                let end = range.end.min(block_end);

                if start < end {
                    painter.rect_filled(
                        Rect::from_min_max(
                            Pos2::new(metrics.x_of(text_left, start - block_start), sequence_y),
                            Pos2::new(
                                metrics.x_end(text_left, end - block_start),
                                sequence_y + metrics.n_rows as f32 * metrics.row_h,
                            ),
                        ),
                        egui::CornerRadius::ZERO,
                        selection_bg,
                    );
                }
            }

            if let Some(caret) = view.caret
                && ((caret >= block_start && caret < block_end)
                    || (block_end == metrics.len && caret == block_end))
            {
                let x = if caret < block_end {
                    metrics.x_of(text_left, caret - block_start)
                } else {
                    metrics.x_end(text_left, caret - block_start)
                };

                painter.line_segment(
                    [
                        Pos2::new(x, sequence_y),
                        Pos2::new(x, sequence_y + metrics.n_rows as f32 * metrics.row_h),
                    ],
                    Stroke::new(1.5, text_color),
                );
            }

            painter.text(
                Pos2::new(rect.min.x + metrics.gutter - metrics.cw, sequence_y),
                Align2::RIGHT_TOP,
                (block_start + 1).to_string(),
                small.clone(),
                weak,
            );

            draw_strands(
                painter,
                seq,
                &block,
                &font,
                text_color,
                weak,
                letter_colors
                    .as_ref()
                    .map(|f| f as &dyn Fn(u8) -> egui::Color32),
            );

            if !metrics.frames.is_empty() {
                draw_frames(
                    painter,
                    seq,
                    &block,
                    &CODES[view.code_idx.min(CODES.len() - 1)],
                    &metrics.frames,
                    block_y + metrics.frames_top(block_index),
                    &font,
                    weak,
                    p.danger,
                );
            }

            if enz_on {
                let x_at = |cut: usize| {
                    if cut == block_start {
                        text_left
                    } else {
                        metrics.x_end(text_left, cut - block_start)
                    }
                };

                let high_bound = if block_end == metrics.len {
                    metrics.len + 1
                } else {
                    block_end
                };

                let lo = top_cuts.partition_point(|cut| cut.0 < block_start);

                let hi = top_cuts.partition_point(|cut| cut.0 < high_bound);

                let mut row_end = [f32::MIN; 2];

                for &(cut, enzyme) in &top_cuts[lo..hi] {
                    let label = cut_label(enzymes[enzyme].name, cut, seq.len());

                    let x = x_at(cut);

                    let label_width = label.chars().count() as f32 * small_cw + 6.0;

                    let mut y_start = sequence_y;

                    if let Some(row) = (0..2).find(|&row| x >= row_end[row]) {
                        row_end[row] = x + label_width;

                        let y = block_y + metrics.ruler_h + row as f32 * enz_row_h;

                        painter.text(
                            Pos2::new(x + 2.0, y),
                            Align2::LEFT_TOP,
                            label,
                            small.clone(),
                            tick_color,
                        );

                        y_start = y + 2.0;
                    }

                    let tick_top = if metrics.forward_h > 0.0 {
                        sequence_y
                    } else {
                        y_start
                    };

                    painter.line_segment(
                        [
                            Pos2::new(x, tick_top),
                            Pos2::new(x, sequence_y + metrics.row_h),
                        ],
                        Stroke::new(1.5, tick_color),
                    );
                }

                if double {
                    let lo = bottom_cuts.partition_point(|&cut| cut < block_start);

                    let hi = bottom_cuts.partition_point(|&cut| cut < high_bound);

                    for &cut in &bottom_cuts[lo..hi] {
                        let x = x_at(cut);

                        painter.line_segment(
                            [
                                Pos2::new(x, sequence_y + metrics.row_h),
                                Pos2::new(x, sequence_y + 2.0 * metrics.row_h),
                            ],
                            Stroke::new(1.5, tick_color),
                        );
                    }
                }
            }

            draw_features(
                painter,
                seq,
                &block,
                &derived.lanes,
                block_y + metrics.lanes_top(block_index),
                metrics.lane_h,
                &small,
            );

            let fragments = draw_primers_with_mismatches(
                painter,
                primer_marks,
                &primer_results.mismatch_sets,
                PrimerLayout {
                    block: &block,
                    template_len: metrics.len,
                    forward_top: block_y + metrics.forward_top(block_index),
                    reverse_top: block_y + metrics.reverse_top(block_index),
                    lane_height: primer_lane_h,
                    base_font: &font,
                    label_font: &small,
                },
            );

            for fragment in fragments {
                let mark = &primer_marks[fragment.mark_index];

                let wraps = mark.site.wraps_origin(metrics.len);

                let response = ui.interact(
                    fragment.rect,
                    ui.make_persistent_id((
                        "sequence_primer",
                        block_index,
                        fragment.mark_index,
                        fragment.part_index,
                    )),
                    Sense::click(),
                );

                if response.clicked() {
                    view.caret = None;

                    if wraps {
                        let site = &mark.site;
                        view.select_span(
                            crate::model::Span {
                                start: site.start,
                                len: site.len,
                            },
                            metrics.len,
                        );

                        view.scroll_to = Some(mark.site.start);
                    } else {
                        view.select(mark.site.start, mark.site.last_base(metrics.len));
                    }

                    ui.ctx().request_repaint();
                }

                let action = tr!(
                    "\nClick to select the site.",
                    "\nClic para seleccionar el sitio."
                );

                let _ = response.on_hover_text(format!(
                    "{}{}",
                    matched_primer_tooltip(
                        mark,
                        &primer_results.mismatch_sets[fragment.mark_index],
                        metrics.len,
                    ),
                    action,
                ));
            }
        }
    });

    if is_virtual {
        // Solo el arrastre de la barra mueve el offset por su cuenta (la rueda ya se aplicó arriba).
        let moved = out.state.clamped_offset().y;

        if (moved - bar).abs() > 0.5 {
            view.scroll_top = bar_to_top(moved, total, h);
            ui.ctx().request_repaint();
        }
    }

    command
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui_kittest::kittest::Queryable;

    fn canvas_harness(
        caret: Option<usize>,
    ) -> egui_kittest::Harness<'static, crate::ui::seqview::Document> {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "ACGTACGTAC".to_owned();
        let mut document = crate::ui::seqview::Document::new(seq);
        document.view.caret = caret;
        let mut harness = egui_kittest::Harness::builder()
            .with_size(vec2(600.0, 400.0))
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
                    show(ui, data, view, derived, &Marks::empty(), None);
                },
                document,
            );
        harness.run();
        harness
    }

    #[test]
    fn the_sequence_canvas_takes_focus_and_moves_the_caret() {
        let mut harness = canvas_harness(Some(3));
        assert!(
            harness
                .query_by_label_contains("Sequence view: 10")
                .is_some()
        );
        harness.key_press(egui::Key::ArrowRight);
        harness.run();
        assert_eq!(harness.state().view.caret, Some(4));
    }

    #[test]
    fn shift_arrow_extends_the_selection_on_a_focused_canvas() {
        let mut harness = canvas_harness(Some(3));
        harness.key_press_modifiers(egui::Modifiers::SHIFT, egui::Key::ArrowRight);
        harness.run();
        harness.key_press_modifiers(egui::Modifiers::SHIFT, egui::Key::ArrowRight);
        harness.run();
        let view = &harness.state().view;
        assert_eq!(
            view.selection(10),
            Some(crate::model::Span { start: 3, len: 2 })
        );
        assert!(harness.query_by_label_contains("selection 4–5").is_some());
    }

    #[test]
    fn insertion_sites_are_hit_on_their_row() {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "ACGTACGTAC".repeat(4);
        // 20 is a row start; 40 is the end of the sequence.
        for at in [5, 20, 40] {
            seq.features.push(Feature {
                ranges: crate::model::single_range(at..at),
                ..feature_menu::selection_feature_ranges(vec![0..1])
            });
        }
        let mut derived = DocumentDerived::new(&seq);
        derived.lanes = vec![0, 0, 0];
        let metrics = Metrics {
            cw: 10.0,
            row_h: 18.0,
            lane_h: 16.0,
            block_h: 100.0,
            gutter: 0.0,
            ruler_h: 0.0,
            enz_h: 30.0,
            enz_blocks: vec![0],
            bpl: 20,
            n_rows: 2,
            n_lanes: 1,
            len: 40,
            forward_h: 0.0,
            reverse_h: 0.0,
            chromatogram_h: 0.0,
            frames: Vec::new(),
            frames_h: 0.0,
        };
        let under = |x: f32, row: f32| {
            let row = row as usize;
            let y = metrics.block_top(row) as f32 + metrics.lanes_top(row) + 8.0;
            feature_under(&metrics, Pos2::ZERO, 0.0, Pos2::new(x, y), &seq, &derived)
                .map(|feature| feature.ranges[0].start)
        };

        assert_eq!(under(48.0, 0.0), Some(5));
        assert_eq!(under(53.0, 0.0), Some(5));
        assert_eq!(under(60.0, 0.0), None);
        assert_eq!(under(2.0, 1.0), Some(20));
        // Rows hold two groups of ten plus one gap: 21 cells.
        assert_eq!(under(209.0, 1.0), Some(40));
        assert_eq!(under(209.0, 0.0), None);
    }

    use crate::ui::sequence_viewer::SCROLL_CAP;

    const VIRTUAL_LEN: usize = 1_500_000;

    fn size_harness(len: usize) -> egui_kittest::Harness<'static, crate::ui::seqview::Document> {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "ACGT".repeat(len / 4);
        let document = crate::ui::seqview::Document::new(seq);
        let mut harness = egui_kittest::Harness::builder()
            .with_size(vec2(200.0, 300.0))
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
                    show(ui, data, view, derived, &Marks::empty(), None);
                },
                document,
            );
        harness.run_steps(3);
        harness
    }

    /// Ventana pequeña: ~1,5 Mb ya supera `SCROLL_CAP`. Afirma que se está en modo virtual.
    fn virtual_harness() -> egui_kittest::Harness<'static, crate::ui::seqview::Document> {
        let mut harness = size_harness(VIRTUAL_LEN);
        harness.state_mut().view.scroll_to = Some(VIRTUAL_LEN - 1);
        harness.run_steps(3);
        assert!(
            harness.state().view.scroll_top > SCROLL_CAP,
            "no está en modo virtual: {}",
            harness.state().view.scroll_top
        );
        harness
    }

    fn move_pointer(harness: &egui_kittest::Harness<'_, crate::ui::seqview::Document>, pos: Pos2) {
        harness.hover_at(pos);
    }

    #[test]
    fn virtual_scroll_reaches_the_last_base() {
        let harness = virtual_harness();
        assert_eq!(harness.state().view.visible_bases.1, VIRTUAL_LEN);
    }

    #[test]
    fn virtual_wheel_moves_one_to_one() {
        let mut harness = virtual_harness();
        harness.state_mut().view.scroll_top = 1_000_000.0;
        harness.run_steps(2);
        let before = harness.state().view.scroll_top;
        move_pointer(&harness, Pos2::new(100.0, 150.0));
        harness.event(egui::Event::MouseWheel {
            unit: egui::MouseWheelUnit::Point,
            delta: vec2(0.0, -120.0),
            phase: egui::TouchPhase::Move,
            source: egui::MouseWheelSource::Wheel,
            modifiers: egui::Modifiers::NONE,
        });
        harness.run_steps(40);
        let moved = harness.state().view.scroll_top - before;
        assert!((moved - 120.0).abs() <= 1.0, "movió {moved}");
    }

    #[test]
    fn virtual_bar_drag_jumps_proportionally() {
        let mut harness = virtual_harness();
        let max = harness.state().view.scroll_top;
        harness.state_mut().view.scroll_top = 0.0;
        harness.run_steps(3);
        // Barra a la derecha del área (x 192..200, y 69..292): agarra el tirador arriba y arrastra a la mitad.
        let x = 195.0;
        harness.hover_at(Pos2::new(x, 74.0));
        harness.run_steps(2);
        harness.drag_at(Pos2::new(x, 74.0));
        harness.run_steps(2);
        harness.hover_at(Pos2::new(x, 180.0));
        harness.run_steps(3);
        harness.drop_at(Pos2::new(x, 180.0));
        harness.run_steps(3);
        let fraction = harness.state().view.scroll_top / max;
        assert!((0.35..0.65).contains(&fraction), "fracción {fraction}");
    }

    #[test]
    fn virtual_click_places_the_caret_in_view() {
        let mut harness = virtual_harness();
        harness.state_mut().view.scroll_top = 2_000_000.0;
        harness.run_steps(3);
        harness.hover_at(Pos2::new(100.0, 150.0));
        harness.run_steps(1);
        harness.drag_at(Pos2::new(100.0, 150.0));
        harness.run_steps(1);
        harness.drop_at(Pos2::new(100.0, 150.0));
        harness.run_steps(3);
        let view = &harness.state().view;
        let caret = view.caret.expect("el clic debe colocar el cursor");
        assert!(
            (view.visible_bases.0..=view.visible_bases.1).contains(&caret),
            "{caret} fuera de {:?}",
            view.visible_bases
        );
    }

    #[test]
    fn small_sequences_keep_the_plain_scroll() {
        let mut harness = size_harness(20_000);
        harness.state_mut().view.scroll_to = Some(19_999);
        harness.run_steps(5);
        let top = harness.state().view.scroll_top;
        assert!(top > 0.0 && top < SCROLL_CAP, "{top}");
        assert_eq!(harness.state().view.visible_bases.1, 20_000);
    }
}
