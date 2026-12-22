//! Chart primitives for egui using the painter.
//!
//! Provides line charts, bar charts, and stacked bar charts that integrate
//! with the application theme and work in both light and dark modes.

use crate::ui::theme::palette;
use egui::epaint::{Mesh, Vertex, WHITE_UV};
use egui::{Color32, Pos2, Rect, Sense, Stroke, Ui, Vec2};

/// A selected range of x-values to highlight behind a chart.
///
/// `start` and `end` are inclusive data indices.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ChartHighlight {
    pub start: usize,
    pub end: usize,
}

impl ChartHighlight {
    pub fn new(start: usize, end: usize) -> Self {
        Self {
            start: start.min(end),
            end: start.max(end),
        }
    }
}

fn paint_range_highlight(
    painter: &egui::Painter,
    plot_rect: Rect,
    min_x: f32,
    max_x: f32,
    highlight: Option<ChartHighlight>,
    color: Color32,
) {
    let Some(highlight) = highlight else {
        return;
    };

    let span = max_x - min_x;
    if span <= 0.0 {
        return;
    }

    let to_x = |value: f32| plot_rect.min.x + (value - min_x) / span * plot_rect.width();

    let mut left = to_x(highlight.start as f32).clamp(plot_rect.left(), plot_rect.right());
    let mut right = to_x((highlight.end + 1) as f32).clamp(plot_rect.left(), plot_rect.right());

    // A single-base selection is narrower than a pixel; keep it visible.
    if right - left < 2.0 {
        let center = (left + right) * 0.5;
        left = (center - 1.0).max(plot_rect.left());
        right = (center + 1.0).min(plot_rect.right());
    }

    if right <= left {
        return;
    }

    painter.rect_filled(
        Rect::from_min_max(
            Pos2::new(left, plot_rect.top()),
            Pos2::new(right, plot_rect.bottom()),
        ),
        0.0,
        color,
    );
}

/// Integer with the thousands separator of the UI language.
pub fn grouped(value: u64) -> String {
    let digits = value.to_string();
    let mut grouped = String::new();
    for (index, digit) in digits.chars().enumerate() {
        if index > 0 && (digits.len() - index).is_multiple_of(3) {
            grouped.push_str(tr!(",", "."));
        }
        grouped.push(digit);
    }
    grouped
}

/// Paso redondo (1, 2 o 5 × 10^k) para unas 5 divisiones.
fn nice_step(span: f32) -> f32 {
    let raw = (span.max(1e-6)) / 5.0;
    let magnitude = 10f32.powf(raw.log10().floor());
    [1.0, 2.0, 5.0, 10.0]
        .into_iter()
        .map(|m| m * magnitude)
        .find(|&s| s >= raw)
        .unwrap_or(raw)
}

// En el margen superior: dentro del área tapaba los datos.
fn paint_legend(painter: &egui::Painter, rect: Rect, items: &[(&str, Color32)], text: Color32) {
    let top = rect.min.y + 6.0;
    let mut right = rect.max.x - 8.0;
    for (name, color) in items.iter().rev() {
        let label = painter.text(
            Pos2::new(right, top + 5.0),
            egui::Align2::RIGHT_CENTER,
            *name,
            egui::FontId::proportional(10.0),
            text,
        );
        let swatch = Pos2::new(label.min.x - 14.0, top);
        painter.rect_filled(Rect::from_min_size(swatch, Vec2::splat(10.0)), 2.0, *color);
        right = swatch.x - 12.0;
    }
}

/// Max and zero beside the y axis of a count histogram.
pub fn paint_count_scale(painter: &egui::Painter, plot_rect: Rect, max: u64, color: Color32) {
    for (position, value) in [(plot_rect.left_top(), max), (plot_rect.left_bottom(), 0)] {
        painter.text(
            position - Vec2::new(6.0, 0.0),
            egui::Align2::RIGHT_CENTER,
            grouped(value),
            egui::FontId::proportional(10.0),
            color,
        );
    }
}

/// Draw a line chart with one or more series.
#[allow(clippy::too_many_arguments)]
pub fn line_chart(
    ui: &mut Ui,
    series: &[(&str, &[f32], Color32)],
    x_label: &str,
    y_label: &str,
    y_range: Option<(f32, f32)>,
    reference_lines: &[(f32, Color32, &str)],
    height: f32,
    highlight: Option<ChartHighlight>,
) -> Rect {
    draw_lines(
        ui,
        series,
        x_label,
        y_label,
        y_range,
        reference_lines,
        height,
        highlight,
        6,
        false,
        1,
    )
}

/// Fill the area between a data curve and a horizontal baseline.
///
/// `points` must be ordered left to right. Each adjacent pair becomes two
/// triangles, which keeps the fill correct even when the curve is concave.
fn fill_under_curve(painter: &egui::Painter, points: &[Pos2], baseline: f32, color: Color32) {
    if points.len() < 2 {
        return;
    }

    let mut mesh = Mesh::default();

    for pair in points.windows(2) {
        let first = mesh.vertices.len() as u32;

        for position in [
            pair[0],
            pair[1],
            Pos2::new(pair[1].x, baseline),
            Pos2::new(pair[0].x, baseline),
        ] {
            mesh.vertices.push(Vertex {
                pos: position,
                uv: WHITE_UV,
                color,
            });
        }

        mesh.add_triangle(first, first + 1, first + 2);
        mesh.add_triangle(first, first + 2, first + 3);
    }

    painter.add(egui::Shape::mesh(mesh));
}

/// Draw a multi-series line chart with filled areas (for GC content, N content, etc.)
#[allow(clippy::too_many_arguments)]
pub fn multi_line_chart(
    ui: &mut Ui,
    series: &[(&str, &[f32], Color32)],
    x_label: &str,
    y_label: &str,
    y_range: Option<(f32, f32)>,
    reference_lines: &[(f32, Color32, &str)],
    height: f32,
    fill: bool,
    highlight: Option<ChartHighlight>,
) -> Rect {
    draw_lines(
        ui,
        series,
        x_label,
        y_label,
        y_range,
        reference_lines,
        height,
        highlight,
        10,
        fill,
        1,
    )
}

/// One-based position of the first base of sample `index`.
fn x_tick_label(index: usize, per_sample: usize) -> String {
    (index * per_sample + 1).to_string()
}

/// Line chart whose x axis is in bases: each sample covers `positions_per_sample` bases.
///
/// More samples than pixels are merged taking the minimum of each stretch,
/// so a narrow gap in the depth is never smoothed away.
pub fn position_chart(
    ui: &mut Ui,
    series: &[(&str, &[f32], Color32)],
    positions_per_sample: usize,
    x_label: &str,
    y_label: &str,
    height: f32,
) -> Rect {
    let per = positions_per_sample.max(1);
    let max_points = (ui.available_width() - 70.0).max(100.0) as usize;
    let longest = series.iter().map(|(_, d, _)| d.len()).max().unwrap_or(0);
    let group = longest.div_ceil(max_points).max(1);
    let merged: Vec<Vec<f32>> = series
        .iter()
        .map(|(_, d, _)| {
            d.chunks(group)
                .map(|c| c.iter().copied().fold(f32::INFINITY, f32::min))
                .collect()
        })
        .collect();
    let view: Vec<(&str, &[f32], Color32)> = series
        .iter()
        .zip(&merged)
        .map(|((n, _, c), m)| (*n, m.as_slice(), *c))
        .collect();
    draw_lines(
        ui,
        &view,
        x_label,
        y_label,
        None,
        &[],
        height,
        None,
        8,
        false,
        per * group,
    )
}

#[allow(clippy::too_many_arguments)]
fn draw_lines(
    ui: &mut Ui,
    series: &[(&str, &[f32], Color32)],
    x_label: &str,
    y_label: &str,
    y_range: Option<(f32, f32)>,
    reference_lines: &[(f32, Color32, &str)],
    height: f32,
    highlight: Option<ChartHighlight>,
    x_ticks: usize,
    fill: bool,
    x_per_sample: usize,
) -> Rect {
    let p = palette(ui);
    let available_width = ui.available_width().max(100.0);
    let (rect, response) =
        ui.allocate_exact_size(Vec2::new(available_width, height), Sense::hover());
    response.widget_info(|| {
        let values = || series.iter().flat_map(|s| s.1.iter().copied());
        let min = values().fold(f32::INFINITY, f32::min);
        let max = values().fold(f32::NEG_INFINITY, f32::max);
        let points = series.iter().map(|s| s.1.len()).max().unwrap_or(0);
        let text = if points == 0 {
            trf!(
                "Chart: {} versus {}, no data",
                "Gráfica: {} frente a {}, sin datos",
                y_label,
                x_label
            )
        } else {
            trf!(
                "Chart: {} versus {}, {} series, {} points, from {:.1} to {:.1}",
                "Gráfica: {} frente a {}, {} series, {} puntos, de {:.1} a {:.1}",
                y_label,
                x_label,
                series.len(),
                points,
                min,
                max
            )
        };
        egui::WidgetInfo::labeled(egui::Role::Canvas, true, text)
    });
    let painter = ui.painter_at(rect);

    painter.rect_filled(rect, 4.0, p.surface);
    painter.rect_stroke(
        rect,
        4.0,
        Stroke::new(1.0, p.border),
        egui::StrokeKind::Outside,
    );

    if series.is_empty() {
        painter.text(
            rect.center(),
            egui::Align2::CENTER_CENTER,
            tr!("No data", "Sin datos"),
            egui::FontId::proportional(14.0),
            p.fg_muted,
        );
        return rect;
    }

    // Determine data bounds
    let mut min_x = 0.0_f32;
    let mut max_x = 0.0_f32;
    let mut min_y = f32::INFINITY;
    let mut max_y = f32::NEG_INFINITY;

    for (_, data, _) in series {
        for (i, &y) in data.iter().enumerate() {
            let x = i as f32;
            min_x = f32::min(min_x, x);
            max_x = f32::max(max_x, x);
            min_y = f32::min(min_y, y);
            max_y = f32::max(max_y, y);
        }
    }

    let data_min = min_y;

    // Apply reference lines to y range
    for (y, _, _) in reference_lines {
        min_y = f32::min(min_y, *y);
        max_y = f32::max(max_y, *y);
    }

    // A caller range is exact; otherwise round outwards to whole steps.
    let step = if let Some((y_min, y_max)) = y_range {
        min_y = y_min;
        max_y = y_max;
        nice_step(max_y - min_y)
    } else {
        let step = nice_step((max_y - min_y).max(1.0));
        min_y = (min_y / step).floor() * step;
        // Phred y porcentajes no bajan de 0.
        if data_min >= 0.0 {
            min_y = min_y.max(0.0);
        }
        max_y = (max_y / step).ceil() * step;
        if max_y <= min_y {
            max_y = min_y + step;
        }
        step
    };

    let x_padding = f32::max(max_x - min_x, 1.0) * 0.02;
    min_x -= x_padding;
    max_x += x_padding;

    // Margins for axes
    let margin_left = 55.0;
    let margin_bottom = 35.0;
    let margin_top = 24.0;
    let margin_right = 15.0;

    let plot_rect = Rect::from_min_max(
        Pos2::new(rect.min.x + margin_left, rect.min.y + margin_top),
        Pos2::new(rect.max.x - margin_right, rect.max.y - margin_bottom),
    );

    paint_range_highlight(&painter, plot_rect, min_x, max_x, highlight, p.selection);

    // Draw grid lines and Y axis labels
    let num_y_ticks = ((max_y - min_y) / step).round() as usize;
    let decimals = if step >= 1.0 { 0 } else { 1 };
    for i in 0..=num_y_ticks {
        let value = min_y + i as f32 * step;
        let y = plot_rect.max.y - (value - min_y) / (max_y - min_y) * plot_rect.height();

        // Grid line
        painter.line_segment(
            [
                plot_rect.min + Vec2::new(0.0, y - plot_rect.min.y),
                plot_rect.max - Vec2::new(0.0, plot_rect.max.y - y),
            ],
            Stroke::new(0.5, p.border),
        );

        // Y label
        painter.text(
            plot_rect.min - Vec2::new(8.0, 0.0) + Vec2::new(0.0, y - plot_rect.min.y),
            egui::Align2::RIGHT_CENTER,
            format!("{value:.decimals$}"),
            egui::FontId::proportional(10.0),
            p.fg_muted,
        );
    }

    // X axis labels. Data positions are one-based, and the chart pads the
    // x-range for drawing, so clamp the label to the actual last sample.
    let max_data_index = series
        .iter()
        .map(|(_, data, _)| data.len().saturating_sub(1))
        .max()
        .unwrap_or(0);
    let num_x_ticks = x_ticks.min(max_data_index.max(1));
    for i in 0..=num_x_ticks {
        let t = i as f32 / num_x_ticks as f32;
        let x = plot_rect.min.x + t * plot_rect.width();
        let data_idx = (min_x + t * (max_x - min_x))
            .round()
            .clamp(0.0, max_data_index as f32) as usize;

        painter.text(
            plot_rect.max + Vec2::new(0.0, 8.0) + Vec2::new(x - plot_rect.max.x, 0.0),
            egui::Align2::CENTER_TOP,
            x_tick_label(data_idx, x_per_sample),
            egui::FontId::proportional(10.0),
            p.fg_muted,
        );
    }

    // Draw reference lines
    for (y, color, label) in reference_lines {
        let y_pos = plot_rect.max.y - (*y - min_y) / (max_y - min_y) * plot_rect.height();
        painter.line_segment(
            [
                plot_rect.min + Vec2::new(0.0, y_pos - plot_rect.min.y),
                plot_rect.max - Vec2::new(0.0, plot_rect.max.y - y_pos),
            ],
            Stroke::new(1.0, *color),
        );

        // Label
        painter.text(
            plot_rect.max + Vec2::new(-5.0, y_pos - plot_rect.max.y - 4.0),
            egui::Align2::RIGHT_CENTER,
            *label,
            egui::FontId::proportional(9.0),
            *color,
        );
    }

    // Draw axes
    painter.line_segment(
        [plot_rect.left_bottom(), plot_rect.left_top()],
        Stroke::new(1.0, p.fg_muted),
    );
    painter.line_segment(
        [plot_rect.left_bottom(), plot_rect.right_bottom()],
        Stroke::new(1.0, p.fg_muted),
    );

    // Axis labels
    painter.text(
        // Above the plot: at mid height it painted over the tick values.
        rect.min + Vec2::new(8.0, 4.0),
        egui::Align2::LEFT_TOP,
        y_label,
        egui::FontId::proportional(11.0),
        p.fg,
    );
    painter.text(
        rect.max - Vec2::new(rect.width() / 2.0, 4.0),
        egui::Align2::CENTER_BOTTOM,
        x_label,
        egui::FontId::proportional(11.0),
        p.fg,
    );

    // Downsample data to at most one point per pixel
    let max_points = plot_rect.width().max(1.0) as usize;

    // Draw each series
    for (_name, data, color) in series {
        if data.is_empty() {
            continue;
        }

        let step = (data.len() as f32 / max_points as f32).max(1.0) as usize;
        let mut points = Vec::new();

        for (i, &y) in data.iter().enumerate().step_by(step) {
            let x = plot_rect.min.x + (i as f32 - min_x) / (max_x - min_x) * plot_rect.width();
            let y_pos = plot_rect.max.y - (y - min_y) / (max_y - min_y) * plot_rect.height();
            points.push(egui::pos2(x, y_pos));
        }

        // Also add the last point
        if let Some((i, &y)) = data.iter().enumerate().next_back() {
            let x = plot_rect.min.x + (i as f32 - min_x) / (max_x - min_x) * plot_rect.width();
            let y_pos = plot_rect.max.y - (y - min_y) / (max_y - min_y) * plot_rect.height();
            let last_point = egui::pos2(x, y_pos);
            if points.last() != Some(&last_point) {
                points.push(last_point);
            }
        }

        if points.len() >= 2 {
            // Draw fill area if requested. A filled area under a data curve
            // is usually concave, so it cannot be one convex polygon: build
            // a mesh of trapezoids instead.
            if fill {
                let fill_color =
                    Color32::from_rgba_unmultiplied(color.r(), color.g(), color.b(), 30);
                fill_under_curve(&painter, &points, plot_rect.max.y, fill_color);
            }

            // Un solo trazo: segmento a segmento, los tramos planos salían discontinuos.
            painter.add(egui::Shape::line(points, Stroke::new(2.0, *color)));
        }
    }

    if series.len() > 1 {
        let items: Vec<_> = series
            .iter()
            .map(|(name, _, color)| (*name, *color))
            .collect();
        paint_legend(&painter, rect, &items, p.fg);
    }

    rect
}

/// Draw a simple bar chart.
pub fn bar_chart(
    ui: &mut Ui,
    bins: &[(String, u64)],
    x_label: &str,
    y_label: &str,
    height: f32,
    color: Color32,
) -> Rect {
    let p = palette(ui);
    let available_width = ui.available_width().max(100.0);
    let (rect, response) =
        ui.allocate_exact_size(Vec2::new(available_width, height), egui::Sense::hover());
    response.widget_info(|| {
        let max = bins.iter().map(|b| b.1).max().unwrap_or(0);
        egui::WidgetInfo::labeled(
            egui::Role::Canvas,
            true,
            trf!(
                "Bar chart: {} versus {}, {} bars, maximum {}",
                "Gráfico de barras: {} frente a {}, {} barras, máximo {}",
                y_label,
                x_label,
                bins.len(),
                max
            ),
        )
    });
    let painter = ui.painter_at(rect);

    painter.rect_filled(rect, 4.0, p.surface);
    painter.rect_stroke(
        rect,
        4.0,
        Stroke::new(1.0, p.border),
        egui::StrokeKind::Outside,
    );

    if bins.is_empty() {
        painter.text(
            rect.center(),
            egui::Align2::CENTER_CENTER,
            tr!("No data", "Sin datos"),
            egui::FontId::proportional(14.0),
            p.fg_muted,
        );
        return rect;
    }

    let margin_left = 55.0;
    let margin_bottom = 35.0;
    let margin_top = 24.0;
    let margin_right = 15.0;

    let plot_rect = Rect::from_min_max(
        egui::pos2(rect.min.x + margin_left, rect.min.y + margin_top),
        egui::pos2(rect.max.x - margin_right, rect.max.y - margin_bottom),
    );

    let max = bins.iter().map(|(_, v)| *v).max().unwrap_or(1);
    paint_count_scale(&painter, plot_rect, max, p.fg_muted);
    let max_count = max as f32;
    let bar_width = plot_rect.width() / bins.len() as f32 * 0.8;
    let gap = plot_rect.width() / bins.len() as f32 * 0.2;

    for (i, (label, count)) in bins.iter().enumerate() {
        let x = plot_rect.min.x + i as f32 * (bar_width + gap) + gap / 2.0;
        let h = (*count as f32 / max_count) * plot_rect.height();
        let bar_rect = Rect::from_min_max(
            egui::pos2(x, plot_rect.max.y - h),
            egui::pos2(x + bar_width, plot_rect.max.y),
        );

        painter.rect_filled(bar_rect, 2.0, color);

        // Value on top, only when neighbouring values cannot collide
        if h > 15.0 && bar_width + gap >= 28.0 {
            painter.text(
                bar_rect.center_top() + Vec2::new(0.0, -8.0),
                egui::Align2::CENTER_BOTTOM,
                format!("{}", count),
                egui::FontId::proportional(9.0),
                p.fg,
            );
        }

        // X label (show subset to avoid overlap)
        if bins.len() <= 20 || i % (bins.len() / 10).max(1) == 0 {
            painter.text(
                Pos2::new(x + bar_width / 2.0, plot_rect.max.y + 8.0),
                egui::Align2::CENTER_TOP,
                label,
                egui::FontId::proportional(9.0),
                p.fg_muted,
            );
        }
    }

    // Axes
    painter.line_segment(
        [plot_rect.left_bottom(), plot_rect.left_top()],
        Stroke::new(1.0, p.fg_muted),
    );
    painter.line_segment(
        [plot_rect.left_bottom(), plot_rect.right_bottom()],
        Stroke::new(1.0, p.fg_muted),
    );

    // Axis labels
    painter.text(
        // Above the plot: at mid height it painted over the tick values.
        rect.min + Vec2::new(8.0, 4.0),
        egui::Align2::LEFT_TOP,
        y_label,
        egui::FontId::proportional(11.0),
        p.fg,
    );
    painter.text(
        rect.max - Vec2::new(rect.width() / 2.0, 4.0),
        egui::Align2::CENTER_BOTTOM,
        x_label,
        egui::FontId::proportional(11.0),
        p.fg,
    );

    rect
}

/// Draw a stacked bar chart (e.g., base composition per cycle).
pub fn stacked_bar_chart(
    ui: &mut Ui,
    series: &[(&str, &[u64], Color32)],
    x_label: &str,
    y_label: &str,
    height: f32,
    highlight: Option<ChartHighlight>,
) -> Rect {
    let p = palette(ui);
    let available_width = ui.available_width().max(100.0);
    let (rect, response) =
        ui.allocate_exact_size(Vec2::new(available_width, height), egui::Sense::hover());
    response.widget_info(|| {
        let cycles = series.first().map_or(0, |s| s.1.len());
        egui::WidgetInfo::labeled(
            egui::Role::Canvas,
            true,
            trf!(
                "Stacked bar chart: {} versus {}, {} series, {} positions",
                "Gráfico de barras apiladas: {} frente a {}, {} series, {} posiciones",
                y_label,
                x_label,
                series.len(),
                cycles
            ),
        )
    });
    let painter = ui.painter_at(rect);

    painter.rect_filled(rect, 4.0, p.surface);
    painter.rect_stroke(
        rect,
        4.0,
        Stroke::new(1.0, p.border),
        egui::StrokeKind::Outside,
    );

    if series.is_empty() || series[0].1.is_empty() {
        painter.text(
            rect.center(),
            egui::Align2::CENTER_CENTER,
            tr!("No data", "Sin datos"),
            egui::FontId::proportional(14.0),
            p.fg_muted,
        );
        return rect;
    }

    let num_cycles = series[0].1.len();
    let margin_left = 55.0;
    let margin_bottom = 35.0;
    let margin_top = 24.0;
    let margin_right = 15.0;

    let plot_rect = Rect::from_min_max(
        Pos2::new(rect.min.x + margin_left, rect.min.y + margin_top),
        Pos2::new(rect.max.x - margin_right, rect.max.y - margin_bottom),
    );

    paint_range_highlight(
        &painter,
        plot_rect,
        0.0,
        num_cycles as f32,
        highlight,
        p.selection,
    );

    // Compute totals per cycle for percentage scaling
    let mut max_total = 0u64;
    for i in 0..num_cycles {
        let total: u64 = series.iter().map(|(_, data, _)| data[i]).sum();
        max_total = max_total.max(total);
    }
    let max_total = max_total.max(1) as f32;

    // Bar width
    let bar_width = plot_rect.width() / num_cycles as f32 * 0.8;
    let gap = plot_rect.width() / num_cycles as f32 * 0.2;

    // Downsample X labels
    let label_step = (num_cycles / 15).max(1);

    for cycle in 0..num_cycles {
        let x = plot_rect.min.x + cycle as f32 * (bar_width + gap) + gap / 2.0;
        let mut y_bottom = plot_rect.max.y;

        // Draw each series stacked
        for (_, data, color) in series {
            let count = data[cycle];
            let h = (count as f32 / max_total) * plot_rect.height();
            let y_top = y_bottom - h;

            if h > 1.0 {
                let bar_rect =
                    Rect::from_min_max(Pos2::new(x, y_top), Pos2::new(x + bar_width, y_bottom));
                painter.rect_filled(bar_rect, 1.0, *color);
            }
            y_bottom = y_top;
        }

        // X label
        // The last cycle only when it is far enough from the previous label.
        if cycle % label_step == 0
            || (cycle == num_cycles - 1 && cycle % label_step > label_step / 2)
        {
            painter.text(
                Pos2::new(x + bar_width / 2.0, plot_rect.max.y + 8.0),
                egui::Align2::CENTER_TOP,
                (cycle + 1).to_string(),
                egui::FontId::proportional(9.0),
                p.fg_muted,
            );
        }
    }

    // Axes
    painter.line_segment(
        [plot_rect.left_bottom(), plot_rect.left_top()],
        Stroke::new(1.0, p.fg_muted),
    );
    painter.line_segment(
        [plot_rect.left_bottom(), plot_rect.right_bottom()],
        Stroke::new(1.0, p.fg_muted),
    );

    // Axis labels
    painter.text(
        // Above the plot: at mid height it painted over the tick values.
        rect.min + Vec2::new(8.0, 4.0),
        egui::Align2::LEFT_TOP,
        y_label,
        egui::FontId::proportional(11.0),
        p.fg,
    );
    painter.text(
        rect.max - Vec2::new(rect.width() / 2.0, 4.0),
        egui::Align2::CENTER_BOTTOM,
        x_label,
        egui::FontId::proportional(11.0),
        p.fg,
    );

    let items: Vec<_> = series
        .iter()
        .map(|(name, _, color)| (*name, *color))
        .collect();
    paint_legend(&painter, rect, &items, p.fg);

    rect
}

/// Color palette for sequencing charts.
pub mod seq_colors {
    use egui::Color32;

    pub const FIDELITY: Color32 = Color32::from_rgb(0x2E, 0x86, 0xC1); // Blue
    pub const MEAN_Q: Color32 = Color32::from_rgb(0xE7, 0x4C, 0x3C); // Red
    pub const Q20_LINE: Color32 = Color32::from_rgb(0xF3, 0x9C, 0x12); // Orange
    pub const Q30_LINE: Color32 = Color32::from_rgb(0x27, 0xAE, 0x60); // Green

    pub const BASE_A: Color32 = Color32::from_rgb(0x27, 0xAE, 0x60); // Green
    pub const BASE_C: Color32 = Color32::from_rgb(0x2E, 0x86, 0xC1); // Blue
    pub const BASE_G: Color32 = Color32::from_rgb(0xF3, 0x9C, 0x12); // Orange
    pub const BASE_T: Color32 = Color32::from_rgb(0xE7, 0x4C, 0x3C); // Red
    pub const BASE_N: Color32 = Color32::from_rgb(0x95, 0xA5, 0xA6); // Gray
    pub const BASE_OTHER: Color32 = Color32::from_rgb(0x8E, 0x44, 0xAD); // Purple

    pub const QUALITY_LOW: Color32 = Color32::from_rgb(0xE7, 0x4C, 0x3C);
    pub const QUALITY_MID: Color32 = Color32::from_rgb(0xF3, 0x9C, 0x12);
    pub const QUALITY_HIGH: Color32 = Color32::from_rgb(0x27, 0xAE, 0x60);

    pub const GC_BAR: Color32 = Color32::from_rgb(0x8E, 0x44, 0xAD);
    pub const LENGTH_BAR: Color32 = Color32::from_rgb(0x34, 0x49, 0x5E);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nice_step_rounds_to_1_2_5() {
        assert_eq!(nice_step(100.0), 20.0);
        assert_eq!(nice_step(3.0), 1.0);
        assert_eq!(nice_step(17.4), 5.0);
        assert_eq!(nice_step(0.5), 0.1);
    }

    #[test]
    fn position_chart_labels_use_base_positions() {
        // Sample 0 covers bases 1..=50, sample 3 starts at base 151.
        assert_eq!(x_tick_label(0, 50), "1");
        assert_eq!(x_tick_label(3, 50), "151");
        assert_eq!(x_tick_label(7, 1), "8");

        // 2 000 samples of 5 bp in a narrow chart merge by minimum: the gap survives.
        let mut depth = vec![30.0_f32; 2000];
        depth[1234] = 0.0;
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(400.0, 300.0))
            .with_accessibility_check(false)
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui(|ui| {
                let rect = position_chart(
                    ui,
                    &[("d", depth.as_slice(), Color32::RED)],
                    5,
                    "x",
                    "y",
                    200.0,
                );
                assert!(rect.height() >= 200.0);
            });
        harness.run_steps(2);
    }

    #[test]
    fn chart_highlight_normalizes_reversed_ranges() {
        assert_eq!(
            ChartHighlight::new(8, 3),
            ChartHighlight { start: 3, end: 8 }
        );
    }

    #[test]
    fn charts_announce_their_data() {
        use egui_kittest::kittest::Queryable;
        crate::i18n::set_lang(crate::i18n::Lang::En);
        let bins = vec![("a".to_owned(), 3u64), ("b".to_owned(), 9)];
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(500.0, 400.0))
            .with_accessibility_check(false)
            .build_ui(move |ui| {
                bar_chart(ui, &bins, "Quality", "Reads", 120.0, Color32::GRAY);
            });
        harness.run();
        harness.get_by_label_contains("Bar chart: Reads versus Quality, 2 bars, maximum 9");
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        harness.run();
        harness.get_by_label_contains("máximo 9");
        crate::i18n::set_lang(crate::i18n::Lang::En);
    }
}
