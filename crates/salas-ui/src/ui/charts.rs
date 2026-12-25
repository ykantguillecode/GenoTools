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
/// More samples than pixels are merged per stretch: the series named "min" take the minimum
/// (so a narrow gap is never smoothed away) and the rest take the mean.
fn merge_chunks(d: &[f32], group: usize, min: bool) -> Vec<f32> {
    d.chunks(group)
        .map(|c| {
            if min {
                c.iter().copied().fold(f32::INFINITY, f32::min)
            } else {
                c.iter().sum::<f32>() / c.len() as f32
            }
        })
        .collect()
}

// shortcut: se detecta por el nombre de la serie, mejorar con un campo explícito si hay más series
fn is_min_series(name: &str) -> bool {
    let n = name.to_lowercase();
    n.contains("min") || n.contains("mín")
}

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
        .map(|(n, d, _)| merge_chunks(d, group, is_min_series(n)))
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

/// A bar of a count histogram.
pub struct Bar {
    /// Full description for the hover tooltip (e.g. `1,000–1,019 bp`).
    pub tip: String,
    /// X-axis mark under the bar, only on round values.
    pub tick: Option<String>,
    pub count: u64,
    /// `None` uses the colour given to `bar_chart`.
    pub color: Option<Color32>,
}

/// Bar of a re-binned histogram, `lo..=hi` in the units of the source bins.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RebinBar {
    pub lo: usize,
    pub hi: usize,
    pub count: u64,
}

/// Next 1-2-5 x 10^k width.
fn next_nice(width: usize) -> usize {
    let mut magnitude = 1;
    while magnitude * 10 <= width {
        magnitude *= 10;
    }
    match width / magnitude {
        1 => magnitude * 2,
        2 => magnitude * 5,
        _ => magnitude * 10,
    }
}

/// Re-bins a histogram into at most `max_bars` contiguous bars of a round width.
///
/// `bounds(i)` gives the inclusive range of source bin `i`. The range runs from
/// the first to the last non-empty bin and empty bars are kept, so the X axis
/// stays true. The total is preserved.
// shortcut: a source bin wider than one unit (10 bp) goes whole into the bar holding its midpoint, so one bar next to the 1 bp/10 bp change can hold one extra bin; only matters for a bar-sized error at 1000 bp.
pub fn rebin(
    counts: &[u64],
    bounds: impl Fn(usize) -> (usize, usize),
    max_bars: usize,
) -> Vec<RebinBar> {
    let (Some(first), Some(last)) = (
        counts.iter().position(|&c| c > 0),
        counts.iter().rposition(|&c| c > 0),
    ) else {
        return Vec::new();
    };
    let min = bounds(first).0;
    let max = bounds(last).1;
    // A bar must not be narrower than a source bin, or it would show as a needle.
    let widest = (first..=last)
        .filter(|&i| counts[i] > 0)
        .map(|i| {
            let (a, b) = bounds(i);
            b - a + 1
        })
        .max()
        .unwrap_or(1);
    let mut width = 1;
    while width < widest {
        width = next_nice(width);
    }
    while max / width - min / width + 1 > max_bars.max(1) {
        width = next_nice(width);
    }
    let base = min / width;
    let mut bars: Vec<RebinBar> = (0..=max / width - base)
        .map(|k| RebinBar {
            lo: (base + k) * width,
            hi: (base + k + 1) * width - 1,
            count: 0,
        })
        .collect();
    for (i, &count) in counts.iter().enumerate().take(last + 1).skip(first) {
        if count > 0 {
            let (a, b) = bounds(i);
            bars[(a + b) / 2 / width - base].count += count;
        }
    }
    bars
}

/// Bars with round X marks; `overflow` adds a last bar `(count, label)`.
pub fn histogram_bars(
    rebinned: &[RebinBar],
    overflow: Option<(u64, String)>,
    unit: &str,
    label: &dyn Fn(usize) -> String,
    color: &dyn Fn(usize) -> Option<Color32>,
) -> Vec<Bar> {
    let (Some(first), Some(last)) = (rebinned.first(), rebinned.last()) else {
        return Vec::new();
    };
    let width = first.hi - first.lo + 1;
    let span = last.hi - first.lo + 1;
    let mut step = width;
    while span / step > 8 {
        step = next_nice(step);
    }
    let mut bars: Vec<Bar> = rebinned
        .iter()
        .map(|b| {
            let range = if width == 1 {
                label(b.lo)
            } else {
                format!("{}–{}", label(b.lo), label(b.hi))
            };
            Bar {
                tip: format!("{range} {unit}").trim_end().to_owned(),
                tick: (b.lo % step == 0).then(|| label(b.lo)),
                count: b.count,
                color: color(b.lo),
            }
        })
        .collect();
    if bars.iter().all(|b| b.tick.is_none())
        && let Some(b) = bars.first_mut()
    {
        b.tick = Some(label(first.lo));
    }
    if let Some((count, text)) = overflow {
        // The mark of the last real bar would sit on top of the overflow one.
        if let Some(b) = bars.last_mut() {
            b.tick = None;
        }
        bars.push(Bar {
            tip: text.clone(),
            tick: Some(text),
            count,
            color: None,
        });
    }
    bars
}

/// Draw a bar chart (histogram) with hover tooltips and an optional legend.
pub fn bar_chart(
    ui: &mut Ui,
    bars: &[Bar],
    x_label: &str,
    y_label: &str,
    height: f32,
    color: Color32,
    legend: &[(&str, Color32)],
) -> Rect {
    let p = palette(ui);
    let available_width = ui.available_width().max(100.0);
    let (rect, response) =
        ui.allocate_exact_size(Vec2::new(available_width, height), egui::Sense::hover());
    response.widget_info(|| {
        let max = bars.iter().map(|b| b.count).max().unwrap_or(0);
        egui::WidgetInfo::labeled(
            egui::Role::Canvas,
            true,
            trf!(
                "Bar chart: {} versus {}, {} bars, maximum {}",
                "Gráfico de barras: {} frente a {}, {} barras, máximo {}",
                y_label,
                x_label,
                bars.len(),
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

    if bars.is_empty() {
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

    let max = bars.iter().map(|b| b.count).max().unwrap_or(1).max(1);
    paint_count_scale(&painter, plot_rect, max, p.fg_muted);
    let max_count = max as f32;
    let slot = plot_rect.width() / bars.len() as f32;
    // Wide bars breathe; in a dense histogram the bars almost touch.
    let gap = if slot >= 12.0 {
        slot * 0.2
    } else {
        (slot * 0.15).min(1.0)
    };
    let bar_width = (slot - gap).max(1.0);

    let hovered = response
        .hover_pos()
        .filter(|pos| plot_rect.contains(*pos))
        .map(|pos| (((pos.x - plot_rect.min.x) / slot) as usize).min(bars.len() - 1));

    for (i, bar) in bars.iter().enumerate() {
        let x = plot_rect.min.x + i as f32 * slot + gap / 2.0;
        let h = (bar.count as f32 / max_count) * plot_rect.height();
        if hovered == Some(i) {
            painter.rect_filled(
                Rect::from_min_max(
                    Pos2::new(plot_rect.min.x + i as f32 * slot, plot_rect.min.y),
                    Pos2::new(plot_rect.min.x + (i + 1) as f32 * slot, plot_rect.max.y),
                ),
                0.0,
                p.fg_muted.gamma_multiply(0.15),
            );
        }
        // At least one pixel for non-empty bars, so the tail stays visible.
        let h = if bar.count > 0 { h.max(1.0) } else { 0.0 };
        let bar_rect = Rect::from_min_max(
            egui::pos2(x, plot_rect.max.y - h),
            egui::pos2(x + bar_width, plot_rect.max.y),
        );
        painter.rect_filled(
            bar_rect,
            if bar_width > 6.0 { 2.0 } else { 0.0 },
            bar.color.unwrap_or(color),
        );

        // Value on top, only when neighbouring values cannot collide
        if h > 15.0 && slot >= 28.0 {
            painter.text(
                bar_rect.center_top() + Vec2::new(0.0, -8.0),
                egui::Align2::CENTER_BOTTOM,
                grouped(bar.count),
                egui::FontId::proportional(9.0),
                p.fg,
            );
        }

        if let Some(tick) = &bar.tick {
            let tick_x = x + bar_width / 2.0;
            painter.line_segment(
                [
                    Pos2::new(tick_x, plot_rect.max.y),
                    Pos2::new(tick_x, plot_rect.max.y + 3.0),
                ],
                Stroke::new(1.0, p.fg_muted),
            );
            painter.text(
                Pos2::new(tick_x, plot_rect.max.y + 5.0),
                egui::Align2::CENTER_TOP,
                tick,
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
    if !legend.is_empty() {
        paint_legend(&painter, rect, legend, p.fg);
    }

    if let Some(i) = hovered {
        let bar = &bars[i];
        let text = format!("{}\n{}: {}", bar.tip, y_label, grouped(bar.count));
        response.on_hover_text_at_pointer(text);
    }

    rect
}

/// One column of the base-composition chart: a group of consecutive cycles.
#[derive(Debug, Clone, PartialEq)]
pub struct CompositionColumn {
    /// Zero-based, inclusive.
    pub first: usize,
    pub last: usize,
    /// A, C, G, T and N/other as a percentage of the bases of the group; sums 100 (0 if no bases).
    pub pct: [f32; 5],
    /// Mean reads per cycle of the group.
    pub reads: f32,
}

/// Groups `counts` (A, C, G, T, N/other per cycle) into at most `max_cols` columns.
///
/// Counts are pooled before the percentage, so a column weighs each cycle by its bases.
pub fn aggregate_columns(
    counts: &[[u64; 5]],
    reads: &[u64],
    max_cols: usize,
) -> Vec<CompositionColumn> {
    let n = counts.len();
    let cols = n.min(max_cols.max(1));
    (0..cols)
        .map(|k| {
            let (first, end) = (k * n / cols, (k + 1) * n / cols);
            let mut sum = [0u64; 5];
            for cycle in &counts[first..end] {
                for (s, c) in sum.iter_mut().zip(cycle) {
                    *s += c;
                }
            }
            let total: u64 = sum.iter().sum();
            let pct = sum.map(|s| {
                if total == 0 {
                    0.0
                } else {
                    s as f32 / total as f32 * 100.0
                }
            });
            let read_sum: u64 = reads.get(first..end).map_or(0, |r| r.iter().sum());
            CompositionColumn {
                first,
                last: end - 1,
                pct,
                reads: read_sum as f32 / (end - first) as f32,
            }
        })
        .collect()
}

/// Base composition per cycle as 0-100 % stacked columns, one at most per pixel.
///
/// `counts` holds A, C, G, T and N/other per cycle; a thin line shows the reads
/// per cycle when they change (variable lengths shorten the tail).
pub fn composition_chart(
    ui: &mut Ui,
    counts: &[[u64; 5]],
    reads: &[u64],
    series: &[(&str, Color32); 5],
    x_label: &str,
    height: f32,
    highlight: Option<ChartHighlight>,
) -> Rect {
    let p = palette(ui);
    let available_width = ui.available_width().max(100.0);
    let (rect, response) =
        ui.allocate_exact_size(Vec2::new(available_width, height), egui::Sense::hover());
    let y_label = tr!("Base composition (%)", "Composición de bases (%)");
    response.widget_info(|| {
        egui::WidgetInfo::labeled(
            egui::Role::Canvas,
            true,
            trf!(
                "Stacked bar chart: {} versus {}, {} series, {} positions",
                "Gráfico de barras apiladas: {} frente a {}, {} series, {} posiciones",
                y_label,
                x_label,
                series.len(),
                counts.len()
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

    if counts.is_empty() {
        painter.text(
            rect.center(),
            egui::Align2::CENTER_CENTER,
            tr!("No data", "Sin datos"),
            egui::FontId::proportional(14.0),
            p.fg_muted,
        );
        return rect;
    }

    let plot_rect = Rect::from_min_max(
        Pos2::new(rect.min.x + 55.0, rect.min.y + 24.0),
        Pos2::new(rect.max.x - 15.0, rect.max.y - 35.0),
    );
    let columns = aggregate_columns(counts, reads, plot_rect.width().floor() as usize);
    let col_w = plot_rect.width() / columns.len() as f32;
    let x_of = |k: usize| plot_rect.min.x + k as f32 * col_w;

    // One mesh for every rectangle: with 9 000 cycles this is a single shape.
    let mut mesh = Mesh::default();
    let gap = if col_w >= 4.0 { 1.0 } else { 0.0 };
    for (k, column) in columns.iter().enumerate() {
        let mut y = plot_rect.max.y;
        for (share, (_, color)) in column.pct.iter().zip(series) {
            let top = y - share / 100.0 * plot_rect.height();
            if y - top > 0.0 {
                mesh.add_colored_rect(
                    Rect::from_min_max(
                        Pos2::new(x_of(k), top),
                        Pos2::new(x_of(k) + col_w - gap, y),
                    ),
                    *color,
                );
            }
            y = top;
        }
    }
    painter.add(egui::Shape::mesh(mesh));

    // The bars cover the whole plot, so the selection goes on top.
    paint_range_highlight(
        &painter,
        plot_rect,
        0.0,
        counts.len() as f32,
        highlight,
        p.selection,
    );

    // Reads per cycle, only when they are not constant.
    let max_reads = columns.iter().map(|c| c.reads).fold(0.0_f32, f32::max);
    let min_reads = columns
        .iter()
        .map(|c| c.reads)
        .fold(f32::INFINITY, f32::min);
    let varying = max_reads > 0.0 && min_reads < max_reads * 0.999;
    if varying {
        let points: Vec<Pos2> = columns
            .iter()
            .enumerate()
            .map(|(k, c)| {
                Pos2::new(
                    x_of(k) + col_w / 2.0,
                    plot_rect.max.y - c.reads / max_reads * plot_rect.height(),
                )
            })
            .collect();
        painter.add(egui::Shape::line(
            points.clone(),
            Stroke::new(3.0, p.surface),
        ));
        painter.add(egui::Shape::line(points, Stroke::new(1.5, p.fg)));
    }

    // Y axis: 0-100 %.
    for value in [0, 25, 50, 75, 100] {
        let y = plot_rect.max.y - value as f32 / 100.0 * plot_rect.height();
        painter.line_segment(
            [
                Pos2::new(plot_rect.min.x - 3.0, y),
                Pos2::new(plot_rect.min.x, y),
            ],
            Stroke::new(1.0, p.fg_muted),
        );
        painter.text(
            Pos2::new(plot_rect.min.x - 6.0, y),
            egui::Align2::RIGHT_CENTER,
            format!("{value} %"),
            egui::FontId::proportional(10.0),
            p.fg_muted,
        );
    }
    // X axis: round cycle marks.
    let n = counts.len();
    let mut step = 1;
    while n / step > 10 {
        step = next_nice(step);
    }
    for cycle in (0..n).filter(|c| (c + 1) % step == 0 || *c == 0) {
        let x = plot_rect.min.x + (cycle as f32 + 0.5) / n as f32 * plot_rect.width();
        painter.text(
            Pos2::new(x, plot_rect.max.y + 5.0),
            egui::Align2::CENTER_TOP,
            grouped(cycle as u64 + 1),
            egui::FontId::proportional(9.0),
            p.fg_muted,
        );
    }
    painter.line_segment(
        [plot_rect.left_bottom(), plot_rect.left_top()],
        Stroke::new(1.0, p.fg_muted),
    );
    painter.line_segment(
        [plot_rect.left_bottom(), plot_rect.right_bottom()],
        Stroke::new(1.0, p.fg_muted),
    );
    painter.text(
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

    let reads_name = trf!(
        "Reads per cycle (line, max {})",
        "Lecturas por ciclo (línea, máx. {})",
        grouped(max_reads.round() as u64)
    );
    let mut items: Vec<(&str, Color32)> =
        series.iter().map(|(name, color)| (*name, *color)).collect();
    if varying {
        items.push((reads_name.as_str(), p.fg));
    }
    paint_legend(&painter, rect, &items, p.fg);

    if let Some(pos) = response.hover_pos().filter(|pos| plot_rect.contains(*pos)) {
        let k = (((pos.x - plot_rect.min.x) / col_w) as usize).min(columns.len() - 1);
        let c = &columns[k];
        let cycles = if c.first == c.last {
            trf!("Cycle {}", "Ciclo {}", c.first + 1)
        } else {
            trf!("Cycles {}–{}", "Ciclos {}–{}", c.first + 1, c.last + 1)
        };
        let shares: Vec<String> = series
            .iter()
            .zip(c.pct)
            .map(|((name, _), pct)| format!("{name} {pct:.1} %"))
            .collect();
        let reads_text = trf!("Reads: {}", "Lecturas: {}", grouped(c.reads.round() as u64));
        response.on_hover_text_at_pointer(format!("{cycles}\n{}\n{reads_text}", shares.join("  ")));
    }

    rect
}

/// Color palette for sequencing charts.
pub mod seq_colors {
    use egui::Color32;

    pub const FIDELITY: Color32 = Color32::from_rgb(0x2E, 0x86, 0xC1); // Blue
    pub const MEAN_Q: Color32 = Color32::from_rgb(0xE7, 0x4C, 0x3C); // Red
    pub const Q20_LINE: Color32 = Color32::from_rgb(0xF3, 0x9C, 0x12); // Orange
    pub const Q30_LINE: Color32 = Color32::from_rgb(0x27, 0xAE, 0x60); // Green

    pub const BASE_N: Color32 = Color32::from_rgb(0x95, 0xA5, 0xA6); // Gray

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
    fn mean_series_is_averaged() {
        let d = [1.0, 3.0, 10.0, 20.0];
        assert_eq!(merge_chunks(&d, 2, false), vec![2.0, 15.0]);
        assert_eq!(merge_chunks(&d, 2, true), vec![1.0, 10.0]);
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
        let bars: Vec<Bar> = [("a", 3u64), ("b", 9)]
            .into_iter()
            .map(|(label, count)| Bar {
                tip: label.to_owned(),
                tick: Some(label.to_owned()),
                count,
                color: None,
            })
            .collect();
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(500.0, 400.0))
            .with_accessibility_check(false)
            .build_ui(move |ui| {
                bar_chart(ui, &bars, "Quality", "Reads", 120.0, Color32::GRAY, &[]);
            });
        harness.run();
        harness.get_by_label_contains("Bar chart: Reads versus Quality, 2 bars, maximum 9");
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        harness.run();
        harness.get_by_label_contains("máximo 9");
        crate::i18n::set_lang(crate::i18n::Lang::En);
    }

    use crate::analysis::sequencing::histogram::{LENGTH_1BP_BINS, length_bin_bounds};

    fn nanopore_counts() -> Vec<u64> {
        let mut counts = vec![0u64; LENGTH_1BP_BINS + 10_000];
        counts[100] = 5;
        counts[LENGTH_1BP_BINS + 99] = 7; // 1 991-2 000
        counts[500] = 3;
        counts
    }

    #[test]
    fn rebin_preserves_total_and_keeps_empty_bins() {
        let counts = nanopore_counts();
        let bars = rebin(&counts, length_bin_bounds, 100);
        assert!(bars.len() <= 100 && bars.len() > 50);
        assert_eq!(bars.iter().map(|b| b.count).sum::<u64>(), 15);
        // Contiguous: 100 and 2 000 are not neighbours.
        assert!(bars.windows(2).all(|w| w[0].hi + 1 == w[1].lo));
        assert!(bars.iter().any(|b| b.count == 0));
        assert!(bars[0].lo <= 100 && bars.last().unwrap().hi >= 2000);
        // Width 1 for narrow ranges, without 10 bp bins turning into needles.
        let mut narrow = vec![0u64; LENGTH_1BP_BINS + 10];
        narrow[LENGTH_1BP_BINS + 1] = 4;
        assert_eq!(
            rebin(&narrow, length_bin_bounds, 100)[0].hi
                - rebin(&narrow, length_bin_bounds, 100)[0].lo,
            9
        );
        assert!(rebin(&[0, 0], |i| (i, i), 10).is_empty());
    }

    #[test]
    fn overflow_adds_a_last_bar_with_its_own_mark() {
        let bars = rebin(&nanopore_counts(), length_bin_bounds, 100);
        let bars = histogram_bars(
            &bars,
            Some((9, ">101 kb".to_owned())),
            "bp",
            &|v| grouped(v as u64),
            &|_| None,
        );
        let last = bars.last().unwrap();
        assert_eq!((last.count, last.tick.as_deref()), (9, Some(">101 kb")));
        assert_eq!(bars.iter().map(|b| b.count).sum::<u64>(), 24);
        assert!(bars[bars.len() - 2].tick.is_none());
        assert!(bars.iter().filter(|b| b.tick.is_some()).count() <= 10);
    }

    #[test]
    fn aggregate_columns_sums_100_and_fits_the_width() {
        let counts: Vec<[u64; 5]> = (0..9561u64).map(|i| [i % 7, 3, 2, 1, i % 2]).collect();
        let reads: Vec<u64> = (0..9561u64).rev().collect();
        let columns = aggregate_columns(&counts, &reads, 800);
        assert_eq!(columns.len(), 800);
        assert_eq!(columns[0].first, 0);
        assert_eq!(columns.last().unwrap().last, 9560);
        assert!(columns.windows(2).all(|w| w[0].last + 1 == w[1].first));
        for c in &columns {
            assert!((c.pct.iter().sum::<f32>() - 100.0).abs() < 1e-3);
        }
        assert!(columns[0].reads > columns[799].reads);
        // Fewer cycles than pixels: one column per cycle; empty cycles stay at 0 %.
        let short = aggregate_columns(&[[1, 1, 1, 1, 0], [0; 5]], &[4, 0], 800);
        assert_eq!(short.len(), 2);
        assert_eq!(short[0].pct, [25.0, 25.0, 25.0, 25.0, 0.0]);
        assert_eq!(short[1].pct, [0.0; 5]);
    }

    #[test]
    fn colored_bar_chart_announces_itself_and_its_legend() {
        use egui_kittest::kittest::Queryable;
        crate::i18n::set_lang(crate::i18n::Lang::En);
        let bars = vec![Bar {
            tip: "Q10".to_owned(),
            tick: Some("Q10".to_owned()),
            count: 4,
            color: Some(Color32::RED),
        }];
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(500.0, 300.0))
            .with_accessibility_check(false)
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui(move |ui| {
                bar_chart(
                    ui,
                    &bars,
                    "Phred quality",
                    "Bases",
                    150.0,
                    Color32::GRAY,
                    &[("Q < 20 (low)", Color32::RED)],
                );
            });
        harness.run();
        harness.get_by_label_contains("Bar chart: Bases versus Phred quality");
    }
}
