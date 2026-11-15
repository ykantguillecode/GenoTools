//! Chart primitives for egui using the painter.
//!
//! Provides line charts, bar charts, and stacked bar charts that integrate
//! with the application theme and work in both light and dark modes.

use crate::ui::theme::palette;
use egui::{Color32, Pos2, Rect, Sense, Stroke, Ui, Vec2};

/// Draw a line chart with one or more series.
pub fn line_chart(
    ui: &mut Ui,
    series: &[(&str, &[f32], Color32)],
    x_label: &str,
    y_label: &str,
    y_range: Option<(f32, f32)>,
    reference_lines: &[(f32, Color32, &str)],
    height: f32,
) -> Rect {
    let p = palette(ui);
    let available_width = ui.available_width().max(100.0);
    let rect = ui
        .allocate_exact_size(Vec2::new(available_width, height), egui::Sense::hover())
        .0;

    let painter = ui.painter_at(rect);

    // Background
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
            "Sin datos",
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

    // Apply reference lines to y range
    for (y, _, _) in reference_lines {
        min_y = f32::min(min_y, *y);
        max_y = f32::max(max_y, *y);
    }

    // Override with provided range
    if let Some((y_min, y_max)) = y_range {
        min_y = y_min;
        max_y = y_max;
    }

    // Add padding
    let y_padding = f32::max(max_y - min_y, 1.0) * 0.05;
    min_y -= y_padding;
    max_y += y_padding;

    let x_padding = f32::max(max_x - min_x, 1.0) * 0.02;
    min_x -= x_padding;
    max_x += x_padding;

    // Margins for axes
    let margin_left = 55.0;
    let margin_bottom = 35.0;
    let margin_top = 15.0;
    let margin_right = 15.0;

    let plot_rect = Rect::from_min_max(
        Pos2::new(rect.min.x + margin_left, rect.min.y + margin_top),
        Pos2::new(rect.max.x - margin_right, rect.max.y - margin_bottom),
    );

    // Draw grid lines and Y axis labels
    let num_y_ticks = 5;
    for i in 0..=num_y_ticks {
        let t = i as f32 / num_y_ticks as f32;
        let y = plot_rect.max.y - t * plot_rect.height();
        let value = min_y + t * (max_y - min_y);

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
            format!("{:.1}", value),
            egui::FontId::proportional(10.0),
            p.fg_muted,
        );
    }

    // X axis labels (downsample)
    let num_x_ticks = 6;
    for i in 0..=num_x_ticks {
        let t = i as f32 / num_x_ticks as f32;
        let x = plot_rect.min.x + t * plot_rect.width();
        let data_idx = (min_x + t * (max_x - min_x)).round() as usize;

        painter.text(
            plot_rect.max + Vec2::new(0.0, 8.0) + Vec2::new(x - plot_rect.max.x, 0.0),
            egui::Align2::CENTER_TOP,
            data_idx.to_string(),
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
        rect.min + Vec2::new(8.0, rect.height() / 2.0),
        egui::Align2::LEFT_CENTER,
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
            for i in 0..points.len() - 1 {
                painter.line_segment([points[i], points[i + 1]], Stroke::new(2.0, *color));
            }
        }
    }

    // Legend
    if series.len() > 1 {
        let legend_x = plot_rect.min.x + 10.0;
        let legend_y = plot_rect.min.y + 10.0;
        for (i, (name, _, color)) in series.iter().enumerate() {
            let item_y = legend_y + i as f32 * 18.0;
            painter.rect_filled(
                Rect::from_min_size(egui::pos2(legend_x, item_y), Vec2::new(12.0, 12.0)),
                2.0,
                *color,
            );
            painter.text(
                egui::pos2(legend_x + 16.0, item_y + 6.0),
                egui::Align2::LEFT_CENTER,
                *name,
                egui::FontId::proportional(10.0),
                p.fg,
            );
        }
    }

    rect
}

/// Data for a quality score percentile chart (min, Q1, median, Q3, max per position).
#[derive(Debug, Clone)]
pub struct QualityPercentileData {
    pub cycle: usize,
    pub min: f32,
    pub q1: f32,
    pub median: f32,
    pub q3: f32,
    pub max: f32,
}

/// Draw a quality score percentile chart (box-plot style per position) like SnapGene.
/// Shows min, Q1, median, Q3, max as a vertical box with whiskers per cycle.
pub fn quality_percentile_chart(ui: &mut Ui, data: &[QualityPercentileData], height: f32) -> Rect {
    let p = palette(ui);
    let available_width = ui.available_width().max(100.0);
    let rect = ui
        .allocate_exact_size(Vec2::new(available_width, height), Sense::hover())
        .0;
    let painter = ui.painter_at(rect);

    painter.rect_filled(rect, 4.0, p.surface);
    painter.rect_stroke(
        rect,
        4.0,
        Stroke::new(1.0, p.border),
        egui::StrokeKind::Outside,
    );

    if data.is_empty() {
        painter.text(
            rect.center(),
            egui::Align2::CENTER_CENTER,
            "Sin datos",
            egui::FontId::proportional(14.0),
            p.fg_muted,
        );
        return rect;
    }

    let margin_left = 55.0;
    let margin_bottom = 35.0;
    let margin_top = 15.0;
    let margin_right = 15.0;

    let plot_rect = Rect::from_min_max(
        Pos2::new(rect.min.x + margin_left, rect.min.y + margin_top),
        Pos2::new(rect.max.x - margin_right, rect.max.y - margin_bottom),
    );

    // Y range: 0 to max Q score (typically 40-45)
    let max_y = data.iter().map(|d| d.max).fold(0.0, f32::max).max(40.0);
    let min_y = 0.0_f32;

    // Y grid lines and labels (Q10, Q20, Q30, Q40)
    for q in [10.0, 20.0, 30.0, 40.0] {
        if q > max_y {
            continue;
        }
        let t = (q - min_y) / (max_y - min_y);
        let y = plot_rect.max.y - t * plot_rect.height();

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
            format!("Q{:.0}", q),
            egui::FontId::proportional(10.0),
            p.fg_muted,
        );
    }

    // X axis labels
    let num_x_ticks = 10;
    for i in 0..=num_x_ticks {
        let t = i as f32 / num_x_ticks as f32;
        let x = plot_rect.min.x + t * plot_rect.width();
        let data_idx = (t * (data.len() - 1) as f32).round() as usize;
        let data_idx = data_idx.min(data.len() - 1);

        painter.text(
            plot_rect.max + Vec2::new(0.0, 8.0) + Vec2::new(x - plot_rect.max.x, 0.0),
            egui::Align2::CENTER_TOP,
            data[data_idx].cycle.to_string(),
            egui::FontId::proportional(10.0),
            p.fg_muted,
        );
    }

    // Reference lines Q20, Q30
    for (q, color, label) in [
        (20.0, seq_colors::Q20_LINE, "Q20"),
        (30.0, seq_colors::Q30_LINE, "Q30"),
    ] {
        if q > max_y {
            continue;
        }
        let t = (q - min_y) / (max_y - min_y);
        let y_pos = plot_rect.max.y - t * plot_rect.height();
        painter.line_segment(
            [
                plot_rect.min + Vec2::new(0.0, y_pos - plot_rect.min.y),
                plot_rect.max - Vec2::new(0.0, plot_rect.max.y - y_pos),
            ],
            Stroke::new(1.0, color),
        );
        painter.text(
            plot_rect.max + Vec2::new(-5.0, y_pos - plot_rect.max.y - 4.0),
            egui::Align2::RIGHT_CENTER,
            label,
            egui::FontId::proportional(9.0),
            color,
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
        rect.min + Vec2::new(8.0, rect.height() / 2.0),
        egui::Align2::LEFT_CENTER,
        "Calidad Phred",
        egui::FontId::proportional(11.0),
        p.fg,
    );
    painter.text(
        rect.max - Vec2::new(rect.width() / 2.0, 4.0),
        egui::Align2::CENTER_BOTTOM,
        "Posición (ciclo)",
        egui::FontId::proportional(11.0),
        p.fg,
    );

    // Draw box plots for each cycle
    let num_cycles = data.len();
    let bar_width = plot_rect.width() / num_cycles as f32 * 0.6;
    let gap = plot_rect.width() / num_cycles as f32 * 0.4;

    for (i, d) in data.iter().enumerate() {
        let x_center = plot_rect.min.x + i as f32 * (bar_width + gap) + gap / 2.0 + bar_width / 2.0;
        let x_left = x_center - bar_width / 2.0;
        let x_right = x_center + bar_width / 2.0;

        // Map Q values to Y positions
        let y_min = plot_rect.max.y - (d.min - min_y) / (max_y - min_y) * plot_rect.height();
        let y_q1 = plot_rect.max.y - (d.q1 - min_y) / (max_y - min_y) * plot_rect.height();
        let y_median = plot_rect.max.y - (d.median - min_y) / (max_y - min_y) * plot_rect.height();
        let y_q3 = plot_rect.max.y - (d.q3 - min_y) / (max_y - min_y) * plot_rect.height();
        let y_max = plot_rect.max.y - (d.max - min_y) / (max_y - min_y) * plot_rect.height();

        // Whiskers (min to Q1, Q3 to max)
        painter.line_segment(
            [Pos2::new(x_center, y_min), Pos2::new(x_center, y_q1)],
            Stroke::new(1.0, seq_colors::MEAN_Q),
        );
        painter.line_segment(
            [Pos2::new(x_center, y_q3), Pos2::new(x_center, y_max)],
            Stroke::new(1.0, seq_colors::MEAN_Q),
        );

        // Whisker caps
        let cap_width = bar_width * 0.4;
        painter.line_segment(
            [
                Pos2::new(x_center - cap_width / 2.0, y_min),
                Pos2::new(x_center + cap_width / 2.0, y_min),
            ],
            Stroke::new(1.0, seq_colors::MEAN_Q),
        );
        painter.line_segment(
            [
                Pos2::new(x_center - cap_width / 2.0, y_max),
                Pos2::new(x_center + cap_width / 2.0, y_max),
            ],
            Stroke::new(1.0, seq_colors::MEAN_Q),
        );

        // Box (Q1 to Q3)
        let box_rect = Rect::from_min_max(Pos2::new(x_left, y_q3), Pos2::new(x_right, y_q1));
        painter.rect_filled(
            box_rect,
            1.0,
            Color32::from_rgba_unmultiplied(231, 76, 60, 60),
        ); // Semi-transparent red
        painter.rect_stroke(
            box_rect,
            1.0,
            Stroke::new(1.5, seq_colors::MEAN_Q),
            egui::StrokeKind::Outside,
        );

        // Median line
        painter.line_segment(
            [Pos2::new(x_left, y_median), Pos2::new(x_right, y_median)],
            Stroke::new(2.0, Color32::WHITE),
        );

        // Hover tooltip area (for future tooltip implementation)
        let _hover_rect = Rect::from_min_max(
            Pos2::new(x_left, plot_rect.min.y),
            Pos2::new(x_right, plot_rect.max.y),
        );
    }

    rect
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
) -> Rect {
    let p = palette(ui);
    let available_width = ui.available_width().max(100.0);
    let rect = ui
        .allocate_exact_size(Vec2::new(available_width, height), Sense::hover())
        .0;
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
            "Sin datos",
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

    // Apply reference lines to y range
    for (y, _, _) in reference_lines {
        min_y = f32::min(min_y, *y);
        max_y = f32::max(max_y, *y);
    }

    // Override with provided range
    if let Some((y_min, y_max)) = y_range {
        min_y = y_min;
        max_y = y_max;
    }

    // Add padding
    let y_padding = f32::max(max_y - min_y, 1.0) * 0.05;
    min_y -= y_padding;
    max_y += y_padding;

    let x_padding = f32::max(max_x - min_x, 1.0) * 0.02;
    min_x -= x_padding;
    max_x += x_padding;

    // Margins for axes
    let margin_left = 55.0;
    let margin_bottom = 35.0;
    let margin_top = 15.0;
    let margin_right = 15.0;

    let plot_rect = Rect::from_min_max(
        Pos2::new(rect.min.x + margin_left, rect.min.y + margin_top),
        Pos2::new(rect.max.x - margin_right, rect.max.y - margin_bottom),
    );

    // Draw grid lines and Y axis labels
    let num_y_ticks = 5;
    for i in 0..=num_y_ticks {
        let t = i as f32 / num_y_ticks as f32;
        let y = plot_rect.max.y - t * plot_rect.height();
        let value = min_y + t * (max_y - min_y);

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
            format!("{:.0}", value),
            egui::FontId::proportional(10.0),
            p.fg_muted,
        );
    }

    // X axis labels
    let num_x_ticks = 10;
    for i in 0..=num_x_ticks {
        let t = i as f32 / num_x_ticks as f32;
        let x = plot_rect.min.x + t * plot_rect.width();
        let data_idx = (min_x + t * (max_x - min_x)).round() as usize;

        painter.text(
            plot_rect.max + Vec2::new(0.0, 8.0) + Vec2::new(x - plot_rect.max.x, 0.0),
            egui::Align2::CENTER_TOP,
            data_idx.to_string(),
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
        rect.min + Vec2::new(8.0, rect.height() / 2.0),
        egui::Align2::LEFT_CENTER,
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
            // Draw fill area if requested
            if fill {
                let mut fill_points = points.clone();
                // Add bottom edge points
                fill_points.push(egui::pos2(points.last().unwrap().x, plot_rect.max.y));
                fill_points.push(egui::pos2(points.first().unwrap().x, plot_rect.max.y));
                fill_points.push(*points.first().unwrap());

                let fill_color =
                    Color32::from_rgba_unmultiplied(color.r(), color.g(), color.b(), 30);
                painter.add(egui::Shape::convex_polygon(
                    fill_points,
                    fill_color,
                    Stroke::NONE,
                ));
            }

            // Draw line
            for i in 0..points.len() - 1 {
                painter.line_segment([points[i], points[i + 1]], Stroke::new(2.0, *color));
            }
        }
    }

    // Legend
    if series.len() > 1 {
        let legend_x = plot_rect.min.x + 10.0;
        let legend_y = plot_rect.min.y + 10.0;
        for (i, (name, _, color)) in series.iter().enumerate() {
            let item_y = legend_y + i as f32 * 18.0;
            painter.rect_filled(
                Rect::from_min_size(egui::pos2(legend_x, item_y), Vec2::new(12.0, 12.0)),
                2.0,
                *color,
            );
            painter.text(
                egui::pos2(legend_x + 16.0, item_y + 6.0),
                egui::Align2::LEFT_CENTER,
                *name,
                egui::FontId::proportional(10.0),
                p.fg,
            );
        }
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
    let rect = ui
        .allocate_exact_size(Vec2::new(available_width, height), egui::Sense::hover())
        .0;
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
            "Sin datos",
            egui::FontId::proportional(14.0),
            p.fg_muted,
        );
        return rect;
    }

    let margin_left = 55.0;
    let margin_bottom = 35.0;
    let margin_top = 15.0;
    let margin_right = 15.0;

    let plot_rect = Rect::from_min_max(
        egui::pos2(rect.min.x + margin_left, rect.min.y + margin_top),
        egui::pos2(rect.max.x - margin_right, rect.max.y - margin_bottom),
    );

    let max_count = bins.iter().map(|(_, v)| *v).max().unwrap_or(1) as f32;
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

        // Value on top
        if h > 15.0 {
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
        rect.min + Vec2::new(8.0, rect.height() / 2.0),
        egui::Align2::LEFT_CENTER,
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
) -> Rect {
    let p = palette(ui);
    let available_width = ui.available_width().max(100.0);
    let rect = ui
        .allocate_exact_size(Vec2::new(available_width, height), egui::Sense::hover())
        .0;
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
            "Sin datos",
            egui::FontId::proportional(14.0),
            p.fg_muted,
        );
        return rect;
    }

    let num_cycles = series[0].1.len();
    let margin_left = 55.0;
    let margin_bottom = 35.0;
    let margin_top = 15.0;
    let margin_right = 15.0;

    let plot_rect = Rect::from_min_max(
        Pos2::new(rect.min.x + margin_left, rect.min.y + margin_top),
        Pos2::new(rect.max.x - margin_right, rect.max.y - margin_bottom),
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
        if cycle % label_step == 0 || cycle == num_cycles - 1 {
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
        rect.min + Vec2::new(8.0, rect.height() / 2.0),
        egui::Align2::LEFT_CENTER,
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

    // Legend
    let legend_x = plot_rect.min.x + 10.0;
    let legend_y = plot_rect.min.y + 10.0;
    for (i, (name, _, color)) in series.iter().enumerate() {
        let item_y = legend_y + i as f32 * 18.0;
        painter.rect_filled(
            Rect::from_min_size(Pos2::new(legend_x, item_y), Vec2::new(12.0, 12.0)),
            2.0,
            *color,
        );
        painter.text(
            Pos2::new(legend_x + 16.0, item_y + 6.0),
            egui::Align2::LEFT_CENTER,
            *name,
            egui::FontId::proportional(10.0),
            p.fg,
        );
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
    use egui::Color32;

    #[test]
    fn seq_colors_defined() {
        assert!(seq_colors::FIDELITY != Color32::TRANSPARENT);
        assert!(seq_colors::BASE_A != Color32::TRANSPARENT);
    }
}
