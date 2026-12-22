//! Chromatogram (electropherogram) rendering component.
//!
//! Draws the four Sanger sequencing traces (A, C, G, T) overlaid in one plot,
//! aligned to the called bases and followed by a quality strip.

use crate::formats::abi::ChromatogramData;
use crate::ui::sequence_viewer::{Metrics, SequenceBlock};
use eframe::egui::{self, Color32, FontId, Painter, Pos2, Rect, Shape, Stroke, Vec2};

/// Hit test result for chromatogram interaction.
#[derive(Clone, Debug)]
pub struct ChromatogramHit {
    /// Base index (0-based) in the sequence.
    pub base_index: usize,
    /// Trace values at this position (A, C, G, T).
    pub trace_values: (i32, i32, i32, i32),
    /// Quality score if available.
    pub quality: Option<u8>,
    /// Called base at this position.
    pub called_base: Option<char>,
}

/// Configuration for chromatogram rendering.
#[derive(Clone, Debug)]
pub struct ChromatogramConfig {
    /// Height of each trace channel in pixels. The four channels are overlaid,
    /// so the plot is four times this height.
    pub trace_height: f32,
    /// Gap between the plot, base calls and quality strip in pixels.
    pub trace_gap: f32,
    /// Whether to show called base letters at peak positions.
    pub show_base_calls: bool,
    /// Whether to show quality score bars.
    pub show_quality: bool,
    /// Font for base call labels.
    pub base_font: FontId,
    /// Font for quality labels.
    pub quality_font: FontId,
    /// Maximum trace value for normalization (0 = auto).
    pub max_trace_value: i32,
}

/// SnapGene-standard trace colors.
#[derive(Clone, Copy)]
pub struct TraceColors {
    pub a: Color32,
    pub c: Color32,
    pub g: Color32,
    pub t: Color32,
    pub quality_bg: Color32,
    pub quality_fg: Color32,
    pub base_call_bg: Color32,
}

impl TraceColors {
    /// Standard SnapGene colors (dark mode).
    pub fn dark() -> Self {
        Self {
            a: Color32::from_rgb(0x00, 0xA6, 0x51), // Green
            c: Color32::from_rgb(0x00, 0x55, 0xFF), // Blue
            g: Color32::from_gray(220),             // Light gray on dark backgrounds
            t: Color32::from_rgb(0xFF, 0x00, 0x00), // Red
            quality_bg: Color32::from_gray(40),
            quality_fg: Color32::from_rgb(0xFF, 0xB3, 0x00), // Amber
            base_call_bg: Color32::from_gray(30),
        }
    }

    /// Standard SnapGene colors (light mode).
    pub fn light() -> Self {
        Self {
            a: Color32::from_rgb(0x00, 0x8A, 0x3A), // Darker green
            c: Color32::from_rgb(0x00, 0x3D, 0xCC), // Darker blue
            g: Color32::from_rgb(0x33, 0x33, 0x33), // Dark gray
            t: Color32::from_rgb(0xCC, 0x00, 0x00), // Darker red
            quality_bg: Color32::from_gray(230),
            quality_fg: Color32::from_rgb(0xCC, 0x88, 0x00), // Dark amber
            base_call_bg: Color32::from_gray(240),
        }
    }

    pub fn for_theme(dark_mode: bool) -> Self {
        if dark_mode {
            Self::dark()
        } else {
            Self::light()
        }
    }
}

/// Normalized trace data for efficient rendering.
#[derive(Clone)]
struct NormalizedTraces {
    /// Normalized 0.0-1.0 values for each channel.
    a: Vec<f32>,
    c: Vec<f32>,
    g: Vec<f32>,
    t: Vec<f32>,
    /// Original max value used for normalization.
    max_value: i32,
}

impl NormalizedTraces {
    fn from_chromatogram(data: &ChromatogramData, max_trace_value: i32) -> Self {
        let max = if max_trace_value > 0 {
            max_trace_value as f32
        } else {
            data.a
                .iter()
                .chain(&data.c)
                .chain(&data.g)
                .chain(&data.t)
                .copied()
                .max()
                .unwrap_or(1) as f32
        }
        .max(1.0);

        let normalize = |v: &[i32]| v.iter().map(|&x| x as f32 / max).collect();

        Self {
            a: normalize(&data.a),
            c: normalize(&data.c),
            g: normalize(&data.g),
            t: normalize(&data.t),
            max_value: max as i32,
        }
    }

    fn values_at(&self, index: usize) -> (f32, f32, f32, f32) {
        let value = |values: &[f32]| values.get(index).copied().unwrap_or(0.0);
        (
            value(&self.a),
            value(&self.c),
            value(&self.g),
            value(&self.t),
        )
    }
}

const MAX_HISTORY: usize = 32;

#[derive(Clone)]
struct ChromatogramSnapshot {
    sequence: String,
    chromatogram: ChromatogramData,
    quality_scores: Vec<u8>,
}

/// Chromatogram viewer component.
pub struct ChromatogramViewer {
    chromatogram: ChromatogramData,
    called_sequence: String,
    quality_scores: Vec<u8>,
    config: ChromatogramConfig,
    normalized: Option<NormalizedTraces>,
    history: Vec<ChromatogramSnapshot>,
    history_index: usize,
}

impl ChromatogramViewer {
    /// Create with custom configuration.
    pub fn with_config(
        chromatogram: ChromatogramData,
        called_sequence: String,
        quality_scores: Vec<u8>,
        config: ChromatogramConfig,
    ) -> Self {
        let initial = ChromatogramSnapshot {
            sequence: called_sequence.clone(),
            chromatogram: chromatogram.clone(),
            quality_scores: quality_scores.clone(),
        };

        Self {
            chromatogram,
            called_sequence,
            quality_scores,
            config,
            normalized: None,
            history: vec![initial],
            history_index: 0,
        }
    }

    /// Ensure normalized traces are computed.
    fn ensure_normalized(&mut self) {
        if self.normalized.is_none() {
            self.normalized = Some(NormalizedTraces::from_chromatogram(
                &self.chromatogram,
                self.config.max_trace_value,
            ));
        }
    }

    /// Keep the bases, traces and quality aligned with the document after edits.
    ///
    /// Sequence editors report the whole sequence, so the changed range is
    /// recovered from the common prefix and suffix. Deleting bases also removes
    /// the scan samples under those peaks; undo/redo restores whole snapshots.
    pub fn set_called_sequence(&mut self, sequence: &str) {
        if self.called_sequence == sequence {
            return;
        }

        let is_undo = self.history_index > 0
            && self
                .history
                .get(self.history_index - 1)
                .is_some_and(|snapshot| snapshot.sequence == sequence);
        if is_undo {
            self.history_index -= 1;
            self.restore_snapshot();
            return;
        }

        let is_redo = self
            .history
            .get(self.history_index + 1)
            .is_some_and(|snapshot| snapshot.sequence == sequence);
        if is_redo {
            self.history_index += 1;
            self.restore_snapshot();
            return;
        }

        let old = self.called_sequence.clone();
        let (start, old_end, new_end) = sequence_diff(&old, sequence);
        self.apply_sequence_replacement(start, old_end, new_end);

        self.called_sequence.clear();
        self.called_sequence.push_str(sequence);
        self.normalized = None;

        // Keep the auxiliary arrays the same length as the edited sequence,
        // even if the source read had a slightly different length.
        let sequence_len = self.called_sequence.len();
        if self.quality_scores.len() > sequence_len {
            self.quality_scores.truncate(sequence_len);
        } else {
            let fill = self.quality_scores.last().copied().unwrap_or(0);
            self.quality_scores.resize(sequence_len, fill);
        }
        if self.chromatogram.base_positions.len() > sequence_len {
            self.chromatogram.base_positions.truncate(sequence_len);
        }

        self.push_snapshot();
    }

    fn restore_snapshot(&mut self) {
        let Some(snapshot) = self.history.get(self.history_index) else {
            return;
        };

        self.called_sequence.clone_from(&snapshot.sequence);
        self.chromatogram.clone_from(&snapshot.chromatogram);
        self.quality_scores.clone_from(&snapshot.quality_scores);
        self.normalized = None;
    }

    fn push_snapshot(&mut self) {
        self.history.truncate(self.history_index + 1);
        self.history.push(ChromatogramSnapshot {
            sequence: self.called_sequence.clone(),
            chromatogram: self.chromatogram.clone(),
            quality_scores: self.quality_scores.clone(),
        });
        self.history_index = self.history.len() - 1;

        if self.history.len() > MAX_HISTORY {
            self.history.remove(0);
            self.history_index -= 1;
        }
    }

    fn apply_sequence_replacement(&mut self, start: usize, old_end: usize, new_end: usize) {
        let positions_len = self.chromatogram.base_positions.len();
        let pos_start = start.min(positions_len);
        let pos_end = old_end.min(positions_len);
        let trace_len = self
            .chromatogram
            .a
            .len()
            .max(self.chromatogram.c.len())
            .max(self.chromatogram.g.len())
            .max(self.chromatogram.t.len());

        if pos_end > pos_start {
            let scan_start = self.chromatogram.base_positions[pos_start];
            let scan_end = if pos_end < positions_len {
                self.chromatogram.base_positions[pos_end]
            } else {
                trace_len as f32
            };

            if scan_start.is_finite()
                && scan_end.is_finite()
                && scan_start >= 0.0
                && scan_end > scan_start
            {
                let removal_start = (scan_start as usize).min(trace_len);
                let removal_end = (scan_end as usize).min(trace_len);

                if removal_end > removal_start {
                    for channel in [
                        &mut self.chromatogram.a,
                        &mut self.chromatogram.c,
                        &mut self.chromatogram.g,
                        &mut self.chromatogram.t,
                    ] {
                        let from = removal_start.min(channel.len());
                        let to = removal_end.min(channel.len());
                        if from < to {
                            channel.drain(from..to);
                        }
                    }

                    let removed = (removal_end - removal_start) as f32;
                    for position in &mut self.chromatogram.base_positions[pos_end..] {
                        *position = (*position - removed).max(0.0);
                    }
                }
            }
        }

        self.chromatogram.base_positions.drain(pos_start..pos_end);

        let inserted = new_end.saturating_sub(start);
        if inserted > 0 {
            let insert_at = self
                .chromatogram
                .base_positions
                .get(pos_start)
                .copied()
                .unwrap_or(trace_len as f32);
            for _ in 0..inserted {
                self.chromatogram
                    .base_positions
                    .insert(pos_start, insert_at);
            }
        }

        let quality_start = start.min(self.quality_scores.len());
        let quality_end = old_end.min(self.quality_scores.len());
        let fill = self
            .quality_scores
            .get(quality_start.saturating_sub(1))
            .copied()
            .or_else(|| self.quality_scores.get(quality_end).copied())
            .unwrap_or(0);
        self.quality_scores.drain(quality_start..quality_end);
        for _ in 0..inserted {
            self.quality_scores.insert(quality_start, fill);
        }
    }

    fn base_calls_height(&self) -> f32 {
        if self.config.show_base_calls {
            self.config.base_font.size.ceil() + 4.0
        } else {
            0.0
        }
    }

    fn quality_height(&self) -> f32 {
        if self.config.show_quality { 16.0 } else { 0.0 }
    }

    /// Total height of the chromatogram track, including base calls and quality.
    pub fn total_height(&self) -> f32 {
        let gap = self.config.trace_gap;
        let base_h = self.base_calls_height();
        let quality_h = self.quality_height();

        4.0 + self.config.trace_height * 4.0
            + if base_h > 0.0 { gap + base_h } else { 0.0 }
            + if quality_h > 0.0 {
                gap + quality_h
            } else {
                0.0
            }
    }

    /// Draw the four overlaid traces, the called bases and the quality strip.
    pub fn draw(
        &mut self,
        ui: &mut egui::Ui,
        rect: Rect,
        sequence_block: &SequenceBlock,
        metrics: &Metrics,
    ) {
        self.ensure_normalized();
        let Some(normalized) = self.normalized.as_ref() else {
            return;
        };

        let painter = ui.painter();
        let colors = TraceColors::for_theme(ui.visuals().dark_mode);

        let bg_color = if ui.visuals().dark_mode {
            ui.visuals().extreme_bg_color
        } else {
            Color32::from_gray(245)
        };
        painter.rect_filled(rect, 0.0, bg_color);

        let trace_left = sequence_block.left;
        let trace_width = sequence_block.x_end(sequence_block.end) - trace_left;
        if trace_width <= 0.0 {
            return;
        }

        let gap = self.config.trace_gap;
        let base_h = self.base_calls_height();
        let quality_h = self.quality_height();
        let plot_height = self.config.trace_height * 4.0;
        let plot_rect = Rect::from_min_size(
            Pos2::new(trace_left, rect.top() + 2.0),
            Vec2::new(trace_width, plot_height),
        );

        // Subtle grid makes the peak heights readable without competing with
        // the colored traces.
        let grid_color = ui.visuals().weak_text_color().gamma_multiply(0.22);
        for fraction in [0.25, 0.5, 0.75] {
            let y = plot_rect.bottom() - fraction * plot_rect.height();
            painter.line_segment(
                [
                    Pos2::new(plot_rect.left(), y),
                    Pos2::new(plot_rect.right(), y),
                ],
                Stroke::new(0.5, grid_color),
            );
        }
        painter.line_segment(
            [
                Pos2::new(plot_rect.left(), plot_rect.bottom()),
                Pos2::new(plot_rect.right(), plot_rect.bottom()),
            ],
            Stroke::new(0.75, grid_color.gamma_multiply(1.5)),
        );

        for (trace_data, color) in [
            (&normalized.a, colors.a),
            (&normalized.c, colors.c),
            (&normalized.g, colors.g),
            (&normalized.t, colors.t),
        ] {
            self.draw_trace(painter, plot_rect, trace_data, color, sequence_block);
        }

        let mut y = plot_rect.bottom();
        if base_h > 0.0 {
            y += gap;
            let base_rect =
                Rect::from_min_size(Pos2::new(trace_left, y), Vec2::new(trace_width, base_h));
            self.draw_base_calls(painter, base_rect, sequence_block, &colors);
            y = base_rect.bottom();
        }

        if quality_h > 0.0 {
            y += gap;
            let quality_rect =
                Rect::from_min_size(Pos2::new(trace_left, y), Vec2::new(trace_width, quality_h));
            self.draw_quality(painter, quality_rect, sequence_block, metrics, &colors);
        }
    }

    fn draw_trace(
        &self,
        painter: &Painter,
        plot_rect: Rect,
        trace_data: &[f32],
        color: Color32,
        sequence_block: &SequenceBlock,
    ) {
        if trace_data.len() < 2 {
            return;
        }

        let seq_start = sequence_block.start;
        let seq_end = sequence_block
            .end
            .min(self.called_sequence.len())
            .min(self.chromatogram.base_positions.len());
        if seq_end <= seq_start {
            return;
        }

        let usable_height = (plot_rect.height() - 4.0).max(1.0);
        let stroke = Stroke::new(1.2, color.gamma_multiply(0.9));

        for base_idx in seq_start..seq_end {
            let start = self.chromatogram.base_positions[base_idx];
            if !start.is_finite() || start < 0.0 {
                continue;
            }
            let start = start as usize;

            let end = if base_idx + 1 < self.chromatogram.base_positions.len() {
                self.chromatogram.base_positions[base_idx + 1]
            } else {
                trace_data.len() as f32
            };
            if !end.is_finite() {
                continue;
            }
            let end = (end.max(0.0) as usize).min(trace_data.len());
            if start >= end || start >= trace_data.len() {
                continue;
            }

            let x_start = sequence_block.x_of(base_idx);
            let x_end = if base_idx + 1 < sequence_block.end {
                sequence_block.x_of(base_idx + 1)
            } else {
                sequence_block.x_end(sequence_block.end)
            };
            let segment_len = end - start;

            let mut points = Vec::with_capacity(segment_len);
            for (offset, &raw) in trace_data[start..end].iter().enumerate() {
                let t = if segment_len > 1 {
                    offset as f32 / (segment_len - 1) as f32
                } else {
                    0.5
                };
                let x = x_start + t * (x_end - x_start);
                let value = raw.clamp(0.0, 1.0);
                let y = plot_rect.bottom() - 2.0 - value * usable_height;
                points.push(Pos2::new(x, y));
            }

            if points.len() > 1 {
                painter.add(Shape::line(points, stroke));
            }
        }
    }

    /// Draw the called bases in a compact row under the plot.
    fn draw_base_calls(
        &self,
        painter: &Painter,
        rect: Rect,
        sequence_block: &SequenceBlock,
        colors: &TraceColors,
    ) {
        if rect.height() <= 0.0 {
            return;
        }

        painter.rect_filled(rect, 0.0, colors.base_call_bg);

        let seq_start = sequence_block.start;
        let seq_end = sequence_block.end.min(self.called_sequence.len());
        let center_y = rect.center().y;

        for base_idx in seq_start..seq_end {
            let base = self.called_sequence.as_bytes()[base_idx] as char;
            let base_color = match base {
                'A' | 'a' => colors.a,
                'C' | 'c' => colors.c,
                'G' | 'g' => colors.g,
                'T' | 't' => colors.t,
                _ => colors.g,
            };

            painter.text(
                Pos2::new(sequence_block.x_of(base_idx), center_y),
                egui::Align2::CENTER_CENTER,
                base.to_string(),
                self.config.base_font.clone(),
                base_color,
            );
        }
    }

    /// Draw quality score bars.
    fn draw_quality(
        &self,
        painter: &Painter,
        rect: Rect,
        sequence_block: &SequenceBlock,
        metrics: &Metrics,
        colors: &TraceColors,
    ) {
        if rect.height() <= 0.0 {
            return;
        }

        painter.rect_filled(rect, 0.0, colors.quality_bg);
        painter.rect_stroke(
            rect,
            0.0,
            Stroke::new(1.0, colors.quality_bg),
            egui::StrokeKind::Inside,
        );

        for q_ref in [20, 30] {
            let y = rect.bottom() - (q_ref as f32 / 40.0) * rect.height();
            painter.line_segment(
                [Pos2::new(rect.left(), y), Pos2::new(rect.right(), y)],
                Stroke::new(0.5, colors.quality_fg.gamma_multiply(0.3)),
            );
        }

        let seq_start = sequence_block.start;
        let seq_end = sequence_block.end.min(self.quality_scores.len());
        let bar_width = (metrics.cw * 0.8).max(0.5);

        let visible = self.quality_scores.iter().enumerate();
        for (base_idx, &quality) in visible.take(seq_end).skip(seq_start) {
            let x = sequence_block.x_of(base_idx);
            let bar_height =
                (quality as f32 / 40.0).clamp(0.0, 1.0) * (rect.height() - 2.0).max(1.0);
            let bar_rect = Rect::from_min_size(
                Pos2::new(x - bar_width / 2.0, rect.bottom() - bar_height),
                Vec2::new(bar_width, bar_height),
            );
            painter.rect_filled(bar_rect, 0.0, colors.quality_fg);
        }

        for q_ref in [20, 30] {
            let y = rect.bottom() - (q_ref as f32 / 40.0) * rect.height();
            painter.text(
                Pos2::new(rect.right() - 2.0, y),
                egui::Align2::RIGHT_CENTER,
                format!("Q{q_ref}"),
                self.config.quality_font.clone(),
                colors.quality_fg.gamma_multiply(0.5),
            );
        }
    }

    /// Hit test: find the called base and its trace values at a screen position.
    pub fn hit_test(
        &mut self,
        rect: Rect,
        sequence_block: &SequenceBlock,
        metrics: &Metrics,
        pos: Pos2,
    ) -> Option<ChromatogramHit> {
        if !rect.contains(pos) {
            return None;
        }

        self.ensure_normalized();
        let normalized = self.normalized.as_ref()?;

        let seq_start = sequence_block.start;
        let seq_end = sequence_block.end.min(self.called_sequence.len());
        if seq_end <= seq_start || metrics.cw <= 0.0 {
            return None;
        }

        let rel_x = pos.x - sequence_block.left;
        let cells = (rel_x / metrics.cw).max(0.0) as usize;
        let base_approx = (seq_start + cells).min(seq_end - 1);
        let search_start = base_approx.saturating_sub(2);
        let search_end = (base_approx + 3).min(seq_end);

        let mut base_idx = base_approx;
        let mut min_dist = f32::INFINITY;
        for idx in search_start..search_end {
            let distance = (sequence_block.x_of(idx) - pos.x).abs();
            if distance < min_dist {
                min_dist = distance;
                base_idx = idx;
            }
        }

        // Peak positions are scan coordinates; use the array fallback only for
        // older or synthetic data without a scan column.
        let scan = self
            .chromatogram
            .base_positions
            .get(base_idx)
            .copied()
            .filter(|value| value.is_finite() && *value >= 0.0)
            .map(|value| value as usize)
            .unwrap_or(base_idx);
        let (a, c, g, t) = normalized.values_at(scan);
        let max_value = normalized.max_value as f32;
        let trace_values = (
            (a * max_value) as i32,
            (c * max_value) as i32,
            (g * max_value) as i32,
            (t * max_value) as i32,
        );

        let quality = self.quality_scores.get(base_idx).copied();
        let called_base = self.called_sequence.chars().nth(base_idx);

        Some(ChromatogramHit {
            base_index: base_idx,
            trace_values,
            quality,
            called_base,
        })
    }
}

/// Return the changed range as (start, old_end, new_end), using byte offsets.
fn sequence_diff(old: &str, new: &str) -> (usize, usize, usize) {
    let old = old.as_bytes();
    let new = new.as_bytes();

    let mut start = 0;
    while start < old.len() && start < new.len() && old[start] == new[start] {
        start += 1;
    }

    let mut old_end = old.len();
    let mut new_end = new.len();
    while old_end > start && new_end > start && old[old_end - 1] == new[new_end - 1] {
        old_end -= 1;
        new_end -= 1;
    }

    (start, old_end, new_end)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_metrics() -> Metrics {
        Metrics {
            cw: 8.0,
            row_h: 16.0,
            lane_h: 10.0,
            block_h: 200.0,
            gutter: 0.0,
            ruler_h: 12.0,
            enz_h: 0.0,
            enz_blocks: Vec::new(),
            bpl: 50,
            n_rows: 1,
            n_lanes: 0,
            len: 50,
            forward_h: 0.0,
            reverse_h: 0.0,
            chromatogram_h: 140.0,
            frames: Vec::new(),
            frames_h: 0.0,
        }
    }

    fn test_block() -> SequenceBlock {
        SequenceBlock {
            start: 0,
            end: 50,
            left: 0.0,
            top: 0.0,
            cell_width: 8.0,
            row_height: 16.0,
        }
    }

    fn edit_test_viewer() -> ChromatogramViewer {
        ChromatogramViewer::with_config(
            ChromatogramData {
                a: vec![10; 80],
                c: vec![20; 80],
                g: vec![30; 80],
                t: vec![40; 80],
                base_positions: (0..8).map(|value| value as f32 * 10.0).collect(),
            },
            "ACGTACGT".to_owned(),
            vec![30, 31, 32, 33, 34, 35, 36, 37],
            ChromatogramConfig {
                trace_height: 25.0,
                trace_gap: 2.0,
                show_base_calls: true,
                show_quality: true,
                base_font: FontId::monospace(9.0),
                quality_font: FontId::monospace(8.0),
                max_trace_value: 0,
            },
        )
    }

    #[test]
    fn deleting_bases_removes_their_trace_samples() {
        let mut viewer = edit_test_viewer();

        viewer.set_called_sequence("ACGT");

        assert_eq!(
            viewer.chromatogram.base_positions,
            vec![0.0, 10.0, 20.0, 30.0]
        );
        assert_eq!(viewer.chromatogram.a.len(), 40);
        assert_eq!(viewer.chromatogram.c.len(), 40);
        assert_eq!(viewer.chromatogram.g.len(), 40);
        assert_eq!(viewer.chromatogram.t.len(), 40);
        assert_eq!(viewer.quality_scores, vec![30, 31, 32, 33]);
    }

    #[test]
    fn undoing_a_deletion_restores_the_chromatogram() {
        let mut viewer = edit_test_viewer();

        viewer.set_called_sequence("ACGT");
        viewer.set_called_sequence("ACGTACGT");

        assert_eq!(viewer.chromatogram.base_positions.len(), 8);
        assert_eq!(viewer.chromatogram.a.len(), 80);
        assert_eq!(viewer.chromatogram.t.len(), 80);
        assert_eq!(viewer.quality_scores.len(), 8);
    }

    #[test]
    fn hit_test_tolerates_channels_with_different_lengths() {
        let mut viewer = ChromatogramViewer::with_config(
            ChromatogramData {
                a: vec![100; 100],
                c: Vec::new(),
                g: Vec::new(),
                t: Vec::new(),
                base_positions: (0..50).map(|value| value as f32 * 2.0).collect(),
            },
            "A".repeat(50),
            vec![30; 50],
            ChromatogramConfig {
                trace_height: 25.0,
                trace_gap: 2.0,
                show_base_calls: true,
                show_quality: true,
                base_font: FontId::monospace(9.0),
                quality_font: FontId::monospace(8.0),
                max_trace_value: 0,
            },
        );

        let hit = viewer.hit_test(
            Rect::from_min_size(Pos2::ZERO, Vec2::new(480.0, 160.0)),
            &test_block(),
            &test_metrics(),
            Pos2::new(10.0, 10.0),
        );

        assert!(hit.is_some());
        let hit = hit.unwrap();
        assert!(hit.base_index < 50);
        assert!(hit.trace_values.0 > 0);
        assert_eq!(hit.trace_values.1, 0);
        assert_eq!(hit.trace_values.2, 0);
        assert_eq!(hit.trace_values.3, 0);
    }
}
