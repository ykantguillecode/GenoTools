//! Chromatogram (electropherogram) rendering component.
//!
//! Draws 4-channel Sanger sequencing traces (A, C, G, T) aligned to sequence positions.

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
    /// Height of each trace channel in pixels.
    pub trace_height: f32,
    /// Gap between trace channels in pixels.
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

impl Default for ChromatogramConfig {
    fn default() -> Self {
        Self {
            trace_height: 30.0,
            trace_gap: 2.0,
            show_base_calls: true,
            show_quality: true,
            base_font: FontId::monospace(9.0),
            quality_font: FontId::monospace(8.0),
            max_trace_value: 0,
        }
    }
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
            g: Color32::from_rgb(0x00, 0x00, 0x00), // Black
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
        };

        let normalize = |v: &[i32]| v.iter().map(|&x| x as f32 / max).collect();

        Self {
            a: normalize(&data.a),
            c: normalize(&data.c),
            g: normalize(&data.g),
            t: normalize(&data.t),
            max_value: max as i32,
        }
    }

    fn len(&self) -> usize {
        self.a.len()
    }
}

/// Chromatogram viewer component.
pub struct ChromatogramViewer {
    chromatogram: ChromatogramData,
    called_sequence: String,
    quality_scores: Vec<u8>,
    config: ChromatogramConfig,
    normalized: Option<NormalizedTraces>,
}

impl ChromatogramViewer {
    /// Create a new chromatogram viewer.
    pub fn new(
        chromatogram: ChromatogramData,
        called_sequence: String,
        quality_scores: Vec<u8>,
    ) -> Self {
        Self {
            chromatogram,
            called_sequence,
            quality_scores,
            config: ChromatogramConfig::default(),
            normalized: None,
        }
    }

    /// Create with custom configuration.
    pub fn with_config(
        chromatogram: ChromatogramData,
        called_sequence: String,
        quality_scores: Vec<u8>,
        config: ChromatogramConfig,
    ) -> Self {
        Self {
            chromatogram,
            called_sequence,
            quality_scores,
            config,
            normalized: None,
        }
    }

    /// Get the chromatogram data.
    pub fn chromatogram(&self) -> &ChromatogramData {
        &self.chromatogram
    }

    /// Get the called sequence.
    pub fn called_sequence(&self) -> &str {
        &self.called_sequence
    }

    /// Get quality scores.
    pub fn quality_scores(&self) -> &[u8] {
        &self.quality_scores
    }

    /// Get mutable config.
    pub fn config_mut(&mut self) -> &mut ChromatogramConfig {
        &mut self.config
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

    /// Total height of the chromatogram track.
    pub fn total_height(&self) -> f32 {
        self.config.trace_height * 4.0 + self.config.trace_gap * 3.0
    }

    /// Draw the chromatogram traces.
    pub fn draw(
        &mut self,
        ui: &mut egui::Ui,
        rect: Rect,
        sequence_block: &SequenceBlock,
        metrics: &Metrics,
    ) {
        self.ensure_normalized();
        let normalized = self.normalized.as_ref().unwrap();

        let painter = ui.painter();
        let colors = TraceColors::for_theme(ui.visuals().dark_mode);

        // Draw background - slightly distinct from sequence area
        let bg_color = if ui.visuals().dark_mode {
            ui.visuals().extreme_bg_color
        } else {
            Color32::from_gray(245) // Light gray for chromatogram track in light mode
        };
        painter.rect_filled(rect, 0.0, bg_color);

        // Calculate horizontal extent to match sequence block (align with sequence area)
        let trace_left = sequence_block.left;
        let trace_right = sequence_block.x_end(sequence_block.end);
        let trace_width = trace_right - trace_left;

        // Calculate vertical positions for each trace
        let trace_h = self.config.trace_height;
        let gap = self.config.trace_gap;
        let y_start = rect.top() + 2.0;

        let trace_rects = [
            Rect::from_min_size(
                Pos2::new(trace_left, y_start),
                Vec2::new(trace_width, trace_h),
            ), // A
            Rect::from_min_size(
                Pos2::new(trace_left, y_start + trace_h + gap),
                Vec2::new(trace_width, trace_h),
            ), // C
            Rect::from_min_size(
                Pos2::new(trace_left, y_start + 2.0 * (trace_h + gap)),
                Vec2::new(trace_width, trace_h),
            ), // G
            Rect::from_min_size(
                Pos2::new(trace_left, y_start + 3.0 * (trace_h + gap)),
                Vec2::new(trace_width, trace_h),
            ), // T
        ];

        let trace_colors = [colors.a, colors.c, colors.g, colors.t];
        let traces = [
            &normalized.a,
            &normalized.c,
            &normalized.g,
            &normalized.t,
        ];

        // Draw each trace
        for (i, ((trace_rect, trace_data), color)) in
            trace_rects.iter().zip(traces.iter()).zip(trace_colors.iter()).enumerate()
        {
            let trace_rect = *trace_rect;
            let trace_data = *trace_data;
            let color = *color;

            // Channel label
            let label = match i {
                0 => "A",
                1 => "C",
                2 => "G",
                _ => "T",
            };
            painter.text(
                Pos2::new(trace_rect.left() + 2.0, trace_rect.center().y),
                egui::Align2::LEFT_CENTER,
                label,
                self.config.base_font.clone(),
                color,
            );

            // Draw trace polyline - iterate over BASE positions, not scan positions
            if trace_data.len() > 1 && self.chromatogram.base_positions.len() >= 2 {
                let seq_start = sequence_block.start;
                let seq_end = sequence_block.end;

                // Draw trace segments between consecutive base calls
                for base_idx in seq_start..seq_end.min(self.called_sequence.len()) {
                    let scan_start = self.chromatogram.base_positions[base_idx] as usize;
                    let scan_end = if base_idx + 1 < self.chromatogram.base_positions.len() {
                        self.chromatogram.base_positions[base_idx + 1] as usize
                    } else {
                        trace_data.len()
                    };

                    if scan_start >= scan_end || scan_start >= trace_data.len() {
                        continue;
                    }

                    let scan_end = scan_end.min(trace_data.len());
                    let segment_len = scan_end - scan_start;

                    // X coordinates for this base segment
                    let x_start = sequence_block.x_of(base_idx);
                    let x_end = if base_idx + 1 < seq_end {
                        sequence_block.x_of(base_idx + 1)
                    } else {
                        sequence_block.x_end(seq_end)
                    };

                    let mut points = Vec::with_capacity(segment_len);
                    for (scan_offset, &norm_val) in trace_data[scan_start..scan_end].iter().enumerate() {
                        let t = if segment_len > 1 {
                            scan_offset as f32 / (segment_len - 1) as f32
                        } else {
                            0.5
                        };
                        let x = x_start + t * (x_end - x_start);
                        let y = trace_rect.bottom() - norm_val * trace_rect.height();
                        points.push(Pos2::new(x, y));
                    }

                    if points.len() > 1 {
                        painter.add(Shape::line(
                            points,
                            Stroke::new(1.0, color.gamma_multiply(0.85)),
                        ));
                    }
                }
            }

            // Draw base calls at peak positions
            if self.config.show_base_calls && i == 0 {
                // Only draw base calls once (on A channel)
                self.draw_base_calls(painter, trace_rects[0], sequence_block, &colors);
            }
        }

        // Draw quality scores
        if self.config.show_quality {
            let quality_rect = Rect::from_min_size(
                Pos2::new(trace_left, trace_rects[3].bottom() + gap),
                Vec2::new(trace_width, 16.0),
            );
            self.draw_quality(painter, quality_rect, sequence_block, metrics, &colors);
        }
    }

    /// Draw base call letters at peak positions.
    fn draw_base_calls(
        &self,
        painter: &Painter,
        trace_rect: Rect,
        sequence_block: &SequenceBlock,
        colors: &TraceColors,
    ) {
        let seq_start = sequence_block.start;
        let seq_end = sequence_block.end;

        for base_idx in seq_start..seq_end.min(self.called_sequence.len()) {
            let base = self.called_sequence.as_bytes()[base_idx] as char;
            let x = sequence_block.x_of(base_idx);

            // Base color
            let base_color = match base {
                'A' | 'a' => colors.a,
                'C' | 'c' => colors.c,
                'G' | 'g' => colors.g,
                'T' | 't' => colors.t,
                _ => colors.g,
            };

            // Background circle
            let center = Pos2::new(x, trace_rect.center().y);
            painter.circle_filled(center, 6.0, colors.base_call_bg);
            painter.circle_stroke(center, 6.0, Stroke::new(1.0, base_color));

            // Base letter
            painter.text(
                center,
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
        let seq_start = sequence_block.start;
        let seq_end = sequence_block.end;

        // Background
        painter.rect_filled(rect, 0.0, colors.quality_bg);
        painter.rect_stroke(rect, 0.0, Stroke::new(1.0, colors.quality_bg), egui::StrokeKind::Inside);

        // Reference lines at Q20, Q30
        for q_ref in [20, 30] {
            let y = rect.bottom() - (q_ref as f32 / 40.0) * rect.height();
            painter.line_segment(
                [Pos2::new(rect.left(), y), Pos2::new(rect.right(), y)],
                Stroke::new(0.5, colors.quality_fg.gamma_multiply(0.3)),
            );
        }

        // Quality bars
        for (base_idx, &quality) in self.quality_scores.iter().enumerate() {
            if base_idx >= seq_start && base_idx < seq_end {
                let x = sequence_block.x_of(base_idx);
                let bar_width = metrics.cw * 0.8;
                let bar_height = (quality as f32 / 40.0) * rect.height().min(1.0).max(rect.height());
                let bar_rect = Rect::from_min_size(
                    Pos2::new(x - bar_width / 2.0, rect.bottom() - bar_height),
                    Vec2::new(bar_width, bar_height),
                );
                painter.rect_filled(bar_rect, 0.0, colors.quality_fg);
            }
        }

        // Q20/Q30 labels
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

    /// Hit test: find base index at screen position.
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
        let normalized = self.normalized.as_ref().unwrap();

        // Find closest base position by comparing x coordinates
        let seq_start = sequence_block.start;
        let seq_end = sequence_block.end;

        let rel_x = pos.x - sequence_block.left;
        let mut base_idx = seq_start;
        let mut min_dist = f32::INFINITY;

        // Search nearby bases for the closest x coordinate
        // We can approximate and then refine
        let base_approx = seq_start + ((rel_x / metrics.cw) as usize).min(seq_end - seq_start);
        let search_start = base_approx.saturating_sub(2);
        let search_end = (base_approx + 3).min(seq_end);

        for idx in search_start..search_end {
            let x = sequence_block.x_of(idx);
            let dist = (x - pos.x).abs();
            if dist < min_dist {
                min_dist = dist;
                base_idx = idx;
            }
        }

        // Get trace values at this position
        let trace_values = if base_idx < normalized.len() {
            (
                (normalized.a[base_idx] * normalized.max_value as f32) as i32,
                (normalized.c[base_idx] * normalized.max_value as f32) as i32,
                (normalized.g[base_idx] * normalized.max_value as f32) as i32,
                (normalized.t[base_idx] * normalized.max_value as f32) as i32,
            )
        } else {
            (0, 0, 0, 0)
        };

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