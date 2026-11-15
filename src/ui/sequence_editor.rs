//! Single-sequence editor with chromatogram overlay (SnapGene-style sequencer view).

use crate::formats::abi::ChromatogramData;
use crate::model::SeqKind;
use crate::analysis::search::Marks;
use crate::ui::chromatogram_viewer::{ChromatogramConfig, ChromatogramViewer};
use crate::ui::sequence_viewer::{Metrics, SequenceBlock, draw_features, draw_primers_with_mismatches, draw_ruler, draw_strands, primer_lane_counts, PrimerLayout};
use crate::ui::seqview::{DocumentDerived, SeqViewState, TOP_PAD};
use crate::ui::theme::palette;
use eframe::egui::{self, Align2, FontId, Pos2, Rect, Sense, Stroke, vec2};

/// Source of chromatogram data for the editor.
#[derive(Clone, Debug)]
pub enum ChromatogramSource {
    /// Only forward read chromatogram.
    ForwardOnly(ChromatogramData),
    /// Only reverse read chromatogram.
    ReverseOnly(ChromatogramData),
    /// Paired reads with consensus.
    Paired {
        forward: ChromatogramData,
        reverse: ChromatogramData,
        consensus_sequence: String,
        consensus_quality: Vec<f32>,
        consensus_confidence: Vec<f32>,
    },
}

/// State for the sequence editor tab.
pub struct SequenceEditorState {
    /// The document being edited.
    pub document: Box<crate::seqview::Document>,
    /// Chromatogram data source.
    pub chromatogram_source: Option<ChromatogramSource>,
    /// Chromatogram viewer for rendering.
    chromatogram_viewer: Option<ChromatogramViewer>,
    /// Sequence view state (selection, caret, scroll).
    pub view: SeqViewState,
    /// Derived data (digest, features, primers).
    pub derived: DocumentDerived,
    /// Search marks.
    pub marks: Marks<'static>,
    /// Whether to show chromatogram track.
    pub show_chromatogram: bool,
    /// Chromatogram configuration.
    chromatogram_config: ChromatogramConfig,
}

impl SequenceEditorState {
    /// Create a new sequence editor state from a document.
    pub fn new(document: crate::seqview::Document) -> Self {
        let sequence = document.data.sequence.clone();
        let derived = DocumentDerived::new(&sequence);
        let view = SeqViewState::new(&sequence);
        Self {
            document: Box::new(document),
            chromatogram_source: None,
            chromatogram_viewer: None,
            view,
            derived,
            marks: Marks::empty(),
            show_chromatogram: false,
            chromatogram_config: ChromatogramConfig::default(),
        }
    }

    /// Create from a paired consensus result.
    pub fn from_paired_consensus(
        forward: ChromatogramData,
        forward_sequence: String,
        forward_quality: Vec<u8>,
        reverse: ChromatogramData,
        _reverse_sequence: String,
        _reverse_quality: Vec<u8>,
        consensus_sequence: String,
        consensus_quality: Vec<f32>,
        consensus_confidence: Vec<f32>,
        name: String,
    ) -> Self {
        // Create a document from the consensus
        let mut sequence = crate::model::Sequence::new_empty(SeqKind::Dna);
        sequence.name = name;
        sequence.residues = consensus_sequence.clone();

        let document = crate::seqview::Document::from_data(crate::model::DocumentData::new(sequence.clone()));
        let derived = DocumentDerived::new(&sequence);
        let view = SeqViewState::new(&sequence);

        // Build chromatogram viewer from forward read (primary)
        let chromatogram_viewer = ChromatogramViewer::with_config(
            forward.clone(),
            forward_sequence,
            forward_quality,
            ChromatogramConfig {
                trace_height: 25.0,
                trace_gap: 2.0,
                show_base_calls: true,
                show_quality: true,
                base_font: FontId::monospace(9.0),
                quality_font: FontId::monospace(8.0),
                max_trace_value: 0,
            }
        );

        Self {
            document: Box::new(document),
            chromatogram_source: Some(ChromatogramSource::Paired {
                forward,
                reverse,
                consensus_sequence,
                consensus_quality,
                consensus_confidence,
            }),
            chromatogram_viewer: Some(chromatogram_viewer),
            view,
            derived,
            marks: Marks::empty(),
            show_chromatogram: true,
            chromatogram_config: ChromatogramConfig::default(),
        }
    }

    /// Create from a single AB1 chromatogram.
    pub fn from_single_chromatogram(
        chromatogram: ChromatogramData,
        called_sequence: String,
        quality_scores: Vec<u8>,
        name: String,
    ) -> Self {
        let mut sequence = crate::model::Sequence::new_empty(SeqKind::Dna);
        sequence.name = name;
        sequence.residues = called_sequence.clone();

        let document = crate::seqview::Document::from_data(crate::model::DocumentData::new(sequence.clone()));
        let derived = DocumentDerived::new(&sequence);
        let view = SeqViewState::new(&sequence);

        let chromatogram_viewer = ChromatogramViewer::with_config(
            chromatogram.clone(),
            called_sequence,
            quality_scores,
            ChromatogramConfig {
                trace_height: 25.0,
                trace_gap: 2.0,
                show_base_calls: true,
                show_quality: true,
                base_font: FontId::monospace(9.0),
                quality_font: FontId::monospace(8.0),
                max_trace_value: 0,
            }
        );

        Self {
            document: Box::new(document),
            chromatogram_source: Some(ChromatogramSource::ForwardOnly(chromatogram)),
            chromatogram_viewer: Some(chromatogram_viewer),
            view,
            derived,
            marks: Marks::empty(),
            show_chromatogram: true,
            chromatogram_config: ChromatogramConfig::default(),
        }
    }

    /// Get the sequence being edited.
    pub fn sequence(&self) -> &crate::model::Sequence {
        &self.document.data.sequence
    }

    /// Get mutable sequence.
    pub fn sequence_mut(&mut self) -> &mut crate::model::Sequence {
        &mut self.document.data.sequence
    }

    /// Get the chromatogram viewer.
    pub fn chromatogram_viewer(&mut self) -> Option<&mut ChromatogramViewer> {
        self.chromatogram_viewer.as_mut()
    }
}

/// Show the sequence editor tab.
pub fn show(
    ui: &mut egui::Ui,
    state: &mut SequenceEditorState,
) {
    ui.add_space(TOP_PAD);

    // Toolbar
    ui.horizontal(|ui| {
        let _p = palette(ui);
        ui.label(
            egui::RichText::new("Editor de Secuencia")
                .size(16.0)
                .family(crate::ui::fonts::bold()),
        );
        ui.add_space(10.0);

        // Chromatogram toggle
        ui.checkbox(&mut state.show_chromatogram, "Mostrar cromatograma");

        if state.show_chromatogram && state.chromatogram_viewer.is_some() {
            ui.separator();
            ui.weak("Traces: A=Verde, C=Azul, G=Negro, T=Rojo");
        }
    });

    ui.add_space(6.0);

    let sequence = state.document.data.sequence.clone();
    let seq = &sequence;

    if seq.is_empty() {
        ui.weak("Secuencia vacía.");
        return;
    }

    let font = FontId::monospace(14.0);
    let small = FontId::monospace(11.0);
    let font_size = 14.0;

    // Compute layout parameters
    let probe = ui
        .painter()
        .layout_no_wrap("0000000000".to_owned(), font.clone(), ui.visuals().text_color());

    let cw = probe.size().x / 10.0;
    let row_h = probe.size().y;

    let probe_small =
        ui.painter()
            .layout_no_wrap("0000000000".to_owned(), small.clone(), ui.visuals().text_color());

    let small_cw = probe_small.size().x / 10.0;

    let ruler_h = probe_small.size().y.ceil() + 12.0;

    let double = seq.kind != SeqKind::Protein;
    let n_rows = if double { 2 } else { 1 };

    let lane_h = (row_h * 0.95).ceil();

    let max_tail_len = state
        .document
        .data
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

    let groups = (((width - gutter - tail_margin - cw) / cw + 1.0) / 11.0)
        .floor()
        .max(1.0) as usize;

    // Chromatogram height
    let chromatogram_h = if state.show_chromatogram && state.chromatogram_viewer.is_some() {
        if let Some(viewer) = &state.chromatogram_viewer {
            viewer.total_height() + 4.0
        } else {
            0.0
        }
    } else {
        0.0
    };

    // Extract chromatogram viewer for drawing (to avoid borrow conflicts)
    let mut chromatogram_viewer = if state.show_chromatogram {
        state.chromatogram_viewer.as_mut()
    } else {
        None
    };

    let enzymes = &*crate::restriction::ENZYMES;

    let mut top_cuts: Vec<(usize, usize)> = Vec::new();
    let mut bottom_cuts: Vec<usize> = Vec::new();

    for site in &state.derived.digest.sites {
        let enzyme = &enzymes[site.enzyme];

        if !state.view.site_visible(&state.derived, site.enzyme, enzyme.specific_len()) {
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
        state
            .derived
            .primer_sites
            .search_results(&state.document.data.sequence, &state.document.data.primers, &state.view.primers);

    let primer_marks = &primer_results.marks;
    let (forward_lanes, reverse_lanes) = primer_lane_counts(primer_marks);
    let primer_lane_h = probe_small.size().y.ceil() * 2.0 + row_h.ceil() + 14.0;
    let forward_h = forward_lanes as f32 * primer_lane_h;
    let reverse_h = reverse_lanes as f32 * primer_lane_h;

    // Check if cached metrics are valid
    let metrics = if let Some(cached) = &state.view.cached_metrics
        && state.view.metrics_content_revision == state.derived.content_revision
        && state.view.metrics_font_size == font_size
        && state.view.metrics_zoom == state.view.zoom
        && (cached.chromatogram_h - chromatogram_h).abs() < 0.01
    {
        cached.clone()
    } else {
        // Recompute metrics
        let new_metrics = Metrics {
            cw,
            row_h,
            lane_h,

            block_h: ruler_h
                + enz_h
                + chromatogram_h
                + forward_h
                + n_rows as f32 * row_h
                + 4.0
                + reverse_h
                + 2.0
                + state.derived.n_lanes as f32 * lane_h
                + 14.0,

            gutter,
            ruler_h,
            enz_h,

            bpl: groups * 10,

            n_rows,

            n_lanes: state.derived.n_lanes,

            len: seq.len(),

            forward_h,
            reverse_h,
            chromatogram_h,
        };

        // Update cache
        state.view.cached_metrics = Some(new_metrics.clone());
        state.view.metrics_content_revision = state.derived.content_revision;
        state.view.metrics_font_size = font_size;
        state.view.metrics_zoom = state.view.zoom;

        new_metrics
    };

    let total_height = metrics.n_blocks() as f32 * metrics.block_h;

    let p = palette(ui);
    let tick_color = p.warning;
    let selection = state.view.selection();

    let weak = ui.visuals().weak_text_color();
    let text_color = ui.visuals().text_color();
    let selection_bg = ui.visuals().selection.bg_fill;
    let hit_bg = p.warning.gamma_multiply(0.25);

    egui::ScrollArea::vertical()
        .auto_shrink([false, false])
        .show_viewport(ui, |ui, viewport| {
            let (rect, response) =
                ui.allocate_exact_size(vec2(width, total_height), Sense::click_and_drag());

            if let Some(position) = state.view.scroll_to.take() {
                let block = position.min(metrics.len - 1) / metrics.bpl;

                let target = Rect::from_min_size(
                    Pos2::new(rect.min.x, rect.min.y + block as f32 * metrics.block_h),
                    vec2(width, metrics.block_h),
                );

                ui.scroll_to_rect(target, None);
                ui.ctx().request_repaint();
            }

            if response.hovered() {
                ui.ctx().set_cursor_icon(egui::CursorIcon::Text);
            }

            if let Some(position) = response.interact_pointer_pos() {
                let (base, lane) = metrics.hit(rect.min, position);

                if response.drag_started() {
                    state.view.anchor = Some(base);
                    state.view.head = base;
                    state.view.caret = None;
                } else if response.dragged() {
                    state.view.head = base;
                } else if response.clicked() {
                    let feature = lane.and_then(|lane| {
                        seq.features
                            .iter()
                            .enumerate()
                            .find(|(index, feature)| {
                                state.derived.lanes.get(*index).copied() == Some(lane)
                                    && feature.ranges.iter().any(|range| range.contains(&base))
                            })
                            .map(|(_, feature)| feature)
                    });

                    match feature {
                        Some(feature) => {
                            state.view.anchor = Some(feature.start());
                            state.view.head = feature.end().saturating_sub(1).max(feature.start());
                            state.view.caret = None;
                        }
                        None => {
                            state.view.anchor = None;
                            state.view.caret = Some(metrics.boundary(rect.min, position));
                        }
                    }
                }
            }

            if let Some(position) = response.hover_pos() {
                let (base, lane) = metrics.hit(rect.min, position);

                if let Some(lane) = lane {
                    let hovered = seq.features.iter().enumerate().find(|(index, feature)| {
                        state.derived.lanes.get(*index).copied() == Some(lane)
                            && feature.ranges.iter().any(|range| range.contains(&base))
                    });

                    if let Some((_, feature)) = hovered {
                        let _ = response.clone().on_hover_text(crate::ui::feature_draw::feature_tip(feature));
                    }
                }

                // Chromatogram hover info - use extracted chromatogram_viewer to avoid borrow conflict
                if state.show_chromatogram && metrics.chromatogram_h > 0.0 {
                    let chrom_rect = Rect::from_min_size(
                        Pos2::new(rect.min.x, rect.min.y + metrics.chromatogram_top()),
                        vec2(width, metrics.chromatogram_h),
                    );
                    if chrom_rect.contains(position) {
                        if let Some(viewer) = chromatogram_viewer.as_mut() {
                            if let Some(hit) = viewer.hit_test(chrom_rect, &SequenceBlock {
                                start: 0,
                                end: seq.len(),
                                left: rect.min.x + metrics.gutter,
                                top: rect.min.y + metrics.chromatogram_top(),
                                cell_width: metrics.cw,
                                row_height: metrics.row_h,
                            }, &metrics, position) {
                                let info = format!(
                                    "Posición: {} | Base: {} | Calidad: {} | Traces: A={} C={} G={} T={}",
                                    hit.base_index + 1,
                                    hit.called_base.map(|c| c.to_string()).unwrap_or("-".to_string()),
                                    hit.quality.map(|q| q.to_string()).unwrap_or("-".to_string()),
                                    hit.trace_values.0, hit.trace_values.1, hit.trace_values.2, hit.trace_values.3
                                );
                                response.clone().on_hover_text(info);
                            }
                        }
                    }
                }
            }

            if response.secondary_clicked()
                && let Some(position) = response.interact_pointer_pos().or(response.hover_pos())
            {
                let (base, lane) = metrics.hit(rect.min, position);

                let on_feature = lane.and_then(|lane| {
                    seq.features
                        .iter()
                        .enumerate()
                        .find(|(index, feature)| {
                            state.derived.lanes.get(*index).copied() == Some(lane)
                                && feature.ranges.iter().any(|range| range.contains(&base))
                        })
                        .map(|(_, feature)| feature)
                });

                if let Some(feature) = on_feature {
                    state.view.feature_ui.open_menu(feature, position);
                } else if let Some((lo, hi)) = state.view.selection()
                    && (lo..=hi).contains(&base)
                {
                    state.view.feature_ui
                        .open_menu(&crate::ui::feature_menu::selection_feature(lo, hi), position);
                }
            }

            let first = (viewport.min.y / metrics.block_h).floor().max(0.0) as usize;
            let last = ((viewport.max.y / metrics.block_h).ceil() as usize).min(metrics.n_blocks());

            for block_index in first..last {
                let block_start = block_index * metrics.bpl;
                let block_end = (block_start + metrics.bpl).min(metrics.len);

                let top = rect.min.y + block_index as f32 * metrics.block_h;

                let sequence_y = top + metrics.sequence_top();

                let block = SequenceBlock {
                    start: block_start,
                    end: block_end,
                    left: rect.min.x + metrics.gutter,
                    top: sequence_y,
                    cell_width: metrics.cw,
                    row_height: metrics.row_h,
                };

                // Draw chromatogram track FIRST (before creating painter to avoid borrow conflict)
                if state.show_chromatogram && metrics.chromatogram_h > 0.0 {
                    let chrom_rect = Rect::from_min_size(
                        Pos2::new(rect.min.x, top + metrics.chromatogram_top()),
                        vec2(width, metrics.chromatogram_h),
                    );
                    if let Some(viewer) = &mut chromatogram_viewer {
                        viewer.draw(ui, chrom_rect, &block, &metrics);
                    }
                }

                let painter = ui.painter();

                // Draw ruler
                draw_ruler(painter, &block, top, metrics.ruler_h, &small, weak);

                // Search highlights
                for (start, end) in state.marks.overlapping(block_start, block_end) {
                    let start = start.max(block_start);
                    let end = end.min(block_end);

                    if start >= end {
                        continue;
                    }

                    painter.rect_filled(
                        Rect::from_min_max(
                            Pos2::new(metrics.x_of(rect.min.x + metrics.gutter, start - block_start), sequence_y),
                            Pos2::new(
                                metrics.x_end(rect.min.x + metrics.gutter, end - block_start),
                                sequence_y + metrics.n_rows as f32 * metrics.row_h,
                            ),
                        ),
                        egui::CornerRadius::ZERO,
                        hit_bg,
                    );
                }

                // Selection highlight
                if let Some((lo, hi)) = selection {
                    let start = lo.max(block_start);
                    let end = hi.saturating_add(1).min(block_end);

                    if start < end {
                        painter.rect_filled(
                            Rect::from_min_max(
                                Pos2::new(metrics.x_of(rect.min.x + metrics.gutter, start - block_start), sequence_y),
                                Pos2::new(
                                    metrics.x_end(rect.min.x + metrics.gutter, end - block_start),
                                    sequence_y + metrics.n_rows as f32 * metrics.row_h,
                                ),
                            ),
                            egui::CornerRadius::ZERO,
                            selection_bg,
                        );
                    }
                }

                // Caret
                if let Some(caret) = state.view.caret
                    && ((caret >= block_start && caret < block_end)
                        || (block_end == metrics.len && caret == block_end))
                {
                    let x = if caret < block_end {
                        metrics.x_of(rect.min.x + metrics.gutter, caret - block_start)
                    } else {
                        metrics.x_end(rect.min.x + metrics.gutter, caret - block_start)
                    };

                    painter.line_segment(
                        [
                            Pos2::new(x, sequence_y),
                            Pos2::new(x, sequence_y + metrics.n_rows as f32 * metrics.row_h),
                        ],
                        Stroke::new(1.5, text_color),
                    );
                }

                // Coordinate label
                painter.text(
                    Pos2::new(rect.min.x + metrics.gutter - metrics.cw, sequence_y),
                    Align2::RIGHT_TOP,
                    (block_start + 1).to_string(),
                    small.clone(),
                    weak,
                );

                // Draw strands
                draw_strands(painter, seq, &block, &font, text_color, weak);

                // Draw restriction enzymes
                if enz_on {
                    let x_at = |cut: usize| {
                        if cut == block_start {
                            rect.min.x + metrics.gutter
                        } else {
                            metrics.x_end(rect.min.x + metrics.gutter, cut - block_start)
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
                        let label = format!(
                            "{} ({})",
                            enzymes[enzyme].name,
                            if cut == 0 { seq.len() } else { cut },
                        );

                        let x = x_at(cut);
                        let label_width = label.chars().count() as f32 * small_cw + 6.0;

                        let mut y_start = sequence_y;

                        if let Some(row) = (0..2).find(|&row| x >= row_end[row]) {
                            row_end[row] = x + label_width;

                            let y = top + metrics.ruler_h + row as f32 * enz_row_h;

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

                // Draw features
                draw_features(
                    painter,
                    seq,
                    &block,
                    &state.derived.lanes,
                    top + metrics.lanes_top(),
                    metrics.lane_h,
                    &small,
                );

                // Draw primers
                let fragments = draw_primers_with_mismatches(
                    painter,
                    primer_marks,
                    &primer_results.mismatch_sets,
                    PrimerLayout {
                        block: &block,
                        template_len: metrics.len,
                        forward_top: top + metrics.forward_top(),
                        reverse_top: top + metrics.reverse_top(),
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
                        state.view.caret = None;

                        if wraps {
                            state.view.anchor = None;
                            state.view.scroll_to = Some(mark.site.start);
                        } else {
                            state.view.anchor = Some(mark.site.start);
                            state.view.head = mark.site.last_base(metrics.len);
                        }

                        ui.ctx().request_repaint();
                    }

                    let action = if wraps {
                        "\nClic para ir al inicio del sitio. \
                             La selección circular aún \
                             no está habilitada."
                    } else {
                        "\nClic para seleccionar el sitio."
                    };

                    let _ = response.on_hover_text(format!(
                        "{}{}",
                        crate::ui::primers_page::matched_primer_tooltip(
                            mark,
                            &primer_results.mismatch_sets[fragment.mark_index],
                            metrics.len,
                        ),
                        action,
                    ));
                }
            }
        });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{Sequence, SeqKind};

    #[test]
    fn test_sequence_editor_new() {
        let sequence = Sequence::new_empty(SeqKind::Dna);
        let document = crate::seqview::Document::from_data(crate::model::DocumentData::new(sequence));
        let state = SequenceEditorState::new(document);
        assert!(!state.show_chromatogram);
        assert!(state.chromatogram_source.is_none());
    }
}