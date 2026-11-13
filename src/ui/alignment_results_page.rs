//! Alignment results viewer tab.

use crate::analysis::alignment::Alignment;
use crate::model::DocumentData;
use crate::ui::theme::{palette, spacing};
use crate::ui::seqview::{DocumentDerived, SeqViewState};
use eframe::egui::{self, FontId, RichText, Ui};

/// Estado de la pestaña de resultados de alineamiento.
#[derive(Default)]
pub struct AlignmentResultsState {
    /// Alineamiento calculado.
    pub alignment: Option<Alignment>,
    /// Nombre del documento query (para "Save as Feature").
    pub query_doc_name: String,
    /// Índice de la pestaña del documento query (para "Save as Feature").
    pub query_doc_tab: Option<usize>,
}

impl AlignmentResultsState {
    pub fn new(alignment: Alignment, query_doc_name: String, query_doc_tab: Option<usize>) -> Self {
        Self {
            alignment: Some(alignment),
            query_doc_name,
            query_doc_tab,
        }
    }
}

/// Muestra la pestaña de resultados de alineamiento.
pub fn show(
    ui: &mut Ui,
    state: &mut AlignmentResultsState,
    _data: &mut DocumentData,
    _view: &mut SeqViewState,
    _derived: &mut DocumentDerived,
    _marks: &crate::search::Marks,
    on_save_feature: &mut dyn FnMut(&Alignment, &str),
    on_close: &mut dyn FnMut(),
) {
    // Clone alignment to avoid borrow issues
    let alignment = state.alignment.clone();
    if let Some(alignment) = alignment {
        show_alignment_result(ui, &alignment, state, on_save_feature, on_close);
    } else {
        // Estado vacío
        let p = palette(ui);
        ui.add_space(spacing::SP_XL);
        ui.label(RichText::new("No alignment data").size(18.0).color(p.fg_muted));
    }
}

fn show_alignment_result(
    ui: &mut Ui,
    alignment: &Alignment,
    state: &mut AlignmentResultsState,
    on_save_feature: &mut dyn FnMut(&Alignment, &str),
    on_close: &mut dyn FnMut(),
) {
    let p = palette(ui);

    // === Toolbar: title + primary actions ===
    ui.horizontal(|ui| {
        ui.strong("Pairwise Alignment");
        ui.add_space(spacing::SP_MD);

        // Separator before stats
        ui.separator();

        // Statistics in a clean group
        ui.group(|ui| {
            ui.horizontal(|ui| {
                ui.add_space(spacing::SP_SM);
                stat_item(ui, "Score", alignment.score.to_string());
                ui.add_space(spacing::SP_SM);
                stat_item(ui, "Identity", format!("{:.1}%", alignment.identity));
                ui.add_space(spacing::SP_SM);
                stat_item(ui, "Length", format!("{} bp", alignment.aligned_len()));
                ui.add_space(spacing::SP_SM);
                stat_item(ui, "Matches", alignment.matches().to_string());
                ui.add_space(spacing::SP_SM);
                stat_item(ui, "Mismatches", alignment.mismatches().to_string());
                ui.add_space(spacing::SP_SM);
                stat_item(ui, "Gaps", alignment.gaps().to_string());
                ui.add_space(spacing::SP_SM);
            });
        });
    });

    ui.add_space(spacing::SP_SM);
    ui.separator();
    ui.add_space(spacing::SP_SM);

    // === Action bar ===
    ui.horizontal(|ui| {
        // Primary actions on the left
        if ui.add(egui::Button::new("Save as Feature")).clicked() {
            on_save_feature(alignment, &state.query_doc_name);
        }
        ui.add_space(spacing::SP_XS);
        if ui.add(egui::Button::new("Export FASTA")).clicked() {
            export_alignment(ui, alignment);
        }
        ui.add_space(spacing::SP_XS);
        if ui.add(egui::Button::new("Export Clustal")).clicked() {
            export_clustal(ui, alignment);
        }

        // Close on the right
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if ui.add(egui::Button::new("Close")).clicked() {
                on_close();
            }
        });
    });

    ui.add_space(spacing::SP_SM);
    ui.separator();
    ui.add_space(spacing::SP_SM);

    // === Alignment view (SnapGene style) ===
    let font = FontId::monospace(12.0);
    let block_size = 60;
    let query_aligned = alignment.query_aligned.as_bytes();
    let target_aligned = alignment.target_aligned.as_bytes();
    let midline = alignment.midline.as_bytes();

    let total = query_aligned.len();
    let n_blocks = total.div_ceil(block_size);

    // Outer scroll area
    egui::ScrollArea::horizontal()
        .auto_shrink([false, false])
        .show(ui, |ui| {
            // Main container frame
            egui::Frame::new()
                .fill(p.surface)
                .stroke(egui::Stroke::new(1.0, p.border))
                .inner_margin(spacing::SP_MD as f32)
                .show(ui, |ui| {
                    ui.set_min_width((block_size as f32 * 9.5) + spacing::SP_MD as f32 * 4.0);

                    for block in 0..n_blocks {
                        let start = block * block_size;
                        let end = (start + block_size).min(total);

                        // Position number on the left
                        let pos = start + 1;

                        ui.horizontal(|ui| {
                            // Position label
                            ui.label(
                                RichText::new(format!("{:>6}", pos))
                                    .font(font.clone())
                                    .color(p.fg_muted)
                                    .monospace(),
                            );
                            ui.add_space(spacing::SP_SM);

                            // Three columns: Query, Midline, Target
                            ui.columns(3, |cols| {
                                // Query sequence
                                let segment_q = std::str::from_utf8(&query_aligned[start..end]).unwrap();
                                draw_aligned_line(&mut cols[0], "Query", segment_q, &midline[start..end], true, &font, &p);

                                // Midline
                                let segment_m = std::str::from_utf8(&midline[start..end]).unwrap();
                                draw_midline(&mut cols[1], segment_m, &font, &p);

                                // Target sequence
                                let segment_t = std::str::from_utf8(&target_aligned[start..end]).unwrap();
                                draw_aligned_line(&mut cols[2], "Target", segment_t, &midline[start..end], false, &font, &p);
                            });
                        });

                        ui.add_space(spacing::SP_XS);
                    }
                });
        });
}

/// Renders a single stat item: label + value
fn stat_item(ui: &mut Ui, label: &str, value: String) {
    ui.label(RichText::new(label).color(ui.visuals().weak_text_color()).size(11.0));
    ui.add_space(4.0);
    ui.label(RichText::new(value).strong().monospace().size(12.0));
}

/// Draws one aligned sequence line with label
fn draw_aligned_line(
    ui: &mut Ui,
    label: &str,
    seq: &str,
    midline: &[u8],
    is_query: bool,
    font: &FontId,
    p: &crate::ui::theme::Palette,
) {
    // Label
    let label_color = if is_query { p.accent } else { p.accent };
    ui.label(RichText::new(label).strong().font(font.clone()).color(label_color).monospace());
    ui.add_space(spacing::SP_SM);

    // Colored sequence
    draw_colored_sequence(ui, seq, midline, font, p);
}

/// Draws the midline (match/mismatch/gap indicators)
fn draw_midline(
    ui: &mut Ui,
    midline: &str,
    font: &FontId,
    p: &crate::ui::theme::Palette,
) {
    // Offset to align with sequence labels
    ui.add_space(spacing::SP_SM * 2.0); // "Query  " width approximation
    ui.add_space(spacing::SP_SM);

    // Midline uses muted color
    ui.label(RichText::new(midline).font(font.clone()).color(p.fg_muted).monospace());
}

/// Dibuja una secuencia con colores: match=verde, mismatch=rojo, gap=gris
fn draw_colored_sequence(
    ui: &mut Ui,
    seq: &str,
    midline: &[u8],
    font: &FontId,
    p: &crate::ui::theme::Palette,
) {
    // Colores para match/mismatch/gap - tema-adaptados
    let match_color = if ui.visuals().dark_mode {
        egui::Color32::from_rgb(0x81, 0xC7, 0x84) // green 300
    } else {
        egui::Color32::from_rgb(0x38, 0x8E, 0x3C) // green 700
    };
    let mismatch_color = if ui.visuals().dark_mode {
        egui::Color32::from_rgb(0xE5, 0x73, 0x73) // red 300
    } else {
        egui::Color32::from_rgb(0xC6, 0x28, 0x28) // red 700
    };
    let gap_color = if ui.visuals().dark_mode {
        egui::Color32::from_rgb(0xB0, 0xB0, 0xB0) // gray 400
    } else {
        egui::Color32::from_rgb(0x75, 0x75, 0x75) // gray 600
    };

    let mut last_color = None;
    let mut current_segment = String::new();

    for (i, ch) in seq.chars().enumerate() {
        let mid = midline.get(i).copied().unwrap_or(b' ');
        let color = if ch == '-' || ch == '.' {
            gap_color
        } else if mid == b'|' || mid == b':' {
            match_color
        } else {
            mismatch_color
        };

        if last_color != Some(color) {
            if !current_segment.is_empty() {
                ui.label(RichText::new(&current_segment).font(font.clone()).color(last_color.unwrap_or(p.fg)).monospace());
                current_segment.clear();
            }
            last_color = Some(color);
        }
        current_segment.push(ch);
    }

    if !current_segment.is_empty() {
        ui.label(RichText::new(&current_segment).font(font.clone()).color(last_color.unwrap_or(p.fg)).monospace());
    }
}

fn export_alignment(ui: &mut Ui, alignment: &Alignment) {
    let output = format!(
        ">query\n{}\n>target\n{}\n",
        alignment.query_aligned, alignment.target_aligned
    );
    ui.ctx().copy_text(output);
}

fn export_clustal(ui: &mut Ui, alignment: &Alignment) {
    let output = format!(
        "CLUSTAL W (1.83) alignment\n\nquery         {}\ntarget        {}\n\n",
        alignment.query_aligned, alignment.target_aligned
    );
    ui.ctx().copy_text(output);
}