//! Alignment results viewer tab.

use crate::analysis::alignment::Alignment;
use crate::ui::theme::{palette, spacing};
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
    /// Desplazamiento 0-based del rango alineado dentro del documento query.
    pub query_offset: usize,
    /// Último mensaje de exportación correcta.
    pub status: Option<String>,
    /// Último error de exportación.
    pub error: Option<String>,
}

impl AlignmentResultsState {
    pub fn new(
        alignment: Alignment,
        query_doc_name: String,
        query_doc_tab: Option<usize>,
        query_offset: usize,
    ) -> Self {
        Self {
            alignment: Some(alignment),
            query_doc_name,
            query_doc_tab,
            query_offset,
            status: None,
            error: None,
        }
    }
}

/// Muestra la pestaña de resultados de alineamiento.
pub fn show(
    ui: &mut Ui,
    state: &mut AlignmentResultsState,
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
        ui.label(
            RichText::new("Sin datos de alineamiento")
                .size(18.0)
                .color(p.fg_muted),
        );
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
        ui.label(egui::RichText::new("Alineamiento pareado").family(crate::ui::fonts::bold()));
        ui.add_space(spacing::SP_MD);

        // Separator before stats
        ui.separator();

        // Statistics in a clean group
        ui.group(|ui| {
            ui.horizontal(|ui| {
                ui.add_space(spacing::SP_SM);
                stat_item(ui, "Puntuación", alignment.score.to_string());
                ui.add_space(spacing::SP_SM);
                stat_item(ui, "Identidad", format!("{:.1}%", alignment.identity));
                ui.add_space(spacing::SP_SM);
                if alignment.has_distinct_similarity() {
                    stat_item(ui, "Similitud", format!("{:.1}%", alignment.similarity));
                    ui.add_space(spacing::SP_SM);
                }
                stat_item(ui, "Longitud", format!("{} bp", alignment.aligned_len()));
                ui.add_space(spacing::SP_SM);
                stat_item(
                    ui,
                    "Rango objetivo",
                    format!("{}..{}", alignment.target_start + 1, alignment.target_end),
                );
                ui.add_space(spacing::SP_SM);
                stat_item(ui, "Coincidencias", alignment.matches().to_string());
                ui.add_space(spacing::SP_SM);
                stat_item(ui, "Diferencias", alignment.mismatches().to_string());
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
        let can_save = state.query_doc_tab.is_some();
        if ui
            .add_enabled(can_save, egui::Button::new("Guardar como feature"))
            .on_disabled_hover_text("Usa un documento como consulta para crear una feature.")
            .clicked()
        {
            on_save_feature(alignment, &state.query_doc_name);
        }
        ui.add_space(spacing::SP_XS);
        if ui.add(egui::Button::new("Exportar FASTA…")).clicked() {
            export_alignment(state, alignment, AlignmentExport::Fasta);
        }
        ui.add_space(spacing::SP_XS);
        if ui.add(egui::Button::new("Exportar Clustal…")).clicked() {
            export_alignment(state, alignment, AlignmentExport::Clustal);
        }

        // Close on the right
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if ui.add(egui::Button::new("Cerrar")).clicked() {
                on_close();
            }
        });
    });

    if let Some(error) = &state.error {
        ui.add_space(spacing::SP_XS);
        ui.colored_label(p.danger, error);
    } else if let Some(status) = &state.status {
        ui.add_space(spacing::SP_XS);
        ui.label(RichText::new(status).color(p.fg_muted).size(12.0));
    }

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

    // Solo se construyen los bloques visibles; el alineamiento puede
    // contener miles de filas y no debe generar todos los widgets por frame.
    egui::ScrollArea::both()
        .auto_shrink([false, false])
        .show_rows(ui, 28.0, n_blocks, |ui, visible| {
            egui::Frame::new()
                .fill(p.surface)
                .stroke(egui::Stroke::new(1.0, p.border))
                .inner_margin(spacing::SP_MD)
                .show(ui, |ui| {
                    ui.set_min_width((block_size as f32 * 9.5) + spacing::SP_MD * 4.0);

                    for block in visible {
                        let start = block * block_size;
                        let end = (start + block_size).min(total);
                        let pos = start + 1;

                        ui.horizontal(|ui| {
                            ui.label(
                                RichText::new(format!("{:>6}", pos))
                                    .font(font.clone())
                                    .color(p.fg_muted)
                                    .monospace(),
                            );
                            ui.add_space(spacing::SP_SM);

                            ui.columns(3, |cols| {
                                let segment_q =
                                    std::str::from_utf8(&query_aligned[start..end]).unwrap();
                                draw_aligned_line(
                                    &mut cols[0],
                                    "Consulta",
                                    segment_q,
                                    &midline[start..end],
                                    &font,
                                    &p,
                                );

                                let segment_m = std::str::from_utf8(&midline[start..end]).unwrap();
                                draw_midline(&mut cols[1], segment_m, &font, &p);

                                let segment_t =
                                    std::str::from_utf8(&target_aligned[start..end]).unwrap();
                                draw_aligned_line(
                                    &mut cols[2],
                                    "Objetivo",
                                    segment_t,
                                    &midline[start..end],
                                    &font,
                                    &p,
                                );
                            });
                        });

                        ui.add_space(spacing::SP_XS);
                    }
                });
        });
}

/// Renders a single stat item: label + value
fn stat_item(ui: &mut Ui, label: &str, value: String) {
    ui.label(
        RichText::new(label)
            .color(ui.visuals().weak_text_color())
            .size(11.0),
    );
    ui.add_space(4.0);
    ui.label(RichText::new(value).strong().monospace().size(12.0));
}

/// Draws one aligned sequence line with label
fn draw_aligned_line(
    ui: &mut Ui,
    label: &str,
    seq: &str,
    midline: &[u8],
    font: &FontId,
    p: &crate::ui::theme::Palette,
) {
    // Label
    ui.label(
        RichText::new(label)
            .strong()
            .font(font.clone())
            .color(p.link)
            .monospace(),
    );
    ui.add_space(spacing::SP_SM);

    // Colored sequence
    draw_colored_sequence(ui, seq, midline, font, p);
}

/// Draws the midline (match/mismatch/gap indicators)
fn draw_midline(ui: &mut Ui, midline: &str, font: &FontId, p: &crate::ui::theme::Palette) {
    // Offset to align with sequence labels
    ui.add_space(spacing::SP_SM * 2.0); // "Query  " width approximation
    ui.add_space(spacing::SP_SM);

    // Midline uses muted color
    ui.label(
        RichText::new(midline)
            .font(font.clone())
            .color(p.fg_muted)
            .monospace(),
    );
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
                ui.label(
                    RichText::new(&current_segment)
                        .font(font.clone())
                        .color(last_color.unwrap_or(p.fg))
                        .monospace(),
                );
                current_segment.clear();
            }
            last_color = Some(color);
        }
        current_segment.push(ch);
    }

    if !current_segment.is_empty() {
        ui.label(
            RichText::new(&current_segment)
                .font(font.clone())
                .color(last_color.unwrap_or(p.fg))
                .monospace(),
        );
    }
}

#[derive(Clone, Copy)]
enum AlignmentExport {
    Fasta,
    Clustal,
}

fn export_alignment(
    state: &mut AlignmentResultsState,
    alignment: &Alignment,
    format: AlignmentExport,
) {
    let (extension, filter_name, filters, contents) = match format {
        AlignmentExport::Fasta => (
            "fasta",
            "FASTA",
            &["fasta", "fa", "fas"][..],
            format!(
                ">query\n{}\n>target\n{}\n",
                alignment.query_aligned, alignment.target_aligned
            ),
        ),
        AlignmentExport::Clustal => (
            "aln",
            "Clustal",
            &["aln", "clustal"][..],
            format!(
                "CLUSTAL W (1.83) alignment\n\nquery         {}\ntarget        {}\n\n",
                alignment.query_aligned, alignment.target_aligned
            ),
        ),
    };

    let stem = state
        .query_doc_name
        .chars()
        .map(|ch| {
            if ch.is_ascii_alphanumeric() || ch == '-' || ch == '_' {
                ch
            } else {
                '_'
            }
        })
        .collect::<String>();
    let stem = if stem.is_empty() { "alignment" } else { &stem };

    let Some(path) = rfd::FileDialog::new()
        .set_title("Exportar alineamiento")
        .set_file_name(format!("{stem}.{extension}"))
        .add_filter(filter_name, filters)
        .save_file()
    else {
        return;
    };

    match crate::export::write_atomically(&path, contents.as_bytes()) {
        Ok(()) => {
            state.error = None;
            state.status = Some(format!("Exported to {}.", path.display()));
        }
        Err(error) => {
            state.status = None;
            state.error = Some(format!("No se pudo exportar {}: {error}", path.display()));
        }
    }
}
