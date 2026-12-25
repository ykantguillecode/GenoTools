//! Alignment results viewer tab.

use crate::analysis::alignment::Alignment;
use crate::ui::seqview::DocId;
use crate::ui::theme::{palette, spacing};
use eframe::egui::{
    self, Align2, Color32, FontId, RichText, Sense, Stroke, Ui,
    text::{LayoutJob, TextFormat},
};

const VIEWER_LINE_HEIGHT: f32 = 18.0;
const VIEWER_BLOCK_HEIGHT: f32 = 68.0;
const VIEWER_GUTTER: f32 = 104.0;

/// Estado de la pestaña de resultados de alineamiento.
#[derive(Default)]
pub struct AlignmentResultsState {
    /// Alineamiento calculado.
    pub alignment: Option<Alignment>,
    /// Nombre del documento query (para "Save as Feature").
    pub query_doc_name: String,
    /// Documento query (para "Save as Feature").
    pub query_doc: Option<DocId>,
    /// Desplazamiento 0-based del rango alineado dentro del documento query.
    pub query_offset: usize,
    /// Nombre del documento o secuencia target (para "Save as Feature").
    pub target_name: String,
    /// Último mensaje de exportación correcta.
    pub status: Option<String>,
    /// Último error de exportación.
    pub error: Option<String>,
}

impl AlignmentResultsState {
    pub fn new(
        alignment: Alignment,
        query_doc_name: String,
        query_doc: Option<DocId>,
        query_offset: usize,
        target_name: String,
    ) -> Self {
        Self {
            alignment: Some(alignment),
            query_doc_name,
            query_doc,
            query_offset,
            target_name,
            status: None,
            error: None,
        }
    }
}

/// Lo que la pestaña pide a la aplicación tras dibujarse.
#[derive(Default)]
pub struct AlignmentOutput {
    pub close: bool,
    pub save_feature: Option<Alignment>,
}

/// Muestra la pestaña de resultados de alineamiento.
pub fn show(ui: &mut Ui, state: &mut AlignmentResultsState) -> AlignmentOutput {
    let mut output = AlignmentOutput::default();
    if let Some(alignment) = state.alignment.take() {
        show_alignment_result(
            ui,
            &alignment,
            state,
            &mut |alignment| output.save_feature = Some(alignment.clone()),
            &mut || output.close = true,
        );
        state.alignment = Some(alignment);
    } else {
        // Estado vacío
        let p = palette(ui);
        ui.add_space(spacing::SP_XL);
        ui.label(
            RichText::new(tr!("No alignment data", "Sin datos de alineamiento"))
                .size(18.0)
                .color(p.fg_muted),
        );
    }
    output
}

fn show_alignment_result(
    ui: &mut Ui,
    alignment: &Alignment,
    state: &mut AlignmentResultsState,
    on_save_feature: &mut dyn FnMut(&Alignment),
    on_close: &mut dyn FnMut(),
) {
    let p = palette(ui);

    // === Encabezado ===
    ui.horizontal(|ui| {
        ui.label(
            RichText::new(tr!("Pairwise alignment", "Alineamiento pareado"))
                .size(16.0)
                .family(crate::ui::fonts::bold()),
        );
        ui.add_space(spacing::SP_SM);
        ui.label(
            RichText::new(trf!("Query: {}", "Consulta: {}", state.query_doc_name))
                .size(12.0)
                .color(p.fg_muted),
        );
    });

    ui.add_space(spacing::SP_XS);

    // === Estadísticas ===
    egui::Frame::new()
        .fill(p.bg)
        .stroke(Stroke::new(1.0, p.border))
        .corner_radius(6)
        .inner_margin(egui::Margin::symmetric(
            spacing::SP_SM as i8,
            spacing::SP_XS as i8,
        ))
        .show(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.spacing_mut().item_spacing.x = spacing::SP_MD;

                stat_item(ui, tr!("Score", "Puntuación"), alignment.score.to_string());
                stat_item(
                    ui,
                    tr!("Identity", "Identidad"),
                    format!("{:.1}%", alignment.identity),
                );
                if alignment.has_distinct_similarity() {
                    stat_item(
                        ui,
                        tr!("Similarity", "Similitud"),
                        format!("{:.1}%", alignment.similarity),
                    );
                }
                stat_item(
                    ui,
                    tr!("Length", "Longitud"),
                    trf!("{} bp", "{} pb", alignment.aligned_len()),
                );
                stat_item(
                    ui,
                    tr!("Target range", "Rango objetivo"),
                    format!("{}..{}", alignment.target_start + 1, alignment.target_end),
                );
                stat_item(
                    ui,
                    tr!("Matches", "Coincidencias"),
                    alignment.matches().to_string(),
                );
                stat_item(
                    ui,
                    tr!("Mismatches", "Desapareamientos"),
                    alignment.mismatches().to_string(),
                );
                stat_item(ui, "Gaps", alignment.gaps().to_string());
            });
        });

    ui.add_space(spacing::SP_XS);

    // === Acciones ===
    ui.horizontal_wrapped(|ui| {
        let can_save = state.query_doc.is_some();
        if ui
            .add_enabled(
                can_save,
                egui::Button::new(tr!("Save as feature", "Guardar como feature")),
            )
            .on_disabled_hover_text(tr!(
                "Use a document as the query to create a feature.",
                "Usa un documento como consulta para crear una feature."
            ))
            .clicked()
        {
            on_save_feature(alignment);
        }
        if ui
            .add(egui::Button::new(tr!("Export FASTA…", "Exportar FASTA…")))
            .clicked()
        {
            export_alignment(state, alignment, AlignmentExport::Fasta);
        }
        if ui
            .add(egui::Button::new(tr!(
                "Export Clustal…",
                "Exportar Clustal…"
            )))
            .clicked()
        {
            export_alignment(state, alignment, AlignmentExport::Clustal);
        }

        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if ui.add(egui::Button::new(tr!("Close", "Cerrar"))).clicked() {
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

    ui.add_space(spacing::SP_XS);

    // === Visor de secuencias ===
    show_alignment_viewer(ui, alignment, state.query_offset);
}

pub(crate) fn show_alignment_viewer(ui: &mut Ui, alignment: &Alignment, query_offset: usize) {
    let p = palette(ui);
    let colors = AlignmentColors::for_ui(ui);
    let font = FontId::monospace(13.0);
    let char_width = ui
        .painter()
        .layout_no_wrap("M".to_owned(), font.clone(), p.fg)
        .size()
        .x
        .max(1.0);

    let total = alignment.query_aligned.len();
    let query_aligned = alignment.query_aligned.as_bytes();
    let target_aligned = alignment.target_aligned.as_bytes();
    let midline = alignment.midline.as_bytes();

    egui::Frame::new()
        .fill(p.surface)
        .stroke(Stroke::new(1.0, p.border))
        .corner_radius(6)
        .inner_margin(spacing::SP_SM)
        .show(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.label(
                    RichText::new(tr!("Aligned sequences", "Secuencias alineadas"))
                        .size(13.0)
                        .family(crate::ui::fonts::bold()),
                );
                ui.add_space(spacing::SP_MD);
                legend_item(
                    ui,
                    "|",
                    tr!("match", "coincidencia"),
                    colors.matches,
                    p.fg_muted,
                );
                legend_item(
                    ui,
                    ":",
                    tr!("conserved", "conservada"),
                    colors.conservative,
                    p.fg_muted,
                );
                legend_item(
                    ui,
                    ".",
                    tr!("mismatch", "desapareamiento"),
                    colors.mismatch,
                    p.fg_muted,
                );
                legend_item(ui, "-", "gap", colors.gap, p.fg_muted);
            });

            ui.add_space(spacing::SP_XS);
            ui.separator();
            ui.add_space(spacing::SP_XS);

            if total == 0 {
                ui.weak(tr!(
                    "The alignment has no columns.",
                    "El alineamiento no contiene columnas."
                ));
                return;
            }

            let available = ui.available_width();
            let usable = (available - VIEWER_GUTTER - 14.0).max(char_width * 24.0);
            let bases_per_line = (usable / char_width).floor().clamp(24.0, 220.0) as usize;
            let blocks = total.div_ceil(bases_per_line);

            egui::ScrollArea::both()
                .id_salt("alignment_result_viewer")
                .auto_shrink([false, false])
                .show_rows(ui, VIEWER_BLOCK_HEIGHT, blocks, |ui, visible| {
                    for block in visible {
                        draw_alignment_block(
                            ui,
                            block,
                            bases_per_line,
                            char_width,
                            query_offset,
                            alignment,
                            query_aligned,
                            target_aligned,
                            midline,
                            &font,
                            &p,
                            colors,
                        );
                    }
                });
        });
}

/// Dibuja un bloque de hasta `bases_per_line` columnas con tres líneas:
/// consulta, identidad y objetivo.
#[allow(clippy::too_many_arguments)]
fn draw_alignment_block(
    ui: &mut Ui,
    block: usize,
    bases_per_line: usize,
    char_width: f32,
    query_offset: usize,
    alignment: &Alignment,
    query_aligned: &[u8],
    target_aligned: &[u8],
    midline: &[u8],
    font: &FontId,
    p: &crate::ui::theme::Palette,
    colors: AlignmentColors,
) {
    let start = block * bases_per_line;
    let end = (start + bases_per_line).min(query_aligned.len());
    let row_width = ui
        .available_width()
        .max(VIEWER_GUTTER + bases_per_line as f32 * char_width + 16.0);

    let (rect, response) =
        ui.allocate_exact_size(egui::vec2(row_width, VIEWER_BLOCK_HEIGHT), Sense::hover());
    response.widget_info(|| {
        egui::WidgetInfo::labeled(
            egui::Role::Canvas,
            true,
            trf!(
                "Alignment block, columns {} to {} of {}, identity {:.1}%, {} gaps",
                "Bloque del alineamiento, columnas {} a {} de {}, identidad {:.1} %, {} huecos",
                start + 1,
                end,
                query_aligned.len(),
                alignment.identity,
                alignment.gaps()
            ),
        )
    });

    if response.hovered() {
        ui.painter()
            .rect_filled(rect, 0.0, p.surface_hover.gamma_multiply(0.28));
    }

    if end <= start {
        return;
    }

    let query_pos = aligned_position(query_aligned, start, query_offset + alignment.query_start);
    let target_pos = aligned_position(target_aligned, start, alignment.target_start);

    let y = rect.top() + 6.0;
    let coord_font = FontId::monospace(11.0);
    let label_font = FontId::proportional(10.5);
    let painter = ui.painter();

    painter.text(
        egui::pos2(rect.left() + 46.0, y),
        Align2::RIGHT_TOP,
        query_pos.to_string(),
        coord_font.clone(),
        p.fg_subtle,
    );
    painter.text(
        egui::pos2(rect.left() + 54.0, y + 1.0),
        Align2::LEFT_TOP,
        tr!("Query", "Consulta"),
        label_font.clone(),
        p.fg,
    );

    painter.text(
        egui::pos2(rect.left() + 46.0, y + VIEWER_LINE_HEIGHT * 2.0),
        Align2::RIGHT_TOP,
        target_pos.to_string(),
        coord_font,
        p.fg_subtle,
    );
    painter.text(
        egui::pos2(rect.left() + 54.0, y + VIEWER_LINE_HEIGHT * 2.0 + 1.0),
        Align2::LEFT_TOP,
        tr!("Target", "Objetivo"),
        label_font,
        p.fg,
    );

    let seq_x = rect.left() + VIEWER_GUTTER;

    let query_segment = &query_aligned[start..end];
    let target_segment = &target_aligned[start..end];
    let midline_segment = &midline[start..end];

    let query_job = sequence_job(query_segment, midline_segment, font, p, colors);
    let midline_job = midline_job(midline_segment, font, p, colors);
    let target_job = sequence_job(target_segment, midline_segment, font, p, colors);

    painter.galley(egui::pos2(seq_x, y), painter.layout_job(query_job), p.fg);
    painter.galley(
        egui::pos2(seq_x, y + VIEWER_LINE_HEIGHT),
        painter.layout_job(midline_job),
        p.fg_muted,
    );
    painter.galley(
        egui::pos2(seq_x, y + VIEWER_LINE_HEIGHT * 2.0),
        painter.layout_job(target_job),
        p.fg,
    );

    if block + 1 < query_aligned.len().div_ceil(bases_per_line) {
        painter.line_segment(
            [
                egui::pos2(rect.left() + 4.0, rect.bottom() - 1.0),
                egui::pos2(rect.right() - 4.0, rect.bottom() - 1.0),
            ],
            Stroke::new(1.0, p.divider),
        );
    }
}

fn aligned_position(sequence: &[u8], start: usize, offset: usize) -> usize {
    let consumed = sequence[..start]
        .iter()
        .filter(|&&base| base != b'-')
        .count();

    offset + consumed + 1
}

/// Construye una línea monoespaciada agrupando tramos del mismo color.
fn sequence_job(
    sequence: &[u8],
    midline: &[u8],
    font: &FontId,
    p: &crate::ui::theme::Palette,
    colors: AlignmentColors,
) -> LayoutJob {
    let mut job = LayoutJob::default();
    job.wrap.max_width = f32::INFINITY;
    job.wrap.max_rows = 1;

    let mut run = String::new();
    let mut run_color = None;

    for (index, &base) in sequence.iter().enumerate() {
        let middle = midline.get(index).copied().unwrap_or(b' ');
        let character = base as char;
        let color = if character == '-' || character == '.' {
            colors.gap
        } else if middle == b'.' {
            colors.mismatch
        } else if middle == b':' {
            colors.conservative
        } else {
            p.fg
        };

        if run_color != Some(color) {
            flush_run(&mut job, &mut run, run_color, font);
            run_color = Some(color);
        }
        run.push(character);
    }

    flush_run(&mut job, &mut run, run_color, font);
    job
}

fn midline_job(
    midline: &[u8],
    font: &FontId,
    p: &crate::ui::theme::Palette,
    colors: AlignmentColors,
) -> LayoutJob {
    let mut job = LayoutJob::default();
    job.wrap.max_width = f32::INFINITY;
    job.wrap.max_rows = 1;

    let mut run = String::new();
    let mut run_color = None;

    for &symbol in midline {
        let color = match symbol {
            b'|' => colors.matches,
            b':' => colors.conservative,
            b'.' => colors.mismatch,
            b'-' => colors.gap,
            _ => p.fg_subtle,
        };

        if run_color != Some(color) {
            flush_run(&mut job, &mut run, run_color, font);
            run_color = Some(color);
        }
        run.push(symbol as char);
    }

    flush_run(&mut job, &mut run, run_color, font);
    job
}

fn flush_run(job: &mut LayoutJob, run: &mut String, color: Option<Color32>, font: &FontId) {
    if run.is_empty() {
        return;
    }

    job.append(
        run,
        0.0,
        TextFormat {
            font_id: font.clone(),
            color: color.unwrap_or(Color32::PLACEHOLDER),
            ..Default::default()
        },
    );
    run.clear();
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

fn legend_item(
    ui: &mut Ui,
    symbol: &str,
    label: &str,
    symbol_color: Color32,
    label_color: Color32,
) {
    ui.label(
        RichText::new(symbol)
            .monospace()
            .strong()
            .color(symbol_color),
    );
    ui.label(RichText::new(label).size(10.5).color(label_color));
}

#[derive(Clone, Copy)]
struct AlignmentColors {
    matches: Color32,
    conservative: Color32,
    mismatch: Color32,
    gap: Color32,
}

impl AlignmentColors {
    fn for_ui(ui: &Ui) -> Self {
        if ui.visuals().dark_mode {
            Self {
                matches: Color32::from_rgb(0x81, 0xC7, 0x84),
                conservative: Color32::from_rgb(0x64, 0xB5, 0xF6),
                mismatch: Color32::from_rgb(0xE5, 0x73, 0x73),
                gap: Color32::from_rgb(0xB0, 0xB0, 0xB0),
            }
        } else {
            Self {
                matches: Color32::from_rgb(0x2E, 0x7D, 0x32),
                conservative: Color32::from_rgb(0x15, 0x65, 0xC0),
                mismatch: Color32::from_rgb(0xC6, 0x28, 0x28),
                gap: Color32::from_rgb(0x75, 0x75, 0x75),
            }
        }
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

    export_text(
        tr!("Export alignment", "Exportar alineamiento"),
        &state.query_doc_name,
        "alignment",
        extension,
        filter_name,
        filters,
        &contents,
        &mut state.status,
        &mut state.error,
    );
}

/// Pide la ruta y escribe una exportación de alineamiento.
#[allow(clippy::too_many_arguments)]
pub(crate) fn export_text(
    title: &str,
    stem: &str,
    fallback_stem: &str,
    extension: &str,
    filter_name: &str,
    filters: &[&str],
    contents: &str,
    status: &mut Option<String>,
    error: &mut Option<String>,
) {
    let stem = stem
        .chars()
        .map(|ch| {
            if ch.is_ascii_alphanumeric() || ch == '-' || ch == '_' {
                ch
            } else {
                '_'
            }
        })
        .collect::<String>();
    let stem = if stem.is_empty() {
        fallback_stem
    } else {
        &stem
    };

    let Some(path) = rfd::FileDialog::new()
        .set_title(title)
        .set_file_name(format!("{stem}.{extension}"))
        .add_filter(filter_name, filters)
        .save_file()
    else {
        return;
    };

    match crate::export::write_atomically(&path, contents.as_bytes()) {
        Ok(()) => {
            *error = None;
            *status = Some(trf!("Exported to {}.", "Exportado a {}.", path.display()));
        }
        Err(io_error) => {
            *status = None;
            *error = Some(trf!(
                "Could not export {}: {io_error}",
                "No se pudo exportar {}: {io_error}",
                path.display()
            ));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui_kittest::kittest::Queryable;

    #[test]
    fn the_alignment_block_announces_identity_and_gaps() {
        crate::i18n::set_lang(crate::i18n::Lang::En);
        let alignment = crate::analysis::alignment::align_global_dna("ACGTACGT", "ACGTCGT");
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(900.0, 300.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui(move |ui| show_alignment_viewer(ui, &alignment, 0));
        harness.run();
        harness.get_by_label_contains("Alignment block, columns 1 to 8 of 8, identity");
        harness.get_by_label_contains("1 gaps");
    }
}
