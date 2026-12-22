//! Multiple sequence alignment results viewer tab.

use crate::analysis::msa::{MsaResult, MsaTree, identity_matrix};
use crate::ui::layout::collapsing_header;
use crate::ui::theme::{Palette, palette, spacing};
use eframe::egui::{
    self, Align2, Color32, FontId, Rect, RichText, Sense, Stroke, Ui, Vec2,
    text::{LayoutJob, TextFormat},
};
use std::collections::HashSet;
use std::fmt::Write as _;

const VIEWER_ROW_HEIGHT: f32 = 22.0;
const VIEWER_RULER_HEIGHT: f32 = 20.0;
const VIEWER_CONSERVATION_HEIGHT: f32 = 20.0;
const VIEWER_NAME_MIN_WIDTH: f32 = 132.0;
const VIEWER_NAME_MAX_WIDTH: f32 = 240.0;
const VIEWER_END_GUTTER: f32 = 44.0;
const VIEWER_MIN_GRID_WIDTH: f32 = 160.0;
const VIEWER_SCROLLBAR_ALLOWANCE: f32 = 14.0;
const VIEWER_BASE_FONT_SIZE: f32 = 13.0;
const VIEWER_MAX_BASES_PER_PAGE: usize = 200;
const VIEWER_BLOCK_GAP: f32 = 12.0;

/// Estado de la pestaña de resultados de alineamiento múltiple.
#[derive(Default)]
pub struct MsaResultsState {
    /// Alineamiento múltiple calculado.
    pub result: Option<MsaResult>,
    /// Último mensaje de exportación correcta.
    pub status: Option<String>,
    /// Último error de exportación.
    pub error: Option<String>,
}

impl MsaResultsState {
    pub fn new(result: MsaResult) -> Self {
        Self {
            result: Some(result),
            status: None,
            error: None,
        }
    }
}

/// Muestra la pestaña de resultados del MSA; devuelve `true` si se pidió cerrarla.
pub fn show(ui: &mut Ui, state: &mut MsaResultsState) -> bool {
    let MsaResultsState {
        result,
        status,
        error,
    } = state;

    let Some(result) = result.as_ref() else {
        let p = palette(ui);
        ui.add_space(spacing::SP_XL);
        ui.label(
            RichText::new(tr!(
                "No multiple alignment data",
                "Sin datos de alineamiento múltiple"
            ))
            .size(18.0)
            .color(p.fg_muted),
        );
        return false;
    };

    let mut close = false;
    show_result(ui, result, status, error, &mut || close = true);
    close
}

fn show_result(
    ui: &mut Ui,
    result: &MsaResult,
    status: &mut Option<String>,
    error: &mut Option<String>,
    on_close: &mut dyn FnMut(),
) {
    let p = palette(ui);
    let average = average_conservation(result);

    ui.horizontal(|ui| {
        ui.label(
            RichText::new(tr!("Multiple alignment", "Alineamiento múltiple"))
                .size(16.0)
                .family(crate::ui::fonts::bold()),
        );
        ui.add_space(spacing::SP_SM);
        ui.label(
            RichText::new(trf!(
                "{} sequences · {} columns",
                "{} secuencias · {} columnas",
                result.rows.len(),
                result.aligned_len()
            ))
            .size(11.0)
            .color(p.fg_muted),
        );
    });

    ui.add_space(spacing::SP_XS);

    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = spacing::SP_SM;
        stat_chip(
            ui,
            tr!("Sequences", "Secuencias"),
            result.rows.len().to_string(),
        );
        stat_chip(
            ui,
            tr!("Columns", "Columnas"),
            result.aligned_len().to_string(),
        );
        stat_chip(
            ui,
            tr!("Mean conservation", "Conservación media"),
            format!("{:.1} %", average * 100.0),
        );
        stat_chip(
            ui,
            tr!("Tree height", "Altura del árbol"),
            format!("{:.3}", result.tree.height()),
        );
    });

    ui.add_space(spacing::SP_SM);

    let mut export_request = None;
    ui.horizontal_wrapped(|ui| {
        let close = egui::Button::new(tr!("Close", "Cerrar")).frame_when_inactive(false);
        if ui.add(close).clicked() {
            on_close();
        }
        ui.add_space(spacing::SP_SM);

        for (format, label) in [
            (MsaExport::Fasta, tr!("Export FASTA…", "Exportar FASTA…")),
            (
                MsaExport::Clustal,
                tr!("Export Clustal…", "Exportar Clustal…"),
            ),
            (MsaExport::Phylip, tr!("Export PHYLIP…", "Exportar PHYLIP…")),
            (
                MsaExport::Newick,
                tr!(
                    "Export guide tree (Newick)…",
                    "Exportar árbol guía (Newick)…"
                ),
            ),
        ] {
            if ui.add(egui::Button::new(label)).clicked() {
                export_request = Some(format);
            }
            ui.add_space(spacing::SP_XS);
        }
    });

    if let Some(error) = error.as_ref() {
        ui.add_space(spacing::SP_XS);
        ui.colored_label(p.danger, error);
    } else if let Some(status) = status.as_ref() {
        ui.add_space(spacing::SP_XS);
        ui.label(RichText::new(status).color(p.fg_muted).size(11.5));
    }

    ui.add_space(spacing::SP_XS);
    show_guide_tree(ui, result);
    show_identity_matrix(ui, result);
    ui.add_space(spacing::SP_XS);

    show_alignment_viewer(ui, result);

    if let Some(format) = export_request {
        export_alignment(status, error, result, format);
    }
}

fn stat_chip(ui: &mut Ui, label: &str, value: String) {
    let p = palette(ui);

    egui::Frame::new()
        .fill(p.bg)
        .stroke(Stroke::new(1.0, p.border))
        .corner_radius(4)
        .inner_margin(egui::Margin::symmetric(
            spacing::SP_SM as i8,
            spacing::SP_XS as i8,
        ))
        .show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.label(RichText::new(label).size(10.0).color(p.fg_muted));
                ui.add_space(4.0);
                ui.label(RichText::new(value).strong().monospace().size(11.0));
            });
        });
}

fn show_guide_tree(ui: &mut Ui, result: &MsaResult) {
    collapsing_header(
        ui,
        tr!("Guide tree (UPGMA)", "Árbol guía (UPGMA)"),
        "msa_guide_tree_open",
        false,
        |ui| {
            egui::ScrollArea::vertical()
                .id_salt("msa_guide_tree")
                .max_height(110.0)
                .auto_shrink([false, true])
                .show(ui, |ui| {
                    let tree_text = tree_text(&result.tree, &result.rows);
                    ui.label(RichText::new(tree_text).monospace().size(11.0));
                });

            let names: Vec<String> = result.rows.iter().map(|row| row.name.clone()).collect();
            let newick = result.tree.to_newick(&names);
            ui.add_space(spacing::SP_XS);
            ui.collapsing("Newick", |ui| {
                ui.label(RichText::new(newick).monospace().size(10.5));
            });
        },
    );
}

fn show_identity_matrix(ui: &mut Ui, result: &MsaResult) {
    collapsing_header(
        ui,
        tr!("Identity matrix (%)", "Matriz de identidad (%)"),
        "msa_identity_open",
        false,
        |ui| {
            let matrix = identity_matrix(&result.rows);
            egui::ScrollArea::both()
                .id_salt("msa_identity_matrix")
                .max_height(220.0)
                .auto_shrink([false, true])
                .show(ui, |ui| {
                    egui::Grid::new("msa_identity_grid")
                        .striped(true)
                        .spacing([spacing::SP_MD, spacing::SP_XS])
                        .show(ui, |ui| {
                            let mono = |text: String| RichText::new(text).monospace().size(11.0);
                            ui.label("");
                            for i in 1..=matrix.len() {
                                ui.label(mono(i.to_string()));
                            }
                            ui.end_row();
                            for (i, (row, values)) in result.rows.iter().zip(&matrix).enumerate() {
                                let font = FontId::monospace(11.0);
                                let name =
                                    truncate_with_ellipsis(ui.painter(), &row.name, &font, 160.0);
                                ui.label(mono(format!("{} {name}", i + 1)));
                                for value in values {
                                    ui.label(mono(
                                        value.map_or("—".to_owned(), |v| format!("{v:.1}")),
                                    ));
                                }
                                ui.end_row();
                            }
                        });
                });
            ui.add_space(spacing::SP_XS);
            ui.label(
                RichText::new(tr!(
                    "Pairwise deletion: columns with a gap in either sequence are skipped. p-distance = 1 − identity.",
                    "Eliminación por pares: se omiten las columnas con hueco en cualquiera de las dos. Distancia p = 1 − identidad."
                ))
                .weak(),
            );
        },
    );
}

fn average_conservation(result: &MsaResult) -> f32 {
    if result.conservation.is_empty() {
        0.0
    } else {
        result.conservation.iter().sum::<f32>() / result.conservation.len() as f32
    }
}

struct ViewerMetrics {
    name_width: f32,
    end_gutter: f32,
    row_width: f32,
    char_width: f32,
    bases: usize,
}

impl ViewerMetrics {
    fn for_ui(ui: &Ui) -> Self {
        let p = palette(ui);
        let font = base_font();
        let char_width = ui
            .painter()
            .layout_no_wrap("M".to_owned(), font, p.fg)
            .size()
            .x
            .max(1.0);

        // Reserva el ancho del scrollbar vertical desde el primer frame para
        // que la regla, la conservación y las filas compartan la misma rejilla.
        let available = (ui.available_width() - VIEWER_SCROLLBAR_ALLOWANCE).max(80.0);
        let name_target = (available * 0.22).clamp(VIEWER_NAME_MIN_WIDTH, VIEWER_NAME_MAX_WIDTH);
        let name_width =
            name_target.min((available - VIEWER_END_GUTTER - VIEWER_MIN_GRID_WIDTH).max(72.0));

        let max_bases =
            ((available - name_width - VIEWER_END_GUTTER) / char_width).floor() as usize;
        let bases = page_bases(max_bases);
        let grid_width = bases as f32 * char_width;

        Self {
            name_width,
            end_gutter: VIEWER_END_GUTTER,
            row_width: name_width + grid_width + VIEWER_END_GUTTER,
            char_width,
            bases,
        }
    }

    fn grid_x(&self, rect: Rect) -> f32 {
        rect.left() + self.name_width
    }
}

fn base_font() -> FontId {
    FontId::monospace(VIEWER_BASE_FONT_SIZE)
}

fn page_bases(max_bases: usize) -> usize {
    if max_bases < 20 {
        max_bases.max(1)
    } else {
        ((max_bases / 10) * 10).clamp(20, VIEWER_MAX_BASES_PER_PAGE)
    }
}

fn block_count(total: usize, bases: usize) -> usize {
    if total == 0 || bases == 0 {
        0
    } else {
        total.div_ceil(bases)
    }
}

fn block_height(rows: usize) -> f32 {
    VIEWER_RULER_HEIGHT
        + VIEWER_CONSERVATION_HEIGHT
        + VIEWER_ROW_HEIGHT
        + rows as f32 * VIEWER_ROW_HEIGHT
        + VIEWER_BLOCK_GAP
}

fn residue_position(sequence: &str, aligned_end: usize) -> usize {
    sequence.as_bytes()[..aligned_end.min(sequence.len())]
        .iter()
        .filter(|&&base| base != b'-' && base != b'.')
        .count()
}

fn show_alignment_viewer(ui: &mut Ui, result: &MsaResult) {
    let p = palette(ui);

    egui::Frame::new()
        .fill(p.surface)
        .stroke(Stroke::new(1.0, p.border))
        .corner_radius(6)
        .inner_margin(egui::Margin::same(spacing::SP_SM as i8))
        .show(ui, |ui| {
            let total = result.aligned_len();
            if total == 0 {
                ui.weak(tr!(
                    "The alignment has no columns.",
                    "El alineamiento no contiene columnas."
                ));
                return;
            }

            let metrics = ViewerMetrics::for_ui(ui);
            let blocks = block_count(total, metrics.bases);
            show_viewer_toolbar(ui, total, blocks, metrics.bases);
            ui.add_space(spacing::SP_XS);

            let p = palette(ui);
            let block_height = block_height(result.rows.len());
            let available_height = ui.available_height().max(block_height);

            egui::ScrollArea::vertical()
                .id_salt("msa_alignment_blocks")
                .max_height(available_height)
                .auto_shrink([false, false])
                .scroll_bar_visibility(egui::scroll_area::ScrollBarVisibility::AlwaysVisible)
                .show_rows(ui, block_height, blocks, |ui, visible| {
                    ui.spacing_mut().item_spacing.y = 0.0;
                    for block in visible {
                        let start = block * metrics.bases;
                        let end = (start + metrics.bases).min(total);
                        draw_alignment_block(ui, &metrics, result, start, end, &p);
                    }
                });
        });
}

fn show_viewer_toolbar(ui: &mut Ui, total: usize, blocks: usize, bases: usize) {
    let p = palette(ui);
    let colors = ViewerColors::for_ui(ui);

    ui.horizontal_wrapped(|ui| {
        let summary = if blocks > 1 {
            trf!(
                "{blocks} blocks · {bases} columns per block",
                "{blocks} bloques · {bases} columnas por bloque"
            )
        } else {
            trn!(
                total,
                "{total} column",
                "{total} columns",
                "{total} columna",
                "{total} columnas"
            )
        };
        ui.label(
            RichText::new(summary)
                .monospace()
                .size(10.5)
                .color(p.fg_muted),
        );

        ui.add_space(spacing::SP_XS);
        ui.separator();
        ui.label(RichText::new("Bases").size(9.5).color(p.fg_subtle));
        for base in *b"ACGT" {
            ui.label(
                RichText::new((base as char).to_string())
                    .monospace()
                    .strong()
                    .size(10.5)
                    .color(colors.base(base)),
            );
        }
    });
}

fn draw_alignment_block(
    ui: &mut Ui,
    metrics: &ViewerMetrics,
    result: &MsaResult,
    start: usize,
    end: usize,
    p: &Palette,
) {
    let page_len = end - start;
    let colors = ViewerColors::for_ui(ui);

    draw_viewer_ruler(ui, metrics, start, page_len, p);
    draw_conservation_strip(ui, metrics, result, start, page_len, p);
    draw_consensus_row(ui, metrics, result, start, end, p);

    for (index, row) in result.rows.iter().enumerate() {
        draw_sequence_row(ui, metrics, row, index, result, start, end, &colors, p);
    }

    ui.add_space(VIEWER_BLOCK_GAP);
}

fn draw_viewer_ruler(
    ui: &mut Ui,
    metrics: &ViewerMetrics,
    start: usize,
    page_len: usize,
    p: &Palette,
) {
    let (rect, response) = ui.allocate_exact_size(
        Vec2::new(metrics.row_width, VIEWER_RULER_HEIGHT),
        Sense::hover(),
    );
    response.widget_info(|| {
        egui::WidgetInfo::labeled(
            egui::Role::Canvas,
            true,
            trf!(
                "Alignment ruler, columns {} to {}",
                "Regla del alineamiento, columnas {} a {}",
                start + 1,
                start + page_len
            ),
        )
    });
    let painter = ui.painter();
    painter.rect_filled(rect, 0.0, p.bg);
    painter.line_segment(
        [
            egui::pos2(rect.left(), rect.top() + 0.5),
            egui::pos2(rect.right(), rect.top() + 0.5),
        ],
        Stroke::new(1.0, p.divider),
    );

    let name_font = FontId::proportional(10.5);
    painter.text(
        rect.left_top() + Vec2::new(8.0, rect.height() / 2.0),
        Align2::LEFT_CENTER,
        tr!("Sequence", "Secuencia"),
        name_font,
        p.fg_muted,
    );
    painter.text(
        rect.right_center() + Vec2::new(-6.0, 0.0),
        Align2::RIGHT_CENTER,
        "Pos.",
        FontId::proportional(10.5),
        p.fg_muted,
    );

    let separator_x = metrics.grid_x(rect) - 6.0;
    painter.line_segment(
        [
            egui::pos2(separator_x, rect.top()),
            egui::pos2(separator_x, rect.bottom()),
        ],
        Stroke::new(1.0, p.divider),
    );

    let number_font = FontId::monospace(9.5);
    for offset in (0..page_len).step_by(10) {
        let x = metrics.grid_x(rect) + offset as f32 * metrics.char_width;
        painter.text(
            egui::pos2(x + 1.0, rect.center().y),
            Align2::LEFT_CENTER,
            (start + offset + 1).to_string(),
            number_font.clone(),
            p.fg_subtle,
        );
        painter.line_segment(
            [
                egui::pos2(x, rect.bottom() - 3.0),
                egui::pos2(x, rect.bottom()),
            ],
            Stroke::new(1.0, p.divider),
        );
    }

    painter.line_segment(
        [
            egui::pos2(rect.left(), rect.bottom() - 0.5),
            egui::pos2(rect.right(), rect.bottom() - 0.5),
        ],
        Stroke::new(1.0, p.border),
    );
}

fn draw_conservation_strip(
    ui: &mut Ui,
    metrics: &ViewerMetrics,
    result: &MsaResult,
    start: usize,
    page_len: usize,
    p: &Palette,
) {
    let (rect, response) = ui.allocate_exact_size(
        Vec2::new(metrics.row_width, VIEWER_CONSERVATION_HEIGHT),
        Sense::hover(),
    );
    response.widget_info(|| {
        let n = result.conservation.len().max(1) as f32;
        let mean = result.conservation.iter().sum::<f32>() / n * 100.0;
        egui::WidgetInfo::labeled(
            egui::Role::Canvas,
            true,
            trf!(
                "Conservation, columns {} to {}, mean {:.0}%",
                "Conservación, columnas {} a {}, media {:.0} %",
                start + 1,
                start + page_len,
                mean
            ),
        )
    });
    let painter = ui.painter();
    painter.rect_filled(rect, 0.0, p.surface);

    let label_font = FontId::proportional(9.5);
    painter.text(
        rect.left_top() + Vec2::new(8.0, rect.height() / 2.0),
        Align2::LEFT_CENTER,
        tr!("Conservation", "Conservación"),
        label_font,
        p.fg_muted,
    );

    let separator_x = metrics.grid_x(rect) - 6.0;
    painter.line_segment(
        [
            egui::pos2(separator_x, rect.top()),
            egui::pos2(separator_x, rect.bottom()),
        ],
        Stroke::new(1.0, p.divider),
    );

    let base_y = rect.bottom() - 2.0;
    painter.line_segment(
        [
            egui::pos2(metrics.grid_x(rect), base_y),
            egui::pos2(rect.right() - metrics.end_gutter, base_y),
        ],
        Stroke::new(1.0, p.divider),
    );

    for offset in 0..page_len {
        let value = result
            .conservation
            .get(start + offset)
            .copied()
            .unwrap_or(1.0)
            .clamp(0.0, 1.0);
        let (height, color) = if value >= 0.999 {
            (2.0, p.success)
        } else if value >= 0.8 {
            (5.0, p.success)
        } else if value >= 0.5 {
            (7.0, p.warning)
        } else {
            (10.0, p.danger)
        };

        let x = metrics.grid_x(rect) + offset as f32 * metrics.char_width;
        painter.rect_filled(
            Rect::from_min_max(
                egui::pos2(x + 0.4, base_y - height),
                egui::pos2(x + metrics.char_width - 0.4, base_y),
            ),
            0.0,
            color,
        );
    }

    painter.line_segment(
        [
            egui::pos2(rect.left(), rect.bottom() - 0.5),
            egui::pos2(rect.right(), rect.bottom() - 0.5),
        ],
        Stroke::new(1.0, p.divider),
    );
}

fn draw_consensus_row(
    ui: &mut Ui,
    metrics: &ViewerMetrics,
    result: &MsaResult,
    start: usize,
    end: usize,
    p: &Palette,
) {
    let (rect, response) = ui.allocate_exact_size(
        Vec2::new(metrics.row_width, VIEWER_ROW_HEIGHT),
        Sense::hover(),
    );
    response.widget_info(|| {
        egui::WidgetInfo::labeled(
            egui::Role::Canvas,
            true,
            trf!(
                "Consensus, columns {} to {}, {} sequences",
                "Consenso, columnas {} a {}, {} secuencias",
                start + 1,
                end,
                result.rows.len()
            ),
        )
    });
    let painter = ui.painter();
    painter.rect_filled(rect, 0.0, p.bg);

    let separator_x = metrics.grid_x(rect) - 6.0;
    painter.line_segment(
        [
            egui::pos2(separator_x, rect.top()),
            egui::pos2(separator_x, rect.bottom()),
        ],
        Stroke::new(1.0, p.divider),
    );

    painter.text(
        rect.left_center() + Vec2::new(8.0, 0.0),
        Align2::LEFT_CENTER,
        tr!("Consensus", "Consenso"),
        FontId::new(11.0, crate::ui::fonts::bold()),
        p.fg,
    );

    let consensus = result.consensus.as_bytes();
    let segment = consensus
        .get(start..end.min(consensus.len()))
        .unwrap_or_default();
    let font = base_font();
    let job = consensus_job(segment, &font, p.fg, p.fg_subtle);
    let galley = painter.layout_job(job);
    painter.galley(
        egui::pos2(
            metrics.grid_x(rect),
            rect.center().y - galley.size().y / 2.0,
        ),
        galley,
        p.fg,
    );

    painter.line_segment(
        [
            egui::pos2(rect.left(), rect.top() + 0.5),
            egui::pos2(rect.right(), rect.top() + 0.5),
        ],
        Stroke::new(1.0, p.divider),
    );
    painter.line_segment(
        [
            egui::pos2(rect.left(), rect.bottom() - 0.5),
            egui::pos2(rect.right(), rect.bottom() - 0.5),
        ],
        Stroke::new(1.0, p.border),
    );

    response.on_hover_text(tr!(
        "Majority consensus: the most frequent base in each column of the block.",
        "Consenso mayoritario: la base más frecuente en cada columna del bloque."
    ));
}

#[allow(clippy::too_many_arguments)]
fn draw_sequence_row(
    ui: &mut Ui,
    metrics: &ViewerMetrics,
    row: &crate::analysis::msa::MsaRow,
    index: usize,
    result: &MsaResult,
    start: usize,
    end: usize,
    colors: &ViewerColors,
    p: &Palette,
) {
    let (rect, response) = ui.allocate_exact_size(
        Vec2::new(metrics.row_width, VIEWER_ROW_HEIGHT),
        Sense::hover(),
    );
    response.widget_info(|| {
        let gaps = row.sequence.bytes().filter(|&b| b == b'-').count();
        let name = if row.name.trim().is_empty() {
            tr!("Unnamed sequence", "Secuencia sin nombre")
        } else {
            row.name.as_str()
        };
        egui::WidgetInfo::labeled(
            egui::Role::Canvas,
            true,
            trf!(
                "Aligned sequence {}, {} columns, {} gaps",
                "Secuencia alineada {}, {} columnas, {} huecos",
                name,
                row.sequence.len(),
                gaps
            ),
        )
    });
    let painter = ui.painter();

    if index % 2 == 1 {
        painter.rect_filled(rect, 0.0, p.bg);
    }
    if response.hovered() {
        painter.rect_filled(
            rect,
            0.0,
            Color32::from_rgba_unmultiplied(
                p.surface_hover.r(),
                p.surface_hover.g(),
                p.surface_hover.b(),
                28,
            ),
        );
    }

    let separator_x = metrics.grid_x(rect) - 6.0;
    painter.line_segment(
        [
            egui::pos2(separator_x, rect.top()),
            egui::pos2(separator_x, rect.bottom()),
        ],
        Stroke::new(1.0, p.divider),
    );

    let name_font = FontId::proportional(11.0);
    let display_name = if row.name.trim().is_empty() {
        tr!("Unnamed sequence", "Secuencia sin nombre").to_owned()
    } else {
        row.name.clone()
    };
    let truncated = truncate_with_ellipsis(
        painter,
        &display_name,
        &name_font,
        (metrics.name_width - 22.0).max(0.0),
    );
    painter.text(
        rect.left_center() + Vec2::new(8.0, 0.0),
        Align2::LEFT_CENTER,
        truncated,
        name_font,
        p.link,
    );

    let sequence = row.sequence.as_bytes();
    let segment = sequence
        .get(start..end.min(sequence.len()))
        .unwrap_or_default();

    // Resalta las celdas que se apartan del consenso, como en MEGA.
    let consensus = result.consensus.as_bytes();
    for (offset, &base) in segment.iter().enumerate() {
        let expected = consensus.get(start + offset).copied();
        if base == b'-'
            || base == b'.'
            || expected.is_none_or(|expected| expected.eq_ignore_ascii_case(&base))
        {
            continue;
        }

        let color = colors.base(base);
        let alpha = if ui.visuals().dark_mode { 46 } else { 34 };
        let x = metrics.grid_x(rect) + offset as f32 * metrics.char_width;
        painter.rect_filled(
            Rect::from_min_max(
                egui::pos2(x + 0.5, rect.top() + 3.0),
                egui::pos2(x + metrics.char_width - 0.5, rect.bottom() - 3.0),
            ),
            2.0,
            Color32::from_rgba_unmultiplied(color.r(), color.g(), color.b(), alpha),
        );
    }

    let font = base_font();
    let job = sequence_job(segment, &font, colors, p.fg);
    let galley = painter.layout_job(job);
    painter.galley(
        egui::pos2(
            metrics.grid_x(rect),
            rect.center().y - galley.size().y / 2.0,
        ),
        galley,
        p.fg,
    );

    painter.text(
        rect.right_center() + Vec2::new(-6.0, 0.0),
        Align2::RIGHT_CENTER,
        residue_position(&row.sequence, end).to_string(),
        FontId::monospace(9.5),
        p.fg_subtle,
    );

    response.on_hover_ui(|ui| {
        let residues = row
            .sequence
            .bytes()
            .filter(|base| *base != b'-' && *base != b'.')
            .count();
        // Same width rule as `on_hover_text`.
        ui.set_max_width(ui.spacing().tooltip_width);
        ui.label(trf!(
            "{}\n{} aligned columns · {} residues",
            "{}\n{} columnas alineadas · {} residuos",
            display_name,
            row.sequence.len(),
            residues
        ));
    });
}

fn truncate_with_ellipsis(
    painter: &egui::Painter,
    text: &str,
    font: &FontId,
    max_width: f32,
) -> String {
    if max_width <= 0.0 {
        return String::new();
    }

    let measure = |candidate: &str| {
        painter
            .layout_no_wrap(candidate.to_owned(), font.clone(), Color32::PLACEHOLDER)
            .size()
            .x
    };

    if measure(text) <= max_width {
        return text.to_owned();
    }

    // Conserva el principio y el final: los nombres de variantes suelen
    // compartir un prefijo largo y diferenciarse solo en el sufijo.
    let chars: Vec<char> = text.chars().collect();
    let count = chars.len();
    let mut low = 0;
    let mut high = count;
    while low < high {
        let middle = (low + high).div_ceil(2);
        let prefix_len = (middle / 2).max(1).min(middle);
        let suffix_len = middle - prefix_len;
        let mut candidate = String::new();
        candidate.extend(&chars[..prefix_len]);
        candidate.push('…');
        candidate.extend(&chars[count - suffix_len..]);
        if measure(&candidate) <= max_width {
            low = middle;
        } else {
            high = middle - 1;
        }
    }

    if low == 0 {
        return "…".to_owned();
    }

    let prefix_len = (low / 2).max(1).min(low);
    let suffix_len = low - prefix_len;
    let mut result = String::new();
    result.extend(&chars[..prefix_len]);
    result.push('…');
    result.extend(&chars[count - suffix_len..]);
    result
}

#[derive(Clone, Copy)]
struct ViewerColors {
    a: Color32,
    c: Color32,
    g: Color32,
    t: Color32,
    n: Color32,
    gap: Color32,
    other: Color32,
}

impl ViewerColors {
    fn for_ui(ui: &Ui) -> Self {
        let p = palette(ui);

        if ui.visuals().dark_mode {
            Self {
                a: Color32::from_rgb(0x81, 0xC7, 0x84),
                c: Color32::from_rgb(0x64, 0xB5, 0xF6),
                g: Color32::from_rgb(0xD7, 0xB0, 0x5B),
                t: Color32::from_rgb(0xE5, 0x73, 0x73),
                n: Color32::from_rgb(0xA6, 0xA6, 0xA6),
                gap: Color32::from_rgb(0x77, 0x77, 0x77),
                other: p.fg,
            }
        } else {
            Self {
                a: Color32::from_rgb(0x2E, 0x7D, 0x32),
                c: Color32::from_rgb(0x15, 0x65, 0xC0),
                g: Color32::from_rgb(0x8A, 0x61, 0x10),
                t: Color32::from_rgb(0xB2, 0x3A, 0x3A),
                n: Color32::from_rgb(0x66, 0x66, 0x66),
                gap: Color32::from_rgb(0x8A, 0x8A, 0x8A),
                other: p.fg,
            }
        }
    }

    fn base(&self, base: u8) -> Color32 {
        match base.to_ascii_uppercase() {
            b'A' => self.a,
            b'C' => self.c,
            b'G' => self.g,
            b'T' | b'U' => self.t,
            b'N' => self.n,
            b'-' | b'.' => self.gap,
            _ => self.other,
        }
    }
}

/// Construye una línea monoespaciada agrupando tramos del mismo color.
fn sequence_job(
    sequence: &[u8],
    font: &FontId,
    colors: &ViewerColors,
    fallback: Color32,
) -> LayoutJob {
    let mut job = LayoutJob::default();
    job.wrap.max_width = f32::INFINITY;
    job.wrap.max_rows = 1;

    let mut run = String::new();
    let mut run_color = None;

    for &base in sequence {
        let color = colors.base(base);
        if run_color != Some(color) {
            flush_run(&mut job, &mut run, run_color, font);
            run_color = Some(color);
        }
        run.push(base as char);
    }

    flush_run(&mut job, &mut run, run_color, font);
    if job.sections.is_empty() {
        job.append(
            "",
            0.0,
            TextFormat {
                font_id: font.clone(),
                color: fallback,
                ..Default::default()
            },
        );
    }
    job
}

fn consensus_job(
    sequence: &[u8],
    font: &FontId,
    base_color: Color32,
    gap_color: Color32,
) -> LayoutJob {
    let mut job = LayoutJob::default();
    job.wrap.max_width = f32::INFINITY;
    job.wrap.max_rows = 1;

    let mut run = String::new();
    let mut run_color = None;

    for &base in sequence {
        let color = if base == b'-' || base == b'.' {
            gap_color
        } else {
            base_color
        };
        if run_color != Some(color) {
            flush_run(&mut job, &mut run, run_color, font);
            run_color = Some(color);
        }
        run.push(base as char);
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

fn tree_text(tree: &MsaTree, rows: &[crate::analysis::msa::MsaRow]) -> String {
    fn append_branch(
        tree: &MsaTree,
        rows: &[crate::analysis::msa::MsaRow],
        prefix: &str,
        is_last: bool,
        output: &mut String,
    ) {
        let connector = if is_last { "└─ " } else { "├─ " };
        match tree {
            MsaTree::Leaf(index) => {
                let name = rows
                    .get(*index)
                    .map(|row| row.name.as_str())
                    .unwrap_or("sequence");
                let _ = writeln!(output, "{prefix}{connector}{name}");
            }
            MsaTree::Internal {
                left,
                right,
                height,
            } => {
                let marker = if is_last { "└┬" } else { "├┬" };
                let _ = writeln!(output, "{prefix}{marker} {height:.3}");
                let child_prefix = format!("{prefix}{}", if is_last { "   " } else { "│  " });
                append_branch(left, rows, &child_prefix, false, output);
                append_branch(right, rows, &child_prefix, true, output);
            }
        }
    }

    let mut output = String::new();
    match tree {
        MsaTree::Leaf(index) => {
            let name = rows
                .get(*index)
                .map(|row| row.name.as_str())
                .unwrap_or("sequence");
            let _ = writeln!(output, "{name}");
        }
        MsaTree::Internal { left, right, .. } => {
            append_branch(left, rows, "", false, &mut output);
            append_branch(right, rows, "", true, &mut output);
        }
    }
    output
}

#[derive(Clone, Copy)]
enum MsaExport {
    Fasta,
    Clustal,
    Phylip,
    Newick,
}

fn export_data(
    result: &MsaResult,
    format: MsaExport,
) -> (&'static str, &'static str, &'static [&'static str], String) {
    match format {
        MsaExport::Fasta => {
            let mut contents = String::new();
            for row in &result.rows {
                let _ = writeln!(contents, ">{}\n{}", row.name, row.sequence);
            }
            ("fasta", "FASTA", &["fasta", "fa", "fas"], contents)
        }
        MsaExport::Clustal => {
            let width = result
                .rows
                .iter()
                .map(|row| row.name.chars().count())
                .max()
                .unwrap_or(10)
                .clamp(10, 30);
            let mut contents = String::from("CLUSTAL W (1.83) multiple sequence alignment\n\n");
            for start in (0..result.aligned_len()).step_by(60) {
                let end = (start + 60).min(result.aligned_len());
                for row in &result.rows {
                    let _ = writeln!(
                        contents,
                        "{} {}",
                        pad_name(&row.name, width),
                        &row.sequence[start..end]
                    );
                }
                let _ = writeln!(
                    contents,
                    "{} {}\n",
                    " ".repeat(width),
                    clustal_consensus(&result.conservation[start..end])
                );
            }
            ("aln", "Clustal", &["aln", "clustal"], contents)
        }
        MsaExport::Phylip => {
            let mut contents = format!("{} {}\n", result.rows.len(), result.aligned_len());
            let mut used = HashSet::new();
            for row in &result.rows {
                let full = if row.name.is_empty() {
                    "sequence"
                } else {
                    &row.name
                };
                let mut name: String = full.chars().take(10).collect();
                let mut k = 1;
                while !used.insert(name.clone()) {
                    k += 1;
                    let suffix = k.to_string();
                    name = full.chars().take(10 - suffix.len()).collect::<String>() + &suffix;
                }
                let _ = writeln!(contents, "{name:<10} {}", row.sequence);
            }
            ("phy", "PHYLIP", &["phy", "phylip"], contents)
        }
        MsaExport::Newick => {
            let names: Vec<String> = result.rows.iter().map(|row| row.name.clone()).collect();
            (
                "nwk",
                "Newick",
                &["nwk", "newick", "tree"],
                format!(
                    "[Guide tree (UPGMA) built from pairwise distances; not a phylogeny.]\n{}",
                    result.tree.to_newick(&names)
                ),
            )
        }
    }
}

fn pad_name(name: &str, width: usize) -> String {
    let count = name.chars().count();
    if count > width {
        let truncated: String = name.chars().take(width.saturating_sub(1)).collect();
        format!("{truncated}…")
    } else {
        format!("{name:<width$}")
    }
}

fn clustal_consensus(conservation: &[f32]) -> String {
    conservation
        .iter()
        .map(|value| {
            if *value >= 0.999 {
                '*'
            } else if *value >= 0.7 {
                ':'
            } else if *value >= 0.5 {
                '.'
            } else {
                ' '
            }
        })
        .collect()
}

fn export_alignment(
    status: &mut Option<String>,
    error: &mut Option<String>,
    result: &MsaResult,
    format: MsaExport,
) {
    let (extension, filter_name, filters, contents) = export_data(result, format);

    // El Newick es el árbol guía, no una filogenia: el nombre del archivo lo dice.
    let (title, stem) = match format {
        MsaExport::Newick => (
            tr!("Export UPGMA guide tree", "Exportar árbol guía UPGMA"),
            "guide_tree_upgma",
        ),
        _ => (
            tr!(
                "Export multiple alignment",
                "Exportar alineamiento múltiple"
            ),
            result.rows.first().map_or("", |row| row.name.as_str()),
        ),
    };

    crate::ui::alignment_results_page::export_text(
        title,
        stem,
        "msa",
        extension,
        filter_name,
        filters,
        &contents,
        status,
        error,
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::alignment::AlignmentConfig;
    use crate::analysis::msa::{MsaInput, progressive};
    use crate::model::SeqKind;

    fn sample() -> MsaResult {
        let inputs = [
            MsaInput {
                name: "alpha".to_owned(),
                sequence: "ACGT".to_owned(),
                kind: SeqKind::Dna,
            },
            MsaInput {
                name: "beta".to_owned(),
                sequence: "ACGT".to_owned(),
                kind: SeqKind::Dna,
            },
            MsaInput {
                name: "gamma".to_owned(),
                sequence: "ACGT".to_owned(),
                kind: SeqKind::Dna,
            },
        ];
        progressive(&inputs, AlignmentConfig::dna_global()).expect("sample MSA")
    }

    #[test]
    fn fasta_export_contains_every_row() {
        let contents = export_data(&sample(), MsaExport::Fasta).3;
        assert!(contents.contains(">alpha\nACGT"));
        assert!(contents.contains(">gamma\nACGT"));
    }

    #[test]
    fn phylip_export_has_header_and_rows() {
        let contents = export_data(&sample(), MsaExport::Phylip).3;
        let mut lines = contents.lines();
        assert_eq!(lines.next(), Some("3 4"));
        let first_row = lines.next().expect("first PHYLIP row");
        assert!(first_row.ends_with("ACGT"));
        assert!(first_row.len() >= 11);
    }

    #[test]
    fn phylip_export_keeps_truncated_names_unique() {
        let inputs = ["A", "B", "C"].map(|suffix| MsaInput {
            name: format!("sample_long_{suffix}"),
            sequence: "ACGT".to_owned(),
            kind: SeqKind::Dna,
        });
        let result = progressive(&inputs, AlignmentConfig::dna_global()).expect("MSA");
        let contents = export_data(&result, MsaExport::Phylip).3;
        let mut names: Vec<&str> = contents.lines().skip(1).map(|line| &line[..11]).collect();
        names.sort_unstable();
        assert_eq!(names, ["sample_lo2 ", "sample_lo3 ", "sample_lon "]);
    }

    #[test]
    fn clustal_export_contains_consensus() {
        let contents = export_data(&sample(), MsaExport::Clustal).3;
        assert!(contents.starts_with("CLUSTAL W"));
        assert!(contents.contains("ACGT"));
        assert!(contents.contains("****"));
    }

    #[test]
    fn tree_text_lists_every_sequence() {
        let result = sample();
        let text = tree_text(&result.tree, &result.rows);
        for row in &result.rows {
            assert!(text.contains(&row.name), "missing {} in {text}", row.name);
        }
    }

    #[test]
    fn newick_export_ends_with_semicolon() {
        let contents = export_data(&sample(), MsaExport::Newick).3;
        assert!(contents.ends_with(';'));
    }

    #[test]
    fn newick_export_states_it_is_a_guide_tree() {
        let contents = export_data(&sample(), MsaExport::Newick).3;
        assert!(contents.starts_with("[Guide tree (UPGMA)"));
        assert!(contents.contains("not a phylogeny"));
        assert!(contents.ends_with(';'));
    }

    #[test]
    fn page_bases_snaps_to_tens_and_respects_the_cap() {
        assert_eq!(page_bases(7), 7);
        assert_eq!(page_bases(25), 20);
        assert_eq!(page_bases(97), 90);
        assert_eq!(page_bases(500), VIEWER_MAX_BASES_PER_PAGE);
    }

    #[test]
    fn block_count_covers_the_final_partial_block() {
        assert_eq!(block_count(0, 90), 0);
        assert_eq!(block_count(90, 90), 1);
        assert_eq!(block_count(91, 90), 2);
        assert_eq!(block_count(306, 90), 4);
    }

    #[test]
    fn residue_positions_ignore_alignment_gaps() {
        let sequence = "A-CG--T";
        assert_eq!(residue_position(sequence, 0), 0);
        assert_eq!(residue_position(sequence, 4), 3);
        assert_eq!(residue_position(sequence, 8), 4);
    }

    #[test]
    fn the_msa_rows_announce_themselves() {
        use egui_kittest::kittest::Queryable;
        crate::i18n::set_lang(crate::i18n::Lang::En);
        let result = sample();
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(900.0, 400.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui(move |ui| {
                let metrics = ViewerMetrics::for_ui(ui);
                let p = palette(ui);
                draw_alignment_block(ui, &metrics, &result, 0, 4, &p);
            });
        harness.run();
        harness.get_by_label_contains("Consensus, columns 1 to 4, 3 sequences");
        harness.get_by_label_contains("Aligned sequence alpha, 4 columns, 0 gaps");
        harness.get_by_label_contains("Conservation, columns 1 to 4, mean 100%");
        harness.get_by_label_contains("Alignment ruler, columns 1 to 4");
    }
}
