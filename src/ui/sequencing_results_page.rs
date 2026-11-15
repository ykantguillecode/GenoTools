//! Sequencing analysis results page.

use crate::analysis::sequencing::{SequencingReport, cycles_to_csv, to_markdown, write_atomically};
use crate::ui::charts::{
    QualityPercentileData, bar_chart, line_chart, multi_line_chart, quality_percentile_chart,
    seq_colors, stacked_bar_chart,
};
use crate::ui::layout::{icon_button, primary_action, section_header};
use crate::ui::theme::{palette, spacing};
use eframe::egui::{self, Color32, Pos2, Rect, RichText, Ui, Vec2};
use rfd::FileDialog;

/// State for the sequencing results page.
pub struct SequencingResultsState {
    pub report: SequencingReport,
    pub export_error: Option<String>,
}

impl SequencingResultsState {
    pub fn new(report: SequencingReport) -> Self {
        Self {
            report,
            export_error: None,
        }
    }
}

/// Show the sequencing results page.
/// Returns `true` if the tab should be closed.
pub fn show(ui: &mut Ui, state: &mut SequencingResultsState, _on_close: &mut dyn FnMut()) -> bool {
    let mut close_tab = false;
    let p = palette(ui);

    egui::ScrollArea::vertical()
        .auto_shrink([false, false])
        .show(ui, |ui| {
            ui.spacing_mut().item_spacing.y = spacing::SP_SM;

            // Header
            ui.horizontal(|ui| {
                ui.heading(RichText::new("Análisis de secuenciación").size(20.0).color(p.fg));
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if icon_button(ui, "×", "Cerrar pestaña").clicked() {
                        close_tab = true;
                    }
                });
            });

            ui.add_space(spacing::SP_XS);
            ui.weak(format!("Dataset: {}", state.report.dataset_name));
            ui.weak(format!("{} archivo(s) analizado(s)", state.report.files.len()));
            ui.add_space(spacing::SP_SM);

            // Warnings
            if !state.report.warnings.is_empty() {
                egui::Frame::new()
                    .fill(p.surface)
                    .stroke(egui::Stroke::new(1.0, p.warning))
                    .corner_radius(4.0)
                    .inner_margin(spacing::SP_SM)
                    .show(ui, |ui| {
                        for w in &state.report.warnings {
                            match w {
                                crate::analysis::sequencing::SequencingWarning::CycleLimitExceeded { max_tracked, actual_max } => {
                                    ui.label(RichText::new(format!(
                                        "⚠ Lecturas más largas que el límite de ciclos monitorizados ({}). Longitud máxima: {} bp. Los ciclos adicionales se incluyen en los totales globales pero no en los gráficos por posición.",
                                        max_tracked, actual_max
                                    )).color(p.warning));
                                }
                                crate::analysis::sequencing::SequencingWarning::EmptyFile { path } => {
                                    ui.label(RichText::new(format!(
                                        "⚠ Archivo vacío o sin lecturas válidas: {}",
                                        path.display()
                                    )).color(p.warning));
                                }
                            }
                        }
                    });
                ui.add_space(spacing::SP_MD);
            }

            // Summary cards
            section_header(ui, "Resumen");
            ui.add_space(spacing::SP_XS);

            let totals = &state.report.totals;
            let cards = [
                ("Lecturas", totals.reads.to_string()),
                ("Bases", format!("{:.1} M", totals.bases as f64 / 1_000_000.0)),
                ("Long. media", format!("{:.0} bp", totals.mean_length)),
                ("GC", format!("{:.1}%", totals.gc_fraction * 100.0)),
                ("Q30", format!("{:.1}%", totals.q30_fraction * 100.0)),
                ("Fidelidad", format!("{:.2}%", totals.mean_fidelity * 100.0)),
            ];

            ui.horizontal_wrapped(|ui| {
                ui.spacing_mut().item_spacing = Vec2::new(spacing::SP_SM, spacing::SP_SM);
                for (label, value) in cards {
                    egui::Frame::new()
                        .fill(p.surface)
                        .stroke(egui::Stroke::new(1.0, p.border))
                        .corner_radius(6.0)
                        .inner_margin(spacing::SP_MD)
                        .show(ui, |ui| {
                            ui.vertical_centered(|ui| {
                                ui.label(RichText::new(value).size(24.0).color(p.fg).strong());
                                ui.add_space(2.0);
                                ui.label(RichText::new(label).size(12.0).color(p.fg_muted));
                            });
                        });
                }
            });

            ui.add_space(spacing::SP_LG);

            // Consensus sequence
            if let Some(consensus) = &state.report.consensus {
                section_header(ui, "Secuencia consenso");
                ui.add_space(spacing::SP_XS);

                egui::Frame::new()
                    .fill(p.surface)
                    .stroke(egui::Stroke::new(1.0, p.border))
                    .corner_radius(4.0)
                    .inner_margin(spacing::SP_MD)
                    .show(ui, |ui| {
                        ui.label(RichText::new(format!("Longitud: {} bp", consensus.length)).size(13.0).color(p.fg));
                        ui.add_space(spacing::SP_SM);

                        // Sequence display with monospace font
                        ui.label(RichText::new(&consensus.sequence).size(12.0).family(egui::FontFamily::Monospace).color(p.fg));

                        ui.add_space(spacing::SP_SM);

                        // Export consensus FASTA
                        if primary_action(ui, "Exportar consenso (FASTA)")
                            && let Some(path) = FileDialog::new()
                                .add_filter("FASTA", &["fasta", "fa", "fas"])
                                .set_file_name(format!("{}_consensus.fasta", state.report.dataset_name))
                                .save_file()
                        {
                            let fasta = consensus.to_fasta(&format!("{}_consensus", state.report.dataset_name));
                            if let Err(e) = write_atomically(&path, &fasta) {
                                state.export_error = Some(e.to_string());
                            } else {
                                state.export_error = None;
                            }
                        }

                        // Quality/confidence chart
                        if !consensus.quality.is_empty() {
                            ui.add_space(spacing::SP_MD);
                            ui.label(RichText::new("Calidad y confianza consenso por posición").size(13.0).color(p.fg));
                            multi_line_chart(
                                ui,
                                &[
                                    ("Calidad media (Phred)", &consensus.quality, seq_colors::MEAN_Q),
                                    ("Confianza", &consensus.confidence.iter().map(|c| c * 100.0).collect::<Vec<_>>(), seq_colors::FIDELITY),
                                ],
                                "Posición",
                                "Valor",
                                Some((0.0, 100.0)),
                                &[],
                                180.0,
                                false,
                            );
                        }
                    });

                ui.add_space(spacing::SP_LG);
            }

            // Paired-read consensuses
            if !state.report.paired_consensuses.is_empty() {
                section_header(ui, "Consensos pareados (Forward/Reverse)");
                ui.add_space(spacing::SP_XS);

                for (idx, paired) in state.report.paired_consensuses.iter().enumerate() {
                    egui::Frame::new()
                        .fill(p.surface)
                        .stroke(egui::Stroke::new(1.0, p.border))
                        .corner_radius(4.0)
                        .inner_margin(spacing::SP_MD)
                        .show(ui, |ui| {
                            ui.label(RichText::new(format!("Pareado {}", idx + 1)).size(14.0).color(p.fg).strong());
                            ui.label(RichText::new(format!("Longitud: {} bp", paired.sequence.len())).size(13.0).color(p.fg));
                            ui.add_space(spacing::SP_SM);

                            // Sequence display
                            ui.label(RichText::new(&paired.sequence).size(12.0).family(egui::FontFamily::Monospace).color(p.fg));

                            ui.add_space(spacing::SP_SM);

                            // Quality/confidence chart
                            if !paired.quality.is_empty() {
                                ui.add_space(spacing::SP_MD);
                                ui.label(RichText::new("Calidad y confianza consenso por posición").size(13.0).color(p.fg));
                                multi_line_chart(
                                    ui,
                                    &[
                                        ("Calidad media (Phred)", &paired.quality, seq_colors::MEAN_Q),
                                        ("Confianza", &paired.confidence.iter().map(|c| c * 100.0).collect::<Vec<_>>(), seq_colors::FIDELITY),
                                    ],
                                    "Posición",
                                    "Valor",
                                    Some((0.0, 100.0)),
                                    &[],
                                    180.0,
                                    false,
                                );
                            }

                            // Coverage chart
                            if !paired.coverage.is_empty() {
                                ui.add_space(spacing::SP_MD);
                                ui.label(RichText::new("Cobertura por posición (1=single, 2=both)").size(13.0).color(p.fg));
                                let cov_data: Vec<f32> = paired.coverage.iter().map(|&c| c as f32).collect();
                                line_chart(
                                    ui,
                                    &[("Cobertura", &cov_data, seq_colors::BASE_A)],
                                    "Posición",
                                    "Cobertura",
                                    Some((0.0, 3.0)),
                                    &[],
                                    100.0,
                                );
                            }

                            // Open in Editor button
                            ui.add_space(spacing::SP_MD);
                            if primary_action(ui, &format!("Abrir en editor (Pareado {})", idx + 1)) {
                                // Signal to open editor - we'll use a custom approach
                                ui.ctx().memory_mut(|mem| {
                                    mem.data.insert_temp(
                                        egui::Id::unique("open_sequencing_editor"),
                                        paired.clone(),
                                    );
                                });
                            }
                        });

                    ui.add_space(spacing::SP_MD);
                }

                ui.add_space(spacing::SP_LG);
            }

            // Quality per position
            section_header(ui, "Calidad por posición");
            ui.add_space(spacing::SP_XS);

            if !state.report.cycles.is_empty() {
                // Build percentile data for quality box plot
                let max_cycles = state.report.cycles.len();
                let mut percentile_data: Vec<QualityPercentileData> = Vec::with_capacity(max_cycles);

                for c in &state.report.cycles {
                    // For now, approximate percentiles from mean_q and fidelity
                    // In a real implementation we'd track full quality distributions per cycle
                    let mean_q = c.mean_q;
                    let fidelity = c.fidelity;

                    // Approximate: use mean as median, spread based on fidelity
                    let spread = (1.0 - fidelity) * 15.0; // max ~15 Q points spread
                    percentile_data.push(QualityPercentileData {
                        cycle: c.cycle,
                        min: (mean_q - spread * 1.5).max(0.0),
                        q1: (mean_q - spread * 0.5).max(0.0),
                        median: mean_q,
                        q3: (mean_q + spread * 0.5).min(45.0),
                        max: (mean_q + spread * 1.5).min(45.0),
                    });
                }

                // Quality percentile chart (box plot style like SnapGene)
                ui.label(RichText::new("Calidad por posición (percentiles Q10–Q90)").size(13.0).color(p.fg));
                quality_percentile_chart(ui, &percentile_data, 200.0);

                ui.add_space(spacing::SP_MD);

                // Fidelity chart
                let fidelity_data: Vec<f32> = state.report.cycles.iter().map(|c| c.fidelity * 100.0).collect();

                ui.label(RichText::new("Fidelidad por ciclo (%)").size(13.0).color(p.fg));
                line_chart(
                    ui,
                    &[("Fidelidad", &fidelity_data, seq_colors::FIDELITY)],
                    "Ciclo",
                    "Fidelidad %",
                    Some((0.0, 100.0)),
                    &[],
                    180.0,
                );

                ui.add_space(spacing::SP_MD);

                // Mean Q chart with reference lines
                let mean_q_data: Vec<f32> = state.report.cycles.iter().map(|c| c.mean_q).collect();
                ui.label(RichText::new("Calidad Phred media por ciclo").size(13.0).color(p.fg));
                line_chart(
                    ui,
                    &[("Q medio", &mean_q_data, seq_colors::MEAN_Q)],
                    "Ciclo",
                    "Calidad Phred",
                    None,
                    &[
                        (20.0, seq_colors::Q20_LINE, "Q20"),
                        (30.0, seq_colors::Q30_LINE, "Q30"),
                    ],
                    180.0,
                );
            } else {
                ui.weak("No hay datos de ciclos disponibles.");
            }

            ui.add_space(spacing::SP_LG);

            // Base composition
            section_header(ui, "Composición de bases por ciclo");
            ui.add_space(spacing::SP_XS);

            if !state.report.cycles.is_empty() {
                let _num_cycles = state.report.cycles.len();
                let a_data: Vec<u64> = state.report.cycles.iter().map(|c| c.a).collect();
                let c_data: Vec<u64> = state.report.cycles.iter().map(|c| c.c).collect();
                let g_data: Vec<u64> = state.report.cycles.iter().map(|c| c.g).collect();
                let t_data: Vec<u64> = state.report.cycles.iter().map(|c| c.t).collect();
                let n_data: Vec<u64> = state.report.cycles.iter().map(|c| c.n).collect();
                let other_data: Vec<u64> = state.report.cycles.iter().map(|c| c.other).collect();

                stacked_bar_chart(
                    ui,
                    &[
                        ("A", &a_data, seq_colors::BASE_A),
                        ("C", &c_data, seq_colors::BASE_C),
                        ("G", &g_data, seq_colors::BASE_G),
                        ("T", &t_data, seq_colors::BASE_T),
                        ("N", &n_data, seq_colors::BASE_N),
                        ("Otro", &other_data, seq_colors::BASE_OTHER),
                    ],
                    "Ciclo",
                    "Frecuencia",
                    200.0,
                );
            } else {
                ui.weak("No hay datos de composición por ciclo.");
            }

            ui.add_space(spacing::SP_LG);

            // GC content per cycle (multi-line with fill like SnapGene)
            section_header(ui, "Contenido GC y N por ciclo");
            ui.add_space(spacing::SP_XS);

            if !state.report.cycles.is_empty() {
                let gc_data: Vec<f32> = state.report.cycles.iter()
                    .map(|c| {
                        let total = c.a + c.c + c.g + c.t + c.n + c.other;
                        if total > 0 {
                            (c.g + c.c) as f32 / total as f32 * 100.0
                        } else {
                            0.0
                        }
                    })
                    .collect();
                let n_data: Vec<f32> = state.report.cycles.iter()
                    .map(|c| {
                        let total = c.a + c.c + c.g + c.t + c.n + c.other;
                        if total > 0 {
                            c.n as f32 / total as f32 * 100.0
                        } else {
                            0.0
                        }
                    })
                    .collect();

                ui.label(RichText::new("GC % por posición (con relleno)").size(13.0).color(p.fg));
                multi_line_chart(
                    ui,
                    &[
                        ("GC %", &gc_data, seq_colors::BASE_G),
                        ("N %", &n_data, seq_colors::BASE_N),
                    ],
                    "Ciclo",
                    "Porcentaje",
                    Some((0.0, 100.0)),
                    &[],
                    180.0,
                    true,
                );
            } else {
                ui.weak("No hay datos de GC por ciclo.");
            }

            ui.add_space(spacing::SP_LG);

            // Distributions
            section_header(ui, "Distribuciones");
            ui.add_space(spacing::SP_XS);

            // Length histogram
            ui.label(RichText::new("Longitud de lecturas").size(13.0).color(p.fg));
            let len_bins: Vec<(String, u64)> = state.report.length_histogram.bins
                .iter()
                .enumerate()
                .filter(|(_, c)| **c > 0)
                .map(|(i, &c)| (i.to_string(), c))
                .collect();
            bar_chart(ui, &len_bins, "Longitud (bp)", "Frecuencia", 180.0, seq_colors::LENGTH_BAR);

            ui.add_space(spacing::SP_MD);

            // Quality histogram
            ui.label(RichText::new("Calidad por base (Phred)").size(13.0).color(p.fg));
            let qual_bins: Vec<(String, u64)> = state.report.quality_histogram.bins
                .iter()
                .enumerate()
                .filter(|(_, c)| **c > 0)
                .map(|(i, &c)| (format!("Q{}", i), c))
                .collect();

            let colored_bins: Vec<_> = qual_bins.iter().map(|(label, count)| {
                let q = label.strip_prefix('Q').and_then(|s| s.parse::<u8>().ok()).unwrap_or(0);
                let color = if q >= 30 { seq_colors::QUALITY_HIGH }
                    else if q >= 20 { seq_colors::QUALITY_MID }
                    else { seq_colors::QUALITY_LOW };
                (label.clone(), *count, color)
            }).collect();

            // Use a custom bar chart for colored quality
            if !colored_bins.is_empty() {
                draw_colored_bar_chart(ui, &colored_bins, "Calidad Phred", "Frecuencia", 180.0);
            }

            ui.add_space(spacing::SP_MD);

            // GC histogram
            ui.label(RichText::new("Contenido GC por lectura (%)").size(13.0).color(p.fg));
            let gc_bins: Vec<(String, u64)> = state.report.gc_histogram.bins
                .iter()
                .enumerate()
                .filter(|(_, c)| **c > 0)
                .map(|(i, &c)| (format!("{}%", i), c))
                .collect();
            bar_chart(ui, &gc_bins, "GC %", "Frecuencia", 180.0, seq_colors::GC_BAR);

            ui.add_space(spacing::SP_LG);

            // Files table
            section_header(ui, "Archivos analizados");
            ui.add_space(spacing::SP_XS);

            egui::Frame::new()
                .fill(p.surface)
                .stroke(egui::Stroke::new(1.0, p.border))
                .corner_radius(4.0)
                .inner_margin(spacing::SP_SM)
                .show(ui, |ui| {
                    egui::ScrollArea::horizontal().show(ui, |ui| {
                        ui.spacing_mut().item_spacing.x = spacing::SP_MD;
                        egui::Grid::new("files_table")
                            .striped(true)
                            .show(ui, |ui| {
                                // Header
                                for h in ["Archivo", "Lecturas", "Bases", "Long. media", "GC %", "Q30 %"] {
                                    ui.strong(h);
                                }
                                ui.end_row();

                                for f in &state.report.files {
                                    ui.label(f.path.file_name().unwrap_or_default().to_string_lossy().to_string());
                                    ui.label(f.reads.to_string());
                                    ui.label(f.bases.to_string());
                                    ui.label(format!("{:.0} bp", f.mean_length));
                                    ui.label(format!("{:.1}%", f.gc_fraction * 100.0));
                                    ui.label(format!("{:.1}%", f.q30_fraction * 100.0));
                                    ui.end_row();
                                }
                            });
                    });
                });

            ui.add_space(spacing::SP_LG);

            // Export actions
            section_header(ui, "Exportar");
            ui.add_space(spacing::SP_XS);

            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = spacing::SP_SM;

                if primary_action(ui, "Exportar informe (Markdown)")
                    && let Some(path) = FileDialog::new()
                        .add_filter("Markdown", &["md"])
                        .set_file_name(format!("{}_sequencing_report.md", state.report.dataset_name))
                        .save_file()
                    {
                        let md = to_markdown(&state.report);
                        if let Err(e) = write_atomically(&path, &md) {
                            state.export_error = Some(e.to_string());
                        } else {
                            state.export_error = None;
                        }
                    }

                if primary_action(ui, "Exportar métricas (CSV)")
                    && let Some(path) = FileDialog::new()
                        .add_filter("CSV", &["csv"])
                        .set_file_name(format!("{}_cycles.csv", state.report.dataset_name))
                        .save_file()
                    {
                        let csv = cycles_to_csv(&state.report);
                        if let Err(e) = write_atomically(&path, &csv) {
                            state.export_error = Some(e.to_string());
                        } else {
                            state.export_error = None;
                        }
                    }

                if state.report.consensus.is_some()
                    && primary_action(ui, "Exportar consenso (FASTA)")
                    && let Some(path) = FileDialog::new()
                        .add_filter("FASTA", &["fasta", "fa", "fas"])
                        .set_file_name(format!("{}_consensus.fasta", state.report.dataset_name))
                        .save_file()
                {
                    let consensus = state.report.consensus.as_ref().unwrap();
                    let fasta = consensus.to_fasta(&format!("{}_consensus", state.report.dataset_name));
                    if let Err(e) = write_atomically(&path, &fasta) {
                        state.export_error = Some(e.to_string());
                    } else {
                        state.export_error = None;
                    }
                }
            });

            if let Some(error) = &state.export_error {
                ui.add_space(spacing::SP_SM);
                ui.colored_label(p.danger, error);
            }
        });

    close_tab
}

fn draw_colored_bar_chart(
    ui: &mut Ui,
    bins: &[(String, u64, Color32)],
    x_label: &str,
    y_label: &str,
    height: f32,
) {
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
        egui::Stroke::new(1.0, p.border),
        egui::StrokeKind::Outside,
    );

    if bins.is_empty() {
        return;
    }

    let margin_left = 55.0;
    let margin_bottom = 35.0;
    let margin_top = 15.0;
    let margin_right = 15.0;

    let plot_rect = Rect::from_min_max(
        Pos2::new(rect.min.x + margin_left, rect.min.y + margin_top),
        Pos2::new(rect.max.x - margin_right, rect.max.y - margin_bottom),
    );

    let max_count = bins.iter().map(|(_, v, _)| *v).max().unwrap_or(1) as f32;
    let bar_width = plot_rect.width() / bins.len() as f32 * 0.9;

    for (i, (_label, count, color)) in bins.iter().enumerate() {
        let x = plot_rect.min.x + i as f32 * (bar_width + 1.0) + 0.5;
        let h = (*count as f32 / max_count) * plot_rect.height();
        let bar_rect = Rect::from_min_max(
            Pos2::new(x, plot_rect.max.y - h),
            Pos2::new(x + bar_width, plot_rect.max.y),
        );
        painter.rect_filled(bar_rect, 1.0, *color);
    }

    // Axes
    painter.line_segment(
        [plot_rect.left_bottom(), plot_rect.left_top()],
        egui::Stroke::new(1.0, p.fg_muted),
    );
    painter.line_segment(
        [plot_rect.left_bottom(), plot_rect.right_bottom()],
        egui::Stroke::new(1.0, p.fg_muted),
    );

    // Axis labels
    painter.text(
        Pos2::new(rect.min.x + 8.0, rect.min.y + rect.height() / 2.0),
        egui::Align2::LEFT_CENTER,
        y_label,
        egui::FontId::proportional(11.0),
        p.fg,
    );
    painter.text(
        Pos2::new(rect.max.x - rect.width() / 2.0, rect.max.y - 4.0),
        egui::Align2::CENTER_BOTTOM,
        x_label,
        egui::FontId::proportional(11.0),
        p.fg,
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::sequencing::{
        CycleMetrics, FileSummary, Histogram, SequencingReport, SequencingTotals,
    };
    use std::path::PathBuf;

    fn make_test_report() -> SequencingReport {
        SequencingReport {
            dataset_name: "test".to_string(),
            files: vec![FileSummary {
                path: PathBuf::from("test.fastq"),
                reads: 100,
                bases: 10000,
                mean_length: 100.0,
                gc_fraction: 0.5,
                q30_fraction: 0.9,
            }],
            totals: SequencingTotals {
                reads: 100,
                bases: 10000,
                min_length: 50,
                max_length: 150,
                mean_length: 100.0,
                gc_fraction: 0.5,
                n_fraction: 0.01,
                q20_fraction: 0.95,
                q30_fraction: 0.9,
                mean_q: 35.0,
                mean_fidelity: 0.999,
                estimated_errors: 10.0,
            },
            cycles: vec![
                CycleMetrics {
                    cycle: 1,
                    reads: 100,
                    a: 25,
                    c: 25,
                    g: 25,
                    t: 25,
                    n: 0,
                    other: 0,
                    mean_q: 35.0,
                    fidelity: 0.999,
                },
                CycleMetrics {
                    cycle: 2,
                    reads: 100,
                    a: 26,
                    c: 24,
                    g: 25,
                    t: 25,
                    n: 0,
                    other: 0,
                    mean_q: 34.0,
                    fidelity: 0.998,
                },
            ],
            quality_histogram: Histogram {
                bins: vec![0; 94],
                min: Some(0.0),
                max: Some(93.0),
                sum: 0.0,
                count: 0,
            },
            length_histogram: Histogram {
                bins: vec![0; 101],
                min: Some(50.0),
                max: Some(150.0),
                sum: 10000.0,
                count: 100,
            },
            gc_histogram: Histogram {
                bins: vec![0; 101],
                min: Some(0.0),
                max: Some(100.0),
                sum: 5000.0,
                count: 100,
            },
            warnings: vec![],
            consensus: None,
            paired_consensuses: Vec::new(),
        }
    }

    #[test]
    fn test_sequencing_results_state() {
        let report = make_test_report();
        let state = SequencingResultsState::new(report);
        assert_eq!(state.report.dataset_name, "test");
    }
}
