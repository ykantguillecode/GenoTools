//! Multiple sequence alignment results viewer tab.

use crate::analysis::msa::{MsaResult, MsaTree};
use crate::ui::theme::{palette, spacing};
use eframe::egui::{self, FontId, Pos2, Rect, RichText, Sense, Ui, Vec2};
use std::fmt::Write as _;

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

/// Muestra la pestaña de resultados del MSA.
pub fn show(ui: &mut Ui, state: &mut MsaResultsState, on_close: &mut dyn FnMut()) {
    let Some(result) = state.result.as_ref() else {
        let p = palette(ui);
        ui.add_space(spacing::SP_XL);
        ui.label(
            RichText::new("Sin datos de alineamiento múltiple")
                .size(18.0)
                .color(p.fg_muted),
        );
        return;
    };

    let mut export_request = None;

    let p = palette(ui);

    ui.horizontal(|ui| {
        ui.label(
            egui::RichText::new("Alineamiento múltiple de secuencias")
                .family(crate::ui::fonts::bold()),
        );
        ui.add_space(spacing::SP_SM);
        ui.separator();
        ui.group(|ui| {
            ui.horizontal(|ui| {
                ui.add_space(spacing::SP_SM);
                let average = if result.conservation.is_empty() {
                    0.0
                } else {
                    result.conservation.iter().sum::<f32>() / result.conservation.len() as f32
                };
                stat_item(ui, "Secuencias", result.rows.len().to_string());
                ui.add_space(spacing::SP_SM);
                stat_item(ui, "Columnas", result.aligned_len().to_string());
                ui.add_space(spacing::SP_SM);
                stat_item(ui, "Conservación media", format!("{:.1}%", average * 100.0));
                ui.add_space(spacing::SP_SM);
                stat_item(
                    ui,
                    "Altura del árbol",
                    format!("{:.3}", result.tree.height()),
                );
                ui.add_space(spacing::SP_SM);
            });
        });
    });

    ui.add_space(spacing::SP_SM);
    ui.separator();
    ui.add_space(spacing::SP_SM);

    ui.horizontal(|ui| {
        for (format, label) in [
            (MsaExport::Fasta, "Exportar FASTA…"),
            (MsaExport::Clustal, "Exportar Clustal…"),
            (MsaExport::Phylip, "Exportar PHYLIP…"),
            (MsaExport::Newick, "Exportar Newick…"),
        ] {
            if ui.add(egui::Button::new(label)).clicked() {
                export_request = Some(format);
            }
            ui.add_space(spacing::SP_XS);
        }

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

    ui.label(egui::RichText::new("Conservación").family(crate::ui::fonts::bold()));
    ui.add_space(spacing::SP_XS);
    show_conservation_histogram(ui, result, &p.fg_muted);

    ui.add_space(spacing::SP_MD);
    ui.separator();
    ui.add_space(spacing::SP_SM);

    show_alignment(ui, result);

    ui.add_space(spacing::SP_MD);
    ui.separator();
    ui.add_space(spacing::SP_SM);

    egui::CollapsingHeader::new("Árbol guía (UPGMA)")
        .default_open(true)
        .show(ui, |ui| {
            let tree_text = tree_text(&result.tree, &result.rows);
            ui.label(RichText::new(tree_text).monospace().size(12.0));

            let names: Vec<String> = result.rows.iter().map(|row| row.name.clone()).collect();
            let newick = result.tree.to_newick(&names);
            ui.add_space(spacing::SP_XS);
            ui.collapsing("Newick", |ui| {
                ui.label(RichText::new(newick).monospace().size(11.0));
            });
        });

    if let Some(format) = export_request
        && let Some(result) = state.result.as_ref()
    {
        export_alignment(&mut state.status, &mut state.error, result, format);
    }
}

fn stat_item(ui: &mut Ui, label: &str, value: String) {
    ui.label(
        RichText::new(label)
            .color(ui.visuals().weak_text_color())
            .size(11.0),
    );
    ui.add_space(4.0);
    ui.label(RichText::new(value).strong().monospace().size(12.0));
}

fn show_conservation_histogram(ui: &mut Ui, result: &MsaResult, weak_color: &egui::Color32) {
    let total = result.conservation.len();
    if total == 0 {
        ui.weak("No hay columnas para mostrar.");
        return;
    }

    let bins = total.min(2000);
    let bin_width = 3.0_f32;
    let height = 48.0_f32;
    let width = (bins as f32 * bin_width).max(ui.available_width());

    egui::ScrollArea::horizontal()
        .auto_shrink([false, true])
        .show(ui, |ui| {
            let (rect, _) = ui.allocate_exact_size(Vec2::new(width, height), Sense::hover());
            let painter = ui.painter_at(rect);
            painter.rect_filled(rect, 0.0, ui.visuals().extreme_bg_color);

            for bin in 0..bins {
                let start = bin * total / bins;
                let end = ((bin + 1) * total / bins).max(start + 1).min(total);
                let value =
                    result.conservation[start..end].iter().sum::<f32>() / (end - start) as f32;
                let bar_height = (value.clamp(0.0, 1.0) * (height - 4.0)).max(1.0);

                let color = conservation_color(value, ui.visuals().dark_mode);
                let x = rect.left() + bin as f32 * bin_width;
                painter.rect_filled(
                    Rect::from_min_max(
                        Pos2::new(x, rect.bottom() - bar_height),
                        Pos2::new(x + bin_width - 1.0, rect.bottom()),
                    ),
                    0.0,
                    color,
                );
            }

            painter.text(
                rect.left_top() + Vec2::new(4.0, 2.0),
                egui::Align2::LEFT_TOP,
                format!("0 – {total} columnas"),
                FontId::monospace(10.0),
                *weak_color,
            );
        });
}

fn conservation_color(value: f32, dark_mode: bool) -> egui::Color32 {
    if value >= 0.8 {
        if dark_mode {
            egui::Color32::from_rgb(0x66, 0xBB, 0x6A)
        } else {
            egui::Color32::from_rgb(0x2E, 0x7D, 0x32)
        }
    } else if value >= 0.5 {
        if dark_mode {
            egui::Color32::from_rgb(0xD4, 0xA0, 0x4A)
        } else {
            egui::Color32::from_rgb(0x9A, 0x6A, 0x12)
        }
    } else {
        if dark_mode {
            egui::Color32::from_rgb(0xC9, 0x6A, 0x6A)
        } else {
            egui::Color32::from_rgb(0xA5, 0x3A, 0x3A)
        }
    }
}

fn show_alignment(ui: &mut Ui, result: &MsaResult) {
    let p = palette(ui);
    let font = FontId::monospace(12.0);
    let total = result.aligned_len();
    let block_size = 60;
    let n_blocks = total.div_ceil(block_size).max(1);
    let label_width = result
        .rows
        .iter()
        .map(|row| row.name.chars().count())
        .max()
        .unwrap_or(8)
        .clamp(8, 28);

    // Altura aproximada de un bloque: una fila por secuencia y la
    // consensus, con su separador. show_rows evita crear todos los bloques.
    let block_height = ((result.rows.len() + 1) as f32 * 20.0 + 12.0).max(32.0);

    egui::ScrollArea::both()
        .auto_shrink([false, false])
        .show_rows(ui, block_height, n_blocks, |ui, visible| {
            egui::Frame::new()
                .fill(p.surface)
                .stroke(egui::Stroke::new(1.0, p.border))
                .inner_margin(spacing::SP_MD)
                .show(ui, |ui| {
                    for block in visible {
                        let start = block * block_size;
                        let end = (start + block_size).min(total);

                        ui.horizontal(|ui| {
                            ui.label(
                                RichText::new(format!("{:>6}", start + 1))
                                    .font(font.clone())
                                    .color(p.fg_muted)
                                    .monospace(),
                            );
                            ui.add_space(spacing::SP_SM);

                            ui.vertical(|ui| {
                                for row in &result.rows {
                                    let segment = &row.sequence[start..end];
                                    ui.horizontal(|ui| {
                                        ui.label(
                                            RichText::new(pad_name(&row.name, label_width))
                                                .font(font.clone())
                                                .color(p.link)
                                                .monospace(),
                                        );
                                        ui.label(
                                            RichText::new(segment)
                                                .font(font.clone())
                                                .color(p.fg)
                                                .monospace(),
                                        );
                                    });
                                }

                                ui.add_space(2.0);
                                ui.separator();
                                ui.horizontal(|ui| {
                                    ui.label(
                                        RichText::new(pad_name("Consensus", label_width))
                                            .font(font.clone())
                                            .strong()
                                            .color(p.fg_muted)
                                            .monospace(),
                                    );
                                    ui.label(
                                        RichText::new(&result.consensus[start..end])
                                            .font(font.clone())
                                            .strong()
                                            .color(p.fg_muted)
                                            .monospace(),
                                    );
                                });
                            });
                        });

                        ui.add_space(spacing::SP_XS);
                    }
                });
        });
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
            for row in &result.rows {
                let name: String = row.name.chars().take(10).collect();
                let name = if name.is_empty() {
                    "sequence".to_owned()
                } else {
                    name
                };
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
                result.tree.to_newick(&names),
            )
        }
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

    let stem = result
        .rows
        .first()
        .map(|row| {
            row.name
                .chars()
                .map(|ch| {
                    if ch.is_ascii_alphanumeric() || ch == '-' || ch == '_' {
                        ch
                    } else {
                        '_'
                    }
                })
                .collect::<String>()
        })
        .filter(|stem| !stem.is_empty())
        .unwrap_or_else(|| "msa".to_owned());

    let Some(path) = rfd::FileDialog::new()
        .set_title("Exportar alineamiento múltiple")
        .set_file_name(format!("{stem}.{extension}"))
        .add_filter(filter_name, filters)
        .save_file()
    else {
        return;
    };

    match crate::export::write_atomically(&path, contents.as_bytes()) {
        Ok(()) => {
            *error = None;
            *status = Some(format!("Exported to {}.", path.display()));
        }
        Err(io_error) => {
            *status = None;
            *error = Some(format!(
                "No se pudo exportar {}: {io_error}",
                path.display()
            ));
        }
    }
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
}
