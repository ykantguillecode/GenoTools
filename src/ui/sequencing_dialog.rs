//! Sequencing analysis dialog for FASTQ file selection and options.

use std::path::PathBuf;

use crate::analysis::sequencing::SequencingOptions;
use crate::formats::fastq::QualityEncoding;
use crate::ui::components::help_text;
use crate::ui::layout::{dialog_action_bar, icon_button, primary_action};
use crate::ui::theme::{palette, spacing};
use eframe::egui::{self, RichText};

/// State for the sequencing import dialog.
#[derive(Default)]
pub struct SequencingDialogState {
    pub open: bool,
    pub paths: Vec<PathBuf>,
    pub quality_encoding: QualityEncoding,
    pub error: Option<String>,
}

impl SequencingDialogState {
    pub fn new() -> Self {
        Self {
            open: false,
            paths: Vec::new(),
            quality_encoding: QualityEncoding::Phred33,
            error: None,
        }
    }

    pub fn open(&mut self) {
        self.open = true;
        self.error = None;
    }

    pub fn close(&mut self) {
        self.open = false;
    }

    #[allow(dead_code)]
    pub fn clear(&mut self) {
        self.paths.clear();
        self.error = None;
        self.quality_encoding = QualityEncoding::Phred33;
    }
}

/// Request to start a sequencing analysis job.
pub struct SequencingRequest {
    pub paths: Vec<PathBuf>,
    pub options: SequencingOptions,
}

/// Show the sequencing dialog. Returns `Some(SequencingRequest)` when the user confirms.
pub fn show(ctx: &egui::Context, state: &mut SequencingDialogState) -> Option<SequencingRequest> {
    if !state.open {
        return None;
    }

    let mut request = None;

    egui::Modal::new(egui::Id::unique("sequencing_dialog"))
        .show(ctx, |ui| {
            ui.set_width(520.0);
            ui.set_min_height(300.0);

            let p = palette(ui);

            ui.heading(RichText::new("Analizar secuenciación").size(20.0).color(p.fg));
            ui.add_space(spacing::SP_SM);

            help_text(ui, "Selecciona uno o varios archivos FASTQ (.fastq, .fq, .fastq.gz, .fq.gz) o Sanger (.ab1, .abi) para analizar.");
            ui.add_space(spacing::SP_MD);

            // File list
            egui::Frame::new()
                .fill(p.surface)
                .stroke(egui::Stroke::new(1.0, p.border))
                .corner_radius(4.0)
                .inner_margin(spacing::SP_SM)
                .show(ui, |ui| {
                    ui.set_min_height(150.0);
                    ui.set_max_height(250.0);

                    if state.paths.is_empty() {
                        ui.centered_and_justified(|ui| {
                            ui.weak("Ningún archivo seleccionado. Usa \"Añadir FASTQ…\"");
                        });
                    } else {
                        let to_remove = {
                            let mut idx_to_remove = None;
                            egui::ScrollArea::vertical().show(ui, |ui| {
                                ui.spacing_mut().item_spacing.y = spacing::SP_XS;
                                for (idx, path) in state.paths.iter().enumerate() {
                                    ui.horizontal(|ui| {
                                        let name = path.file_name()
                                            .map(|n| n.to_string_lossy().to_string())
                                            .unwrap_or_else(|| path.display().to_string());

                                        // File size
                                        let size_str = std::fs::metadata(path)
                                            .map(|m| format_size(m.len()))
                                            .unwrap_or_else(|_| "?".to_string());

                                        ui.label(RichText::new(name).size(13.0));
                                        ui.weak(format!("({size_str})"));
                                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                            if icon_button(ui, "×", "Eliminar archivo").clicked() {
                                                idx_to_remove = Some(idx);
                                            }
                                        });
                                    });
                                }
                            });
                            idx_to_remove
                        };
                        if let Some(idx) = to_remove {
                            state.paths.remove(idx);
                        }
                    }
                });

            ui.add_space(spacing::SP_SM);

            // Add file button
            if primary_action(ui, "Añadir archivos…")
                && let Some(paths) = rfd::FileDialog::new()
                    .add_filter("Secuenciación", &["fastq", "fq", "gz", "ab1", "abi"])
                    .add_filter("FASTQ", &["fastq", "fq", "gz"])
                    .add_filter("Sanger (ABI)", &["ab1", "abi"])
                    .pick_files()
                {
                    for path in paths {
                        if !state.paths.contains(&path) && state.paths.len() < 16 {
                            state.paths.push(path);
                        }
                    }
                }

            ui.add_space(spacing::SP_MD);

            // Determine if only ABI files are selected (no quality encoding needed)
            let only_abi = state
                .paths
                .iter()
                .all(|p| matches!(p.extension().and_then(|e| e.to_str()), Some("ab1" | "abi")));

            // Quality encoding selector (only relevant for FASTQ)
            if only_abi {
                ui.horizontal(|ui| {
                    ui.label("Codificación de calidad:");
                    ui.add_enabled(false, egui::Label::new("Usa calidad interna del archivo (.ab1/.abi)"));
                });
                ui.add_space(spacing::SP_SM);
                help_text(ui, "Archivos Sanger (.ab1/.abi) usan su codificación de calidad interna. La opción se ignora.");
            } else {
                ui.horizontal(|ui| {
                    ui.label("Codificación de calidad:");
                    egui::ComboBox::from_id_salt("quality_encoding")
                        .selected_text(format!("{:?}", state.quality_encoding))
                        .show_ui(ui, |ui| {
                            ui.selectable_value(&mut state.quality_encoding, QualityEncoding::Phred33, "Phred+33 (Sanger/Illumina 1.8+)");
                            ui.selectable_value(&mut state.quality_encoding, QualityEncoding::Phred64, "Phred+64 (Illumina 1.3–1.7)");
                        });
                });
                ui.add_space(spacing::SP_SM);
                help_text(ui, "La codificación por defecto es Phred+33. Cambia a Phred+64 solo si tus datos son de Illumina 1.3–1.7.");
            }

            // Error display
            if let Some(error) = &state.error {
                ui.add_space(spacing::SP_SM);
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = spacing::SP_XS;
                    ui.colored_label(p.danger, error);
                });
            }

            ui.add_space(spacing::SP_MD);

            // Action bar
            let (analyze, cancel, _) = dialog_action_bar(
                ui,
                "Analizar",
                Some("Cancelar"),
                &[],
            );

            if analyze {
                if state.paths.is_empty() {
                    state.error = Some("Selecciona al menos un archivo de secuenciación (FASTQ o Sanger).".to_string());
                } else {
                    let options = SequencingOptions {
                        quality_encoding: state.quality_encoding,
                    };
                    request = Some(SequencingRequest {
                        paths: state.paths.clone(),
                        options,
                    });
                    state.close();
                }
            }

            if cancel {
                state.close();
            }
        });

    request
}

fn format_size(bytes: u64) -> String {
    const KB: u64 = 1024;
    const MB: u64 = KB * 1024;
    const GB: u64 = MB * 1024;

    if bytes >= GB {
        format!("{:.1} GB", bytes as f64 / GB as f64)
    } else if bytes >= MB {
        format!("{:.1} MB", bytes as f64 / MB as f64)
    } else if bytes >= KB {
        format!("{:.1} KB", bytes as f64 / KB as f64)
    } else {
        format!("{} B", bytes)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_format_size() {
        assert_eq!(format_size(500), "500 B");
        assert_eq!(format_size(1500), "1.5 KB");
        assert_eq!(format_size(1024 * 1024), "1.0 MB");
        assert_eq!(format_size(1024 * 1024 * 1024), "1.0 GB");
    }

    #[test]
    fn test_dialog_state() {
        let mut state = SequencingDialogState::new();
        assert!(!state.open);
        state.open();
        assert!(state.open);
        state.close();
        assert!(!state.open);
    }
}
