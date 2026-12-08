//! Sequencing analysis dialog for FASTQ file selection and options.

use std::path::PathBuf;

pub use crate::analysis::sequencing::SequencingFilePair;
use crate::analysis::sequencing::SequencingOptions;
use crate::formats::fastq::QualityEncoding;
use crate::ui::components::help_text;
use crate::ui::layout::{action_bar, icon_button, primary_action};
use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame::{self, WindowFrame};
use eframe::egui::{self, RichText};

/// State for the sequencing import dialog.
#[derive(Default)]
pub struct SequencingDialogState {
    pub open: bool,
    pub pairs: Vec<SequencingFilePair>,
    pub quality_encoding: QualityEncoding,
    pub error: Option<String>,
}

const MAX_PAIRS: usize = 16;

fn limit_notice(skipped: usize) -> String {
    trn!(
        skipped,
        "{skipped} file was not added: the list holds at most {MAX_PAIRS} entries.",
        "{skipped} files were not added: the list holds at most {MAX_PAIRS} entries.",
        "No se añadió {skipped} archivo: la lista admite como máximo {MAX_PAIRS} entradas.",
        "No se añadieron {skipped} archivos: la lista admite como máximo {MAX_PAIRS} entradas."
    )
}

impl SequencingDialogState {
    pub fn new() -> Self {
        Self {
            open: false,
            pairs: Vec::new(),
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

    /// Get all file paths (for backward compatibility).
    pub fn all_paths(&self) -> Vec<PathBuf> {
        let mut paths = Vec::new();
        for pair in &self.pairs {
            paths.push(pair.forward.clone());
            if let Some(reverse) = &pair.reverse {
                paths.push(reverse.clone());
            }
        }
        paths
    }

    /// Check if all files are ABI format.
    pub fn only_abi(&self) -> bool {
        self.pairs.iter().all(|pair| {
            let is_abi =
                |p: &PathBuf| matches!(p.extension().and_then(|e| e.to_str()), Some("ab1" | "abi"));
            is_abi(&pair.forward) && pair.reverse.as_ref().is_none_or(is_abi)
        })
    }

    /// Add files as single-ended entries.
    pub fn add_single_files(&mut self, paths: Vec<PathBuf>) {
        let mut skipped = 0;
        for path in paths {
            if self.all_paths().contains(&path) {
                continue;
            }
            if self.pairs.len() < MAX_PAIRS {
                self.pairs.push(SequencingFilePair::single(path));
            } else {
                skipped += 1;
            }
        }
        self.error = (skipped > 0).then(|| limit_notice(skipped));
    }

    /// Add a paired-end entry.
    pub fn add_pair(&mut self, forward: PathBuf, reverse: PathBuf) {
        if self.pairs.len() < MAX_PAIRS {
            self.pairs
                .push(SequencingFilePair::paired(forward, reverse));
        } else {
            self.error = Some(limit_notice(2));
        }
    }

    /// Remove a pair by index.
    pub fn remove_pair(&mut self, idx: usize) {
        if idx < self.pairs.len() {
            self.pairs.remove(idx);
            self.error = None;
        }
    }

    /// Try to auto-pair files by naming convention.
    pub fn auto_pair(&mut self) {
        let paths = self.all_paths();
        self.pairs.clear();

        let mut unpaired = Vec::new();
        for path in paths {
            unpaired.push(path);
        }

        // Sort by name for consistent pairing
        unpaired.sort_by(|a, b| {
            a.file_name()
                .and_then(|n| n.to_str())
                .unwrap_or("")
                .cmp(b.file_name().and_then(|n| n.to_str()).unwrap_or(""))
        });

        let mut used = vec![false; unpaired.len()];
        for i in 0..unpaired.len() {
            if used[i] {
                continue;
            }
            let path_i = &unpaired[i];
            let stem_i = path_i.file_stem().and_then(|s| s.to_str()).unwrap_or("");

            // Look for a matching reverse
            let mut found = false;
            for j in (i + 1)..unpaired.len() {
                if used[j] {
                    continue;
                }
                let path_j = &unpaired[j];
                let stem_j = path_j.file_stem().and_then(|s| s.to_str()).unwrap_or("");

                if Self::is_pair(stem_i, stem_j) {
                    self.pairs
                        .push(SequencingFilePair::paired(path_i.clone(), path_j.clone()));
                    used[i] = true;
                    used[j] = true;
                    found = true;
                    break;
                }
            }
            if !found {
                self.pairs.push(SequencingFilePair::single(path_i.clone()));
                used[i] = true;
            }
        }
    }

    /// Check if two filenames represent a forward/reverse pair.
    fn is_pair(a: &str, b: &str) -> bool {
        let a_lower = a.to_lowercase();
        let b_lower = b.to_lowercase();

        // Common naming patterns
        let patterns = [
            ("_r1_", "_r2_"),
            ("_1.", "_2."),
            ("_fwd", "_rev"),
            ("_forward", "_reverse"),
            ("_f.", "_r."),
            (".fwd", ".rev"),
        ];

        for (fwd, rev) in patterns {
            if (a_lower.contains(fwd) && b_lower.contains(rev))
                || (a_lower.contains(rev) && b_lower.contains(fwd))
            {
                return true;
            }
        }
        false
    }
}

/// Request to start a sequencing analysis job.
pub struct SequencingRequest {
    pub pairs: Vec<SequencingFilePair>,
    pub options: SequencingOptions,
}

/// Show the sequencing dialog. Returns `Some(SequencingRequest)` when the user confirms.
pub fn show(ctx: &egui::Context, state: &mut SequencingDialogState) -> Option<SequencingRequest> {
    if !state.open {
        return None;
    }

    let mut request = None;

    let enter = window_frame::enter_is_free(ctx);

    let response = WindowFrame::show_modal(
        ctx,
        egui::Id::unique("sequencing_dialog"),
        tr!("Analyze sequencing data", "Analizar secuenciación"),
        crate::ui::overlay::dialog_width(ctx, 600.0),
        |ui| {
            ui.set_min_height(350.0);

            let p = palette(ui);

            help_text(
                ui,
                tr!(
                    "Select FASTQ (.fastq, .fq, .fastq.gz, .fq.gz) or Sanger (.ab1, .abi) files. Paired files (forward/reverse) are detected automatically or can be paired manually.",
                    "Selecciona archivos FASTQ (.fastq, .fq, .fastq.gz, .fq.gz) o Sanger (.ab1, .abi). Los archivos pareados (directo/inverso) se detectan automáticamente o se pueden emparejar manualmente."
                ),
            );
            ui.add_space(spacing::SP_MD);

            // File list with pairs
            egui::Frame::new()
                .fill(p.surface)
                .stroke(egui::Stroke::new(1.0, p.border))
                .corner_radius(4.0)
                .inner_margin(spacing::SP_SM)
                .show(ui, |ui| {
                    ui.set_min_height(150.0);
                    ui.set_max_height(250.0);

                    if state.pairs.is_empty() {
                        ui.centered_and_justified(|ui| {
                            ui.weak(tr!(
                                "No files selected. Use \"Add files…\"",
                                "Ningún archivo seleccionado. Usa \"Añadir archivos…\""
                            ));
                        });
                    } else {
                        let (to_unpair, to_remove) = {
                            let mut to_unpair = None;
                            let mut to_remove = None;
                            egui::ScrollArea::vertical().show(ui, |ui| {
                                ui.spacing_mut().item_spacing.y = spacing::SP_XS;
                                for (idx, pair) in state.pairs.iter().enumerate() {
                                    ui.horizontal(|ui| {
                                        // Pair indicator
                                        if pair.is_paired {
                                            ui.label(RichText::new("⟷").size(14.0).color(p.accent))
                                                .on_hover_text(tr!(
                                                    "Paired reads (forward/reverse)",
                                                    "Lecturas pareadas (directa/inversa)"
                                                ));
                                        } else {
                                            ui.label(
                                                RichText::new("→").size(14.0).color(p.fg_muted),
                                            )
                                            .on_hover_text(tr!(
                                                "Single-end read",
                                                "Lectura simple (single-end)"
                                            ));
                                        }

                                        // Forward file
                                        let fwd_name = pair
                                            .forward
                                            .file_name()
                                            .map(|n| n.to_string_lossy().to_string())
                                            .unwrap_or_else(|| pair.forward.display().to_string());
                                        let fwd_size = std::fs::metadata(&pair.forward)
                                            .map(|m| format_size(m.len()))
                                            .unwrap_or_else(|_| "?".to_string());
                                        ui.label(RichText::new(fwd_name).size(13.0));
                                        ui.weak(format!("({fwd_size})"));

                                        // Reverse file if paired
                                        if let Some(reverse) = &pair.reverse {
                                            let rev_name = reverse
                                                .file_name()
                                                .map(|n| n.to_string_lossy().to_string())
                                                .unwrap_or_else(|| reverse.display().to_string());
                                            let rev_size = std::fs::metadata(reverse)
                                                .map(|m| format_size(m.len()))
                                                .unwrap_or_else(|_| "?".to_string());
                                            ui.label(
                                                RichText::new("←").size(12.0).color(p.fg_muted),
                                            );
                                            ui.label(RichText::new(rev_name).size(13.0));
                                            ui.weak(format!("({rev_size})"));
                                        } else {
                                            ui.weak(tr!("(no reverse)", "(sin inversa)"));
                                        }

                                        ui.with_layout(
                                            egui::Layout::right_to_left(egui::Align::Center),
                                            |ui| {
                                                if pair.is_paired
                                                    && icon_button(
                                                        ui,
                                                        "⟳",
                                                        tr!("Unpair", "Desemparejar"),
                                                    )
                                                    .clicked()
                                                {
                                                    to_unpair = Some(idx);
                                                }
                                                if icon_button(ui, "×", tr!("Remove", "Eliminar"))
                                                    .clicked()
                                                {
                                                    to_remove = Some(idx);
                                                }
                                            },
                                        );
                                    });
                                }
                            });
                            (to_unpair, to_remove)
                        };
                        if let Some(idx) = to_unpair
                            && let Some(pair) = state.pairs.get_mut(idx)
                        {
                            pair.reverse = None;
                            pair.is_paired = false;
                        }
                        if let Some(idx) = to_remove {
                            state.remove_pair(idx);
                        }
                    }
                });

            ui.add_space(spacing::SP_SM);

            // Add file buttons
            ui.horizontal(|ui| {
                if primary_action(ui, tr!("Add files…", "Añadir archivos…"))
                    && let Some(paths) = rfd::FileDialog::new()
                        .add_filter(
                            tr!("Sequencing", "Secuenciación"),
                            &["fastq", "fq", "gz", "ab1", "abi"],
                        )
                        .add_filter("FASTQ", &["fastq", "fq", "gz"])
                        .add_filter("Sanger (ABI)", &["ab1", "abi"])
                        .pick_files()
                {
                    state.add_single_files(paths);
                }

                if ui.button(tr!("Auto-pair", "Auto-emparejar")).clicked() {
                    state.auto_pair();
                }

                if ui.button(tr!("Add pair…", "Añadir pareado…")).clicked()
                    && let Some(paths) = rfd::FileDialog::new()
                        .add_filter(
                            tr!("Sequencing", "Secuenciación"),
                            &["fastq", "fq", "gz", "ab1", "abi"],
                        )
                        .pick_files()
                    && paths.len() >= 2
                {
                    state.add_pair(paths[0].clone(), paths[1].clone());
                }
            });

            ui.add_space(spacing::SP_MD);

            // Determine if only ABI files are selected (no quality encoding needed)
            let only_abi = state.only_abi();

            // Quality encoding selector (only relevant for FASTQ)
            if only_abi {
                ui.horizontal(|ui| {
                    ui.label(tr!("Quality encoding:", "Codificación de calidad:"));
                    ui.add_enabled(
                        false,
                        egui::Label::new(tr!(
                            "Uses the file's own quality (.ab1/.abi)",
                            "Usa calidad interna del archivo (.ab1/.abi)"
                        )),
                    );
                });
                ui.add_space(spacing::SP_SM);
                help_text(
                    ui,
                    tr!(
                        "Sanger files (.ab1/.abi) use their internal quality encoding. This option is ignored.",
                        "Archivos Sanger (.ab1/.abi) usan su codificación de calidad interna. La opción se ignora."
                    ),
                );
            } else {
                ui.horizontal(|ui| {
                    ui.label(tr!("Quality encoding:", "Codificación de calidad:"));
                    egui::ComboBox::from_id_salt("quality_encoding")
                        .selected_text(format!("{:?}", state.quality_encoding))
                        .show_ui(ui, |ui| {
                            ui.selectable_value(
                                &mut state.quality_encoding,
                                QualityEncoding::Phred33,
                                "Phred+33 (Sanger/Illumina 1.8+)",
                            );
                            ui.selectable_value(
                                &mut state.quality_encoding,
                                QualityEncoding::Phred64,
                                "Phred+64 (Illumina 1.3–1.7)",
                            );
                        });
                });
                ui.add_space(spacing::SP_SM);
                help_text(
                    ui,
                    tr!(
                        "The default encoding is Phred+33. Switch to Phred+64 only for Illumina 1.3–1.7 data.",
                        "La codificación por defecto es Phred+33. Cambia a Phred+64 solo si tus datos son de Illumina 1.3–1.7."
                    ),
                );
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

            let reason = state.pairs.is_empty().then_some(tr!(
                "Select at least one sequencing file (FASTQ or Sanger).",
                "Selecciona al menos un archivo de secuenciación (FASTQ o Sanger)."
            ));
            let (analyze, secondary) = action_bar(
                ui,
                tr!("Analyze", "Analizar"),
                reason,
                &[tr!("Cancel", "Cancelar")],
            );

            if analyze || (enter && !state.pairs.is_empty()) {
                request = Some(SequencingRequest {
                    pairs: state.pairs.clone(),
                    options: SequencingOptions {
                        quality_encoding: state.quality_encoding,
                    },
                });
                state.close();
            }

            if secondary.first().copied().unwrap_or(false) {
                state.close();
            }
        },
    );

    if response.close_requested {
        state.close();
    }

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
    fn files_beyond_the_limit_are_reported() {
        let mut state = SequencingDialogState::new();

        state.add_single_files((0..17).map(|i| PathBuf::from(format!("{i}.ab1"))).collect());

        assert_eq!(state.pairs.len(), 16);
        assert!(state.error.unwrap().contains("1 file"));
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
