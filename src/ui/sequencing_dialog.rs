//! Sequencing analysis dialog for FASTQ file selection and options.

use std::path::{Path, PathBuf};

pub use crate::analysis::sequencing::SequencingFilePair;
use crate::analysis::sequencing::{LibraryKind, SequencingOptions};
use crate::formats;
use crate::formats::fastq::QualityEncoding;
use crate::model::SeqKind;
use crate::ui::components::help_text;
use crate::ui::layout::{ActionKind, action_bar, action_button, icon_button, primary_action};
use crate::ui::seqview::DocId;
use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame::{self, WindowFrame};
use eframe::egui::{self, RichText};

/// State for the sequencing import dialog.
#[derive(Default)]
pub struct SequencingDialogState {
    pub open: bool,
    pub pairs: Vec<SequencingFilePair>,
    pub quality_encoding: QualityEncoding,
    pub library: LibraryKind,
    /// Open DNA document used as shotgun mapping reference.
    pub reference: Option<DocId>,
    /// Shotgun: also assemble the reads de novo.
    pub assemble: bool,
    pub error: Option<String>,
}

/// Open documents: id, name, residues and kind.
pub type DialogDocs = [(DocId, String, String, SeqKind)];

/// Open DNA documents the shotgun reads can be mapped to.
fn reference_choices(docs: &DialogDocs) -> impl Iterator<Item = (DocId, &str)> {
    docs.iter()
        .filter(|d| d.3 == SeqKind::Dna)
        .map(|d| (d.0, d.1.as_str()))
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
            library: LibraryKind::Amplicon,
            reference: None,
            assemble: false,
            error: None,
        }
    }

    /// The chosen reference goes back to "None" when its document was closed.
    pub fn forget_closed_reference(&mut self, docs: &DialogDocs) {
        if let Some(chosen) = self.reference
            && !reference_choices(docs).any(|(id, _)| id == chosen)
        {
            self.reference = None;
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
            let is_abi = |p: &PathBuf| {
                p.extension()
                    .and_then(|e| e.to_str())
                    .is_some_and(|e| formats::ABI_EXTENSIONS.contains(&e))
            };
            is_abi(&pair.forward) && pair.reverse.as_ref().is_none_or(is_abi)
        })
    }

    /// Whether any listed file is Sanger (.ab1/.abi).
    pub fn has_abi(&self) -> bool {
        let is_abi = |p: &PathBuf| {
            p.extension()
                .and_then(|e| e.to_str())
                .is_some_and(|e| formats::ABI_EXTENSIONS.contains(&e))
        };
        self.pairs
            .iter()
            .any(|pair| is_abi(&pair.forward) || pair.reverse.as_ref().is_some_and(is_abi))
    }

    /// Why the analysis cannot start, if it cannot.
    pub fn blocked_reason(&self) -> Option<&'static str> {
        if self.pairs.is_empty() {
            Some(tr!(
                "Select at least one sequencing file (FASTQ or Sanger).",
                "Selecciona al menos un archivo de secuenciación (FASTQ o Sanger)."
            ))
        } else if self.library == LibraryKind::Shotgun && self.has_abi() {
            Some(tr!(
                "Shotgun mode only reads FASTQ files: remove the Sanger (.ab1/.abi) files.",
                "El modo Shotgun solo lee archivos FASTQ: quita los archivos Sanger (.ab1/.abi)."
            ))
        } else {
            None
        }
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

        let mut unpaired = paths;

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

            // Look for a matching reverse
            let mut found = false;
            for j in (i + 1)..unpaired.len() {
                if used[j] {
                    continue;
                }
                let path_j = &unpaired[j];

                if let Some(i_is_forward) = pair_order(path_i, path_j) {
                    let (forward, reverse) = if i_is_forward {
                        (path_i, path_j)
                    } else {
                        (path_j, path_i)
                    };
                    self.pairs
                        .push(SequencingFilePair::paired(forward.clone(), reverse.clone()));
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

    pub fn unpair(&mut self, idx: usize) {
        let Some(pair) = self.pairs.get_mut(idx) else {
            return;
        };
        pair.is_paired = false;
        if let Some(reverse) = pair.reverse.take() {
            self.pairs
                .insert(idx + 1, SequencingFilePair::single(reverse));
        }
    }
}

fn name_tokens(path: &Path) -> (Vec<String>, bool) {
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().to_lowercase())
        .unwrap_or_default();
    let name = name.strip_suffix(".gz").unwrap_or(&name);
    let (stem, extension) = name.rsplit_once('.').unwrap_or((name, ""));
    let fastq = matches!(extension, "fastq" | "fq");
    let stem = if fastq || formats::ABI_EXTENSIONS.contains(&extension) {
        stem
    } else {
        name
    };
    (
        stem.split(['_', '.', '-']).map(str::to_owned).collect(),
        fastq,
    )
}

fn pair_order(a: &Path, b: &Path) -> Option<bool> {
    let (a, a_fastq) = name_tokens(a);
    let (b, b_fastq) = name_tokens(b);
    if a.len() != b.len() {
        return None;
    }
    let mut differing = a.iter().zip(&b).filter(|(x, y)| x != y);
    let (x, y) = differing.next()?;
    if differing.next().is_some() {
        return None;
    }

    let mut markers = vec![("f", "r"), ("fwd", "rev"), ("forward", "reverse")];
    // Las muestras Sanger suelen numerarse (muestra_1, muestra_2) sin ser pareja.
    if a_fastq && b_fastq {
        markers.extend([("r1", "r2"), ("1", "2")]);
    }
    markers.into_iter().find_map(|(forward, reverse)| {
        if (x.as_str(), y.as_str()) == (forward, reverse) {
            Some(true)
        } else if (x.as_str(), y.as_str()) == (reverse, forward) {
            Some(false)
        } else {
            None
        }
    })
}

/// File name cut with "…" at `width`; the full path is in the tooltip.
fn file_name_label(ui: &mut egui::Ui, path: &Path, width: f32) {
    let name = path.file_name().map_or_else(
        || path.display().to_string(),
        |n| n.to_string_lossy().into_owned(),
    );
    ui.scope(|ui| {
        ui.set_max_width(width);
        ui.add(
            egui::Label::new(RichText::new(name).size(13.0))
                .truncate()
                .show_tooltip_when_elided(false),
        )
        .on_hover_text(path.display().to_string());
    });
}

fn encoding_label(encoding: QualityEncoding) -> &'static str {
    match encoding {
        QualityEncoding::Phred33 => "Phred+33 (Sanger/Illumina 1.8+)",
        QualityEncoding::Phred64 => "Phred+64 (Illumina 1.3–1.7)",
    }
}

/// Request to start a sequencing analysis job.
pub struct SequencingRequest {
    pub pairs: Vec<SequencingFilePair>,
    pub options: SequencingOptions,
    /// Only with `LibraryKind::Shotgun`.
    pub reference: Option<DocId>,
}

/// Show the sequencing dialog. Returns `Some(SequencingRequest)` when the user confirms.
pub fn show(
    ctx: &egui::Context,
    state: &mut SequencingDialogState,
    docs: &DialogDocs,
) -> Option<SequencingRequest> {
    if !state.open {
        return None;
    }
    state.forget_closed_reference(docs);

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

                                        // Ancho que ocupan los tamaños, flechas y botones.
                                        let budget = if pair.reverse.is_some() {
                                            (ui.available_width() - 300.0) / 2.0
                                        } else {
                                            ui.available_width() - 220.0
                                        }
                                        .max(60.0);

                                        // Forward file
                                        let fwd_size = std::fs::metadata(&pair.forward)
                                            .map(|m| format_size(m.len()))
                                            .unwrap_or_else(|_| "?".to_string());
                                        file_name_label(ui, &pair.forward, budget);
                                        ui.weak(format!("({fwd_size})"));

                                        // Reverse file if paired
                                        if let Some(reverse) = &pair.reverse {
                                            let rev_size = std::fs::metadata(reverse)
                                                .map(|m| format_size(m.len()))
                                                .unwrap_or_else(|_| "?".to_string());
                                            ui.label(
                                                RichText::new("←").size(12.0).color(p.fg_muted),
                                            );
                                            file_name_label(ui, reverse, budget);
                                            ui.weak(format!("({rev_size})"));
                                        } else {
                                            ui.weak(tr!("(no reverse)", "(sin inversa)"));
                                        }

                                        ui.with_layout(
                                            egui::Layout::right_to_left(egui::Align::Center),
                                            |ui| {
                                                if pair.is_paired
                                                    && action_button(
                                                        ui,
                                                        tr!("Unpair", "Desemparejar"),
                                                        ActionKind::Secondary,
                                                        true,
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
                        if let Some(idx) = to_unpair {
                            state.unpair(idx);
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
                        .add_filter(tr!("Sequencing", "Secuenciación"), formats::READ_EXTENSIONS)
                        .add_filter("FASTQ", formats::FASTQ_EXTENSIONS)
                        .add_filter("Sanger (ABI)", formats::ABI_EXTENSIONS)
                        .pick_files()
                {
                    state.add_single_files(paths);
                }

                if ui.button(tr!("Auto-pair", "Auto-emparejar")).clicked() {
                    state.auto_pair();
                }

                if ui.button(tr!("Add pair…", "Añadir pareado…")).clicked()
                    && let Some(paths) = rfd::FileDialog::new()
                        .add_filter(tr!("Sequencing", "Secuenciación"), formats::READ_EXTENSIONS)
                        .pick_files()
                    && paths.len() >= 2
                {
                    state.add_pair(paths[0].clone(), paths[1].clone());
                }
            });

            ui.add_space(spacing::SP_MD);

            ui.horizontal(|ui| {
                ui.label(tr!("Library:", "Biblioteca:"));
                ui.radio_value(
                    &mut state.library,
                    LibraryKind::Amplicon,
                    tr!("Amplicon or Sanger", "Amplicón o Sanger"),
                );
                ui.radio_value(
                    &mut state.library,
                    LibraryKind::Shotgun,
                    tr!("Shotgun (plasmid or genome)", "Shotgun (plásmido o genoma)"),
                );
            });
            if state.library == LibraryKind::Shotgun {
                help_text(
                    ui,
                    tr!(
                        "FASTQ only. Reads are checked and filtered; no amplicon consensus is built.",
                        "Solo FASTQ. Las lecturas se revisan y filtran; no se calcula un consenso de amplicón."
                    ),
                );
                ui.horizontal(|ui| {
                    ui.label(tr!("Reference:", "Referencia:"));
                    let selected = reference_choices(docs)
                        .find(|(id, _)| Some(*id) == state.reference)
                        .map_or(tr!("None", "Ninguna"), |(_, name)| name);
                    egui::ComboBox::from_id_salt("shotgun_reference")
                        .selected_text(selected)
                        .show_ui(ui, |ui| {
                            ui.selectable_value(&mut state.reference, None, tr!("None", "Ninguna"));
                            for (id, name) in reference_choices(docs) {
                                ui.selectable_value(&mut state.reference, Some(id), name);
                            }
                        });
                });
                help_text(
                    ui,
                    tr!(
                        "Optional. Map the reads to an open DNA document to get depth, gaps and variants.",
                        "Opcional. Mapea las lecturas a un documento de ADN abierto para obtener profundidad, huecos y variantes."
                    ),
                );
                ui.checkbox(
                    &mut state.assemble,
                    tr!(
                        "Assemble de novo (short, accurate reads)",
                        "Ensamblar de novo (lecturas cortas y precisas)"
                    ),
                );
            }
            ui.add_space(spacing::SP_SM);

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
                        .selected_text(encoding_label(state.quality_encoding))
                        .show_ui(ui, |ui| {
                            for encoding in [QualityEncoding::Phred33, QualityEncoding::Phred64] {
                                ui.selectable_value(
                                    &mut state.quality_encoding,
                                    encoding,
                                    encoding_label(encoding),
                                );
                            }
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

            let reason = state.blocked_reason();
            let (analyze, secondary) = action_bar(
                ui,
                tr!("Analyze", "Analizar"),
                reason,
                &[tr!("Cancel", "Cancelar")],
            );

            if analyze || (enter && reason.is_none()) {
                request = Some(SequencingRequest {
                    pairs: state.pairs.clone(),
                    options: SequencingOptions {
                        quality_encoding: state.quality_encoding,
                        library: state.library,
                        assemble: state.library == LibraryKind::Shotgun && state.assemble,
                    },
                    reference: (state.library == LibraryKind::Shotgun)
                        .then_some(state.reference)
                        .flatten(),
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

    fn auto_paired(names: &[&str]) -> SequencingDialogState {
        let mut state = SequencingDialogState::new();
        state.add_single_files(names.iter().map(PathBuf::from).collect());
        state.auto_pair();
        state
    }

    fn pairs(state: &SequencingDialogState) -> Vec<(String, Option<String>)> {
        let name = |path: &PathBuf| path.display().to_string();
        state
            .pairs
            .iter()
            .map(|pair| (name(&pair.forward), pair.reverse.as_ref().map(name)))
            .collect()
    }

    #[test]
    fn auto_pair_matches_only_names_that_differ_in_the_orientation() {
        let paired = |f: &str, r: &str| (f.to_owned(), Some(r.to_owned()));

        for names in [
            ["A_forward.ab1", "B_reverse.ab1"],
            ["sample_10.fastq", "sample_20.fastq"],
            ["sample_1.ab1", "sample_2.ab1"],
        ] {
            let state = auto_paired(&names);
            assert_eq!(state.pairs.len(), 2, "{names:?}");
            assert!(state.pairs.iter().all(|pair| !pair.is_paired));
        }

        let state = auto_paired(&[
            "B_reverse.ab1",
            "A_forward.ab1",
            "A_reverse.ab1",
            "B_forward.ab1",
        ]);
        assert_eq!(
            pairs(&state),
            [
                paired("A_forward.ab1", "A_reverse.ab1"),
                paired("B_forward.ab1", "B_reverse.ab1"),
            ]
        );

        for [forward, reverse] in [
            ["s_R1_001.fastq.gz", "s_R2_001.fastq.gz"],
            ["x_1.fastq", "x_2.fastq"],
            ["A_F.ab1", "A_R.ab1"],
        ] {
            let state = auto_paired(&[reverse, forward]);
            assert_eq!(pairs(&state), [paired(forward, reverse)]);
        }
    }

    #[test]
    fn unpair_keeps_both_files() {
        let mut state = auto_paired(&["A_F.ab1", "A_R.ab1"]);

        state.unpair(0);

        assert_eq!(state.all_paths().len(), 2);
        assert_eq!(state.pairs.len(), 2);
    }

    #[test]
    fn long_file_names_keep_the_dialog_width() {
        let width = |pair: SequencingFilePair| {
            let mut state = SequencingDialogState::new();
            state.open();
            state.pairs = vec![pair];
            let mut harness = egui_kittest::Harness::builder()
                .with_size(egui::vec2(900.0, 700.0))
                .with_accessibility_check(false)
                .with_context_setup(crate::ui::fonts::setup)
                .build_ui_state(
                    |ui, state: &mut SequencingDialogState| {
                        show(ui.ctx(), state, &[]);
                    },
                    state,
                );
            harness.run_steps(5);
            harness
                .ctx
                .memory(|memory| memory.area_rect(egui::Id::unique("sequencing_dialog")))
                .expect("dialog area")
                .width()
        };
        let long = |suffix: &str| PathBuf::from(format!("{}{suffix}.fastq", "sample".repeat(14)));

        let short = width(SequencingFilePair::paired(
            "sample1.fastq".into(),
            "sample2.fastq".into(),
        ));
        assert!(width(SequencingFilePair::paired(long("_1"), long("_2"))) <= short);
        assert!(width(SequencingFilePair::single(long("_1"))) <= short);
    }

    #[test]
    fn long_file_names_stay_clear_of_the_row_buttons() {
        use crate::i18n::{Lang, set_lang};
        use egui_kittest::kittest::Queryable as _;
        let long = |suffix: &str| PathBuf::from(format!("{}{suffix}.fastq", "sample".repeat(14)));

        for (lang, pair) in Lang::ALL.into_iter().flat_map(|lang| {
            [
                (lang, SequencingFilePair::paired(long("_1"), long("_2"))),
                (lang, SequencingFilePair::single(long("_1"))),
            ]
        }) {
            set_lang(lang);
            let paired = pair.is_paired;
            let mut state = SequencingDialogState::new();
            state.open();
            state.pairs = vec![pair];
            let mut harness = egui_kittest::Harness::builder()
                .with_size(egui::vec2(900.0, 700.0))
                .with_accessibility_check(false)
                .with_context_setup(crate::ui::fonts::setup)
                .build_ui_state(
                    |ui, state: &mut SequencingDialogState| {
                        show(ui.ctx(), state, &[]);
                    },
                    state,
                );
            harness.run_steps(5);

            let mut buttons = vec![harness.get_by_label(tr!("Remove", "Eliminar")).rect()];
            if paired {
                buttons.push(harness.get_by_label(tr!("Unpair", "Desemparejar")).rect());
            }
            let texts = harness
                .query_all_by_label_contains("sample")
                .chain(harness.query_all_by_label("(?)"))
                .chain(harness.query_all_by_label(tr!("(no reverse)", "(sin inversa)")));
            for text in texts {
                for button in &buttons {
                    assert!(
                        !text.rect().intersects(*button),
                        "{lang:?}, paired: {paired}"
                    );
                }
            }
        }
        set_lang(Lang::En);
    }

    #[test]
    fn dialog_disables_shotgun_with_abi_files() {
        let mut state = SequencingDialogState::new();
        state.add_single_files(vec!["a.fastq".into(), "b.ab1".into()]);
        assert!(state.blocked_reason().is_none());

        state.library = LibraryKind::Shotgun;
        assert!(state.has_abi());
        assert!(state.blocked_reason().unwrap().contains("Shotgun"));

        state.remove_pair(1);
        assert!(state.blocked_reason().is_none());
    }

    fn docs() -> Vec<(DocId, String, String, SeqKind)> {
        vec![
            (DocId(1), "plasmid".into(), "ACGT".into(), SeqKind::Dna),
            (DocId(2), "protein".into(), "MKV".into(), SeqKind::Protein),
            (DocId(3), "genome".into(), "ACGT".into(), SeqKind::Dna),
        ]
    }

    #[test]
    fn dialog_offers_open_dna_documents_as_reference() {
        let docs = docs();
        let shown = docs.clone();
        let names: Vec<_> = reference_choices(&docs).map(|(_, n)| n).collect();
        assert_eq!(names, ["plasmid", "genome"]);

        let mut state = SequencingDialogState::new();
        state.open();
        state.library = LibraryKind::Shotgun;
        state.reference = Some(DocId(3));
        state.add_single_files(vec!["a.fastq".into()]);
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(900.0, 700.0))
            .with_accessibility_check(false)
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui_state(
                |ui, (state, request): &mut (SequencingDialogState, Option<SequencingRequest>)| {
                    if let Some(new) = show(ui.ctx(), state, &shown) {
                        *request = Some(new);
                    }
                },
                (state, None),
            );
        harness.run_steps(5);
        use egui_kittest::kittest::Queryable as _;
        assert!(harness.query_by_label_contains("genome").is_some());
        harness.get_by_label(tr!("Analyze", "Analizar")).click();
        harness.run_steps(3);
        let request = harness.state().1.as_ref().expect("request");
        assert_eq!(request.reference, Some(DocId(3)));
    }

    #[test]
    fn dialog_passes_the_assemble_option() {
        let mut state = SequencingDialogState::new();
        state.open();
        state.library = LibraryKind::Shotgun;
        state.assemble = true;
        state.add_single_files(vec!["a.fastq".into()]);
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(900.0, 700.0))
            .with_accessibility_check(false)
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui_state(
                |ui, (state, request): &mut (SequencingDialogState, Option<SequencingRequest>)| {
                    if let Some(new) = show(ui.ctx(), state, &[]) {
                        *request = Some(new);
                    }
                },
                (state, None),
            );
        harness.run_steps(5);
        use egui_kittest::kittest::Queryable as _;
        harness.get_by_label(tr!("Analyze", "Analizar")).click();
        harness.run_steps(3);
        assert!(
            harness
                .state()
                .1
                .as_ref()
                .expect("request")
                .options
                .assemble
        );
    }

    #[test]
    fn closed_reference_falls_back_to_none() {
        let mut state = SequencingDialogState::new();
        state.reference = Some(DocId(3));
        state.forget_closed_reference(&docs());
        assert_eq!(state.reference, Some(DocId(3)));
        // A protein is not a valid reference either.
        state.reference = Some(DocId(2));
        state.forget_closed_reference(&docs());
        assert_eq!(state.reference, None);
        state.reference = Some(DocId(3));
        state.forget_closed_reference(&docs()[..1]);
        assert_eq!(state.reference, None);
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
