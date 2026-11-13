//! Alignment configuration dialog (modal).

use crate::analysis::alignment::{AlignmentConfig, AlignmentMode, SubstitutionMatrix};
use crate::model::SeqKind;
use crate::ui::theme::{palette, spacing};
use eframe::egui::{self, FontId, RichText, Ui};

/// Estado del diálogo de alineamiento.
#[derive(Default)]
pub struct AlignmentDialogState {
    /// Si el diálogo está abierto.
    pub open: bool,
    /// Índice de la pestaña para query (None = secuencia manual).
    pub query_doc: Option<usize>,
    /// Índice de la pestaña para target (None = secuencia manual).
    pub target_doc: Option<usize>,
    /// Secuencia query manual.
    pub query_manual: String,
    /// Secuencia target manual.
    pub target_manual: String,
    /// Rango query (inicio, fin) 1-based.
    pub query_range: (usize, usize),
    /// Rango target (inicio, fin) 1-based.
    pub target_range: (usize, usize),
    /// Configuración de alineamiento.
    pub config: AlignmentConfig,
    /// Modo: 0 = pairwise, 1 = multiple (futuro).
    pub mode: usize,
    /// Usar secuencia pegada en lugar de documento.
    pub use_manual_query: bool,
    pub use_manual_target: bool,
    /// Tipo de secuencia para auto-selección de matriz.
    pub seq_type: SeqType,
    /// Acción resultado: Some(Alignment) si se pulsó Align, None si Cancel.
    pub result: Option<DialogResult>,
}

/// Tipo de secuencia para auto-selección de matriz.
#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub enum SeqType {
    #[default]
    Nucleotides,
    AminoAcids,
}

impl SeqType {
    fn label(self) -> &'static str {
        match self {
            SeqType::Nucleotides => "Nucleotides",
            SeqType::AminoAcids => "Amino Acids",
        }
    }
}

/// Resultado del diálogo.
pub struct DialogResult {
    pub query: String,
    pub target: String,
    pub config: AlignmentConfig,
}

impl AlignmentDialogState {
    pub fn new() -> Self {
        let mut s = Self::default();
        s.config = AlignmentConfig::default();
        s.query_range = (1, 1);
        s.target_range = (1, 1);
        s
    }

    /// Abre el diálogo reiniciando estado.
    pub fn open(&mut self) {
        self.open = true;
        self.query_doc = None;
        self.target_doc = None;
        self.query_manual.clear();
        self.target_manual.clear();
        self.query_range = (1, 1);
        self.target_range = (1, 1);
        self.config = AlignmentConfig::default();
        self.mode = 0;
        self.use_manual_query = false;
        self.use_manual_target = false;
        self.seq_type = SeqType::Nucleotides;
        self.result = None;
    }

    /// Cierra el diálogo.
    pub fn close(&mut self) {
        self.open = false;
    }
}

/// Muestra el diálogo modal de alineamiento.
/// Devuelve Some(DialogResult) si se pulsó Align, None si Cancel o no abierto.
pub fn show(
    ctx: &egui::Context,
    state: &mut AlignmentDialogState,
    seq_doc_infos: &[(usize, String, String, SeqKind)],
) -> Option<DialogResult> {
    if !state.open {
        return None;
    }

    let mut result = None;

    let modal = egui::Modal::new(egui::Id::NULL.with("alignment_dialog"))
        .show(ctx, |ui| {
            ui.set_width(540.0);
            ui.set_min_height(480.0);

            // Title bar area
            ui.vertical_centered(|ui| {
                ui.add_space(spacing::SP_XS);
                ui.heading("Align Sequences");
                ui.add_space(spacing::SP_XS);
            });
            ui.separator();
            ui.add_space(spacing::SP_SM);

            match state.mode {
                0 => show_pairwise(ui, state, seq_doc_infos),
                _ => show_multiple_placeholder(ui),
            }

            ui.add_space(spacing::SP_MD);
            ui.separator();
            ui.add_space(spacing::SP_SM);

            // Action bar - primary action first (right_to_left)
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let can_align = can_run_alignment(state, seq_doc_infos);
                if ui.add_enabled(can_align, egui::Button::new("Align")).clicked() {
                    if let Some(res) = collect_alignment_result(state, seq_doc_infos) {
                        result = Some(res);
                        state.close();
                    }
                }
                ui.add_space(spacing::SP_SM);
                if ui.button("Cancel").clicked() {
                    state.close();
                }
            });
        });

    if modal.should_close() && state.open {
        state.close();
    }

    result.take()
}

fn can_run_alignment(state: &AlignmentDialogState, _seq_doc_infos: &[(usize, String, String, SeqKind)]) -> bool {
    let has_query = if state.use_manual_query {
        !state.query_manual.trim().is_empty()
    } else {
        state.query_doc.is_some()
    };
    let has_target = if state.use_manual_target {
        !state.target_manual.trim().is_empty()
    } else {
        state.target_doc.is_some()
    };
    has_query && has_target
}

fn collect_alignment_result(
    state: &AlignmentDialogState,
    seq_doc_infos: &[(usize, String, String, SeqKind)],
) -> Option<DialogResult> {
    let query = get_query_sequence(state, seq_doc_infos)?;
    let target = get_target_sequence(state, seq_doc_infos)?;

    if query.is_empty() || target.is_empty() {
        return None;
    }

    // Auto-detect protein vs DNA for matrix if "Auto" selected
    let mut config = state.config;
    if config.matrix == SubstitutionMatrix::AUTO {
        let is_protein = is_protein_sequence(&query) || is_protein_sequence(&target);
        config.matrix = if is_protein {
            SubstitutionMatrix::BLOSUM62_SIMPLE
        } else {
            SubstitutionMatrix::NUC_4_4
        };
    }

    Some(DialogResult { query, target, config })
}

fn is_protein_sequence(seq: &str) -> bool {
    seq.chars().any(|c| matches!(c.to_ascii_uppercase(), 'B' | 'D' | 'E' | 'F' | 'H' | 'I' | 'K' | 'L' | 'M' | 'N' | 'O' | 'P' | 'Q' | 'R' | 'S' | 'U' | 'V' | 'W' | 'Y' | 'Z'))
}

fn get_query_sequence(
    state: &AlignmentDialogState,
    seq_doc_infos: &[(usize, String, String, SeqKind)],
) -> Option<String> {
    if state.use_manual_query {
        Some(state.query_manual.trim().to_uppercase())
    } else if let Some(idx) = state.query_doc {
        seq_doc_infos
            .iter()
            .find(|(i, _, _, _)| *i == idx)
            .map(|(_, _, residues, _)| {
                let start = state.query_range.0.saturating_sub(1);
                let end = state.query_range.1.min(residues.len());
                residues[start..end].to_owned()
            })
    } else {
        None
    }
}

fn get_target_sequence(
    state: &AlignmentDialogState,
    seq_doc_infos: &[(usize, String, String, SeqKind)],
) -> Option<String> {
    if state.use_manual_target {
        Some(state.target_manual.trim().to_uppercase())
    } else if let Some(idx) = state.target_doc {
        seq_doc_infos
            .iter()
            .find(|(i, _, _, _)| *i == idx)
            .map(|(_, _, residues, _)| {
                let start = state.target_range.0.saturating_sub(1);
                let end = state.target_range.1.min(residues.len());
                residues[start..end].to_owned()
            })
    } else {
        None
    }
}

fn show_pairwise(
    ui: &mut Ui,
    state: &mut AlignmentDialogState,
    seq_doc_infos: &[(usize, String, String, SeqKind)],
) {
    let _p = palette(ui);

    // Lista de documentos de secuencia (índice de pestaña, nombre)
    let seq_docs: Vec<(usize, &str)> = seq_doc_infos
        .iter()
        .map(|(i, name, _len, _kind)| (*i, name.as_str()))
        .collect();

    // --- Query Section ---
    ui.strong("Query Sequence");
    ui.add_space(spacing::SP_XS);

    // Document selector or paste option
    ui.horizontal(|ui| {
        ui.checkbox(&mut state.use_manual_query, "Paste sequence manually");
        if state.use_manual_query {
            state.query_doc = None;
        }
    });
    ui.add_space(spacing::SP_XS);

    if state.use_manual_query {
        ui.add(
            egui::TextEdit::multiline(&mut state.query_manual)
                .desired_width(f32::INFINITY)
                .desired_rows(4)
                .font(FontId::monospace(12.0))
                .hint_text("Paste query sequence (ACGT...)"),
        );
    } else {
        // Document selector with range
        egui::Grid::new("alignment_query_grid")
            .num_columns(2)
            .spacing([spacing::SP_MD as f32, spacing::SP_SM as f32])
            .show(ui, |ui| {
                // Document
                ui.label("Document:");
                egui::ComboBox::from_id_salt("alignment_query_doc")
                    .selected_text(
                        state
                            .query_doc
                            .and_then(|i| seq_docs.iter().find(|(j, _)| *j == i).map(|(_, n)| *n))
                            .unwrap_or("Select document…"),
                    )
                    .show_ui(ui, |ui| {
                        for (i, name) in &seq_docs {
                            ui.selectable_value(&mut state.query_doc, Some(*i), *name);
                        }
                    });
                ui.end_row();

                // Range (only show if document selected)
                if let Some(idx) = state.query_doc {
                    if let Some((_, _name, residues, kind)) = seq_doc_infos.iter().find(|(i, _, _, _)| *i == idx) {
                        let len = residues.len();
                        ui.label("Length:");
                        ui.label(format!("{} {}", len, kind.unit()));
                        ui.end_row();

                        ui.label("Range (1-based):");
                        ui.horizontal(|ui| {
                            ui.add(egui::DragValue::new(&mut state.query_range.0).range(1..=len.max(1)).speed(1));
                            ui.label("..");
                            ui.add(egui::DragValue::new(&mut state.query_range.1).range(1..=len.max(1)).speed(1));
                            if ui.small_button("Full").clicked() {
                                state.query_range = (1, len.max(1));
                            }
                        });
                        ui.end_row();
                    }
                }
            });
    }

    ui.add_space(spacing::SP_MD);
    ui.separator();
    ui.add_space(spacing::SP_SM);

    // --- Target Section ---
    ui.strong("Target Sequence");
    ui.add_space(spacing::SP_XS);

    ui.horizontal(|ui| {
        ui.checkbox(&mut state.use_manual_target, "Paste sequence manually");
        if state.use_manual_target {
            state.target_doc = None;
        }
    });
    ui.add_space(spacing::SP_XS);

    if state.use_manual_target {
        ui.add(
            egui::TextEdit::multiline(&mut state.target_manual)
                .desired_width(f32::INFINITY)
                .desired_rows(4)
                .font(FontId::monospace(12.0))
                .hint_text("Paste target sequence (ACGT...)"),
        );
    } else {
        egui::Grid::new("alignment_target_grid")
            .num_columns(2)
            .spacing([spacing::SP_MD as f32, spacing::SP_SM as f32])
            .show(ui, |ui| {
                ui.label("Document:");
                egui::ComboBox::from_id_salt("alignment_target_doc")
                    .selected_text(
                        state
                            .target_doc
                            .and_then(|i| seq_docs.iter().find(|(j, _)| *j == i).map(|(_, n)| *n))
                            .unwrap_or("Select document…"),
                    )
                    .show_ui(ui, |ui| {
                        for (i, name) in &seq_docs {
                            ui.selectable_value(&mut state.target_doc, Some(*i), *name);
                        }
                    });
                ui.end_row();

                if let Some(idx) = state.target_doc {
                    if let Some((_, _name, residues, kind)) = seq_doc_infos.iter().find(|(i, _, _, _)| *i == idx) {
                        let len = residues.len();
                        ui.label("Length:");
                        ui.label(format!("{} {}", len, kind.unit()));
                        ui.end_row();

                        ui.label("Range (1-based):");
                        ui.horizontal(|ui| {
                            ui.add(egui::DragValue::new(&mut state.target_range.0).range(1..=len.max(1)).speed(1));
                            ui.label("..");
                            ui.add(egui::DragValue::new(&mut state.target_range.1).range(1..=len.max(1)).speed(1));
                            if ui.small_button("Full").clicked() {
                                state.target_range = (1, len.max(1));
                            }
                        });
                        ui.end_row();
                    }
                }
            });
    }

    ui.add_space(spacing::SP_MD);
    ui.separator();
    ui.add_space(spacing::SP_SM);

    // --- Parameters Section ---
    ui.strong("Alignment Parameters");
    ui.add_space(spacing::SP_XS);

    egui::Grid::new("alignment_params_grid")
        .num_columns(2)
        .spacing([spacing::SP_MD as f32, spacing::SP_SM as f32])
        .show(ui, |ui| {
            // Sequence type (for auto matrix selection)
            ui.label("Sequence type:");
            egui::ComboBox::from_id_salt("alignment_seq_type")
                .selected_text(state.seq_type.label())
                .show_ui(ui, |ui| {
                    ui.selectable_value(&mut state.seq_type, SeqType::Nucleotides, "Nucleotides");
                    ui.selectable_value(&mut state.seq_type, SeqType::AminoAcids, "Amino Acids");
                });
            ui.end_row();

            // Algorithm
            ui.label("Algorithm:");
            egui::ComboBox::from_id_salt("alignment_algorithm")
                .selected_text(match state.config.mode {
                    AlignmentMode::Global => "Global (Needleman-Wunsch)",
                    AlignmentMode::Local => "Local (Smith-Waterman)",
                })
                .show_ui(ui, |ui| {
                    ui.selectable_value(&mut state.config.mode, AlignmentMode::Global, "Global (Needleman-Wunsch)");
                    ui.selectable_value(&mut state.config.mode, AlignmentMode::Local, "Local (Smith-Waterman)");
                });
            ui.end_row();

            // Matrix
            ui.label("Substitution matrix:");
            let matrix_name = matrix_display_name(state.config.matrix);
            egui::ComboBox::from_id_salt("alignment_matrix")
                .selected_text(matrix_name)
                .show_ui(ui, |ui| {
                    ui.selectable_value(&mut state.config.matrix, SubstitutionMatrix::AUTO, "Auto (from sequence type)");
                    ui.selectable_value(&mut state.config.matrix, SubstitutionMatrix::NUC_4_4, "NUC.4.4 (DNA)");
                    ui.selectable_value(&mut state.config.matrix, SubstitutionMatrix::DNA_SIMPLE, "DNA Simple (match=1, mismatch=-1)");
                    ui.selectable_value(&mut state.config.matrix, SubstitutionMatrix::BLOSUM62_SIMPLE, "BLOSUM62-like (Protein)");
                });
            ui.end_row();

            // Gap penalties
            ui.label("Gap open penalty:");
            ui.add(egui::DragValue::new(&mut state.config.gap_open).range(1..=50).speed(1).suffix(""));
            ui.end_row();

            ui.label("Gap extend penalty:");
            ui.add(egui::DragValue::new(&mut state.config.gap_extend).range(1..=10).speed(1).suffix(""));
            ui.end_row();
        });
}

fn show_multiple_placeholder(ui: &mut Ui) {
    let p = palette(ui);
    ui.weak("Multiple sequence alignment coming soon...");
    ui.add_space(spacing::SP_MD);
    ui.label(RichText::new("Features planned:").color(p.fg_muted));
    ui.label("• Progressive alignment with guide tree");
    ui.label("• Consensus sequence");
    ui.label("• Conservation histogram");
    ui.label("• Phylogenetic tree (Neighbor-Joining)");
    ui.label("• Export: FASTA, Clustal, PHYLIP, Newick");
}

fn matrix_display_name(matrix: SubstitutionMatrix) -> &'static str {
    if matrix == SubstitutionMatrix::AUTO {
        "Auto"
    } else if matrix == SubstitutionMatrix::NUC_4_4 {
        "NUC.4.4 (DNA)"
    } else if matrix == SubstitutionMatrix::DNA_SIMPLE {
        "DNA Simple (1/-1)"
    } else if matrix == SubstitutionMatrix::BLOSUM62_SIMPLE {
        "BLOSUM62-like (Protein)"
    } else {
        "Custom"
    }
}