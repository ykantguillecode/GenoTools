//! Pestaña Alignment: alineamiento par a par y múltiple.

use crate::analysis::alignment::{Alignment, AlignmentConfig, AlignmentMode, SubstitutionMatrix, align_pairwise};
use crate::model::{DocumentData, SeqKind};
use crate::ui::theme::{palette, spacing};
use crate::ui::seqview::{DocumentDerived, SeqViewState};
use eframe::egui::{self, FontId, RichText, Ui};

/// Estado de la pestaña de alineamiento.
#[derive(Default)]
pub struct AlignmentState {
    /// Documento índice para query (None = secuencia pegada).
    pub query_doc: Option<usize>,
    /// Documento índice para target (None = secuencia pegada).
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
    /// Último alineamiento calculado.
    pub last_alignment: Option<Alignment>,
    /// Modo: 0 = pairwise, 1 = multiple (futuro).
    pub mode: usize,
}

impl AlignmentState {
    fn new() -> Self {
        Self::default()
    }
}

/// Muestra la pestaña de alineamiento.
pub fn show(
    ui: &mut Ui,
    data: &mut DocumentData,
    view: &mut SeqViewState,
    _derived: &mut DocumentDerived,
    _marks: &crate::search::Marks,
    seq_doc_infos: &[(usize, String, String, SeqKind)],
) {
    // Inicializar estado si no existe
    view.alignment_state.get_or_insert_with(AlignmentState::new);

    ui.add_space(spacing::SP_MD);

    // Selector de modo
    ui.horizontal(|ui| {
        ui.strong("Alignment");
        ui.separator();
        if let Some(state) = &mut view.alignment_state {
            ui.selectable_value(&mut state.mode, 0, "Pairwise");
            ui.selectable_value(&mut state.mode, 1, "Multiple (planned)");
        }
    });

    ui.add_space(spacing::SP_SM);
    ui.separator();
    ui.add_space(spacing::SP_SM);

    // Need to borrow view mutably for pairwise, but also need to check state
    if let Some(state) = &mut view.alignment_state {
        match state.mode {
            0 => {
                show_pairwise(ui, state, data, seq_doc_infos);
            }
            1 => show_multiple_placeholder(ui),
            _ => show_multiple_placeholder(ui),
        }
    }

    // Mostrar resultado si existe - use separate borrow
    if let Some(state) = &view.alignment_state {
        if let Some(alignment) = &state.last_alignment {
            ui.add_space(spacing::SP_MD);
            ui.separator();
            ui.add_space(spacing::SP_SM);
            show_alignment_result(ui, alignment);
        }
    }
}

fn show_pairwise(
    ui: &mut Ui,
    state: &mut AlignmentState,
    data: &mut DocumentData,
    seq_doc_infos: &[(usize, String, String, SeqKind)],
) {
    let p = palette(ui);

    // Obtener lista de documentos de secuencia
    let seq_docs: Vec<(usize, &str)> = seq_doc_infos
        .iter()
        .map(|(i, name, _len, _kind)| (*i, name.as_str()))
        .collect();

    ui.horizontal(|ui| {
        ui.label(RichText::new("Query").strong().color(p.fg));
        egui::ComboBox::from_id_salt("alignment_query_doc")
            .selected_text(
                state
                    .query_doc
                    .and_then(|i| seq_docs.iter().find(|(j, _)| *j == i).map(|(_, n)| *n))
                    .unwrap_or("Manual / Paste"),
            )
            .show_ui(ui, |ui| {
                ui.selectable_value(&mut state.query_doc, None, "Manual / Paste");
                for (i, name) in &seq_docs {
                    ui.selectable_value(&mut state.query_doc, Some(*i), *name);
                }
            });
    });

    if state.query_doc.is_none() {
        ui.horizontal(|ui| {
            ui.label("Paste sequence:");
            ui.add(
                egui::TextEdit::multiline(&mut state.query_manual)
                    .desired_width(400.0)
                    .desired_rows(3)
                    .font(FontId::monospace(12.0))
                    .hint_text("ACGT..."),
            );
        });
    } else if let Some(idx) = state.query_doc {
        if let Some((_, _name, residues, kind)) = seq_doc_infos.iter().find(|(i, _, _, _)| *i == idx) {
            let len = residues.len();
            ui.horizontal(|ui| {
                ui.label(format!("Length: {} {}", len, kind.unit()));
                ui.separator();
                ui.label("Range (1-based):");
                ui.add(egui::DragValue::new(&mut state.query_range.0).range(1..=len.max(1)).speed(1));
                ui.label("..");
                ui.add(egui::DragValue::new(&mut state.query_range.1).range(1..=len.max(1)).speed(1));
                if ui.button("Full").clicked() {
                    state.query_range = (1, len.max(1));
                }
            });
        }
    }

    ui.add_space(spacing::SP_SM);

    ui.horizontal(|ui| {
        ui.label(RichText::new("Target").strong().color(p.fg));
        egui::ComboBox::from_id_salt("alignment_target_doc")
            .selected_text(
                state
                    .target_doc
                    .and_then(|i| seq_docs.iter().find(|(j, _)| *j == i).map(|(_, n)| *n))
                    .unwrap_or("Manual / Paste"),
            )
            .show_ui(ui, |ui| {
                ui.selectable_value(&mut state.target_doc, None, "Manual / Paste");
                for (i, name) in &seq_docs {
                    ui.selectable_value(&mut state.target_doc, Some(*i), *name);
                }
            });
    });

    if state.target_doc.is_none() {
        ui.horizontal(|ui| {
            ui.label("Paste sequence:");
            ui.add(
                egui::TextEdit::multiline(&mut state.target_manual)
                    .desired_width(400.0)
                    .desired_rows(3)
                    .font(FontId::monospace(12.0))
                    .hint_text("ACGT..."),
            );
        });
    } else if let Some(idx) = state.target_doc {
        if let Some((_, _name, residues, kind)) = seq_doc_infos.iter().find(|(i, _, _, _)| *i == idx) {
            let len = residues.len();
            ui.horizontal(|ui| {
                ui.label(format!("Length: {} {}", len, kind.unit()));
                ui.separator();
                ui.label("Range (1-based):");
                ui.add(egui::DragValue::new(&mut state.target_range.0).range(1..=len.max(1)).speed(1));
                ui.label("..");
                ui.add(egui::DragValue::new(&mut state.target_range.1).range(1..=len.max(1)).speed(1));
                if ui.button("Full").clicked() {
                    state.target_range = (1, len.max(1));
                }
            });
        }
    }

    ui.add_space(spacing::SP_MD);
    ui.separator();
    ui.add_space(spacing::SP_SM);

    // Configuración de alineamiento
    ui.strong("Parameters");
    ui.add_space(spacing::SP_XS);

    ui.horizontal(|ui| {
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
    });

    ui.horizontal(|ui| {
        ui.label("Matrix:");
        let matrix_name = match (
            state.config.matrix.match_score,
            state.config.matrix.mismatch_score,
        ) {
            (5, -4) => "NUC.4.4 (DNA)",
            (1, -1) => "DNA Simple",
            (4, -3) => "BLOSUM62-like (Protein)",
            _ => "Custom",
        };
        egui::ComboBox::from_id_salt("alignment_matrix")
            .selected_text(matrix_name)
            .show_ui(ui, |ui| {
                ui.selectable_value(&mut state.config.matrix, SubstitutionMatrix::NUC_4_4, "NUC.4.4 (DNA)");
                ui.selectable_value(&mut state.config.matrix, SubstitutionMatrix::DNA_SIMPLE, "DNA Simple (1/-1)");
                ui.selectable_value(&mut state.config.matrix, SubstitutionMatrix::BLOSUM62_SIMPLE, "BLOSUM62-like (Protein)");
            });
    });

    ui.horizontal(|ui| {
        ui.label("Gap open:");
        ui.add(egui::DragValue::new(&mut state.config.gap_open).range(1..=50).speed(1));
        ui.label("Gap extend:");
        ui.add(egui::DragValue::new(&mut state.config.gap_extend).range(1..=10).speed(1));
    });

    ui.add_space(spacing::SP_MD);

    // Botón de ejecutar
    ui.horizontal(|ui| {
        let can_run = (state.query_doc.is_some() || !state.query_manual.trim().is_empty())
            && (state.target_doc.is_some() || !state.target_manual.trim().is_empty());

        if ui.add_enabled(can_run, egui::Button::new("Run Alignment")).clicked() {
            run_alignment(state, data, seq_doc_infos);
        }

        if state.last_alignment.is_some() {
            ui.separator();
            if ui.button("Save as Feature").clicked() {
                save_as_feature(state, data);
            }
            if ui.button("Export (FASTA)").clicked() {
                export_alignment(ui, state);
            }
            if ui.button("Export (Clustal)").clicked() {
                export_clustal(ui, state);
            }
        }
    });
}

fn get_query_sequence(
    state: &AlignmentState,
    _data: &DocumentData,
    seq_doc_infos: &[(usize, String, String, SeqKind)],
) -> String {
    if let Some(idx) = state.query_doc {
        if let Some((_, _name, residues, _kind)) = seq_doc_infos.iter().find(|(i, _, _, _)| *i == idx) {
            let start = state.query_range.0.saturating_sub(1);
            let end = state.query_range.1.min(residues.len());
            return residues[start..end].to_owned();
        }
    }
    state.query_manual.trim().to_uppercase()
}

fn get_target_sequence(
    state: &AlignmentState,
    _data: &DocumentData,
    seq_doc_infos: &[(usize, String, String, SeqKind)],
) -> String {
    if let Some(idx) = state.target_doc {
        if let Some((_, _name, residues, _kind)) = seq_doc_infos.iter().find(|(i, _, _, _)| *i == idx) {
            let start = state.target_range.0.saturating_sub(1);
            let end = state.target_range.1.min(residues.len());
            return residues[start..end].to_owned();
        }
    }
    state.target_manual.trim().to_uppercase()
}

fn run_alignment(
    state: &mut AlignmentState,
    data: &DocumentData,
    seq_doc_infos: &[(usize, String, String, SeqKind)],
) {
    let query = get_query_sequence(state, data, seq_doc_infos);
    let target = get_target_sequence(state, data, seq_doc_infos);

    if query.is_empty() || target.is_empty() {
        return;
    }

    // Auto-detect protein vs DNA for matrix
    let is_protein = data.sequence.kind == SeqKind::Protein
        || query.chars().any(|c| "BDEFHIJKLMNOPQRSUVWXYZ".contains(c.to_ascii_uppercase()))
        || target.chars().any(|c| "BDEFHIJKLMNOPQRSUVWXYZ".contains(c.to_ascii_uppercase()));

    if is_protein && state.config.matrix == SubstitutionMatrix::NUC_4_4 {
        state.config.matrix = SubstitutionMatrix::BLOSUM62_SIMPLE;
    }

    let alignment = align_pairwise(&query, &target, &state.config);
    state.last_alignment = Some(alignment);
}

fn save_as_feature(state: &AlignmentState, data: &mut DocumentData) {
    if let Some(alignment) = &state.last_alignment {
        // Crear feature en la secuencia actual basada en el alineamiento
        let feature = crate::model::Feature {
            name: format!("Alignment: {}", alignment.target),
            kind: "alignment".to_owned(),
            strand: crate::model::Strand::Forward,
            ranges: crate::model::single_range(alignment.query_start..alignment.query_end),
            qualifiers: vec![
                ("target".to_owned(), alignment.target.clone()),
                ("identity".to_owned(), format!("{:.1}%", alignment.identity)),
                ("score".to_owned(), alignment.score.to_string()),
            ],
        };
        data.sequence.features.push(feature);
    }
}

fn export_alignment(ui: &mut Ui, state: &AlignmentState) {
    if let Some(alignment) = &state.last_alignment {
        let output = format!(
            ">query\n{}\n>target\n{}\n",
            alignment.query_aligned, alignment.target_aligned
        );
        ui.ctx().copy_text(output);
    }
}

fn export_clustal(ui: &mut Ui, state: &AlignmentState) {
    if let Some(alignment) = &state.last_alignment {
        let output = format!(
            "CLUSTAL W (1.83) alignment\n\nquery         {}\ntarget        {}\n\n",
            alignment.query_aligned, alignment.target_aligned
        );
        ui.ctx().copy_text(output);
    }
}

fn show_alignment_result(ui: &mut Ui, alignment: &Alignment) {
    let p = palette(ui);

    ui.strong("Alignment Result");
    ui.add_space(spacing::SP_XS);

    ui.horizontal_wrapped(|ui| {
        ui.label(format!("Score: {}", alignment.score));
        ui.separator();
        ui.label(format!("Identity: {:.1}%", alignment.identity));
        ui.separator();
        ui.label(format!("Length: {} bp", alignment.aligned_len()));
        ui.separator();
        ui.label(format!("Matches: {} | Mismatches: {} | Gaps: {}",
            alignment.matches(), alignment.mismatches(), alignment.gaps()));
    });

    ui.add_space(spacing::SP_SM);

    // Mostrar alineamiento en bloques
    let font = FontId::monospace(12.0);
    let block_size = 60;
    let query_aligned = alignment.query_aligned.as_bytes();
    let target_aligned = alignment.target_aligned.as_bytes();
    let midline = alignment.midline.as_bytes();

    let total = query_aligned.len();
    let n_blocks = total.div_ceil(block_size);

    egui::ScrollArea::horizontal().show(ui, |ui| {
        egui::Frame::new()
            .fill(p.surface)
            .stroke(egui::Stroke::new(1.0, p.border))
            .inner_margin(spacing::SP_SM as f32)
            .show(ui, |ui| {
                for block in 0..n_blocks {
                    let start = block * block_size;
                    let end = (start + block_size).min(total);

                    ui.horizontal(|ui| {
                        ui.add_space(spacing::SP_MD as f32);
                        ui.label(RichText::new(format!("{:>6}", start + 1)).font(font.clone()).color(p.fg_muted));
                        ui.add_space(spacing::SP_SM as f32);
                    });

                    // Query line
                    ui.horizontal(|ui| {
                        ui.add_space(spacing::SP_MD as f32);
                        ui.label(RichText::new("Query").strong().font(font.clone()).color(p.accent));
                        ui.add_space(spacing::SP_SM as f32);
                        let segment = std::str::from_utf8(&query_aligned[start..end]).unwrap();
                        ui.label(RichText::new(segment).font(font.clone()).color(p.fg));
                    });

                    // Midline
                    ui.horizontal(|ui| {
                        ui.add_space(spacing::SP_MD as f32);
                        ui.add_space(spacing::SP_SM as f32 * 7.0); // "Query   "
                        let segment = std::str::from_utf8(&midline[start..end]).unwrap();
                        ui.label(RichText::new(segment).font(font.clone()).color(p.fg_muted));
                    });

                    // Target line
                    ui.horizontal(|ui| {
                        ui.add_space(spacing::SP_MD as f32);
                        ui.label(RichText::new("Target").strong().font(font.clone()).color(p.accent));
                        ui.add_space(spacing::SP_SM as f32);
                        let segment = std::str::from_utf8(&target_aligned[start..end]).unwrap();
                        ui.label(RichText::new(segment).font(font.clone()).color(p.fg));
                    });

                    ui.add_space(spacing::SP_SM);
                }
            });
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