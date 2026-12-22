//! Alignment configuration dialog (modal).

use crate::analysis::alignment::{AlignmentConfig, AlignmentMode, SubstitutionMatrix};
use crate::analysis::external_align::{ALIGNERS, Aligner, found_in_path};
use crate::analysis::msa::MsaInput;
use crate::model::SeqKind;
use crate::ui::seqview::DocId;
use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame::{self, WindowFrame};
use eframe::egui::{self, FontId, Ui};

/// Estado del diálogo de alineamiento.
#[derive(Default)]
pub struct AlignmentDialogState {
    /// Si el diálogo está abierto.
    pub open: bool,
    /// Documento para query (None = secuencia manual).
    pub query_doc: Option<DocId>,
    /// Documento para target (None = secuencia manual).
    pub target_doc: Option<DocId>,
    /// Secuencia query manual.
    pub query_manual: String,
    /// Etiqueta de la secuencia query manual, si procede de una feature.
    pub manual_query_name: Option<String>,
    /// Secuencia target manual.
    pub target_manual: String,
    /// Rango query (inicio, fin) 1-based.
    pub query_range: (usize, usize),
    /// Rango target (inicio, fin) 1-based.
    pub target_range: (usize, usize),
    /// Configuración de alineamiento.
    pub config: AlignmentConfig,
    /// Selección de matriz; Auto se resuelve con el tipo de secuencia.
    pub matrix_choice: MatrixChoice,
    /// Modo: 0 = pairwise, 1 = multiple.
    pub mode: usize,
    /// Documentos seleccionados para el MSA.
    pub msa_docs: Vec<DocId>,
    /// Secuencias manuales para el MSA, en formato FASTA o una por línea.
    pub msa_manual: String,
    /// Usar secuencia pegada en lugar de documento.
    pub use_manual_query: bool,
    pub use_manual_target: bool,
    /// Tipo de secuencia para auto-selección de matriz.
    pub seq_type: SeqType,
    /// Motor del MSA: índice en `ALIGNERS`; None = integrado.
    pub engine: Option<usize>,
    /// Qué alineadores hay en el PATH (calculado al abrir el diálogo).
    pub engines_found: [bool; ALIGNERS.len()],
}

/// Tipo de secuencia para auto-selección de matriz.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum SeqType {
    #[default]
    Nucleotides,
    AminoAcids,
}

/// Elección de matriz en la interfaz.
///
/// `AUTO` no puede representarse como una `SubstitutionMatrix` porque
/// comparte los mismos valores que NUC.4.4; esta elección separa ambas cosas.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum MatrixChoice {
    #[default]
    Auto,
    Nuc44,
    DnaSimple,
    Blosum62,
    Blosum62Full,
}

impl MatrixChoice {
    pub fn label(self) -> &'static str {
        match self {
            Self::Auto => tr!("Automatic (by sequence type)", "Automática (según el tipo)"),
            Self::Nuc44 => tr!("NUC.4.4 (DNA)", "NUC.4.4 (ADN)"),
            Self::DnaSimple => tr!(
                "Simple DNA (match=1, mismatch=-1)",
                "ADN simple (coincidencia=1, desapareamiento=-1)"
            ),
            Self::Blosum62 => tr!(
                "BLOSUM62-like (protein; match/mismatch only)",
                "BLOSUM62-like (proteína; solo coincidencia/desapareamiento)"
            ),
            Self::Blosum62Full => tr!(
                "Full BLOSUM62 (protein, all substitutions)",
                "BLOSUM62 completa (proteína, todas las sustituciones)"
            ),
        }
    }

    pub fn is_compatible(self, seq_type: SeqType) -> bool {
        match seq_type {
            SeqType::Nucleotides => matches!(self, Self::Auto | Self::Nuc44 | Self::DnaSimple),
            SeqType::AminoAcids => matches!(self, Self::Auto | Self::Blosum62 | Self::Blosum62Full),
        }
    }

    pub fn matrix(self, seq_type: SeqType) -> SubstitutionMatrix {
        match self {
            Self::Auto => match seq_type {
                SeqType::Nucleotides => SubstitutionMatrix::NUC_4_4,
                SeqType::AminoAcids => SubstitutionMatrix::BLOSUM62_FULL,
            },
            Self::Nuc44 => SubstitutionMatrix::NUC_4_4,
            Self::DnaSimple => SubstitutionMatrix::DNA_SIMPLE,
            Self::Blosum62 => SubstitutionMatrix::BLOSUM62_SIMPLE,
            Self::Blosum62Full => SubstitutionMatrix::BLOSUM62_FULL,
        }
    }
}

impl SeqType {
    fn label(self) -> &'static str {
        match self {
            SeqType::Nucleotides => tr!("Nucleotides", "Nucleótidos"),
            SeqType::AminoAcids => tr!("Amino acids", "Aminoácidos"),
        }
    }
}

/// Entrada de un alineamiento pareado.
pub struct PairwiseRequest {
    pub query: String,
    pub target: String,
    pub config: AlignmentConfig,
    /// Desplazamiento 0-based del rango query dentro de su documento.
    pub query_offset: usize,
}

/// Entrada de un alineamiento múltiple.
pub struct MsaRequest {
    pub sequences: Vec<MsaInput>,
    pub config: AlignmentConfig,
    pub engine: Option<&'static Aligner>,
}

/// Resultado del diálogo.
pub enum DialogResult {
    Pairwise(PairwiseRequest),
    Multiple(MsaRequest),
}

impl AlignmentDialogState {
    pub fn new() -> Self {
        Self {
            config: AlignmentConfig::default(),
            matrix_choice: MatrixChoice::Auto,
            query_range: (1, 1),
            target_range: (1, 1),
            ..Self::default()
        }
    }

    /// Abre el diálogo reiniciando estado.
    pub fn open(&mut self) {
        self.open = true;
        self.query_doc = None;
        self.target_doc = None;
        self.query_manual.clear();
        self.manual_query_name = None;
        self.target_manual.clear();
        self.query_range = (1, 1);
        self.target_range = (1, 1);
        self.config = AlignmentConfig::default();
        self.matrix_choice = MatrixChoice::Auto;
        self.mode = 0;
        self.msa_docs.clear();
        self.msa_manual.clear();
        self.use_manual_query = false;
        self.use_manual_target = false;
        self.seq_type = SeqType::Nucleotides;
        self.engine = None;
        self.engines_found = ALIGNERS.map(|a| found_in_path(a.binary).is_some());
    }

    /// Abre el diálogo con una secuencia ya cargada como query.
    pub fn open_with_query(&mut self, name: &str, sequence: &str, kind: SeqKind) {
        self.open();
        self.use_manual_query = true;
        self.query_manual = sequence.to_owned();
        self.manual_query_name = Some(name.to_owned());
        self.seq_type = seq_type_for_kind(kind);
    }

    /// Cierra el diálogo.
    pub fn close(&mut self) {
        self.open = false;
    }

    /// Añade o quita un documento de la selección del MSA.
    fn set_msa_document(&mut self, index: DocId, selected: bool) {
        if selected {
            if !self.msa_docs.contains(&index) {
                self.msa_docs.push(index);
            }
        } else {
            self.msa_docs.retain(|candidate| *candidate != index);
        }
    }
}

/// Muestra el diálogo modal de alineamiento.
/// Devuelve Some(DialogResult) si se pulsó Align, None si Cancel o no abierto.
pub fn show(
    ctx: &egui::Context,
    state: &mut AlignmentDialogState,
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
) -> Option<DialogResult> {
    if !state.open {
        return None;
    }

    let mut result = None;

    let available = ctx.content_rect().size();
    let dialog_width = (available.x - 40.0).clamp(360.0, 540.0);
    let content_height = (available.y - 170.0).clamp(100.0, 420.0);

    let enter = window_frame::enter_is_free(ctx);

    let response = WindowFrame::show_modal(
        ctx,
        egui::Id::NULL.with("alignment_dialog"),
        tr!("Align sequences", "Alinear secuencias"),
        dialog_width,
        |ui| {
            ui.horizontal(|ui| {
                ui.selectable_value(&mut state.mode, 0, tr!("Pairwise", "Pareado"));
                ui.selectable_value(
                    &mut state.mode,
                    1,
                    tr!("Multiple sequences", "Múltiples secuencias"),
                );
            });
            ui.add_space(spacing::SP_SM);

            egui::ScrollArea::vertical()
                .max_height(content_height)
                .auto_shrink([false, true])
                .scroll_bar_visibility(egui::scroll_area::ScrollBarVisibility::AlwaysVisible)
                .show(ui, |ui| match state.mode {
                    0 => show_pairwise(ui, state, seq_doc_infos),
                    _ => show_multiple(ui, state, seq_doc_infos),
                });

            ui.add_space(spacing::SP_MD);
            ui.separator();
            ui.add_space(spacing::SP_SM);

            let can_align = can_run_alignment(state, seq_doc_infos);
            let reason = (!can_align).then_some(tr!(
                "Choose compatible sequences to align.",
                "Elige secuencias compatibles para alinear."
            ));
            let (clicked, secondary) = crate::ui::layout::action_bar(
                ui,
                tr!("Align", "Alinear"),
                reason,
                &[tr!("Cancel", "Cancelar")],
            );
            if (clicked || (enter && can_align))
                && let Some(res) = collect_alignment_result(state, seq_doc_infos)
            {
                result = Some(res);
                state.close();
            }
            if secondary.first().copied().unwrap_or(false) {
                state.close();
            }
        },
    );

    if response.close_requested && state.open {
        state.close();
    }

    result.take()
}

fn can_run_alignment(
    state: &AlignmentDialogState,
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
) -> bool {
    if state.mode == 1 {
        let inputs = msa_inputs(state, seq_doc_infos);
        return inputs.len() >= 2 && msa_inputs_are_compatible(&inputs);
    }

    if validate_sequence_types(state, seq_doc_infos).is_some()
        || selected_document_type_warning(state, seq_doc_infos).is_some()
    {
        return false;
    }

    let has_query = if state.use_manual_query {
        !state.query_manual.trim().is_empty()
    } else {
        state
            .query_doc
            .and_then(|idx| document_range(state.query_range, seq_doc_infos, idx))
            .is_some()
    };
    let has_target = if state.use_manual_target {
        !state.target_manual.trim().is_empty()
    } else {
        state
            .target_doc
            .and_then(|idx| document_range(state.target_range, seq_doc_infos, idx))
            .is_some()
    };
    has_query && has_target
}

fn collect_alignment_result(
    state: &AlignmentDialogState,
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
) -> Option<DialogResult> {
    if state.mode == 1 {
        let sequences = msa_inputs(state, seq_doc_infos);
        if sequences.len() < 2 || !msa_inputs_are_compatible(&sequences) {
            return None;
        }

        let mut config = state.config;
        config.mode = AlignmentMode::Global;
        config.matrix = effective_matrix_choice(state).matrix(state.seq_type);

        return Some(DialogResult::Multiple(MsaRequest {
            sequences,
            config,
            engine: state
                .engine
                .filter(|&i| state.engines_found[i] && ALIGNERS[i].importable())
                .map(|i| &ALIGNERS[i]),
        }));
    }

    if validate_sequence_types(state, seq_doc_infos).is_some()
        || selected_document_type_warning(state, seq_doc_infos).is_some()
    {
        return None;
    }

    let (query, query_offset) = get_query_sequence(state, seq_doc_infos)?;
    let (target, _target_offset) = get_target_sequence(state, seq_doc_infos)?;

    if query.is_empty() || target.is_empty() {
        return None;
    }

    let mut config = state.config;
    config.matrix = effective_matrix_choice(state).matrix(state.seq_type);

    Some(DialogResult::Pairwise(PairwiseRequest {
        query,
        target,
        config,
        query_offset,
    }))
}

fn msa_inputs(
    state: &AlignmentDialogState,
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
) -> Vec<MsaInput> {
    let mut inputs = Vec::new();

    for &idx in &state.msa_docs {
        if let Some((_, name, residues, kind)) = seq_doc_infos.iter().find(|(i, _, _, _)| *i == idx)
            && !residues.trim().is_empty()
        {
            inputs.push(MsaInput {
                name: name.clone(),
                sequence: residues.clone(),
                kind: *kind,
            });
        }
    }

    let manual_kind = match state.seq_type {
        SeqType::Nucleotides => SeqKind::Dna,
        SeqType::AminoAcids => SeqKind::Protein,
    };
    inputs.extend(parse_manual_sequences(&state.msa_manual, manual_kind));
    inputs
}

fn msa_inputs_are_compatible(inputs: &[MsaInput]) -> bool {
    inputs
        .first()
        .is_some_and(|first| inputs.iter().all(|input| input.kind == first.kind))
}

/// Accepts FASTA or a whitespace-separated list with one sequence per line.
fn parse_manual_sequences(text: &str, kind: SeqKind) -> Vec<MsaInput> {
    if !text.lines().any(|line| line.trim_start().starts_with('>')) {
        return text
            .lines()
            .filter_map(|line| {
                let sequence = line
                    .chars()
                    .filter(|ch| ch.is_ascii() && !ch.is_whitespace())
                    .collect::<String>()
                    .to_ascii_uppercase();
                (!sequence.is_empty()).then(|| MsaInput {
                    name: format!("Manual {}", 0),
                    sequence,
                    kind,
                })
            })
            .enumerate()
            .map(|(index, mut input)| {
                input.name = format!("Manual {}", index + 1);
                input
            })
            .collect();
    }

    let mut inputs = Vec::new();
    let mut current_name: Option<String> = None;
    let mut current_sequence = String::new();

    let flush = |inputs: &mut Vec<MsaInput>, name: &mut Option<String>, sequence: &mut String| {
        let cleaned = sequence
            .chars()
            .filter(|ch| ch.is_ascii() && !ch.is_whitespace())
            .collect::<String>()
            .to_ascii_uppercase();

        if !cleaned.is_empty() {
            let name = name
                .take()
                .unwrap_or_else(|| format!("Manual {}", inputs.len() + 1));
            inputs.push(MsaInput {
                name,
                sequence: cleaned,
                kind,
            });
        }

        sequence.clear();
    };

    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }

        if let Some(header) = line.strip_prefix('>') {
            flush(&mut inputs, &mut current_name, &mut current_sequence);
            let header = header.trim();
            current_name = Some(if header.is_empty() {
                format!("Manual {}", inputs.len() + 1)
            } else {
                header.to_owned()
            });
        } else {
            if current_name.is_none() {
                current_name = Some(format!("Manual {}", inputs.len() + 1));
            }
            current_sequence.push_str(line);
        }
    }

    flush(&mut inputs, &mut current_name, &mut current_sequence);
    inputs
}

/// Limita un rango 1-based al documento y devuelve coordenadas 0-based.
fn range_bounds(range: (usize, usize), len: usize) -> Option<(usize, usize)> {
    let start = range.0.checked_sub(1)?;
    let end = range.1.min(len);
    (start < end && start < len).then_some((start, end))
}

fn document_range(
    range: (usize, usize),
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
    idx: DocId,
) -> Option<(usize, usize)> {
    let (_, _, residues, _) = seq_doc_infos.iter().find(|(i, _, _, _)| *i == idx)?;
    range_bounds(range, residues.len())
}

/// Pasted text may carry non-ASCII symbols (e.g. 5′) that the aligner cannot slice.
fn manual_residues(text: &str) -> String {
    text.chars()
        .filter(char::is_ascii_alphabetic)
        .map(|c| c.to_ascii_uppercase())
        .collect()
}

fn get_query_sequence(
    state: &AlignmentDialogState,
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
) -> Option<(String, usize)> {
    if state.use_manual_query {
        return Some((manual_residues(&state.query_manual), 0));
    }

    let idx = state.query_doc?;
    let (_, _, residues, _) = seq_doc_infos.iter().find(|(i, _, _, _)| *i == idx)?;
    let (start, end) = range_bounds(state.query_range, residues.len())?;
    Some((residues[start..end].to_ascii_uppercase(), start))
}

fn get_target_sequence(
    state: &AlignmentDialogState,
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
) -> Option<(String, usize)> {
    if state.use_manual_target {
        return Some((manual_residues(&state.target_manual), 0));
    }

    let idx = state.target_doc?;
    let (_, _, residues, _) = seq_doc_infos.iter().find(|(i, _, _, _)| *i == idx)?;
    let (start, end) = range_bounds(state.target_range, residues.len())?;
    Some((residues[start..end].to_ascii_uppercase(), start))
}

fn show_pairwise(
    ui: &mut Ui,
    state: &mut AlignmentDialogState,
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
) {
    // --- Query Section ---
    ui.label(
        egui::RichText::new(tr!("Query sequence", "Secuencia de consulta"))
            .family(crate::ui::fonts::bold()),
    );
    ui.add_space(spacing::SP_XS);

    // Document selector or paste option
    ui.horizontal(|ui| {
        ui.checkbox(
            &mut state.use_manual_query,
            tr!("Paste the sequence manually", "Pegar secuencia manualmente"),
        );
        if state.use_manual_query {
            state.query_doc = None;
        }
    });
    ui.add_space(spacing::SP_XS);

    if document_input(
        ui,
        "query",
        tr!(
            "Paste the query sequence (ACGT...)",
            "Pega la secuencia de consulta (ACGT...)"
        ),
        state.use_manual_query,
        &mut state.query_manual,
        &mut state.query_doc,
        &mut state.query_range,
        seq_doc_infos,
    ) && let Some(idx) = state.query_doc
        && let Some((_, _, _, kind)) = seq_doc_infos.iter().find(|(i, _, _, _)| *i == idx)
    {
        state.seq_type = seq_type_for_kind(*kind);
        state.matrix_choice = MatrixChoice::Auto;
    }

    ui.add_space(spacing::SP_MD);
    ui.separator();
    ui.add_space(spacing::SP_SM);

    // --- Target Section ---
    ui.label(
        egui::RichText::new(tr!("Target sequence", "Secuencia objetivo"))
            .family(crate::ui::fonts::bold()),
    );
    ui.add_space(spacing::SP_XS);

    ui.horizontal(|ui| {
        ui.checkbox(
            &mut state.use_manual_target,
            tr!("Paste the sequence manually", "Pegar secuencia manualmente"),
        );
        if state.use_manual_target {
            state.target_doc = None;
        }
    });
    ui.add_space(spacing::SP_XS);

    if document_input(
        ui,
        "target",
        tr!(
            "Paste the target sequence (ACGT...)",
            "Pega la secuencia objetivo (ACGT...)"
        ),
        state.use_manual_target,
        &mut state.target_manual,
        &mut state.target_doc,
        &mut state.target_range,
        seq_doc_infos,
    ) && let Some(idx) = state.target_doc
        && let Some((_, _, _, kind)) = seq_doc_infos.iter().find(|(i, _, _, _)| *i == idx)
    {
        state.seq_type = seq_type_for_kind(*kind);
        state.matrix_choice = MatrixChoice::Auto;
    }

    ui.add_space(spacing::SP_MD);
    ui.separator();
    ui.add_space(spacing::SP_SM);

    show_parameters(ui, state, true, seq_doc_infos);
    ui.add_space(spacing::SP_XS);
    ui.weak(trf!(
        "Limit: {} dynamic programming cells.",
        "Límite: {} celdas de programación dinámica.",
        crate::analysis::alignment::MAX_DP_CELLS
    ));
}

/// Entrada de una secuencia (pegada o de un documento). Devuelve si se ha
/// elegido otro documento.
#[allow(clippy::too_many_arguments)]
fn document_input(
    ui: &mut Ui,
    which: &str,
    hint: &str,
    use_manual: bool,
    manual: &mut String,
    doc: &mut Option<DocId>,
    range: &mut (usize, usize),
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
) -> bool {
    if use_manual {
        ui.add(
            egui::TextEdit::multiline(manual)
                .desired_width(f32::INFINITY)
                .desired_rows(4)
                .font(FontId::monospace(12.0))
                .hint_text(hint),
        );
        return false;
    }

    let before = *doc;

    // Document selector with range
    egui::Grid::new(format!("alignment_{which}_grid"))
        .num_columns(2)
        .spacing([spacing::SP_MD, spacing::SP_SM])
        .show(ui, |ui| {
            // Document
            ui.label(tr!("Document:", "Documento:"));
            egui::ComboBox::from_id_salt(format!("alignment_{which}_doc"))
                .selected_text(
                    doc.and_then(|i| {
                        seq_doc_infos
                            .iter()
                            .find(|(j, ..)| *j == i)
                            .map(|(_, n, ..)| n.as_str())
                    })
                    .unwrap_or(tr!("Select a document…", "Seleccionar documento…")),
                )
                .show_ui(ui, |ui| {
                    for (i, name, ..) in seq_doc_infos {
                        ui.selectable_value(doc, Some(*i), name.as_str());
                    }
                });
            ui.end_row();

            // Range (only show if document selected)
            if let Some(idx) = *doc
                && let Some((_, _name, residues, kind)) =
                    seq_doc_infos.iter().find(|(i, _, _, _)| *i == idx)
            {
                let len = residues.len();
                ui.label(tr!("Length:", "Longitud:"));
                ui.label(format!("{} {}", len, kind.unit()));
                ui.end_row();

                ui.label(tr!("Range (1-based):", "Rango (base 1):"));
                ui.horizontal(|ui| {
                    ui.add(
                        egui::DragValue::new(&mut range.0)
                            .range(1..=len.max(1))
                            .speed(1),
                    );
                    ui.label("..");
                    ui.add(
                        egui::DragValue::new(&mut range.1)
                            .range(1..=len.max(1))
                            .speed(1),
                    );
                    if ui.small_button(tr!("All", "Todo")).clicked() {
                        *range = (1, len.max(1));
                    }
                });
                ui.end_row();
            }
        });

    let found = (*doc != before)
        .then_some(*doc)
        .flatten()
        .and_then(|idx| seq_doc_infos.iter().find(|(i, _, _, _)| *i == idx));
    if let Some((_, _, residues, _)) = found {
        *range = (1, residues.len().max(1));
    }

    if range.0 > range.1 {
        range.1 = range.0;
    }

    found.is_some()
}

fn show_parameters(
    ui: &mut Ui,
    state: &mut AlignmentDialogState,
    show_algorithm: bool,
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
) {
    ui.label(
        egui::RichText::new(tr!("Alignment parameters", "Parámetros de alineamiento"))
            .family(crate::ui::fonts::bold()),
    );
    ui.add_space(spacing::SP_XS);

    // Validate sequence type compatibility; a selected document of a
    // different kind is also a mismatch, even with manual input.
    let type_warning = validate_sequence_types(state, seq_doc_infos)
        .or_else(|| selected_document_type_warning(state, seq_doc_infos));
    if let Some(warning) = type_warning {
        let p = palette(ui);
        ui.colored_label(p.warning, warning);
        ui.add_space(spacing::SP_XS);
    }

    egui::Grid::new("alignment_params_grid")
        .num_columns(2)
        .spacing([spacing::SP_MD, spacing::SP_SM])
        .show(ui, |ui| {
            ui.label(tr!("Sequence type:", "Tipo de secuencia:"));
            // Con un documento seleccionado el tipo se deduce de él y no
            // debe poder contradecirse desde el combo.
            let seq_type_editable = !any_selected_document_has_type(state, seq_doc_infos);
            let previous_seq_type = state.seq_type;
            egui::ComboBox::from_id_salt("alignment_seq_type")
                .selected_text(state.seq_type.label())
                .show_ui(ui, |ui| {
                    ui.add_enabled_ui(seq_type_editable, |ui| {
                        ui.selectable_value(
                            &mut state.seq_type,
                            SeqType::Nucleotides,
                            SeqType::Nucleotides.label(),
                        );
                        ui.selectable_value(
                            &mut state.seq_type,
                            SeqType::AminoAcids,
                            SeqType::AminoAcids.label(),
                        );
                    });
                });
            if state.seq_type != previous_seq_type {
                state.matrix_choice = MatrixChoice::Auto;
            }
            ui.end_row();

            if show_algorithm {
                ui.label(tr!("Algorithm:", "Algoritmo:"));
                egui::ComboBox::from_id_salt("alignment_algorithm")
                    .selected_text(match state.config.mode {
                        AlignmentMode::Global => tr!("Global (Needleman-Wunsch)", "Global (Needleman-Wunsch)"),
                        AlignmentMode::Local => tr!("Local (Smith-Waterman)", "Local (Smith-Waterman)"),
                        AlignmentMode::SemiGlobal => tr!("Semi-global (free end gaps)", "Semiglobal (extremos libres)"),
                    })
                    .show_ui(ui, |ui| {
                        ui.selectable_value(
                            &mut state.config.mode,
                            AlignmentMode::Global,
                            tr!("Global (Needleman-Wunsch)", "Global (Needleman-Wunsch)"),
                        );
                        ui.selectable_value(
                            &mut state.config.mode,
                            AlignmentMode::Local,
                            tr!("Local (Smith-Waterman)", "Local (Smith-Waterman)"),
                        );
                    });
                ui.end_row();
            }

            ui.label(tr!("Substitution matrix:", "Matriz de sustitución:"));
            // Filter matrix choices based on sequence type
            let matrix_choices = matrix_choices_for_type(state.seq_type);
            let selected_matrix = effective_matrix_choice(state);
            egui::ComboBox::from_id_salt("alignment_matrix")
                .selected_text(selected_matrix.label())
                .show_ui(ui, |ui| {
                    for choice in matrix_choices {
                        ui.selectable_value(&mut state.matrix_choice, choice, choice.label());
                    }
                });
            ui.end_row();

            if state.matrix_choice == MatrixChoice::Blosum62 {
                ui.label("");
                ui.weak(
                    tr!("BLOSUM62-like is a match/mismatch approximation; use full BLOSUM62 for conservative substitutions.", "BLOSUM62-like es una aproximación de coincidencia/desapareamiento; usa BLOSUM62 completa para sustituciones conservativas."),
                );
                ui.end_row();
            }

            ui.label(tr!("Gap opening penalty:", "Penalización de apertura de gap:"));
            ui.add(
                egui::DragValue::new(&mut state.config.gap_open)
                    .range(1..=50)
                    .speed(1)
                    .suffix(""),
            );
            ui.end_row();

            ui.label(tr!("Gap extension penalty:", "Penalización de extensión de gap:"));
            ui.add(
                egui::DragValue::new(&mut state.config.gap_extend)
                    .range(1..=10)
                    .speed(1)
                    .suffix(""),
            );
            ui.end_row();
        });
}

fn show_multiple(
    ui: &mut Ui,
    state: &mut AlignmentDialogState,
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
) {
    ui.label(egui::RichText::new(tr!("Sequences", "Secuencias")).family(crate::ui::fonts::bold()));
    ui.add_space(spacing::SP_XS);
    ui.label(tr!(
        "Select open documents or paste FASTA sequences.",
        "Selecciona documentos abiertos o pega secuencias FASTA."
    ));
    ui.add_space(spacing::SP_XS);

    if seq_doc_infos.is_empty() {
        ui.weak(tr!(
            "No sequence documents are open.",
            "No hay documentos de secuencia abiertos."
        ));
    } else {
        egui::Grid::new("msa_docs_grid")
            .num_columns(2)
            .spacing([spacing::SP_SM, spacing::SP_XS])
            .show(ui, |ui| {
                for (idx, name, residues, kind) in seq_doc_infos {
                    let mut selected = state.msa_docs.contains(idx);
                    if ui
                        .checkbox(
                            &mut selected,
                            format!("{} ({} {})", name, residues.len(), kind.unit()),
                        )
                        .changed()
                    {
                        state.set_msa_document(*idx, selected);
                    }
                    ui.end_row();
                }
            });

        ui.horizontal(|ui| {
            if ui
                .small_button(tr!("Select all", "Seleccionar todo"))
                .clicked()
            {
                state.msa_docs = seq_doc_infos.iter().map(|(idx, _, _, _)| *idx).collect();
            }
            if ui.small_button(tr!("Clear", "Limpiar")).clicked() {
                state.msa_docs.clear();
            }
            ui.weak(trn!(
                state.msa_docs.len(),
                "{} selected",
                "{} selected",
                "{} seleccionada",
                "{} seleccionadas",
                state.msa_docs.len()
            ));
        });
    }

    if let Some(kind) = state.msa_docs.iter().find_map(|idx| {
        seq_doc_infos
            .iter()
            .find(|(i, _, _, _)| i == idx)
            .map(|(_, _, _, kind)| *kind)
    }) {
        let expected = seq_type_for_kind(kind);
        if state.seq_type != expected {
            state.seq_type = expected;
            state.matrix_choice = MatrixChoice::Auto;
        }
    }

    ui.add_space(spacing::SP_SM);
    ui.label(
        egui::RichText::new(tr!(
            "Paste sequences (optional)",
            "Pegar secuencias (opcional)"
        ))
        .family(crate::ui::fonts::bold()),
    );
    ui.add(
        egui::TextEdit::multiline(&mut state.msa_manual)
            .desired_width(f32::INFINITY)
            .desired_rows(6)
            .font(FontId::monospace(12.0))
            .hint_text(">name\nACGT...\n>another\nACGT..."),
    );
    ui.weak(tr!("FASTA format is recommended; lines without a header are also accepted as separate sequences.", "Se recomienda formato FASTA; las líneas sin cabecera también se aceptan como secuencias separadas."));

    let inputs = msa_inputs(state, seq_doc_infos);
    if inputs.len() >= 2 && !msa_inputs_are_compatible(&inputs) {
        ui.add_space(spacing::SP_XS);
        ui.colored_label(
            palette(ui).warning,
            tr!(
                "All sequences in the MSA must be of the same type.",
                "Todas las secuencias del MSA deben ser del mismo tipo."
            ),
        );
    }

    ui.add_space(spacing::SP_MD);
    ui.separator();
    ui.add_space(spacing::SP_SM);
    show_engine_selector(ui, state);
    show_parameters(ui, state, false, seq_doc_infos);
    ui.add_space(spacing::SP_XS);
    ui.weak(trf!(
        "Limits: {} sequences and {} cells per matrix.",
        "Límites: {} secuencias y {} celdas por matriz.",
        crate::ui::job::MAX_MSA_SEQUENCES,
        crate::analysis::alignment::MAX_DP_CELLS
    ));
    ui.add_space(spacing::SP_XS);
    ui.weak(tr!(
        "The MSA uses global alignment. At least two sequences are needed.",
        "El MSA usa alineamiento global. Se necesitan al menos dos secuencias."
    ));
}

/// Selector de motor; no se pinta si no hay ningún alineador externo en el
/// PATH, para no alterar el diálogo de quien no los tiene.
fn show_engine_selector(ui: &mut Ui, state: &mut AlignmentDialogState) {
    if !state.engines_found.iter().any(|found| *found) {
        return;
    }
    let selected = state
        .engine
        .map_or(tr!("Built-in", "Integrado"), |index| ALIGNERS[index].label);
    ui.horizontal(|ui| {
        ui.label(tr!("Engine", "Motor"));
        egui::ComboBox::from_id_salt("msa_engine")
            .selected_text(selected)
            .show_ui(ui, |ui| {
                ui.selectable_value(&mut state.engine, None, tr!("Built-in", "Integrado"));
                for (index, aligner) in ALIGNERS.iter().enumerate() {
                    let usable = state.engines_found[index] && aligner.importable();
                    let label = if !state.engines_found[index] {
                        trf!(
                            "{} not found in PATH",
                            "{} no está en el PATH",
                            aligner.label
                        )
                    } else if !aligner.importable() {
                        trf!(
                            "{} (detected, output cannot be imported)",
                            "{} (detectado, su salida no se puede importar)",
                            aligner.label
                        )
                    } else {
                        aligner.label.to_owned()
                    };
                    ui.add_enabled_ui(usable, |ui| {
                        ui.selectable_value(&mut state.engine, Some(index), label);
                    });
                }
            });
    });
    ui.add_space(spacing::SP_SM);
}

fn seq_type_for_kind(kind: SeqKind) -> SeqType {
    if kind == SeqKind::Protein {
        SeqType::AminoAcids
    } else {
        SeqType::Nucleotides
    }
}

/// Validates that query and target sequences have compatible types.
/// Returns a warning message if they don't match.
fn validate_sequence_types(
    state: &AlignmentDialogState,
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
) -> Option<String> {
    let query_kind = get_sequence_kind(state, seq_doc_infos, true)?;
    let target_kind = get_sequence_kind(state, seq_doc_infos, false)?;
    if query_kind != target_kind {
        Some(trf!(
            "The query is {} and the target is {}. Aligning different types may give meaningless results.",
            "La consulta es {} y el objetivo es {}. Alinear tipos distintos puede dar resultados sin sentido.",
            query_kind.unit(),
            target_kind.unit()
        ))
    } else {
        None
    }
}

/// Returns the SeqKind for the query (true) or target (false).
fn get_sequence_kind(
    state: &AlignmentDialogState,
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
    is_query: bool,
) -> Option<SeqKind> {
    if is_query {
        if state.use_manual_query {
            // For manual input, we can't know - use seq_type
            Some(match state.seq_type {
                SeqType::Nucleotides => SeqKind::Dna,
                SeqType::AminoAcids => SeqKind::Protein,
            })
        } else {
            state.query_doc.and_then(|idx| {
                seq_doc_infos
                    .iter()
                    .find(|(i, _, _, _)| *i == idx)
                    .map(|(_, _, _, kind)| *kind)
            })
        }
    } else {
        if state.use_manual_target {
            Some(match state.seq_type {
                SeqType::Nucleotides => SeqKind::Dna,
                SeqType::AminoAcids => SeqKind::Protein,
            })
        } else {
            state.target_doc.and_then(|idx| {
                seq_doc_infos
                    .iter()
                    .find(|(i, _, _, _)| *i == idx)
                    .map(|(_, _, _, kind)| *kind)
            })
        }
    }
}

/// Returns true if both query and target are documents with known types.
#[cfg(test)]
fn both_documents_have_types(
    state: &AlignmentDialogState,
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
) -> bool {
    document_kind(state.query_doc, state.use_manual_query, seq_doc_infos).is_some()
        && document_kind(state.target_doc, state.use_manual_target, seq_doc_infos).is_some()
}

fn document_kind(
    document: Option<DocId>,
    manual: bool,
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
) -> Option<SeqKind> {
    if manual {
        return None;
    }

    document.and_then(|idx| {
        seq_doc_infos
            .iter()
            .find(|(i, _, _, _)| *i == idx)
            .map(|(_, _, _, kind)| *kind)
    })
}

fn any_selected_document_has_type(
    state: &AlignmentDialogState,
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
) -> bool {
    document_kind(state.query_doc, state.use_manual_query, seq_doc_infos).is_some()
        || document_kind(state.target_doc, state.use_manual_target, seq_doc_infos).is_some()
}

fn selected_document_type_warning(
    state: &AlignmentDialogState,
    seq_doc_infos: &[(DocId, String, String, SeqKind)],
) -> Option<String> {
    for (document, manual, label) in [
        (
            state.query_doc,
            state.use_manual_query,
            tr!("query", "consulta"),
        ),
        (
            state.target_doc,
            state.use_manual_target,
            tr!("target", "objetivo"),
        ),
    ] {
        if let Some(kind) = document_kind(document, manual, seq_doc_infos)
            && state.seq_type != seq_type_for_kind(kind)
        {
            return Some(trf!(
                "The selected {label} is {} but the sequence type is {}.",
                "La secuencia de {label} es {} pero el tipo de secuencia es {}.",
                seq_type_for_kind(kind).label(),
                state.seq_type.label()
            ));
        }
    }

    None
}

fn effective_matrix_choice(state: &AlignmentDialogState) -> MatrixChoice {
    if state.matrix_choice.is_compatible(state.seq_type) {
        state.matrix_choice
    } else {
        MatrixChoice::Auto
    }
}

/// Returns matrix choices filtered by sequence type.
fn matrix_choices_for_type(seq_type: SeqType) -> Vec<MatrixChoice> {
    match seq_type {
        SeqType::Nucleotides => vec![
            MatrixChoice::Auto,
            MatrixChoice::Nuc44,
            MatrixChoice::DnaSimple,
        ],
        SeqType::AminoAcids => vec![
            MatrixChoice::Auto,
            MatrixChoice::Blosum62,
            MatrixChoice::Blosum62Full,
        ],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn alignment_switches_to_spanish() {
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        assert_eq!(SeqType::Nucleotides.label(), "Nucleótidos");
        assert!(
            crate::analysis::msa::MsaError::TooFewSequences
                .to_string()
                .starts_with("Un MSA")
        );
    }

    fn infos() -> Vec<(DocId, String, String, SeqKind)> {
        vec![(
            DocId(1),
            "Example".to_owned(),
            "ACGTacgt".to_owned(),
            SeqKind::Dna,
        )]
    }

    fn msa_infos() -> Vec<(DocId, String, String, SeqKind)> {
        vec![
            (DocId(1), "one".to_owned(), "ACGT".to_owned(), SeqKind::Dna),
            (DocId(2), "two".to_owned(), "ACGA".to_owned(), SeqKind::Dna),
            (
                DocId(3),
                "three".to_owned(),
                "ACGC".to_owned(),
                SeqKind::Dna,
            ),
        ]
    }

    #[test]
    fn range_bounds_rejects_inverted_and_out_of_bounds_ranges() {
        assert_eq!(range_bounds((2, 4), 8), Some((1, 4)));
        assert_eq!(range_bounds((5, 2), 8), None);
        assert_eq!(range_bounds((9, 12), 8), None);
        assert_eq!(range_bounds((1, 1), 8), Some((0, 1)));
        assert_eq!(range_bounds((1, 8), 0), None);
    }

    #[test]
    fn selected_document_range_returns_uppercase_and_offset() {
        let mut state = AlignmentDialogState::new();
        state.query_doc = Some(DocId(1));
        state.query_range = (2, 5);

        assert_eq!(
            get_query_sequence(&state, &infos()),
            Some(("CGTA".to_owned(), 1))
        );
    }

    #[test]
    fn auto_matrix_uses_selected_sequence_type() {
        assert_eq!(
            MatrixChoice::Auto.matrix(SeqType::Nucleotides),
            SubstitutionMatrix::NUC_4_4
        );
        assert_eq!(
            MatrixChoice::Auto.matrix(SeqType::AminoAcids),
            SubstitutionMatrix::BLOSUM62_FULL
        );
        assert_eq!(
            MatrixChoice::Nuc44.matrix(SeqType::AminoAcids),
            SubstitutionMatrix::NUC_4_4
        );
    }

    #[test]
    fn invalid_range_disables_alignment() {
        let mut state = AlignmentDialogState::new();
        state.query_doc = Some(DocId(1));
        state.target_doc = Some(DocId(1));
        state.query_range = (5, 2);
        state.target_range = (1, 8);

        assert!(!can_run_alignment(&state, &infos()));
    }

    #[test]
    fn collect_applies_explicit_matrix_choice() {
        let mut state = AlignmentDialogState::new();
        state.use_manual_query = true;
        state.use_manual_target = true;
        state.query_manual = "ACDE".to_owned();
        state.target_manual = "ACDF".to_owned();
        state.seq_type = SeqType::AminoAcids;
        state.matrix_choice = MatrixChoice::Blosum62;

        let result = collect_alignment_result(&state, &infos()).expect("valid alignment input");
        let DialogResult::Pairwise(result) = result else {
            panic!("expected pairwise result");
        };

        assert_eq!(result.config.matrix, SubstitutionMatrix::BLOSUM62_SIMPLE);
        assert_eq!(result.query_offset, 0);
    }

    #[test]
    fn the_dialog_disables_a_missing_aligner() {
        use egui_kittest::kittest::{NodeT, Queryable};
        let mut state = AlignmentDialogState::new();
        state.engines_found = [true, false, false, false, false];
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(500.0, 400.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, state: &mut AlignmentDialogState| show_engine_selector(ui, state),
                state,
            );
        harness.run();
        harness.get_by_role(egui::accesskit::Role::ComboBox).click();
        harness.run();
        assert!(
            !harness
                .get_by_label_contains("MAFFT")
                .accesskit_node()
                .is_disabled()
        );
        assert!(
            harness
                .get_by_label_contains("MUSCLE")
                .accesskit_node()
                .is_disabled()
        );
    }

    #[test]
    fn the_engine_selector_is_hidden_without_external_aligners() {
        use egui_kittest::kittest::Queryable;
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(500.0, 400.0))
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, state: &mut AlignmentDialogState| show_engine_selector(ui, state),
                AlignmentDialogState::new(),
            );
        harness.run();
        assert!(harness.query_by_label_contains("Built-in").is_none());
    }

    #[test]
    fn parses_fasta_and_plain_manual_sequences() {
        let fasta = parse_manual_sequences(">first\nACGT\n>second\nACGT\n", SeqKind::Dna);
        assert_eq!(fasta.len(), 2);
        assert_eq!(fasta[0].name, "first");
        assert_eq!(fasta[1].sequence, "ACGT");

        let plain = parse_manual_sequences("ACGT\nTGCA\n", SeqKind::Dna);
        assert_eq!(plain.len(), 2);
        assert_eq!(plain[1].name, "Manual 2");
    }

    #[test]
    fn accepts_multiple_manual_sequences_and_returns_msa_request() {
        let mut state = AlignmentDialogState::new();
        state.mode = 1;
        state.msa_manual = ">a\nACGT\n>b\nACGT\n".to_owned();

        assert!(can_run_alignment(&state, &infos()));

        let result = collect_alignment_result(&state, &infos()).expect("valid MSA input");
        let DialogResult::Multiple(result) = result else {
            panic!("expected multiple result");
        };

        assert_eq!(result.sequences.len(), 2);
        assert_eq!(result.config.mode, AlignmentMode::Global);
    }

    #[test]
    fn msa_selection_toggles_each_document_independently() {
        let docs = msa_infos();
        let mut state = AlignmentDialogState::new();
        state.mode = 1;

        for (index, _, _, _) in &docs {
            state.set_msa_document(*index, true);
        }

        assert_eq!(state.msa_docs, vec![DocId(1), DocId(2), DocId(3)]);
        assert_eq!(
            msa_inputs(&state, &docs)
                .iter()
                .map(|input| input.name.as_str())
                .collect::<Vec<_>>(),
            vec!["one", "two", "three"]
        );

        state.set_msa_document(DocId(2), false);
        assert_eq!(state.msa_docs, vec![DocId(1), DocId(3)]);
        assert_eq!(
            msa_inputs(&state, &docs)
                .iter()
                .map(|input| input.name.as_str())
                .collect::<Vec<_>>(),
            vec!["one", "three"]
        );
    }

    #[test]
    fn opens_with_a_feature_as_manual_query() {
        let mut state = AlignmentDialogState::new();
        state.open_with_query("gene", "ACGT", SeqKind::Protein);

        assert!(state.open);
        assert!(state.use_manual_query);
        assert_eq!(state.query_manual, "ACGT");
        assert_eq!(state.manual_query_name.as_deref(), Some("gene"));
        assert_eq!(state.seq_type, SeqType::AminoAcids);
    }

    #[test]
    fn validate_sequence_types_warns_on_mismatch() {
        let mut state = AlignmentDialogState::new();
        let docs = vec![
            (DocId(1), "dna".to_owned(), "ACGT".to_owned(), SeqKind::Dna),
            (
                DocId(2),
                "protein".to_owned(),
                "ACGT".to_owned(),
                SeqKind::Protein,
            ),
        ];

        state.query_doc = Some(DocId(1));
        state.target_doc = Some(DocId(2));
        state.use_manual_query = false;
        state.use_manual_target = false;

        let warning = validate_sequence_types(&state, &docs);
        assert!(warning.is_some());
        let w = warning.as_ref().unwrap();
        assert!(w.contains("DNA") || w.contains("bp"));
        assert!(w.contains("Protein") || w.contains("protein") || w.contains("aa"));
    }

    #[test]
    fn validate_sequence_types_no_warning_on_match() {
        let mut state = AlignmentDialogState::new();
        let docs = vec![
            (DocId(1), "dna1".to_owned(), "ACGT".to_owned(), SeqKind::Dna),
            (DocId(2), "dna2".to_owned(), "TGCA".to_owned(), SeqKind::Dna),
        ];

        state.query_doc = Some(DocId(1));
        state.target_doc = Some(DocId(2));
        state.use_manual_query = false;
        state.use_manual_target = false;

        let warning = validate_sequence_types(&state, &docs);
        assert!(warning.is_none());
    }

    #[test]
    fn matrix_choices_filtered_by_type() {
        let nuc_choices = matrix_choices_for_type(SeqType::Nucleotides);
        assert!(nuc_choices.contains(&MatrixChoice::Nuc44));
        assert!(nuc_choices.contains(&MatrixChoice::DnaSimple));
        assert!(!nuc_choices.contains(&MatrixChoice::Blosum62));

        let prot_choices = matrix_choices_for_type(SeqType::AminoAcids);
        assert!(prot_choices.contains(&MatrixChoice::Blosum62));
        assert!(!prot_choices.contains(&MatrixChoice::Nuc44));
        assert!(!prot_choices.contains(&MatrixChoice::DnaSimple));

        assert!(
            nuc_choices
                .iter()
                .all(|choice| choice.is_compatible(SeqType::Nucleotides))
        );
        assert!(
            prot_choices
                .iter()
                .all(|choice| choice.is_compatible(SeqType::AminoAcids))
        );
        assert!(!MatrixChoice::Nuc44.is_compatible(SeqType::AminoAcids));
        assert!(!MatrixChoice::Blosum62.is_compatible(SeqType::Nucleotides));
    }

    #[test]
    fn incompatible_matrix_falls_back_to_auto() {
        let mut state = AlignmentDialogState::new();
        state.seq_type = SeqType::Nucleotides;
        state.matrix_choice = MatrixChoice::Blosum62;

        assert_eq!(effective_matrix_choice(&state), MatrixChoice::Auto);
    }

    #[test]
    fn mismatched_document_type_disables_pairwise_alignment() {
        let docs = vec![
            (DocId(1), "dna".to_owned(), "ACGT".to_owned(), SeqKind::Dna),
            (
                DocId(2),
                "protein".to_owned(),
                "ACDE".to_owned(),
                SeqKind::Protein,
            ),
        ];
        let mut state = AlignmentDialogState::new();
        state.query_doc = Some(DocId(1));
        state.target_doc = Some(DocId(2));
        state.query_range = (1, 4);
        state.target_range = (1, 4);
        state.seq_type = SeqType::Nucleotides;

        assert!(selected_document_type_warning(&state, &docs).is_some());
        assert!(!can_run_alignment(&state, &docs));
        assert!(collect_alignment_result(&state, &docs).is_none());
    }

    #[test]
    fn mixed_msa_document_kinds_are_rejected() {
        let docs = vec![
            (DocId(1), "dna".to_owned(), "ACGT".to_owned(), SeqKind::Dna),
            (
                DocId(2),
                "protein".to_owned(),
                "ACDE".to_owned(),
                SeqKind::Protein,
            ),
        ];
        let mut state = AlignmentDialogState::new();
        state.mode = 1;
        state.msa_docs = vec![DocId(1), DocId(2)];

        assert!(!msa_inputs_are_compatible(&msa_inputs(&state, &docs)));
        assert!(!can_run_alignment(&state, &docs));
        assert!(collect_alignment_result(&state, &docs).is_none());
    }

    #[test]
    fn both_documents_have_types_returns_true() {
        let mut state = AlignmentDialogState::new();
        let docs = vec![(DocId(1), "dna".to_owned(), "ACGT".to_owned(), SeqKind::Dna)];

        state.query_doc = Some(DocId(1));
        state.target_doc = Some(DocId(1));
        state.use_manual_query = false;
        state.use_manual_target = false;

        assert!(both_documents_have_types(&state, &docs));
    }

    #[test]
    fn both_documents_have_types_false_with_manual() {
        let mut state = AlignmentDialogState::new();
        let docs = vec![(DocId(1), "dna".to_owned(), "ACGT".to_owned(), SeqKind::Dna)];

        state.query_doc = Some(DocId(1));
        state.target_doc = Some(DocId(1));
        state.use_manual_query = true;

        assert!(!both_documents_have_types(&state, &docs));
    }

    #[test]
    fn manual_sequences_keep_only_ascii_letters() {
        let mut state = AlignmentDialogState::new();
        state.use_manual_query = true;
        state.use_manual_target = true;
        state.query_manual = "5′-acgt\nac\n".to_owned();
        state.target_manual = "éAC GT©".to_owned();

        assert_eq!(
            get_query_sequence(&state, &infos()),
            Some(("ACGTAC".to_owned(), 0))
        );
        assert_eq!(
            get_target_sequence(&state, &infos()),
            Some(("ACGT".to_owned(), 0))
        );
    }

    #[test]
    fn manual_msa_sequences_drop_non_ascii_and_keep_gaps_and_stops() {
        let sequences = |text: &str| {
            parse_manual_sequences(text, SeqKind::Protein)
                .into_iter()
                .map(|input| (input.name, input.sequence))
                .collect::<Vec<_>>()
        };
        let pair = |name: &str, sequence: &str| (name.to_owned(), sequence.to_owned());

        assert_eq!(sequences("©\nac-g*é\n"), [pair("Manual 1", "AC-G*")]);
        assert_eq!(
            sequences(">a\nAC©GT\n>b\nA-T*′\n"),
            [pair("a", "ACGT"), pair("b", "A-T*")]
        );
    }
}
