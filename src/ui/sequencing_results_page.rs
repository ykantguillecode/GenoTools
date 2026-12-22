//! Sequencing analysis results page.

use crate::analysis::sequencing::histogram::length_bin_label;
use crate::analysis::sequencing::report::ConsensusSequence;
use crate::analysis::sequencing::{
    CycleMetrics, SequencingReport, consensus_sequence, contig_sequence, cycles_to_csv,
    to_markdown, variants_to_csv,
};
use crate::model::Sequence;
use crate::ui::charts::{
    ChartHighlight, bar_chart, grouped, line_chart, multi_line_chart, paint_count_scale,
    seq_colors, stacked_bar_chart,
};
use crate::ui::layout::{ActionKind, action_button, icon_button, primary_action, section_header};
use crate::ui::sequence_editor::SequenceEditorState;
use crate::ui::sequencing_assembly::AssemblyAction;
use crate::ui::sequencing_mapping::MappingAction;
use crate::ui::seqview::DocId;
use crate::ui::theme::{palette, spacing};
use eframe::egui::{self, Color32, Pos2, Rect, RichText, Ui, Vec2};
use rfd::FileDialog;
use std::path::Path;

/// Window used to smooth per-cycle GC/N percentages.
const GC_WINDOW: usize = 31;

/// A sequence the results page wants to open in the normal sequence viewer.
#[derive(Clone, Debug)]
pub struct OpenSequenceRequest {
    pub name: String,
    pub sequence: String,
}

/// Inclusive selection in a consensus sequence.
#[derive(Clone, Copy, Debug, Default)]
struct SequenceSelection {
    anchor: Option<usize>,
    head: usize,
}

impl SequenceSelection {
    fn range(self) -> Option<(usize, usize)> {
        self.anchor
            .map(|anchor| (anchor.min(self.head), anchor.max(self.head)))
    }

    fn start_at(&mut self, index: usize) {
        self.anchor = Some(index);
        self.head = index;
    }
}

/// State for the sequencing results page.
pub struct SequencingResultsState {
    pub report: SequencingReport,
    pub export_error: Option<String>,
    // Una vista por lectura para que las ediciones sobrevivan al cambiar de lectura.
    pub editors: Vec<SequenceEditorState>,
    pub selected_read: usize,
    /// Selection in the consensus sequence, also highlighted in the charts.
    consensus_selection: SequenceSelection,
    /// Trimmed copy of the consensus, when kit ends were found.
    consensus_without_kit: Option<ConsensusSequence>,
    pub keep_kit: bool,
    /// Document requested from a button or context menu, consumed by the application.
    pending_open: Option<OpenSequenceRequest>,
    /// El usuario pidió «Comparar con una referencia…»; lo consume la aplicación.
    compare_requested: bool,
    /// Document the reads were mapped to (a copy of it, as it was at launch).
    reference: Option<(DocId, Sequence)>,
    /// Zero-based base of the reference clicked in a table; consumed by the application.
    goto: Option<usize>,
    /// Consensus of a mapping, asked to open as a new document; consumed by the application.
    pending_consensus: Option<Sequence>,
    /// Assembled contig asked to open as a new document; consumed by the application.
    pending_contig: Option<Sequence>,
}

impl SequencingResultsState {
    pub fn with_reference(mut self, reference: Option<(DocId, Sequence)>) -> Self {
        self.reference = reference;
        self
    }

    /// Reference document and base the user asked to see.
    pub fn take_goto(&mut self) -> Option<(DocId, usize)> {
        let position = self.goto.take()?;
        Some((self.reference.as_ref()?.0, position))
    }

    pub fn take_consensus_document(&mut self) -> Option<Sequence> {
        self.pending_consensus.take()
    }

    pub fn take_contig_document(&mut self) -> Option<Sequence> {
        self.pending_contig.take()
    }

    pub fn take_open_request(&mut self) -> Option<OpenSequenceRequest> {
        self.pending_open.take()
    }

    pub fn take_compare_request(&mut self) -> bool {
        std::mem::take(&mut self.compare_requested)
    }

    pub fn new(report: SequencingReport) -> Self {
        let editors = report.reads.iter().filter_map(|read| {
            let chromatogram = read.chromatogram.as_ref()?;

            if chromatogram.base_positions.is_empty() {
                return None;
            }

            Some(SequenceEditorState::from_read(
                chromatogram.clone(),
                read.sequence.clone(),
                read.quality.clone(),
                read.name.clone(),
            ))
        });
        let editors = editors.collect();

        let consensus_without_kit = report
            .consensus
            .as_ref()
            .and_then(ConsensusSequence::without_kit);

        Self {
            consensus_without_kit,
            keep_kit: false,
            report,
            export_error: None,
            editors,
            selected_read: 0,
            consensus_selection: SequenceSelection::default(),
            pending_open: None,
            compare_requested: false,
            reference: None,
            goto: None,
            pending_consensus: None,
            pending_contig: None,
        }
    }
}

/// The consensus the user sees: without kit ends unless the user keeps them.
fn shown_consensus<'a>(
    report: &'a SequencingReport,
    without_kit: &'a Option<ConsensusSequence>,
    keep_kit: bool,
) -> Option<&'a ConsensusSequence> {
    match without_kit {
        Some(trimmed) if !keep_kit => Some(trimmed),
        _ => report.consensus.as_ref(),
    }
}

fn export_error(path: &Path, contents: &str) -> Option<String> {
    crate::export::write_atomically(path, contents.as_bytes())
        .err()
        .map(|error| {
            trf!(
                "Could not write {}: {error}",
                "No se pudo escribir {}: {error}",
                path.display()
            )
        })
}

fn export_consensus(dataset: &str, consensus: &ConsensusSequence, error: &mut Option<String>) {
    if let Some(path) = FileDialog::new()
        .add_filter("FASTA", &["fasta", "fa", "fas"])
        .set_file_name(format!("{dataset}_consensus.fasta"))
        .save_file()
    {
        *error = export_error(&path, &consensus.to_fasta(&format!("{dataset}_consensus")));
    }
}

fn quality_color(score: usize) -> Color32 {
    if score >= 30 {
        seq_colors::QUALITY_HIGH
    } else if score >= 20 {
        seq_colors::QUALITY_MID
    } else {
        seq_colors::QUALITY_LOW
    }
}

/// `12,345 bp`, `1.2 Mb`, `3.4 Gb`, with the separators of the UI language.
fn base_count(bases: u64) -> String {
    if bases < 1_000_000 {
        let grouped = grouped(bases);
        return trf!("{grouped} bp", "{grouped} pb");
    }

    let (scale, unit) = if bases < 1_000_000_000 {
        (1e6, "Mb")
    } else {
        (1e9, "Gb")
    };
    let value = format!("{:.1}", bases as f64 / scale).replace('.', tr!(".", ","));

    format!("{value} {unit}")
}

/// A fraction as a percentage with the decimal mark of the UI language.
pub(crate) fn percent(fraction: f64, decimals: usize) -> String {
    format!("{:.*}%", decimals, fraction * 100.0).replace('.', tr!(".", ","))
}

/// Show the sequencing results page.
/// Returns `true` if the tab should be closed.
/// `can_compare`: hay alguna secuencia de ADN abierta que sirva de referencia.
pub fn show(ui: &mut Ui, state: &mut SequencingResultsState, can_compare: bool) -> bool {
    let mut close_tab = false;
    let mut open_request = None;
    let p = palette(ui);
    ui.set_max_width(ui.available_width());

    // Header
    ui.horizontal(|ui| {
        ui.heading(
            RichText::new(tr!("Sequencing analysis", "Análisis de secuenciación"))
                .size(20.0)
                .color(p.fg),
        );
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if icon_button(ui, "×", tr!("Close tab", "Cerrar pestaña")).clicked() {
                close_tab = true;
            }
        });
    });

    ui.add_space(spacing::SP_XS);
    ui.weak(trf!(
        "Dataset: {}",
        "Conjunto de datos: {}",
        state.report.dataset_name
    ));
    let files = state.report.files.len();
    ui.weak(trn!(
        files,
        "{files} file analyzed",
        "{files} files analyzed",
        "{files} archivo analizado",
        "{files} archivos analizados"
    ));
    ui.add_space(spacing::SP_SM);

    let editor_height = (ui.available_height() * 0.62).clamp(340.0, 560.0);

    egui::ScrollArea::vertical()
        .auto_shrink([false, false])
        .show(ui, |ui| {
            let content_width = ui.available_width();
            ui.set_max_width(content_width);
            ui.spacing_mut().item_spacing.y = spacing::SP_SM;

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
                                    ui.add(
                                        egui::Label::new(
                                            RichText::new(trf!("⚠ Reads are longer than the tracked cycle limit ({}). Maximum length: {} bp. Extra cycles count towards the global totals but are not shown in the per-position charts.", "⚠ Lecturas más largas que el límite de ciclos monitorizados ({}). Longitud máxima: {} pb. Los ciclos adicionales se incluyen en los totales globales pero no en los gráficos por posición.",
                                                max_tracked, actual_max
                                            ))
                                            .color(p.warning),
                                        )
                                        .wrap(),
                                    );
                                }
                                crate::analysis::sequencing::SequencingWarning::FileSkipped { path, reason } => {
                                    ui.add(
                                        egui::Label::new(
                                            RichText::new(trf!("⚠ Skipped {}: {reason}", "⚠ Se omitió {}: {reason}",
                                                path.file_name().unwrap_or_default().to_string_lossy()
                                            ))
                                            .color(p.warning),
                                        )
                                        .wrap(),
                                    );
                                }
                                crate::analysis::sequencing::SequencingWarning::PairFailed { forward, reverse, reason } => {
                                    ui.add(
                                        egui::Label::new(
                                            RichText::new(trf!("⚠ No consensus for pair {} / {}: {reason}", "⚠ Sin consenso para la pareja {} / {}: {reason}",
                                                forward.display(),
                                                reverse.display()
                                            ))
                                            .color(p.warning),
                                        )
                                        .wrap(),
                                    );
                                }
                                crate::analysis::sequencing::SequencingWarning::ConsensusSkipped { reason } => {
                                    ui.add(
                                        egui::Label::new(
                                            RichText::new(trf!("⚠ No consensus: {reason}", "⚠ Sin consenso: {reason}"))
                                                .color(p.warning),
                                        )
                                        .wrap(),
                                    );
                                }
                                crate::analysis::sequencing::SequencingWarning::Shotgun { message } => {
                                    ui.add(
                                        egui::Label::new(RichText::new(format!("⚠ {message}")).color(p.warning))
                                            .wrap(),
                                    );
                                }
                                crate::analysis::sequencing::SequencingWarning::ConsensusPartial { used, sampled } => {
                                    ui.add(
                                        egui::Label::new(
                                            RichText::new(trf!("⚠ The consensus matches {} of {} sampled reads ({:.0}%); the rest may be another locus, contamination or failed reads.", "⚠ El consenso coincide con {} de {} lecturas muestreadas ({:.0}%); el resto puede ser otro locus, contaminación o lecturas fallidas.",
                                                used,
                                                sampled,
                                                *used as f32 * 100.0 / *sampled as f32
                                            ))
                                            .color(p.warning),
                                        )
                                        .wrap(),
                                    );
                                }
                            }
                        }
                    });
                ui.add_space(spacing::SP_MD);
            }

            // Summary cards
            section_header(ui, tr!("Summary", "Resumen"));
            ui.add_space(spacing::SP_XS);

            let totals = &state.report.totals;
            let cards = [
                (tr!("Reads", "Lecturas"), grouped(totals.reads)),
                ("Bases", base_count(totals.bases)),
                (tr!("Mean length", "Long. media"), trf!("{:.0} bp", "{:.0} pb", totals.mean_length)),
                ("GC", percent(totals.gc_fraction, 1)),
                ("Q30", percent(totals.q30_fraction, 1)),
                (tr!("Fidelity", "Fidelidad"), percent(totals.mean_fidelity, 2)),
            ];

            let gap = spacing::SP_SM;
            let card_width = 110.0 + spacing::SP_MD * 2.0;
            let per_row = (((content_width + gap) / (card_width + gap)).floor() as usize)
                .clamp(1, cards.len());

            for (row_index, row) in cards.chunks(per_row).enumerate() {
                if row_index > 0 {
                    ui.add_space(gap);
                }
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = gap;
                    for (label, value) in row {
                        egui::Frame::new()
                            .fill(p.surface)
                            .stroke(egui::Stroke::new(1.0, p.border))
                            .corner_radius(6.0)
                            .inner_margin(spacing::SP_MD)
                            .show(ui, |ui| {
                                ui.set_width(110.0);
                                ui.vertical_centered(|ui| {
                                    ui.label(
                                        RichText::new(value.as_str())
                                            .size(20.0)
                                            .color(p.fg)
                                            .strong(),
                                    );
                                    ui.add_space(2.0);
                                    ui.label(
                                        RichText::new(*label)
                                            .size(12.0)
                                            .color(p.fg_muted),
                                    );
                                });
                            });
                    }
                });
            }

            if let Some(shotgun) = &state.report.shotgun {
                let f = &shotgun.filter;
                ui.add_space(spacing::SP_LG);
                section_header(ui, "Shotgun");
                ui.add_space(spacing::SP_XS);
                ui.label(trf!("Detected technology: {}", "Tecnología detectada: {}", shotgun.tech.label()));
                ui.label(trf!(
                    "Reads kept: {} of {} ({})",
                    "Lecturas conservadas: {} de {} ({})",
                    grouped(f.reads_kept),
                    grouped(f.reads_in),
                    percent(f.reads_kept as f64 / f.reads_in.max(1) as f64, 1)
                ));
                ui.label(trf!(
                    "Bases kept: {} of {} ({})",
                    "Bases conservadas: {} de {} ({})",
                    base_count(f.bases_kept),
                    base_count(f.bases_in),
                    percent(f.bases_kept as f64 / f.bases_in.max(1) as f64, 1)
                ));
                ui.weak(shotgun.tech.criterion());

                if shotgun.mapping.is_some() {
                    ui.add_space(spacing::SP_LG);
                    let clickable = state.reference.is_some();
                    if let Some(position) =
                        crate::ui::sequencing_mapping::show(ui, shotgun, clickable)
                    {
                        state.goto = Some(position);
                    }
                    if let Some(mapping) = &shotgun.mapping {
                        let reference = state.reference.as_ref().map(|(_, s)| s);
                        match crate::ui::sequencing_mapping::actions(ui, mapping, reference.is_some()) {
                            Some(MappingAction::OpenConsensus) => {
                                state.pending_consensus =
                                    reference.map(|r| consensus_sequence(r, mapping));
                            }
                            Some(MappingAction::ExportConsensus) => {
                                if let Some(r) = reference
                                    && let Some(path) = FileDialog::new()
                                        .add_filter("FASTA", &["fasta", "fa", "fas"])
                                        .set_file_name(format!("{}_consensus.fasta", mapping.reference_name))
                                        .save_file()
                                {
                                    let c = consensus_sequence(r, mapping);
                                    let fasta = format!(">{}\n{}\n", c.name, c.residues);
                                    state.export_error = export_error(&path, &fasta);
                                }
                            }
                            Some(MappingAction::ExportVariants) => {
                                if let Some(path) = FileDialog::new()
                                    .add_filter("CSV", &["csv"])
                                    .set_file_name(format!("{}_variants.csv", state.report.dataset_name))
                                    .save_file()
                                {
                                    state.export_error = export_error(&path, &variants_to_csv(mapping));
                                }
                            }
                            None => {}
                        }
                    }
                }
                if shotgun.assembly.is_some() {
                    ui.add_space(spacing::SP_LG);
                    match crate::ui::sequencing_assembly::show(ui, shotgun) {
                        Some(AssemblyAction::Open(i)) => {
                            state.pending_contig = shotgun
                                .assembly
                                .as_ref()
                                .and_then(|a| a.contigs.get(i))
                                .map(|c| contig_sequence(c, i + 1));
                        }
                        Some(AssemblyAction::ExportFasta) => {
                            if let Some(path) = FileDialog::new()
                                .add_filter("FASTA", &["fasta", "fa", "fas"])
                                .set_file_name(format!("{}_contigs.fasta", state.report.dataset_name))
                                .save_file()
                            {
                                let fasta = crate::ui::sequencing_assembly::fasta(shotgun).unwrap_or_default();
                                state.export_error = export_error(&path, &fasta);
                            }
                        }
                        None => {}
                    }
                }
            }

            ui.add_space(spacing::SP_LG);

            // Consensus sequence
            if let Some(consensus) = shown_consensus(
                &state.report,
                &state.consensus_without_kit,
                state.keep_kit,
            ) {
                section_header(ui, tr!("Consensus sequence", "Secuencia consenso"));
                ui.add_space(spacing::SP_XS);

                egui::Frame::new()
                    .fill(p.surface)
                    .stroke(egui::Stroke::new(1.0, p.border))
                    .corner_radius(4.0)
                    .inner_margin(spacing::SP_MD)
                    .show(ui, |ui| {
                        ui.label(RichText::new(trf!("Length: {} bp", "Longitud: {} pb", consensus.length)).size(13.0).color(p.fg));
                        if consensus.reads_sampled > 0 {
                            ui.weak(trf!("Aligned from {} of {} sampled reads. Ends covered by one strand only (such as ligation adapters) are trimmed.", "Alineado a partir de {} de {} lecturas muestreadas. Se recortan los extremos que cubre una sola hebra (como los adaptadores de ligación).",
                                consensus.reads_used,
                                consensus.reads_sampled
                            ));
                        }
                        if state.consensus_without_kit.is_some()
                            && let Some(full) = &state.report.consensus
                            && let Some(kit) = &full.kit_trim
                        {
                            let mut remove = !state.keep_kit;
                            let label = tr!("Remove ONT barcodes and tails", "Quitar códigos de barras y colas de ONT");
                            if ui.checkbox(&mut remove, label).changed() {
                                state.keep_kit = !remove;
                                // Los índices pertenecen a la otra copia.
                                state.consensus_selection = SequenceSelection::default();
                                ui.ctx().request_repaint();
                            }
                            ui.weak(kit.summary()).on_hover_text(trf!(
                                "Start: {}\nEnd: {}",
                                "Inicio: {}\nFinal: {}",
                                &full.sequence[..kit.start],
                                &full.sequence[full.sequence.len() - kit.end..]
                            ));
                        }
                        ui.add_space(spacing::SP_SM);

                        // Selectable sequence display, wrapped to the panel width.
                        let consensus_name = trf!("{} (consensus)", "{} (consenso)", state.report.dataset_name);
                        if let Some(request) = selectable_sequence_text(
                            ui,
                            &consensus.sequence,
                            ui.available_width(),
                            p.fg,
                            &mut state.consensus_selection,
                            &consensus_name,
                        ) {
                            open_request = Some(request);
                        }

                        if let Some((lo, hi)) = state.consensus_selection.range() {
                            ui.weak(trf!("Selection: {}–{} · {} bp", "Selección: {}–{} · {} pb",
                                lo + 1,
                                hi + 1,
                                hi - lo + 1
                            ));
                        }

                        ui.add_space(spacing::SP_SM);

                        ui.horizontal_wrapped(|ui| {
                            ui.spacing_mut().item_spacing.x = spacing::SP_SM;
                            if primary_action(ui, open_consensus_label()) {
                                open_request = Some(OpenSequenceRequest {
                                    name: consensus_name.clone(),
                                    sequence: consensus.sequence.clone(),
                                });
                            }
                            if action_button(ui, tr!("Export consensus (FASTA)", "Exportar consenso (FASTA)"), ActionKind::Secondary, true).clicked() {
                                export_consensus(&state.report.dataset_name, consensus, &mut state.export_error);
                            }
                        });

                        // Quality/confidence chart
                        if !consensus.quality.is_empty() {
                            ui.add_space(spacing::SP_MD);
                            ui.label(RichText::new(tr!("Consensus quality and confidence by position", "Calidad y confianza consenso por posición")).size(13.0).color(p.fg));
                            let consensus_highlight = state
                                .consensus_selection
                                .range()
                                .map(|(start, end)| ChartHighlight::new(start, end));
                            multi_line_chart(
                                ui,
                                &[
                                    (tr!("Mean quality (Phred)", "Calidad media (Phred)"), &consensus.quality, seq_colors::MEAN_Q),
                                    (tr!("Confidence", "Confianza"), &consensus.confidence.iter().map(|c| c * 100.0).collect::<Vec<_>>(), seq_colors::FIDELITY),
                                ],
                                tr!("Position", "Posición"),
                                "Phred / %",
                                Some((0.0, 100.0)),
                                &[],
                                180.0,
                                false,
                                consensus_highlight,
                            );
                        }
                    });

                ui.add_space(spacing::SP_LG);
            }

            // Paired-read consensuses
            if !state.report.paired_consensuses.is_empty() {
                section_header(ui, tr!("Paired consensus sequences (Forward/Reverse)", "Consensos pareados (directo/inverso)"));
                ui.add_space(spacing::SP_XS);

                for paired in &state.report.paired_consensuses {
                    let paired_name = trf!("{} (consensus)", "{} (consenso)", paired.name);
                    let paired_response = egui::Frame::new()
                        .fill(p.surface)
                        .stroke(egui::Stroke::new(1.0, p.border))
                        .corner_radius(4.0)
                        .inner_margin(spacing::SP_MD)
                        .show(ui, |ui| {
                            ui.label(RichText::new(&paired.name).size(14.0).color(p.fg).strong());
                            ui.label(RichText::new(trf!("Length: {} bp", "Longitud: {} pb", paired.sequence.len())).size(13.0).color(p.fg));
                            ui.weak(tr!("Low-quality ends trimmed (Mott, error limit 0.05).", "Extremos de baja calidad recortados (Mott, límite de error 0,05)."));
                            ui.add_space(spacing::SP_SM);

                            // Sequence display
                            sequence_text(ui, &paired.sequence, ui.available_width(), p.fg);

                            ui.add_space(spacing::SP_SM);

                            // Quality/confidence chart
                            if !paired.quality.is_empty() {
                                ui.add_space(spacing::SP_MD);
                                ui.label(RichText::new(tr!("Quality and confidence by position", "Calidad y confianza por posición")).size(13.0).color(p.fg));
                                multi_line_chart(
                                    ui,
                                    &[
                                        (tr!("Base quality (Phred)", "Calidad de la base (Phred)"), &paired.quality, seq_colors::MEAN_Q),
                                        (tr!("Base confidence", "Confianza de la base"), &paired.confidence.iter().map(|c| c * 100.0).collect::<Vec<_>>(), seq_colors::FIDELITY),
                                    ],
                                    tr!("Position", "Posición"),
                                    "Phred / %",
                                    Some((0.0, 100.0)),
                                    &[],
                                    180.0,
                                    false,
                                    None,
                                );
                            }

                            // Coverage chart
                            if !paired.coverage.is_empty() {
                                ui.add_space(spacing::SP_MD);
                                ui.label(RichText::new(tr!("Coverage by position (1=one read, 2=both)", "Cobertura por posición (1=una lectura, 2=ambas)")).size(13.0).color(p.fg));
                                let cov_data: Vec<f32> = paired.coverage.iter().map(|&c| c as f32).collect();
                                line_chart(
                                    ui,
                                    &[(tr!("Coverage", "Cobertura"), &cov_data, seq_colors::BASE_A)],
                                    tr!("Position", "Posición"),
                                    tr!("Coverage", "Cobertura"),
                                    Some((0.0, 3.0)),
                                    &[],
                                    120.0,
                                    None,
                                );
                            }

                            ui.add_space(spacing::SP_MD);
                            if primary_action(ui, tr!("Open consensus in a new tab", "Abrir consenso en una pestaña nueva")) {
                                open_request = Some(OpenSequenceRequest {
                                    name: paired_name.clone(),
                                    sequence: paired.sequence.clone(),
                                });
                            }
                        })
                        .response;

                    let paired_sequence = paired.sequence.clone();
                    let mut paired_request = None;
                    paired_response.container_context_menu(|ui| {
                        ui.label(RichText::new(&paired_name).strong());
                        ui.weak(trf!("{} bp", "{} pb", paired_sequence.len()));
                        ui.separator();
                        if ui.button(tr!("Open paired consensus in sequence viewer", "Abrir consenso pareado en el visor de secuencias")).clicked() {
                            paired_request = Some(OpenSequenceRequest {
                                name: paired_name.clone(),
                                sequence: paired_sequence.clone(),
                            });
                            ui.close();
                        }
                    });
                    if let Some(request) = paired_request {
                        open_request = Some(request);
                    }

                    ui.add_space(spacing::SP_MD);
                }

                ui.add_space(spacing::SP_LG);
            }

            // SnapGene-style sequence view for the selected ABI read.
            if !state.editors.is_empty() {
                section_header(
                    ui,
                    tr!("Sequence and chromatogram", "Secuencia y electroferograma"),
                );
                ui.add_space(spacing::SP_XS);

                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = spacing::SP_SM;
                    if state.editors.len() > 1 {
                        ui.label(tr!("Read", "Lectura"));
                        let name = |editor: &SequenceEditorState| {
                            editor.document.data.sequence.name.clone()
                        };
                        egui::ComboBox::from_id_salt("sequencing_read")
                            .selected_text(name(&state.editors[state.selected_read]))
                            .show_ui(ui, |ui| {
                                for (index, editor) in state.editors.iter().enumerate() {
                                    ui.selectable_value(
                                        &mut state.selected_read,
                                        index,
                                        name(editor),
                                    );
                                }
                            });
                    }
                    let label = tr!("Open read in a new tab", "Abrir lectura en una pestaña nueva");
                    if action_button(ui, label, ActionKind::Secondary, true).clicked() {
                        let read = &state.editors[state.selected_read].document.data.sequence;
                        open_request = Some(OpenSequenceRequest {
                            name: read.name.clone(),
                            sequence: read.residues.clone(),
                        });
                    }
                    let compare = action_button(
                        ui,
                        tr!("Compare to reference…", "Comparar con una referencia…"),
                        ActionKind::Secondary,
                        can_compare,
                    )
                    .on_disabled_hover_text(tr!(
                        "Open a DNA sequence to use as the reference.",
                        "Abre una secuencia de ADN para usarla como referencia."
                    ));
                    if compare.clicked() {
                        state.compare_requested = true;
                    }
                });
                let editor = &mut state.editors[state.selected_read];

                let response = egui::Frame::new()
                    .fill(p.surface)
                    .stroke(egui::Stroke::new(1.0, p.border))
                    .corner_radius(4.0)
                    .inner_margin(spacing::SP_SM)
                    .show(ui, |ui| {
                        ui.set_max_width(ui.available_width());
                        ui.set_min_height(editor_height);
                        ui.set_max_height(editor_height);
                        crate::ui::sequence_editor::show(ui, editor);
                    })
                    .response;

                let read_name = editor.document.data.sequence.name.clone();
                let read_sequence = editor.document.data.sequence.residues.clone();
                let selection = editor.selection();
                let selected_sequence = selection
                    .and_then(|(lo, hi)| editor.document.data.sequence.residues.get(lo..=hi))
                    .map(str::to_owned);

                response.container_context_menu(|ui| {
                    ui.label(RichText::new(&read_name).strong());
                    ui.separator();

                    if ui
                        .button(tr!(
                            "Open read in sequence viewer",
                            "Abrir lectura en el visor de secuencias"
                        ))
                        .clicked()
                    {
                        open_request = Some(OpenSequenceRequest {
                            name: read_name.clone(),
                            sequence: read_sequence.clone(),
                        });
                        ui.close();
                    }

                    if let (Some((lo, hi)), Some(sequence)) = (selection, selected_sequence.as_deref())
                        && ui
                            .button(trf!(
                                "Open selection {}–{} in sequence viewer",
                                "Abrir selección {}–{} en el visor de secuencias",
                                lo + 1,
                                hi + 1
                            ))
                            .clicked()
                    {
                        open_request = Some(OpenSequenceRequest {
                            name: trf!(
                                "{} (selection {}–{})",
                                "{} (selección {}–{})",
                                read_name,
                                lo + 1,
                                hi + 1
                            ),
                            sequence: sequence.to_owned(),
                        });
                        ui.close();
                    }
                });

                ui.add_space(spacing::SP_LG);
            }

            // Consensus positions are not read cycles: only the read selection applies.
            let highlight = state
                .editors
                .get(state.selected_read)
                .and_then(SequenceEditorState::selection)
                .map(|(start, end)| ChartHighlight::new(start, end));

            // Quality per position
            section_header(ui, tr!("Quality by position", "Calidad por posición"));
            ui.add_space(spacing::SP_XS);

            if !state.report.cycles.is_empty() {
                let fidelity_data: Vec<f32> =
                    state.report.cycles.iter().map(|c| c.fidelity * 100.0).collect();

                ui.label(RichText::new(tr!("Fidelity per cycle (%)", "Fidelidad por ciclo (%)")).size(13.0).color(p.fg));
                line_chart(
                    ui,
                    &[(tr!("Fidelity", "Fidelidad"), &fidelity_data, seq_colors::FIDELITY)],
                    tr!("Cycle", "Ciclo"),
                    tr!("Fidelity %", "Fidelidad %"),
                    Some((0.0, 100.0)),
                    &[],
                    180.0,
                    highlight,
                );

                ui.add_space(spacing::SP_MD);

                // Mean Q chart with reference lines
                let mean_q_data: Vec<f32> = state.report.cycles.iter().map(|c| c.mean_q).collect();
                ui.label(RichText::new(tr!("Mean Phred quality per cycle", "Calidad Phred media por ciclo")).size(13.0).color(p.fg));
                line_chart(
                    ui,
                    &[(tr!("Mean Q", "Q medio"), &mean_q_data, seq_colors::MEAN_Q)],
                    tr!("Cycle", "Ciclo"),
                    tr!("Phred quality", "Calidad Phred"),
                    None,
                    &[
                        (20.0, seq_colors::Q20_LINE, "Q20"),
                        (30.0, seq_colors::Q30_LINE, "Q30"),
                    ],
                    180.0,
                    highlight,
                );
            } else {
                ui.weak(tr!("No cycle data available.", "No hay datos de ciclos disponibles."));
            }

            ui.add_space(spacing::SP_LG);

            // Base composition
            section_header(ui, tr!("Base composition per cycle", "Composición de bases por ciclo"));
            ui.add_space(spacing::SP_XS);

            if !state.report.cycles.is_empty() {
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
                        (tr!("Other", "Otro"), &other_data, seq_colors::BASE_OTHER),
                    ],
                    tr!("Cycle", "Ciclo"),
                    "Bases",
                    200.0,
                    highlight,
                );
            } else {
                ui.weak(tr!("No per-cycle composition data.", "No hay datos de composición por ciclo."));
            }

            ui.add_space(spacing::SP_LG);

            // GC content per cycle (multi-line with fill like SnapGene).
            // A single read has 0 % or 100 % GC at each position, so show a
            // rolling window instead of a misleading binary spike chart.
            section_header(ui, tr!("GC and N content per cycle", "Contenido GC y N por ciclo"));
            ui.add_space(spacing::SP_XS);

            if !state.report.cycles.is_empty() {
                let gc_data = rolling_base_percentage(&state.report.cycles, GC_WINDOW, |c| c.g + c.c);
                let n_data = rolling_base_percentage(&state.report.cycles, GC_WINDOW, |c| c.n);

                ui.label(
                    RichText::new(trf!("GC % per cycle ({GC_WINDOW}-cycle moving average)", "GC % por ciclo (media móvil de {GC_WINDOW} ciclos)"
                    ))
                    .size(13.0)
                    .color(p.fg),
                );
                multi_line_chart(
                    ui,
                    &[
                        ("GC %", &gc_data, seq_colors::BASE_G),
                        ("N %", &n_data, seq_colors::BASE_N),
                    ],
                    tr!("Cycle", "Ciclo"),
                    tr!("Percentage", "Porcentaje"),
                    Some((0.0, 100.0)),
                    &[],
                    180.0,
                    true,
                    highlight,
                );
            } else {
                ui.weak(tr!("No per-cycle GC data.", "No hay datos de GC por ciclo."));
            }

            ui.add_space(spacing::SP_LG);

            // Distributions
            section_header(ui, tr!("Distributions", "Distribuciones"));
            ui.add_space(spacing::SP_XS);

            // Length histogram
            ui.label(RichText::new(tr!("Read length", "Longitud de lecturas")).size(13.0).color(p.fg));
            let len_bins: Vec<(String, u64)> = state
                .report
                .length_histogram
                .bins
                .iter()
                .enumerate()
                .filter(|(_, c)| **c > 0)
                .map(|(i, &c)| (length_bin_label(i), c))
                .collect();
            bar_chart(ui, &len_bins, tr!("Length (bp)", "Longitud (pb)"), tr!("Reads", "Lecturas"), 180.0, seq_colors::LENGTH_BAR);

            ui.add_space(spacing::SP_MD);

            // Quality histogram. Color by the actual Phred score, not by the
            // position among the non-empty bins.
            ui.label(RichText::new(tr!("Per-base quality (Phred)", "Calidad por base (Phred)")).size(13.0).color(p.fg));
            let colored_bins: Vec<_> = state
                .report
                .quality_histogram
                .bins
                .iter()
                .enumerate()
                .filter(|(_, count)| **count > 0)
                .map(|(q, &count)| (format!("Q{q}"), count, quality_color(q)))
                .collect();

            if !colored_bins.is_empty() {
                draw_colored_bar_chart(ui, &colored_bins, tr!("Phred quality", "Calidad Phred"), "Bases", 180.0);
            }

            ui.add_space(spacing::SP_MD);

            // GC histogram
            ui.label(RichText::new(tr!("GC content per read (%)", "Contenido GC por lectura (%)")).size(13.0).color(p.fg));
            let gc_bins: Vec<(String, u64)> = state.report.gc_histogram.bins
                .iter()
                .enumerate()
                .filter(|(_, c)| **c > 0)
                .map(|(i, &c)| (format!("{}%", i), c))
                .collect();
            bar_chart(ui, &gc_bins, "GC %", tr!("Reads", "Lecturas"), 180.0, seq_colors::GC_BAR);

            ui.add_space(spacing::SP_LG);

            // Files table
            section_header(ui, tr!("Analyzed files", "Archivos analizados"));
            ui.add_space(spacing::SP_XS);

            egui::Frame::new()
                .fill(p.surface)
                .stroke(egui::Stroke::new(1.0, p.border))
                .corner_radius(4.0)
                .inner_margin(spacing::SP_SM)
                .show(ui, |ui| {
                    // Sin sal propia comparte ID con el desplazamiento del visor de la lectura.
                    egui::ScrollArea::horizontal().id_salt("files_scroll").show(ui, |ui| {
                        ui.spacing_mut().item_spacing.x = spacing::SP_MD;
                        egui::Grid::new("files_table")
                            .striped(true)
                            .show(ui, |ui| {
                                // Header
                                for h in [tr!("File", "Archivo"), tr!("Reads", "Lecturas"), "Bases", tr!("Mean length", "Long. media"), "GC %", "Q30 %"] {
                                    ui.strong(h);
                                }
                                ui.end_row();

                                for f in &state.report.files {
                                    ui.label(f.path.file_name().unwrap_or_default().to_string_lossy().to_string());
                                    ui.label(grouped(f.reads));
                                    ui.label(grouped(f.bases));
                                    ui.label(trf!("{:.0} bp", "{:.0} pb", f.mean_length));
                                    ui.label(percent(f.gc_fraction, 1));
                                    ui.label(percent(f.q30_fraction, 1));
                                    ui.end_row();
                                }
                            });
                    });
                });

            ui.add_space(spacing::SP_LG);

            // Export actions
            section_header(ui, tr!("Export", "Exportar"));
            ui.add_space(spacing::SP_XS);

            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = spacing::SP_SM;

                if action_button(ui, tr!("Export report (Markdown)", "Exportar informe (Markdown)"), ActionKind::Secondary, true).clicked()
                    && let Some(path) = FileDialog::new()
                        .add_filter("Markdown", &["md"])
                        .set_file_name(format!("{}_sequencing_report.md", state.report.dataset_name))
                        .save_file()
                    {
                        let report = SequencingReport {
                            consensus: shown_consensus(
                                &state.report,
                                &state.consensus_without_kit,
                                state.keep_kit,
                            )
                            .cloned(),
                            ..state.report.clone()
                        };
                        let md = to_markdown(&report);
                        state.export_error = export_error(&path, &md);
                    }

                if action_button(ui, tr!("Export metrics (CSV)", "Exportar métricas (CSV)"), ActionKind::Secondary, true).clicked()
                    && let Some(path) = FileDialog::new()
                        .add_filter("CSV", &["csv"])
                        .set_file_name(format!("{}_cycles.csv", state.report.dataset_name))
                        .save_file()
                    {
                        let csv = cycles_to_csv(&state.report);
                        state.export_error = export_error(&path, &csv);
                    }
            });

            if let Some(error) = &state.export_error {
                ui.add_space(spacing::SP_SM);
                ui.colored_label(p.danger, error);
            }
        });

    if open_request.is_some() {
        state.pending_open = open_request;
    }

    close_tab
}

fn rolling_base_percentage(
    cycles: &[CycleMetrics],
    window: usize,
    numerator: impl Fn(&CycleMetrics) -> u64,
) -> Vec<f32> {
    if cycles.is_empty() {
        return Vec::new();
    }

    let radius = window.max(1) / 2;

    cycles
        .iter()
        .enumerate()
        .map(|(index, _)| {
            let start = index.saturating_sub(radius);
            let end = (index + radius + 1).min(cycles.len());
            let window = &cycles[start..end];

            let bases = window
                .iter()
                .map(|cycle| cycle.a + cycle.c + cycle.g + cycle.t + cycle.n + cycle.other)
                .sum::<u64>();

            if bases == 0 {
                0.0
            } else {
                let selected = window.iter().map(&numerator).sum::<u64>();
                selected as f32 / bases as f32 * 100.0
            }
        })
        .collect()
}

fn open_consensus_label() -> &'static str {
    tr!(
        "Open consensus in sequence viewer",
        "Abrir consenso en el visor de secuencias"
    )
}

/// Read-only consensus text with click/drag selection and a context menu.
///
/// Returns a document-open request when the user chooses an entry from the
/// right-click menu.
fn selectable_sequence_text(
    ui: &mut Ui,
    sequence: &str,
    width: f32,
    color: Color32,
    selection: &mut SequenceSelection,
    full_name: &str,
) -> Option<OpenSequenceRequest> {
    if sequence.is_empty() {
        ui.weak(tr!("Empty sequence.", "Secuencia vacía."));
        return None;
    }

    let font = egui::FontId::monospace(12.0);
    let probe = ui
        .painter()
        .layout_no_wrap("0000000000".to_owned(), font.clone(), color);
    let char_width = (probe.size().x / 10.0).max(1.0);
    let row_height = probe.size().y.max(1.0);
    let padding = 4.0;
    let columns = ((width - padding * 2.0) / char_width).floor().max(1.0) as usize;
    let rows = sequence.len().div_ceil(columns).max(1);
    let height = rows as f32 * row_height + padding * 2.0;

    let (rect, response) =
        ui.allocate_exact_size(Vec2::new(width, height), egui::Sense::click_and_drag());
    response.widget_info(|| {
        egui::WidgetInfo::labeled(
            egui::Role::Canvas,
            true,
            match selection.range() {
                Some((lo, hi)) => trf!(
                    "Consensus sequence: {} bases, selected {}–{}",
                    "Secuencia consenso: {} bases, seleccionadas {}–{}",
                    sequence.len(),
                    lo + 1,
                    hi + 1
                ),
                None => trf!(
                    "Consensus sequence: {} bases",
                    "Secuencia consenso: {} bases",
                    sequence.len()
                ),
            },
        )
    });
    let painter = ui.painter_at(rect);
    let selection_color = ui.visuals().selection.bg_fill;

    if let Some((lo, hi)) = selection.range() {
        let lo = lo.min(sequence.len() - 1);
        let hi = hi.min(sequence.len() - 1);

        for row in 0..rows {
            let row_start = row * columns;
            let row_end = (row_start + columns).min(sequence.len());
            if row_start >= row_end {
                break;
            }

            let selected_start = lo.max(row_start);
            let selected_end = hi.min(row_end - 1);
            if selected_start > selected_end {
                continue;
            }

            let start_col = selected_start - row_start;
            let end_col = selected_end - row_start + 1;
            let x = rect.min.x + padding + start_col as f32 * char_width;
            let y = rect.min.y + padding + row as f32 * row_height;

            painter.rect_filled(
                Rect::from_min_max(
                    Pos2::new(x, y),
                    Pos2::new(
                        rect.min.x + padding + end_col as f32 * char_width,
                        y + row_height,
                    ),
                ),
                0.0,
                selection_color,
            );
        }
    }

    for row in 0..rows {
        let start = row * columns;
        let end = (start + columns).min(sequence.len());
        if start >= end {
            break;
        }

        painter.text(
            Pos2::new(
                rect.min.x + padding,
                rect.min.y + padding + row as f32 * row_height,
            ),
            egui::Align2::LEFT_TOP,
            &sequence[start..end],
            font.clone(),
            color,
        );
    }

    if response.hovered() {
        ui.ctx().set_cursor_icon(egui::CursorIcon::Text);
    }

    if let Some(position) = response.interact_pointer_pos() {
        let index_at = |position: Pos2| {
            let relative = position - (rect.min + Vec2::splat(padding));
            let row = (relative.y.max(0.0) / row_height).floor() as usize;
            let column = (relative.x.max(0.0) / char_width).floor() as usize;
            (row.min(rows - 1) * columns + column.min(columns - 1)).min(sequence.len() - 1)
        };
        let index = index_at(position);

        if response.drag_started() {
            let origin = ui
                .ctx()
                .input(|input| input.pointer.press_origin())
                .unwrap_or(position);
            selection.start_at(index_at(origin));
        } else if response.dragged() {
            selection.head = index;
        } else if response.clicked()
            || (response.secondary_clicked()
                && !selection
                    .range()
                    .is_some_and(|(lo, hi)| (lo..=hi).contains(&index)))
        {
            selection.start_at(index);
        }
    }

    let selected = selection
        .range()
        .map(|(lo, hi)| (lo.min(sequence.len() - 1), hi.min(sequence.len() - 1)));
    let mut request = None;

    response.context_menu(|ui| {
        ui.label(RichText::new(full_name).strong());
        ui.weak(trf!("{} bp", "{} pb", sequence.len()));
        ui.separator();

        if ui.button(open_consensus_label()).clicked() {
            request = Some(OpenSequenceRequest {
                name: full_name.to_owned(),
                sequence: sequence.to_owned(),
            });
            ui.close();
        }

        if let Some((lo, hi)) = selected
            && ui
                .button(trf!(
                    "Open selection {}–{} in sequence viewer",
                    "Abrir selección {}–{} en el visor de secuencias",
                    lo + 1,
                    hi + 1
                ))
                .clicked()
        {
            request = Some(OpenSequenceRequest {
                name: trf!(
                    "{full_name} (selection {}–{})",
                    "{full_name} (selección {}–{})",
                    lo + 1,
                    hi + 1
                ),
                sequence: sequence[lo..=hi].to_owned(),
            });
            ui.close();
        }

        ui.separator();
        if ui
            .button(tr!("Copy sequence", "Copiar secuencia"))
            .clicked()
        {
            ui.ctx().copy_text(sequence.to_owned());
            ui.close();
        }
        if let Some((lo, hi)) = selected
            && ui
                .button(trf!(
                    "Copy selection {}–{}",
                    "Copiar selección {}–{}",
                    lo + 1,
                    hi + 1
                ))
                .clicked()
        {
            ui.ctx().copy_text(sequence[lo..=hi].to_owned());
            ui.close();
        }
    });

    request
}

fn sequence_text(ui: &mut Ui, sequence: &str, width: f32, color: Color32) {
    let font = egui::FontId::monospace(12.0);
    let char_width = ui
        .painter()
        .layout_no_wrap("MMMMMMMMMM".to_owned(), font.clone(), color)
        .size()
        .x
        / 10.0;

    let columns = ((width - 16.0) / char_width.max(1.0)).floor().max(1.0) as usize;
    let mut wrapped = String::with_capacity(sequence.len() + sequence.len() / columns + 1);

    for (index, base) in sequence.chars().enumerate() {
        if index > 0 && index % columns == 0 {
            wrapped.push('\n');
        }
        wrapped.push(base);
    }

    ui.add(
        egui::Label::new(
            RichText::new(wrapped)
                .size(12.0)
                .family(egui::FontFamily::Monospace)
                .color(color),
        )
        .wrap_mode(egui::TextWrapMode::Wrap),
    );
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
    let margin_top = 24.0;
    let margin_right = 15.0;

    let plot_rect = Rect::from_min_max(
        Pos2::new(rect.min.x + margin_left, rect.min.y + margin_top),
        Pos2::new(rect.max.x - margin_right, rect.max.y - margin_bottom),
    );

    let max = bins.iter().map(|(_, v, _)| *v).max().unwrap_or(1);
    paint_count_scale(&painter, plot_rect, max, p.fg_muted);
    let max_count = max as f32;
    let slot_width = plot_rect.width() / bins.len() as f32;
    let bar_width = slot_width * 0.8;
    let label_step = (bins.len() / 10).max(1);

    for (i, (label, count, color)) in bins.iter().enumerate() {
        let x = plot_rect.min.x + i as f32 * slot_width + slot_width * 0.1;
        let h = (*count as f32 / max_count) * plot_rect.height();
        let bar_rect = Rect::from_min_max(
            Pos2::new(x, plot_rect.max.y - h),
            Pos2::new(x + bar_width, plot_rect.max.y),
        );
        painter.rect_filled(bar_rect, 1.0, *color);

        if bins.len() <= 20 || i % label_step == 0 {
            painter.text(
                Pos2::new(x + bar_width / 2.0, plot_rect.max.y + 8.0),
                egui::Align2::CENTER_TOP,
                label,
                egui::FontId::proportional(9.0),
                p.fg_muted,
            );
        }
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
        rect.min + Vec2::new(8.0, 4.0),
        egui::Align2::LEFT_TOP,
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
    use crate::analysis::sequencing::report::SequencingReadView;
    use crate::analysis::sequencing::{
        CycleMetrics, FileSummary, Histogram, SequencingReport, SequencingTotals,
    };
    use crate::formats::abi::ChromatogramData;
    use std::path::PathBuf;

    #[test]
    fn quality_histogram_colors_use_the_phred_score() {
        assert_eq!(quality_color(19), seq_colors::QUALITY_LOW);
        assert_eq!(quality_color(20), seq_colors::QUALITY_MID);
        assert_eq!(quality_color(29), seq_colors::QUALITY_MID);
        assert_eq!(quality_color(30), seq_colors::QUALITY_HIGH);
    }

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
                count: 0,
            },
            length_histogram: Histogram {
                bins: vec![0; 101],
                count: 100,
            },
            gc_histogram: Histogram {
                bins: vec![0; 101],
                count: 100,
            },
            warnings: vec![],
            consensus: None,
            reads: Vec::new(),
            paired_consensuses: Vec::new(),
            shotgun: None,
        }
    }

    #[test]
    fn test_sequencing_results_state() {
        let report = make_test_report();
        let state = SequencingResultsState::new(report);
        assert_eq!(state.report.dataset_name, "test");
        assert!(state.editors.is_empty());
    }

    #[test]
    fn read_with_traces_exposes_the_sequence_editor() {
        let mut report = make_test_report();
        report.reads = vec![SequencingReadView {
            name: "A_forward".to_string(),
            path: PathBuf::from("A_forward.ab1"),
            sequence: "ACGT".to_string(),
            quality: vec![30; 4],
            chromatogram: Some(ChromatogramData {
                a: vec![0; 40],
                c: vec![0; 40],
                g: vec![0; 40],
                t: vec![0; 40],
                base_positions: vec![0.0, 10.0, 20.0, 30.0],
            }),
        }];

        let state = SequencingResultsState::new(report);
        assert_eq!(state.editors.len(), 1);
    }

    fn results_harness(
        report: SequencingReport,
    ) -> egui_kittest::Harness<'static, (SequencingResultsState, Option<OpenSequenceRequest>)> {
        egui_kittest::Harness::builder()
            .with_size(egui::vec2(900.0, 1600.0))
            .with_accessibility_check(false)
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui_state(
                |ui, (state, request)| {
                    show(ui, state, true);
                    if let Some(new) = state.take_open_request() {
                        *request = Some(new);
                    }
                },
                (SequencingResultsState::new(report), None),
            )
    }

    fn mapped_report() -> SequencingReport {
        let mut report = make_test_report();
        report.shotgun = Some(crate::ui::sequencing_mapping::tests::shotgun_with_mapping());
        report
    }

    #[test]
    fn clicking_a_variant_requests_the_reference_position() {
        use egui_kittest::kittest::Queryable;

        let sequence = crate::model::Sequence::new_empty(crate::model::SeqKind::Dna);
        let mut harness = results_harness(mapped_report());
        harness.state_mut().0 =
            SequencingResultsState::new(mapped_report()).with_reference(Some((DocId(7), sequence)));
        harness.run_steps(3);
        harness.get_by_label("150").click();
        harness.run_steps(2);
        assert_eq!(harness.state_mut().0.take_goto(), Some((DocId(7), 149)));
    }

    #[test]
    fn consensus_button_asks_for_a_document_unless_truncated() {
        use egui_kittest::kittest::Queryable;

        let mut sequence = crate::model::Sequence::new_empty(crate::model::SeqKind::Dna);
        sequence.residues = "ACGT".repeat(750);
        let mut harness = results_harness(mapped_report());
        harness.state_mut().0 = SequencingResultsState::new(mapped_report())
            .with_reference(Some((DocId(7), sequence.clone())));
        harness.run_steps(3);
        harness.get_by_label("Open consensus as document").click();
        harness.run_steps(2);
        let consensus = harness.state_mut().0.take_consensus_document().unwrap();
        assert_eq!(consensus.residues.len(), 3000);
        assert!(consensus.residues.contains('N'));

        let mut report = mapped_report();
        report
            .shotgun
            .as_mut()
            .unwrap()
            .mapping
            .as_mut()
            .unwrap()
            .variants_truncated = true;
        harness.state_mut().0 =
            SequencingResultsState::new(report).with_reference(Some((DocId(7), sequence)));
        harness.run_steps(3);
        harness.get_by_label("Open consensus as document").click();
        harness.run_steps(2);
        assert!(harness.state_mut().0.take_consensus_document().is_none());
    }

    #[test]
    fn opening_a_circular_contig_makes_a_circular_document() {
        use egui_kittest::kittest::Queryable;

        let mut report = make_test_report();
        report.shotgun = Some(crate::ui::sequencing_assembly::tests::shotgun_with_assembly());
        let mut harness = results_harness(report);
        harness.run_steps(3);
        harness.get_all_by_label("Open").next().unwrap().click();
        harness.run_steps(2);
        let contig = harness.state_mut().0.take_contig_document().unwrap();
        assert_eq!(contig.name, "contig_1");
        assert_eq!(contig.topology, crate::model::Topology::Circular);
        assert_eq!(contig.residues.len(), 2000);
    }

    #[test]
    fn report_without_mapping_has_no_mapping_section() {
        use egui_kittest::kittest::Queryable;

        let mut report = mapped_report();
        report.shotgun.as_mut().unwrap().mapping = None;
        let mut harness = results_harness(report);
        harness.run_steps(3);
        harness.get_by_label("Shotgun");
        assert!(harness.query_by_label_contains("Mapping to").is_none());

        let mut harness = results_harness(mapped_report());
        harness.run_steps(3);
        harness.get_by_label("Mapping to pUC19");
    }

    #[test]
    fn read_selector_switches_reads() {
        use egui_kittest::kittest::Queryable;

        let read = |name: &str| SequencingReadView {
            name: name.to_string(),
            path: PathBuf::from(format!("{name}.ab1")),
            sequence: "ACGT".to_string(),
            quality: vec![30; 4],
            chromatogram: Some(ChromatogramData {
                a: vec![1; 40],
                c: vec![1; 40],
                g: vec![1; 40],
                t: vec![1; 40],
                base_positions: vec![0.0, 10.0, 20.0, 30.0],
            }),
        };
        let mut report = make_test_report();
        report.reads = vec![read("A_forward"), read("A_reverse")];
        let mut harness = results_harness(report);
        harness.run_steps(3);
        assert_eq!(harness.state().0.editors.len(), 2);

        harness.get_by_role(egui::accesskit::Role::ComboBox).click();
        harness.run_steps(3);
        harness.get_by_label("A_reverse").click();
        harness.run_steps(3);

        assert_eq!(harness.state().0.selected_read, 1);
    }

    #[test]
    fn read_button_opens_the_edited_residues() {
        use egui_kittest::kittest::Queryable;

        let mut report = make_test_report();
        report.reads = vec![SequencingReadView {
            name: "A_forward".to_string(),
            path: PathBuf::from("A_forward.ab1"),
            sequence: "ACGT".to_string(),
            quality: vec![30; 4],
            chromatogram: Some(ChromatogramData {
                a: vec![1; 40],
                c: vec![1; 40],
                g: vec![1; 40],
                t: vec![1; 40],
                base_positions: vec![0.0, 10.0, 20.0, 30.0],
            }),
        }];
        let mut harness = results_harness(report);
        harness.run_steps(3);
        harness.state_mut().0.editors[0]
            .document
            .data
            .sequence
            .residues = "ACGTA".to_string();

        harness.get_by_label("Open read in a new tab").click();
        harness.run_steps(3);

        let request = harness.state().1.as_ref().expect("open request");
        assert_eq!(request.name, "A_forward");
        assert_eq!(request.sequence, "ACGTA");
    }

    #[test]
    fn warnings_come_before_the_chromatogram() {
        use egui_kittest::kittest::Queryable;

        let mut report = make_test_report();
        report.reads = vec![SequencingReadView {
            name: "A_forward".to_string(),
            path: PathBuf::from("A_forward.ab1"),
            sequence: "ACGT".to_string(),
            quality: vec![30; 4],
            chromatogram: Some(ChromatogramData {
                a: vec![1; 40],
                c: vec![1; 40],
                g: vec![1; 40],
                t: vec![1; 40],
                base_positions: vec![0.0, 10.0, 20.0, 30.0],
            }),
        }];
        report.warnings = vec![
            crate::analysis::sequencing::SequencingWarning::ConsensusPartial {
                used: 1,
                sampled: 2,
            },
        ];
        let mut harness = results_harness(report);
        harness.run_steps(3);

        let warning = harness
            .get_by_label_contains("The consensus matches")
            .rect();
        let chromatogram = harness.get_by_label("Sequence and chromatogram").rect();
        assert!(warning.top() < chromatogram.top());
    }

    #[test]
    fn consensus_button_requests_open() {
        use egui_kittest::kittest::Queryable;

        let mut report = make_test_report();
        report.consensus = Some(crate::analysis::sequencing::report::ConsensusSequence {
            sequence: "ACGT".to_string(),
            length: 4,
            quality: vec![30.0; 4],
            confidence: vec![1.0; 4],
            coverage: vec![1; 4],
            ambiguities: vec!['A', 'C', 'G', 'T'],
            reads_used: 0,
            reads_sampled: 0,
            kit_trim: None,
            kit_removed: false,
        });
        let mut harness = results_harness(report);
        harness.run_steps(3);

        harness.get_by_label(open_consensus_label()).click();
        harness.run_steps(3);

        let request = harness.state().1.as_ref().expect("open request");
        assert_eq!(request.sequence, "ACGT");
    }

    #[test]
    fn consensus_card_shows_read_support() {
        use egui_kittest::kittest::Queryable;

        let mut report = make_test_report();
        report.consensus = Some(crate::analysis::sequencing::report::ConsensusSequence {
            sequence: "ACGT".to_string(),
            length: 4,
            quality: vec![30.0; 4],
            confidence: vec![1.0; 4],
            coverage: vec![1; 4],
            ambiguities: vec!['A', 'C', 'G', 'T'],
            reads_used: 23,
            reads_sampled: 25,
            kit_trim: None,
            kit_removed: false,
        });
        let mut harness = results_harness(report);
        harness.run_steps(3);

        harness.get_by_label_contains("23 of 25");
    }

    #[test]
    fn paired_button_requests_a_document() {
        use egui_kittest::kittest::Queryable;

        let mut report = make_test_report();
        report.paired_consensuses = vec![crate::analysis::sequencing::report::PairedConsensus {
            name: "A_forward + A_reverse".to_string(),
            sequence: "ACMGT".to_string(),
            quality: vec![30.0; 5],
            confidence: vec![1.0; 5],
            coverage: vec![2; 5],
        }];
        let mut harness = results_harness(report);
        harness.run_steps(3);

        harness.get_by_label("Open consensus in a new tab").click();
        harness.run_steps(3);

        let request = harness.state().1.as_ref().expect("open request");
        assert_eq!(request.name, "A_forward + A_reverse (consensus)");
        assert_eq!(request.sequence, "ACMGT");
    }

    const KIT_INSERT: &str = "GATTCAGGCATAGCTTACGGATCCAGTTGACACGTAGGCTAACCGTTAGCAATGCGTCAT";

    /// BC07 + tails around `KIT_INSERT`, 49 bases per end.
    fn kit_report() -> SequencingReport {
        let bc07 = "GTGTTACCGTGGGAATGAATCCTT";
        let rc = |s| crate::analysis::iupac::reverse_complement(s, false);
        let sequence = format!(
            "GAC{bc07}TTTCTGTTGGTGCTGATATTGC{KIT_INSERT}{}{}GTC",
            rc("ACTTGCCTGTCGCTCTATCTTC"),
            rc(bc07)
        );
        let len = sequence.len();
        let mut report = make_test_report();
        report.consensus = Some(ConsensusSequence {
            length: len,
            quality: vec![30.0; len],
            confidence: vec![1.0; len],
            coverage: vec![1; len],
            ambiguities: sequence.chars().collect(),
            sequence,
            reads_used: 23,
            reads_sampled: 25,
            kit_trim: Some(crate::analysis::sequencing::report::KitTrim {
                start: 49,
                end: 49,
                ..Default::default()
            }),
            kit_removed: false,
        });
        report
    }

    #[test]
    fn kit_toggle_switches_the_shown_consensus() {
        use egui_kittest::kittest::Queryable;

        let report = kit_report();
        let full = report.consensus.as_ref().unwrap().sequence.clone();
        let mut harness = results_harness(report);
        harness.run_steps(3);

        harness.get_by_label(open_consensus_label()).click();
        harness.run_steps(3);
        assert_eq!(harness.state().1.as_ref().unwrap().sequence, KIT_INSERT);

        harness
            .get_by_label("Remove ONT barcodes and tails")
            .click();
        harness.run_steps(3);
        harness.get_by_label(open_consensus_label()).click();
        harness.run_steps(3);
        assert_eq!(harness.state().1.as_ref().unwrap().sequence, full);
    }

    #[test]
    fn kit_toggle_hidden_without_kit_ends() {
        use egui_kittest::kittest::Queryable;

        let mut report = kit_report();
        report.consensus.as_mut().unwrap().kit_trim = None;
        let mut harness = results_harness(report);
        harness.run_steps(3);

        harness.get_by_label(open_consensus_label());
        assert!(
            harness
                .query_by_label("Remove ONT barcodes and tails")
                .is_none()
        );
    }

    #[test]
    fn copy_sequence_copies_the_shown_consensus() {
        use egui_kittest::kittest::Queryable;

        let mut harness = results_harness(kit_report());
        harness.run_steps(3);

        // El texto está pintado, sin etiqueta: se pulsa justo debajo del resumen del kit.
        let summary = harness.get_by_label_contains("ONT kit sequences").rect();
        let position = summary.left_bottom() + egui::vec2(20.0, 20.0);
        harness.hover_at(position);
        for pressed in [true, false] {
            harness.event(egui::Event::PointerButton {
                pos: position,
                button: egui::PointerButton::Secondary,
                pressed,
                modifiers: egui::Modifiers::NONE,
            });
        }
        harness.run_steps(3);
        harness.get_by_label("Copy sequence").click();

        // El comando solo está en la salida del fotograma que atiende el clic.
        let mut copied = None;
        for _ in 0..3 {
            harness.step();
            for command in &harness.output().platform_output.commands {
                if let egui::OutputCommand::CopyText(text) = command {
                    copied = Some(text.clone());
                }
            }
        }
        assert_eq!(copied.as_deref(), Some(KIT_INSERT));
    }

    #[derive(Default)]
    struct SelectionTestState {
        selection: SequenceSelection,
        request: Option<OpenSequenceRequest>,
    }

    #[test]
    fn consensus_selection_opens_menu_and_returns_a_request() {
        use egui_kittest::Harness;
        use egui_kittest::kittest::Queryable;

        let sequence = "ACGT".repeat(25);
        let expected_sequence = sequence.clone();
        let mut harness = Harness::builder()
            .with_size(egui::vec2(600.0, 120.0))
            .build_ui_state(
                move |ui, state| {
                    if let Some(request) = selectable_sequence_text(
                        ui,
                        &sequence,
                        500.0,
                        egui::Color32::WHITE,
                        &mut state.selection,
                        "consenso",
                    ) {
                        state.request = Some(request);
                    }
                },
                SelectionTestState::default(),
            );

        harness.run();

        let position = egui::pos2(20.0, 10.0);
        harness.event(egui::Event::PointerMoved(position));
        harness.event(egui::Event::PointerButton {
            pos: position,
            button: egui::PointerButton::Secondary,
            pressed: true,
            modifiers: egui::Modifiers::NONE,
        });
        harness.event(egui::Event::PointerButton {
            pos: position,
            button: egui::PointerButton::Secondary,
            pressed: false,
            modifiers: egui::Modifiers::NONE,
        });
        harness.run();

        assert!(harness.state().selection.range().is_some());
        harness.get_by_label(open_consensus_label()).click();
        harness.run();

        let request = harness.state().request.as_ref().expect("open request");
        assert_eq!(request.name, "consenso");
        assert_eq!(request.sequence, expected_sequence);
    }

    #[test]
    fn sequencing_switches_to_spanish() {
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        assert_eq!(
            open_consensus_label(),
            "Abrir consenso en el visor de secuencias"
        );
        let markdown = to_markdown(&make_test_report());
        assert!(markdown.starts_with("# Informe de secuenciación: test"));
    }

    #[test]
    fn consensus_drag_selects_a_range_of_bases() {
        use egui_kittest::Harness;

        let sequence = "ACGT".repeat(25);
        let mut harness = Harness::builder()
            .with_size(egui::vec2(600.0, 120.0))
            .build_ui_state(
                move |ui, state: &mut SequenceSelection| {
                    selectable_sequence_text(
                        ui,
                        &sequence,
                        500.0,
                        egui::Color32::WHITE,
                        state,
                        "consenso",
                    );
                },
                SequenceSelection::default(),
            );
        harness.run();

        let start = egui::pos2(30.0, 10.0);
        let end = egui::pos2(130.0, 10.0);
        harness.hover_at(start);
        harness.drag_at(start);
        harness.run();
        harness.hover_at(end);
        harness.run();
        harness.drop_at(end);
        harness.run();

        let (lo, hi) = harness.state().range().expect("drag selection");
        assert!(hi > lo, "expected a multi-base range, got {lo}–{hi}");
    }

    #[test]
    fn consensus_selection_normalizes_dragged_ranges() {
        let mut selection = SequenceSelection::default();
        assert_eq!(selection.range(), None);

        selection.start_at(8);
        selection.head = 3;
        assert_eq!(selection.range(), Some((3, 8)));

        selection.start_at(4);
        assert_eq!(selection.range(), Some((4, 4)));
    }

    fn cycle(a: u64, c: u64, g: u64, t: u64, n: u64) -> CycleMetrics {
        CycleMetrics {
            cycle: 1,
            reads: a + c + g + t + n,
            a,
            c,
            g,
            t,
            n,
            other: 0,
            mean_q: 30.0,
            fidelity: 0.999,
        }
    }

    #[test]
    fn rolling_percentages_smooth_single_read_cycles() {
        let cycles = vec![
            cycle(0, 0, 1, 0, 0),
            cycle(0, 0, 0, 1, 0),
            cycle(0, 0, 1, 0, 0),
            cycle(0, 0, 1, 0, 0),
        ];

        let gc = rolling_base_percentage(&cycles, 1, |c| c.g + c.c);
        let smoothed = rolling_base_percentage(&cycles, 3, |c| c.g + c.c);
        let n = rolling_base_percentage(&cycles, 3, |c| c.n);

        assert_eq!(gc, vec![100.0, 0.0, 100.0, 100.0]);
        assert!((smoothed[1] - 200.0 / 3.0).abs() < 0.01);
        assert!(n.iter().all(|value| *value == 0.0));
    }

    #[test]
    fn rolling_percentage_handles_empty_and_zero_coverage() {
        assert!(rolling_base_percentage(&[], 3, |c| c.g + c.c).is_empty());

        let cycles = vec![cycle(0, 0, 0, 0, 0), cycle(0, 0, 0, 0, 0)];
        assert!(
            rolling_base_percentage(&cycles, 3, |c| c.g + c.c)
                .iter()
                .all(|value| *value == 0.0)
        );
    }

    #[test]
    fn base_count_follows_the_language() {
        use crate::i18n::{Lang, set_lang};

        assert_eq!(base_count(950), "950 bp");
        assert_eq!(base_count(12_345), "12,345 bp");
        assert_eq!(base_count(1_234_567), "1.2 Mb");
        assert_eq!(base_count(3_400_000_000), "3.4 Gb");
        assert_eq!(grouped(883_678), "883,678");
        assert_eq!(percent(0.455, 1), "45.5%");
        set_lang(Lang::Es);
        assert_eq!(grouped(883_678), "883.678");
        assert_eq!(percent(0.455, 1), "45,5%");
        assert_eq!(base_count(12_345), "12.345 pb");
        assert_eq!(base_count(1_234_567), "1,2 Mb");
        set_lang(Lang::En);
    }

    #[test]
    fn the_consensus_canvas_is_announced() {
        use egui_kittest::kittest::Queryable;
        crate::i18n::set_lang(crate::i18n::Lang::En);
        let sequence = "ACGT".repeat(25);
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(600.0, 120.0))
            .with_accessibility_check(false)
            .build_ui_state(
                move |ui, state: &mut SequenceSelection| {
                    selectable_sequence_text(
                        ui,
                        &sequence,
                        500.0,
                        egui::Color32::WHITE,
                        state,
                        "consenso",
                    );
                },
                SequenceSelection::default(),
            );
        harness.run();
        harness.get_by_label_contains("Consensus sequence: 100 bases");
    }
}
