//! Sequencing analysis results page.

use crate::analysis::sequencing::histogram::length_bin_bounds;
use crate::analysis::sequencing::report::{ConsensusSequence, Histogram};
use crate::analysis::sequencing::{
    CycleMetrics, SequencingReport, consensus_sequence, contig_sequence, cycles_to_csv,
    display_names, to_markdown, variants_to_csv,
};
use crate::model::Sequence;
use crate::ui::charts::{
    Bar, ChartHighlight, bar_chart, composition_chart, grouped, histogram_bars, line_chart,
    multi_line_chart, rebin, seq_colors,
};
use crate::ui::colors::base_color;
use crate::ui::layout::{ActionKind, action_button, primary_action, section_header};
use crate::ui::sequence_editor::SequenceEditorState;
use crate::ui::sequencing_assembly::AssemblyAction;
use crate::ui::sequencing_mapping::MappingAction;
use crate::ui::seqview::DocId;
use crate::ui::theme::{palette, spacing};
use eframe::egui::{self, Color32, Pos2, Rect, RichText, Ui, Vec2};
use rfd::FileDialog;
use std::collections::HashMap;
use std::path::{Path, PathBuf};

/// Window used to smooth per-cycle GC/N percentages.
const GC_WINDOW: usize = 31;

/// Height of the scrolling sequence viewers of the shotgun results.
const VIEWER_HEIGHT: f32 = 220.0;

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
    /// Etiqueta de cada vista de `editors` (nombre de la lectura, con carpeta si hay homónimas).
    editor_labels: Vec<String>,
    /// Ruta completa de cada vista de `editors`, para el tooltip.
    editor_paths: Vec<PathBuf>,
    /// Etiqueta de cada archivo de `report.files` (carpeta solo si hay colisión).
    file_labels: Vec<String>,
    /// Archivo elegido en el selector «Todos / archivo»; `None` es «Todos».
    pub file_filter: Option<usize>,
    /// Selection in the consensus sequence, also highlighted in the charts.
    consensus_selection: SequenceSelection,
    /// Selection of every other sequence viewer on the page, by viewer.
    selections: HashMap<String, SequenceSelection>,
    /// Assembled contig shown in the viewer, 0-based.
    selected_contig: usize,
    /// Consensus of the mapping and its number of N, built once with the reference.
    mapping_consensus: Option<(Sequence, usize)>,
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
        let mapping = self
            .report
            .shotgun
            .as_ref()
            .and_then(|s| s.mapping.as_ref());
        self.mapping_consensus = mapping
            .filter(|m| !m.variants_truncated)
            .zip(self.reference.as_ref())
            .map(|(mapping, (_, reference))| {
                let consensus = consensus_sequence(reference, mapping);
                let n = consensus.residues.matches(['N', 'n']).count();
                (consensus, n)
            });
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
        let with_traces: Vec<_> = report
            .reads
            .iter()
            .filter(|read| {
                read.chromatogram
                    .as_ref()
                    .is_some_and(|c| !c.base_positions.is_empty())
            })
            .collect();
        let editor_paths: Vec<PathBuf> = with_traces.iter().map(|r| r.path.clone()).collect();
        let names: Vec<String> = with_traces.iter().map(|r| r.name.clone()).collect();
        let editor_labels = read_labels(&names, &editor_paths);
        let file_labels = display_names(
            &report
                .files
                .iter()
                .map(|f| f.path.clone())
                .collect::<Vec<_>>(),
        );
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
            editor_labels,
            editor_paths,
            file_labels,
            file_filter: None,
            selected_read: 0,
            consensus_selection: SequenceSelection::default(),
            selections: HashMap::new(),
            selected_contig: 0,
            mapping_consensus: None,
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

/// Etiquetas de lecturas: el nombre de cada una y, si hay nombres repetidos, el de
/// `display_names` (con carpeta) para esas lecturas.
pub(crate) fn read_labels(names: &[String], paths: &[PathBuf]) -> Vec<String> {
    let by_path = display_names(paths);
    names
        .iter()
        .enumerate()
        .map(|(i, name)| {
            let repeated = names.iter().filter(|n| *n == name).count() > 1;
            if repeated && !paths[i].as_os_str().is_empty() {
                by_path[i].clone()
            } else {
                name.clone()
            }
        })
        .collect()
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

fn export_fasta(file_name: String, contents: &str, error: &mut Option<String>) {
    if let Some(path) = FileDialog::new()
        .add_filter("FASTA", &["fasta", "fa", "fas"])
        .set_file_name(file_name)
        .save_file()
    {
        *error = export_error(&path, contents);
    }
}

fn export_consensus(dataset: &str, consensus: &ConsensusSequence, error: &mut Option<String>) {
    export_fasta(
        format!("{dataset}_consensus.fasta"),
        &consensus.to_fasta(&format!("{dataset}_consensus")),
        error,
    );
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

/// Most bars of a histogram: a bar per pixel is unreadable and slow.
const HISTOGRAM_BARS: usize = 100;

fn quality_class(score: usize) -> &'static str {
    match score {
        30.. => tr!("high", "alta"),
        20.. => tr!("medium", "media"),
        _ => tr!("low", "baja"),
    }
}

/// Read lengths on a continuous axis, with the reads beyond the last bin as a final bar.
fn length_bars(histogram: &Histogram) -> Vec<Bar> {
    let bins = &histogram.bins;
    let overflow = histogram.count.saturating_sub(bins.iter().sum::<u64>());
    let limit = bins
        .len()
        .checked_sub(1)
        .map_or(0, |last| length_bin_bounds(last).1 + 1);
    let text = if limit >= 1000 {
        format!(">{} kb", limit / 1000)
    } else {
        format!(">{limit} bp")
    };
    histogram_bars(
        &rebin(bins, length_bin_bounds, HISTOGRAM_BARS),
        (overflow > 0).then_some((overflow, text)),
        tr!("bp", "pb"),
        &|v| grouped(v as u64),
        &|_| None,
    )
}

fn quality_bars(histogram: &Histogram) -> Vec<Bar> {
    let mut bars = histogram_bars(
        &rebin(&histogram.bins, |i| (i, i), HISTOGRAM_BARS),
        None,
        "",
        &|q| format!("Q{q}"),
        &|q| Some(quality_color(q)),
    );
    // Range starts at the first non-empty score, so the class comes from the colour's score.
    let first = histogram.bins.iter().position(|&c| c > 0).unwrap_or(0);
    for (offset, bar) in bars.iter_mut().enumerate() {
        bar.tip = format!("{} ({})", bar.tip, quality_class(first + offset));
    }
    bars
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
            if crate::ui::layout::svg_action(
                ui,
                crate::ui::icons::close(),
                tr!("Close tab", "Cerrar pestaña"),
            )
            .clicked()
            {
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
                                                display_names(std::slice::from_ref(path))[0]
                                            ))
                                            .color(p.warning),
                                        )
                                        .wrap(),
                                    )
                                    .on_hover_text(path.display().to_string());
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
                                crate::analysis::sequencing::SequencingWarning::EmptyReads { count } => {
                                    ui.add(
                                        egui::Label::new(
                                            RichText::new(format!("⚠ {}", crate::analysis::sequencing::empty_reads_text(*count)))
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
                                crate::analysis::sequencing::SequencingWarning::NoQualityValues { file } => {
                                    ui.add(
                                        egui::Label::new(
                                            RichText::new(format!("⚠ {}", crate::analysis::sequencing::no_quality_text(file)))
                                                .color(p.warning),
                                        )
                                        .wrap(),
                                    );
                                }
                                crate::analysis::sequencing::SequencingWarning::SuspectedPhred64 { file } => {
                                    ui.add(
                                        egui::Label::new(
                                            RichText::new(format!("⚠ {}", crate::analysis::sequencing::suspected_phred64_text(file)))
                                                .color(p.warning),
                                        )
                                        .wrap(),
                                    );
                                }
                                crate::analysis::sequencing::SequencingWarning::MultipleSamples { files } => {
                                    ui.add(
                                        egui::Label::new(
                                            RichText::new(format!("⚠ {}", crate::analysis::sequencing::multiple_samples_text(*files)))
                                                .color(p.warning),
                                        )
                                        .wrap(),
                                    );
                                }
                                crate::analysis::sequencing::SequencingWarning::MixedTechnologies { short, long } => {
                                    ui.add(
                                        egui::Label::new(
                                            RichText::new(format!("⚠ {}", crate::analysis::sequencing::mixed_technologies_text(short, long)))
                                                .color(p.warning),
                                        )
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

            // Con varios archivos, el selector filtra tarjetas, métricas y consensos.
            let multi_file = state.report.files.len() > 1;
            if multi_file {
                file_selector(ui, state);
            }
            let selected_file = state
                .file_filter
                .filter(|_| multi_file)
                .and_then(|i| state.report.files.get(i));

            let totals = &state.report.totals;
            // "–" instead of 0 % where no quality was measured.
            let dash = || "–".to_owned();
            let has_quality = state.report.has_quality();
            let cards = match selected_file {
                Some(f) => [
                    (tr!("Reads", "Lecturas"), grouped(f.reads)),
                    ("Bases", base_count(f.bases)),
                    (tr!("Mean length", "Long. media"), trf!("{:.0} bp", "{:.0} pb", f.mean_length)),
                    ("GC", percent(f.gc_fraction, 1)),
                    ("Q30", if f.no_quality { dash() } else { percent(f.q30_fraction, 1) }),
                    (
                        tr!("Mean Q", "Q medio"),
                        if f.no_quality { dash() } else { format!("{:.1}", f.mean_q).replace('.', tr!(".", ",")) },
                    ),
                ],
                None => [
                    (tr!("Reads", "Lecturas"), grouped(totals.reads)),
                    ("Bases", base_count(totals.bases)),
                    (tr!("Mean length", "Long. media"), trf!("{:.0} bp", "{:.0} pb", totals.mean_length)),
                    ("GC", percent(totals.gc_fraction, 1)),
                    ("Q30", if has_quality { percent(totals.q30_fraction, 1) } else { dash() }),
                    (tr!("Fidelity", "Fidelidad"), if has_quality { percent(totals.mean_fidelity, 2) } else { dash() }),
                ],
            };

            // Second, compact row: quality and length details. Median length has no per-file
            // value (the histogram is aggregated), so with a selected file it is the global one.
            let median = state.report.median_length();
            let median_label = if selected_file.is_some() {
                tr!("Median len. (all)", "Long. mediana (todos)")
            } else {
                tr!("Median length", "Long. mediana")
            };
            let (q20, n_frac) = match selected_file {
                Some(f) => (
                    if f.no_quality { dash() } else { percent(f.q20_fraction, 1) },
                    percent(f.n_fraction, 2),
                ),
                None => (
                    if has_quality { percent(totals.q20_fraction, 1) } else { dash() },
                    percent(totals.n_fraction, 2),
                ),
            };
            let mut extra: Vec<(&str, String, String)> = vec![
                (
                    "Q20",
                    q20,
                    tr!(
                        "Share of called bases with Phred quality of at least 20 (error 1 %).",
                        "Proporción de bases con calidad Phred de al menos 20 (error del 1 %)."
                    ).to_owned(),
                ),
                (
                    median_label,
                    trf!("{} bp", "{} pb", grouped(median as u64)),
                    tr!(
                        "Median read length, approximated from the length histogram.",
                        "Longitud mediana de lectura, aproximada con el histograma de longitudes."
                    ).to_owned(),
                ),
                (
                    tr!("N bases", "Bases N"),
                    n_frac,
                    tr!(
                        "Share of bases called as N (unknown).",
                        "Proporción de bases llamadas como N (desconocidas)."
                    ).to_owned(),
                ),
            ];
            if state.report.show_read_n50()
                && let Some((n50, l50)) = state.report.read_n50()
            {
                extra.push((
                    tr!("Read N50", "N50 lecturas"),
                    trf!("{} bp", "{} pb", grouped(n50 as u64)),
                    trf!(
                        "Half of the bases are in reads of this length or longer (L50: {} reads). Approximate: ten-base bins above 1 kb.",
                        "La mitad de las bases está en lecturas de esta longitud o mayores (L50: {} lecturas). Aproximado: bins de diez bases por encima de 1 kb.",
                        grouped(l50)
                    ),
                ));
            }

            let gap = spacing::SP_SM;
            let draw_cards = |ui: &mut Ui, cards: &[(&str, String, String)], width: f32, size: f32| {
                let card_width = width + spacing::SP_MD * 2.0;
                let per_row = (((content_width + gap) / (card_width + gap)).floor() as usize)
                    .clamp(1, cards.len());
                for (row_index, row) in cards.chunks(per_row).enumerate() {
                    if row_index > 0 {
                        ui.add_space(gap);
                    }
                    ui.horizontal(|ui| {
                        ui.spacing_mut().item_spacing.x = gap;
                        for (label, value, tip) in row {
                            let card = egui::Frame::new()
                                .fill(p.surface)
                                .stroke(egui::Stroke::new(1.0, p.border))
                                .corner_radius(6.0)
                                .inner_margin(spacing::SP_MD)
                                .show(ui, |ui| {
                                    ui.set_width(width);
                                    ui.vertical_centered(|ui| {
                                        ui.label(RichText::new(value.as_str()).size(size).color(p.fg).strong());
                                        ui.add_space(2.0);
                                        ui.label(RichText::new(*label).size(12.0).color(p.fg_muted));
                                    });
                                });
                            if !tip.is_empty() {
                                card.response.on_hover_text(tip.as_str());
                            }
                        }
                    });
                }
            };
            let main: Vec<_> = cards.into_iter().map(|(l, v)| (l, v, String::new())).collect();
            draw_cards(ui, &main, 110.0, 20.0);
            ui.add_space(gap);
            draw_cards(ui, &extra, 110.0, 15.0);

            if let Some(f) = selected_file {
                ui.add_space(spacing::SP_SM);
                file_metrics(ui, f);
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
                                    state.mapping_consensus.as_ref().map(|(c, _)| c.clone());
                            }
                            Some(MappingAction::ExportConsensus) => {
                                if let Some((c, _)) = &state.mapping_consensus {
                                    export_fasta(
                                        format!("{}_consensus.fasta", mapping.reference_name),
                                        &format!(">{}\n{}\n", c.name, c.residues),
                                        &mut state.export_error,
                                    );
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
                        ui.add_space(spacing::SP_MD);
                        section_header(ui, tr!("Consensus sequence", "Secuencia consenso"));
                        if let Some((c, n)) = &state.mapping_consensus {
                            ui.weak(trf!("Length: {} bp · N: {}", "Longitud: {} pb · N: {}",
                                grouped(c.residues.len() as u64),
                                grouped(*n as u64)
                            ));
                            if let Some(request) = sequence_viewer(ui, &mut state.selections, "mapping_consensus", &c.name, &c.residues) {
                                open_request = Some(request);
                            }
                        } else if let Some(reason) = crate::ui::sequencing_mapping::no_consensus_reason(mapping, state.reference.is_some()) {
                            ui.weak(reason);
                        }
                    }
                }
                if shotgun.mapping.is_none() && shotgun.assembly.is_none() {
                    ui.weak(tr!(
                        "No consensus: run the analysis again choosing a reference or enabling de novo assembly.",
                        "Sin consenso: repite el análisis eligiendo una referencia o activando el ensamblado de novo."
                    ));
                }
                if shotgun.assembly.is_some() {
                    ui.add_space(spacing::SP_LG);
                    match crate::ui::sequencing_assembly::show(ui, shotgun, state.selected_contig) {
                        Some(AssemblyAction::Show(i)) => state.selected_contig = i,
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
                    let contigs = shotgun.assembly.as_ref().map(|a| &a.contigs);
                    if let Some(contig) = contigs.and_then(|c| c.get(state.selected_contig)) {
                        let name = format!("contig_{}", state.selected_contig + 1);
                        ui.add_space(spacing::SP_SM);
                        ui.weak(format!("{name} · {} {}", grouped(contig.sequence.len() as u64), tr!("bp", "pb")));
                        if let Some(request) = sequence_viewer(ui, &mut state.selections, &name, &name, &contig.sequence) {
                            open_request = Some(request);
                        }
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
                        let ambiguous = consensus.ambiguity_count();
                        let mean_coverage = consensus.mean_coverage();
                        ui.weak(format!(
                            "{} · {}",
                            trn!(
                                ambiguous,
                                "{ambiguous} ambiguous position",
                                "{ambiguous} ambiguous positions",
                                "{ambiguous} posición ambigua",
                                "{ambiguous} posiciones ambiguas"
                            ),
                            trf!("mean coverage {:.1} reads", "cobertura media {:.1} lecturas", mean_coverage)
                        ));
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
                            ui.label(RichText::new(tr!("Consensus quality and confidence by position", "Calidad y confianza del consenso por posición")).size(13.0).color(p.fg));
                            let consensus_highlight = state
                                .consensus_selection
                                .range()
                                .map(|(start, end)| ChartHighlight::new(start, end));
                            multi_line_chart(
                                ui,
                                &[(tr!("Mean quality (Phred)", "Calidad media (Phred)"), &consensus.quality, seq_colors::MEAN_Q)],
                                tr!("Position", "Posición"),
                                tr!("Phred quality", "Calidad Phred"),
                                None,
                                &[
                                    (20.0, seq_colors::Q20_LINE, "Q20"),
                                    (30.0, seq_colors::Q30_LINE, "Q30"),
                                ],
                                140.0,
                                false,
                                consensus_highlight,
                            );
                            // Another unit, another axis: confidence is a percentage, not a Phred score.
                            if !consensus.confidence.is_empty() {
                                ui.add_space(spacing::SP_SM);
                                let confidence: Vec<f32> =
                                    consensus.confidence.iter().map(|c| c * 100.0).collect();
                                multi_line_chart(
                                    ui,
                                    &[(tr!("Confidence", "Confianza"), &confidence, seq_colors::FIDELITY)],
                                    tr!("Position", "Posición"),
                                    tr!("Confidence (%)", "Confianza (%)"),
                                    Some((0.0, 100.0)),
                                    &[],
                                    120.0,
                                    false,
                                    consensus_highlight,
                                );
                            }
                        }
                    });

                ui.add_space(spacing::SP_LG);
            }

            // Consensos por archivo (amplicón con varios FASTQ)
            if state.report.consensus.is_none() && !state.report.file_consensuses.is_empty() {
                let paths: Vec<PathBuf> =
                    state.report.file_consensuses.iter().map(|c| c.path.clone()).collect();
                let labels = display_names(&paths);
                let only = state
                    .file_filter
                    .and_then(|i| state.report.files.get(i))
                    .map(|f| f.path.clone());
                section_header(ui, tr!("Consensus per file", "Consenso por archivo"));
                ui.add_space(spacing::SP_XS);
                for (fc, label) in state.report.file_consensuses.iter().zip(&labels) {
                    if only.as_ref().is_some_and(|o| *o != fc.path) {
                        continue;
                    }
                    let name = trf!("{} (consensus)", "{} (consenso)", label);
                    egui::Frame::new()
                        .fill(p.surface)
                        .stroke(egui::Stroke::new(1.0, p.border))
                        .corner_radius(4.0)
                        .inner_margin(spacing::SP_MD)
                        .show(ui, |ui| {
                            ui.set_width(ui.available_width());
                            ui.label(RichText::new(label).size(14.0).color(p.fg).strong())
                                .on_hover_text(fc.path.display().to_string());
                            ui.weak(format!(
                                "{} · {}",
                                trf!("{} reads", "{} lecturas", grouped(fc.reads)),
                                trf!("Length: {} bp", "Longitud: {} pb", fc.consensus.length)
                            ));
                            ui.add_space(spacing::SP_XS);
                            let selection = state
                                .selections
                                .entry(fc.path.display().to_string())
                                .or_default();
                            let width = ui.available_width();
                            if let Some(request) = selectable_sequence_text(ui, &fc.consensus.sequence, width, p.fg, selection, &name) {
                                open_request = Some(request);
                            }
                            ui.add_space(spacing::SP_SM);
                            ui.horizontal_wrapped(|ui| {
                                ui.spacing_mut().item_spacing.x = spacing::SP_SM;
                                if primary_action(ui, open_consensus_label()) {
                                    open_request = Some(OpenSequenceRequest {
                                        name: name.clone(),
                                        sequence: fc.consensus.sequence.clone(),
                                    });
                                }
                                if action_button(ui, tr!("Export consensus (FASTA)", "Exportar consenso (FASTA)"), ActionKind::Secondary, true).clicked() {
                                    export_consensus(label, &fc.consensus, &mut state.export_error);
                                }
                            });
                        });
                    ui.add_space(spacing::SP_SM);
                }
                ui.add_space(spacing::SP_LG);
            }

            // Paired-read consensuses
            if !state.report.paired_consensuses.is_empty() {
                section_header(ui, tr!("Paired consensus sequences (Forward/Reverse)", "Consensos pareados (directo/inverso)"));
                ui.add_space(spacing::SP_XS);

                for (index, paired) in state.report.paired_consensuses.iter().enumerate() {
                    let paired_name = trf!("{} (consensus)", "{} (consenso)", paired.name);
                    let paired_response = egui::Frame::new()
                        .fill(p.surface)
                        .stroke(egui::Stroke::new(1.0, p.border))
                        .corner_radius(4.0)
                        .inner_margin(spacing::SP_MD)
                        .show(ui, |ui| {
                            ui.label(RichText::new(&paired.name).size(14.0).color(p.fg).strong());
                            ui.label(RichText::new(trf!("Length: {} bp", "Longitud: {} pb", paired.sequence.len())).size(13.0).color(p.fg));
                            ui.weak(if paired.from_consensus {
                                tr!("Merged from the consensus of each file.", "Fusión del consenso de cada archivo.")
                            } else {
                                tr!("Low-quality ends trimmed (Mott, error limit 0.05).", "Extremos de baja calidad recortados (Mott, límite de error 0,05).")
                            });
                            ui.label(RichText::new(trf!(
                                "Overlap: {} bp from position {}, {:.1} % identity; {} F/R discrepancies",
                                "Solape: {} pb desde la posición {}, {:.1} % de identidad; {} discrepancias F/R",
                                paired.overlap_len,
                                paired.overlap_start + 1,
                                paired.overlap_identity,
                                paired.discrepancies
                            )).size(13.0).color(p.fg));
                            ui.add_space(spacing::SP_SM);

                            // Sequence display
                            let selection = state
                                .selections
                                .entry(format!("paired:{index}"))
                                .or_default();
                            let width = ui.available_width();
                            if let Some(request) = selectable_sequence_text(ui, &paired.sequence, width, p.fg, selection, &paired_name) {
                                open_request = Some(request);
                            }

                            ui.add_space(spacing::SP_SM);

                            // Quality/confidence chart
                            if !paired.quality.is_empty() {
                                ui.add_space(spacing::SP_MD);
                                ui.label(RichText::new(tr!("Quality by position", "Calidad por posición")).size(13.0).color(p.fg));
                                multi_line_chart(
                                    ui,
                                    &[
                                        (tr!("Base quality (Phred)", "Calidad de la base (Phred)"), &paired.quality, seq_colors::MEAN_Q),
                                    ],
                                    tr!("Position", "Posición"),
                                    "Phred",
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
                                    &[(tr!("Coverage", "Cobertura"), &cov_data, seq_colors::Q30_LINE)],
                                    tr!("Position", "Posición"),
                                    tr!("Coverage", "Cobertura"),
                                    Some((0.0, 3.0)),
                                    &[],
                                    120.0,
                                    None,
                                );
                            }

                            ui.add_space(spacing::SP_MD);
                            ui.horizontal_wrapped(|ui| {
                                ui.spacing_mut().item_spacing.x = spacing::SP_SM;
                                if primary_action(ui, tr!("Open consensus in a new tab", "Abrir consenso en una pestaña nueva")) {
                                    open_request = Some(OpenSequenceRequest {
                                        name: paired_name.clone(),
                                        sequence: paired.sequence.clone(),
                                    });
                                }
                                if action_button(ui, tr!("Export consensus (FASTA)", "Exportar consenso (FASTA)"), ActionKind::Secondary, true).clicked() {
                                    export_fasta(
                                        format!("{}_consensus.fasta", paired.name),
                                        &format!(">{}\n{}\n", paired.name, paired.sequence),
                                        &mut state.export_error,
                                    );
                                }
                            });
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
                        let selected = state.selected_read.min(state.editors.len() - 1);
                        egui::ComboBox::from_id_salt("sequencing_read")
                            .selected_text(&state.editor_labels[selected])
                            .show_ui(ui, |ui| {
                                for (index, label) in state.editor_labels.iter().enumerate() {
                                    let response = ui.selectable_value(
                                        &mut state.selected_read,
                                        index,
                                        label,
                                    );
                                    if !state.editor_paths[index].as_os_str().is_empty() {
                                        response.on_hover_text(
                                            state.editor_paths[index].display().to_string(),
                                        );
                                    }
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

            // The per-cycle charts follow the file selector.
            let cycles = selected_file.map_or(&state.report.cycles[..], |f| &f.cycles[..]);
            let cycle_quality = selected_file.map_or_else(|| state.report.has_quality(), |f| !f.no_quality);

            // Quality per position
            section_header(ui, tr!("Quality by position", "Calidad por posición"));
            ui.add_space(spacing::SP_XS);

            if !cycle_quality {
                ui.weak(tr!("No quality values in the files.", "Los archivos no tienen valores de calidad."));
            } else if !cycles.is_empty() {
                // Per-cycle fidelity (1 - mean error) is a function of the mean Q below, so it has no chart.
                // Mean Q chart with reference lines
                let mean_q_data: Vec<f32> = cycles.iter().map(|c| c.mean_q).collect();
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
                if cycles.iter().any(|c| c.q_quantiles.is_some()) {
                    let percentiles: [Vec<f32>; 5] = std::array::from_fn(|i| {
                        cycles
                            .iter()
                            .map(|c| f32::from(c.q_quantiles.map_or(0, |q| q[i])))
                            .collect()
                    });
                    ui.add_space(spacing::SP_MD);
                    ui.label(RichText::new(tr!("Phred quality percentiles per cycle", "Percentiles de calidad Phred por ciclo")).size(13.0).color(p.fg));
                    multi_line_chart(
                        ui,
                        &[
                            ("P10", &percentiles[0], seq_colors::QUALITY_LOW),
                            ("P25", &percentiles[1], seq_colors::QUALITY_MID),
                            ("P50", &percentiles[2], p.fg),
                            ("P75", &percentiles[3], seq_colors::QUALITY_HIGH),
                            ("P90", &percentiles[4], seq_colors::FIDELITY),
                        ],
                        tr!("Cycle", "Ciclo"),
                        tr!("Phred quality", "Calidad Phred"),
                        None,
                        &[],
                        180.0,
                        false,
                        highlight,
                    );
                }
            } else {
                ui.weak(tr!("No cycle data available.", "No hay datos de ciclos disponibles."));
            }

            ui.add_space(spacing::SP_LG);

            // Base composition
            section_header(ui, tr!("Base composition per cycle", "Composición de bases por ciclo"));
            ui.add_space(spacing::SP_XS);

            if !cycles.is_empty() {
                // Ambiguous IUPAC codes count with N: neither is a called base.
                let counts: Vec<[u64; 5]> = cycles
                    .iter()
                    .map(|c| [c.a, c.c, c.g, c.t, c.n + c.other])
                    .collect();
                let reads: Vec<u64> = cycles.iter().map(|c| c.reads).collect();
                composition_chart(
                    ui,
                    &counts,
                    &reads,
                    &[
                        ("A", base_color(b'A', &p)),
                        ("C", base_color(b'C', &p)),
                        ("G", base_color(b'G', &p)),
                        ("T", base_color(b'T', &p)),
                        (tr!("N / other", "N / otro"), seq_colors::BASE_N),
                    ],
                    tr!("Cycle", "Ciclo"),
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

            if !cycles.is_empty() {
                let gc_data = rolling_base_percentage(cycles, GC_WINDOW, |c| c.g + c.c, called_bases);
                let n_data = rolling_base_percentage(cycles, GC_WINDOW, |c| c.n, all_bases);

                ui.label(
                    RichText::new(trf!("GC % per cycle ({GC_WINDOW}-cycle moving average)", "GC % por ciclo (media móvil de {GC_WINDOW} ciclos)"
                    ))
                    .size(13.0)
                    .color(p.fg),
                );
                multi_line_chart(
                    ui,
                    &[
                        ("GC %", &gc_data, base_color(b'G', &p)),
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
            if selected_file.is_some() {
                ui.weak(tr!(
                    "Distributions aggregate all files.",
                    "Las distribuciones agregan todos los archivos."
                ));
            }

            // Length histogram
            ui.label(RichText::new(tr!("Read length", "Longitud de lecturas")).size(13.0).color(p.fg));
            let len_bars = length_bars(&state.report.length_histogram);
            bar_chart(ui, &len_bars, tr!("Length (bp)", "Longitud (pb)"), tr!("Reads", "Lecturas"), 180.0, seq_colors::LENGTH_BAR, &[]);

            ui.add_space(spacing::SP_MD);

            // Quality histogram. Color by the actual Phred score; the legend and the
            // tooltips name the class, so colour is not the only cue.
            ui.label(RichText::new(tr!("Per-base quality (Phred)", "Calidad por base (Phred)")).size(13.0).color(p.fg));
            let quality_bars = quality_bars(&state.report.quality_histogram);
            if !quality_bars.is_empty() {
                bar_chart(
                    ui,
                    &quality_bars,
                    tr!("Phred quality", "Calidad Phred"),
                    "Bases",
                    180.0,
                    seq_colors::QUALITY_HIGH,
                    &[
                        (tr!("Q < 20: low", "Q < 20: baja"), seq_colors::QUALITY_LOW),
                        (tr!("Q 20–29: medium", "Q 20–29: media"), seq_colors::QUALITY_MID),
                        (tr!("Q ≥ 30: high", "Q ≥ 30: alta"), seq_colors::QUALITY_HIGH),
                    ],
                );
            }

            ui.add_space(spacing::SP_MD);

            // GC histogram
            ui.label(RichText::new(tr!("GC content per read (%)", "Contenido GC por lectura (%)")).size(13.0).color(p.fg));
            let gc_bars = histogram_bars(
                &rebin(&state.report.gc_histogram.bins, |i| (i, i), HISTOGRAM_BARS),
                None,
                "%",
                &|v| format!("{v}%"),
                &|_| None,
            );
            bar_chart(ui, &gc_bars, "GC %", tr!("Reads", "Lecturas"), 180.0, seq_colors::GC_BAR, &[]);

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

                                for (f, label) in state.report.files.iter().zip(&state.file_labels) {
                                    ui.label(label).on_hover_text(f.path.display().to_string());
                                    ui.label(grouped(f.reads));
                                    ui.label(grouped(f.bases));
                                    ui.label(trf!("{:.0} bp", "{:.0} pb", f.mean_length));
                                    ui.label(percent(f.gc_fraction, 1));
                                    ui.label(if f.no_quality { "–".to_owned() } else { percent(f.q30_fraction, 1) });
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

/// Selector «Todos / archivo» de la página de resultados.
fn file_selector(ui: &mut Ui, state: &mut SequencingResultsState) {
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = spacing::SP_SM;
        ui.label(tr!("File", "Archivo"));
        let all = tr!("All", "Todos");
        let current = state
            .file_filter
            .and_then(|i| state.file_labels.get(i))
            .map_or(all, String::as_str);
        let response = egui::ComboBox::from_id_salt("sequencing_file_filter")
            .selected_text(current)
            .show_ui(ui, |ui| {
                ui.selectable_value(&mut state.file_filter, None, all);
                for (i, label) in state.file_labels.iter().enumerate() {
                    ui.selectable_value(&mut state.file_filter, Some(i), label)
                        .on_hover_text(state.report.files[i].path.display().to_string());
                }
            });
        let current = current.to_owned();
        response.response.widget_info(|| {
            egui::WidgetInfo::labeled(
                egui::Role::ComboBox,
                true,
                trf!("File filter: {}", "Filtro de archivo: {}", current),
            )
        });
    });
    ui.add_space(spacing::SP_XS);
}

/// Métricas de un archivo que las tarjetas no muestran.
fn file_metrics(ui: &mut Ui, f: &crate::analysis::sequencing::FileSummary) {
    egui::Grid::new("file_metrics")
        .num_columns(2)
        .show(ui, |ui| {
            let rows = [
                (
                    "Q20",
                    if f.no_quality {
                        "–".to_owned()
                    } else {
                        percent(f.q20_fraction, 1)
                    },
                ),
                ("N", percent(f.n_fraction, 2)),
                (
                    tr!("Length range", "Rango de longitud"),
                    trf!("{} – {} bp", "{} – {} pb", f.min_length, f.max_length),
                ),
            ];
            for (label, value) in rows {
                ui.weak(label);
                ui.label(value);
                ui.end_row();
            }
        });
}

/// Called bases (A, C, G, T): the GC denominator, since N and IUPAC codes are not bases.
fn called_bases(c: &CycleMetrics) -> u64 {
    c.a + c.c + c.g + c.t
}

fn all_bases(c: &CycleMetrics) -> u64 {
    called_bases(c) + c.n + c.other
}

fn rolling_base_percentage(
    cycles: &[CycleMetrics],
    window: usize,
    numerator: impl Fn(&CycleMetrics) -> u64,
    denominator: impl Fn(&CycleMetrics) -> u64,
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

            let bases = window.iter().map(&denominator).sum::<u64>();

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
    // Only the rows on screen are painted: a long sequence has tens of thousands.
    let clip = ui.clip_rect();
    let row_at = |y: f32| ((y - rect.min.y - padding).max(0.0) / row_height) as usize;
    let visible = row_at(clip.min.y).min(rows)..(row_at(clip.max.y) + 1).min(rows);
    let selection_color = ui.visuals().selection.bg_fill;

    if let Some((lo, hi)) = selection.range() {
        let lo = lo.min(sequence.len() - 1);
        let hi = hi.min(sequence.len() - 1);

        for row in visible.clone() {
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

    for row in visible.clone() {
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

/// A selectable sequence in its own short scroll area; returns a document-open request.
fn sequence_viewer(
    ui: &mut Ui,
    selections: &mut HashMap<String, SequenceSelection>,
    key: &str,
    name: &str,
    sequence: &str,
) -> Option<OpenSequenceRequest> {
    let color = palette(ui).fg;
    egui::ScrollArea::vertical()
        .id_salt(key)
        .max_height(VIEWER_HEIGHT)
        .auto_shrink([false, true])
        .show(ui, |ui| {
            let selection = selections.entry(key.to_owned()).or_default();
            let width = ui.available_width();
            selectable_sequence_text(ui, sequence, width, color, selection, name)
        })
        .inner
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
    fn length_bars_show_reads_beyond_the_last_bin() {
        let mut bins = vec![0u64; crate::analysis::sequencing::histogram::LENGTH_1BP_BINS + 10_000];
        bins[100] = 2;
        let at = 2000.min(bins.len() - 1);
        bins[at] = 3;
        let histogram = Histogram { count: 5 + 4, bins };
        let bars = length_bars(&histogram);
        let last = bars.last().unwrap();
        assert_eq!((last.count, last.tick.as_deref()), (4, Some(">101 kb")));
        assert_eq!(bars.iter().map(|b| b.count).sum::<u64>(), 9);
        assert!(bars.len() <= HISTOGRAM_BARS + 1);
    }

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
                ..Default::default()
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
                    q_quantiles: None,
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
                    q_quantiles: None,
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
            file_consensuses: Vec::new(),
            reads: Vec::new(),
            paired_consensuses: Vec::new(),
            shotgun: None,
        }
    }

    fn two_file_report() -> SequencingReport {
        let mut report = make_test_report();
        let file = |name: &str, gc: f64, q30: f64| FileSummary {
            path: PathBuf::from(name),
            reads: 10,
            bases: 1000,
            mean_length: 100.0,
            gc_fraction: gc,
            q30_fraction: q30,
            q20_fraction: q30 / 2.0,
            ..Default::default()
        };
        report.files = vec![
            file("plate1/a.fastq", 0.41, 0.90),
            file("plate2/b.fastq", 0.62, 0.66),
        ];
        report
    }

    #[test]
    fn file_selector_switches_metrics() {
        use egui_kittest::kittest::Queryable;

        let mut harness = results_harness(two_file_report());
        harness.run_steps(3);
        assert!(harness.query_by_label_contains("Length range").is_none());

        harness.get_by_role(egui::accesskit::Role::ComboBox).click();
        harness.run_steps(3);
        harness.get_all_by_label("b.fastq").next().unwrap().click();
        harness.run_steps(3);

        assert_eq!(harness.state().0.file_filter, Some(1));
        // Q20 en la tarjeta y en la tabla de métricas, y GC de la tarjeta, del archivo elegido.
        assert!(harness.query_all_by_label_contains("33.0%").count() >= 2);
        assert!(harness.query_all_by_label_contains("62.0%").count() >= 2);
    }

    /// Two files; only the second one has its own series with percentiles.
    fn report_with_per_file_cycles() -> SequencingReport {
        let mut report = two_file_report();
        report.files[0].cycles = report.cycles.clone();
        report.files[1].cycles = report.cycles.clone();
        report.files[1].cycles.truncate(1);
        report.files[1].cycles[0].q_quantiles = Some([10, 20, 30, 35, 40]);
        report
    }

    #[test]
    fn file_filter_switches_the_cycle_charts() {
        use egui_kittest::kittest::Queryable;

        let mut harness = results_harness(report_with_per_file_cycles());
        harness.run_steps(3);
        assert!(harness.query_all_by_label_contains("2 points").count() >= 2);
        assert_eq!(harness.query_all_by_label_contains("1 points").count(), 0);

        harness.state_mut().0.file_filter = Some(1);
        harness.run_steps(3);
        assert_eq!(harness.query_all_by_label_contains("2 points").count(), 0);
        assert!(harness.query_all_by_label_contains("1 points").count() >= 2);
        assert!(
            harness
                .query_by_label_contains("Distributions aggregate")
                .is_some()
        );
    }

    #[test]
    fn quantile_chart_needs_data() {
        use egui_kittest::kittest::Queryable;

        let mut harness = results_harness(report_with_per_file_cycles());
        harness.run_steps(3);
        assert!(
            harness
                .query_by_label_contains("percentiles per cycle")
                .is_none()
        );

        harness.state_mut().0.file_filter = Some(1);
        harness.run_steps(3);
        assert!(
            harness
                .query_by_label_contains("percentiles per cycle")
                .is_some()
        );
        assert!(harness.query_all_by_label_contains("5 series").count() >= 1);
    }

    #[test]
    fn homonymous_reads_get_distinguishable_labels() {
        use egui_kittest::kittest::Queryable;

        let read = |dir: &str| SequencingReadView {
            name: "A1".to_string(),
            path: PathBuf::from(format!("/lab/{dir}/A1.ab1")),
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
        report.reads = vec![read("placa1"), read("placa2")];
        let mut harness = results_harness(report);
        harness.run_steps(3);
        harness.get_by_role(egui::accesskit::Role::ComboBox).click();
        harness.run_steps(3);
        assert!(harness.query_by_label("placa2/A1.ab1").is_some());
        assert!(harness.query_all_by_label("placa1/A1.ab1").count() >= 1);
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
    fn markdown_has_the_assembly_section() {
        use crate::analysis::sequencing::export::{contigs_note, to_markdown};
        let mut report = make_test_report();
        report.shotgun = Some(crate::ui::sequencing_assembly::tests::shotgun_with_assembly());
        let md = to_markdown(&report);
        assert!(md.contains("## De novo assembly") || md.contains("## Ensamblado de novo"));
        assert!(md.contains("**N50**: 2000"));
        assert!(md.contains(contigs_note()));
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
            from_consensus: false,
            name: "A_forward + A_reverse".to_string(),
            sequence: "ACMGT".to_string(),
            quality: vec![30.0; 5],
            coverage: vec![2; 5],
            discrepancies: 0,
            overlap_start: 0,
            overlap_len: 5,
            overlap_identity: 100.0,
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

        // El texto está pintado, sin etiqueta: se pulsa justo debajo de la línea de cobertura.
        let summary = harness.get_by_label_contains("mean coverage").rect();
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
    fn long_consensus_paints_only_visible_rows() {
        let sequence = "ACGT".repeat(500_000);
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(600.0, 400.0))
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui_state(
                move |ui, selections: &mut HashMap<String, SequenceSelection>| {
                    sequence_viewer(ui, selections, "long", "long", &sequence);
                },
                HashMap::new(),
            );
        harness.run_steps(3);
        let rows = harness
            .output()
            .shapes
            .iter()
            .filter(|s| matches!(s.shape, egui::Shape::Text(_)))
            .count();
        assert!((1..100).contains(&rows), "{rows} text shapes");
    }

    fn file_consensus_report() -> SequencingReport {
        let mut report = kit_report();
        report.file_consensuses = vec![crate::analysis::sequencing::report::FileConsensus {
            path: PathBuf::from("a.fastq"),
            reads: 3,
            consensus: report.consensus.take().unwrap(),
        }];
        report
    }

    #[test]
    fn single_file_consensus_is_listed_once() {
        use egui_kittest::kittest::Queryable;

        let mut report = file_consensus_report();
        report.consensus = Some(report.file_consensuses[0].consensus.clone());
        let mut harness = results_harness(report);
        harness.run_steps(3);
        assert!(harness.query_by_label("Consensus per file").is_none());

        let mut harness = results_harness(file_consensus_report());
        harness.run_steps(3);
        harness.get_by_label("Consensus per file");
    }

    #[test]
    fn per_file_consensus_can_be_copied() {
        use egui_kittest::kittest::Queryable;

        let report = file_consensus_report();
        let expected = report.file_consensuses[0].consensus.sequence.clone();
        let mut harness = results_harness(report);
        harness.run_steps(3);
        harness
            .get_by_label_contains("Consensus sequence: ")
            .click_secondary();
        harness.run_steps(3);
        harness.get_by_label("Copy sequence").click();
        let mut copied = None;
        for _ in 0..3 {
            harness.step();
            for command in &harness.output().platform_output.commands {
                if let egui::OutputCommand::CopyText(text) = command {
                    copied = Some(text.clone());
                }
            }
        }
        assert_eq!(copied, Some(expected));
    }

    fn mapped_harness(
        report: SequencingReport,
    ) -> egui_kittest::Harness<'static, (SequencingResultsState, Option<OpenSequenceRequest>)> {
        let mut sequence = crate::model::Sequence::new_empty(crate::model::SeqKind::Dna);
        sequence.residues = "ACGT".repeat(750);
        let mut harness = results_harness(make_test_report());
        harness.state_mut().0 =
            SequencingResultsState::new(report).with_reference(Some((DocId(7), sequence)));
        harness.run_steps(3);
        harness
    }

    #[test]
    fn mapping_consensus_is_shown() {
        use egui_kittest::kittest::Queryable;

        let harness = mapped_harness(mapped_report());
        harness.get_by_label("Consensus sequence: 3000 bases");
        harness.get_by_label_contains("Length: 3,000 bp · N: ");
    }

    #[test]
    fn truncated_mapping_explains_the_missing_consensus() {
        use egui_kittest::kittest::Queryable;

        let mut report = mapped_report();
        let shotgun = report.shotgun.as_mut().unwrap();
        shotgun.mapping.as_mut().unwrap().variants_truncated = true;
        let harness = mapped_harness(report);
        harness.get_by_label_contains("the consensus would miss variants");
        assert!(
            harness
                .query_by_label_contains("Consensus sequence: ")
                .is_none()
        );
    }

    #[test]
    fn selected_contig_is_shown() {
        use egui_kittest::kittest::Queryable;

        let mut report = make_test_report();
        report.shotgun = Some(crate::ui::sequencing_assembly::tests::shotgun_with_assembly());
        let mut harness = results_harness(report);
        harness.run_steps(3);
        harness.get_by_label("Consensus sequence: 2000 bases");
        harness.get_by_label("contig_2").click();
        harness.run_steps(3);
        harness.get_by_label("Consensus sequence: 300 bases");
    }

    #[test]
    fn plain_shotgun_explains_how_to_get_a_consensus() {
        use egui_kittest::kittest::Queryable;

        let mut report = mapped_report();
        report.shotgun.as_mut().unwrap().mapping = None;
        let mut harness = results_harness(report);
        harness.run_steps(3);
        harness.get_by_label_contains("enabling de novo assembly");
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
            q_quantiles: None,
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

        let gc = rolling_base_percentage(&cycles, 1, |c| c.g + c.c, called_bases);
        let smoothed = rolling_base_percentage(&cycles, 3, |c| c.g + c.c, called_bases);
        let n = rolling_base_percentage(&cycles, 3, |c| c.n, all_bases);

        assert_eq!(gc, vec![100.0, 0.0, 100.0, 100.0]);
        assert!((smoothed[1] - 200.0 / 3.0).abs() < 0.01);
        assert!(n.iter().all(|value| *value == 0.0));
    }

    #[test]
    fn gc_percentage_leaves_n_out_of_the_denominator() {
        // 1 G, 1 N: GC is 100 % of the called bases, N is 50 % of all bases.
        let cycles = vec![cycle(0, 0, 1, 0, 1)];
        assert_eq!(
            rolling_base_percentage(&cycles, 1, |c| c.g + c.c, called_bases),
            vec![100.0]
        );
        assert_eq!(
            rolling_base_percentage(&cycles, 1, |c| c.n, all_bases),
            vec![50.0]
        );
    }

    #[test]
    fn rolling_percentage_handles_empty_and_zero_coverage() {
        assert!(rolling_base_percentage(&[], 3, |c| c.g + c.c, called_bases).is_empty());

        let cycles = vec![cycle(0, 0, 0, 0, 0), cycle(0, 0, 0, 0, 0)];
        assert!(
            rolling_base_percentage(&cycles, 3, |c| c.g + c.c, called_bases)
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
