//! Menú contextual y propiedades.
//! Compartido por Sequence y Map.

use std::ops::Range;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::TryRecvError;
use std::time::{Duration, Instant};

use eframe::egui::{self, Align, Align2, Layout, Pos2, RichText};

use crate::analysis::codons::{
    extinction_280, isoelectric_point, protein_kda, protein_mono_da, translation_of,
};
use crate::analysis::genetic_code::CODES;
use crate::analysis::iupac::complement;
use crate::analysis::orf::qualifier;
use crate::model::primer::Primer;
use crate::model::{DocumentData, Feature, SeqKind, Sequence, Strand, format_location};
use crate::services::blast::{self, BlastJob, BlastKind};
use crate::ui::common_features::{CommonFeaturesUi, ScanScope};
use crate::ui::doc_tabs::DocTab;
use crate::ui::feature_editor::{EditorOutcome, FeatureEdit, FeatureEditor};
use crate::ui::icons;
use crate::ui::layout::svg_action;
use crate::ui::overlay;
use crate::ui::seqview::{DocId, SeqViewState};
use crate::ui::window_frame::WindowFrame;

#[derive(Default)]
pub struct FeatureUi {
    menu: Option<MenuTarget>,
    props: Option<Feature>,
    props_tab: PropsTab,
    alignments: Option<FeatureAlignments>,
    alignments_request: Option<Feature>,
    alignments_computing: bool,
    alignments_message: Option<String>,
    blast_history: Vec<BlastSummary>,
    pending: Option<FeatureRequest>,
    blast: Option<BlastJob>,
    blast_msg: Option<String>,
    last_blast: Option<Instant>,
    drag: Option<FeatureDrag>,
    pending_move: Option<FeatureMove>,
    props_index: Option<usize>,
    editor: Option<FeatureEditor>,
    pending_edit: Option<FeatureEdit>,
    pending_delete: Option<Feature>,
    slip: Option<SlipDialog>,
    pub(crate) common: CommonFeaturesUi,
}

/// Diálogo de «Anotar salto ribosómico…»: `at` es 1-based, la primera base del segundo tramo.
struct SlipDialog {
    feature: Feature,
    at: usize,
    shift: i8,
    message: Option<String>,
}

#[derive(Clone, Copy, Default, PartialEq, Eq)]
enum PropsTab {
    #[default]
    Details,
    Alignments,
}

#[derive(Clone, Debug)]
pub(crate) struct FeatureAlignmentHit {
    /// `None` = el propio documento; se traduce al dibujar para no cachear texto en un idioma.
    name: Option<String>,
    start: usize,
    end: usize,
    identity: f32,
    coverage: f32,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct FeatureAlignments {
    self_hits: Vec<FeatureAlignmentHit>,
    cross_hits: Vec<FeatureAlignmentHit>,
}

#[derive(Clone, Debug)]
struct BlastSummary {
    name: String,
    program: &'static str,
    rid: String,
    query_len: usize,
    submitted: Instant,
}

#[derive(Clone, Debug)]
struct FeatureDrag {
    index: usize,
    start_base: usize,
    ranges: Vec<Range<usize>>,
    current: Vec<Range<usize>>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct FeatureMove {
    pub index: usize,
    pub ranges: Vec<Range<usize>>,
}

/// Acción de una feature que necesita coordinarse con la aplicación.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FeatureRequest {
    Align {
        name: String,
        sequence: String,
        kind: SeqKind,
    },
    FindSimilar {
        name: String,
        sequence: String,
        kind: SeqKind,
    },
    Extract {
        name: String,
        sequence: String,
        kind: SeqKind,
    },
}

struct MenuTarget {
    feature: Feature,
    pos: Pos2,
}

impl FeatureUi {
    pub fn open_menu(&mut self, feature: &Feature, pos: Pos2) {
        self.menu = Some(MenuTarget {
            feature: feature.clone(),

            pos,
        });
    }

    pub(crate) fn take_request(&mut self) -> Option<FeatureRequest> {
        self.pending.take()
    }

    #[cfg(test)]
    pub(crate) fn open_properties(&mut self, feature: &Feature) {
        self.open_properties_at(None, feature);
    }

    pub(crate) fn open_properties_at(&mut self, index: Option<usize>, feature: &Feature) {
        self.props = Some(feature.clone());
        self.props_index = index;
        self.props_tab = PropsTab::Details;
        self.alignments = None;
        self.alignments_request = None;
        self.alignments_computing = false;
        self.alignments_message = None;
    }

    pub(crate) fn start_editor(&mut self, index: usize, feature: &Feature) {
        self.editor = Some(FeatureEditor::new(Some(index), feature));
    }

    pub(crate) fn start_create(&mut self, ranges: Vec<Range<usize>>) {
        let mut feature = selection_feature_ranges(ranges);
        feature.kind = "misc_feature".to_owned();
        feature.name = tr!("New feature", "Nueva feature").to_owned();
        self.editor = Some(FeatureEditor::create(&feature));
    }

    pub(crate) fn take_feature_edit(&mut self) -> Option<FeatureEdit> {
        self.pending_edit.take()
    }

    pub(crate) fn take_feature_delete(&mut self) -> Option<Feature> {
        self.pending_delete.take()
    }

    pub(crate) fn close_properties(&mut self) {
        self.props = None;
        self.props_index = None;
    }

    pub(crate) fn properties_index(&self) -> Option<usize> {
        self.props_index
    }

    pub(crate) fn set_properties(&mut self, index: Option<usize>, feature: &Feature) {
        self.props = Some(feature.clone());
        self.props_index = index;
        self.alignments = None;
        self.alignments_request = None;
        self.alignments_computing = false;
        self.alignments_message = None;
    }

    pub(crate) fn take_alignments_request(&mut self) -> Option<Feature> {
        self.alignments_request.take()
    }

    #[cfg(test)]
    pub(crate) fn request_alignments_for_test(&mut self, feature: &Feature) {
        self.alignments_request = Some(feature.clone());
    }

    #[cfg(test)]
    pub(crate) fn has_alignments_for_test(&self) -> bool {
        self.alignments.is_some()
    }

    #[cfg(test)]
    pub(crate) fn alignments_computing_for_test(&self) -> bool {
        self.alignments_computing
    }

    pub(crate) fn begin_alignments(&mut self, feature: &Feature) {
        if self.props.as_ref() == Some(feature) {
            self.alignments = None;
            self.alignments_computing = true;
            self.alignments_message = None;
        }
    }

    pub(crate) fn finish_alignments(&mut self, feature: &Feature, alignments: FeatureAlignments) {
        if self.props.as_ref() == Some(feature) {
            self.alignments = Some(alignments);
            self.alignments_computing = false;
            self.alignments_message = None;
        }
    }

    pub(crate) fn fail_alignments(&mut self, feature: &Feature, message: String) {
        if self.props.as_ref() == Some(feature) {
            self.alignments_computing = false;
            self.alignments_message = Some(message);
        }
    }

    /// Detiene el indicador tras cancelar o fallar un trabajo. El mensaje
    /// evita que el panel vuelva a lanzar el cálculo automáticamente.
    pub(crate) fn invalidate_alignments(&mut self) {
        self.alignments = None;
        self.alignments_request = None;
        self.alignments_computing = false;
        self.alignments_message = None;
    }

    pub(crate) fn cancel_alignments(&mut self) {
        if self.alignments_computing {
            self.alignments_computing = false;
            self.alignments_request = None;
            self.alignments_message = Some(
                tr!(
                    "Calculation cancelled. Press Refresh to retry.",
                    "Cálculo cancelado. Pulsa Actualizar para reintentar."
                )
                .to_owned(),
            );
        }
    }

    pub(crate) fn begin_feature_drag(
        &mut self,
        index: usize,
        ranges: Vec<Range<usize>>,
        base: usize,
    ) {
        self.drag = Some(FeatureDrag {
            index,
            start_base: base,
            current: ranges.clone(),
            ranges,
        });
        self.pending_move = None;
    }

    pub(crate) fn drag_feature_to(&mut self, base: usize, len: usize) -> bool {
        let Some(drag) = self.drag.as_ref() else {
            return false;
        };

        let min_start = drag
            .ranges
            .iter()
            .map(|range| range.start)
            .min()
            .unwrap_or(0);
        let max_end = drag.ranges.iter().map(|range| range.end).max().unwrap_or(0);
        let delta = base as isize - drag.start_base as isize;
        let min_delta = -(min_start as isize);
        let max_delta = len as isize - max_end as isize;
        let delta = delta.clamp(min_delta.min(max_delta), max_delta);

        let ranges = drag
            .ranges
            .iter()
            .map(|range| {
                let start = (range.start as isize + delta) as usize;
                let end = (range.end as isize + delta) as usize;
                start..end
            })
            .collect();

        if let Some(drag) = self.drag.as_mut() {
            drag.current = ranges;
        }
        true
    }

    pub(crate) fn end_feature_drag(&mut self) {
        let Some(drag) = self.drag.take() else {
            return;
        };

        if drag.ranges != drag.current {
            self.pending_move = Some(FeatureMove {
                index: drag.index,
                ranges: drag.current,
            });
        }
    }

    pub(crate) fn is_dragging_feature(&self) -> bool {
        self.drag.is_some()
    }

    pub(crate) fn take_feature_move(&mut self) -> Option<FeatureMove> {
        self.pending_move.take()
    }

    pub(crate) fn drag_preview(&self) -> Option<(usize, &[Range<usize>])> {
        self.drag
            .as_ref()
            .map(|drag| (drag.index, drag.current.as_slice()))
    }
}

#[derive(Clone, Copy)]
enum Action {
    CopyDna,
    CopyComplement,
    CopyReverseComplement,
    CopyAminoAcids,
    CopyAnnotation,

    CreateHere,
    Select,
    Properties,
    Delete,

    AlignFeature,
    FindSimilar,
    ExtractFeature,

    BlastDna,
    BlastProtein,

    ScanCommonFeature,
    ScanCommonDocument,
    OpenFeatureLibrary,

    AddPrimerForward,
    AddPrimerReverse,
    DesignPrimerPair,
    Mutagenesis,
    AnnotateSlippage,
}

pub fn show(ctx: &egui::Context, data: &DocumentData, display: &Sequence, view: &mut SeqViewState) {
    menu(ctx, data, display, view);

    properties(ctx, display, &data.sequence, view);

    editor(ctx, &data.sequence, view);

    slip_dialog(ctx, display.len(), view);

    blast_status(ctx, view);
}

fn slip_dialog(ctx: &egui::Context, n: usize, view: &mut SeqViewState) {
    let Some(dialog) = view.feature_ui.slip.as_mut() else {
        return;
    };
    let mut open = true;
    let (mut apply, mut cancel) = (false, false);
    let width = overlay::dialog_width(ctx, 360.0);
    WindowFrame::show_window(
        ctx,
        egui::Id::unique("feature_slip"),
        tr!("Annotate ribosomal slippage", "Anotar salto ribosómico"),
        width,
        None,
        false,
        &mut open,
        |ui| {
            ui.horizontal(|ui| {
                ui.label(tr!(
                    "First base of the second segment",
                    "Primera base del segundo tramo"
                ));
                ui.add(egui::DragValue::new(&mut dialog.at).range(1..=n.max(1)));
            });
            ui.horizontal(|ui| {
                ui.selectable_value(
                    &mut dialog.shift,
                    -1,
                    tr!("-1 (one base read twice)", "-1 (una base se lee dos veces)"),
                );
                ui.selectable_value(
                    &mut dialog.shift,
                    1,
                    tr!("+1 (one base skipped)", "+1 (una base se salta)"),
                );
            });
            if let Some(message) = &dialog.message {
                ui.colored_label(ui.visuals().error_fg_color, message);
            }
            ui.horizontal(|ui| {
                apply = ui.button(tr!("Annotate", "Anotar")).clicked();
                cancel = ui.button(tr!("Cancel", "Cancelar")).clicked();
            });
        },
    );
    if apply {
        match crate::analysis::codons::annotate_slippage(
            &dialog.feature,
            dialog.at - 1,
            dialog.shift,
            n,
        ) {
            Some(updated) => {
                let edit = FeatureEdit {
                    index: None,
                    original: dialog.feature.clone(),
                    updated,
                    create: false,
                };
                view.feature_ui.slip = None;
                view.feature_ui.pending_edit = Some(edit);
            }
            None => {
                dialog.message = Some(
                    tr!(
                        "Needs a single-range feature without a slip, and a base inside it with room on both sides.",
                        "Hace falta una feature de un solo rango sin salto previo y una base dentro con hueco a ambos lados."
                    )
                    .to_owned(),
                );
            }
        }
    } else if cancel || !open {
        view.feature_ui.slip = None;
    }
}

fn editor(ctx: &egui::Context, sequence: &Sequence, view: &mut SeqViewState) {
    let Some(editor) = view.feature_ui.editor.as_mut() else {
        return;
    };

    match editor.show(ctx, sequence.len()) {
        EditorOutcome::None => {}
        EditorOutcome::Cancel => view.feature_ui.editor = None,
        EditorOutcome::Save(edit) => {
            view.feature_ui.editor = None;
            view.feature_ui.pending_edit = Some(*edit);
        }
    }
}

// ---------- Menú ----------

fn menu(ctx: &egui::Context, data: &DocumentData, sequence: &Sequence, view: &mut SeqViewState) {
    let Some(target) = view.feature_ui.menu.as_ref() else {
        return;
    };

    let feature = target.feature.clone();

    let pos = target.pos;

    let has_amino_acids = amino_acids(sequence, &feature).is_some();

    let is_dna = sequence.kind == SeqKind::Dna;

    let can_design = design_target(&data.sequence, &feature).is_some();

    let can_mutate = mutagenesis_state(&data.sequence, &feature).is_some();

    let can_use_feature = feature_sequence(sequence, &feature).is_some();

    let is_cds = feature.kind == "CDS" && feature.qualifier("ribosomal_slippage").is_none();
    let single_range = feature.ranges.len() == 1;

    let mut chosen = None;
    let mut delete_clicked = false; // `item` borrows `chosen` for the whole menu
    let mut open = true;
    let width = overlay::constrained_width(ctx, 380.0);
    let body_height = overlay::popup_body_height(ctx, pos);

    overlay::popup(ctx, egui::Id::unique("feature_menu"), pos)
        .kind(egui::PopupKind::Menu)
        .at_position(pos)
        .layout(Layout::top_down_justified(Align::Min))
        .width(width)
        .open_bool(&mut open)
        .accessible_name(trf!("Actions for {}", "Acciones para {}", feature.name))
        .show(|ui| {
            ui.set_min_width(260.0);
            ui.set_max_width(width);

            egui::ScrollArea::vertical()
                .max_height(body_height)
                .auto_shrink([false, true])
                .show(ui, |ui| {
                    ui.label(RichText::new(&feature.name).family(crate::ui::fonts::bold()));

                    // Unified header: always show type/strand and length
                    let length: usize = feature
                        .ranges
                        .iter()
                        .map(|range| range.end - range.start)
                        .sum();
                    ui.weak(trf!(
                        "{} · {} · {} bp",
                        "{} · {} · {} pb",
                        feature.kind,
                        feature.strand.symbol(),
                        length
                    ));

                    ui.separator();

                    let mut item =
                        |ui: &mut egui::Ui, enabled: bool, text: &str, action: Action| {
                            let response =
                                ui.add_enabled(enabled, egui::Button::new(text).frame(false));
                            if response.clicked() {
                                chosen = Some(action);
                            }
                            response
                        };

                    // Copy actions - always available
                    item(
                        ui,
                        true,
                        tr!("Copy DNA (5'→3')", "Copiar ADN (5'→3')"),
                        Action::CopyDna,
                    );
                    item(
                        ui,
                        true,
                        tr!("Copy complement (3'→5')", "Copiar complemento (3'→5')"),
                        Action::CopyComplement,
                    );
                    item(
                        ui,
                        true,
                        tr!(
                            "Copy reverse complement (5'→3')",
                            "Copiar complemento inverso (5'→3')"
                        ),
                        Action::CopyReverseComplement,
                    );
                    item(
                        ui,
                        has_amino_acids,
                        tr!("Copy amino acids", "Copiar aminoácidos"),
                        Action::CopyAminoAcids,
                    );
                    item(
                        ui,
                        true,
                        tr!("Copy as annotation", "Copiar como anotación"),
                        Action::CopyAnnotation,
                    );

                    ui.separator();

                    if feature.kind == "selection" {
                        item(
                            ui,
                            true,
                            tr!("Create feature here…", "Crear feature aquí…"),
                            Action::CreateHere,
                        );
                    }

                    // Navigation - always available
                    item(
                        ui,
                        feature.selectable_span(sequence.len()).is_some(),
                        tr!("Select region", "Seleccionar región"),
                        Action::Select,
                    )
                    .on_disabled_hover_text(tr!(
                        "An insertion site or a feature crossing the origin cannot be selected.",
                        "Un sitio de inserción o una feature que cruza el origen no se puede seleccionar."
                    ));
                    item(
                        ui,
                        true,
                        tr!("Properties…", "Propiedades…"),
                        Action::Properties,
                    );
                    let palette = crate::ui::theme::palette(ui);
                    if ui
                        .add(
                            egui::Button::new(
                                RichText::new(tr!("Delete feature", "Eliminar feature"))
                                    .color(palette.danger),
                            )
                            .frame(false),
                        )
                        .clicked()
                    {
                        delete_clicked = true;
                    }

                    item(
                        ui,
                        is_cds && single_range,
                        tr!(
                            "Annotate ribosomal slippage…",
                            "Anotar salto ribosómico…"
                        ),
                        Action::AnnotateSlippage,
                    );

                    ui.separator();

                    item(
                        ui,
                        can_use_feature,
                        tr!(
                            "Align with another sequence…",
                            "Alinear con otra secuencia…"
                        ),
                        Action::AlignFeature,
                    );
                    item(
                        ui,
                        can_use_feature,
                        tr!(
                            "Find similar in the document",
                            "Buscar similares en el documento"
                        ),
                        Action::FindSimilar,
                    );
                    item(
                        ui,
                        can_use_feature,
                        tr!("Extract as new document", "Extraer como documento nuevo"),
                        Action::ExtractFeature,
                    );

                    ui.separator();

                    // BLAST - always available
                    item(
                        ui,
                        true,
                        tr!("Sequence BLAST (blastn)", "BLAST de secuencia (blastn)"),
                        Action::BlastDna,
                    );
                    item(
                        ui,
                        has_amino_acids,
                        tr!("Protein BLAST (blastp)", "BLAST de proteína (blastp)"),
                        Action::BlastProtein,
                    );

                    ui.separator();

                    item(
                        ui,
                        is_dna,
                        tr!("Find common features here", "Buscar features comunes aquí"),
                        Action::ScanCommonFeature,
                    );
                    item(
                        ui,
                        is_dna,
                        tr!(
                            "Scan the document for common features",
                            "Escanear el documento en busca de features comunes"
                        ),
                        Action::ScanCommonDocument,
                    );
                    item(
                        ui,
                        true,
                        tr!("Feature library…", "Biblioteca de features…"),
                        Action::OpenFeatureLibrary,
                    );

                    // Primer design - for DNA sequences (both features and selections)
                    if is_dna {
                        ui.separator();
                        item(
                            ui,
                            true,
                            tr!("Add forward primer", "Añadir primer directo"),
                            Action::AddPrimerForward,
                        );
                        item(
                            ui,
                            true,
                            tr!("Add reverse primer", "Añadir primer inverso"),
                            Action::AddPrimerReverse,
                        );
                        item(
                            ui,
                            can_design,
                            tr!("Design pair…", "Diseñar pareja…"),
                            Action::DesignPrimerPair,
                        );
                        item(
                            ui,
                            can_mutate,
                            tr!("Mutagenesis…", "Mutagénesis…"),
                            Action::Mutagenesis,
                        );
                    }
                });
        });

    if delete_clicked {
        chosen = Some(Action::Delete);
    }
    if let Some(action) = chosen {
        view.feature_ui.menu = None;

        perform(action, &feature, data, sequence, view, ctx);

        ctx.request_repaint();
    } else if !open {
        view.feature_ui.menu = None;
    }
}

fn perform(
    action: Action,
    feature: &Feature,
    data: &DocumentData,
    sequence: &Sequence,
    view: &mut SeqViewState,
    ctx: &egui::Context,
) {
    match action {
        Action::CopyDna => {
            if let Some(top) = top_strand(sequence, feature) {
                ctx.copy_text(top.to_ascii_uppercase());
            }
        }

        Action::CopyComplement => {
            let rna = sequence.kind == SeqKind::Rna;

            if let Some(top) = top_strand(sequence, feature) {
                let copied: String = top
                    .to_ascii_uppercase()
                    .chars()
                    .map(|base| complement(base, rna))
                    .collect();

                ctx.copy_text(copied);
            }
        }

        Action::CopyReverseComplement => {
            if let Some(top) = top_strand(sequence, feature) {
                let rna = sequence.kind == SeqKind::Rna;
                ctx.copy_text(crate::analysis::iupac::reverse_complement(
                    &top.to_ascii_uppercase(),
                    rna,
                ));
            }
        }

        Action::CopyAminoAcids => {
            if let Some(protein) = amino_acids(sequence, feature) {
                ctx.copy_text(protein);
            }
        }

        Action::CopyAnnotation => {
            ctx.copy_text(crate::export::feature_annotation(feature, sequence));
        }

        Action::Select => {
            view.select_feature(feature, sequence.len());

            if let Some((start, _)) = feature.selectable_span(sequence.len()) {
                view.scroll_to = Some(start);
            }
        }

        Action::Properties => {
            let index = sequence
                .features
                .iter()
                .position(|candidate| candidate == feature);
            view.feature_ui.open_properties_at(index, feature);
        }

        Action::CreateHere => view.feature_ui.start_create(feature.ranges.clone()),

        Action::Delete => view.feature_ui.pending_delete = Some(feature.clone()),

        Action::AnnotateSlippage => {
            let range = &feature.ranges[0];
            let at = view
                .selection(sequence.len())
                .map(|span| span.start)
                .filter(|start| *start > range.start && *start < range.end)
                .unwrap_or(range.start + (range.end - range.start) / 2);
            view.feature_ui.slip = Some(SlipDialog {
                feature: feature.clone(),
                at: at + 1,
                shift: -1,
                message: None,
            });
        }

        Action::AlignFeature | Action::FindSimilar | Action::ExtractFeature => {
            let Some(feature_seq) = feature_sequence(sequence, feature) else {
                return;
            };

            let sequence_kind = sequence.kind;

            let request = match action {
                Action::AlignFeature => FeatureRequest::Align {
                    name: feature.name.clone(),
                    sequence: feature_seq,
                    kind: sequence_kind,
                },
                Action::FindSimilar => FeatureRequest::FindSimilar {
                    name: feature.name.clone(),
                    sequence: feature_seq,
                    kind: sequence_kind,
                },
                _ => FeatureRequest::Extract {
                    name: feature.name.clone(),
                    sequence: feature_seq,
                    kind: sequence_kind,
                },
            };

            view.feature_ui.pending = Some(request);
        }

        Action::BlastDna | Action::BlastProtein => {
            start_blast(action, feature, sequence, view);
        }

        Action::ScanCommonFeature => {
            let scope = if feature.crosses_origin(sequence.len()) {
                ScanScope::Document
            } else {
                ScanScope::Range(feature.start()..feature.end())
            };
            view.feature_ui.common.request_scan(scope);
            view.tab = DocTab::Map;
        }

        Action::ScanCommonDocument => {
            view.feature_ui.common.request_scan(ScanScope::Document);
            view.tab = DocTab::Map;
        }

        Action::OpenFeatureLibrary => {
            view.feature_ui.common.browser_open = true;
            view.tab = DocTab::Map;
        }

        Action::AddPrimerForward => {
            add_primer(view, data, feature, true);
        }

        Action::AddPrimerReverse => {
            add_primer(view, data, feature, false);
        }

        Action::Mutagenesis => {
            view.mutagenesis = mutagenesis_state(&data.sequence, feature);
        }

        Action::DesignPrimerPair => {
            if let Some(target) = design_target(&data.sequence, feature) {
                view.primers.begin_design(target, &data.primers);
            }
        }
    }
}

// ---------- Primers ----------

fn design_target(sequence: &Sequence, feature: &Feature) -> Option<std::ops::Range<usize>> {
    if sequence.kind != SeqKind::Dna || feature.ranges.len() != 1 {
        return None;
    }

    let range = feature.ranges.first()?;

    if range.start >= range.end || range.end > sequence.len() {
        return None;
    }

    sequence.residues.get(range.clone())?;

    Some(range.clone())
}

fn mutagenesis_state(
    sequence: &Sequence,
    feature: &Feature,
) -> Option<crate::ui::mutagenesis::MutagenesisState> {
    let range = design_target(sequence, feature)?;
    crate::ui::mutagenesis::MutagenesisState::new(sequence, range)
}

fn add_primer(view: &mut SeqViewState, data: &DocumentData, feature: &Feature, forward: bool) {
    let sequence = &data.sequence;

    if sequence.kind != SeqKind::Dna {
        return;
    }

    let Some(selected) = feature_sequence(sequence, feature) else {
        return;
    };

    let selected = selected.to_ascii_uppercase();

    let sequence = if forward {
        selected
    } else {
        crate::analysis::iupac::revcomp(&selected)
    };

    let suffix = if forward { "F" } else { "R" };

    let primer = Primer {
        name: view.primers.next_name(&data.primers, suffix),

        sequence,

        tail_len: 0,
        color: None,
    };

    view.primers.begin_new(primer, view.code_idx);
}

// ---------- Secuencias ----------

/// Residuos de la feature en la hebra superior (mayúsculas/minúsculas como en el documento).
/// `None` si no tiene rangos o alguno es inválido.
fn top_strand(sequence: &Sequence, feature: &Feature) -> Option<String> {
    if feature.ranges.is_empty() || !Feature::ranges_fit(&feature.ranges, sequence.len()) {
        return None;
    }

    let mut residues = String::new();
    for range in &feature.ranges {
        residues.push_str(sequence.residues.get(range.clone())?);
    }

    (!residues.is_empty()).then_some(residues)
}

/// Devuelve la secuencia de una feature en su orientación de lectura.
pub fn feature_sequence(sequence: &Sequence, feature: &Feature) -> Option<String> {
    let residues = top_strand(sequence, feature)?;

    if sequence.kind != SeqKind::Protein && feature.strand == Strand::Reverse {
        return Some(crate::analysis::iupac::reverse_complement(
            &residues,
            sequence.kind == SeqKind::Rna,
        ));
    }

    Some(residues)
}

fn amino_acids(sequence: &Sequence, feature: &Feature) -> Option<String> {
    if let Some(protein) = translation_of(feature) {
        return Some(protein.to_owned());
    }

    if feature.kind != "CDS" && feature.kind != "selection" {
        return None;
    }

    let nucleotides = feature_sequence(sequence, feature)?.to_ascii_uppercase();

    let skip = crate::analysis::codons::codon_skip(feature);

    if skip > nucleotides.len() {
        return None;
    }

    let code = feature
        .qualifier("transl_table")
        .and_then(crate::analysis::genetic_code::position_of_table)
        .map_or(&CODES[0], |index| &CODES[index]);

    let protein = crate::analysis::translate::translate_bases(&nucleotides, code, skip);

    Some(protein.trim_end_matches('*').to_owned())
}

// ---------- Propiedades ----------

fn properties(
    ctx: &egui::Context,
    sequence: &Sequence,
    originals: &Sequence,
    view: &mut SeqViewState,
) {
    let Some(feature) = view.feature_ui.props.clone() else {
        return;
    };

    let mut open = true;
    let width = overlay::dialog_width(ctx, 400.0);
    let body_height = overlay::window_body_height(ctx, 560.0).min(480.0);

    let title = trf!("Properties · {}", "Propiedades · {}", feature.name);
    WindowFrame::show_window(
        ctx,
        egui::Id::unique("feature_props"),
        &title,
        width,
        Some(overlay::dialog_height(ctx, 560.0)),
        true,
        &mut open,
        |ui| {
            egui::ScrollArea::vertical()
                .id_salt("feature_props_scroll")
                .max_height(body_height)
                .auto_shrink([false, true])
                .show(ui, |ui| {
                    let mut tab = view.feature_ui.props_tab;

                    ui.horizontal(|ui| {
                        ui.selectable_value(
                            &mut tab,
                            PropsTab::Details,
                            tr!("Details", "Detalles"),
                        );
                        ui.selectable_value(
                            &mut tab,
                            PropsTab::Alignments,
                            tr!("Alignments", "Alineamientos"),
                        );
                    });
                    ui.separator();

                    if tab == PropsTab::Details {
                        let length: usize = feature
                            .ranges
                            .iter()
                            .map(|range| range.end - range.start)
                            .sum();

                        let location =
                            format_location(&feature.ranges, sequence.len(), sequence.topology);

                        egui::Grid::new("props_grid")
                            .num_columns(2)
                            .spacing([14.0, 4.0])
                            .show(ui, |ui| {
                                let row = |ui: &mut egui::Ui, key: &str, value: String| {
                                    ui.label(RichText::new(key).weak());

                                    ui.label(value);

                                    ui.end_row();
                                };

                                row(ui, tr!("Name", "Nombre"), feature.name.clone());

                                row(ui, tr!("Type", "Tipo"), feature.kind.clone());

                                row(
                                    ui,
                                    tr!("Strand", "Hebra"),
                                    feature.strand.symbol().to_owned(),
                                );

                                row(ui, tr!("Location", "Localización"), location);

                                row(
                                    ui,
                                    tr!("Length", "Longitud"),
                                    trf!("{length} bp", "{length} pb"),
                                );

                                let top = top_strand(sequence, &feature)
                                    .unwrap_or_default()
                                    .to_ascii_uppercase();

                                if !top.is_empty() {
                                    let gc = top
                                        .chars()
                                        .filter(|base| matches!(base, 'G' | 'C'))
                                        .count();

                                    row(
                                        ui,
                                        "GC",
                                        format!("{:.1} %", gc as f32 * 100.0 / top.len() as f32,),
                                    );
                                }

                                if let Some(protein) = translation_of(&feature) {
                                    row(
                                        ui,
                                        tr!("Amino acids", "Aminoácidos"),
                                        format!("{} aa", protein.len(),),
                                    );

                                    row(
                                        ui,
                                        tr!("Mass", "Masa"),
                                        format!("{:.1} kDa", protein_kda(protein),),
                                    );

                                    row(
                                        ui,
                                        tr!("Monoisotopic mass", "Masa monoisotópica"),
                                        format!("{:.2} Da", protein_mono_da(protein)),
                                    );

                                    ui.label(RichText::new("pI").weak());
                                    ui.label(
                                        isoelectric_point(protein)
                                            .map_or("—".to_owned(), |pi| format!("{pi:.2}")),
                                    )
                                    .on_hover_text(tr!(
                                        "EMBOSS pKa set. Estimate; ignores neighbours and modifications.",
                                        "pKa de EMBOSS. Estimación; no considera vecinos ni modificaciones."
                                    ));
                                    ui.end_row();

                                    let (reduced, cystines) = extinction_280(protein);
                                    row(
                                        ui,
                                        tr!("ε280 (cystines)", "ε280 (cistinas)"),
                                        format!("{cystines} M⁻¹ cm⁻¹"),
                                    );
                                    row(
                                        ui,
                                        tr!("ε280 (reduced)", "ε280 (reducida)"),
                                        format!("{reduced} M⁻¹ cm⁻¹"),
                                    );
                                    row(
                                        ui,
                                        tr!("A280 of 1 g/L", "A280 de 1 g/L"),
                                        if cystines == 0 {
                                            "—".to_owned()
                                        } else {
                                            format!(
                                                "{:.3}",
                                                f64::from(cystines)
                                                    / (f64::from(protein_kda(protein)) * 1000.0)
                                            )
                                        },
                                    );
                                }

                                for (key, label) in [
                                    (qualifier::FRAME, tr!("Frame", "Marco")),
                                    (qualifier::START_SIGNAL, tr!("Start signal", "Señal de inicio")),
                                    (qualifier::CHANCE_E, tr!("Expected E", "E esperado")),
                                    (qualifier::VERDICT, tr!("Verdict", "Veredicto")),
                                ] {
                                    if let Some(value) = feature.qualifier(key) {
                                        row(ui, label, value.to_owned());
                                    }
                                }

                                for (at, shift) in crate::analysis::codons::slip_points(&feature) {
                                    row(
                                        ui,
                                        tr!("Ribosomal slip", "Salto ribosómico"),
                                        format!("{} ({shift:+})", at + 1),
                                    );
                                }

                                for (key, value) in &feature.qualifiers {
                                    let shown = |key: &str| {
                                        key == "translation" || qualifier::DETAIL.contains(&key)
                                    };


                                    if !shown(key) {
                                        row(ui, key, value.clone());
                                    }
                                }
                            });

                        let index = view
                            .feature_ui
                            .props_index
                            .filter(|index| originals.features.get(*index) == Some(&feature))
                            .or_else(|| {
                                originals
                                    .features
                                    .iter()
                                    .position(|candidate| candidate == &feature)
                            });

                        if let Some(index) = index {
                            ui.separator();

                            if ui.button(tr!("Edit feature…", "Editar feature…")).clicked()
                                && let Some(current) = originals.features.get(index)
                            {
                                view.feature_ui.start_editor(index, current);
                            }
                        }

                        if let Some(protein) = translation_of(&feature) {
                            ui.separator();

                            ui.horizontal(|ui| {
                                ui.label(
                                    egui::RichText::new(tr!("Translation", "Traducción"))
                                        .family(crate::ui::fonts::bold()),
                                );

                                if ui.small_button(tr!("Copy", "Copiar")).clicked() {
                                    ui.ctx().copy_text(protein.to_owned());
                                }
                            });

                            egui::ScrollArea::vertical()
                                .max_height(120.0)
                                .show(ui, |ui| {
                                    use crate::analysis::codons::{
                                        exon_codon_bounds, number_from, numbered_lines,
                                    };
                                    let first = number_from(&feature);
                                    // sin /number_from ni exones se deja la proteína tal cual
                                    if feature.qualifier("number_from").is_none()
                                        && feature.ranges.len() < 2
                                    {
                                        ui.label(RichText::new(protein).monospace());
                                    }
                                    for (number, line) in numbered_lines(protein, first, 50)
                                        .into_iter()
                                        .filter(|_| {
                                            feature.qualifier("number_from").is_some()
                                                || feature.ranges.len() > 1
                                        })
                                    {
                                        let blocks: Vec<&str> = line
                                            .as_bytes()
                                            .chunks(10)
                                            .map(|c| std::str::from_utf8(c).unwrap_or(""))
                                            .collect();
                                        ui.label(
                                            RichText::new(format!(
                                                "{number:>6}  {}",
                                                blocks.join(" ")
                                            ))
                                            .monospace(),
                                        );
                                    }
                                    // shortcut: numeración por exón solo con rangos de una hebra; sin numeración por dominio ni por isoforma
                                    if feature.kind == "CDS" && feature.ranges.len() > 1 {
                                        let skip = crate::analysis::codons::codon_skip(&feature);
                                        for (i, (a, b)) in
                                            exon_codon_bounds(&feature, skip).iter().enumerate()
                                        {
                                            ui.weak(trf!(
                                                "exon {}: {}–{}",
                                                "exón {}: {}–{}",
                                                i + 1,
                                                first + *a as i64,
                                                first + *b as i64
                                            ));
                                        }
                                    }
                                });
                        }
                    } else {
                        render_alignments_tab(ui, &mut view.feature_ui, &feature);
                    }

                    view.feature_ui.props_tab = tab;
                });
        },
    );

    if !open {
        view.feature_ui.props = None;
        view.feature_ui.alignments = None;
        view.feature_ui.alignments_request = None;
        view.feature_ui.alignments_computing = false;
    }
}

fn render_alignments_tab(ui: &mut egui::Ui, state: &mut FeatureUi, feature: &Feature) {
    if svg_action(ui, icons::refresh(), tr!("Refresh", "Actualizar")).clicked() {
        state.alignments = None;
        state.alignments_computing = false;
        state.alignments_message = None;
        state.alignments_request = Some(feature.clone());
    }

    if state.alignments.is_none()
        && !state.alignments_computing
        && state.alignments_request.is_none()
        && state.alignments_message.is_none()
    {
        state.alignments_request = Some(feature.clone());
    }

    if state.alignments_computing {
        ui.horizontal(|ui| {
            ui.spinner();
            ui.weak(tr!(
                "Computing alignments in the background…",
                "Calculando alineamientos en segundo plano…"
            ));
        });
    }

    if let Some(message) = &state.alignments_message {
        ui.weak(message);
    }

    let Some(alignments) = state.alignments.as_ref() else {
        return;
    };

    ui.label(
        egui::RichText::new(trn!(
            alignments.self_hits.len(),
            "Self-alignments ({} repeated match)",
            "Self-alignments ({} repeated matches)",
            "Autoalineamientos ({} coincidencia repetida)",
            "Autoalineamientos ({} coincidencias repetidas)",
            alignments.self_hits.len()
        ))
        .family(crate::ui::fonts::bold()),
    );
    show_hit_list(
        ui,
        "feature_self_alignments",
        &alignments.self_hits,
        tr!(
            "No other occurrences of this feature were found in the document.",
            "No se encontraron otras apariciones de esta feature en el documento."
        ),
    );

    ui.add_space(8.0);
    ui.separator();
    ui.add_space(4.0);

    ui.label(
        egui::RichText::new(trn!(
            alignments.cross_hits.len(),
            "Cross-document alignments ({} match)",
            "Cross-document alignments ({} matches)",
            "Alineamientos entre documentos ({} coincidencia)",
            "Alineamientos entre documentos ({} coincidencias)",
            alignments.cross_hits.len()
        ))
        .family(crate::ui::fonts::bold()),
    );
    show_hit_list(
        ui,
        "feature_cross_alignments",
        &alignments.cross_hits,
        tr!(
            "No significant matches in the other open documents.",
            "No hay coincidencias significativas en los demás documentos abiertos."
        ),
    );

    ui.add_space(8.0);
    ui.separator();
    ui.add_space(4.0);

    ui.label(
        egui::RichText::new(tr!("BLAST submissions", "Envíos a BLAST"))
            .family(crate::ui::fonts::bold()),
    );
    if state.blast_history.is_empty() {
        ui.weak(tr!(
            "No BLAST submissions in this session. Results open in the browser.",
            "No hay envíos a BLAST en esta sesión. Los resultados se abren en el navegador."
        ));
    } else {
        for summary in &state.blast_history {
            ui.horizontal(|ui| {
                ui.label(&summary.name);
                ui.weak(summary.program);
                ui.monospace(format!("RID {}", summary.rid));
                ui.weak(trf!(
                    "{} residues · {} s ago",
                    "{} residuos · hace {} s",
                    summary.query_len,
                    summary.submitted.elapsed().as_secs()
                ));
                if svg_action(ui, icons::folder_open(), tr!("Open", "Abrir")).clicked() {
                    let _ = open::that(blast::results_url(&summary.rid));
                }
            });
        }
        ui.add_space(2.0);
        ui.weak(tr!(
            "NCBI BLAST results are shown on the external page.",
            "Los resultados de NCBI BLAST se muestran en la página externa."
        ));
    }
}

fn hit_name(hit: &FeatureAlignmentHit) -> &str {
    hit.name
        .as_deref()
        .unwrap_or(tr!("This document", "Este documento"))
}

fn show_hit_list(ui: &mut egui::Ui, id: &str, hits: &[FeatureAlignmentHit], empty_message: &str) {
    if hits.is_empty() {
        ui.weak(empty_message);
        return;
    }

    egui::Grid::new(id)
        .num_columns(4)
        .striped(true)
        .spacing([10.0, 3.0])
        .show(ui, |ui| {
            ui.weak(tr!("Document", "Documento"));
            ui.weak(tr!("Range", "Rango"));
            ui.weak(tr!("Identity", "Identidad"));
            ui.weak(tr!("Coverage", "Cobertura"));
            ui.end_row();

            for hit in hits {
                ui.label(hit_name(hit));
                ui.monospace(format!("{}..{}", hit.start + 1, hit.end));
                ui.monospace(format!("{:.1}%", hit.identity));
                ui.monospace(format!("{:.1}%", hit.coverage));
                ui.end_row();
            }
        });
}

#[cfg(test)]
pub(crate) fn compute_feature_alignments(
    sequence: &Sequence,
    feature: &Feature,
    docs: &[(DocId, String, String, SeqKind)],
) -> FeatureAlignments {
    compute_feature_alignments_impl(sequence, feature, docs, None)
        .expect("sin cancelación, el trabajo termina")
}

/// Variante cancelable usada por el job runner.
pub(crate) fn compute_feature_alignments_cancellable(
    sequence: &Sequence,
    feature: &Feature,
    docs: &[(DocId, String, String, SeqKind)],
    cancel: &AtomicBool,
) -> Option<FeatureAlignments> {
    compute_feature_alignments_impl(sequence, feature, docs, Some(cancel))
}

fn compute_feature_alignments_impl(
    sequence: &Sequence,
    feature: &Feature,
    docs: &[(DocId, String, String, SeqKind)],
    cancel: Option<&AtomicBool>,
) -> Option<FeatureAlignments> {
    let Some(query) = feature_sequence(sequence, feature) else {
        return Some(FeatureAlignments::default());
    };
    // shortcut: features too long for the local search show no matches; add a message if users hit it.
    if !crate::analysis::alignment::local_search_fits(query.len(), sequence.residues.len()) {
        return Some(FeatureAlignments::default());
    }

    let config = match sequence.kind {
        SeqKind::Protein => crate::analysis::alignment::AlignmentConfig::protein_local(),
        SeqKind::Dna | SeqKind::Rna => crate::analysis::alignment::AlignmentConfig::dna_local(),
    };
    let query_len = query.len().max(1);

    let self_matches = match cancel {
        Some(cancel) => crate::analysis::alignment::find_local_matches_cancellable(
            &query,
            &sequence.residues,
            &config,
            cancel,
        )?,
        None => crate::analysis::alignment::find_local_matches(&query, &sequence.residues, &config),
    };

    let self_hits = self_matches
        .into_iter()
        .filter(|alignment| !overlaps_feature(alignment, feature))
        .filter_map(|alignment| alignment_hit(alignment, None, query_len))
        .take(20)
        .collect();

    let mut cross_hits: Vec<FeatureAlignmentHit> = Vec::new();

    for (_, name, residues, _) in docs.iter().filter(|(_, name, residues, kind)| {
        *kind == sequence.kind && !(name == &sequence.name && residues == &sequence.residues)
    }) {
        if cancel.is_some_and(|cancel| cancel.load(Ordering::Relaxed)) {
            return None;
        }

        let best = match cancel {
            Some(cancel) => crate::analysis::alignment::find_best_local_match_cancellable(
                &query, residues, &config, cancel,
            )?,
            None => crate::analysis::alignment::find_best_local_match(&query, residues, &config),
        };

        if let Some(hit) =
            best.and_then(|alignment| alignment_hit(alignment, Some(name), query_len))
        {
            cross_hits.push(hit);
        }
    }

    cross_hits.sort_by(|left, right| {
        (right.identity * right.coverage)
            .partial_cmp(&(left.identity * left.coverage))
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    Some(FeatureAlignments {
        self_hits,
        cross_hits,
    })
}

fn alignment_hit(
    alignment: crate::analysis::alignment::Alignment,
    name: Option<&str>,
    query_len: usize,
) -> Option<FeatureAlignmentHit> {
    let covered = alignment.query_end.saturating_sub(alignment.query_start);
    let coverage = covered as f32 * 100.0 / query_len.max(1) as f32;

    if alignment.identity < 50.0 || coverage < 30.0 {
        return None;
    }

    Some(FeatureAlignmentHit {
        name: name.map(str::to_owned),
        start: alignment.target_start,
        end: alignment.target_end,
        identity: alignment.identity,
        coverage: coverage.min(100.0),
    })
}

fn overlaps_feature(alignment: &crate::analysis::alignment::Alignment, feature: &Feature) -> bool {
    feature
        .ranges
        .iter()
        .any(|range| alignment.target_start < range.end && alignment.target_end > range.start)
}

// ---------- BLAST ----------

fn reading_dna(sequence: &Sequence, feature: &Feature) -> String {
    feature_sequence(sequence, feature)
        .unwrap_or_default()
        .to_ascii_uppercase()
        .replace('U', "T")
}

fn start_blast(action: Action, feature: &Feature, sequence: &Sequence, view: &mut SeqViewState) {
    let state = &mut view.feature_ui;

    if state.blast.is_some() {
        state.blast_msg = Some(
            tr!(
                "A submission is already in progress",
                "Ya hay un envío en curso"
            )
            .to_owned(),
        );

        return;
    }

    if state
        .last_blast
        .is_some_and(|time| time.elapsed() < Duration::from_secs(10))
    {
        state.blast_msg = Some(
            tr!(
                "NCBI asks to wait 10 s between submissions; try again in a few seconds",
                "El NCBI pide esperar 10 s entre envíos; inténtalo de nuevo en unos segundos"
            )
            .to_owned(),
        );

        return;
    }

    let (kind, query) = match action {
        Action::BlastProtein => (
            BlastKind::Protein,
            amino_acids(sequence, feature).unwrap_or_default(),
        ),

        _ => (BlastKind::Nucleotide, reading_dna(sequence, feature)),
    };

    if query.is_empty() {
        return;
    }

    state.last_blast = Some(Instant::now());

    state.blast = Some(blast::submit(kind, &feature.name, &query));

    state.blast_msg = Some(tr!("Submitting to NCBI BLAST…", "Enviando a NCBI BLAST…").to_owned());
}

fn blast_status(ctx: &egui::Context, view: &mut SeqViewState) {
    let state = &mut view.feature_ui;

    if let Some(job) = state.blast.as_ref() {
        match job.rx.try_recv() {
            Ok(Ok(submission)) => {
                let _ = open::that(blast::results_url(&submission.rid));

                state.blast_history.push(BlastSummary {
                    name: job.label.clone(),
                    program: job.kind.program(),
                    rid: submission.rid.clone(),
                    query_len: job.query_len,
                    submitted: Instant::now(),
                });
                if state.blast_history.len() > 10 {
                    state.blast_history.remove(0);
                }

                state.blast_msg = Some(trf!(
                    "BLAST submitted (RID {}). Results in the browser; estimated: ~{} s.",
                    "BLAST enviado (RID {}). Resultados en el navegador; estimado: ~{} s.",
                    submission.rid,
                    submission.rtoe,
                ));

                state.blast = None;
            }

            Ok(Err(error)) => {
                state.blast_msg = Some(trf!("BLAST failed: {error}", "BLAST falló: {error}"));

                state.blast = None;
            }

            Err(TryRecvError::Empty) => {
                ctx.request_repaint_after(Duration::from_millis(300));
            }

            Err(TryRecvError::Disconnected) => {
                state.blast_msg = Some(
                    tr!(
                        "BLAST: the submission was interrupted",
                        "BLAST: el envío se interrumpió"
                    )
                    .to_owned(),
                );

                state.blast = None;
            }
        }
    }

    if let Some(message) = state.blast_msg.clone() {
        let mut close = false;

        egui::Area::new(egui::Id::unique("blast_toast"))
            .order(egui::Order::Foreground)
            .anchor(Align2::RIGHT_BOTTOM, egui::vec2(-16.0, -48.0))
            .show(ctx, |ui| {
                egui::Frame::popup(ui.style()).show(ui, |ui| {
                    ui.set_max_width(340.0);

                    ui.horizontal(|ui| {
                        ui.label(message);

                        if crate::ui::layout::icon_button(
                            ui,
                            "×",
                            tr!("Close BLAST notice", "Cerrar aviso de BLAST"),
                        )
                        .clicked()
                        {
                            close = true;
                        }
                    });
                });
            });

        if close {
            state.blast_msg = None;
        }
    }
}

// ---------- Selección temporal ----------

/// Selección posible con origen circular: varios rangos.
pub fn selection_feature_ranges(ranges: Vec<Range<usize>>) -> Feature {
    let lo = ranges.first().map_or(0, |range| range.start);
    let hi = ranges.last().map_or(0, |range| range.end);
    Feature {
        name: trf!("Selection {}..{}", "Selección {}..{}", lo + 1, hi),
        kind: "selection".to_owned(),
        strand: Strand::Forward,
        ranges,
        qualifiers: Vec::new(),
    }
}

// ---------- Tests ----------

#[cfg(test)]
mod tests {
    use super::*;

    fn template() -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.residues = "ACGT".repeat(30);

        sequence
    }

    #[test]
    fn design_uses_selection_coordinates() {
        let sequence = template();

        let feature = selection_feature_ranges(vec![20..40]);

        assert_eq!(design_target(&sequence, &feature,), Some(20..40),);
    }

    #[test]
    fn design_accepts_single_base_target() {
        let sequence = template();

        let feature = selection_feature_ranges(vec![20..21]);

        assert_eq!(design_target(&sequence, &feature,), Some(20..21),);
    }

    #[test]
    fn design_rejects_non_dna() {
        let mut sequence = template();

        sequence.kind = SeqKind::Protein;

        assert!(design_target(&sequence, &selection_feature_ranges(vec![20..40]),).is_none());
    }

    #[test]
    fn design_accepts_regular_features() {
        let sequence = template();

        let mut feature = selection_feature_ranges(vec![20..40]);

        feature.kind = "gene".to_owned();

        assert_eq!(design_target(&sequence, &feature), Some(20..40));
    }

    #[test]
    fn feature_sequence_uses_reading_orientation() {
        let sequence = template();
        let mut feature = selection_feature_ranges(vec![0..4]);
        feature.strand = Strand::Reverse;
        feature.ranges = crate::model::single_range(0..3);

        assert_eq!(
            feature_sequence(&sequence, &feature).as_deref(),
            Some("CGT")
        );

        feature.ranges = vec![0..2, 8..10];
        assert_eq!(
            feature_sequence(&sequence, &feature).as_deref(),
            Some("GTGT")
        );
    }

    #[test]
    fn feature_sequence_reverse_uses_u_for_rna() {
        for (kind, residues, expected) in [
            (SeqKind::Dna, "acgttagc", "TAACGT"),
            (SeqKind::Rna, "acguuagc", "UAACGU"),
        ] {
            let mut sequence = Sequence::new_empty(kind);
            sequence.residues = residues.into();
            let mut feature = selection_feature_ranges(vec![0..6]);
            feature.strand = Strand::Reverse;
            assert_eq!(
                feature_sequence(&sequence, &feature)
                    .unwrap()
                    .to_ascii_uppercase(),
                expected
            );
        }
    }

    #[test]
    fn amino_acids_honours_codon_start() {
        let mut sequence = template();
        sequence.residues = "GATGAAATAA".into();
        let mut feature = selection_feature_ranges(vec![0..10]);
        feature.kind = "CDS".to_owned();
        feature.qualifiers = vec![("codon_start".into(), "2".into())];
        assert_eq!(amino_acids(&sequence, &feature).as_deref(), Some("MK"));

        feature.qualifiers = vec![("codon_start".into(), "9".into())];
        feature.ranges = vec![0..2];
        assert_eq!(amino_acids(&sequence, &feature), Some(String::new()));
    }

    #[test]
    fn feature_sequence_rejects_invalid_ranges() {
        let sequence = template();
        let mut feature = selection_feature_ranges(vec![0..4]);
        feature.ranges = vec![0..4, 200..210];

        assert!(feature_sequence(&sequence, &feature).is_none());
    }

    #[test]
    fn feature_alignment_self_hits_follow_language() {
        let query = "ACGTACGT";
        let mut sequence = template();
        sequence.residues = format!("{query}TTTT{query}");
        let feature = selection_feature_ranges(vec![0..8]);
        // Se calcula en inglés y se muestra en español: el nombre no puede venir ya traducido.
        let alignments = compute_feature_alignments(&sequence, &feature, &[]);
        let hit = alignments.self_hits.first().expect("self hit");
        assert_eq!(hit_name(hit), "This document");
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        assert_eq!(hit_name(hit), "Este documento");
    }

    #[test]
    fn computes_repeats_and_cross_document_alignments() {
        let query = "ACGTACGT";
        let mut sequence = template();
        sequence.name = "source".to_owned();
        sequence.residues = format!("{query}TTTT{query}");

        let feature = selection_feature_ranges(vec![0..8]);
        let docs = vec![
            (
                DocId(1),
                sequence.name.clone(),
                sequence.residues.clone(),
                sequence.kind,
            ),
            (
                DocId(2),
                "other".to_owned(),
                format!("GGGG{query}CCCC"),
                SeqKind::Dna,
            ),
        ];

        let alignments = compute_feature_alignments(&sequence, &feature, &docs);

        assert!(
            alignments
                .self_hits
                .iter()
                .any(|hit| hit.start == 12 && hit.end == 20),
            "expected the repeat outside the source feature"
        );

        let cross = alignments
            .cross_hits
            .iter()
            .find(|hit| hit.name.as_deref() == Some("other"))
            .expect("cross-document hit");
        assert_eq!(cross.start, 4);
        assert_eq!(cross.end, 12);
        assert_eq!(cross.identity, 100.0);
    }

    #[test]
    fn feature_drag_moves_and_clamps_ranges() {
        let mut ui = FeatureUi::default();
        ui.begin_feature_drag(2, vec![10..20, 30..35], 15);

        assert!(ui.drag_feature_to(25, 100));
        assert_eq!(ui.take_feature_move(), None);
        assert_eq!(ui.drag_preview(), Some((2, &[20..30, 40..45][..])));
        ui.end_feature_drag();
        assert_eq!(
            ui.take_feature_move(),
            Some(FeatureMove {
                index: 2,
                ranges: vec![20..30, 40..45],
            })
        );

        ui.begin_feature_drag(0, crate::model::single_range(5..10), 7);
        assert!(ui.drag_feature_to(0, 100));
        ui.end_feature_drag();
        assert_eq!(
            ui.take_feature_move(),
            Some(FeatureMove {
                index: 0,
                ranges: crate::model::single_range(0..5),
            })
        );

        ui.end_feature_drag();
        assert!(!ui.is_dragging_feature());
        assert!(!ui.drag_feature_to(50, 100));
    }

    #[test]
    fn design_rejects_multiple_ranges() {
        let sequence = template();

        let mut feature = selection_feature_ranges(vec![20..40]);

        feature.ranges = vec![20..30, 40..50];

        assert!(design_target(&sequence, &feature,).is_none());
    }

    #[test]
    fn design_rejects_outdated_selection() {
        let sequence = template();

        let feature = selection_feature_ranges(vec![100..151]);

        assert!(design_target(&sequence, &feature,).is_none());
    }

    #[test]
    fn design_rejects_empty_range() {
        let sequence = template();

        let mut feature = selection_feature_ranges(vec![20..40]);

        feature.ranges = crate::model::single_range(20..20);

        assert!(design_target(&sequence, &feature,).is_none());
    }

    #[test]
    fn feature_sequence_skips_insertion_parts() {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "AACCGGTT".to_owned();
        let mut feature = selection_feature_ranges(vec![0..2]);

        feature.ranges = vec![0..2, 5..5];
        assert_eq!(feature_sequence(&sequence, &feature).as_deref(), Some("AA"));

        feature.ranges = crate::model::single_range(5..5);
        assert_eq!(feature_sequence(&sequence, &feature), None);
    }

    #[test]
    fn selecting_an_insertion_then_delete_keeps_residues() {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "AACCGGTTAA".to_owned();
        let mut feature = selection_feature_ranges(vec![0..2]);
        feature.ranges = crate::model::single_range(5..5);
        let data = DocumentData::new(sequence.clone());
        let mut view = SeqViewState::new(&sequence);
        view.caret = Some(5);

        let ctx = egui::Context::default();
        perform(Action::Select, &feature, &data, &sequence, &mut view, &ctx);
        assert_eq!(view.selection(sequence.len()), None);

        let mut harness = egui_kittest::Harness::new_ui_state(
            |ui, (view, edited): &mut (SeqViewState, bool)| {
                *edited |= crate::ui::edit_input::read(ui, &sequence, view).is_some();
            },
            (view, false),
        );
        harness.key_press(egui::Key::Delete);
        harness.run();
        assert!(!harness.state().1, "Delete must not remove a neighbor base");

        // Control: with a caret the same key does edit, so the check above can fail.
        harness.state_mut().0.caret = Some(5);
        harness.key_press(egui::Key::Delete);
        harness.run();
        assert!(harness.state().1);
    }

    #[test]
    fn the_properties_panel_numbers_the_translation() {
        use egui_kittest::kittest::Queryable;
        crate::i18n::set_lang(crate::i18n::Lang::En);
        let mut sequence = template();
        sequence.residues = "ATGAAACCCGGGTTTAAATAA".to_owned();
        let mut feature = selection_feature_ranges(vec![0..6, 9..21]);
        feature.kind = "CDS".to_owned();
        feature.qualifiers = vec![
            ("translation".into(), "MKPGFK".into()),
            ("number_from".into(), "100".into()),
        ];
        let data = DocumentData::new(sequence.clone());
        let mut view = SeqViewState::new(&sequence);
        view.feature_ui.open_properties(&feature);
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(700.0, 700.0))
            .with_accessibility_check(false)
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui_state(
                |ui, (data, view): &mut (DocumentData, SeqViewState)| {
                    let display = data.sequence.clone();
                    show(ui.ctx(), data, &display, view);
                },
                (data, view),
            );
        harness.run_steps(3);
        harness.get_by_label_contains("100  MKPGFK");
        harness.get_by_label("exon 1: 100–101");
        harness.get_by_label("exon 2: 102–105");
    }
}
