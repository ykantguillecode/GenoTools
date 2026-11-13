//! Menú contextual y propiedades.
//! Compartido por Sequence y Map.

use std::sync::mpsc::TryRecvError;
use std::time::{Duration, Instant};

use eframe::egui::{self, Align2, Pos2, RichText};

use crate::blast::{self, BlastJob, BlastKind};
use crate::genetic_code::CODES;
use crate::model::primer::Primer;
use crate::model::{DocumentData, Feature, SeqKind, Sequence, Strand};
use crate::ui::seqview::{SeqViewState, complement, protein_kda, translation_of};

const COPY_WITH_ENDS: bool = false;

#[derive(Default)]
pub struct FeatureUi {
    menu: Option<MenuTarget>,
    props: Option<Feature>,
    blast: Option<BlastJob>,
    blast_msg: Option<String>,
    last_blast: Option<Instant>,
}

struct MenuTarget {
    feature: Feature,
    pos: Pos2,
    fresh: bool,
}

impl FeatureUi {
    pub fn open_menu(&mut self, feature: &Feature, pos: Pos2) {
        self.menu = Some(MenuTarget {
            feature: feature.clone(),

            pos,
            fresh: true,
        });
    }
}

#[derive(Clone, Copy)]
enum Action {
    CopyDna,
    CopyComplement,
    CopyReverseComplement,
    CopyAminoAcids,

    Select,
    Properties,

    BlastDna,
    BlastProtein,

    AddPrimerForward,
    AddPrimerReverse,
    DesignPrimerPair,
}

pub fn show(ctx: &egui::Context, data: &DocumentData, display: &Sequence, view: &mut SeqViewState) {
    menu(ctx, data, display, view);

    properties(ctx, display, view);

    blast_status(ctx, view);
}

// ---------- Menú ----------

fn menu(ctx: &egui::Context, data: &DocumentData, sequence: &Sequence, view: &mut SeqViewState) {
    let Some(target) = view.feature_ui.menu.as_ref() else {
        return;
    };

    let feature = target.feature.clone();

    let pos = target.pos;

    let fresh = target.fresh;

    let has_amino_acids = amino_acids(sequence, &feature).is_some();

    let is_selection = feature.kind == "selection";

    let is_dna = sequence.kind == SeqKind::Dna;

    let can_design = design_target(&data.sequence, &feature).is_some();

    let _amino_acid_label = if is_selection {
        "Copy translation (frame +1)"
    } else {
        "Copy amino acids"
    };

    let mut chosen = None;

    let area = egui::Area::new(egui::Id::unique("feature_menu"))
        .order(egui::Order::Foreground)
        .fixed_pos(pos)
        .show(ctx, |ui| {
            egui::Frame::popup(ui.style()).show(ui, |ui| {
                ui.label(RichText::new(&feature.name).strong());

                // Unified header: always show type/strand and length
                let length: usize = feature
                    .ranges
                    .iter()
                    .map(|range| range.end - range.start)
                    .sum();
                ui.weak(format!("{} · {} · {} bp", feature.kind, feature.strand.symbol(), length));

                ui.separator();

                let mut item = |ui: &mut egui::Ui, enabled: bool, text: &str, action: Action| {
                    if ui
                        .add_enabled(enabled, egui::Button::new(text).frame(false))
                        .clicked()
                    {
                        chosen = Some(action);
                    }
                };

                // Copy actions - always available
                item(ui, true, "Copy DNA (5'→3')", Action::CopyDna);
                item(ui, true, "Copy complement (3'→5')", Action::CopyComplement);
                item(
                    ui,
                    true,
                    "Copy reverse complement (5'→3')",
                    Action::CopyReverseComplement,
                );
                item(
                    ui,
                    has_amino_acids,
                    "Copy amino acids",
                    Action::CopyAminoAcids,
                );

                ui.separator();

                // Navigation - always available
                item(ui, true, "Select region", Action::Select);
                item(ui, true, "Properties…", Action::Properties);

                ui.separator();

                // BLAST - always available
                item(ui, true, "BLAST sequence (blastn)", Action::BlastDna);
                item(
                    ui,
                    has_amino_acids,
                    "BLAST protein (blastp)",
                    Action::BlastProtein,
                );

                // Primer design - for DNA sequences (both features and selections)
                if is_dna {
                    ui.separator();
                    item(ui, true, "Añadir primer forward", Action::AddPrimerForward);
                    item(ui, true, "Añadir primer reverse", Action::AddPrimerReverse);
                    item(ui, can_design, "Diseñar pareja…", Action::DesignPrimerPair);
                }
            });
        });

    let pressed_outside = ctx.input(|input| {
        input.pointer.any_pressed()
            && input
                .pointer
                .interact_pos()
                .is_some_and(|position| !area.response.rect.contains(position))
    });

    let escape = ctx.input(|input| input.key_pressed(egui::Key::Escape));

    if let Some(action) = chosen {
        view.feature_ui.menu = None;

        perform(action, &feature, data, sequence, view, ctx);

        ctx.request_repaint();
    } else if escape || (pressed_outside && !fresh) {
        view.feature_ui.menu = None;
    } else if let Some(target) = view.feature_ui.menu.as_mut() {
        target.fresh = false;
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
            ctx.copy_text(tagged(top_strand(sequence, feature), "5'", "3'"));
        }

        Action::CopyComplement => {
            let rna = sequence.kind == SeqKind::Rna;

            let copied: String = top_strand(sequence, feature)
                .chars()
                .map(|base| complement(base, rna))
                .collect();

            ctx.copy_text(tagged(copied, "3'", "5'"));
        }

        Action::CopyReverseComplement => {
            let rna = sequence.kind == SeqKind::Rna;

            let copied: String = top_strand(sequence, feature)
                .chars()
                .rev()
                .map(|base| complement(base, rna))
                .collect();

            ctx.copy_text(tagged(copied, "5'", "3'"));
        }

        Action::CopyAminoAcids => {
            if let Some(protein) = amino_acids(sequence, feature) {
                ctx.copy_text(protein);
            }
        }

        Action::Select => {
            view.anchor = Some(feature.start());

            view.head = feature.end().saturating_sub(1).max(feature.start());

            view.caret = None;

            view.scroll_to = Some(feature.start());
        }

        Action::Properties => {
            view.feature_ui.props = Some(feature.clone());
        }

        Action::BlastDna | Action::BlastProtein => {
            start_blast(action, feature, sequence, view);
        }

        Action::AddPrimerForward => {
            add_primer(view, data, feature, true);
        }

        Action::AddPrimerReverse => {
            add_primer(view, data, feature, false);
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
    if sequence.kind != SeqKind::Dna || feature.kind != "selection" || feature.ranges.len() != 1 {
        return None;
    }

    let range = feature.ranges.first()?;

    if range.start >= range.end || range.end > sequence.len() {
        return None;
    }

    sequence.residues.get(range.clone())?;

    Some(range.clone())
}

fn add_primer(view: &mut SeqViewState, data: &DocumentData, feature: &Feature, forward: bool) {
    let sequence = &data.sequence;

    if sequence.kind != SeqKind::Dna || feature.kind != "selection" {
        return;
    }

    let Some(range) = feature.ranges.first() else {
        return;
    };

    let Some(selected) = sequence.residues.get(range.clone()) else {
        return;
    };

    let selected = selected.to_ascii_uppercase();

    let sequence = if forward {
        selected
    } else {
        crate::restriction::revcomp(&selected)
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

fn tagged(sequence: String, left: &str, right: &str) -> String {
    if COPY_WITH_ENDS {
        format!("{left}-{sequence}-{right}",)
    } else {
        sequence
    }
}

fn top_strand(sequence: &Sequence, feature: &Feature) -> String {
    let residues = sequence.residues.as_bytes();

    feature
        .ranges
        .iter()
        .flat_map(|range| residues.get(range.clone()).unwrap_or(&[]).iter())
        .map(|&base| (base as char).to_ascii_uppercase())
        .collect()
}

fn amino_acids(sequence: &Sequence, feature: &Feature) -> Option<String> {
    if let Some(protein) = translation_of(feature) {
        return Some(protein.to_owned());
    }

    if feature.kind != "CDS" && feature.kind != "selection" {
        return None;
    }

    let mut nucleotides: Vec<char> = top_strand(sequence, feature).chars().collect();

    if feature.strand == Strand::Reverse {
        let rna = sequence.kind == SeqKind::Rna;

        nucleotides = nucleotides
            .iter()
            .rev()
            .map(|&base| complement(base, rna))
            .collect();
    }

    let skip = feature
        .qualifier("codon_start")
        .and_then(|value| value.trim().parse::<usize>().ok())
        .map_or(0, |value| value.clamp(1, 3) - 1);

    let code = feature
        .qualifier("transl_table")
        .and_then(|value| value.trim().parse::<u8>().ok())
        .and_then(|id| CODES.iter().find(|code| code.id == id))
        .unwrap_or(&CODES[0]);

    let index = |base: char| match base.to_ascii_uppercase() {
        'T' | 'U' => Some(0),
        'C' => Some(1),
        'A' => Some(2),
        'G' => Some(3),
        _ => None,
    };

    let mut protein = String::new();

    for codon in nucleotides.get(skip..)?.chunks_exact(3) {
        match (index(codon[0]), index(codon[1]), index(codon[2])) {
            (Some(first), Some(second), Some(third)) => {
                protein.push(code.aa(16 * first + 4 * second + third));
            }

            _ => {
                protein.push('X');
            }
        }
    }

    Some(protein.trim_end_matches('*').to_owned())
}

// ---------- Propiedades ----------

fn properties(ctx: &egui::Context, sequence: &Sequence, view: &mut SeqViewState) {
    let Some(feature) = view.feature_ui.props.clone() else {
        return;
    };

    let mut open = true;

    egui::Window::new(format!("Properties · {}", feature.name,))
        .id(egui::Id::unique("feature_props"))
        .open(&mut open)
        .collapsible(false)
        .default_width(400.0)
        .pivot(Align2::CENTER_CENTER)
        .default_pos(ctx.content_rect().center())
        .show(ctx, |ui| {
            let length: usize = feature
                .ranges
                .iter()
                .map(|range| range.end - range.start)
                .sum();

            let location = feature
                .ranges
                .iter()
                .map(|range| format!("{}..{}", range.start + 1, range.end,))
                .collect::<Vec<_>>()
                .join(", ");

            egui::Grid::new("props_grid")
                .num_columns(2)
                .spacing([14.0, 4.0])
                .show(ui, |ui| {
                    let row = |ui: &mut egui::Ui, key: &str, value: String| {
                        ui.label(RichText::new(key).weak());

                        ui.label(value);

                        ui.end_row();
                    };

                    row(ui, "Name", feature.name.clone());

                    row(ui, "Type", feature.kind.clone());

                    row(ui, "Strand", feature.strand.symbol().to_owned());

                    row(ui, "Location", location);

                    row(ui, "Length", format!("{length} bp"));

                    let top = top_strand(sequence, &feature);

                    if !top.is_empty() {
                        let gc = top.chars().filter(|base| matches!(base, 'G' | 'C')).count();

                        row(
                            ui,
                            "GC",
                            format!("{:.1} %", gc as f32 * 100.0 / top.len() as f32,),
                        );
                    }

                    if let Some(protein) = translation_of(&feature) {
                        row(ui, "Amino acids", format!("{} aa", protein.len(),));

                        row(ui, "Mass", format!("{:.1} kDa", protein_kda(protein),));
                    }

                    for (key, label) in [
                        ("frame", "Frame"),
                        ("start_signal", "Start signal"),
                        ("chance_e", "Chance E"),
                        ("orf_verdict", "Verdict"),
                    ] {
                        if let Some(value) = feature.qualifier(key) {
                            row(ui, label, value.to_owned());
                        }
                    }

                    for (key, value) in &feature.qualifiers {
                        let shown = [
                            "translation",
                            "frame",
                            "start_signal",
                            "chance_e",
                            "orf_verdict",
                        ];

                        if !shown.contains(&key.as_str()) {
                            row(ui, key, value.clone());
                        }
                    }
                });

            if let Some(protein) = translation_of(&feature) {
                ui.separator();

                ui.horizontal(|ui| {
                    ui.strong("Translation");

                    if ui.small_button("Copy").clicked() {
                        ui.ctx().copy_text(protein.to_owned());
                    }
                });

                egui::ScrollArea::vertical()
                    .max_height(120.0)
                    .show(ui, |ui| {
                        ui.label(RichText::new(protein).monospace());
                    });
            }
        });

    if !open {
        view.feature_ui.props = None;
    }
}

// ---------- BLAST ----------

fn reading_dna(sequence: &Sequence, feature: &Feature) -> String {
    let top = top_strand(sequence, feature);

    let copied: String = if feature.strand == Strand::Reverse {
        let rna = sequence.kind == SeqKind::Rna;

        top.chars()
            .rev()
            .map(|base| complement(base, rna))
            .collect()
    } else {
        top
    };

    copied.replace('U', "T")
}

fn start_blast(action: Action, feature: &Feature, sequence: &Sequence, view: &mut SeqViewState) {
    let state = &mut view.feature_ui;

    if state.blast.is_some() {
        state.blast_msg = Some("Ya hay un envío en curso".to_owned());

        return;
    }

    if state
        .last_blast
        .is_some_and(|time| time.elapsed() < Duration::from_secs(10))
    {
        state.blast_msg = Some(
            "El NCBI pide esperar 10 s entre envíos; \
             inténtalo de nuevo en unos segundos"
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

    state.blast_msg = Some("Enviando a NCBI BLAST…".to_owned());
}

fn blast_status(ctx: &egui::Context, view: &mut SeqViewState) {
    let state = &mut view.feature_ui;

    if let Some(job) = state.blast.as_ref() {
        match job.rx.try_recv() {
            Ok(Ok(submission)) => {
                let _ = open::that(blast::results_url(&submission.rid));

                state.blast_msg = Some(format!(
                    "BLAST enviado (RID {}). \
                         Resultados en el navegador; \
                         estimado: ~{} s.",
                    submission.rid, submission.rtoe,
                ));

                state.blast = None;
            }

            Ok(Err(error)) => {
                state.blast_msg = Some(format!("BLAST falló: {error}",));

                state.blast = None;
            }

            Err(TryRecvError::Empty) => {
                ctx.request_repaint_after(Duration::from_millis(300));
            }

            Err(TryRecvError::Disconnected) => {
                state.blast_msg = Some("BLAST: el envío se interrumpió".to_owned());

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

                        if ui.small_button("×").clicked() {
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

/// lo y hi son inclusivos.
pub fn selection_feature(lo: usize, hi: usize) -> Feature {
    Feature {
        name: format!("Selection {}..{}", lo + 1, hi + 1,),

        kind: "selection".to_owned(),

        strand: Strand::Forward,

        ranges: vec![lo..hi + 1],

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

        let feature = selection_feature(20, 39);

        assert_eq!(design_target(&sequence, &feature,), Some(20..40),);
    }

    #[test]
    fn design_accepts_single_base_target() {
        let sequence = template();

        let feature = selection_feature(20, 20);

        assert_eq!(design_target(&sequence, &feature,), Some(20..21),);
    }

    #[test]
    fn design_rejects_non_dna() {
        let mut sequence = template();

        sequence.kind = SeqKind::Protein;

        assert!(design_target(&sequence, &selection_feature(20, 39),).is_none());
    }

    #[test]
    fn design_rejects_regular_features() {
        let sequence = template();

        let mut feature = selection_feature(20, 39);

        feature.kind = "gene".to_owned();

        assert!(design_target(&sequence, &feature,).is_none());
    }

    #[test]
    fn design_rejects_multiple_ranges() {
        let sequence = template();

        let mut feature = selection_feature(20, 39);

        feature.ranges = vec![20..30, 40..50];

        assert!(design_target(&sequence, &feature,).is_none());
    }

    #[test]
    fn design_rejects_outdated_selection() {
        let sequence = template();

        let feature = selection_feature(100, 150);

        assert!(design_target(&sequence, &feature,).is_none());
    }

    #[test]
    fn design_rejects_empty_range() {
        let sequence = template();

        let mut feature = selection_feature(20, 39);

        feature.ranges = vec![20..20];

        assert!(design_target(&sequence, &feature,).is_none());
    }
}
