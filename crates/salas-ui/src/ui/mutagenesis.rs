//! Mutagénesis dirigida: edita la plantilla y diseña los primers alrededor.
//!
//! No simula la PCR: el documento mutado es la plantilla con la edición
//! aplicada, que es lo que se obtiene tras la reacción.

use std::ops::Range;

use eframe::egui::{self, RichText};

use crate::analysis::genetic_code::CODES;
use crate::analysis::iupac::revcomp;
use crate::analysis::oligo::{self, Severity};
use crate::analysis::tm::{self, TmParams};
use crate::model::edit::History;
use crate::model::primer::Primer;
use crate::model::{DocumentData, Feature, SeqKind, Sequence};
use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame::{self, WindowFrame};

pub(crate) const MAX_TARGET: usize = 30;
const FLANK_RANGE: std::ops::RangeInclusive<usize> = 10..=25;
const LABEL_W: f32 = 56.0;
const QUIKCHANGE_TM: f64 = 68.0;

/// Aminoácidos que ofrece el modo codón, con su nombre de tres letras.
const AMINO: [(char, &str); 21] = [
    ('A', "Ala"),
    ('R', "Arg"),
    ('N', "Asn"),
    ('D', "Asp"),
    ('C', "Cys"),
    ('Q', "Gln"),
    ('E', "Glu"),
    ('G', "Gly"),
    ('H', "His"),
    ('I', "Ile"),
    ('L', "Leu"),
    ('K', "Lys"),
    ('M', "Met"),
    ('F', "Phe"),
    ('P', "Pro"),
    ('S', "Ser"),
    ('T', "Thr"),
    ('W', "Trp"),
    ('Y', "Tyr"),
    ('V', "Val"),
    ('*', "Stop"),
];

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Mode {
    Replace,
    Codon,
    Delete,
    Insert,
}

/// Sustituye `[start, end)` por `new`; `start == end` es una inserción.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Edit {
    pub start: usize,
    pub end: usize,
    pub new: String,
}

pub(crate) enum Outcome {
    Create(Edit),
    PrimersOnly(Edit),
    Cancel,
}

pub(crate) struct MutagenesisState {
    range: Range<usize>,
    pub original: String,
    mode: Mode,
    pub text: String,
    amino: usize,
    pub flank: usize,
}

impl MutagenesisState {
    /// Abre la herramienta sobre la selección del documento; el error ya está traducido.
    pub fn open_for(document: &crate::ui::seqview::Document) -> Result<Self, String> {
        let n = document.data.sequence.len();
        document
            .view
            .selection(n)
            .and_then(|span| span.linear(n))
            .and_then(|range| Self::new(&document.data.sequence, range))
            .ok_or_else(|| {
                trf!(
                    "Select 1 to {} DNA bases first.",
                    "Selecciona antes de 1 a {} bases de ADN.",
                    MAX_TARGET
                )
            })
    }

    /// `None` si no es ADN o el objetivo no tiene de 1 a 30 bases.
    pub fn new(sequence: &Sequence, range: Range<usize>) -> Option<Self> {
        if sequence.kind != SeqKind::Dna || range.is_empty() || range.len() > MAX_TARGET {
            return None;
        }
        let original = sequence.residues.get(range.clone())?.to_ascii_uppercase();
        Some(Self {
            range,
            original,
            mode: Mode::Replace,
            text: String::new(),
            amino: 0,
            flank: 15,
        })
    }

    fn edit(&self, code_idx: usize) -> Result<Edit, &'static str> {
        let Range { start, end } = self.range;
        let edit = match self.mode {
            Mode::Delete => Edit {
                start,
                end,
                new: String::new(),
            },
            Mode::Insert => Edit {
                start: end,
                end,
                new: self.bases()?,
            },
            Mode::Replace => Edit {
                start,
                end,
                new: self.bases()?,
            },
            Mode::Codon => {
                if self.range.len() != 3 {
                    return Err(tr!(
                        "Select exactly 3 bases.",
                        "Selecciona exactamente 3 bases."
                    ));
                }
                let new = CODES[code_idx]
                    .codons_for(AMINO[self.amino].0)
                    .into_iter()
                    .next()
                    .ok_or(tr!(
                        "No codon for this amino acid in the genetic code.",
                        "No hay codón para este aminoácido en el código genético."
                    ))?;
                Edit { start, end, new }
            }
        };
        if edit.new == self.original && self.mode != Mode::Insert {
            return Err(tr!(
                "The new bases equal the original.",
                "Las bases nuevas son iguales a las originales."
            ));
        }
        Ok(edit)
    }

    fn bases(&self) -> Result<String, &'static str> {
        let text = self.text.trim().to_ascii_uppercase();
        if text.is_empty() || !crate::analysis::iupac::is_acgt(&text) {
            return Err(tr!("Only A, C, G and T.", "Solo A, C, G y T."));
        }
        Ok(text)
    }
}

/// Etiqueta corta de la edición, con posiciones desde 1.
pub(crate) fn change_label(original: &str, edit: &Edit) -> String {
    let at = edit.start + 1;
    if edit.start == edit.end {
        format!("{}_{}ins{}", edit.start, at, edit.new)
    } else if edit.new.is_empty() {
        format!("{at}_{}del", edit.end)
    } else {
        format!("{at}{original}>{}", edit.new)
    }
}

fn touches(feature: &Feature, edit: &Edit) -> bool {
    feature.ranges.iter().any(|range| {
        !range.is_empty()
            && if edit.start == edit.end {
                range.start < edit.start && edit.start < range.end
            } else {
                range.start < edit.end && edit.start < range.end
            }
    })
}

/// Plantilla con la edición aplicada. Las anotaciones las reajusta `History`.
pub(crate) fn mutated_sequence(
    template: &Sequence,
    edit: &Edit,
    label: &str,
    name: String,
) -> Sequence {
    let mut out = template.clone();
    out.name = name;
    out.warnings.clear();
    for feature in out.features.iter_mut().filter(|f| touches(f, edit)) {
        feature
            .qualifiers
            .push(("note".to_owned(), format!("mutagenesis: {label}")));
    }
    History::default().apply(&mut out, edit.start, edit.end, &edit.new);

    debug_assert_eq!(
        out.len(),
        template.len() - (edit.end - edit.start) + edit.new.len()
    );
    debug_assert_eq!(out.residues[..edit.start], template.residues[..edit.start]);
    debug_assert_eq!(
        out.residues[edit.start + edit.new.len()..],
        template.residues[edit.end..]
    );
    out
}

/// Primer directo y su complemento inverso.
///
/// shortcut: no da la vuelta al origen de una plantilla circular; los primers
/// cerca del origen salen más cortos. Hacerlo si lo piden.
pub(crate) fn primer_pair(template: &str, edit: &Edit, flank: usize) -> (String, String) {
    let before = &template[edit.start.saturating_sub(flank)..edit.start];
    let after = &template[edit.end..(edit.end + flank).min(template.len())];
    let forward = format!("{before}{}{after}", edit.new).to_ascii_uppercase();
    let reverse = revcomp(&forward);
    (forward, reverse)
}

pub(crate) fn mutated_document(
    data: &DocumentData,
    edit: &Edit,
    original: &str,
) -> (crate::ui::seqview::Document, String) {
    let label = change_label(original, edit);
    let name = trf!("{} ({})", "{} ({})", data.sequence.name, label);
    let sequence = mutated_sequence(&data.sequence, edit, &label, name.clone());
    (crate::ui::seqview::Document::new(sequence), name)
}

pub(crate) fn primers_for(
    data: &DocumentData,
    next_name: impl Fn(&[Primer], &str) -> String,
    edit: &Edit,
    flank: usize,
) -> [Primer; 2] {
    let (forward, reverse) = primer_pair(&data.sequence.residues, edit, flank);
    let named = |sequence: String, suffix: &str, taken: &[Primer]| Primer {
        name: next_name(taken, suffix),
        sequence,
        tail_len: 0,
        color: None,
    };
    let first = named(forward, "mutF", &data.primers);
    let mut taken = data.primers.clone();
    taken.push(first.clone());
    let second = named(reverse, "mutR", &taken);
    [first, second]
}

pub(crate) fn show(
    ctx: &egui::Context,
    state: &mut MutagenesisState,
    data: &DocumentData,
    code_idx: usize,
) -> Option<Outcome> {
    let available = ctx.content_rect().size();
    let width = (available.x - 40.0).clamp(360.0, 540.0);
    let content_height = (available.y - 130.0).clamp(100.0, 460.0);
    let enter = window_frame::enter_is_free(ctx);
    let mut outcome = None;

    let response = WindowFrame::show_modal(
        ctx,
        egui::Id::NULL.with("mutagenesis"),
        tr!("Site-directed mutagenesis", "Mutagénesis dirigida"),
        width,
        |ui| {
            let edit = state.edit(code_idx);
            egui::ScrollArea::vertical()
                .max_height(content_height)
                .auto_shrink([false, true])
                .scroll_bar_visibility(egui::scroll_area::ScrollBarVisibility::AlwaysVisible)
                .show(ui, |ui| body(ui, state, &data.reaction, &edit, data));

            ui.add_space(spacing::SP_MD);
            ui.separator();
            ui.add_space(spacing::SP_SM);

            let reason = edit.as_ref().err().copied();
            let (create, secondary) = crate::ui::layout::action_bar(
                ui,
                tr!("Create mutated document", "Crear documento mutado"),
                reason,
                &[
                    tr!("Add primers only", "Añadir solo los primers"),
                    tr!("Cancel", "Cancelar"),
                ],
            );
            if let Ok(edit) = edit {
                if create || enter {
                    outcome = Some(Outcome::Create(edit));
                } else if secondary[0] {
                    outcome = Some(Outcome::PrimersOnly(edit));
                }
            }
            if secondary[1] {
                outcome = Some(Outcome::Cancel);
            }
        },
    );

    if outcome.is_none() && response.close_requested {
        outcome = Some(Outcome::Cancel);
    }
    outcome
}

fn body(
    ui: &mut egui::Ui,
    state: &mut MutagenesisState,
    reaction: &TmParams,
    edit: &Result<Edit, &'static str>,
    data: &DocumentData,
) {
    ui.horizontal_wrapped(|ui| {
        ui.label(trf!(
            "Target {}–{} ({} bp)",
            "Objetivo {}–{} ({} pb)",
            state.range.start + 1,
            state.range.end,
            state.range.len()
        ));
        ui.label(RichText::new(&state.original).monospace());
    });
    ui.add_space(spacing::SP_SM);

    ui.horizontal_wrapped(|ui| {
        for (mode, label) in [
            (Mode::Replace, tr!("Replace bases", "Sustituir bases")),
            (Mode::Codon, tr!("Replace codon", "Sustituir codón")),
            (Mode::Delete, tr!("Delete", "Eliminar")),
            (Mode::Insert, tr!("Insert after", "Insertar después")),
        ] {
            let enabled = mode != Mode::Codon || state.range.len() == 3;
            ui.add_enabled_ui(enabled, |ui| {
                ui.selectable_value(&mut state.mode, mode, label)
            });
        }
    });
    ui.add_space(spacing::SP_SM);

    match state.mode {
        Mode::Replace | Mode::Insert => {
            ui.add(
                egui::TextEdit::singleline(&mut state.text)
                    .font(egui::TextStyle::Monospace)
                    .hint_text(tr!("A, C, G and T", "A, C, G y T"))
                    .desired_width(f32::INFINITY),
            );
        }
        Mode::Codon => {
            let label = |(letter, name): (char, &str)| format!("{letter} · {name}");
            egui::ComboBox::from_id_salt("mutagenesis_amino")
                .selected_text(label(AMINO[state.amino]))
                .show_ui(ui, |ui| {
                    for (index, entry) in AMINO.iter().enumerate() {
                        ui.selectable_value(&mut state.amino, index, label(*entry));
                    }
                });
            ui.weak(tr!(
                "First codon of the selected genetic code; no codon-usage optimisation.",
                "Primer codón del código genético elegido; sin optimización de uso de codones."
            ));
        }
        Mode::Delete => {}
    }
    ui.add_space(spacing::SP_SM);

    // DragValue y no Slider: el tema plano deja la guía del Slider invisible.
    ui.horizontal(|ui| {
        ui.add(egui::DragValue::new(&mut state.flank).range(FLANK_RANGE));
        ui.weak(tr!(
            "flanking bases per side",
            "bases flanqueantes por lado"
        ));
    });
    ui.add_space(spacing::SP_SM);

    let Ok(edit) = edit else {
        return;
    };
    let palette = palette(ui);
    let (forward, reverse) = primer_pair(&data.sequence.residues, edit, state.flank);
    let mut low_tm = false;
    for (label, primer) in [
        (tr!("Forward", "Directo"), &forward),
        (tr!("Reverse", "Inverso"), &reverse),
    ] {
        ui.horizontal_top(|ui| {
            ui.allocate_ui(egui::vec2(LABEL_W, 0.0), |ui| ui.weak(label));
            ui.vertical(|ui| {
                ui.add(egui::Label::new(RichText::new(primer).monospace()).wrap());
                let thermo = tm::thermo(primer, reaction);
                low_tm |= thermo.is_some_and(|t| t.tm < QUIKCHANGE_TM);
                ui.horizontal_wrapped(|ui| {
                    ui.weak(thermo.map_or_else(
                        || format!("{} nt", primer.len()),
                        |t| format!("{} nt · Tm {:.1} °C · GC {:.1}%", primer.len(), t.tm, t.gc),
                    ));
                    for (name, structure) in [
                        (tr!("Hairpin ΔG", "ΔG horquilla"), oligo::hairpin(primer)),
                        (
                            tr!("Self-dimer ΔG", "ΔG autodímero"),
                            oligo::self_dimer(primer),
                        ),
                    ] {
                        ui.weak(name);
                        match structure {
                            None => ui.label("—"),
                            Some(s) => {
                                let text = RichText::new(format!("{:.1}", s.dg));
                                ui.label(match oligo::severity(&s) {
                                    Severity::Bad => text.color(palette.danger),
                                    Severity::Watch => text.color(palette.warning),
                                    Severity::Ok => text,
                                })
                            }
                        };
                    }
                });
            });
        });
    }

    if low_tm {
        ui.add_space(spacing::SP_SM);
        ui.label(RichText::new(tr!(
            "QuikChange-style protocols want Tm ≥ 78 °C for the mutagenic pair; this estimate is for the perfect duplex on the mutated template.",
            "Los protocolos tipo QuikChange piden Tm ≥ 78 °C para la pareja mutagénica; esta estimación corresponde al dúplex perfecto sobre la plantilla mutada."
        ))
        .color(palette.warning));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{Strand, single_range};

    const TEMPLATE: &str = "AAAACCCCGGGGTTTT";

    fn template() -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.name = "T".to_owned();
        sequence.residues = TEMPLATE.to_owned();
        sequence.features = vec![Feature {
            name: "f".to_owned(),
            kind: "misc_feature".to_owned(),
            strand: Strand::Forward,
            ranges: single_range(2..10),
            qualifiers: Vec::new(),
        }];
        sequence
    }

    fn state(range: Range<usize>, mode: Mode, text: &str) -> MutagenesisState {
        let mut state = MutagenesisState::new(&template(), range).unwrap();
        state.mode = mode;
        state.text = text.to_owned();
        state
    }

    fn apply(state: &MutagenesisState) -> (Sequence, String) {
        let edit = state.edit(0).unwrap();
        let label = change_label(&state.original, &edit);
        (
            mutated_sequence(&template(), &edit, &label, "m".to_owned()),
            label,
        )
    }

    #[test]
    fn replaces_one_base() {
        let (out, label) = apply(&state(4..5, Mode::Replace, "t"));
        assert_eq!(out.residues, "AAAATCCCGGGGTTTT");
        assert_eq!(label, "5C>T");
    }

    #[test]
    fn deletes_four_bases() {
        let (out, _) = apply(&state(4..8, Mode::Delete, ""));
        assert_eq!(out.residues, "AAAAGGGGTTTT");
        assert_eq!(out.len(), 12);
    }

    #[test]
    fn inserts_after_the_selection() {
        let (out, label) = apply(&state(3..4, Mode::Insert, "GG"));
        assert_eq!(out.residues, "AAAAGGCCCCGGGGTTTT");
        assert_eq!(out.len(), 18);
        assert_eq!(label, "4_5insGG");
    }

    #[test]
    fn primers_surround_the_edit() {
        let edit = state(4..5, Mode::Replace, "T").edit(0).unwrap();
        let (forward, reverse) = primer_pair(TEMPLATE, &edit, 4);
        assert_eq!(forward, "AAAATCCCG");
        assert_eq!(reverse, "CGGGATTTT");
        // En el borde de la plantilla el flanco se acorta.
        assert_eq!(primer_pair(TEMPLATE, &edit, 25).0, "AAAATCCCGGGGTTTT");
    }

    #[test]
    fn features_follow_the_edit_and_get_a_note() {
        let (out, _) = apply(&state(4..5, Mode::Replace, "T"));
        assert_eq!(out.features[0].ranges, single_range(2..10));
        assert_eq!(out.features[0].qualifier("note"), Some("mutagenesis: 5C>T"));

        let (out, _) = apply(&state(4..8, Mode::Delete, ""));
        assert_eq!(out.features[0].ranges, single_range(2..6));
    }

    #[test]
    fn untouched_features_get_no_note() {
        let mut sequence = template();
        sequence.features[0].ranges = single_range(10..16);
        let edit = state(4..5, Mode::Replace, "T").edit(0).unwrap();
        let out = mutated_sequence(&sequence, &edit, "x", "m".to_owned());
        assert!(out.features[0].qualifiers.is_empty());
    }

    #[test]
    fn codon_mode_needs_three_bases_and_valid_input() {
        assert!(state(4..5, Mode::Codon, "").edit(0).is_err());
        let codon = state(4..7, Mode::Codon, "");
        assert_eq!(codon.edit(0).unwrap().new.len(), 3);
        assert!(state(4..5, Mode::Replace, "N").edit(0).is_err());
        assert!(state(4..5, Mode::Replace, "").edit(0).is_err());
        assert!(state(4..5, Mode::Replace, "C").edit(0).is_err());
        assert!(MutagenesisState::new(&template(), 0..31).is_none());
    }
}
