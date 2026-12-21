//! Diálogo modal que alinea un cDNA (otro documento abierto) contra el documento activo,
//! que hace de genómico, y anota los exones.

use eframe::egui::{self, RichText};

use crate::analysis::splice::{Exon, SpliceError, SplicedAlignment, align_cdna};
use crate::model::{Feature, Strand};
use crate::ui::layout::action_bar;
use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame::{DialogResponse, WindowFrame};

/// shortcut: el alineamiento corre en el hilo de la interfaz, así que se rechaza un genómico mayor; usar un job si hace falta más.
pub const MAX_UI_GENOMIC: usize = 200_000;

#[derive(Default)]
pub struct SpliceDialogState {
    pub open: bool,
    genomic: String,
    /// (nombre, residuos) de los demás documentos nucleotídicos.
    candidates: Vec<(String, String)>,
    pub chosen: Option<usize>,
    /// Guarda el error sin traducir para que siga el idioma.
    outcome: Option<Result<SplicedAlignment, SpliceError>>,
}

impl SpliceDialogState {
    pub fn open_for(&mut self, genomic: &str, candidates: Vec<(String, String)>) {
        *self = Self {
            open: true,
            genomic: genomic.to_owned(),
            chosen: (!candidates.is_empty()).then_some(0),
            candidates,
            outcome: None,
        };
    }

    fn too_big(&self) -> bool {
        self.genomic.len() > MAX_UI_GENOMIC
    }

    fn align(&mut self) {
        self.outcome = self
            .chosen
            .and_then(|i| self.candidates.get(i))
            .map(|(_, cdna)| align_cdna(cdna, &self.genomic));
    }

    /// Una feature `exon` por exón, numerados en el orden del transcrito.
    pub fn features(&self) -> Vec<Feature> {
        let Some(Ok(a)) = &self.outcome else {
            return Vec::new();
        };
        exon_features(a)
    }
}

/// Número de exón en el orden del transcrito; `i` indexa `a.exons` (orden genómico).
fn exon_number(a: &SplicedAlignment, i: usize) -> usize {
    if a.strand == Strand::Reverse {
        a.exons.len() - i
    } else {
        i + 1
    }
}

/// shortcut: genómico circular y exones que cruzan el origen no se contemplan (cada exón es un único rango lineal), partir en dos rangos si hace falta.
pub fn exon_features(a: &SplicedAlignment) -> Vec<Feature> {
    a.exons
        .iter()
        .enumerate()
        .map(|(i, e): (usize, &Exon)| Feature {
            name: format!("exon {}", exon_number(a, i)),
            kind: "exon".to_owned(),
            strand: a.strand,
            ranges: vec![e.genomic_start..e.genomic_start + e.len],
            qualifiers: vec![(
                "note".to_owned(),
                format!(
                    "cDNA alignment, {} strand",
                    if a.strand == Strand::Reverse {
                        "reverse"
                    } else {
                        "forward"
                    }
                ),
            )],
        })
        .collect()
}

/// Devuelve las features a anotar cuando el usuario pulsa «Anotar exones».
pub fn show(ctx: &egui::Context, state: &mut SpliceDialogState) -> Option<Vec<Feature>> {
    if !state.open {
        return None;
    }
    let width = (ctx.content_rect().width() - 40.0).clamp(380.0, 560.0);
    let mut accepted = None;
    let response: DialogResponse<()> = WindowFrame::show_modal(
        ctx,
        egui::Id::NULL.with("splice_dialog"),
        tr!("Align cDNA to genomic", "Alinear cDNA a genómico"),
        width,
        |ui| {
            if state.too_big() {
                ui.label(
                    RichText::new(trf!(
                        "The active document is longer than {} bp: select a shorter region of the gene first.",
                        "El documento activo supera {} pb: usa antes una región más corta del gen.",
                        MAX_UI_GENOMIC
                    ))
                    .color(palette(ui).danger),
                );
            } else if state.candidates.is_empty() {
                ui.weak(tr!(
                    "Open the cDNA as another nucleotide document.",
                    "Abre el cDNA como otro documento nucleotídico."
                ));
            } else {
                ui.label(tr!(
                    "cDNA (the active document is the genomic sequence)",
                    "cDNA (el documento activo es la secuencia genómica)"
                ));
                ui.add_space(spacing::SP_XS);
                let mut changed = false;
                egui::ScrollArea::vertical()
                    .id_salt("splice_candidates")
                    .max_height(120.0)
                    .auto_shrink([false, true])
                    .show(ui, |ui| {
                        for (i, (name, _)) in state.candidates.iter().enumerate() {
                            changed |= ui.radio_value(&mut state.chosen, Some(i), name).changed();
                        }
                    });
                if changed {
                    state.outcome = None;
                }
            }
            match &state.outcome {
                Some(Err(error)) => {
                    ui.add_space(spacing::SP_SM);
                    ui.label(RichText::new(error.to_string()).color(palette(ui).danger));
                }
                Some(Ok(a)) => {
                    ui.add_space(spacing::SP_SM);
                    result_summary(ui, a);
                }
                None => {}
            }
            ui.add_space(spacing::SP_MD);
            ui.separator();
            ui.add_space(spacing::SP_SM);

            let reason = if state.too_big() {
                Some(tr!(
                    "The active document is too long to align.",
                    "El documento activo es demasiado largo para alinear."
                ))
            } else if state.chosen.is_none() {
                Some(tr!(
                    "Choose a cDNA document.",
                    "Elige un documento de cDNA."
                ))
            } else {
                None
            };
            let annotate = matches!(&state.outcome, Some(Ok(_)));
            let labels: &[&str] = if annotate {
                &[
                    tr!("Annotate exons", "Anotar exones"),
                    tr!("Close", "Cerrar"),
                ]
            } else {
                &[tr!("Close", "Cerrar")]
            };
            let (aligned, secondary) = action_bar(ui, tr!("Align", "Alinear"), reason, labels);
            if aligned {
                state.align();
            }
            if annotate && secondary[0] {
                accepted = Some(state.features());
            } else if secondary[labels.len() - 1] {
                state.open = false;
            }
        },
    );
    if response.close_requested || accepted.is_some() {
        state.open = false;
    }
    accepted
}

fn result_summary(ui: &mut egui::Ui, a: &SplicedAlignment) {
    ui.label(trn!(
        a.exons.len(),
        "{} exon, {} strand",
        "{} exons, {} strand",
        "{} exón, hebra {}",
        "{} exones, hebra {}",
        a.exons.len(),
        if a.strand == Strand::Reverse {
            tr!("reverse", "inversa")
        } else {
            tr!("forward", "directa")
        }
    ));
    ui.label(trf!(
        "Identity {:.1} %, canonical junctions {}/{}, cDNA covered {} bp",
        "Identidad {:.1} %, uniones canónicas {}/{}, cDNA cubierto {} pb",
        a.identity * 100.0,
        a.canonical_junctions,
        a.junctions,
        a.covered
    ));
    egui::ScrollArea::vertical()
        .id_salt("splice_exons")
        .max_height(180.0)
        .show(ui, |ui| {
            egui::Grid::new("splice_exon_table")
                .striped(true)
                .show(ui, |ui| {
                    for h in [
                        tr!("Exon", "Exón"),
                        tr!("Genomic", "Genómico"),
                        tr!("Length", "Longitud"),
                    ] {
                        ui.strong(h);
                    }
                    ui.end_row();
                    for (i, e) in a.exons.iter().enumerate() {
                        ui.label(exon_number(a, i).to_string());
                        ui.monospace(format!(
                            "{}–{}",
                            e.genomic_start + 1,
                            e.genomic_start + e.len
                        ));
                        ui.label(e.len.to_string());
                        ui.end_row();
                    }
                });
        });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{SeqKind, Sequence};
    use crate::ui::seqview::Document;
    use egui_kittest::kittest::Queryable;

    fn rand(seed: u64, n: usize) -> String {
        let mut x = seed;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                ['A', 'C', 'G', 'T'][(x >> 32) as usize % 4]
            })
            .collect()
    }

    /// (genómico, cDNA) con dos exones de 150 pb y un intrón GT..AG de 100 pb.
    fn pair() -> (String, String) {
        let (e1, e2) = (rand(1, 150), rand(2, 150));
        let genomic = format!("{}{e1}GT{}AG{e2}{}", rand(3, 60), rand(4, 96), rand(5, 60));
        (genomic, format!("{e1}{e2}"))
    }

    fn state() -> SpliceDialogState {
        let (genomic, cdna) = pair();
        let mut state = SpliceDialogState::default();
        state.open_for(&genomic, vec![("cDNA".to_owned(), cdna)]);
        state
    }

    fn harness(state: SpliceDialogState) -> egui_kittest::Harness<'static, SpliceDialogState> {
        egui_kittest::Harness::builder()
            .with_size(egui::vec2(700.0, 600.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, state: &mut SpliceDialogState| {
                    let _ = show(ui.ctx(), state);
                },
                state,
            )
    }

    #[test]
    fn splice_dialog_switches_to_spanish() {
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        let mut state = state();
        state.align();
        let mut harness = harness(state);
        harness.run();
        harness.get_by_label_contains("2 exones, hebra directa");
        harness.get_by_label("Anotar exones");
        crate::i18n::set_lang(crate::i18n::Lang::En);
    }

    #[test]
    fn annotating_exons_can_be_undone() {
        let (genomic, _) = pair();
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = genomic;
        let mut document = Document::new(seq);
        let mut state = state();
        state.align();
        let features = state.features();
        assert_eq!(features.len(), 2);
        assert_eq!(features[1].name, "exon 2");
        let before = document.data.sequence.features.clone();
        assert_eq!(document.add_annotations(features), 2);
        assert_eq!(document.data.sequence.features.len(), before.len() + 2);
        document.undo();
        assert_eq!(document.data.sequence.features, before);
    }

    #[test]
    fn before_aligning_only_close_is_offered() {
        let mut harness = harness(state());
        harness.run();
        assert!(harness.query_by_label("Annotate exons").is_none());
        // la ventana también tiene su propio «Close»; basta con que no falte
        assert!(harness.query_all_by_label("Close").count() >= 1);
    }

    #[test]
    fn an_oversized_genomic_is_flagged_too_big() {
        let mut state = SpliceDialogState::default();
        state.open_for(
            &"A".repeat(MAX_UI_GENOMIC + 1),
            vec![("c".into(), "A".into())],
        );
        assert!(state.too_big());
        assert!(!self::state().too_big());
    }

    #[test]
    fn reverse_exons_are_numbered_in_transcript_order() {
        let exon = |g| Exon {
            cdna_start: 0,
            genomic_start: g,
            len: 20,
        };
        let a = SplicedAlignment {
            exons: vec![exon(10), exon(100), exon(200)],
            strand: Strand::Reverse,
            identity: 1.0,
            covered: 60,
            canonical_junctions: 2,
            junctions: 2,
        };
        let names: Vec<_> = exon_features(&a).into_iter().map(|f| f.name).collect();
        assert_eq!(names, ["exon 3", "exon 2", "exon 1"]);
    }
}
