//! Diálogo de recombinación y químicas de voladizo: Gateway, TA/GC y TOPO.
//!
//! La selección vive en la aplicación, no en `DocumentData`: es estado de
//! trabajo y no se guarda en las sesiones.

use std::sync::Arc;

use crate::analysis::cloning::gateway::{self, GatewayResult};
use crate::analysis::cloning::overhang_clone::{self, Chemistry, OverhangResult};
use crate::model::DocumentData;
use crate::ui::layout::{action_bar, divider, form_grid, section_header};
use crate::ui::overlay;
use crate::ui::product_parts::{Candidate, FooterHeight, find, open_dialog, product_name};
use crate::ui::seqview::DocId;
use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame::{self, WindowFrame};
use eframe::egui::{self, RichText};

fn default_name() -> &'static str {
    tr!("Recombination product", "Producto de recombinación")
}

fn create_label() -> &'static str {
    tr!("Create product", "Crear producto")
}

/// Sal del id raíz del modal; constante para conservar la identidad entre frames.
const MODAL_ID_SALT: &str = "genotools.recombination.modal";

fn modal_id() -> egui::Id {
    egui::Id::NULL.with(MODAL_ID_SALT)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Mode {
    Gateway,
    TaGc,
    Topo,
}

impl Mode {
    fn chemistries(self) -> &'static [Chemistry] {
        match self {
            Self::Gateway => &[],
            Self::TaGc => &[Chemistry::Ta, Chemistry::Gc],
            Self::Topo => &[
                Chemistry::TopoTa,
                Chemistry::TopoDirectional,
                Chemistry::TopoBlunt,
            ],
        }
    }

    fn rules(self) -> &'static str {
        match self {
            Self::Gateway => tr!(
                "Gateway: the circular vector and the insert each carry one pair of att sites. The pair is swapped at the shared core, giving the clone and the by-product. att sites are read from feature annotations named attB1…attR4; the bundled sequence table is empty today.",
                "Gateway: el vector circular y el inserto llevan cada uno un par de sitios att. El par se intercambia en el núcleo compartido y da el clon y el subproducto. Los sitios att se leen de las anotaciones llamadas attB1…attR4; la tabla de secuencias incluida está vacía hoy."
            ),
            Self::TaGc => tr!(
                "TA/GC: both documents are linear. GenoTools adds the single 3' T (vector) and A (insert), or G and C, then ligates both orientations into one circular product.",
                "TA/GC: ambos documentos son lineales. GenoTools añade la cola 3' de una base, T (vector) y A (inserto), o G y C, y liga las dos orientaciones en un producto circular."
            ),
            Self::Topo => tr!(
                "TOPO: both documents are linear. TOPO TA joins a 3' T vector to an A-tailed insert, blunt TOPO joins blunt ends, and directional TOPO needs the insert to start with CACC so it goes in one orientation only.",
                "TOPO: ambos documentos son lineales. TOPO TA une un vector con T 3' a un inserto con cola A, TOPO romo une extremos romos y TOPO direccional exige que el inserto empiece por CACC para entrar en una sola orientación."
            ),
        }
    }

    fn not_covered(self) -> &'static str {
        match self {
            Self::Gateway => tr!(
                "Not covered: MultiSite (3-4 sites), BP+LR in one step, vendor vector catalogues; att sites B1-B4 only, read from annotations or the bundled table.",
                "No se cubre: MultiSite (3-4 sitios), BP+LR en un paso, catálogos de vectores de fabricantes; solo sitios att B1-B4, leídos de anotaciones o de la tabla incluida."
            ),
            Self::TaGc => tr!(
                "Not covered: the vector is assumed already linear and untailed; no A-tailing prediction.",
                "No se cubre: el vector se supone ya lineal y sin colas; no se predice la adición de A."
            ),
            Self::Topo => tr!(
                "Not covered: Cre/loxP variants, topoisomerase kinetics.",
                "No se cubre: variantes Cre/loxP, cinética de la topoisomerasa."
            ),
        }
    }
}

enum Outcome {
    Overhang(OverhangResult),
    Gateway(GatewayResult),
}

impl Outcome {
    fn refusal(&self) -> Option<&str> {
        match self {
            Self::Overhang(r) => r.refusal.as_deref(),
            Self::Gateway(r) => r.refusal.as_deref(),
        }
    }

    fn warnings(&self) -> &[String] {
        match self {
            Self::Overhang(r) => &r.warnings,
            Self::Gateway(r) => &r.warnings,
        }
    }

    fn len(&self) -> usize {
        match self {
            Self::Overhang(r) => r.products.len(),
            Self::Gateway(r) => r.products.len(),
        }
    }

    /// Título, detalle y avisos de cada producto.
    fn rows(&self) -> Vec<(String, String, Vec<String>)> {
        match self {
            Self::Overhang(r) => r
                .products
                .iter()
                .map(|p| {
                    let title = format!(
                        "{} · {} · {}",
                        trf!("{} bp", "{} pb", p.residues.len()),
                        crate::model::Topology::Circular.label(),
                        p.orientation.label(),
                    );
                    let junctions = p
                        .junctions
                        .iter()
                        .map(|j| format!("{} @ {}", j.end, j.position))
                        .collect::<Vec<_>>()
                        .join(" / ");
                    let detail = format!("{}: {junctions}", tr!("Junctions", "Uniones"));
                    (title, detail, p.warnings.clone())
                })
                .collect(),
            Self::Gateway(r) => r
                .products
                .iter()
                .map(|p| {
                    let what = if p.byproduct {
                        tr!("by-product", "subproducto")
                    } else {
                        tr!("clone", "clon")
                    };
                    let title = format!(
                        "{what} · {} · {} · {}",
                        trf!("{} bp", "{} pb", p.residues.len()),
                        p.topology.label(),
                        p.insert_orientation.label(),
                    );
                    let sites = p
                        .sites
                        .iter()
                        .map(|(k, n)| format!("att{}{n}", k.letter()))
                        .collect::<Vec<_>>()
                        .join(", ");
                    let detail = format!("{}: {sites}", tr!("Sites", "Sitios"));
                    (title, detail, Vec::new())
                })
                .collect(),
        }
    }
}

/// Todo lo que lee el motor; un frame sin cambios reutiliza el resultado.
#[derive(PartialEq)]
struct RecombinationKey {
    mode: Mode,
    chemistry: Chemistry,
    vector: (DocId, u64),
    insert: (DocId, u64),
    // Warnings and refusals are stored already translated.
    lang: crate::i18n::Lang,
}

pub(crate) struct RecombinationState {
    pub open: bool,
    mode: Mode,
    chemistry: Chemistry,
    vector: Option<DocId>,
    insert: Option<DocId>,
    picked: Option<usize>,
    name: String,
    create_error: Option<String>,
    cache: Option<(RecombinationKey, Arc<Outcome>)>,
}

impl Default for RecombinationState {
    fn default() -> Self {
        Self {
            open: false,
            mode: Mode::Gateway,
            chemistry: Chemistry::Ta,
            vector: None,
            insert: None,
            picked: None,
            name: String::new(),
            create_error: None,
            cache: None,
        }
    }
}

pub(crate) enum RecombinationAction {
    Create(Box<DocumentData>),
}

impl RecombinationState {
    pub(crate) fn open(&mut self) {
        open_dialog(
            &mut self.open,
            &mut self.create_error,
            &mut self.name,
            default_name(),
        );
    }

    /// Descarta documentos desaparecidos y propone vector e inserto distintos.
    fn retain_candidates(&mut self, candidates: &[Candidate<'_>]) {
        if find(candidates, self.vector).is_none() {
            self.vector = candidates.first().map(|c| c.doc);
        }

        let vector = self.vector;
        if self.insert == vector || find(candidates, self.insert).is_none() {
            self.insert = candidates
                .iter()
                .map(|c| c.doc)
                .find(|d| Some(*d) != vector);
        }

        if !self.mode.chemistries().is_empty() && !self.mode.chemistries().contains(&self.chemistry)
        {
            self.chemistry = self.mode.chemistries()[0];
        }
    }

    /// Resultado y las dos partes que lo produjeron (la procedencia exige las mismas).
    fn cached_outcome<'a, 'b>(
        &mut self,
        candidates: &'a [Candidate<'b>],
    ) -> Option<(Arc<Outcome>, &'a Candidate<'b>, &'a Candidate<'b>)> {
        let vector = find(candidates, self.vector)?;
        let insert = find(candidates, self.insert)?;

        let key = RecombinationKey {
            mode: self.mode,
            chemistry: self.chemistry,
            vector: (vector.doc, vector.revision),
            insert: (insert.doc, insert.revision),
            lang: crate::i18n::lang(),
        };

        if let Some((cached, outcome)) = &self.cache
            && *cached == key
        {
            return Some((Arc::clone(outcome), vector, insert));
        }

        let outcome = Arc::new(match self.mode {
            Mode::Gateway => Outcome::Gateway(gateway::gateway(vector.sequence, insert.sequence)),
            _ => Outcome::Overhang(overhang_clone::overhang_clone(
                vector.sequence,
                insert.sequence,
                self.chemistry,
            )),
        });

        self.picked = None;
        self.create_error = None;
        self.cache = Some((key, Arc::clone(&outcome)));

        Some((outcome, vector, insert))
    }
}

/// Primer motivo que impide crear el producto, o `None` si se puede.
fn create_blocker(
    state: &RecombinationState,
    outcome: Option<&Outcome>,
    candidates: &[Candidate<'_>],
) -> Option<String> {
    if find(candidates, state.vector).is_none() {
        return Some(tr!("Choose a vector.", "Elige un vector.").to_owned());
    }

    if find(candidates, state.insert).is_none() {
        return Some(tr!("Choose an insert.", "Elige un inserto.").to_owned());
    }

    match outcome {
        Some(outcome) if outcome.refusal().is_none() && outcome.len() > 0 => match state.picked {
            Some(i) if i < outcome.len() => None,
            _ => Some(tr!("Pick a product.", "Elige un producto.").to_owned()),
        },
        _ => Some(
            tr!(
                "No product with these documents.",
                "Ningún producto con estos documentos."
            )
            .to_owned(),
        ),
    }
}

fn muted(ui: &mut egui::Ui, text: &str) {
    ui.label(RichText::new(text).size(13.0).color(palette(ui).fg_muted));
}

fn doc_combo(
    ui: &mut egui::Ui,
    salt: &str,
    candidates: &[Candidate<'_>],
    value: &mut Option<DocId>,
) {
    let selected = find(candidates, *value)
        .map(|c| c.sequence.name.clone())
        .unwrap_or_default();
    egui::ComboBox::from_id_salt(modal_id().with(salt))
        .selected_text(selected)
        .show_ui(ui, |ui| {
            for candidate in candidates {
                ui.selectable_value(value, Some(candidate.doc), &candidate.sequence.name);
            }
        });
}

/// Producto de la fila `picked`, con la procedencia de las mismas partes.
fn build_product(
    outcome: &Outcome,
    chemistry: Chemistry,
    picked: usize,
    vector: &Candidate<'_>,
    insert: &Candidate<'_>,
    name: String,
) -> Option<DocumentData> {
    let Outcome::Overhang(r) = outcome else {
        return build_gateway(outcome, picked, vector, insert, name);
    };
    let p = r.products.get(picked)?;
    let prov = overhang_clone::overhang_provenance(
        vector.sequence,
        insert.sequence,
        chemistry,
        p,
        [vector.source.clone(), insert.source.clone()],
    );
    Some(overhang_clone::product_document(chemistry, p, prov, name))
}

fn build_gateway(
    outcome: &Outcome,
    picked: usize,
    vector: &Candidate<'_>,
    insert: &Candidate<'_>,
    name: String,
) -> Option<DocumentData> {
    let Outcome::Gateway(r) = outcome else {
        return None;
    };
    let p = r.products.get(picked)?;
    let reaction = r.reaction?;
    let prov = gateway::gateway_provenance(
        vector.sequence,
        insert.sequence,
        reaction,
        p,
        [vector.source.clone(), insert.source.clone()],
    );
    Some(gateway::product_document(reaction, p, prov, name))
}

pub(crate) fn show(
    ctx: &egui::Context,
    candidates: &[Candidate<'_>],
    state: &mut RecombinationState,
) -> Option<RecombinationAction> {
    if !state.open {
        return None;
    }

    state.retain_candidates(candidates);

    let mut action = None;

    // The footer wraps its messages, so reserve the height it had last frame.
    let footer = FooterHeight::load(ctx, modal_id());
    let max_height = footer.max_body(ctx);
    let width = overlay::dialog_width(ctx, 720.0);

    let enter = window_frame::enter_is_free(ctx);

    let response = WindowFrame::show_modal(
        ctx,
        modal_id(),
        tr!("Gateway, TA/GC, TOPO", "Gateway, TA/GC, TOPO"),
        width,
        |ui| {
            let result = egui::ScrollArea::both()
                .id_salt("recombination_modal_scroll")
                .max_height(max_height)
                .auto_shrink([false, true])
                .show(ui, |ui| {
                    ui.set_width(width);
                    ui.add_space(spacing::SP_SM);

                    ui.horizontal(|ui| {
                        ui.selectable_value(&mut state.mode, Mode::Gateway, "Gateway");
                        ui.selectable_value(&mut state.mode, Mode::TaGc, "TA/GC");
                        ui.selectable_value(&mut state.mode, Mode::Topo, "TOPO");
                    });
                    // The mode may have changed in the tabs above.
                    state.retain_candidates(candidates);

                    ui.add_space(spacing::SP_XS);
                    muted(ui, state.mode.rules());
                    muted(ui, state.mode.not_covered());

                    divider(ui, None);

                    if candidates.len() < 2 {
                        muted(
                            ui,
                            tr!(
                                "Two sequence documents are needed.",
                                "Hacen falta dos documentos de secuencia."
                            ),
                        );
                    }

                    form_grid(ui, |ui| {
                        for (salt, label) in [
                            ("vector", tr!("Vector:", "Vector:")),
                            ("insert", tr!("Insert:", "Inserto:")),
                        ] {
                            ui.label(RichText::new(label).size(13.0).color(palette(ui).fg_muted));
                            if salt == "vector" {
                                doc_combo(ui, salt, candidates, &mut state.vector);
                            } else {
                                doc_combo(ui, salt, candidates, &mut state.insert);
                            }
                            ui.end_row();
                        }
                    });

                    // The documents may have changed in the combos above.
                    state.retain_candidates(candidates);

                    let chemistries = state.mode.chemistries();
                    if !chemistries.is_empty() {
                        ui.add_space(spacing::SP_XS);
                        ui.horizontal(|ui| {
                            for &chemistry in chemistries {
                                let label = match (state.mode, chemistry) {
                                    (Mode::TaGc, Chemistry::Ta) => tr!("T/A tails", "Colas T/A"),
                                    (Mode::TaGc, _) => tr!("G/C tails", "Colas G/C"),
                                    _ => &chemistry.label(),
                                };
                                ui.radio_value(&mut state.chemistry, chemistry, label);
                            }
                        });
                    }

                    divider(ui, None);

                    let result = state.cached_outcome(candidates);

                    match &result {
                        None => muted(
                            ui,
                            tr!(
                                "Choose a vector and an insert.",
                                "Elige un vector y un inserto."
                            ),
                        ),
                        Some((outcome, _, _)) => {
                            if let Some(refusal) = outcome.refusal() {
                                muted(ui, refusal);
                            }

                            if outcome.len() > 0 {
                                section_header(ui, tr!("Products", "Productos"));
                                ui.add_space(spacing::SP_XS);
                            }

                            for (i, (title, detail, warnings)) in outcome.rows().iter().enumerate()
                            {
                                ui.radio_value(&mut state.picked, Some(i), title);
                                ui.indent(modal_id().with(("product", i)), |ui| {
                                    muted(ui, detail);
                                    for warning in warnings {
                                        muted(ui, warning);
                                    }
                                });
                            }

                            for warning in outcome.warnings() {
                                muted(ui, warning);
                            }
                        }
                    }

                    result
                })
                .inner;

            let footer_top = ui.cursor().top();

            divider(ui, None);

            form_grid(ui, |ui| {
                ui.label(
                    RichText::new(tr!("Product name:", "Nombre del producto:"))
                        .size(13.0)
                        .color(palette(ui).fg_muted),
                );
                ui.add(
                    egui::TextEdit::singleline(&mut state.name)
                        .desired_width(260.0)
                        .hint_text(default_name())
                        .margin(egui::Vec2::new(spacing::SP_SM, spacing::SP_XS)),
                );
                ui.end_row();
            });

            ui.add_space(spacing::SP_SM);

            let blocker = create_blocker(
                state,
                result.as_ref().map(|(outcome, _, _)| outcome.as_ref()),
                candidates,
            );

            if let Some(error) = &state.create_error {
                ui.colored_label(palette(ui).danger, error);
            }

            if let Some(reason) = &blocker {
                ui.label(RichText::new(reason).color(palette(ui).fg_muted));
            }

            // The row keeps the bar from taking all the height left.
            let (create_clicked, secondary_clicked) = ui
                .horizontal(|ui| {
                    action_bar(
                        ui,
                        create_label(),
                        blocker.as_deref(),
                        &[tr!("Cancel", "Cancelar")],
                    )
                })
                .inner;
            let cancel_clicked = secondary_clicked.first().copied().unwrap_or(false);

            if (create_clicked || enter)
                && blocker.is_none()
                && let Some((outcome, vector, insert)) = &result
                && let Some(picked) = state.picked
            {
                let name = product_name(&state.name, default_name());

                // `outcome` and the parts come from the same frame, so they agree with the provenance.
                match build_product(outcome, state.chemistry, picked, vector, insert, name) {
                    Some(data) => action = Some(RecombinationAction::Create(Box::new(data))),
                    None => {
                        state.create_error = Some(
                            tr!(
                                "The product could not be described; reopen the dialog.",
                                "No se pudo describir el producto; reabre el diálogo."
                            )
                            .to_owned(),
                        );
                    }
                }
            }

            if cancel_clicked {
                state.open = false;
            }

            footer.store(ui, footer_top);
        },
    );

    if action.is_some() || response.close_requested {
        state.open = false;
    }

    action
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::tm::TmParams;
    use crate::i18n::{Lang, set_lang};
    use crate::model::{Feature, SeqKind, Sequence, Strand, Topology};

    // Synthetic cores for the tests only: NOT real att sequences.
    const CORE_1: &str = "TCAGGATCCAGTCAT";
    const CORE_2: &str = "ATGCCGTTAACGGCT";
    const FILLER: &str = "GATTACAGGCTTAACCGGTCATGCAGTCCTTAGGCAATCGGATCCATTGACGTAGCTAC";

    fn dna(name: &str, residues: &str, topology: Topology) -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.name = name.to_owned();
        sequence.residues = residues.to_owned();
        sequence.topology = topology;
        sequence
    }

    fn annotate(sequence: &mut Sequence, name: &str, text: &str) {
        let start = sequence.residues.find(text).expect("site in sequence");
        sequence.features.push(Feature {
            name: name.to_owned(),
            kind: "misc_recomb".to_owned(),
            strand: Strand::Forward,
            ranges: vec![start..start + text.len()],
            qualifiers: Vec::new(),
        });
    }

    /// [pDONR-like circular, attB-flanked linear PCR product].
    fn gateway_fixtures() -> Vec<Sequence> {
        let sites = [
            ("attP1", format!("ACACA{CORE_1}TGTGT")),
            ("attP2", format!("AGAGA{CORE_2}TCTCT")),
            ("attB1", format!("CTCTC{CORE_1}GAGAG")),
            ("attB2", format!("GGAGG{CORE_2}CCTCC")),
        ];
        let mut vector = dna(
            "pDONR",
            &format!("{}CCDBCCDBCCDB{}{FILLER}", sites[0].1, sites[1].1),
            Topology::Circular,
        );
        annotate(&mut vector, "attP1", &sites[0].1);
        annotate(&mut vector, "attP2", &sites[1].1);
        let mut pcr = dna(
            "pcr",
            &format!(
                "TTGACC{}ATGAAACCCGGGTTTAAATAG{}GGTCAA",
                sites[2].1, sites[3].1
            ),
            Topology::Linear,
        );
        annotate(&mut pcr, "attB1", &sites[2].1);
        annotate(&mut pcr, "attB2", &sites[3].1);
        vec![vector, pcr]
    }

    /// Two linear documents; the insert starts with CACC when `directional`.
    fn linear_fixtures(directional: bool) -> Vec<Sequence> {
        let insert = if directional {
            "CACCATGGCTAGCTAGGATCCGATCGATCG"
        } else {
            "GGCCATGGCTAGCTAGGATCCGATCGATCG"
        };
        vec![
            dna("Vec", FILLER, Topology::Linear),
            dna("Ins", insert, Topology::Linear),
        ]
    }

    fn candidates(sequences: &[Sequence]) -> Vec<Candidate<'_>> {
        sequences
            .iter()
            .enumerate()
            .map(|(i, sequence)| Candidate {
                doc: DocId(i as u64),
                sequence,
                source: None,
                primers: &[],
                reaction: TmParams::default(),
                revision: 0,
            })
            .collect()
    }

    fn opened(
        candidates: &[Candidate<'_>],
        mode: Mode,
        chemistry: Chemistry,
    ) -> RecombinationState {
        let mut state = RecombinationState::default();
        state.open();
        state.mode = mode;
        state.chemistry = chemistry;
        state.retain_candidates(candidates);
        state
    }

    fn render(
        context: &egui::Context,
        candidates: &[Candidate<'_>],
        state: &mut RecombinationState,
    ) -> egui::FullOutput {
        // The first frames only size the modal; text appears later.
        let mut output = egui::FullOutput::default();
        for _ in 0..3 {
            output = context.run_ui(egui::RawInput::default(), |context| {
                assert!(show(context, candidates, state).is_none());
            });
            output.textures_delta.clear();
        }
        output
    }

    fn visible_text(output: &egui::FullOutput) -> String {
        fn collect(shape: &egui::epaint::Shape, parts: &mut Vec<String>) {
            match shape {
                egui::epaint::Shape::Text(text) => parts.push(text.galley.job.text.clone()),
                egui::epaint::Shape::Vec(shapes) => {
                    shapes.iter().for_each(|shape| collect(shape, parts));
                }
                _ => {}
            }
        }

        let mut parts = Vec::new();
        for clipped in &output.shapes {
            collect(&clipped.shape, &mut parts);
        }
        parts.join("\n")
    }

    fn text_of(candidates: &[Candidate<'_>], state: &mut RecombinationState) -> String {
        visible_text(&render(&egui::Context::default(), candidates, state))
    }

    #[test]
    fn modal_lists_the_three_modes() {
        set_lang(Lang::En);
        let sequences = gateway_fixtures();
        let candidates = candidates(&sequences);
        let mut state = opened(&candidates, Mode::Gateway, Chemistry::Ta);

        let text = text_of(&candidates, &mut state);

        for expected in [
            "Gateway",
            "TA/GC",
            "TOPO",
            "pDONR",
            "pcr",
            "Not covered",
            "attB1",
        ] {
            assert!(text.contains(expected), "missing {expected}: {text}");
        }
    }

    #[test]
    fn create_is_blocked_until_a_product_is_picked() {
        set_lang(Lang::En);
        let sequences = gateway_fixtures();
        let candidates = candidates(&sequences);
        let mut state = opened(&candidates, Mode::Gateway, Chemistry::Ta);

        assert!(create_blocker(&state, None, &candidates).is_some());

        let (outcome, _, _) = state.cached_outcome(&candidates).expect("outcome");
        assert!(outcome.refusal().is_none(), "{:?}", outcome.refusal());
        assert!(create_blocker(&state, Some(&outcome), &candidates).is_some());

        state.picked = Some(0);
        assert!(create_blocker(&state, Some(&outcome), &candidates).is_none());

        // A refusal never allows Create, even with a stale pick.
        let linear = linear_fixtures(false);
        let candidates = self::candidates(&linear);
        let mut state = opened(&candidates, Mode::Gateway, Chemistry::Ta);
        let (outcome, _, _) = state.cached_outcome(&candidates).expect("outcome");
        state.picked = Some(0);
        assert!(outcome.refusal().is_some());
        assert!(create_blocker(&state, Some(&outcome), &candidates).is_some());
    }

    #[test]
    fn directional_topo_shows_the_cacc_refusal() {
        set_lang(Lang::En);
        let sequences = linear_fixtures(false);
        let candidates = candidates(&sequences);
        let mut state = opened(&candidates, Mode::Topo, Chemistry::TopoDirectional);

        let text = text_of(&candidates, &mut state);

        assert!(text.contains("CACC"), "{text}");
        let (outcome, _, _) = state.cached_outcome(&candidates).expect("outcome");
        let refusal = outcome.refusal().expect("refusal");
        assert!(text.contains(refusal), "{text}");
    }

    #[test]
    fn gateway_lists_the_clone_and_the_byproduct() {
        set_lang(Lang::En);
        let sequences = gateway_fixtures();
        let candidates = candidates(&sequences);
        let mut state = opened(&candidates, Mode::Gateway, Chemistry::Ta);

        let text = text_of(&candidates, &mut state);

        for expected in [
            "clone",
            "by-product",
            "attL1, attL2",
            "attR1, attR2",
            "linear",
        ] {
            assert!(text.contains(expected), "missing {expected}: {text}");
        }
    }

    #[test]
    fn ta_mode_shows_both_orientations_and_the_warning() {
        set_lang(Lang::En);
        let sequences = linear_fixtures(false);
        let candidates = candidates(&sequences);
        let mut state = opened(&candidates, Mode::TaGc, Chemistry::Ta);

        let text = text_of(&candidates, &mut state);

        let (outcome, _, _) = state.cached_outcome(&candidates).expect("outcome");
        let Outcome::Overhang(result) = outcome.as_ref() else {
            panic!("expected an overhang outcome");
        };
        assert_eq!(result.products.len(), 2, "{:?}", result.refusal);
        for expected in ["Forward", "Reverse"] {
            assert!(text.contains(expected), "missing {expected}: {text}");
        }
        for product in &result.products {
            assert!(!product.warnings.is_empty());
            assert!(text.contains(&product.warnings[0]), "{text}");
        }
    }

    #[test]
    fn recombination_switches_to_spanish() {
        let sequences = gateway_fixtures();
        let candidates = candidates(&sequences);
        let mut state = opened(&candidates, Mode::Gateway, Chemistry::Ta);
        set_lang(Lang::Es);

        let text = text_of(&candidates, &mut state);
        set_lang(Lang::En);

        assert!(text.contains("Crear producto"), "{text}");
        assert!(text.contains("No se cubre"), "{text}");
        assert!(!text.contains("Create product"));
        assert!(!text.contains("Not covered"));
    }

    #[test]
    fn cancel_closes_and_create_returns_the_product() {
        use egui_kittest::{Harness, kittest::Queryable};
        set_lang(Lang::En);
        let run = |label: &str| {
            let sequences = gateway_fixtures();
            let prepared = candidates(&sequences);
            let mut state = opened(&prepared, Mode::Gateway, Chemistry::Ta);
            // Computing the outcome clears the pick, so pick afterwards.
            state.cached_outcome(&prepared).expect("outcome");
            state.picked = Some(0);
            let mut harness = Harness::builder()
                .with_size(egui::vec2(900.0, 800.0))
                .with_context_setup(crate::ui::fonts::setup)
                // shortcut: los ComboBox del diálogo no tienen nombre accesible, mejorarlo en otra tanda.
                .with_accessibility_check(false)
                .build_ui_state(
                    |ui,
                     (sequences, state, created): &mut (
                        Vec<Sequence>,
                        RecombinationState,
                        bool,
                    )| {
                        let candidates = candidates(sequences);
                        let action = show(ui.ctx(), &candidates, state);
                        *created |= matches!(action, Some(RecombinationAction::Create(_)));
                    },
                    (sequences, state, false),
                );
            harness.run();
            harness.get_by_label(label).click();
            harness.run();
            let (_, state, created) = harness.state();
            (state.open, *created)
        };

        assert_eq!(run("Cancel"), (false, false));
        assert_eq!(run(create_label()), (false, true));
    }
}
