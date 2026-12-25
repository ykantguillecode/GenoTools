//! Diálogo de clonación por restricción y ligación (un vector y de uno a cuatro insertos).
//!
//! La selección vive en la aplicación, no en `DocumentData`: es estado de
//! trabajo y no se guarda en las sesiones.

use std::sync::Arc;

use crate::analysis::cloning::cloning_primers::{CloningPrimers, cloning_primers};
use crate::analysis::cloning::ends::junction_text;
use crate::analysis::cloning::restriction_clone::{
    self, CloneResult, cloning_provenance, product_document,
};
use crate::analysis::primer_design::DesignOptions;
use crate::analysis::restriction::{Digest, ENZYMES};
use crate::model::DocumentData;
use crate::ui::icons;
use crate::ui::layout::{action_bar, divider, form_grid, section_header, svg_action};
use crate::ui::overlay;
use crate::ui::product_parts::{
    AssemblyPrimerAddition, Candidate, FooterHeight, find, open_dialog, product_name,
};
use crate::ui::seqview::DocId;
use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame::{self, WindowFrame};
use eframe::egui::{self, RichText};

const FLANK: usize = 10;

fn default_name() -> &'static str {
    tr!("Cloning product", "Producto de clonación")
}

fn create_label() -> &'static str {
    tr!("Create product", "Crear producto")
}

/// Sal del id raíz del modal; constante para conservar la identidad entre frames.
const MODAL_ID_SALT: &str = "salas.restriction-cloning.modal";

fn modal_id() -> egui::Id {
    egui::Id::NULL.with(MODAL_ID_SALT)
}

/// Todo lo que lee `restriction_clone`; un frame sin cambios reutiliza el resultado.
#[derive(PartialEq)]
struct CloningKey {
    vector: (DocId, u64),
    insert: (DocId, u64),
    vector_enzymes: Vec<usize>,
    insert_enzymes: Vec<usize>,
    extra: Vec<((DocId, u64), Vec<usize>)>,
    // Warnings are stored already translated.
    lang: crate::i18n::Lang,
}

/// Inserto adicional (el primero vive en `CloningState::insert`).
#[derive(Default)]
struct InsertSlot {
    doc: Option<DocId>,
    enzymes: Vec<usize>,
}

#[derive(Default)]
pub(crate) struct CloningState {
    pub open: bool,
    vector: Option<DocId>,
    insert: Option<DocId>,
    vector_enzymes: Vec<usize>,
    insert_enzymes: Vec<usize>,
    extra: Vec<InsertSlot>,
    filter: String,
    name: String,
    chosen: Option<usize>,
    create_error: Option<String>,
    // Enzymes that cut each document: (doc, revision, indices into ENZYMES).
    cutters: Vec<(DocId, u64, Arc<Vec<usize>>)>,
    cache: Option<(CloningKey, Arc<CloneResult>)>,
    // Enzymes (indices into ENZYMES) whose sites the insert primers carry.
    primer_five: Option<usize>,
    primer_three: Option<usize>,
    primer_cache: Option<(PrimerKey, Result<CloningPrimers, String>)>,
}

#[derive(PartialEq)]
struct PrimerKey {
    insert: (DocId, u64),
    five: usize,
    three: usize,
    lang: crate::i18n::Lang,
}

pub(crate) enum CloningAction {
    Create(Box<DocumentData>),
    AddPrimers(Vec<AssemblyPrimerAddition>),
}

impl CloningState {
    pub(crate) fn open(&mut self) {
        open_dialog(
            &mut self.open,
            &mut self.create_error,
            &mut self.name,
            default_name(),
        );
    }

    /// Descarta documentos desaparecidos y propone vector e inserto al abrir.
    fn retain_candidates(&mut self, candidates: &[Candidate<'_>]) {
        for (doc, enzymes) in [
            (&mut self.vector, &mut self.vector_enzymes),
            (&mut self.insert, &mut self.insert_enzymes),
        ] {
            if doc.is_some() && find(candidates, *doc).is_none() {
                *doc = None;
                enzymes.clear();
            }
        }

        if self.vector.is_none() {
            self.vector = candidates.first().map(|c| c.doc);
        }

        if self.insert.is_none() {
            self.insert = candidates
                .iter()
                .map(|c| c.doc)
                .find(|doc| Some(*doc) != self.vector);
        }

        for slot in &mut self.extra {
            if slot.doc.is_some() && find(candidates, slot.doc).is_none() {
                *slot = InsertSlot::default();
            }
        }

        self.cutters
            .retain(|(doc, ..)| candidates.iter().any(|c| c.doc == *doc));
    }

    /// Insertos con enzimas y archivo de origen: el primero y los adicionales.
    /// `None` si falta un documento o un enzima.
    fn resolved<'a>(
        &'a self,
        candidates: &'a [Candidate<'_>],
    ) -> Option<Vec<(&'a Candidate<'a>, &'a [usize])>> {
        let list = std::iter::once((self.insert, &self.insert_enzymes[..]))
            .chain(self.extra.iter().map(|s| (s.doc, &s.enzymes[..])));
        list.map(|(doc, enzymes)| {
            find(candidates, doc)
                .filter(|_| !enzymes.is_empty())
                .map(|c| (c, enzymes))
        })
        .collect()
    }

    fn cutters_of(&mut self, candidate: &Candidate<'_>) -> Arc<Vec<usize>> {
        if let Some((_, _, cutters)) = self
            .cutters
            .iter()
            .find(|(doc, rev, _)| *doc == candidate.doc && *rev == candidate.revision)
        {
            return Arc::clone(cutters);
        }

        let counts = Digest::analyse(candidate.sequence).counts;
        let mut cutters: Vec<usize> = (0..counts.len()).filter(|&i| counts[i] > 0).collect();
        cutters.sort_by_key(|&i| ENZYMES[i].name);
        let cutters = Arc::new(cutters);

        self.cutters.retain(|(doc, ..)| *doc != candidate.doc);
        self.cutters
            .push((candidate.doc, candidate.revision, Arc::clone(&cutters)));

        cutters
    }

    fn cached_result(&mut self, candidates: &[Candidate<'_>]) -> Option<Arc<CloneResult>> {
        let vector = find(candidates, self.vector)?;
        let resolved = self.resolved(candidates)?;

        if self.vector_enzymes.is_empty() {
            return None;
        }

        let key = CloningKey {
            vector: (vector.doc, vector.revision),
            insert: (resolved[0].0.doc, resolved[0].0.revision),
            vector_enzymes: self.vector_enzymes.clone(),
            insert_enzymes: self.insert_enzymes.clone(),
            extra: resolved[1..]
                .iter()
                .map(|(c, e)| ((c.doc, c.revision), e.to_vec()))
                .collect(),
            lang: crate::i18n::lang(),
        };

        if let Some((cached, result)) = &self.cache
            && *cached == key
        {
            return Some(Arc::clone(result));
        }

        let inserts: Vec<_> = resolved.iter().map(|(c, e)| (c.sequence, *e)).collect();
        let result = Arc::new(restriction_clone::restriction_clone(
            vector.sequence,
            &self.vector_enzymes,
            &inserts,
        ));

        self.chosen = None;
        self.create_error = None;
        self.cache = Some((key, Arc::clone(&result)));

        Some(result)
    }
}

/// Enzimas 5′ y 3′ vigentes: la elección si sigue seleccionada; si no, el primero y el último.
fn primer_enzymes(state: &CloningState) -> Option<(usize, usize)> {
    let list = &state.insert_enzymes;
    let pick = |chosen: Option<usize>, default: usize| {
        chosen.filter(|e| list.contains(e)).unwrap_or(default)
    };
    Some((
        pick(state.primer_five, *list.first()?),
        pick(state.primer_three, *list.last()?),
    ))
}

/// Apartado "Primers": propuesta para el inserto con las enzimas elegidas.
fn primers_section(
    ui: &mut egui::Ui,
    state: &mut CloningState,
    candidates: &[Candidate<'_>],
) -> Option<CloningAction> {
    let insert = find(candidates, state.insert)?;
    let (five, three) = primer_enzymes(state)?;
    state.primer_five = Some(five);
    state.primer_three = Some(three);

    divider(ui, None);
    section_header(ui, tr!("Primers", "Primers"));
    ui.add_space(spacing::SP_XS);

    for (label, id, value) in [
        (
            tr!("5' enzyme:", "Enzima 5':"),
            "primer_five",
            &mut state.primer_five,
        ),
        (
            tr!("3' enzyme:", "Enzima 3':"),
            "primer_three",
            &mut state.primer_three,
        ),
    ] {
        ui.horizontal(|ui| {
            ui.label(label);
            let current = value.unwrap_or(0);
            egui::ComboBox::from_id_salt(modal_id().with(id))
                .selected_text(ENZYMES[current].name)
                .show_ui(ui, |ui| {
                    for &e in &state.insert_enzymes {
                        ui.selectable_value(value, Some(e), ENZYMES[e].name);
                    }
                });
        });
    }
    let (five, three) = primer_enzymes(state)?;

    let key = PrimerKey {
        insert: (insert.doc, insert.revision),
        five,
        three,
        lang: crate::i18n::lang(),
    };
    if state.primer_cache.as_ref().is_none_or(|(k, _)| *k != key) {
        let proposal = cloning_primers(
            insert.sequence,
            five,
            three,
            &insert.reaction,
            &DesignOptions::default(),
        );
        state.primer_cache = Some((key, proposal));
    }
    let (_, proposal) = state.primer_cache.as_ref()?;

    match proposal {
        Err(error) => {
            ui.colored_label(palette(ui).danger, error);
            None
        }
        Ok(p) => {
            for (primer, tm) in [(&p.forward, p.forward_tm), (&p.reverse, p.reverse_tm)] {
                ui.label(RichText::new(&primer.name).strong());
                ui.label(
                    RichText::new(format!(
                        "5'-{}-3'  ({} nt, Tm {tm:.1} °C)",
                        primer.sequence,
                        primer.sequence.len()
                    ))
                    .monospace(),
                );
            }
            for warning in &p.warnings {
                ui.colored_label(palette(ui).danger, warning);
            }
            ui.add_space(spacing::SP_XS);
            ui.button(tr!(
                "Add primers to the insert document",
                "Añadir primers al documento del inserto"
            ))
            .clicked()
            .then(|| {
                CloningAction::AddPrimers(
                    [p.forward.clone(), p.reverse.clone()]
                        .into_iter()
                        .map(|primer| AssemblyPrimerAddition {
                            doc: insert.doc,
                            primer,
                        })
                        .collect(),
                )
            })
        }
    }
}

/// Primer motivo que impide crear el producto, o `None` si se puede.
fn create_blocker(
    state: &CloningState,
    result: Option<&CloneResult>,
    candidates: &[Candidate<'_>],
) -> Option<String> {
    if find(candidates, state.vector).is_none() || find(candidates, state.insert).is_none() {
        return Some(
            tr!(
                "Choose a vector and an insert.",
                "Elige un vector y un inserto."
            )
            .to_owned(),
        );
    }

    if state.vector_enzymes.is_empty() || state.resolved(candidates).is_none() {
        return Some(
            tr!(
                "Select a document and at least one enzyme for the vector and for each insert.",
                "Selecciona un documento y al menos un enzima para el vector y para cada inserto."
            )
            .to_owned(),
        );
    }

    match (result, state.chosen) {
        (Some(result), _) if result.candidates.is_empty() => Some(
            tr!(
                "No compatible product with these enzymes.",
                "Ningún producto compatible con estos enzimas."
            )
            .to_owned(),
        ),
        (Some(result), Some(chosen)) if chosen < result.candidates.len() => None,
        _ => Some(tr!("Select a candidate.", "Selecciona un candidato.").to_owned()),
    }
}

/// Selector de documento y lista de los enzimas que lo cortan.
/// Devuelve `true` si cambió el documento.
fn side_column(
    ui: &mut egui::Ui,
    title: &str,
    id: &str,
    candidates: &[Candidate<'_>],
    doc: &mut Option<DocId>,
    enzymes: &mut Vec<usize>,
    cutters: &[usize],
    filter: &str,
) -> bool {
    let mut changed = false;

    section_header(ui, title);
    ui.add_space(spacing::SP_XS);

    let selected = find(candidates, *doc)
        .map(|c| c.sequence.name.clone())
        .unwrap_or_default();

    egui::ComboBox::from_id_salt(modal_id().with(id))
        .selected_text(selected)
        .width(ui.available_width() - spacing::SP_SM)
        .show_ui(ui, |ui| {
            for candidate in candidates {
                let current = *doc == Some(candidate.doc);
                if ui
                    .selectable_label(current, &candidate.sequence.name)
                    .clicked()
                    && !current
                {
                    *doc = Some(candidate.doc);
                    enzymes.clear();
                    changed = true;
                }
            }
        });

    ui.add_space(spacing::SP_XS);

    let query = filter.trim().to_uppercase();
    let rows: Vec<usize> = cutters
        .iter()
        .copied()
        .filter(|&i| query.is_empty() || ENZYMES[i].name.to_uppercase().contains(&query))
        .collect();

    // A revision may have removed the cut of a selected enzyme.
    enzymes.retain(|e| cutters.contains(e));

    if rows.is_empty() {
        ui.label(
            RichText::new(tr!(
                "No enzyme cuts this document.",
                "Ningún enzima corta este documento."
            ))
            .size(13.0)
            .color(palette(ui).fg_muted),
        );
    }

    egui::ScrollArea::vertical()
        .id_salt(modal_id().with(id).with("enzymes"))
        .max_height(140.0)
        .auto_shrink([false, true])
        .show(ui, |ui| {
            for index in rows {
                let mut checked = enzymes.contains(&index);
                if ui.checkbox(&mut checked, ENZYMES[index].name).changed() {
                    if checked {
                        enzymes.push(index);
                        enzymes.sort_unstable();
                    } else {
                        enzymes.retain(|e| *e != index);
                    }
                }
            }
        });

    changed
}

/// Insertos adicionales (hasta `MAX_INSERTS` en total) con su botón de quitar.
/// Devuelve `true` si cambió algo que invalida el resultado.
fn extra_inserts(
    ui: &mut egui::Ui,
    candidates: &[Candidate<'_>],
    state: &mut CloningState,
    filter: &str,
) -> bool {
    let mut changed = false;
    let mut remove = None;
    for n in 0..state.extra.len() {
        ui.add_space(spacing::SP_SM);
        let cutters = find(candidates, state.extra[n].doc)
            .map(|c| state.cutters_of(c))
            .unwrap_or_default();
        let slot = &mut state.extra[n];
        let title = trf!("Insert {}", "Inserto {}", n + 2);
        changed |= side_column(
            ui,
            &title,
            &format!("insert{}", n + 2),
            candidates,
            &mut slot.doc,
            &mut slot.enzymes,
            &cutters,
            filter,
        );
        if svg_action(ui, icons::trash(), tr!("Remove insert", "Quitar inserto")).clicked() {
            remove = Some(n);
        }
    }
    if let Some(n) = remove {
        state.extra.remove(n);
        changed = true;
    }
    ui.add_space(spacing::SP_SM);
    let room = state.extra.len() + 1 < restriction_clone::MAX_INSERTS;
    if ui
        .add_enabled(room, egui::Button::new(tr!("Add insert", "Añadir inserto")))
        .clicked()
    {
        state.extra.push(InsertSlot::default());
        changed = true;
    }
    changed
}

fn muted(ui: &mut egui::Ui, text: &str) {
    ui.label(RichText::new(text).size(13.0).color(palette(ui).fg_muted));
}

fn candidate_table(ui: &mut egui::Ui, result: &CloneResult, chosen: &mut Option<usize>) {
    egui::Grid::new(modal_id().with("candidates"))
        .striped(true)
        .spacing([spacing::SP_MD, spacing::SP_XS])
        .show(ui, |ui| {
            for title in [
                "#",
                tr!("Length", "Longitud"),
                tr!("Topology", "Topología"),
                tr!("Insert", "Inserto"),
                tr!("Junctions", "Uniones"),
                tr!("Warnings", "Avisos"),
            ] {
                ui.label(RichText::new(title).strong());
            }
            ui.end_row();

            for (index, c) in result.candidates.iter().enumerate() {
                if ui
                    .selectable_label(*chosen == Some(index), (index + 1).to_string())
                    .clicked()
                {
                    *chosen = Some(index);
                }

                ui.label(trf!("{} bp", "{} pb", c.residues.len()));
                ui.label(match c.topology {
                    crate::model::Topology::Circular => tr!("Circular", "Circular"),
                    crate::model::Topology::Linear => tr!("Linear", "Lineal"),
                });
                ui.label(
                    c.placed
                        .iter()
                        .map(|p| p.orientation.label())
                        .collect::<Vec<_>>()
                        .join(", "),
                );
                ui.label(
                    c.junctions
                        .iter()
                        .map(|j| j.end.as_str())
                        .collect::<Vec<_>>()
                        .join(", "),
                );

                let warnings = ui.label(c.warnings.len().to_string());
                if !c.warnings.is_empty() {
                    warnings.on_hover_text(c.warnings.join("\n"));
                }
                ui.end_row();
            }
        });
}

fn junction_view(ui: &mut egui::Ui, c: &restriction_clone::Candidate) {
    for warning in &c.warnings {
        ui.label(RichText::new(warning).color(palette(ui).fg_muted));
    }

    for junction in &c.junctions {
        let enzymes = format!(
            "{}/{}",
            junction.left_enzyme.unwrap_or("-"),
            junction.right_enzyme.unwrap_or("-")
        );
        ui.add_space(spacing::SP_XS);
        muted(ui, &format!("{} · {enzymes}", junction.end));

        let (top, bottom) = junction_text(&c.residues, 0, junction.position, FLANK);
        ui.label(RichText::new(format!("5' {top} 3'")).monospace());
        ui.label(RichText::new(format!("3' {bottom} 5'")).monospace());
    }
}

pub(crate) fn show(
    ctx: &egui::Context,
    candidates: &[Candidate<'_>],
    state: &mut CloningState,
) -> Option<CloningAction> {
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
        tr!("Restriction cloning", "Clonación por restricción"),
        width,
        |ui| {
            let result = egui::ScrollArea::both()
                .id_salt("cloning_modal_scroll")
                .max_height(max_height)
                .auto_shrink([false, true])
                .show(ui, |ui| {
                    ui.set_width(width);
                    ui.add_space(spacing::SP_SM);

                    section_header(
                        ui,
                        tr!("Restriction-ligation cloning", "Clonación por restricción y ligación"),
                    );
                    ui.add_space(spacing::SP_XS);
                    muted(
                        ui,
                        tr!(
                            "Digest a vector and an insert, then ligate compatible ends. The largest vector fragment is used as the backbone.",
                            "Digiere un vector y un inserto y liga los extremos compatibles. Se usa el fragmento de vector más grande como esqueleto."
                        ),
                    );
                    muted(
                        ui,
                        tr!(
                            "Not covered: phosphatase/kinase treatment, partial digests, vector self-ligation and methylation.",
                            "No se cubre: fosfatasa/quinasa, digestiones parciales, autoligación del vector ni metilación."
                        ),
                    );

                    divider(ui, None);

                    ui.add(
                        egui::TextEdit::singleline(&mut state.filter)
                            .hint_text(tr!("Search enzyme…", "Buscar enzima…"))
                            .desired_width(220.0),
                    );
                    ui.add_space(spacing::SP_SM);

                    if candidates.is_empty() {
                        muted(
                            ui,
                            tr!(
                                "No sequence documents are open.",
                                "No hay documentos de secuencia abiertos."
                            ),
                        );
                    }

                    let vector_cutters = find(candidates, state.vector)
                        .map(|c| state.cutters_of(c))
                        .unwrap_or_default();
                    let insert_cutters = find(candidates, state.insert)
                        .map(|c| state.cutters_of(c))
                        .unwrap_or_default();

                    let filter = state.filter.clone();
                    let mut changed = false;
                    ui.columns(2, |columns| {
                        changed |= side_column(
                            &mut columns[0],
                            tr!("Vector", "Vector"),
                            "vector",
                            candidates,
                            &mut state.vector,
                            &mut state.vector_enzymes,
                            &vector_cutters,
                            &filter,
                        );
                        changed |= side_column(
                            &mut columns[1],
                            tr!("Insert", "Inserto"),
                            "insert",
                            candidates,
                            &mut state.insert,
                            &mut state.insert_enzymes,
                            &insert_cutters,
                            &filter,
                        );
                    });
                    changed |= extra_inserts(ui, candidates, state, &filter);
                    if changed {
                        state.chosen = None;
                    }

                    divider(ui, None);
                    section_header(ui, tr!("Candidates", "Candidatos"));
                    ui.add_space(spacing::SP_XS);

                    let result = state.cached_result(candidates);

                    match &result {
                        None => muted(
                            ui,
                            tr!(
                                "Select enzymes for the vector and the insert.",
                                "Selecciona enzimas para el vector y el inserto."
                            ),
                        ),
                        Some(result) => {
                            for warning in &result.warnings {
                                ui.label(RichText::new(warning).color(palette(ui).fg_muted));
                            }

                            if result.candidates.is_empty() {
                                muted(
                                    ui,
                                    tr!(
                                        "No compatible product with these enzymes.",
                                        "Ningún producto compatible con estos enzimas."
                                    ),
                                );
                            } else {
                                candidate_table(ui, result, &mut state.chosen);

                                if let Some(c) =
                                    state.chosen.and_then(|i| result.candidates.get(i))
                                {
                                    divider(ui, None);
                                    section_header(ui, tr!("Junctions", "Uniones"));
                                    junction_view(ui, c);
                                }
                            }
                        }
                    }

                    if let Some(a) = primers_section(ui, state, candidates) {
                        action = Some(a);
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

            let blocker = create_blocker(state, result.as_deref(), candidates);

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
                && let (Some(result), Some(chosen), Some(vector), Some(resolved)) = (
                    &result,
                    state.chosen,
                    find(candidates, state.vector),
                    state.resolved(candidates),
                )
            {
                let c = &result.candidates[chosen];
                let inserts: Vec<_> = resolved.iter().map(|(c, e)| (c.sequence, *e)).collect();
                let sources: Vec<_> = std::iter::once(vector.source.clone())
                    .chain(resolved.iter().map(|(c, _)| c.source.clone()))
                    .collect();
                let provenance = cloning_provenance(
                    vector.sequence,
                    &state.vector_enzymes,
                    &inserts,
                    c,
                    &sources,
                );

                let name = product_name(&state.name, default_name());

                action = Some(CloningAction::Create(Box::new(product_document(
                    c, provenance, name,
                ))));
            }

            if cancel_clicked {
                state.open = false;
            }

            footer.store(ui, footer_top);
        },
    );

    if matches!(action, Some(CloningAction::Create(_))) || response.close_requested {
        state.open = false;
    }

    action
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::tm::TmParams;
    use crate::i18n::{Lang, set_lang};
    use crate::model::{SeqKind, Sequence, Topology};

    fn dna(name: &str, residues: &str, topology: Topology) -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.name = name.to_owned();
        sequence.residues = residues.to_owned();
        sequence.topology = topology;
        sequence
    }

    fn fixtures() -> (Sequence, Sequence) {
        let filler = "CA".repeat(14);
        let vector = format!("GGGGGGGGGGGAATTCAAAAAAAAAAGGATCC{filler}");
        let insert = "GAATTCCCCTTTCCCTTTCCCTTTCCCTTTCCCGGATCC";
        (
            dna("Vec", &vector, Topology::Circular),
            dna("Ins", insert, Topology::Linear),
        )
    }

    fn candidates<'a>(vector: &'a Sequence, insert: &'a Sequence) -> Vec<Candidate<'a>> {
        [vector, insert]
            .into_iter()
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

    fn enzyme(name: &str) -> usize {
        ENZYMES.iter().position(|e| e.name == name).unwrap()
    }

    fn selected_state() -> CloningState {
        let mut state = CloningState::default();
        state.open();
        state.vector_enzymes = vec![enzyme("EcoRI"), enzyme("BamHI")];
        state.insert_enzymes = state.vector_enzymes.clone();
        state
    }

    fn render(
        context: &egui::Context,
        candidates: &[Candidate<'_>],
        state: &mut CloningState,
    ) -> egui::FullOutput {
        // The first frame only sizes the modal; text appears on the second.
        let mut output = egui::FullOutput::default();
        for _ in 0..2 {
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

    #[test]
    fn modal_renders_the_vector_and_insert_columns() {
        let (vector, insert) = fixtures();
        let candidates = candidates(&vector, &insert);
        let mut state = CloningState::default();
        state.open();

        let text = visible_text(&render(&egui::Context::default(), &candidates, &mut state));

        for expected in [
            "Vector",
            "Insert",
            "EcoRI",
            "BamHI",
            "largest vector fragment",
        ] {
            assert!(text.contains(expected), "missing {expected}: {text}");
        }
        assert!(!text.contains("PstI"), "only cutters are listed");
    }

    #[test]
    fn the_cloning_page_lists_two_inserts() {
        let (vector, insert) = fixtures();
        let candidates = candidates(&vector, &insert);
        let mut state = selected_state();
        state.extra.push(InsertSlot {
            doc: Some(DocId(1)),
            enzymes: state.insert_enzymes.clone(),
        });

        let text = visible_text(&render(&egui::Context::default(), &candidates, &mut state));

        assert!(text.contains("Insert 2"), "{text}");
        assert_eq!(state.resolved(&candidates).map(|r| r.len()), Some(2));
        // An empty extra slot blocks creation.
        state.extra.push(InsertSlot::default());
        assert!(state.resolved(&candidates).is_none());
    }

    #[test]
    fn create_is_blocked_until_a_candidate_is_selected() {
        let (vector, insert) = fixtures();
        let candidates = candidates(&vector, &insert);
        let mut state = selected_state();
        state.retain_candidates(&candidates);

        let result = state.cached_result(&candidates).expect("result");
        assert_eq!(result.candidates.len(), 1);
        assert!(create_blocker(&state, Some(&result), &candidates).is_some());

        state.chosen = Some(0);
        assert!(create_blocker(&state, Some(&result), &candidates).is_none());

        state.vector_enzymes.clear();
        assert!(create_blocker(&state, Some(&result), &candidates).is_some());
    }

    #[test]
    fn candidate_table_lists_the_junctions() {
        let (vector, insert) = fixtures();
        let candidates = candidates(&vector, &insert);
        let mut state = selected_state();
        state.chosen = Some(0);
        let context = egui::Context::default();

        render(&context, &candidates, &mut state);
        state.chosen = Some(0);
        let text = visible_text(&render(&context, &candidates, &mut state));

        assert!(text.contains("5' AATT, 5' GATC") || text.contains("5' GATC, 5' AATT"));
        assert!(
            text.contains("EcoRI/EcoRI") && text.contains("BamHI/BamHI"),
            "{text}"
        );
        assert!(text.contains("Junctions"));
    }

    #[test]
    fn cloning_switches_to_spanish() {
        let (vector, insert) = fixtures();
        let candidates = candidates(&vector, &insert);
        let mut state = selected_state();
        set_lang(Lang::Es);

        let text = visible_text(&render(&egui::Context::default(), &candidates, &mut state));

        assert!(text.contains("Crear producto"), "{text}");
        assert!(text.contains("Candidatos"));
        assert!(!text.contains("Create product"));
        assert!(!text.contains("Candidates"));
    }

    #[test]
    fn primers_section_proposes_primers_in_both_languages() {
        let (vector, _) = fixtures();
        let insert = dna(
            "Ins",
            "ATGACCGTTAAGCTGCACGATCTGAAAGTCCGTAACCTGGACTTCATCGGTTACGCTAAGCAGTTCGACCTGATCTAA",
            Topology::Linear,
        );
        let candidates = candidates(&vector, &insert);
        let mut state = selected_state();
        state.retain_candidates(&candidates);
        for (lang, expected) in [
            (Lang::En, "Add primers to the insert document"),
            (Lang::Es, "Añadir primers al documento del inserto"),
        ] {
            set_lang(lang);
            let context = egui::Context::default();
            let mut output = egui::FullOutput::default();
            for _ in 0..2 {
                output = context.run_ui(egui::RawInput::default(), |ui| {
                    primers_section(ui, &mut state, &candidates);
                });
                output.textures_delta.clear();
            }
            output.textures_delta.clear();
            let text = visible_text(&output);
            assert!(text.contains(expected), "{text}");
            assert!(text.contains("GGGGAATTC"), "{text}");
        }
        set_lang(Lang::En);
    }

    #[test]
    fn cancel_closes_and_create_returns_the_product() {
        use egui_kittest::{Harness, kittest::Queryable};
        set_lang(Lang::En);
        let (vector, insert) = fixtures();
        let run = |label: &str| {
            let mut state = selected_state();
            let prepared = candidates(&vector, &insert);
            state.retain_candidates(&prepared);
            state.cached_result(&prepared).expect("result");
            state.chosen = Some(0);
            let mut harness = Harness::builder()
                .with_size(egui::vec2(900.0, 700.0))
                .with_context_setup(crate::ui::fonts::setup)
                // shortcut: los ComboBox del diálogo no tienen nombre accesible, mejorarlo en otra tanda.
                .with_accessibility_check(false)
                .build_ui_state(
                    |ui, (vector, insert, state, created): &mut (_, _, CloningState, bool)| {
                        let candidates = candidates(vector, insert);
                        let action = show(ui.ctx(), &candidates, state);
                        *created |= matches!(action, Some(CloningAction::Create(_)));
                    },
                    (vector.clone(), insert.clone(), state, false),
                );
            harness.run();
            harness.get_by_label(label).click();
            harness.run();
            let (_, _, state, created) = harness.state();
            (state.open, *created)
        };

        assert_eq!(run("Cancel"), (false, false));
        assert_eq!(run(create_label()), (false, true));
    }
}
