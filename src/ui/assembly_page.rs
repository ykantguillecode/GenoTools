//! Diálogo de ensamblaje por solapamiento (overlap extension PCR).
//!
//! La selección de fragmentos vive en la aplicación, no en `DocumentData`:
//! es estado de trabajo y no se guarda en las sesiones.

use std::path::PathBuf;
use std::sync::Arc;

use crate::ui::layout::{self, action_bar, divider, form_grid, section_header};
use crate::ui::overlay;
use crate::ui::seqview::DocId;
use crate::ui::theme::{self, palette, spacing};
use crate::ui::window_frame::{self, WindowFrame};
use eframe::egui::{self, RichText};

use crate::analysis::assembly_primers::{self, ExternalPrimerSites, InternalPrimer};
use crate::analysis::overlap::product_document;
use crate::analysis::overlap::{
    self, Assembly, AssemblyError, AssemblyFragment, AssemblyOptions, HomologyMethod, Orientation,
};
use crate::analysis::tm::TmParams;
use crate::model::primer::Primer;
use crate::model::provenance::{
    OverlapExternalPrimerRef, OverlapExternalPrimers, OverlapProvenance,
};
use crate::model::{DocumentData, SeqKind, Sequence, Topology};
use crate::ui::icons;

fn default_name() -> &'static str {
    tr!("Overlap assembly", "Ensamblaje por solapamiento")
}

fn create_label() -> &'static str {
    tr!("Create document", "Crear documento")
}

fn designed_label() -> &'static str {
    tr!("Designed", "Diseñada")
}

fn add_fragments_label() -> &'static str {
    tr!(
        "Add at least two fragments.",
        "Añade al menos dos fragmentos."
    )
}

const DEFAULT_DESIGNED_OVERLAP: usize = 20;

/// Sal del id raíz del modal. Es constante para conservar la identidad de
/// la ventana entre frames y no depender de la pila de widgets.
const MODAL_ID_SALT: &str = "genotools.overlap-assembly.modal";

fn modal_id() -> egui::Id {
    egui::Id::NULL.with(MODAL_ID_SALT)
}

/// Documento de secuencia disponible para el ensamblaje.
pub(crate) struct Candidate<'a> {
    pub doc: DocId,

    pub sequence: &'a Sequence,

    pub source: Option<PathBuf>,

    pub primers: &'a [Primer],

    pub reaction: TmParams,

    pub revision: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum AssemblyMode {
    Automatic,

    Designed,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct PrimerChoice {
    doc: DocId,

    index: usize,
}

#[derive(Clone, Copy)]
struct Part {
    doc: DocId,

    orientation: Orientation,
}

/// Everything `assemble` reads; an unchanged frame reuses the result.
#[derive(PartialEq)]
struct AssemblyKey {
    // doc, orientation, revision, residue length, kind, topology
    parts: Vec<(DocId, Orientation, u64, usize, SeqKind, Topology)>,
    mode: AssemblyMode,
    options: AssemblyOptions,
    designed_overlap: usize,
    // Some errors store already translated text.
    lang: crate::i18n::Lang,
}

pub(crate) struct AssemblyState {
    pub open: bool,

    parts: Vec<Part>,

    options: AssemblyOptions,

    mode: AssemblyMode,

    designed_overlap: usize,

    name: String,

    forward_external: Option<PrimerChoice>,

    reverse_external: Option<PrimerChoice>,

    internal_primers: Vec<InternalPrimer>,

    internal_for: Vec<(DocId, u64)>,

    internal_error: Option<String>,

    create_error: Option<String>,

    assembly_cache: Option<(AssemblyKey, Arc<Result<Assembly, AssemblyError>>)>,
}

impl Default for AssemblyState {
    fn default() -> Self {
        Self {
            open: false,

            parts: Vec::new(),

            options: AssemblyOptions::default(),

            mode: AssemblyMode::Automatic,

            designed_overlap: DEFAULT_DESIGNED_OVERLAP,

            name: default_name().to_owned(),

            forward_external: None,

            reverse_external: None,

            internal_primers: Vec::new(),

            internal_for: Vec::new(),

            internal_error: None,

            create_error: None,

            assembly_cache: None,
        }
    }
}

impl AssemblyState {
    #[cfg(test)]
    pub(crate) fn add_part(&mut self, doc: DocId) {
        self.add(doc);
    }

    #[cfg(test)]
    pub(crate) fn retain_parts(&mut self, candidates: &[Candidate<'_>]) -> Vec<DocId> {
        self.retain_candidates(candidates);
        self.parts.iter().map(|part| part.doc).collect()
    }

    pub(crate) fn open(&mut self) {
        self.open = true;
        self.create_error = None;

        if self.name.trim().is_empty() {
            self.name = default_name().to_owned();
        }
    }

    fn is_selected(&self, doc: DocId) -> bool {
        self.parts.iter().any(|part| part.doc == doc)
    }

    fn add(&mut self, doc: DocId) {
        if !self.is_selected(doc) {
            self.parts.push(Part {
                doc,
                orientation: Orientation::Forward,
            });
            self.invalidate_internal_primers();
        }
    }

    fn remove(&mut self, doc: DocId) {
        self.parts.retain(|part| part.doc != doc);
        self.invalidate_internal_primers();
    }

    fn remove_index(&mut self, index: usize) {
        if index < self.parts.len() {
            self.parts.remove(index);
            self.invalidate_internal_primers();
        }
    }

    fn move_up(&mut self, index: usize) {
        if index > 0 && index < self.parts.len() {
            self.parts.swap(index, index - 1);
            self.invalidate_internal_primers();
        }
    }

    fn move_down(&mut self, index: usize) {
        if index + 1 < self.parts.len() {
            self.parts.swap(index, index + 1);
            self.invalidate_internal_primers();
        }
    }

    /// Drop of a dragged part before position `to`.
    fn move_to(&mut self, from: usize, to: usize) {
        let len = self.parts.len();
        // `from` and `from + 1` leave the part where it is.
        if from < len && to <= len && to != from && to != from + 1 {
            egui_dnd::utils::shift_vec(from, to, &mut self.parts);
            self.invalidate_internal_primers();
        }
    }

    fn toggle_orientation(&mut self, index: usize) {
        if let Some(part) = self.parts.get_mut(index) {
            part.orientation = match part.orientation {
                Orientation::Forward => Orientation::Reverse,
                Orientation::Reverse => Orientation::Forward,
            };
            self.invalidate_internal_primers();
        }
    }

    fn clear(&mut self) {
        self.parts.clear();
        self.invalidate_internal_primers();
    }

    fn invalidate_internal_primers(&mut self) {
        self.internal_primers.clear();
        self.internal_error = None;
        self.create_error = None;
    }

    /// Descarta partes y primers cuyos documentos ya no existen.
    fn retain_candidates(&mut self, candidates: &[Candidate<'_>]) {
        let parts_before = self.parts.len();

        self.parts
            .retain(|part| candidates.iter().any(|candidate| candidate.doc == part.doc));

        self.forward_external = self
            .forward_external
            .filter(|choice| primer_choice_exists(candidates, *choice));

        self.reverse_external = self
            .reverse_external
            .filter(|choice| primer_choice_exists(candidates, *choice));

        if self.parts.len() != parts_before {
            self.invalidate_internal_primers();
        }

        if !self.internal_primers.is_empty() && self.internal_for != self.part_revisions(candidates)
        {
            self.invalidate_internal_primers();
        }
    }

    fn part_revisions(&self, candidates: &[Candidate<'_>]) -> Vec<(DocId, u64)> {
        self.parts
            .iter()
            .filter_map(|part| {
                candidates
                    .iter()
                    .find(|candidate| candidate.doc == part.doc)
                    .map(|candidate| (candidate.doc, candidate.revision))
            })
            .collect()
    }

    fn fragments<'a>(&self, candidates: &'a [Candidate<'a>]) -> Vec<AssemblyFragment<'a>> {
        self.parts
            .iter()
            .filter_map(|part| {
                let candidate = candidates
                    .iter()
                    .find(|candidate| candidate.doc == part.doc)?;

                Some(AssemblyFragment {
                    sequence: candidate.sequence,
                    orientation: part.orientation,
                })
            })
            .collect()
    }

    fn sources(&self, candidates: &[Candidate<'_>]) -> Vec<Option<PathBuf>> {
        self.parts
            .iter()
            .map(|part| {
                candidates
                    .iter()
                    .find(|candidate| candidate.doc == part.doc)
                    .and_then(|candidate| candidate.source.clone())
            })
            .collect()
    }

    fn assemble(&self, candidates: &[Candidate<'_>]) -> Result<Assembly, AssemblyError> {
        let fragments = self.fragments(candidates);

        if fragments.len() < 2 {
            return Err(AssemblyError::TooFewFragments);
        }

        match self.mode {
            AssemblyMode::Automatic => overlap::assemble(&fragments, &self.options),

            AssemblyMode::Designed => overlap::assemble_designed(&fragments, self.designed_overlap),
        }
    }

    fn cached_assembly(
        &mut self,
        candidates: &[Candidate<'_>],
    ) -> Arc<Result<Assembly, AssemblyError>> {
        let key = AssemblyKey {
            parts: self
                .parts
                .iter()
                .filter_map(|part| {
                    let candidate = candidates
                        .iter()
                        .find(|candidate| candidate.doc == part.doc)?;

                    Some((
                        part.doc,
                        part.orientation,
                        candidate.revision,
                        candidate.sequence.residues.len(),
                        candidate.sequence.kind,
                        candidate.sequence.topology,
                    ))
                })
                .collect(),
            mode: self.mode,
            options: self.options.clone(),
            designed_overlap: self.designed_overlap,
            lang: crate::i18n::lang(),
        };

        if let Some((cached, result)) = &self.assembly_cache
            && *cached == key
        {
            return Arc::clone(result);
        }

        let result = Arc::new(self.assemble(candidates));
        self.assembly_cache = Some((key, Arc::clone(&result)));
        result
    }

    fn reaction(&self, candidates: &[Candidate<'_>]) -> TmParams {
        self.parts
            .iter()
            .find_map(|part| {
                candidates
                    .iter()
                    .find(|candidate| candidate.doc == part.doc)
                    .map(|candidate| candidate.reaction)
            })
            .unwrap_or_default()
    }
}

/// Nombre único para añadir un primer a un documento de entrada.
pub(crate) fn unique_primer_name(existing: &[Primer], base: &str) -> String {
    if !existing.iter().any(|primer| primer.name == base) {
        return base.to_owned();
    }

    let mut copy = 2;

    loop {
        let name = format!("{base} ({copy})");

        if !existing.iter().any(|primer| primer.name == name) {
            return name;
        }

        copy += 1;
    }
}

fn primer_choice_exists(candidates: &[Candidate<'_>], choice: PrimerChoice) -> bool {
    candidates
        .iter()
        .any(|candidate| candidate.doc == choice.doc && choice.index < candidate.primers.len())
}

fn primer_choice_label(candidates: &[Candidate<'_>], choice: PrimerChoice) -> Option<String> {
    let candidate = candidates
        .iter()
        .find(|candidate| candidate.doc == choice.doc)?;
    let primer = candidate.primers.get(choice.index)?;

    Some(format!(
        "{} · {} ({} nt)",
        candidate.sequence.name,
        primer.name,
        primer.binding_len(),
    ))
}

struct ResolvedExternal<'a> {
    document: &'a str,

    source: Option<&'a PathBuf>,

    primer: &'a Primer,
}

struct ResolvedExternalPair<'a> {
    forward: ResolvedExternal<'a>,

    reverse: ResolvedExternal<'a>,

    sites: ExternalPrimerSites,
}

fn resolve_external_pair<'a>(
    state: &AssemblyState,
    candidates: &'a [Candidate<'a>],
    product: &str,
) -> Result<Option<ResolvedExternalPair<'a>>, String> {
    match (state.forward_external, state.reverse_external) {
        (None, None) => Ok(None),

        (Some(_), None) | (None, Some(_)) => Err(tr!(
            "Select both a forward and a reverse primer, or neither.",
            "Selecciona primer directo e inverso, o ninguno."
        )
        .to_owned()),

        (Some(forward), Some(reverse)) => {
            let forward = resolve_primer(candidates, forward).ok_or_else(|| {
                tr!(
                    "The forward primer no longer exists.",
                    "El primer directo ya no existe."
                )
                .to_owned()
            })?;

            let reverse = resolve_primer(candidates, reverse).ok_or_else(|| {
                tr!(
                    "The reverse primer no longer exists.",
                    "El primer inverso ya no existe."
                )
                .to_owned()
            })?;

            let sites = assembly_primers::validate_external_primers(
                product,
                forward.primer,
                reverse.primer,
            )
            .map_err(|error| error.to_string())?;

            Ok(Some(ResolvedExternalPair {
                forward,
                reverse,
                sites,
            }))
        }
    }
}

fn resolve_primer<'a>(
    candidates: &'a [Candidate<'a>],
    choice: PrimerChoice,
) -> Option<ResolvedExternal<'a>> {
    let candidate = candidates
        .iter()
        .find(|candidate| candidate.doc == choice.doc)?;
    let primer = candidate.primers.get(choice.index)?;

    Some(ResolvedExternal {
        document: &candidate.sequence.name,
        source: candidate.source.as_ref(),
        primer,
    })
}

fn external_primer_selector(
    ui: &mut egui::Ui,
    id: &str,
    label: &str,
    candidates: &[Candidate<'_>],
    choice: &mut Option<PrimerChoice>,
) {
    ui.horizontal_wrapped(|ui| {
        ui.label(label);

        let selected = choice
            .as_ref()
            .and_then(|choice| primer_choice_label(candidates, *choice))
            .unwrap_or_else(|| tr!("No external primer", "Sin primer externo").to_owned());

        egui::ComboBox::from_id_salt(id)
            .selected_text(selected)
            .show_ui(ui, |ui| {
                if ui
                    .selectable_label(
                        choice.is_none(),
                        tr!("No external primer", "Sin primer externo"),
                    )
                    .clicked()
                {
                    *choice = None;
                }

                for candidate in candidates {
                    for (index, primer) in candidate.primers.iter().enumerate() {
                        let current = *choice
                            == Some(PrimerChoice {
                                doc: candidate.doc,
                                index,
                            });

                        let label = format!(
                            "{} · {} ({} nt)",
                            candidate.sequence.name,
                            primer.name,
                            primer.binding_len(),
                        );

                        if ui.selectable_label(current, label).clicked() {
                            *choice = Some(PrimerChoice {
                                doc: candidate.doc,
                                index,
                            });
                        }
                    }
                }
            });
    });
}

/// Producto listo para añadir como pestaña.
pub(crate) struct AssemblyOutput {
    pub name: String,

    pub data: DocumentData,
}

/// Primer interno que el usuario ha decidido añadir a un documento de entrada.
pub(crate) struct AssemblyPrimerAddition {
    pub doc: DocId,

    pub primer: Primer,
}

pub(crate) enum AssemblyAction {
    Create(Box<AssemblyOutput>),

    AddPrimer(AssemblyPrimerAddition),
}

/// Primer motivo que impide crear el documento, o `None` si se puede.
fn create_blocker<A, B>(
    parts: &[Part],
    result: &Result<A, AssemblyError>,
    external_pair: &Result<B, String>,
) -> Option<String> {
    if parts.len() < 2 {
        return Some(add_fragments_label().to_owned());
    }

    match (result, external_pair) {
        (Err(error), _) => Some(error.to_string()),
        (_, Err(error)) => Some(error.clone()),
        _ => None,
    }
}

pub(crate) fn show(
    ctx: &egui::Context,
    candidates: &[Candidate<'_>],
    state: &mut AssemblyState,
) -> Option<AssemblyAction> {
    if !state.open {
        return None;
    }

    state.retain_candidates(candidates);

    let mut assembly_action = None;

    // The footer wraps its messages, so reserve the height it had last frame.
    let footer_id = modal_id().with("footer_height");
    let footer_height: f32 = ctx.data(|data| data.get_temp(footer_id)).unwrap_or(100.0);
    let max_height = (overlay::body_max_height(ctx) - footer_height).max(80.0);
    let width = overlay::dialog_width(ctx, 680.0);

    let enter = window_frame::enter_is_free(ctx);

    let response = WindowFrame::show_modal(ctx, modal_id(), default_name(), width, |ui| {
        let (result, external_pair) = egui::ScrollArea::both()
            .id_salt("assembly_modal_scroll")
            .max_height(max_height)
            .auto_shrink([false, true])
            .show(ui, |ui| {
                ui.set_width(width);
                    ui.add_space(spacing::SP_SM);

                    section_header(ui, tr!("Overlap extension PCR", "PCR por extensión de solapamiento"));
                    ui.add_space(spacing::SP_XS);

                    ui.label(RichText::new(
                        tr!("Select whole documents, in the order in which they will overlap. Each fragment can be reversed.", "Selecciona documentos completos, en el orden en que se solaparán. Cada fragmento puede invertirse.")
                    ).size(13.0).color(palette(ui).fg_muted));

                    divider(ui, None);

                    section_header(ui, tr!("Available fragments", "Fragmentos disponibles"));

                    if candidates.is_empty() {
                        ui.label(RichText::new(tr!("No sequence documents are open.", "No hay documentos de secuencia abiertos."))
                            .size(13.0).color(palette(ui).fg_muted));
                    } else {
                        for candidate in candidates {
                            let mut selected = state.is_selected(candidate.doc);

                            if ui
                                .checkbox(
                                    &mut selected,
                                    trf!(
                                        "{} ({} bp)", "{} ({} pb)",
                                        candidate.sequence.name,
                                        candidate.sequence.len(),
                                    ),
                                )
                                .changed()
                            {
                                if selected {
                                    state.add(candidate.doc);
                                } else {
                                    state.remove(candidate.doc);
                                }
                            }
                        }
                    }

                    divider(ui, None);

                    ui.horizontal(|ui| {
                        section_header(ui, tr!("Order and orientation", "Orden y orientación"));

                        if !state.parts.is_empty() {
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                if theme::text_button(ui, tr!("Clear selection", "Limpiar selección")).clicked() {
                                    state.clear();
                                }
                            });
                        }
                    });

                    enum PartAction {
                        Up(usize),
                        Down(usize),
                        Toggle(usize),
                        Remove(usize),
                    }

                    let mut part_action = None;

                    if state.parts.is_empty() {
                        ui.label(RichText::new(add_fragments_label())
                            .size(13.0).color(palette(ui).fg_muted));
                    } else {
                        let count = state.parts.len();
                        let drag = egui_dnd::dnd(ui, modal_id().with("parts")).show(
                            state.parts.iter().map(|part| part.doc),
                            |ui, _, handle, item| {
                                let index = item.index;
                                let Some((part, candidate)) = state.parts.get(index).and_then(|part| {
                                    let candidate = candidates.iter().find(|candidate| candidate.doc == part.doc)?;
                                    Some((part, candidate))
                                }) else {
                                    return;
                                };

                                ui.horizontal(|ui| {
                                    handle.ui(ui, |ui| {
                                        let label = tr!("Drag to reorder", "Arrastrar para reordenar");
                                        ui.add(
                                            egui::Image::new(icons::grip())
                                                .fit_to_exact_size(egui::Vec2::splat(spacing::SP_LG))
                                                .tint(palette(ui).fg_muted)
                                                .alt_text(label),
                                        )
                                        .on_hover_text(label);
                                    });
                                    ui.label(RichText::new(format!("{}.", index + 1)).size(13.0).color(palette(ui).fg_muted));

                                    ui.label(RichText::new(trf!(
                                        "{} ({} bp)", "{} ({} pb)",
                                        candidate.sequence.name,
                                        candidate.sequence.len(),
                                    )).size(13.0).color(palette(ui).fg));

                                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                        ui.spacing_mut().item_spacing.x = spacing::SP_XS;

                                        let remove = theme::text_button(ui, "×").on_hover_text(tr!("Remove", "Quitar"));
                                        remove.widget_info(|| {
                                            egui::WidgetInfo::labeled(
                                                egui::Role::Button,
                                                true,
                                                tr!("Remove fragment", "Quitar fragmento"),
                                            )
                                        });
                                        if remove.clicked() {
                                            part_action = Some(PartAction::Remove(index));
                                        }

                                        if ui
                                            .add_enabled(index + 1 < count, egui::Button::new("↓"))
                                            .on_hover_text(tr!("Move down", "Bajar"))
                                            .clicked()
                                        {
                                            part_action = Some(PartAction::Down(index));
                                        }

                                        if ui
                                            .add_enabled(index > 0, egui::Button::new("↑"))
                                            .on_hover_text(tr!("Move up", "Subir"))
                                            .clicked()
                                        {
                                            part_action = Some(PartAction::Up(index));
                                        }

                                        if theme::text_button(ui, part.orientation.label()).on_hover_text(tr!("Change orientation", "Cambiar orientación")).clicked() {
                                            part_action = Some(PartAction::Toggle(index));
                                        }
                                    });
                                });
                            },
                        );

                        if let Some(update) = drag.final_update() {
                            state.move_to(update.from, update.to);
                        }
                    }

                    match part_action {
                        Some(PartAction::Up(index)) => state.move_up(index),
                        Some(PartAction::Down(index)) => state.move_down(index),
                        Some(PartAction::Toggle(index)) => state.toggle_orientation(index),
                        Some(PartAction::Remove(index)) => state.remove_index(index),
                        None => {}
                    }

                    divider(ui, None);

                    section_header(ui, tr!("Junction method", "Método de unión"));

                    let mode_before = state.mode;

                    ui.horizontal_wrapped(|ui| {
                        ui.selectable_value(&mut state.mode, AssemblyMode::Automatic, tr!("Automatic", "Automática"));
                        ui.selectable_value(&mut state.mode, AssemblyMode::Designed, designed_label());
                    });

                    if state.mode != mode_before {
                        state.invalidate_internal_primers();
                    }

                    match state.mode {
                        AssemblyMode::Automatic => {
                            let mut overlap_changed = false;

                            section_header(ui, tr!("Product topology", "Topología del producto"));
                            ui.horizontal_wrapped(|ui| {
                                ui.selectable_value(&mut state.options.circular, false, tr!("Linear", "Lineal"));
                                ui.selectable_value(&mut state.options.circular, true, tr!("Circular", "Circular"));
                            });
                            if state.options.circular {
                                ui.label(RichText::new(tr!("The last fragment must overlap the first.", "El último fragmento debe solapar con el primero.")).size(12.0).color(palette(ui).fg_muted));
                            }

                            section_header(ui, tr!("Homology method", "Método de homología"));
                            let method_before = state.options.method;
                            ui.horizontal_wrapped(|ui| {
                                for method in HomologyMethod::ALL {
                                    ui.selectable_value(&mut state.options.method, method, method.label());
                                }
                            });
                            if state.options.method != method_before {
                                state.options.min_overlap = state.options.method.min_overlap();
                                overlap_changed = true;
                            }
                            ui.label(RichText::new(state.options.method.advice()).size(12.0).color(palette(ui).fg_muted));
                            ui.label(RichText::new(tr!("Only the recommended overlap length and Tm advice differ between methods; the chemistry is not simulated.", "Entre métodos solo cambian la longitud de solapamiento recomendada y el consejo de Tm; la química no se simula.")).size(12.0).color(palette(ui).fg_subtle));

                            form_grid(ui, |ui| {
                                ui.label(RichText::new(tr!("Minimum overlap (bp):", "Solapamiento mínimo (pb):")).size(13.0).color(palette(ui).fg_muted));
                                overlap_changed |= ui
                                    .add(
                                        egui::DragValue::new(&mut state.options.min_overlap)
                                            .range(1..=1_000)
                                            .speed(0.2),
                                    )
                                    .changed();
                                ui.end_row();

                                ui.label(RichText::new(tr!("Maximum overlap (bp):", "Solapamiento máximo (pb):")).size(13.0).color(palette(ui).fg_muted));
                                overlap_changed |= ui
                                    .add(
                                        egui::DragValue::new(&mut state.options.max_overlap)
                                            .range(1..=10_000)
                                            .speed(0.2),
                                    )
                                    .changed();
                                ui.end_row();
                            });

                            if state.options.max_overlap < state.options.min_overlap {
                                state.options.max_overlap = state.options.min_overlap;
                                overlap_changed = true;
                            }

                            if overlap_changed {
                                state.invalidate_internal_primers();
                            }
                        }

                        AssemblyMode::Designed => {
                            let mut overlap_changed = false;

                            form_grid(ui, |ui| {
                                ui.label(RichText::new(tr!("Homology from the left end:", "Homología desde el extremo izquierdo:")).size(13.0).color(palette(ui).fg_muted));
                                overlap_changed |= ui
                                    .add(
                                        egui::DragValue::new(&mut state.designed_overlap)
                                            .range(1..=100)
                                            .speed(0.2),
                                    )
                                    .changed();
                                ui.end_row();
                            });

                            ui.label(RichText::new(tr!("bp", "pb")).size(13.0).color(palette(ui).fg_subtle));

                            state.options.circular = false;
                            ui.label(RichText::new(tr!("Designed junctions produce a linear product.", "Las uniones diseñadas producen un producto lineal.")).size(12.0).color(palette(ui).fg_muted));

                            ui.label(RichText::new(
                                tr!("The 3′ end of each left fragment is added as a tail to the right fragment's forward primer. The right fragment does not need to overlap.", "El extremo 3′ de cada fragmento izquierdo se añade como cola al primer directo del derecho. El derecho no necesita solapar.")
                            ).size(12.0).color(palette(ui).fg_muted));

                            if overlap_changed {
                                state.invalidate_internal_primers();
                            }
                        }
                    }

                    let result = state.cached_assembly(candidates);

                    divider(ui, None);

                    section_header(ui, tr!("Assembly result", "Resultado del ensamblaje"));

                    match &*result {
                        Ok(assembly) => {
                            let topology = if assembly.circular { Topology::Circular } else { Topology::Linear };
                            ui.label(RichText::new(trn!(assembly.features.len(), "Product: {} bp ({}) · {} annotation", "Product: {} bp ({}) · {} annotations", "Producto: {} pb ({}) · {} anotación", "Producto: {} pb ({}) · {} anotaciones", assembly.len(), topology.label(), assembly.features.len())).size(13.0).color(palette(ui).fg));

                            ui.add_space(spacing::SP_SM);

                            egui::Grid::new("assembly_junctions")
                                .striped(true)
                                .spacing([spacing::SP_MD, spacing::SP_SM])
                                .show(ui, |ui| {
                                    for title in [tr!("Junction", "Unión"), tr!("Type", "Tipo"), tr!("Overlap", "Solapamiento"), tr!("In the product", "En el producto")] {
                                        ui.label(
                                            RichText::new(title)
                                                .family(crate::ui::fonts::bold())
                                                .size(12.0)
                                                .color(palette(ui).fg),
                                        );
                                    }

                                    ui.end_row();

                                    for junction in &assembly.junctions {
                                        let left = state
                                            .parts
                                            .get(junction.left)
                                            .and_then(|part| {
                                                candidates
                                                    .iter()
                                                    .find(|candidate| candidate.doc == part.doc)
                                            })
                                            .map(|candidate| candidate.sequence.name.as_str())
                                            .unwrap_or("?");

                                        let right = state
                                            .parts
                                            .get(junction.right)
                                            .and_then(|part| {
                                                candidates
                                                    .iter()
                                                    .find(|candidate| candidate.doc == part.doc)
                                            })
                                            .map(|candidate| candidate.sequence.name.as_str())
                                            .unwrap_or("?");

                                        ui.monospace(format!("{left} → {right}"));
                                        ui.monospace(junction.kind.label());

                                        let overlap = assembly
                                            .residues
                                            .get(junction.product_start..junction.product_end)
                                            .unwrap_or("");

                                        ui.monospace(trf!(
                                            "{} bp · {}", "{} pb · {}",
                                            junction.overlap_len, overlap
                                        ));

                                        ui.monospace(format!(
                                            "{}–{}",
                                            junction.product_start + 1,
                                            junction.product_end,
                                        ));

                                        let range = state.options.method.overlap_range();
                                        if state.mode == AssemblyMode::Automatic
                                            && !range.contains(&junction.overlap_len)
                                        {
                                            let warning = palette(ui).warning;
                                            ui.colored_label(warning, trf!(
                                                "{} bp is outside the {}–{} bp recommended for {}",
                                                "{} pb está fuera de las {}–{} pb recomendadas para {}",
                                                junction.overlap_len, range.start(), range.end(), state.options.method.label()
                                            ));
                                        }

                                        ui.end_row();
                                    }
                                });
                        }

                        Err(AssemblyError::TooFewFragments) => {
                            ui.label(RichText::new(tr!("Select at least two fragments to calculate the junctions.", "Selecciona al menos dos fragmentos para calcular las uniones."))
                                .size(13.0).color(palette(ui).fg_muted));
                        }

                        Err(error) => {
                            let p = palette(ui);
                            ui.colored_label(p.danger, error.to_string());
                        }
                    }

                    divider(ui, None);

                    if !state.options.circular {
                    section_header(ui, tr!("External primers (optional)", "Primers externos (opcional)"));

                    ui.label(RichText::new(
                        tr!("Choose saved primers that flank the product. They are checked against its ends when the document is created.", "Elige primers guardados que flanqueen el producto. Se validan contra sus extremos al crear el documento.")
                    ).size(12.0).color(palette(ui).fg_muted));

                    if candidates
                        .iter()
                        .all(|candidate| candidate.primers.is_empty())
                    {
                        ui.label(RichText::new(tr!("The input documents have no saved primers.", "Los documentos de entrada no tienen primers guardados."))
                            .size(13.0).color(palette(ui).fg_muted));
                    } else {
                        let mut forward_choice = state.forward_external;
                        let mut reverse_choice = state.reverse_external;

                        external_primer_selector(
                            ui,
                            "assembly_external_forward",
                            tr!("Forward:", "Directo:"),
                            candidates,
                            &mut forward_choice,
                        );

                        external_primer_selector(
                            ui,
                            "assembly_external_reverse",
                            tr!("Reverse:", "Inverso:"),
                            candidates,
                            &mut reverse_choice,
                        );

                        state.forward_external = forward_choice;
                        state.reverse_external = reverse_choice;

                        for (label, choice) in
                            [(tr!("Forward", "Directo"), forward_choice), (tr!("Reverse", "Inverso"), reverse_choice)]
                        {
                            let Some(primer) =
                                choice.and_then(|choice| resolve_primer(candidates, choice))
                            else {
                                continue;
                            };

                            ui.horizontal_wrapped(|ui| {
                            ui.label(RichText::new(format!("{label}:")).size(13.0).color(palette(ui).fg_muted));
                            ui.monospace(&primer.primer.sequence);

                            if primer.primer.tail_len > 0 {
                                ui.label(RichText::new(trf!("tail {} nt", "cola {} nt", primer.primer.tail_len)).size(12.0).color(palette(ui).fg_muted));
                            }

                            ui.label(RichText::new(trf!("document “{}”", "documento «{}»", primer.document)).size(12.0).color(palette(ui).fg_subtle));
                        });
                    }
                }
                }

                let external_pair = match &*result {
                    // A circular product has no ends; stored choices stay for a return to linear.
                    Ok(_) if state.options.circular => Ok(None),
                    Ok(assembly) => resolve_external_pair(state, candidates, &assembly.residues),

                    Err(_) => Ok(None),
                };

                if let Err(error) = &external_pair {
                    let p = palette(ui);
                    ui.colored_label(p.danger, error);
                }

                divider(ui, None);

                section_header(ui, tr!("Internal primers", "Primers internos"));

                ui.label(RichText::new(match state.mode {
                    AssemblyMode::Automatic => {
                        tr!("The right fragment's forward primer carries the overlap as a 5′ tail; the left fragment's reverse primer carries its reverse complement.", "El primer directo del fragmento derecho lleva el solapamiento como cola 5′; el primer inverso del izquierdo lleva su reverso complementario.")
                    }

                    AssemblyMode::Designed => {
                        tr!("Only the right fragment's forward primer is designed: the left fragment already ends in the homology and needs no tail.", "Solo se diseña el primer directo del fragmento derecho: el izquierdo ya termina en la homología y no necesita una cola.")
                    }
                }).size(12.0).color(palette(ui).fg_muted));

                if let Some(error) = &state.internal_error {
                    let p = palette(ui);
                    ui.colored_label(p.danger, error);
                }

                if state.internal_primers.is_empty() {
                    ui.add_space(spacing::SP_SM);
                    if ui.button(tr!("Design internal primers", "Diseñar primers internos")).clicked()
                        && let Ok(assembly) = &*result {
                            let fragments = state.fragments(candidates);
                            let reaction = state.reaction(candidates);

                            match assembly_primers::design_internal_primers(
                                &fragments,
                                assembly,
                                &reaction,
                                &crate::ui::settings::current().primer_design,
                            ) {
                                Ok(primers) => {
                                    state.internal_primers = primers;
                                    state.internal_for = state.part_revisions(candidates);
                                    state.internal_error = None;
                                }

                                Err(error) => {
                                    state.internal_primers.clear();
                                    state.internal_error = Some(error);
                                }
                            }
                        }
                } else {
                    ui.add_space(spacing::SP_SM);
                    egui::Grid::new("assembly_internal_primers")
                        .striped(true)
                        .spacing([spacing::SP_MD, spacing::SP_SM])
                        .show(ui, |ui| {
                            for title in [tr!("Junction", "Unión"), "Primer", tr!("Sequence", "Secuencia"), "Tm / GC", ""] {
                                ui.label(
                                            RichText::new(title)
                                                .family(crate::ui::fonts::bold())
                                                .size(12.0)
                                                .color(palette(ui).fg),
                                        );
                            }

                            ui.end_row();

                            for internal in &state.internal_primers {
                                let fragment_name = state
                                    .parts
                                    .get(internal.fragment_index)
                                    .and_then(|part| {
                                        candidates
                                            .iter()
                                            .find(|candidate| candidate.doc == part.doc)
                                    })
                                    .map(|candidate| candidate.sequence.name.as_str())
                                    .unwrap_or("?");

                                ui.monospace(format!(
                                    "{} · {} · j{}",
                                    fragment_name,
                                    internal.side.label(),
                                    internal.junction + 1,
                                ));

                                ui.monospace(&internal.primer.name);

                                ui.horizontal(|ui| {
                                    ui.monospace(&internal.primer.sequence);
                                    ui.label(RichText::new(trf!(
                                        "tail {} nt · binding region {} nt · overlap {}",
                                        "cola {} nt · región de unión {} nt · solapamiento {}",
                                        internal.primer.tail_len,
                                        internal.binding_len,
                                        internal.overlap,
                                    )).size(12.0).color(palette(ui).fg_muted));
                                });

                                ui.monospace(format!(
                                    "{:.1} °C · {:.1} %",
                                    internal.tm, internal.gc
                                ));

                                if ui.button(tr!("Add to document", "Añadir a documento")).clicked()
                                    && let Some(part) = state.parts.get(internal.fragment_index) {
                                        assembly_action = Some(AssemblyAction::AddPrimer(
                                            AssemblyPrimerAddition {
                                                doc: part.doc,
                                                primer: internal.primer.clone(),
                                            },
                                        ));
                                    }

                                ui.end_row();
                            }
                        });

                        ui.add_space(spacing::SP_SM);
                        if layout::text_action(ui, tr!("Design again", "Volver a diseñar")) {
                            state.invalidate_internal_primers();
                        }
                    }

                (result, external_pair)
            })
            .inner; // end scroll area

        let footer_top = ui.cursor().top();

        divider(ui, None);

        // Product name + actions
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

        let blocker = create_blocker(&state.parts, &*result, &external_pair);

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

        let create_clicked = create_clicked || (enter && blocker.is_none());

        if create_clicked {
            state.create_error = None;
        }

        if create_clicked
            && blocker.is_none()
            && let (Ok(assembly), Ok(external)) = (&*result, &external_pair)
        {
            let fragments = state.fragments(candidates);
            let sources = state.sources(candidates);

            let (external_provenance, external_primers) = match external {
                Some(pair) => {
                    let external = OverlapExternalPrimers {
                        forward: OverlapExternalPrimerRef::new(
                            pair.forward.primer,
                            pair.forward.document.to_owned(),
                            pair.forward.source.cloned(),
                            pair.sites.forward.start,
                            pair.sites.forward.direction,
                        ),

                        reverse: OverlapExternalPrimerRef::new(
                            pair.reverse.primer,
                            pair.reverse.document.to_owned(),
                            pair.reverse.source.cloned(),
                            pair.sites.reverse.start,
                            pair.sites.reverse.direction,
                        ),
                    };

                    (
                        Some(external),
                        vec![pair.forward.primer.clone(), pair.reverse.primer.clone()],
                    )
                }

                None => (None, Vec::new()),
            };

            let provenance_options = match state.mode {
                AssemblyMode::Automatic => state.options.clone(),

                AssemblyMode::Designed => AssemblyOptions {
                    min_overlap: state.designed_overlap,
                    max_overlap: state.designed_overlap,
                    ..Default::default()
                },
            };

            match OverlapProvenance::from_assembly(
                &fragments,
                &sources,
                assembly,
                &provenance_options,
            ) {
                Ok(mut provenance) => {
                    provenance.external_primers = external_provenance;

                    let name = if state.name.trim().is_empty() {
                        default_name().to_owned()
                    } else {
                        state.name.trim().to_owned()
                    };

                    assembly_action = Some(AssemblyAction::Create(Box::new(AssemblyOutput {
                        name: name.clone(),

                        data: product_document(assembly, provenance, external_primers, name),
                    })));
                }

                Err(error) => state.create_error = Some(error),
            }
        }

        if cancel_clicked {
            state.open = false;
        }

        let height = ui.cursor().top() - footer_top;
        if height != footer_height {
            ui.data_mut(|data| data.insert_temp(footer_id, height));
            ui.ctx().request_repaint();
        }
    }); // end modal

    if matches!(assembly_action, Some(AssemblyAction::Create(_))) || response.close_requested {
        state.open = false;
    }

    assembly_action
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::analysis::primer_design::DesignOptions;
    use egui_kittest::kittest::{NodeT, Queryable};

    fn dna(name: &str, residues: &str) -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = name.to_owned();
        sequence.residues = residues.to_owned();

        sequence
    }

    fn candidates<'a>(left: &'a Sequence, right: &'a Sequence) -> Vec<Candidate<'a>> {
        vec![
            Candidate {
                doc: DocId(0),
                sequence: left,
                source: Some(PathBuf::from("/tmp/left.gb")),
                primers: &[],
                reaction: TmParams::default(),
                revision: 0,
            },
            Candidate {
                doc: DocId(1),
                sequence: right,
                source: None,
                primers: &[],
                reaction: TmParams::default(),
                revision: 0,
            },
        ]
    }

    #[test]
    fn assembly_is_reused_until_a_part_changes() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "TTTTAAAA");
        let mut candidates = candidates(&left, &right);
        let mut state = AssemblyState {
            mode: AssemblyMode::Designed,
            designed_overlap: 4,
            ..AssemblyState::default()
        };
        state.add(DocId(0));
        state.add(DocId(1));

        let first = state.cached_assembly(&candidates);
        assert!(Arc::ptr_eq(&first, &state.cached_assembly(&candidates)));

        candidates[0].revision = 1;
        assert!(!Arc::ptr_eq(&first, &state.cached_assembly(&candidates)));
    }

    #[test]
    fn designed_mode_assembles_fragments_without_an_existing_overlap() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "TTTTAAAA");
        let candidates = candidates(&left, &right);

        let mut state = AssemblyState {
            mode: AssemblyMode::Designed,
            designed_overlap: 4,
            ..AssemblyState::default()
        };

        state.open();
        state.add(DocId(0));
        state.add(DocId(1));

        let assembly = state.assemble(&candidates).expect("designed assembly");

        assert_eq!(assembly.residues, "AAAACCCCGGGGTTTTAAAA");
        assert_eq!(assembly.junctions.len(), 1);
        assert_eq!(
            assembly.junctions[0].kind,
            crate::analysis::overlap::JunctionKind::Designed,
        );

        let fragments = state.fragments(&candidates);
        let primers = assembly_primers::design_internal_primers(
            &fragments,
            &assembly,
            &TmParams::default(),
            &DesignOptions {
                min_len: 4,
                max_len: 4,
                preferred_len: 4,
                min_tm: -200.0,
                max_tm: 200.0,
                preferred_tm: 0.0,
                max_tm_difference: 200.0,
                min_gc: 0.0,
                max_gc: 100.0,
                min_product: 1,
                max_product: 10_000,
                flank: 10,
                max_results: 10,
            },
        )
        .expect("designed internal primers");

        assert_eq!(primers.len(), 1);
        assert_eq!(primers[0].binding_start, 0);
        assert_eq!(primers[0].primer.sequence, "GGGGTTTT");

        state.internal_primers = primers;
        state.internal_for = state.part_revisions(&candidates);
        state.internal_error = Some("stale".to_owned());
        state.invalidate_internal_primers();

        assert!(state.internal_primers.is_empty());
        assert!(state.internal_error.is_none());

        state.mode = AssemblyMode::Automatic;

        assert!(state.assemble(&candidates).is_err());
    }

    #[test]
    fn selection_order_orientation_and_pruning_are_consistent() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");
        let candidates = candidates(&left, &right);

        let mut state = AssemblyState::default();

        state.open();
        state.add(DocId(0));
        state.add(DocId(1));
        state.add(DocId(0));

        assert_eq!(state.parts.len(), 2);
        assert_eq!(state.parts[0].doc, DocId(0));

        state.move_down(0);
        assert_eq!(state.parts[0].doc, DocId(1));
        assert_eq!(state.parts[1].doc, DocId(0));

        state.toggle_orientation(0);
        assert_eq!(state.parts[0].orientation, Orientation::Reverse);

        state.remove_index(0);
        assert_eq!(state.parts.len(), 1);

        state.clear();
        state.add(DocId(0));
        state.add(DocId(1));
        state.retain_candidates(&candidates[..1]);

        assert_eq!(state.parts.len(), 1);
        assert_eq!(state.parts[0].doc, DocId(0));
    }

    #[test]
    fn modal_keeps_a_stable_area_across_frames() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");
        let candidates = candidates(&left, &right);

        let mut state = AssemblyState::default();

        state.options.min_overlap = 4;
        state.options.max_overlap = 12;

        state.open();
        state.add(DocId(0));
        state.add(DocId(1));

        let context = egui::Context::default();

        for frame_index in 0..4 {
            let mut frame = context.run_ui(egui::RawInput::default(), |context| {
                let output = show(context, &candidates, &mut state);

                assert!(output.is_none());
            });

            frame.textures_delta.clear();

            assert!(state.open);
            assert!(
                context
                    .memory(|memory| memory.area_rect(modal_id()))
                    .is_some(),
                "el modal perdió su área estable en el frame {frame_index}",
            );

            // Cambia el contenido para que la prueba no dependa de un layout fijo.
            if frame_index == 1 {
                state.toggle_orientation(1);
                state.name.push(' ');
            }
        }
    }

    #[test]
    fn modal_scrolls_with_many_fragments() {
        let sequences: Vec<Sequence> = (0..30)
            .map(|index| dna(&format!("Fragment {index}"), "AAAACCCCGGGG"))
            .collect();

        let candidates: Vec<Candidate<'_>> = sequences
            .iter()
            .enumerate()
            .map(|(index, sequence)| Candidate {
                doc: DocId(index as u64),
                sequence,
                source: None,
                primers: &[],
                reaction: TmParams::default(),
                revision: 0,
            })
            .collect();

        let mut state = AssemblyState::default();

        state.open();

        for candidate in &candidates {
            state.add(candidate.doc);
        }

        let context = egui::Context::default();

        let input = || egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(900.0, 600.0),
            )),

            ..Default::default()
        };

        for _ in 0..3 {
            let mut frame = context.run_ui(input(), |context| {
                assert!(show(context, &candidates, &mut state).is_none());
            });

            frame.textures_delta.clear();
        }

        assert!(state.open);

        let content_height = context.content_rect().height();
        let max_content_height = (content_height - 96.0).max(240.0);
        let modal_height = context
            .memory(|memory| memory.area_rect(modal_id()))
            .expect("modal area")
            .height();

        assert!(modal_height > 100.0);
        assert!(
            modal_height <= max_content_height + 80.0,
            "el modal no limitó su altura: {modal_height} > {max_content_height}",
        );
        assert!(
            modal_height < content_height,
            "el modal debería quedar dentro del viewport con scroll: {modal_height} >= {content_height}",
        );
    }

    #[test]
    fn external_primers_are_validated_and_pruned_with_their_documents() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");

        let forward = Primer {
            name: "F".to_owned(),
            sequence: "AAAACCCC".to_owned(),
            tail_len: 0,
            color: None,
        };

        let reverse = Primer {
            name: "R".to_owned(),
            sequence: "TTTTAAAA".to_owned(),
            tail_len: 0,
            color: None,
        };

        let left_primers = [forward];
        let right_primers = [reverse];

        let candidates = vec![
            Candidate {
                doc: DocId(0),
                sequence: &left,
                source: None,
                primers: &left_primers,
                reaction: TmParams::default(),
                revision: 0,
            },
            Candidate {
                doc: DocId(1),
                sequence: &right,
                source: None,
                primers: &right_primers,
                reaction: TmParams::default(),
                revision: 0,
            },
        ];

        let mut state = AssemblyState::default();

        state.options.min_overlap = 4;
        state.options.max_overlap = 4;
        state.open();
        state.add(DocId(0));
        state.add(DocId(1));

        state.forward_external = Some(PrimerChoice {
            doc: DocId(0),
            index: 0,
        });
        state.reverse_external = Some(PrimerChoice {
            doc: DocId(1),
            index: 0,
        });

        let assembly = state.assemble(&candidates).expect("assembly");
        let pair = resolve_external_pair(&state, &candidates, &assembly.residues)
            .expect("valid external primers")
            .expect("selected pair");

        assert_eq!(pair.sites.forward.start, 0);
        assert_eq!(pair.sites.reverse.start, 12);
        assert_eq!(pair.forward.primer.name, "F");
        assert_eq!(pair.reverse.primer.name, "R");

        state.reverse_external = None;

        assert!(resolve_external_pair(&state, &candidates, &assembly.residues).is_err());

        state.reverse_external = Some(PrimerChoice {
            doc: DocId(1),
            index: 0,
        });
        state.retain_candidates(&candidates[..1]);

        assert!(state.reverse_external.is_none());
    }

    #[test]
    fn primer_names_get_a_unique_suffix_in_the_source_document() {
        let existing = [Primer {
            name: "Left_R_j1".to_owned(),
            sequence: "AAAA".to_owned(),
            tail_len: 0,
            color: None,
        }];

        assert_eq!(unique_primer_name(&existing, "Left_R_j1"), "Left_R_j1 (2)",);

        assert_eq!(unique_primer_name(&existing, "Other"), "Other");
    }

    #[test]
    fn modal_renders_the_external_and_internal_primer_sections() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");

        let forward = Primer {
            name: "F".to_owned(),
            sequence: "AAAACCCC".to_owned(),
            tail_len: 0,
            color: None,
        };

        let reverse = Primer {
            name: "R".to_owned(),
            sequence: "TTTTAAAA".to_owned(),
            tail_len: 0,
            color: None,
        };

        let left_primers = [forward];
        let right_primers = [reverse];

        let candidates = vec![
            Candidate {
                doc: DocId(0),
                sequence: &left,
                source: None,
                primers: &left_primers,
                reaction: TmParams::default(),
                revision: 0,
            },
            Candidate {
                doc: DocId(1),
                sequence: &right,
                source: None,
                primers: &right_primers,
                reaction: TmParams::default(),
                revision: 0,
            },
        ];

        let mut state = AssemblyState::default();

        state.options.min_overlap = 4;
        state.options.max_overlap = 4;
        state.open();
        state.add(DocId(0));
        state.add(DocId(1));

        state.forward_external = Some(PrimerChoice {
            doc: DocId(0),
            index: 0,
        });
        state.reverse_external = Some(PrimerChoice {
            doc: DocId(1),
            index: 0,
        });

        let assembly = state.assemble(&candidates).expect("assembly");
        let fragments = state.fragments(&candidates);
        let design_options = DesignOptions {
            min_len: 4,
            max_len: 4,
            preferred_len: 4,
            min_tm: -200.0,
            max_tm: 200.0,
            preferred_tm: 0.0,
            max_tm_difference: 200.0,
            min_gc: 0.0,
            max_gc: 100.0,
            min_product: 1,
            max_product: 10_000,
            flank: 10,
            max_results: 10,
        };

        state.internal_primers = assembly_primers::design_internal_primers(
            &fragments,
            &assembly,
            &TmParams::default(),
            &design_options,
        )
        .expect("internal primers");
        state.internal_for = state.part_revisions(&candidates);

        let context = egui::Context::default();
        let mut output = None;

        let mut frame = context.run_ui(egui::RawInput::default(), |context| {
            output = show(context, &candidates, &mut state);
        });

        frame.textures_delta.clear();

        assert!(output.is_none());
        assert!(state.open);
        assert_eq!(state.internal_primers.len(), 2);
    }

    #[test]
    fn modal_renders_designed_mode_without_an_existing_overlap() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "TTTTAAAA");
        let candidates = candidates(&left, &right);

        let mut state = AssemblyState {
            mode: AssemblyMode::Designed,
            designed_overlap: 4,
            ..AssemblyState::default()
        };

        state.open();
        state.add(DocId(0));
        state.add(DocId(1));

        let assembly = state.assemble(&candidates).expect("designed assembly");
        let fragments = state.fragments(&candidates);

        state.internal_primers = assembly_primers::design_internal_primers(
            &fragments,
            &assembly,
            &TmParams::default(),
            &DesignOptions {
                min_len: 4,
                max_len: 4,
                preferred_len: 4,
                min_tm: -200.0,
                max_tm: 200.0,
                preferred_tm: 0.0,
                max_tm_difference: 200.0,
                min_gc: 0.0,
                max_gc: 100.0,
                min_product: 1,
                max_product: 10_000,
                flank: 10,
                max_results: 10,
            },
        )
        .expect("designed internal primers");
        state.internal_for = state.part_revisions(&candidates);

        let context = egui::Context::default();
        let mut output = None;

        let mut frame = context.run_ui(egui::RawInput::default(), |context| {
            output = show(context, &candidates, &mut state);
        });

        frame.textures_delta.clear();

        assert!(output.is_none());
        assert!(state.open);
        assert_eq!(state.internal_primers.len(), 1);
    }

    fn designed_internal_primers(candidates: &[Candidate<'_>]) -> AssemblyState {
        let mut state = AssemblyState {
            mode: AssemblyMode::Designed,
            designed_overlap: 4,
            ..AssemblyState::default()
        };
        state.add(DocId(0));
        state.add(DocId(1));

        let assembly = state.assemble(candidates).expect("designed assembly");
        state.internal_primers = assembly_primers::design_internal_primers(
            &state.fragments(candidates),
            &assembly,
            &TmParams::default(),
            &DesignOptions {
                min_len: 4,
                max_len: 4,
                preferred_len: 4,
                min_tm: -200.0,
                max_tm: 200.0,
                max_tm_difference: 200.0,
                min_gc: 0.0,
                max_gc: 100.0,
                ..DesignOptions::default()
            },
        )
        .expect("designed internal primers");
        state.internal_for = state.part_revisions(candidates);
        state
    }

    #[test]
    fn editing_a_source_discards_the_internal_primers() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "TTTTAAAA");
        let mut candidates = candidates(&left, &right);
        let mut state = designed_internal_primers(&candidates);

        candidates[0].revision = 1;
        candidates[1].revision = 1;
        state.retain_candidates(&candidates);

        assert!(state.internal_primers.is_empty());
    }

    #[test]
    fn unchanged_sources_keep_the_internal_primers() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "TTTTAAAA");
        let candidates = candidates(&left, &right);
        let mut state = designed_internal_primers(&candidates);

        state.retain_candidates(&candidates);

        assert!(!state.internal_primers.is_empty());
    }

    #[test]
    fn create_blocker_reports_the_first_reason() {
        let part = Part {
            doc: DocId(0),
            orientation: Orientation::Forward,
        };
        let two = [part, part];
        let ok: Result<(), AssemblyError> = Ok(());
        let failed: Result<(), AssemblyError> = Err(AssemblyError::TooFewFragments);
        let no_pair: Result<(), String> = Ok(());
        let bad_pair: Result<(), String> = Err("primer".to_owned());

        assert_eq!(
            create_blocker(&two[..1], &failed, &bad_pair).as_deref(),
            Some(add_fragments_label()),
        );
        assert_eq!(
            create_blocker(&two, &failed, &bad_pair),
            Some(AssemblyError::TooFewFragments.to_string()),
        );
        assert_eq!(
            create_blocker(&two, &ok, &bad_pair).as_deref(),
            Some("primer"),
        );
        assert_eq!(create_blocker(&two, &ok, &no_pair), None);
    }

    fn harness<'a>(
        candidates: &'a [Candidate<'a>],
        state: AssemblyState,
    ) -> egui_kittest::Harness<'a, AssemblyState> {
        egui_kittest::Harness::builder()
            .with_size(egui::vec2(900.0, 600.0))
            .with_context_setup(|ctx| {
                crate::ui::fonts::setup(ctx);
                egui_extras::install_image_loaders(ctx);
            })
            .with_accessibility_check(false)
            .build_ui_state(
                move |ui, state| {
                    show(ui.ctx(), candidates, state);
                },
                state,
            )
    }

    fn visible_text(output: &egui::FullOutput) -> String {
        fn collect(shape: &egui::epaint::Shape, parts: &mut Vec<String>) {
            match shape {
                egui::epaint::Shape::Text(text) => parts.push(text.galley.job.text.clone()),
                egui::epaint::Shape::Vec(shapes) => shapes.iter().for_each(|s| collect(s, parts)),
                _ => {}
            }
        }

        let mut parts = Vec::new();
        for clipped in &output.shapes {
            collect(&clipped.shape, &mut parts);
        }
        parts.join("\n")
    }

    fn render_text(
        context: &egui::Context,
        candidates: &[Candidate<'_>],
        state: &mut AssemblyState,
    ) -> String {
        // The first frame only sizes the modal; text appears on the second.
        let mut output = egui::FullOutput::default();
        for _ in 0..5 {
            let input = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1200.0, 4000.0))),
                ..Default::default()
            };
            output = context.run_ui(input, |context| {
                show(context, candidates, state);
            });
            output.textures_delta.clear();
        }
        visible_text(&output)
    }

    fn open_pair(state: &mut AssemblyState) {
        state.options.min_overlap = 4;
        state.options.max_overlap = 12;
        state.open();
        state.add(DocId(0));
        state.add(DocId(1));
    }

    #[test]
    fn modal_renders_the_topology_and_method_selectors() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");
        let candidates = candidates(&left, &right);
        let mut state = AssemblyState::default();
        open_pair(&mut state);

        let context = egui::Context::default();
        let text = render_text(&context, &candidates, &mut state);
        for expected in [tr!("Product topology", "Topología del producto"), "Circular", "Gibson", "NEBuilder HiFi", "In-Fusion"] {
            assert!(text.contains(expected), "falta {expected:?} en {text}");
        }
        assert!(context.memory(|m| m.area_rect(modal_id())).is_some());

        state.mode = AssemblyMode::Designed;
        let text = render_text(&context, &candidates, &mut state);
        assert!(!text.contains("NEBuilder HiFi"));
        assert!(text.contains(tr!("Designed junctions produce a linear product.", "Las uniones diseñadas producen un producto lineal.")));
    }

    #[test]
    fn circular_mode_hides_the_external_primer_section() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");
        let candidates = candidates(&left, &right);
        let mut state = AssemblyState::default();
        open_pair(&mut state);
        let external = tr!("External primers (optional)", "Primers externos (opcional)");
        let context = egui::Context::default();

        assert!(render_text(&context, &candidates, &mut state).contains(external));

        state.options.circular = true;
        let text = render_text(&context, &candidates, &mut state);
        assert!(!text.contains(external));
        assert!(text.contains("circular"), "{text}");
    }

    #[test]
    fn junction_outside_the_method_range_is_warned() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");
        let candidates = candidates(&left, &right);
        let mut state = AssemblyState::default();
        open_pair(&mut state);
        let context = egui::Context::default();

        // 4 bp junction against Gibson's 20-40 bp.
        let text = render_text(&context, &candidates, &mut state);
        assert!(text.contains(&trf!(
            "{} bp is outside the {}–{} bp recommended for {}",
            "{} pb está fuera de las {}–{} pb recomendadas para {}",
            4, 20, 40, "Gibson"
        )), "{text}");

        state.mode = AssemblyMode::Designed;
        assert!(!render_text(&context, &candidates, &mut state).contains("recommended for"));
    }

    #[test]
    fn changing_the_method_raises_the_minimum_overlap() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");
        let candidates = candidates(&left, &right);
        let mut state = AssemblyState::default();
        open_pair(&mut state);

        let mut harness = harness(&candidates, state);
        harness.run();
        harness.get_by_label("NEBuilder HiFi").click();
        harness.run();
        assert_eq!(harness.state().options.min_overlap, 15);

        harness.get_by_label("Gibson").click();
        harness.run();
        assert_eq!(harness.state().options.method, HomologyMethod::Gibson);
        assert_eq!(harness.state().options.min_overlap, 20);

        harness.get_by_label("In-Fusion").click();
        harness.run();
        assert_eq!(harness.state().options.method, HomologyMethod::InFusion);
        assert_eq!(harness.state().options.min_overlap, 15);
    }

    #[test]
    fn circular_assembly_switches_to_spanish() {
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");
        let candidates = candidates(&left, &right);
        let mut state = AssemblyState::default();
        open_pair(&mut state);
        state.options.circular = true;

        let text = render_text(&egui::Context::default(), &candidates, &mut state);
        for expected in ["Topología del producto", "Método de homología", "Lineal", "El último fragmento debe solapar con el primero."] {
            assert!(text.contains(expected), "falta {expected:?} en {text}");
        }
        assert!(!text.contains("Product topology"));
    }

    #[test]
    fn create_button_is_disabled_with_a_single_fragment() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");
        let candidates = candidates(&left, &right);

        let mut state = AssemblyState::default();
        state.open();
        state.add(DocId(0));

        let mut harness = harness(&candidates, state);
        harness.run();

        assert!(
            harness
                .get_by_label(create_label())
                .accesskit_node()
                .is_disabled()
        );
    }

    #[test]
    fn assembly_switches_to_spanish() {
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");
        let candidates = candidates(&left, &right);
        let mut state = AssemblyState::default();
        state.open();

        let mut harness = harness(&candidates, state);
        harness.run();

        harness.get_by_label("Crear documento");
        assert!(
            AssemblyError::TooFewFragments
                .to_string()
                .starts_with("se necesitan")
        );
        let data = crate::model::DocumentData::new(left.clone());
        assert!(crate::report::markdown(&data).contains("## Secuencia"));
    }

    #[test]
    fn create_error_stays_visible_across_frames() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");
        let candidates = candidates(&left, &right);

        let mut state = AssemblyState::default();
        state.open();
        state.create_error = Some("fallo de prueba".to_owned());

        let mut harness = harness(&candidates, state);
        harness.run_steps(2);

        harness.get_by_label("fallo de prueba");
    }

    #[test]
    fn create_error_is_cleared_when_fragments_or_options_change() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");
        let candidates = candidates(&left, &right);

        let mut state = AssemblyState::default();
        state.open();
        let mut harness = harness(&candidates, state);

        for control in ["Left (12 bp)", designed_label()] {
            harness.state_mut().create_error = Some("fallo de prueba".to_owned());
            harness.run();
            assert!(harness.state().create_error.is_some());
            harness.get_by_label(control).click();
            harness.run();

            assert_eq!(harness.state().create_error, None, "{control}");
        }
    }

    #[test]
    fn dragging_a_fragment_reorders_it_with_its_orientation() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");
        let candidates = candidates(&left, &right);

        let mut state = AssemblyState::default();
        state.open();
        state.add(DocId(0));
        state.add(DocId(1));
        state.toggle_orientation(0);

        let mut harness = harness(&candidates, state);
        harness.run();
        harness.state_mut().create_error = Some("fallo de prueba".to_owned());
        harness.run();

        let handles: Vec<_> = harness
            .get_all_by_label("Drag to reorder")
            .map(|node| node.rect().center())
            .collect();
        let from = handles[0];
        let to = handles[1] + egui::vec2(0.0, 12.0);

        harness.hover_at(from);
        harness.step();
        harness.drag_at(from);
        harness.step();
        // The drag starts only while the pointer is still on the handle.
        harness.hover_at(from + egui::vec2(0.0, 3.0));
        harness.step();
        for _ in 0..3 {
            harness.hover_at(to);
            harness.step();
        }
        harness.drop_at(to);
        harness.run_steps(30);

        let order: Vec<_> = harness
            .state()
            .parts
            .iter()
            .map(|part| (part.doc, part.orientation))
            .collect();
        assert_eq!(
            order,
            [
                (DocId(1), Orientation::Forward),
                (DocId(0), Orientation::Reverse)
            ]
        );
        assert_eq!(harness.state().create_error, None);
    }

    #[test]
    fn create_and_cancel_stay_on_screen() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");
        let candidates = candidates(&left, &right);

        for size in [egui::vec2(900.0, 600.0), egui::vec2(600.0, 400.0)] {
            let mut state = AssemblyState::default();
            state.open();
            state.add(DocId(0));
            state.add(DocId(1));

            let mut harness = harness(&candidates, state);
            harness.set_size(size);
            harness.run();

            let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, size);
            for label in [create_label(), "Cancel"] {
                let rect = harness.get_by_label(label).rect();
                assert!(screen.contains_rect(rect), "{label} at {size}: {rect}");
            }
        }
    }

    #[test]
    fn modal_renders_without_creating_a_document() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");
        let candidates = candidates(&left, &right);

        let mut state = AssemblyState::default();

        state.options.min_overlap = 4;
        state.options.max_overlap = 12;

        state.open();
        state.add(DocId(0));
        state.add(DocId(1));

        let context = egui::Context::default();
        let mut output = None;

        let mut frame = context.run_ui(egui::RawInput::default(), |context| {
            output = show(context, &candidates, &mut state);
        });

        frame.textures_delta.clear();

        assert!(output.is_none());
        assert!(state.open);
    }
}
