//! Diálogo de ensamblaje por solapamiento (overlap extension PCR).
//!
//! La selección de fragmentos vive en la aplicación, no en `DocumentData`:
//! es estado de trabajo y no se guarda en las sesiones.

use std::path::PathBuf;

use eframe::egui;

use crate::analysis::assembly_primers::{self, ExternalPrimerSites, InternalPrimer};
use crate::analysis::overlap::{
    self, Assembly, AssemblyError, AssemblyFragment, AssemblyOptions, Orientation,
};
use crate::analysis::primer_design::DesignOptions;
use crate::analysis::tm::TmParams;
use crate::model::primer::Primer;
use crate::model::provenance::{
    OverlapExternalPrimerRef, OverlapExternalPrimers, OverlapProvenance,
};
use crate::model::{DocumentData, Sequence};
use crate::ui::assembly_product::product_document;

const DEFAULT_NAME: &str = "Overlap assembly";

const DEFAULT_DESIGNED_OVERLAP: usize = 20;

/// Sal del id raíz del modal. Es constante para conservar la identidad de
/// la ventana entre frames y no depender de la pila de widgets.
const MODAL_ID_SALT: &str = "gene-rs.overlap-assembly.modal";

fn modal_id() -> egui::Id {
    egui::Id::NULL.with(MODAL_ID_SALT)
}

/// Documento de secuencia disponible para el ensamblaje.
pub(crate) struct Candidate<'a> {
    pub tab: usize,

    pub sequence: &'a Sequence,

    pub source: Option<PathBuf>,

    pub primers: &'a [Primer],

    pub reaction: TmParams,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum AssemblyMode {
    Automatic,

    Designed,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct PrimerChoice {
    tab: usize,

    index: usize,
}

#[derive(Clone, Copy)]
struct Part {
    tab: usize,

    orientation: Orientation,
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

    internal_error: Option<String>,
}

impl Default for AssemblyState {
    fn default() -> Self {
        Self {
            open: false,

            parts: Vec::new(),

            options: AssemblyOptions::default(),

            mode: AssemblyMode::Automatic,

            designed_overlap: DEFAULT_DESIGNED_OVERLAP,

            name: DEFAULT_NAME.to_owned(),

            forward_external: None,

            reverse_external: None,

            internal_primers: Vec::new(),

            internal_error: None,
        }
    }
}

impl AssemblyState {
    pub(crate) fn open(&mut self) {
        self.open = true;

        if self.name.trim().is_empty() {
            self.name = DEFAULT_NAME.to_owned();
        }
    }

    fn is_selected(&self, tab: usize) -> bool {
        self.parts.iter().any(|part| part.tab == tab)
    }

    fn add(&mut self, tab: usize) {
        if !self.is_selected(tab) {
            self.parts.push(Part {
                tab,
                orientation: Orientation::Forward,
            });
            self.invalidate_internal_primers();
        }
    }

    fn remove(&mut self, tab: usize) {
        self.parts.retain(|part| part.tab != tab);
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
    }

    /// Descarta partes y primers cuyos documentos ya no existen.
    fn retain_candidates(&mut self, candidates: &[Candidate<'_>]) {
        let parts_before = self.parts.len();

        self.parts
            .retain(|part| candidates.iter().any(|candidate| candidate.tab == part.tab));

        self.forward_external = self
            .forward_external
            .filter(|choice| primer_choice_exists(candidates, *choice));

        self.reverse_external = self
            .reverse_external
            .filter(|choice| primer_choice_exists(candidates, *choice));

        if self.parts.len() != parts_before {
            self.invalidate_internal_primers();
        }
    }

    fn fragments<'a>(&self, candidates: &'a [Candidate<'a>]) -> Vec<AssemblyFragment<'a>> {
        self.parts
            .iter()
            .filter_map(|part| {
                let candidate = candidates
                    .iter()
                    .find(|candidate| candidate.tab == part.tab)?;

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
                    .find(|candidate| candidate.tab == part.tab)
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

    fn reaction(&self, candidates: &[Candidate<'_>]) -> TmParams {
        self.parts
            .iter()
            .find_map(|part| {
                candidates
                    .iter()
                    .find(|candidate| candidate.tab == part.tab)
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
        .any(|candidate| candidate.tab == choice.tab && choice.index < candidate.primers.len())
}

fn primer_choice_label(candidates: &[Candidate<'_>], choice: PrimerChoice) -> Option<String> {
    let candidate = candidates
        .iter()
        .find(|candidate| candidate.tab == choice.tab)?;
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

        (Some(_), None) | (None, Some(_)) => {
            Err("Selecciona primer forward y reverse, o ninguno.".to_owned())
        }

        (Some(forward), Some(reverse)) => {
            let forward = resolve_primer(candidates, forward)
                .ok_or_else(|| "El primer forward ya no existe.".to_owned())?;

            let reverse = resolve_primer(candidates, reverse)
                .ok_or_else(|| "El primer reverse ya no existe.".to_owned())?;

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
        .find(|candidate| candidate.tab == choice.tab)?;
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
            .unwrap_or_else(|| "Sin primer externo".to_owned());

        egui::ComboBox::from_id_salt(id)
            .selected_text(selected)
            .show_ui(ui, |ui| {
                if ui
                    .selectable_label(choice.is_none(), "Sin primer externo")
                    .clicked()
                {
                    *choice = None;
                }

                for candidate in candidates {
                    for (index, primer) in candidate.primers.iter().enumerate() {
                        let current = *choice
                            == Some(PrimerChoice {
                                tab: candidate.tab,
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
                                tab: candidate.tab,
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
    pub tab: usize,

    pub primer: Primer,
}

pub(crate) enum AssemblyAction {
    Create(AssemblyOutput),

    AddPrimer(AssemblyPrimerAddition),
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
    let mut create_error = None;

    let max_height = (ctx.content_rect().height() - 96.0).max(240.0);

    let modal = egui::Modal::new(modal_id()).show(ctx, |ui| {
        ui.set_width(680.0);

        egui::ScrollArea::vertical()
            .id_salt("assembly_modal_scroll")
            .max_height(max_height)
            .auto_shrink([false, true])
            .show(ui, |ui| {
                ui.set_width(680.0);

                ui.heading("Overlap extension PCR");

                ui.weak(
                    "Selecciona documentos completos, en el orden en que se solaparán. \
             Cada fragmento puede invertirse.",
                );

                ui.separator();

                ui.strong("Fragmentos disponibles");

                if candidates.is_empty() {
                    ui.weak("No hay documentos de secuencia abiertos.");
                } else {
                    for candidate in candidates {
                        let mut selected = state.is_selected(candidate.tab);

                        if ui
                            .checkbox(
                                &mut selected,
                                format!(
                                    "{} ({} pb)",
                                    candidate.sequence.name,
                                    candidate.sequence.len(),
                                ),
                            )
                            .changed()
                        {
                            if selected {
                                state.add(candidate.tab);
                            } else {
                                state.remove(candidate.tab);
                            }
                        }
                    }
                }

                ui.separator();

                ui.horizontal(|ui| {
                    ui.strong("Orden y orientación");

                    if !state.parts.is_empty() && ui.small_button("Limpiar selección").clicked() {
                        state.clear();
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
                    ui.weak("Añade al menos dos fragmentos.");
                } else {
                    for (index, part) in state.parts.iter().enumerate() {
                        let Some(candidate) = candidates
                            .iter()
                            .find(|candidate| candidate.tab == part.tab)
                        else {
                            continue;
                        };

                        ui.horizontal(|ui| {
                            ui.label(format!("{}.", index + 1));

                            ui.label(format!(
                                "{} ({} pb)",
                                candidate.sequence.name,
                                candidate.sequence.len(),
                            ));

                            if ui
                                .small_button(part.orientation.label())
                                .on_hover_text("Cambiar orientación")
                                .clicked()
                            {
                                part_action = Some(PartAction::Toggle(index));
                            }

                            if ui
                                .add_enabled(index > 0, egui::Button::new("↑"))
                                .on_hover_text("Subir")
                                .clicked()
                            {
                                part_action = Some(PartAction::Up(index));
                            }

                            if ui
                                .add_enabled(index + 1 < state.parts.len(), egui::Button::new("↓"))
                                .on_hover_text("Bajar")
                                .clicked()
                            {
                                part_action = Some(PartAction::Down(index));
                            }

                            if ui.small_button("×").on_hover_text("Quitar").clicked() {
                                part_action = Some(PartAction::Remove(index));
                            }
                        });
                    }
                }

                match part_action {
                    Some(PartAction::Up(index)) => state.move_up(index),
                    Some(PartAction::Down(index)) => state.move_down(index),
                    Some(PartAction::Toggle(index)) => state.toggle_orientation(index),
                    Some(PartAction::Remove(index)) => state.remove_index(index),
                    None => {}
                }

                ui.separator();

                let mode_before = state.mode;

                ui.horizontal_wrapped(|ui| {
                    ui.label("Método de unión:");

                    ui.selectable_value(&mut state.mode, AssemblyMode::Automatic, "Automática");

                    ui.selectable_value(&mut state.mode, AssemblyMode::Designed, "Diseñada");
                });

                if state.mode != mode_before {
                    state.invalidate_internal_primers();
                }

                match state.mode {
                    AssemblyMode::Automatic => {
                        let mut overlap_changed = false;

                        ui.horizontal_wrapped(|ui| {
                            ui.label("Solapamiento mínimo:");

                            overlap_changed |= ui
                                .add(
                                    egui::DragValue::new(&mut state.options.min_overlap)
                                        .range(1..=1_000)
                                        .speed(0.2),
                                )
                                .changed();

                            ui.label("máximo:");

                            overlap_changed |= ui
                                .add(
                                    egui::DragValue::new(&mut state.options.max_overlap)
                                        .range(1..=10_000)
                                        .speed(0.2),
                                )
                                .changed();

                            ui.label("pb");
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

                        ui.horizontal_wrapped(|ui| {
                            ui.label("Homología desde el extremo izquierdo:");

                            overlap_changed |= ui
                                .add(
                                    egui::DragValue::new(&mut state.designed_overlap)
                                        .range(1..=100)
                                        .speed(0.2),
                                )
                                .changed();

                            ui.label("pb");
                        });

                        ui.weak(
                            "El extremo 3′ de cada fragmento izquierdo se añade como \
                             cola al forward del derecho. El derecho no necesita solapar.",
                        );

                        if overlap_changed {
                            state.invalidate_internal_primers();
                        }
                    }
                }

                let result = state.assemble(candidates);

                ui.separator();

                match &result {
                    Ok(assembly) => {
                        ui.strong(format!(
                            "Producto: {} pb · {} anotación(es)",
                            assembly.len(),
                            assembly.features.len(),
                        ));

                        egui::Grid::new("assembly_junctions")
                            .striped(true)
                            .show(ui, |ui| {
                                for title in ["Unión", "Tipo", "Solapamiento", "En el producto"] {
                                    ui.strong(title);
                                }

                                ui.end_row();

                                for junction in &assembly.junctions {
                                    let left = state
                                        .parts
                                        .get(junction.left)
                                        .and_then(|part| {
                                            candidates
                                                .iter()
                                                .find(|candidate| candidate.tab == part.tab)
                                        })
                                        .map(|candidate| candidate.sequence.name.as_str())
                                        .unwrap_or("?");

                                    let right = state
                                        .parts
                                        .get(junction.right)
                                        .and_then(|part| {
                                            candidates
                                                .iter()
                                                .find(|candidate| candidate.tab == part.tab)
                                        })
                                        .map(|candidate| candidate.sequence.name.as_str())
                                        .unwrap_or("?");

                                    ui.monospace(format!("{left} → {right}"));
                                    ui.monospace(junction.kind.label());

                                    let overlap = assembly
                                        .residues
                                        .get(junction.product_start..junction.product_end)
                                        .unwrap_or("");

                                    ui.monospace(format!(
                                        "{} pb · {}",
                                        junction.overlap_len, overlap
                                    ));

                                    ui.monospace(format!(
                                        "{}–{}",
                                        junction.product_start + 1,
                                        junction.product_end,
                                    ));

                                    ui.end_row();
                                }
                            });
                    }

                    Err(AssemblyError::TooFewFragments) => {
                        ui.weak("Selecciona al menos dos fragmentos para calcular las uniones.");
                    }

                    Err(error) => {
                        ui.colored_label(egui::Color32::LIGHT_RED, error.to_string());
                    }
                }

                ui.separator();

                ui.strong("Primers externos (opcional)");

                ui.weak(
                    "Elige primers guardados que flanqueen el producto. \
                     Se validan contra sus extremos al crear el documento.",
                );

                if candidates
                    .iter()
                    .all(|candidate| candidate.primers.is_empty())
                {
                    ui.weak("Los documentos de entrada no tienen primers guardados.");
                } else {
                    let mut forward_choice = state.forward_external;
                    let mut reverse_choice = state.reverse_external;

                    external_primer_selector(
                        ui,
                        "assembly_external_forward",
                        "Forward:",
                        candidates,
                        &mut forward_choice,
                    );

                    external_primer_selector(
                        ui,
                        "assembly_external_reverse",
                        "Reverse:",
                        candidates,
                        &mut reverse_choice,
                    );

                    state.forward_external = forward_choice;
                    state.reverse_external = reverse_choice;

                    for (label, choice) in
                        [("Forward", forward_choice), ("Reverse", reverse_choice)]
                    {
                        let Some(primer) =
                            choice.and_then(|choice| resolve_primer(candidates, choice))
                        else {
                            continue;
                        };

                        ui.horizontal_wrapped(|ui| {
                            ui.label(format!("{label}:"));
                            ui.monospace(&primer.primer.sequence);

                            if primer.primer.tail_len > 0 {
                                ui.weak(format!("cola {} nt", primer.primer.tail_len));
                            }

                            ui.weak(format!("documento «{}»", primer.document));
                        });
                    }
                }

                let external_pair = match &result {
                    Ok(assembly) => resolve_external_pair(state, candidates, &assembly.residues),

                    Err(_) => Ok(None),
                };

                if let Err(error) = &external_pair {
                    ui.colored_label(egui::Color32::LIGHT_RED, error);
                }

                ui.separator();

                ui.strong("Primers internos");

                ui.weak(match state.mode {
                    AssemblyMode::Automatic => {
                        "El forward del fragmento derecho lleva el solapamiento como cola 5′; \
                         el reverse del izquierdo lleva su reverso complementario."
                    }

                    AssemblyMode::Designed => {
                        "Solo se diseña el forward del fragmento derecho: el izquierdo ya \
                         termina en la homología y no necesita una cola."
                    }
                });

                if let Some(error) = &state.internal_error {
                    ui.colored_label(egui::Color32::LIGHT_RED, error);
                }

                if state.internal_primers.is_empty() {
                    if ui
                        .add_enabled(
                            result.is_ok(),
                            egui::Button::new("Diseñar primers internos"),
                        )
                        .clicked()
                    {
                        if let Ok(assembly) = &result {
                            let fragments = state.fragments(candidates);
                            let reaction = state.reaction(candidates);

                            match assembly_primers::design_internal_primers(
                                &fragments,
                                assembly,
                                &reaction,
                                &DesignOptions::default(),
                            ) {
                                Ok(primers) => {
                                    state.internal_primers = primers;
                                    state.internal_error = None;
                                }

                                Err(error) => {
                                    state.internal_primers.clear();
                                    state.internal_error = Some(error);
                                }
                            }
                        }
                    }
                } else {
                    egui::Grid::new("assembly_internal_primers")
                        .striped(true)
                        .show(ui, |ui| {
                            for title in ["Unión", "Primer", "Secuencia", "Tm / GC", ""] {
                                ui.strong(title);
                            }

                            ui.end_row();

                            for internal in &state.internal_primers {
                                let fragment_name = state
                                    .parts
                                    .get(internal.fragment_index)
                                    .and_then(|part| {
                                        candidates
                                            .iter()
                                            .find(|candidate| candidate.tab == part.tab)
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
                                    ui.weak(format!(
                                        "cola {} nt · región de unión {} nt · solapamiento {}",
                                        internal.primer.tail_len,
                                        internal.binding_len,
                                        internal.overlap,
                                    ));
                                });

                                ui.monospace(format!(
                                    "{:.1} °C · {:.1} %",
                                    internal.tm, internal.gc
                                ));

                                if ui.button("Añadir a documento").clicked() {
                                    if let Some(part) = state.parts.get(internal.fragment_index) {
                                        assembly_action = Some(AssemblyAction::AddPrimer(
                                            AssemblyPrimerAddition {
                                                tab: part.tab,
                                                primer: internal.primer.clone(),
                                            },
                                        ));
                                    }
                                }

                                ui.end_row();
                            }
                        });

                    if ui.button("Volver a diseñar").clicked() {
                        state.invalidate_internal_primers();
                    }
                }

                if let Some(error) = &create_error {
                    ui.colored_label(egui::Color32::LIGHT_RED, error);
                }

                ui.separator();

                ui.horizontal(|ui| {
                    ui.label("Nombre del producto:");

                    ui.add(
                        egui::TextEdit::singleline(&mut state.name)
                            .desired_width(260.0)
                            .hint_text(DEFAULT_NAME),
                    );

                    let can_create =
                        result.is_ok() && state.parts.len() >= 2 && external_pair.is_ok();

                    if ui
                        .add_enabled(can_create, egui::Button::new("Crear documento"))
                        .clicked()
                    {
                        if let (Ok(assembly), Ok(external)) = (&result, &external_pair) {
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
                                        vec![
                                            pair.forward.primer.clone(),
                                            pair.reverse.primer.clone(),
                                        ],
                                    )
                                }

                                None => (None, Vec::new()),
                            };

                            let provenance_options = match state.mode {
                                AssemblyMode::Automatic => state.options.clone(),

                                AssemblyMode::Designed => AssemblyOptions {
                                    min_overlap: state.designed_overlap,
                                    max_overlap: state.designed_overlap,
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
                                        DEFAULT_NAME.to_owned()
                                    } else {
                                        state.name.trim().to_owned()
                                    };

                                    assembly_action =
                                        Some(AssemblyAction::Create(AssemblyOutput {
                                            name: name.clone(),

                                            data: product_document(
                                                assembly,
                                                provenance,
                                                external_primers,
                                                name,
                                            ),
                                        }));
                                }

                                Err(error) => create_error = Some(error),
                            }
                        }
                    }

                    if ui.button("Cancelar").clicked() {
                        state.open = false;
                    }
                });
            });
    });

    if matches!(assembly_action, Some(AssemblyAction::Create(_))) {
        state.open = false;
    } else if modal.should_close() {
        state.open = false;
    }

    assembly_action
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::model::SeqKind;

    fn dna(name: &str, residues: &str) -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = name.to_owned();
        sequence.residues = residues.to_owned();

        sequence
    }

    fn candidates<'a>(left: &'a Sequence, right: &'a Sequence) -> Vec<Candidate<'a>> {
        vec![
            Candidate {
                tab: 0,
                sequence: left,
                source: Some(PathBuf::from("/tmp/left.gb")),
                primers: &[],
                reaction: TmParams::default(),
            },
            Candidate {
                tab: 1,
                sequence: right,
                source: None,
                primers: &[],
                reaction: TmParams::default(),
            },
        ]
    }

    #[test]
    fn designed_mode_assembles_fragments_without_an_existing_overlap() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "TTTTAAAA");
        let candidates = candidates(&left, &right);

        let mut state = AssemblyState::default();

        state.mode = AssemblyMode::Designed;
        state.designed_overlap = 4;
        state.open();
        state.add(0);
        state.add(1);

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
        state.add(0);
        state.add(1);
        state.add(0);

        assert_eq!(state.parts.len(), 2);
        assert_eq!(state.parts[0].tab, 0);

        state.move_down(0);
        assert_eq!(state.parts[0].tab, 1);
        assert_eq!(state.parts[1].tab, 0);

        state.toggle_orientation(0);
        assert_eq!(state.parts[0].orientation, Orientation::Reverse);

        state.remove_index(0);
        assert_eq!(state.parts.len(), 1);

        state.clear();
        state.add(0);
        state.add(1);
        state.retain_candidates(&candidates[..1]);

        assert_eq!(state.parts.len(), 1);
        assert_eq!(state.parts[0].tab, 0);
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
        state.add(0);
        state.add(1);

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
            .map(|(tab, sequence)| Candidate {
                tab,
                sequence,
                source: None,
                primers: &[],
                reaction: TmParams::default(),
            })
            .collect();

        let mut state = AssemblyState::default();

        state.open();

        for tab in 0..candidates.len() {
            state.add(tab);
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
                tab: 0,
                sequence: &left,
                source: None,
                primers: &left_primers,
                reaction: TmParams::default(),
            },
            Candidate {
                tab: 1,
                sequence: &right,
                source: None,
                primers: &right_primers,
                reaction: TmParams::default(),
            },
        ];

        let mut state = AssemblyState::default();

        state.options.min_overlap = 4;
        state.options.max_overlap = 4;
        state.open();
        state.add(0);
        state.add(1);

        state.forward_external = Some(PrimerChoice { tab: 0, index: 0 });
        state.reverse_external = Some(PrimerChoice { tab: 1, index: 0 });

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

        state.reverse_external = Some(PrimerChoice { tab: 1, index: 0 });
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
                tab: 0,
                sequence: &left,
                source: None,
                primers: &left_primers,
                reaction: TmParams::default(),
            },
            Candidate {
                tab: 1,
                sequence: &right,
                source: None,
                primers: &right_primers,
                reaction: TmParams::default(),
            },
        ];

        let mut state = AssemblyState::default();

        state.options.min_overlap = 4;
        state.options.max_overlap = 4;
        state.open();
        state.add(0);
        state.add(1);

        state.forward_external = Some(PrimerChoice { tab: 0, index: 0 });
        state.reverse_external = Some(PrimerChoice { tab: 1, index: 0 });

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

        let mut state = AssemblyState::default();

        state.mode = AssemblyMode::Designed;
        state.designed_overlap = 4;
        state.open();
        state.add(0);
        state.add(1);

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

    #[test]
    fn modal_renders_without_creating_a_document() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");
        let candidates = candidates(&left, &right);

        let mut state = AssemblyState::default();

        state.options.min_overlap = 4;
        state.options.max_overlap = 12;

        state.open();
        state.add(0);
        state.add(1);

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
