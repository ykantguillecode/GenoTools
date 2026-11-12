//! Diálogo de ensamblaje por solapamiento (overlap extension PCR).
//!
//! La selección de fragmentos vive en la aplicación, no en `DocumentData`:
//! es estado de trabajo y no se guarda en las sesiones.

use std::path::PathBuf;

use eframe::egui;

use crate::analysis::overlap::{
    self, Assembly, AssemblyError, AssemblyFragment, AssemblyOptions, Orientation,
};
use crate::model::provenance::OverlapProvenance;
use crate::model::{DocumentData, Sequence};
use crate::ui::assembly_product::product_document;

const DEFAULT_NAME: &str = "Overlap assembly";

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

    name: String,
}

impl Default for AssemblyState {
    fn default() -> Self {
        Self {
            open: false,

            parts: Vec::new(),

            options: AssemblyOptions::default(),

            name: DEFAULT_NAME.to_owned(),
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
        }
    }

    fn remove(&mut self, tab: usize) {
        self.parts.retain(|part| part.tab != tab);
    }

    fn remove_index(&mut self, index: usize) {
        if index < self.parts.len() {
            self.parts.remove(index);
        }
    }

    fn move_up(&mut self, index: usize) {
        if index > 0 && index < self.parts.len() {
            self.parts.swap(index, index - 1);
        }
    }

    fn move_down(&mut self, index: usize) {
        if index + 1 < self.parts.len() {
            self.parts.swap(index, index + 1);
        }
    }

    fn toggle_orientation(&mut self, index: usize) {
        if let Some(part) = self.parts.get_mut(index) {
            part.orientation = match part.orientation {
                Orientation::Forward => Orientation::Reverse,
                Orientation::Reverse => Orientation::Forward,
            };
        }
    }

    fn clear(&mut self) {
        self.parts.clear();
    }

    /// Descarta partes cuyos documentos ya no existen.
    fn retain_candidates(&mut self, candidates: &[Candidate<'_>]) {
        self.parts
            .retain(|part| candidates.iter().any(|candidate| candidate.tab == part.tab));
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

        overlap::assemble(&fragments, &self.options)
    }
}

/// Producto listo para añadir como pestaña.
pub(crate) struct AssemblyOutput {
    pub name: String,

    pub data: DocumentData,
}

pub(crate) fn show(
    ctx: &egui::Context,
    candidates: &[Candidate<'_>],
    state: &mut AssemblyState,
) -> Option<AssemblyOutput> {
    if !state.open {
        return None;
    }

    state.retain_candidates(candidates);

    let mut output = None;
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

                let mut action = None;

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
                                action = Some(PartAction::Toggle(index));
                            }

                            if ui
                                .add_enabled(index > 0, egui::Button::new("↑"))
                                .on_hover_text("Subir")
                                .clicked()
                            {
                                action = Some(PartAction::Up(index));
                            }

                            if ui
                                .add_enabled(index + 1 < state.parts.len(), egui::Button::new("↓"))
                                .on_hover_text("Bajar")
                                .clicked()
                            {
                                action = Some(PartAction::Down(index));
                            }

                            if ui.small_button("×").on_hover_text("Quitar").clicked() {
                                action = Some(PartAction::Remove(index));
                            }
                        });
                    }
                }

                match action {
                    Some(PartAction::Up(index)) => state.move_up(index),
                    Some(PartAction::Down(index)) => state.move_down(index),
                    Some(PartAction::Toggle(index)) => state.toggle_orientation(index),
                    Some(PartAction::Remove(index)) => state.remove_index(index),
                    None => {}
                }

                ui.separator();

                ui.horizontal_wrapped(|ui| {
                    ui.label("Solapamiento mínimo:");

                    ui.add(
                        egui::DragValue::new(&mut state.options.min_overlap)
                            .range(1..=1_000)
                            .speed(0.2),
                    );

                    ui.label("máximo:");

                    ui.add(
                        egui::DragValue::new(&mut state.options.max_overlap)
                            .range(1..=10_000)
                            .speed(0.2),
                    );

                    ui.label("pb");
                });

                if state.options.max_overlap < state.options.min_overlap {
                    state.options.max_overlap = state.options.min_overlap;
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
                                for title in ["Unión", "Solapamiento", "En el producto"] {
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
                                    ui.monospace(format!("{} pb", junction.overlap_len));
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

                    let can_create = result.is_ok() && state.parts.len() >= 2;

                    if ui
                        .add_enabled(can_create, egui::Button::new("Crear documento"))
                        .clicked()
                    {
                        if let Ok(assembly) = &result {
                            let fragments = state.fragments(candidates);
                            let sources = state.sources(candidates);

                            match OverlapProvenance::from_assembly(
                                &fragments,
                                &sources,
                                assembly,
                                &state.options,
                            ) {
                                Ok(provenance) => {
                                    let name = if state.name.trim().is_empty() {
                                        DEFAULT_NAME.to_owned()
                                    } else {
                                        state.name.trim().to_owned()
                                    };

                                    output = Some(AssemblyOutput {
                                        name: name.clone(),

                                        data: product_document(assembly, provenance, name),
                                    });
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

    if output.is_some() {
        state.open = false;
    } else if modal.should_close() {
        state.open = false;
    }

    output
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
            },
            Candidate {
                tab: 1,
                sequence: right,
                source: None,
            },
        ]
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
