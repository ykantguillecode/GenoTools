//! Editor compacto de primers en ventana independiente.

use std::ops::Range;

use eframe::egui;

use crate::analysis::tm::TmParams;
use crate::model::Sequence;
use crate::model::primer::Primer;
use crate::titlebar;
use crate::ui::primer_insert::{self, InsertState};
use crate::ui::primer_preview::PrimerPreview;
use crate::ui::window_frame::WindowFrame;

const WINDOW_WIDTH: f32 = 1040.0;
const INITIAL_HEIGHT: f32 = 640.0;
const MIN_HEIGHT: f32 = 360.0;
const INITIAL_CUSTOM_COLOR: [u8; 3] = [85, 180, 235];

pub struct PrimerEditor {
    index: Option<usize>,
    name: String,
    color: Option<[u8; 3]>,
    tail: String,
    binding: String,
    tail_selection: Range<usize>,
    pending_tail_cursor: Option<usize>,
    inserts: InsertState,
    error: Option<String>,
    auto_fit: bool,
    window_height: f32,
}

pub enum EditorResult {
    Save {
        index: Option<usize>,
        primer: Primer,
    },
    Cancel,
}

impl PrimerEditor {
    pub fn new(primer: Primer, index: Option<usize>, code_idx: usize) -> Self {
        let tail = primer.tail().to_owned();
        let binding = primer.binding_region().to_owned();
        let cursor = tail.chars().count();

        Self {
            index,
            name: primer.name,
            color: primer.color,
            tail,
            binding,
            tail_selection: cursor..cursor,
            pending_tail_cursor: Some(cursor),
            inserts: InsertState::with_code(code_idx),
            error: None,
            auto_fit: true,
            window_height: INITIAL_HEIGHT,
        }
    }

    pub fn editing_index(&self) -> Option<usize> {
        self.index
    }

    pub fn removed_before(&mut self, index: usize) {
        if let Some(current) = self.index {
            if index < current {
                self.index = Some(current - 1);
            }
        }
    }

    pub fn show(
        &mut self,
        ctx: &egui::Context,
        items: &[Primer],
        seq: &Sequence,
        reaction: &TmParams,
    ) -> Option<EditorResult> {
        let title = if self.index.is_some() {
            "Editar primer"
        } else {
            "Añadir primer"
        };

        let mut save = false;
        let mut cancel = false;

        let viewport_id = egui::ViewportId(egui::Id::unique("gene_rs_primer_editor_native"));

        let builder = egui::ViewportBuilder::default()
            .with_title(title)
            .with_inner_size([WINDOW_WIDTH, self.window_height])
            .with_min_inner_size([WINDOW_WIDTH, MIN_HEIGHT])
            .with_resizable(false)
            .with_decorations(false)
            .with_transparent(true);

        ctx.show_viewport_immediate(viewport_id, builder, |child_ctx, _class| {
            if child_ctx.input(|input| input.viewport().close_requested()) {
                cancel = true;
            }

            egui::CentralPanel::default()
                .frame(egui::Frame::NONE)
                .show(child_ctx, |ui| {
                    let viewport_top = ui.max_rect().top();
                    let frame = WindowFrame::begin(ui);

                    if titlebar::show_dialog(ui, title) {
                        cancel = true;
                    }

                    let content = egui::Frame::NONE.inner_margin(12.0).show(ui, |ui| {
                        self.contents(ui, seq, reaction, &mut save, &mut cancel);
                    });

                    if self.auto_fit {
                        let desired = (content.response.rect.bottom() - viewport_top + 2.0)
                            .ceil()
                            .max(MIN_HEIGHT);

                        if (desired - self.window_height).abs() > 2.0 {
                            self.window_height = desired;

                            ui.ctx().send_viewport_cmd(egui::ViewportCommand::InnerSize(
                                egui::vec2(WINDOW_WIDTH, desired),
                            ));

                            ui.ctx().request_repaint();
                        }
                    }

                    frame.finish(ui);
                });
        });

        if cancel {
            ctx.request_repaint();
            return Some(EditorResult::Cancel);
        }

        if save {
            match self.build(items) {
                Ok(primer) => {
                    ctx.request_repaint();

                    return Some(EditorResult::Save {
                        index: self.index,
                        primer,
                    });
                }
                Err(message) => {
                    self.error = Some(message);
                    ctx.request_repaint();
                }
            }
        }

        None
    }

    fn contents(
        &mut self,
        ui: &mut egui::Ui,
        seq: &Sequence,
        reaction: &TmParams,
        save: &mut bool,
        cancel: &mut bool,
    ) {
        ui.spacing_mut().item_spacing.y = 5.0;

        ui.horizontal_wrapped(|ui| {
            ui.label("Nombre");

            if ui
                .add(
                    egui::TextEdit::singleline(&mut self.name)
                        .id_salt("primer_editor_name")
                        .desired_width(300.0),
                )
                .changed()
            {
                self.error = None;
            }

            ui.add_space(12.0);
            self.color_control(ui);
        });

        ui.add_space(3.0);

        ui.columns(2, |columns| {
            columns[0].label("Cola 5′ — opcional").on_hover_text(
                "Los paneles insertan en el cursor o sustituyen \
                     las bases seleccionadas de la cola.",
            );

            self.tail_field(&mut columns[0]);

            columns[1].label("Región de unión 5′→3′").on_hover_text(
                "Región utilizada para calcular la Tm \
                     y buscar los sitios de unión.",
            );

            if columns[1]
                .add(
                    egui::TextEdit::singleline(&mut self.binding)
                        .id_salt("primer_editor_binding")
                        .font(egui::TextStyle::Monospace)
                        .desired_width(f32::INFINITY)
                        .hint_text("A, C, G y T"),
                )
                .changed()
            {
                self.error = None;
            }
        });

        ui.separator();

        if let Some(fragment) = primer_insert::show(ui, &mut self.inserts) {
            self.insert_tail(&fragment);
            self.error = None;
        }

        ui.separator();
        ui.add_space(3.0);

        let tail = normalize(&self.tail);
        let binding = normalize(&self.binding);

        PrimerPreview::new(&tail, &binding)
            .with_color(self.color)
            .show(ui, seq, reaction);

        ui.add_space(6.0);
        ui.separator();

        ui.horizontal(|ui| {
            if let Some(error) = &self.error {
                ui.add(
                    egui::Label::new(egui::RichText::new(error).color(egui::Color32::YELLOW))
                        .truncate(),
                )
                .on_hover_text(error);
            } else {
                ui.label(" ");
            }
        });

        ui.horizontal(|ui| {
            if ui
                .checkbox(&mut self.auto_fit, "Ajustar altura al contenido")
                .on_hover_text(
                    "Ajusta la altura. El ancho permanece fijo; \
                 las secuencias largas se desplazan en el visor.",
                )
                .changed()
            {
                ui.ctx().request_repaint();
            }

            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let label = if self.index.is_some() {
                    "Guardar cambios"
                } else {
                    "Añadir primer"
                };

                if ui.button(label).clicked() {
                    *save = true;
                }

                if ui.button("Cancelar").clicked() {
                    *cancel = true;
                }
            });
        });
    }

    fn color_control(&mut self, ui: &mut egui::Ui) {
        let mut custom = self.color.is_some();

        if ui.checkbox(&mut custom, "Color personalizado").changed() {
            self.color = if custom {
                Some(INITIAL_CUSTOM_COLOR)
            } else {
                None
            };
        }

        if let Some(color) = self.color.as_mut() {
            ui.color_edit_button_srgb(color)
                .on_hover_text("Color del nombre, las bases y el contorno.");
        }

        if self.color.is_some() {
            if ui.small_button("Restablecer").clicked() {
                self.color = None;
            }
        } else {
            ui.weak("Automático")
                .on_hover_text("Azul para forward y rosa para reverse.");
        }
    }

    fn tail_field(&mut self, ui: &mut egui::Ui) {
        let mut output = egui::TextEdit::singleline(&mut self.tail)
            .id_salt("primer_editor_tail")
            .font(egui::TextStyle::Monospace)
            .desired_width(f32::INFINITY)
            .hint_text("Sitios de restricción, tags, adaptadores…")
            .show(ui);

        if output.response.changed() {
            self.error = None;
        }

        if let Some(position) = self.pending_tail_cursor.take() {
            let position = position.min(self.tail.chars().count());

            output
                .state
                .cursor
                .set_char_range(Some(egui::text::CCursorRange::one(
                    egui::text::CCursor::new(position),
                )));

            output.state.clone().store(ui.ctx(), output.response.id);

            output.response.request_focus();
            self.tail_selection = position..position;
        } else if let Some(range) = output.cursor_range {
            let first: usize = range.primary.index.into();
            let second: usize = range.secondary.index.into();
            self.tail_selection = first.min(second)..first.max(second);
        }
    }

    fn insert_tail(&mut self, fragment: &str) {
        let mut chars: Vec<char> = self.tail.chars().collect();
        let start = self.tail_selection.start.min(chars.len());
        let end = self.tail_selection.end.min(chars.len()).max(start);
        let added = fragment.chars().count();

        chars.splice(start..end, fragment.chars());
        self.tail = chars.into_iter().collect();

        let position = start + added;
        self.tail_selection = position..position;
        self.pending_tail_cursor = Some(position);
    }

    fn build(&self, items: &[Primer]) -> Result<Primer, String> {
        let name = self.name.trim();

        if name.is_empty() {
            return Err("Escribe un nombre para el primer.".to_owned());
        }

        if self.index.is_some_and(|index| index >= items.len()) {
            return Err("El primer que estabas editando ya no existe.".to_owned());
        }

        if items
            .iter()
            .enumerate()
            .any(|(index, primer)| Some(index) != self.index && primer.name == name)
        {
            return Err("Ya existe otro primer con ese nombre.".to_owned());
        }

        let tail = normalize(&self.tail);
        let binding = normalize(&self.binding);

        if !valid_dna(&tail) {
            return Err("La cola solo admite A, C, G y T. \
                 Concreta las bases ambiguas antes de guardar."
                .to_owned());
        }

        if !valid_dna(&binding) {
            return Err("La región de unión solo admite A, C, G y T.".to_owned());
        }

        if binding.len() < 2 {
            return Err("La región de unión debe tener al menos 2 bases.".to_owned());
        }

        Ok(Primer {
            name: name.to_owned(),
            sequence: format!("{tail}{binding}"),
            tail_len: tail.len(),
            color: self.color,
        })
    }
}

fn normalize(sequence: &str) -> String {
    sequence
        .chars()
        .filter(|base| !base.is_whitespace())
        .map(|base| base.to_ascii_uppercase())
        .collect()
}

fn valid_dna(sequence: &str) -> bool {
    sequence
        .bytes()
        .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn existing_primer() -> Primer {
        Primer {
            name: "P1_F".to_owned(),
            sequence: "GGGGACGTACGT".to_owned(),
            tail_len: 4,
            color: None,
        }
    }

    #[test]
    fn preserves_existing_tail_and_binding() {
        let original = existing_primer();
        let editor = PrimerEditor::new(original.clone(), Some(0), 0);
        let saved = editor.build(&[original.clone()]).unwrap();
        assert_eq!(saved, original);
    }

    #[test]
    fn inserts_only_in_tail() {
        let mut editor = PrimerEditor::new(existing_primer(), Some(0), 0);

        editor.tail_selection = 4..4;
        editor.insert_tail("GAATTC");

        assert_eq!(editor.tail, "GGGGGAATTC");
        assert_eq!(editor.binding, "ACGTACGT");
    }

    #[test]
    fn replaces_selected_tail_bases() {
        let mut editor = PrimerEditor::new(existing_primer(), Some(0), 0);

        editor.tail_selection = 1..3;
        editor.insert_tail("AA");

        assert_eq!(editor.tail, "GAAG");
        assert_eq!(editor.binding, "ACGTACGT");
    }

    #[test]
    fn saves_without_tail() {
        let mut editor = PrimerEditor::new(existing_primer(), Some(0), 0);

        editor.tail.clear();

        let saved = editor.build(&[existing_primer()]).unwrap();

        assert_eq!(saved.sequence, "ACGTACGT");
        assert_eq!(saved.tail_len, 0);
    }

    #[test]
    fn rejects_duplicate_name() {
        let editor = PrimerEditor::new(existing_primer(), None, 0);
        assert!(editor.build(&[existing_primer()]).is_err());
    }

    #[test]
    fn preserves_existing_custom_color() {
        let mut original = existing_primer();
        original.color = Some([190, 100, 220]);

        let editor = PrimerEditor::new(original.clone(), Some(0), 0);
        let saved = editor.build(&[original.clone()]).unwrap();

        assert_eq!(saved, original);
    }

    #[test]
    fn saves_and_restores_custom_color() {
        let mut editor = PrimerEditor::new(existing_primer(), Some(0), 0);

        editor.color = Some([60, 200, 140]);

        let saved = editor.build(&[existing_primer()]).unwrap();

        assert_eq!(saved.color, Some([60, 200, 140]));

        editor.color = None;

        let saved = editor.build(&[existing_primer()]).unwrap();

        assert_eq!(saved.color, None);
    }
}
