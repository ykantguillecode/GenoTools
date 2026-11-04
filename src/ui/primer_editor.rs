//! Ventana compartida para crear y editar primers.

use eframe::egui;
use std::ops::Range;

use crate::analysis::tm::{self, TmParams};
use crate::model::primer::Primer;
use crate::ui::primer_insert::{self, InsertState};

pub struct PrimerEditor {
    index: Option<usize>,
    name: String,
    sequence: String,
    tail_len: usize,
    selection: Range<usize>,
    pending_cursor: Option<usize>,
    inserts: InsertState,
    error: Option<String>,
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
        Self {
            index,
            name: primer.name,
            tail_len: primer.tail_len,
            sequence: primer.sequence,
            selection: 0..0,
            pending_cursor: Some(0),
            inserts: InsertState::with_code(code_idx),
            error: None,
        }
    }

    pub fn editing_index(&self) -> Option<usize> {
        self.index
    }

    /// Ajusta el índice cuando se elimina otra fila.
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
        reaction: &TmParams,
    ) -> Option<EditorResult> {
        let mut open = true;
        let mut save = false;
        let mut cancel = false;

        let title = if self.index.is_some() {
            "Editar primer"
        } else {
            "Añadir primer"
        };

        egui::Window::new(title)
            .id(egui::Id::unique("shared_primer_editor"))
            .open(&mut open)
            .collapsible(false)
            .default_width(900.0)
            .show(ctx, |ui| {
                egui::ScrollArea::vertical()
                    .max_height(650.0)
                    .show(ui, |ui| {
                        ui.label("Nombre");
                        ui.add(
                            egui::TextEdit::singleline(&mut self.name)
                                .desired_width(260.0),
                        );

                        ui.add_space(8.0);
                        ui.label("Secuencia completa 5′→3′");

                        let old_sequence = self.sequence.clone();

                        let mut output =
                            egui::TextEdit::singleline(&mut self.sequence)
                                .id_salt("shared_primer_sequence")
                                .font(egui::TextStyle::Monospace)
                                .desired_width(f32::INFINITY)
                                .show(ui);

                        if output.response.changed() {
                            self.adjust_tail_after_typing(&old_sequence);
                            self.error = None;
                        }

                        if let Some(position) = self.pending_cursor.take() {
                            let position =
                                position.min(self.sequence.chars().count());

                            output.state.cursor.set_char_range(Some(
                                egui::text::CCursorRange::one(
                                    egui::text::CCursor::new(position),
                                ),
                            ));

                            output.state.clone().store(
                                ui.ctx(),
                                output.response.id,
                            );

                            output.response.request_focus();
                            self.selection = position..position;
                        } else if let Some(range) = output.cursor_range {
                            let a: usize = range.primary.index.into();
                            let b: usize = range.secondary.index.into();

                            self.selection = a.min(b)..a.max(b);
                        }

                        ui.weak(
                            "Sitúa el cursor o selecciona bases antes de insertar.",
                        );

                        ui.add_space(8.0);
                        ui.separator();

                        if let Some(fragment) =
                            primer_insert::show(ui, &mut self.inserts)
                        {
                            self.insert(&fragment);
                            self.error = None;
                        }

                        ui.separator();
                        ui.add_space(8.0);

                        let length = self.sequence.chars().count();
                        self.tail_len = self.tail_len.min(length);

                        ui.horizontal_wrapped(|ui| {
                            ui.label("Longitud de cola 5′");
                            ui.add(
                                egui::DragValue::new(&mut self.tail_len)
                                    .range(0..=length)
                                    .suffix(" nt"),
                            );

                            if ui.button("Marcar cola hasta el cursor").clicked() {
                                self.tail_len =
                                    self.selection.start.min(length);
                            }

                            if ui.button("Toda la secuencia es unión").clicked() {
                                self.tail_len = 0;
                            }
                        });

                        ui.weak(
                            "Las inserciones en la cola, incluida su frontera, \
                             se consideran cola. Puedes corregir la frontera aquí.",
                        );

                        let chars: Vec<char> = self.sequence.chars().collect();

                        let tail: String =
                            chars[..self.tail_len].iter().collect();
                        let binding: String =
                            chars[self.tail_len..].iter().collect();

                        ui.group(|ui| {
                            ui.label("Cola 5′");
                            ui.label(
                                egui::RichText::new(
                                    if tail.is_empty() { "—" } else { &tail },
                                )
                                .monospace()
                                .color(egui::Color32::from_rgb(225, 160, 80)),
                            );

                            ui.label("Región de unión");
                            ui.monospace(&binding);
                        });

                        let normalized_binding = normalize(&binding);

                        ui.horizontal_wrapped(|ui| {
                            ui.label(format!("Total: {} nt", length));
                            ui.label(format!("Cola: {} nt", self.tail_len));
                            ui.label(format!(
                                "Unión: {} nt",
                                normalized_binding.len(),
                            ));

                            if valid_dna(&normalized_binding)
                                && normalized_binding.len() >= 2
                            {
                                let gc = normalized_binding
                                    .bytes()
                                    .filter(|b| matches!(b, b'G' | b'C'))
                                    .count();

                                ui.label(format!(
                                    "GC unión: {:.1}%",
                                    gc as f64 * 100.0
                                        / normalized_binding.len() as f64,
                                ));

                                match tm::tm(&normalized_binding, reaction) {
                                    Some(t) => {
                                        ui.label(format!("Tm unión: {t:.1} °C"));
                                    }
                                    None => {
                                        ui.label("Tm unión: —");
                                    }
                                }
                            } else {
                                ui.label("Tm unión: —");
                            }
                        });

                        if let Some(error) = &self.error {
                            ui.colored_label(egui::Color32::YELLOW, error);
                        }

                        ui.add_space(10.0);

                        ui.horizontal(|ui| {
                            let label = if self.index.is_some() {
                                "Guardar cambios"
                            } else {
                                "Añadir primer"
                            };

                            if ui.button(label).clicked() {
                                save = true;
                            }

                            if ui.button("Cancelar").clicked() {
                                cancel = true;
                            }
                        });
                    });
            });

        if !open || cancel {
            return Some(EditorResult::Cancel);
        }

        if save {
            match self.build(items) {
                Ok(primer) => {
                    return Some(EditorResult::Save {
                        index: self.index,
                        primer,
                    });
                }
                Err(message) => {
                    self.error = Some(message);
                }
            }
        }

        None
    }

    fn insert(&mut self, fragment: &str) {
        let mut chars: Vec<char> = self.sequence.chars().collect();
        let start = self.selection.start.min(chars.len());
        let end = self.selection.end.min(chars.len()).max(start);
        let added = fragment.chars().count();

        self.tail_len = adjusted_boundary(
            self.tail_len,
            start,
            end,
            added,
        );

        chars.splice(start..end, fragment.chars());
        self.sequence = chars.into_iter().collect();

        let position = start + added;
        self.selection = position..position;
        self.pending_cursor = Some(position);
    }

    fn adjust_tail_after_typing(&mut self, previous: &str) {
        let old: Vec<char> = previous.chars().collect();
        let new: Vec<char> = self.sequence.chars().collect();

        let prefix = old
            .iter()
            .zip(&new)
            .take_while(|(a, b)| a == b)
            .count();

        let suffix = old[prefix..]
            .iter()
            .rev()
            .zip(new[prefix..].iter().rev())
            .take_while(|(a, b)| a == b)
            .count();

        self.tail_len = adjusted_boundary(
            self.tail_len,
            prefix,
            old.len() - suffix,
            new.len() - prefix - suffix,
        )
        .min(new.len());
    }

    fn build(&self, items: &[Primer]) -> Result<Primer, String> {
        let name = self.name.trim();

        if name.is_empty() {
            return Err("Escribe un nombre para el primer.".to_owned());
        }

        if items.iter().enumerate().any(|(i, primer)| {
            Some(i) != self.index && primer.name == name
        }) {
            return Err("Ya existe otro primer con ese nombre.".to_owned());
        }

        if self.index.is_some_and(|i| i >= items.len()) {
            return Err("El primer que estabas editando ya no existe.".to_owned());
        }

        let chars: Vec<char> = self.sequence.chars().collect();
        let boundary = self.tail_len.min(chars.len());

        let tail = normalize(&chars[..boundary].iter().collect::<String>());
        let binding =
            normalize(&chars[boundary..].iter().collect::<String>());

        if !valid_dna(&tail) || !valid_dna(&binding) {
            return Err(
                "Usa solo A, C, G y T. Los espacios se eliminan al guardar."
                    .to_owned(),
            );
        }

        if binding.len() < 2 {
            return Err(
                "La región de unión debe tener al menos 2 bases."
                    .to_owned(),
            );
        }

        Ok(Primer {
            name: name.to_owned(),
            sequence: format!("{tail}{binding}"),
            tail_len: tail.len(),
        })
    }
}

/// Transforma la frontera tras sustituir start..end por added caracteres.
fn adjusted_boundary(
    boundary: usize,
    start: usize,
    end: usize,
    added: usize,
) -> usize {
    if start > boundary {
        boundary
    } else {
        start + boundary.saturating_sub(end) + added
    }
}

fn normalize(sequence: &str) -> String {
    sequence
        .chars()
        .filter(|c| !c.is_whitespace())
        .map(|c| c.to_ascii_uppercase())
        .collect()
}

fn valid_dna(sequence: &str) -> bool {
    sequence
        .bytes()
        .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inserting_at_five_prime_adds_tail() {
        assert_eq!(adjusted_boundary(0, 0, 0, 6), 6);
    }

    #[test]
    fn inserting_in_binding_preserves_tail() {
        assert_eq!(adjusted_boundary(6, 10, 10, 3), 6);
    }

    #[test]
    fn deletion_across_boundary_preserves_remaining_binding() {
        assert_eq!(adjusted_boundary(6, 4, 8, 0), 4);
    }

    #[test]
    fn editing_preserves_existing_tail() {
        let primer = Primer {
            name: "F".to_owned(),
            sequence: "GGGGACGT".to_owned(),
            tail_len: 4,
        };

        let editor = PrimerEditor::new(primer.clone(), Some(0), 0);
        let saved = editor.build(&[primer]).unwrap();

        assert_eq!(saved.tail(), "GGGG");
        assert_eq!(saved.binding_region(), "ACGT");
    }
}