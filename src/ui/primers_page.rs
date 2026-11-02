//! Pestaña Primers: condiciones de reacción, formulario y lista de oligos.
//!
//! Los oligos se mantienen en memoria por documento.
//! Todavía no se guardan en el archivo ni se dibujan en Sequence.

use eframe::egui;

use crate::analysis::anneal;
use crate::analysis::tm::{self, TmParams};
use crate::model::{SeqKind, Sequence, Strand};
use crate::ui::seqview::{SeqViewState, TOP_PAD};

#[derive(Clone, Debug)]
pub struct Primer {
    pub name: String,
    /// Secuencia de ADN en sentido 5′→3′, en mayúsculas.
    pub sequence: String,
}

/// Estado de la lista y del formulario, independiente para cada documento.
#[derive(Default)]
pub struct PrimersState {
    pub items: Vec<Primer>,
    name_input: String,
    sequence_input: String,
    error: Option<String>,
}

pub fn show(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState) {
    ui.add_space(TOP_PAD);

    if seq.kind != SeqKind::Dna {
        ui.weak("Las herramientas de primers disponibles por ahora son para ADN.");
        return;
    }

    // Fuera del scroll: las condiciones permanecen arriba.
    reaction_conditions(ui, &mut view.reaction);

    ui.add_space(6.0);
    ui.separator();
    ui.add_space(6.0);

    let reaction = view.reaction;
    let state = &mut view.primers;

    add_form(ui, state);

    ui.add_space(8.0);
    ui.separator();
    ui.add_space(6.0);

    primer_list(ui, seq, state, &reaction);
}

/// Fila superior de condiciones usadas para calcular la Tm.
fn reaction_conditions(ui: &mut egui::Ui, r: &mut TmParams) {
    ui.group(|ui| {
        ui.horizontal_wrapped(|ui| {
            ui.label("Condiciones de PCR");
            ui.separator();

            ui.label("Oligo");
            ui.add(
                egui::DragValue::new(&mut r.oligo_nm)
                    .speed(1.0)
                    .range(0.1..=10_000.0)
                    .suffix(" nM"),
            )
            .on_hover_text("Concentración de oligo usada para calcular la Tm.");

            ui.separator();

            ui.label("Na⁺/K⁺");
            ui.add(
                egui::DragValue::new(&mut r.mono_mm)
                    .speed(1.0)
                    .range(0.0..=1000.0)
                    .suffix(" mM"),
            );

            ui.separator();

            ui.label("Mg²⁺");
            ui.add(
                egui::DragValue::new(&mut r.mg_mm)
                    .speed(0.1)
                    .range(0.0..=100.0)
                    .suffix(" mM"),
            );

            ui.separator();

            ui.label("dNTP");
            ui.add(
                egui::DragValue::new(&mut r.dntp_mm)
                    .speed(0.05)
                    .range(0.0..=10.0)
                    .suffix(" mM"),
            )
            .on_hover_text(
                "Concentración total: suma de los cuatro dNTP, no de cada uno.",
            );

            ui.separator();

            if ui.small_button("Reset").clicked() {
                *r = TmParams::default();
            }
        });

        if r.mono_mm == 0.0 && r.mg_mm <= r.dntp_mm {
            ui.colored_label(
                egui::Color32::YELLOW,
                "No se puede calcular la Tm: la sal equivalente es cero.",
            );
        }
    });
}

fn add_form(ui: &mut egui::Ui, state: &mut PrimersState) {
    ui.label("Añadir primer");

    ui.horizontal_wrapped(|ui| {
        ui.label("Nombre");
        ui.add(
            egui::TextEdit::singleline(&mut state.name_input)
                .id_salt("primer_name_input")
                .desired_width(150.0)
                .hint_text("Ej.: vector_F"),
        );
    });

    ui.horizontal_wrapped(|ui| {
        ui.label("Secuencia 5′→3′");

        ui.add(
            egui::TextEdit::singleline(&mut state.sequence_input)
                .id_salt("primer_sequence_input")
                .desired_width(400.0)
                .font(egui::TextStyle::Monospace)
                .hint_text("ACGT..."),
        );

        if ui.button("Añadir").clicked() {
            match make_primer(&state.name_input, &state.sequence_input) {
                Ok(primer) => {
                    state.items.push(primer);
                    state.name_input.clear();
                    state.sequence_input.clear();
                    state.error = None;
                }
                Err(message) => {
                    state.error = Some(message.to_owned());
                }
            }
        }
    });

    if let Some(error) = &state.error {
        ui.colored_label(egui::Color32::YELLOW, error);
    }
}

/// Elimina espacios y saltos de línea, pero no borra bases inválidas.
fn make_primer(name: &str, sequence: &str) -> Result<Primer, &'static str> {
    let name = name.trim();

    if name.is_empty() {
        return Err("Escribe un nombre para el primer.");
    }

    let sequence: String = sequence
        .chars()
        .filter(|c| !c.is_whitespace())
        .map(|c| c.to_ascii_uppercase())
        .collect();

    if sequence.len() < 2 {
        return Err("Escribe una secuencia de al menos 2 bases.");
    }

    if !sequence
        .bytes()
        .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
    {
        return Err(
            "Por ahora solo se aceptan A, C, G y T. \
             Pega únicamente la secuencia, sin etiquetas 5′/3′.",
        );
    }

    Ok(Primer {
        name: name.to_owned(),
        sequence,
    })
}

fn primer_list(
    ui: &mut egui::Ui,
    seq: &Sequence,
    state: &mut PrimersState,
    reaction: &TmParams,
) {
    ui.label(format!("Primers ({})", state.items.len()));

    if state.items.is_empty() {
        ui.weak("Añade un oligo para empezar.");
        return;
    }

    ui.weak(
        "Sitios exactos en ambas direcciones. \
         Pasa el ratón sobre el número para ver las posiciones.",
    );

    let mut remove = None;

    egui::ScrollArea::both()
        .id_salt("primers_list_scroll")
        .auto_shrink([false, false])
        .show(ui, |ui| {
            egui::Grid::new("primers_table_v2")
                .num_columns(7)
                .striped(true)
                .spacing([16.0, 8.0])
                .show(ui, |ui| {
                    // Encabezado: siete celdas.
                    ui.label("Nombre");
                    ui.label("Secuencia 5′→3′");
                    ui.label("Longitud");
                    ui.label("GC");
                    ui.label("Tm");
                    ui.label("Sitios");
                    ui.label("Acciones");
                    ui.end_row();

                    for (i, primer) in state.items.iter().enumerate() {
                        // Las celdas van directamente en el Grid.
                        // No envolver la fila completa en ui.push_id.

                        // 1. Nombre.
                        ui.label(&primer.name);

                        // 2. Secuencia.
                        ui.monospace(&primer.sequence);

                        // 3. Longitud.
                        ui.label(format!("{} nt", primer.sequence.len()));

                        // 4. GC.
                        let gc = primer
                            .sequence
                            .bytes()
                            .filter(|b| matches!(b, b'G' | b'C'))
                            .count();

                        let gc_percent = if primer.sequence.is_empty() {
                            0.0
                        } else {
                            gc as f64 * 100.0 / primer.sequence.len() as f64
                        };

                        ui.label(format!("{gc_percent:.1}%"));

                        // 5. Tm.
                        match tm::tm(&primer.sequence, reaction) {
                            Some(t) => {
                                ui.label(format!("{t:.1} °C"))
                                    .on_hover_text(
                                        "Tm del oligo completo con su complemento perfecto. \
                                         Todavía no distingue colas 5′ de regiones de unión.",
                                    );
                            }
                            None => {
                                ui.label("—")
                                    .on_hover_text(
                                        "No se puede calcular la Tm con estas condiciones.",
                                    );
                            }
                        }

                        // 6. Sitios exactos.
                        let sites = anneal::find_exact(seq, &primer.sequence);

                        ui.label(sites.len().to_string())
                            .on_hover_ui(|ui| {
                                if sites.is_empty() {
                                    ui.label("No se encontraron sitios exactos.");
                                } else {
                                    ui.label(
                                        "Posiciones sobre la referencia, en base 1.",
                                    );
                                    ui.label(
                                        "La flecha indica la dirección de extensión.",
                                    );
                                    ui.separator();

                                    for site in &sites {
                                        let arrow =
                                            if site.direction == Strand::Forward {
                                                "→"
                                            } else {
                                                "←"
                                            };

                                        let wrap =
                                            if site.wraps_origin(seq.len()) {
                                                " · cruza el origen"
                                            } else {
                                                ""
                                            };

                                        ui.label(format!(
                                            "{}..{} {}{}",
                                            site.start + 1,
                                            site.last_base(seq.len()) + 1,
                                            arrow,
                                            wrap,
                                        ));
                                    }
                                }
                            });

                        // 7. Acciones: un único layout dentro de esta celda.
                        ui.horizontal(|ui| {
                            if ui
                                .small_button("Copiar")
                                .on_hover_text("Copiar la secuencia")
                                .clicked()
                            {
                                ui.ctx().copy_text(primer.sequence.clone());
                            }

                            if ui.small_button("Eliminar").clicked() {
                                remove = Some(i);
                            }
                        });

                        ui.end_row();
                    }
                });
        });

    // Se elimina después de terminar la iteración.
    if let Some(i) = remove {
        state.items.remove(i);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normalizes_name_and_sequence() {
        let p = make_primer("  vector_F  ", "acgt acgt\n").unwrap();

        assert_eq!(p.name, "vector_F");
        assert_eq!(p.sequence, "ACGTACGT");
    }

    #[test]
    fn rejects_missing_name() {
        assert!(make_primer("   ", "ACGT").is_err());
    }

    #[test]
    fn rejects_invalid_bases_instead_of_removing_them() {
        assert!(make_primer("test", "ACGTN").is_err());
        assert!(make_primer("test", "ACGU").is_err());
        assert!(make_primer("test", "ACGT123").is_err());
    }

    #[test]
    fn rejects_empty_or_single_base_sequence() {
        assert!(make_primer("test", "").is_err());
        assert!(make_primer("test", "A").is_err());
    }
}