//! Inserción compacta de codones, sitios de restricción
//! y secuencias cortas.
//!
//! El selector de enzimas utiliza:
//! - Orden alfabético por nombre.
//! - Búsqueda dentro del desplegable.
//! - Índices originales del catálogo para conservar
//!   la correspondencia entre enzima y sitio.

use crate::analysis::genetic_code::CODES;
use crate::analysis::iupac::{is_acgt, revcomp, strip_whitespace_upper};
use crate::analysis::restriction::{ENZYMES, alphabetical_enzyme_indices, filtered_enzyme_indices};
use crate::analysis::tails::{self, TailKind};
use crate::ui::theme::palette;

use eframe::egui;

pub struct InsertState {
    code_idx: usize,

    amino_acid: char,
    codon: String,
    codon_reverse: bool,

    enzyme_query: String,

    /// Índice original dentro de ENZYMES.
    enzyme_idx: usize,

    /// Índices originales ordenados por nombre.
    enzyme_order: Vec<usize>,

    /// Dar foco al buscador al abrir el desplegable.
    enzyme_search_focus: bool,

    enzyme_sequence: String,
    add_upstream: bool,
    upstream: String,
    enzyme_reverse: bool,

    short_idx: usize,
    short_sequence: String,
    short_reverse: bool,

    error: Option<String>,
}

impl Default for InsertState {
    fn default() -> Self {
        let enzyme_order = alphabetical_enzyme_indices();

        let enzyme_idx = enzyme_order.first().copied().unwrap_or(0);

        let enzyme_sequence = ENZYMES
            .get(enzyme_idx)
            .map(|enzyme| enzyme.site.clone())
            .unwrap_or_default();

        Self {
            code_idx: 0,

            amino_acid: 'A',
            codon: "GCT".to_owned(),
            codon_reverse: false,

            enzyme_query: String::new(),
            enzyme_idx,
            enzyme_order,
            enzyme_search_focus: true,

            enzyme_sequence,
            add_upstream: false,
            upstream: "GCGC".to_owned(),
            enzyme_reverse: false,

            short_idx: 0,
            short_sequence: String::new(),
            short_reverse: false,

            error: None,
        }
    }
}

impl InsertState {
    pub fn with_code(code_idx: usize) -> Self {
        Self {
            code_idx: code_idx.min(CODES.len() - 1),
            ..Self::default()
        }
    }
}

pub fn show(ui: &mut egui::Ui, state: &mut InsertState) -> Option<String> {
    let mut insert = None;

    ui.columns(3, |columns| {
        if let Some(sequence) = codon_panel(&mut columns[0], state) {
            insert = Some(sequence);
        }

        if let Some(sequence) = enzyme_panel(&mut columns[1], state) {
            insert = Some(sequence);
        }

        if let Some(sequence) = short_panel(&mut columns[2], state) {
            insert = Some(sequence);
        }
    });

    if let Some(error) = &state.error {
        let p = palette(ui);
        ui.add(egui::Label::new(egui::RichText::new(error).color(p.warning)).truncate())
            .on_hover_text(error);
    }

    insert
}

// ---------- Codones ----------

fn codon_panel(ui: &mut egui::Ui, state: &mut InsertState) -> Option<String> {
    let mut insert = None;

    ui.group(|ui| {
        ui.label(tr!("Codon", "Codón"));

        egui::ComboBox::from_id_salt("insert_genetic_code")
            .selected_text(trf!("Table {}", "Tabla {}", CODES[state.code_idx].id,))
            .show_ui(ui, |ui| {
                for (index, code) in CODES.iter().enumerate() {
                    ui.selectable_value(
                        &mut state.code_idx,
                        index,
                        format!("{} · {}", code.id, code.label(),),
                    );
                }
            });

        ui.horizontal(|ui| {
            // Deja sitio al codón cuando el diálogo es estrecho.
            let aa_width = (ui.available_width() - 65.0 - ui.spacing().item_spacing.x).min(110.0);

            egui::ComboBox::from_id_salt("insert_amino_acid")
                .width(aa_width)
                .selected_text(aa_label(state.amino_acid))
                .show_ui(ui, |ui| {
                    for amino_acid in "ACDEFGHIKLMNPQRSTVWY*".chars() {
                        ui.selectable_value(
                            &mut state.amino_acid,
                            amino_acid,
                            aa_label(amino_acid),
                        );
                    }
                });

            let codons = CODES[state.code_idx].codons_for(state.amino_acid);

            if !codons.contains(&state.codon) {
                state.codon = codons.first().cloned().unwrap_or_default();
            }

            egui::ComboBox::from_id_salt("insert_codon")
                .width(65.0)
                .selected_text(&state.codon)
                .show_ui(ui, |ui| {
                    for codon in &codons {
                        ui.selectable_value(&mut state.codon, codon.clone(), codon);
                    }
                });
        });

        ui.checkbox(
            &mut state.codon_reverse,
            tr!("Reverse complement", "Complemento inverso"),
        );

        if ui
            .add_enabled(
                !state.codon.is_empty(),
                egui::Button::new(tr!("Insert codon", "Insertar codón")),
            )
            .clicked()
        {
            state.error = None;

            insert = Some(oriented(&state.codon, state.codon_reverse));
        }
    });

    insert
}

// ---------- Enzimas ----------

fn enzyme_panel(ui: &mut egui::Ui, state: &mut InsertState) -> Option<String> {
    let mut insert = None;

    ui.group(|ui| {
        ui.label(tr!("Restriction site", "Sitio de restricción"));

        enzyme_picker(ui, state);

        ui.add(
            egui::TextEdit::singleline(&mut state.enzyme_sequence)
                .font(egui::TextStyle::Monospace)
                .desired_width(180.0)
                .hint_text(tr!("Site sequence", "Secuencia del sitio")),
        )
        .on_hover_text(
            tr!("Exact sequence to insert; it must match the selected enzyme.", "Secuencia concreta que se insertará; \
             debe corresponder a la enzima seleccionada."),
        );

        ui.horizontal(|ui| {
            ui.checkbox(&mut state.add_upstream, tr!("5′ bases", "Bases 5′"));

            ui.add_enabled_ui(state.add_upstream, |ui| {
                ui.add(
                    egui::TextEdit::singleline(&mut state.upstream)
                        .font(egui::TextStyle::Monospace)
                        .desired_width(75.0)
                        .hint_text("4–6 nt"),
                );
            });
        });

        ui.checkbox(&mut state.enzyme_reverse, tr!("Reverse complement", "Complemento inverso"));

        if ui.button(tr!("Insert site", "Insertar sitio")).clicked() {
            let site = strip_whitespace_upper(&state.enzyme_sequence);

            let upstream = strip_whitespace_upper(&state.upstream);

            let error = if site.is_empty() || !is_acgt(&site) {
                Some(
                    tr!("Specify the site with A, C, G and T. Ambiguous bases are not inserted automatically.", "Concreta el sitio con A, C, G y T. \
                         No se insertan automáticamente \
                         bases ambiguas."),
                )
            } else if !matches_selected_site(&site, state.enzyme_idx) {
                Some(
                    tr!("The sequence does not match the recognition site of the chosen enzyme.", "La secuencia no corresponde \
                         al sitio de la enzima elegida."),
                )
            } else if state.add_upstream
                && (!is_acgt(&upstream) || !(4..=6).contains(&upstream.len()))
            {
                Some(
                    tr!("Extra bases must be 4–6 letters: A, C, G or T.", "Las bases adicionales deben ser \
                         4–6 letras A, C, G o T."),
                )
            } else {
                None
            };

            if let Some(message) = error {
                state.error = Some(message.to_owned());
            } else {
                let site = oriented(&site, state.enzyme_reverse);

                insert = Some(if state.add_upstream {
                    format!("{upstream}{site}",)
                } else {
                    site
                });

                state.error = None;
            }
        }
    });

    insert
}

/// Selector con búsqueda dentro del desplegable.
///
/// Cambiar el filtro no cambia la enzima seleccionada.
/// Solo pulsar una enzima modifica su índice y secuencia.
fn enzyme_picker(ui: &mut egui::Ui, state: &mut InsertState) {
    let current_name = ENZYMES
        .get(state.enzyme_idx)
        .map(|enzyme| enzyme.name)
        .unwrap_or(tr!("Select", "Seleccionar"));

    let response = egui::ComboBox::from_id_salt("insert_enzyme")
        .width(ui.available_width().min(180.0))
        .height(320.0)
        .selected_text(current_name)
        .show_ui(ui, |ui| {
            ui.set_min_width(260.0);

            ui.horizontal(|ui| {
                let search = ui.add(
                    egui::TextEdit::singleline(&mut state.enzyme_query)
                        .id_salt("insert_enzyme_search")
                        .desired_width(205.0)
                        .hint_text(tr!("Search enzyme…", "Buscar enzima…")),
                );

                if state.enzyme_search_focus {
                    search.request_focus();

                    state.enzyme_search_focus = false;
                }

                if crate::ui::layout::svg_action(
                    ui,
                    crate::ui::icons::close(),
                    tr!("Clear search", "Limpiar búsqueda"),
                )
                .clicked()
                {
                    state.enzyme_query.clear();

                    search.request_focus();
                }
            });

            ui.separator();

            let filtered = filtered_enzyme_indices(&state.enzyme_order, &state.enzyme_query);

            if filtered.is_empty() {
                ui.weak(tr!(
                    "No enzymes with that name.",
                    "No hay enzimas con ese nombre."
                ));
            } else {
                egui::ScrollArea::vertical()
                    .id_salt("insert_enzyme_results")
                    .max_height(220.0)
                    .auto_shrink([false, true])
                    .show(ui, |ui| {
                        for index in &filtered {
                            let index = *index;
                            let enzyme = &ENZYMES[index];

                            let selected = state.enzyme_idx == index;

                            if ui
                                .selectable_label(
                                    selected,
                                    format!("{} · {}", enzyme.name, enzyme.site,),
                                )
                                .clicked()
                            {
                                state.enzyme_idx = index;

                                state.enzyme_sequence = enzyme.site.clone();

                                state.error = None;

                                // Al volver a abrir,
                                // mostrar todo el catálogo.
                                state.enzyme_query.clear();

                                state.enzyme_search_focus = true;

                                ui.close();
                            }
                        }
                    });
            }

            ui.separator();

            ui.weak(trf!(
                "{} of {} enzymes",
                "{} de {} enzimas",
                filtered.len(),
                state.enzyme_order.len(),
            ));
        });

    // Cuando el desplegable está cerrado, preparar
    // el foco para su próxima apertura.
    if response.inner.is_none() {
        state.enzyme_search_focus = true;
    }
}

// ---------- Secuencias cortas ----------

fn short_panel(ui: &mut egui::Ui, state: &mut InsertState) -> Option<String> {
    let mut insert = None;

    let entries: Vec<TailKind> = tails::catalog()
        .into_iter()
        .filter(|tail| !matches!(tail, TailKind::Restriction { .. }))
        .collect();

    ui.group(|ui| {
        ui.label(tr!("Short sequence", "Secuencia corta"));

        let selected = if state.short_idx == 0 {
            tr!("Custom", "Personalizada").to_owned()
        } else {
            entries
                .get(state.short_idx - 1)
                .map(|entry| entry.label().to_owned())
                .unwrap_or_else(|| tr!("Custom", "Personalizada").to_owned())
        };

        egui::ComboBox::from_id_salt("insert_short_feature")
            .selected_text(selected)
            .show_ui(ui, |ui| {
                if ui
                    .selectable_label(state.short_idx == 0, tr!("Custom", "Personalizada"))
                    .clicked()
                {
                    state.short_idx = 0;
                }

                for (index, entry) in entries.iter().enumerate() {
                    if ui
                        .selectable_label(state.short_idx == index + 1, entry.label())
                        .clicked()
                    {
                        state.short_idx = index + 1;

                        state.short_sequence = entry.tail_sequence();

                        state.error = None;
                    }
                }
            });

        ui.add(
            egui::TextEdit::singleline(&mut state.short_sequence)
                .font(egui::TextStyle::Monospace)
                .desired_width(180.0)
                .hint_text(tr!("Sequence", "Secuencia")),
        );

        ui.checkbox(
            &mut state.short_reverse,
            tr!("Reverse complement", "Complemento inverso"),
        );

        if ui
            .button(tr!("Insert sequence", "Insertar secuencia"))
            .clicked()
        {
            let sequence = strip_whitespace_upper(&state.short_sequence);

            if sequence.is_empty() || !is_acgt(&sequence) {
                state.error = Some(
                    tr!(
                        "The short sequence must contain only A, C, G and T.",
                        "La secuencia corta debe contener \
                     solo A, C, G y T."
                    )
                    .to_owned(),
                );
            } else {
                insert = Some(oriented(&sequence, state.short_reverse));

                state.error = None;
            }
        }
    });

    insert
}

// ---------- Utilidades ----------

fn matches_selected_site(sequence: &str, enzyme_idx: usize) -> bool {
    use crate::analysis::iupac::{mask, mask_fits};

    let Some(enzyme) = ENZYMES.get(enzyme_idx) else {
        return false;
    };

    sequence.len() == enzyme.site.len()
        && sequence
            .bytes()
            .zip(enzyme.site.bytes())
            .all(|(base, pattern)| mask_fits(mask(base), mask(pattern)))
}

fn oriented(sequence: &str, reverse: bool) -> String {
    if reverse {
        revcomp(sequence)
    } else {
        sequence.to_owned()
    }
}

fn aa_label(amino_acid: char) -> &'static str {
    match amino_acid {
        'A' => "Ala (A)",
        'C' => "Cys (C)",
        'D' => "Asp (D)",
        'E' => "Glu (E)",
        'F' => "Phe (F)",
        'G' => "Gly (G)",
        'H' => "His (H)",
        'I' => "Ile (I)",
        'K' => "Lys (K)",
        'L' => "Leu (L)",
        'M' => "Met (M)",
        'N' => "Asn (N)",
        'P' => "Pro (P)",
        'Q' => "Gln (Q)",
        'R' => "Arg (R)",
        'S' => "Ser (S)",
        'T' => "Thr (T)",
        'V' => "Val (V)",
        'W' => "Trp (W)",
        'Y' => "Tyr (Y)",
        '*' => "Stop (*)",
        _ => "?",
    }
}

// ---------- Tests ----------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normalizes_whitespace_and_case() {
        assert_eq!(strip_whitespace_upper(" acg t\n"), "ACGT",);
    }

    #[test]
    fn reverse_orientation_is_reverse_complement() {
        assert_eq!(oriented("AACG", true), "CGTT",);

        assert_eq!(oriented("AACG", false), "AACG",);
    }

    #[test]
    fn ambiguous_or_invalid_sequence_is_not_concrete_dna() {
        assert!(!is_acgt("ACGN"));
        assert!(!is_acgt("ACGU"));
        assert!(is_acgt("ACGT"));
    }

    #[test]
    fn default_selection_matches_first_alphabetical_enzyme() {
        let state = InsertState::default();

        if let Some(&index) = state.enzyme_order.first() {
            assert_eq!(state.enzyme_idx, index,);

            assert_eq!(state.enzyme_sequence, ENZYMES[index].site,);
        }
    }
}
