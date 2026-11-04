//! Paneles para insertar codones, sitios de restricción y secuencias cortas.

use eframe::egui;

use crate::analysis::tails::{self, TailKind};
use crate::genetic_code::CODES;
use crate::restriction::{revcomp, ENZYMES};

pub struct InsertState {
    code_idx: usize,
    amino_acid: char,
    codon: String,
    codon_reverse: bool,

    enzyme_query: String,
    enzyme_idx: usize,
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
        let enzyme_sequence = ENZYMES
            .first()
            .map(|e| e.site.clone())
            .unwrap_or_default();

        Self {
            code_idx: 0,
            amino_acid: 'A',
            codon: "GCT".to_owned(),
            codon_reverse: false,

            enzyme_query: String::new(),
            enzyme_idx: 0,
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
        let mut state = Self::default();
        state.code_idx = code_idx.min(CODES.len() - 1);
        state
    }
}

/// Devuelve el fragmento solicitado, sin modificar el primer.
pub fn show(ui: &mut egui::Ui, state: &mut InsertState) -> Option<String> {
    let mut insert = None;

    ui.columns(3, |columns| {
        if let Some(s) = codon_panel(&mut columns[0], state) {
            insert = Some(s);
        }

        if let Some(s) = enzyme_panel(&mut columns[1], state) {
            insert = Some(s);
        }

        if let Some(s) = short_panel(&mut columns[2], state) {
            insert = Some(s);
        }
    });

    if let Some(error) = &state.error {
        ui.colored_label(egui::Color32::YELLOW, error);
    }

    insert
}

fn codon_panel(ui: &mut egui::Ui, state: &mut InsertState) -> Option<String> {
    let mut insert = None;

    ui.group(|ui| {
        ui.label("Codón");

        egui::ComboBox::from_id_salt("insert_genetic_code")
            .selected_text(format!("Tabla {}", CODES[state.code_idx].id))
            .show_ui(ui, |ui| {
                for (i, code) in CODES.iter().enumerate() {
                    ui.selectable_value(
                        &mut state.code_idx,
                        i,
                        format!("{} · {}", code.id, code.name),
                    );
                }
            });

        egui::ComboBox::from_id_salt("insert_amino_acid")
            .selected_text(aa_label(state.amino_acid))
            .show_ui(ui, |ui| {
                for aa in "ACDEFGHIKLMNPQRSTVWY*".chars() {
                    ui.selectable_value(
                        &mut state.amino_acid,
                        aa,
                        aa_label(aa),
                    );
                }
            });

        let codons = codons_for(state.code_idx, state.amino_acid);

        if !codons.contains(&state.codon) {
            state.codon = codons.first().cloned().unwrap_or_default();
        }

        egui::ComboBox::from_id_salt("insert_codon")
            .selected_text(&state.codon)
            .show_ui(ui, |ui| {
                for codon in &codons {
                    ui.selectable_value(
                        &mut state.codon,
                        codon.clone(),
                        codon,
                    );
                }
            });

        ui.checkbox(&mut state.codon_reverse, "Complemento inverso");

        if ui
            .add_enabled(
                !state.codon.is_empty(),
                egui::Button::new("Insertar codón"),
            )
            .clicked()
        {
            state.error = None;
            insert = Some(oriented(&state.codon, state.codon_reverse));
        }
    });

    insert
}

fn enzyme_panel(ui: &mut egui::Ui, state: &mut InsertState) -> Option<String> {
    let mut insert = None;

    ui.group(|ui| {
        ui.label("Sitio de restricción");

        ui.add(
            egui::TextEdit::singleline(&mut state.enzyme_query)
                .hint_text("Buscar enzima")
                .desired_width(180.0),
        );

        let current_name = ENZYMES
            .get(state.enzyme_idx)
            .map(|e| e.name)
            .unwrap_or("Seleccionar");

        egui::ComboBox::from_id_salt("insert_enzyme")
            .selected_text(current_name)
            .show_ui(ui, |ui| {
                let query = state.enzyme_query.trim().to_ascii_lowercase();

                for (i, enzyme) in ENZYMES.iter().enumerate() {
                    if !enzyme.name.to_ascii_lowercase().contains(&query) {
                        continue;
                    }

                    if ui
                        .selectable_label(
                            state.enzyme_idx == i,
                            format!("{} · {}", enzyme.name, enzyme.site),
                        )
                        .clicked()
                    {
                        state.enzyme_idx = i;
                        state.enzyme_sequence = enzyme.site.clone();
                        state.error = None;
                    }
                }
            });

        ui.label("Secuencia que se insertará");
        ui.add(
            egui::TextEdit::singleline(&mut state.enzyme_sequence)
                .font(egui::TextStyle::Monospace)
                .desired_width(180.0),
        );

        ui.checkbox(&mut state.add_upstream, "Añadir bases 5′");

        ui.add_enabled_ui(state.add_upstream, |ui| {
            ui.add(
                egui::TextEdit::singleline(&mut state.upstream)
                    .font(egui::TextStyle::Monospace)
                    .desired_width(100.0)
                    .hint_text("4–6 nt"),
            );
        });

        ui.checkbox(&mut state.enzyme_reverse, "Complemento inverso");

        if ui.button("Insertar sitio").clicked() {
            let site = normalize(&state.enzyme_sequence);
            let upstream = normalize(&state.upstream);

            let error = if site.is_empty() || !is_dna(&site) {
                Some(
                    "Concreta el sitio con A, C, G y T. \
                     No se insertan automáticamente bases ambiguas.",
                )
            } else if !matches_selected_site(&site, state.enzyme_idx) {
                Some("La secuencia no corresponde al sitio de la enzima elegida.")
            } else if state.add_upstream
                && (!is_dna(&upstream) || !(4..=6).contains(&upstream.len()))
            {
                Some("Las bases adicionales deben ser 4–6 letras A, C, G o T.")
            } else {
                None
            };

            if let Some(message) = error {
                state.error = Some(message.to_owned());
            } else {
                // La orientación afecta al sitio. Las bases adicionales
                // permanecen en el extremo 5′ del fragmento insertado.
                let site = oriented(&site, state.enzyme_reverse);

                insert = Some(if state.add_upstream {
                    format!("{upstream}{site}")
                } else {
                    site
                });

                state.error = None;
            }
        }
    });

    insert
}

fn short_panel(ui: &mut egui::Ui, state: &mut InsertState) -> Option<String> {
    let mut insert = None;

    let entries: Vec<TailKind> = tails::catalog()
        .into_iter()
        .filter(|tail| !matches!(tail, TailKind::Restriction { .. }))
        .collect();

    ui.group(|ui| {
        ui.label("Secuencia corta");

        let selected = if state.short_idx == 0 {
            "Personalizada".to_owned()
        } else {
            entries
                .get(state.short_idx - 1)
                .map(|entry| entry.label().to_owned())
                .unwrap_or_else(|| "Personalizada".to_owned())
        };

        egui::ComboBox::from_id_salt("insert_short_feature")
            .selected_text(selected)
            .show_ui(ui, |ui| {
                if ui
                    .selectable_label(
                        state.short_idx == 0,
                        "Personalizada",
                    )
                    .clicked()
                {
                    state.short_idx = 0;
                }

                for (i, entry) in entries.iter().enumerate() {
                    if ui
                        .selectable_label(
                            state.short_idx == i + 1,
                            entry.label(),
                        )
                        .clicked()
                    {
                        state.short_idx = i + 1;
                        state.short_sequence = entry.tail_sequence();
                        state.error = None;
                    }
                }
            });

        ui.add(
            egui::TextEdit::multiline(&mut state.short_sequence)
                .font(egui::TextStyle::Monospace)
                .desired_width(180.0)
                .desired_rows(3),
        );

        ui.checkbox(&mut state.short_reverse, "Complemento inverso");

        if ui.button("Insertar secuencia").clicked() {
            let sequence = normalize(&state.short_sequence);

            if sequence.is_empty() || !is_dna(&sequence) {
                state.error = Some(
                    "La secuencia corta debe contener solo A, C, G y T."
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

fn codons_for(code_idx: usize, aa: char) -> Vec<String> {
    let bases = [b'T', b'C', b'A', b'G'];

    (0..64)
        .filter(|&idx| CODES[code_idx].aa(idx) == aa)
        .map(|idx| {
            [
                bases[idx / 16] as char,
                bases[(idx / 4) % 4] as char,
                bases[idx % 4] as char,
            ]
            .iter()
            .collect()
        })
        .collect()
}

fn matches_selected_site(sequence: &str, enzyme_idx: usize) -> bool {
    use crate::analysis::iupac::mask;

    let Some(enzyme) = ENZYMES.get(enzyme_idx) else {
        return false;
    };

    sequence.len() == enzyme.site.len()
        && sequence.bytes().zip(enzyme.site.bytes()).all(|(base, pattern)| {
            let base = mask(base);
            let pattern = mask(pattern);
            base != 0 && base & !pattern == 0
        })
}

fn oriented(sequence: &str, reverse: bool) -> String {
    if reverse {
        revcomp(sequence)
    } else {
        sequence.to_owned()
    }
}

fn normalize(sequence: &str) -> String {
    sequence
        .chars()
        .filter(|c| !c.is_whitespace())
        .map(|c| c.to_ascii_uppercase())
        .collect()
}

fn is_dna(sequence: &str) -> bool {
    sequence
        .bytes()
        .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
}

fn aa_label(aa: char) -> &'static str {
    match aa {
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