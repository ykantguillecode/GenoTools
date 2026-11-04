//! Pestaña Primers: condiciones de PCR y lista de oligos.
//!
//! La creación y edición se dibujan desde seqview mediante primer_editor.

use eframe::egui;

use crate::analysis::anneal;
use crate::analysis::tm::{self, TmParams};
use crate::model::primer::Primer;
use crate::model::{SeqKind, Sequence, Strand};
use crate::ui::doc_tabs::DocTab;
use crate::ui::primer_editor::{EditorResult, PrimerEditor};
use crate::ui::seqview::{SeqViewState, TOP_PAD};

#[derive(Default)]
pub struct PrimersState {
    pub items: Vec<Primer>,
    editor: Option<PrimerEditor>,
}

impl PrimersState {
    pub fn next_name(&self, suffix: &str) -> String {
        let mut n = 1;

        loop {
            let name = if suffix.is_empty() {
                format!("P{n}")
            } else {
                format!("P{n}_{suffix}")
            };

            if !self.items.iter().any(|p| p.name == name) {
                return name;
            }

            n += 1;
        }
    }

    pub fn begin_new(&mut self, primer: Primer, code_idx: usize) {
        self.editor = Some(PrimerEditor::new(primer, None, code_idx));
    }

    fn begin_edit(&mut self, index: usize, code_idx: usize) {
        if let Some(primer) = self.items.get(index) {
            self.editor = Some(PrimerEditor::new(
                primer.clone(),
                Some(index),
                code_idx,
            ));
        }
    }

    fn remove(&mut self, index: usize) {
        if index >= self.items.len() {
            return;
        }

        self.items.remove(index);

        if self
            .editor
            .as_ref()
            .is_some_and(|e| e.editing_index() == Some(index))
        {
            self.editor = None;
        } else if let Some(editor) = self.editor.as_mut() {
            editor.removed_before(index);
        }
    }
}

/// Se llama una vez por fotograma desde seqview, no desde la página Primers.
pub fn show_editor(ctx: &egui::Context, view: &mut SeqViewState) {
    let state = &mut view.primers;
    let Some(mut editor) = state.editor.take() else {
        return;
    };

    match editor.show(ctx, &state.items, &view.reaction) {
        Some(EditorResult::Cancel) => {}
        Some(EditorResult::Save { index, primer }) => {
            match index {
                Some(i) => {
                    if let Some(item) = state.items.get_mut(i) {
                        *item = primer;
                    }
                }
                None => state.items.push(primer),
            }

            ctx.request_repaint();
        }
        None => state.editor = Some(editor),
    }
}

pub fn show(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState) {
    ui.add_space(TOP_PAD);

    if seq.kind != SeqKind::Dna {
        ui.weak("Las herramientas de primers disponibles por ahora son para ADN.");
        return;
    }

    reaction_conditions(ui, &mut view.reaction);

    ui.add_space(8.0);

    if ui.button("Añadir primer…").clicked() {
        let primer = Primer {
            name: view.primers.next_name(""),
            sequence: String::new(),
            tail_len: 0,
        };

        view.primers.begin_new(primer, view.code_idx);
    }

    ui.separator();

    let reaction = view.reaction;
    primer_list(ui, seq, view, &reaction);
}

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
            );

            ui.label("Na⁺/K⁺");
            ui.add(
                egui::DragValue::new(&mut r.mono_mm)
                    .speed(1.0)
                    .range(0.0..=1000.0)
                    .suffix(" mM"),
            );

            ui.label("Mg²⁺");
            ui.add(
                egui::DragValue::new(&mut r.mg_mm)
                    .speed(0.1)
                    .range(0.0..=100.0)
                    .suffix(" mM"),
            );

            ui.label("dNTP");
            ui.add(
                egui::DragValue::new(&mut r.dntp_mm)
                    .speed(0.05)
                    .range(0.0..=10.0)
                    .suffix(" mM"),
            )
            .on_hover_text("Suma de los cuatro dNTP.");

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

fn primer_list(
    ui: &mut egui::Ui,
    seq: &Sequence,
    view: &mut SeqViewState,
    reaction: &TmParams,
) {
    ui.label(format!("Primers ({})", view.primers.items.len()));

    if view.primers.items.is_empty() {
        ui.weak("Pulsa «Añadir primer…» para empezar.");
        return;
    }

    ui.weak(
        "Tm y GC de la región de unión. \
         Pulsa el número de sitios para ir a Sequence.",
    );

    let mut remove = None;
    let mut edit = None;
    let mut jump = None;

    egui::ScrollArea::both()
        .id_salt("primers_list_scroll")
        .auto_shrink([false, false])
        .show(ui, |ui| {
            egui::Grid::new("primers_table_editor")
                .num_columns(9)
                .striped(true)
                .spacing([14.0, 8.0])
                .show(ui, |ui| {
                    for title in [
                        "Nombre",
                        "Cola 5′",
                        "Región de unión",
                        "Unión",
                        "GC",
                        "Tm",
                        "Sitios",
                        "Total",
                        "Acciones",
                    ] {
                        ui.label(title);
                    }
                    ui.end_row();

                    for (i, primer) in view.primers.items.iter().enumerate() {
                        let binding = primer.binding_region();

                        ui.label(&primer.name);

                        if primer.tail().is_empty() {
                            ui.weak("—");
                        } else {
                            ui.monospace(primer.tail());
                        }

                        ui.monospace(binding);
                        ui.label(format!("{} nt", binding.len()));

                        let gc = binding
                            .bytes()
                            .filter(|b| matches!(b, b'G' | b'C'))
                            .count();

                        let percent = if binding.is_empty() {
                            0.0
                        } else {
                            gc as f64 * 100.0 / binding.len() as f64
                        };

                        ui.label(format!("{percent:.1}%"));

                        match tm::tm(binding, reaction) {
                            Some(t) => {
                                ui.label(format!("{t:.1} °C"));
                            }
                            None => {
                                ui.label("—");
                            }
                        }

                        let sites = anneal::find_exact(seq, binding);

                        let response = ui
                            .add_enabled(
                                !sites.is_empty(),
                                egui::Button::new(sites.len().to_string())
                                    .frame(false),
                            )
                            .on_hover_ui(|ui| {
                                ui.label("Clic para ir al primer sitio.");

                                for site in &sites {
                                    let arrow =
                                        if site.direction == Strand::Forward {
                                            "→"
                                        } else {
                                            "←"
                                        };

                                    let wrap = if site.wraps_origin(seq.len()) {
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
                            });

                        if response.clicked() {
                            if let Some(site) = sites.first() {
                                jump = Some((
                                    site.start,
                                    site.last_base(seq.len()),
                                ));
                            }
                        }

                        ui.label(format!("{} nt", primer.sequence.len()));

                        ui.horizontal(|ui| {
                            if ui.small_button("Copiar").clicked() {
                                ui.ctx().copy_text(primer.sequence.clone());
                            }

                            if ui.small_button("Editar").clicked() {
                                edit = Some(i);
                            }

                            if ui.small_button("Eliminar").clicked() {
                                remove = Some(i);
                            }
                        });

                        ui.end_row();
                    }
                });
        });

    if let Some((start, last)) = jump {
        view.anchor = Some(start);
        view.head = last;
        view.caret = None;
        view.scroll_to = Some(start);
        view.request_tab = Some(DocTab::Sequence);
        ui.ctx().request_repaint();
    }

    if let Some(index) = edit {
        view.primers.begin_edit(index, view.code_idx);
    }

    if let Some(index) = remove {
        view.primers.remove(index);
    }
}