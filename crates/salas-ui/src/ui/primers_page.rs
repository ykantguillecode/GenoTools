//! Pestaña Primers y ventanas compartidas.
//!
//! DocumentData es el propietario de los oligos y
//! las condiciones de PCR.
//!
//! PrimersState contiene ventanas y controles.
//! PrimerDerived contiene resultados reconstruibles.

use std::sync::Arc;

use crate::ui::theme::palette;
use eframe::egui;

use crate::analysis::anneal::{self, AnnealMatch, MatchOptions, Mismatch};
use crate::analysis::tm::{self, TmParams};
use crate::model::primer::Primer;
use crate::model::{DocumentData, SeqKind, Sequence, Strand, Topology};
use crate::ui::doc_tabs::DocTab;
use crate::ui::primer_designer::{DesignerResult, PrimerDesigner};
use crate::ui::primer_editor::{EditorResult, PrimerEditor};
use crate::ui::sequence_viewer::{PrimerMark, primer_occupied_ranges, primer_tooltip};
use crate::ui::seqview::SeqViewState;

// The "last five" help texts (primers_page.rs:201, primer_preview.rs:278) spell this value.
pub(crate) const THREE_PRIME_WINDOW: usize = 5;
const TOOLTIP_SITE_LIMIT: usize = 30;

// ---------- Datos derivados ----------

pub(crate) struct PrimerSearchResults {
    pub marks: Vec<PrimerMark>,
    pub mismatch_sets: Vec<Vec<Mismatch>>,
    pub hits: Vec<Vec<AnnealMatch>>,
}

struct PrimerSearchCache {
    residues: String,
    kind: SeqKind,
    topology: Topology,
    primers: Vec<Primer>,
    max_mismatches: usize,
    protect_three_prime: bool,
    results: Arc<PrimerSearchResults>,
}

/// Caché reconstruible.
///
/// No contiene la lista original de oligos.
/// La copia de primers de la clave solo permite detectar
/// cambios y no es una segunda fuente de verdad.
#[derive(Default)]
pub(crate) struct PrimerDerived {
    cache: Option<PrimerSearchCache>,
}

impl PrimerDerived {
    pub(crate) fn search_results(
        &mut self,
        sequence: &Sequence,
        primers: &[Primer],
        settings: &PrimersState,
    ) -> Arc<PrimerSearchResults> {
        if let Some(cache) = &self.cache {
            let same_inputs = cache.kind == sequence.kind
                && cache.topology == sequence.topology
                && cache.residues == sequence.residues
                && cache.primers.as_slice() == primers
                && cache.max_mismatches == settings.max_mismatches
                && cache.protect_three_prime == settings.protect_three_prime;

            if same_inputs {
                return Arc::clone(&cache.results);
            }
        }

        let options = MatchOptions {
            max_mismatches: settings.max_mismatches,

            three_prime_window: THREE_PRIME_WINDOW,

            max_three_prime_mismatches: if settings.protect_three_prime {
                Some(0)
            } else {
                None
            },
        };

        let results = Arc::new(build_search_results(sequence, primers, &options));

        self.cache = Some(PrimerSearchCache {
            residues: sequence.residues.clone(),

            kind: sequence.kind,

            topology: sequence.topology,

            primers: primers.to_vec(),

            max_mismatches: settings.max_mismatches,

            protect_three_prime: settings.protect_three_prime,

            results: Arc::clone(&results),
        });

        results
    }
}

// ---------- Estado de interfaz ----------

#[derive(Default)]
pub struct PrimersState {
    editor: Option<PrimerEditor>,
    designer: Option<PrimerDesigner>,

    /// Opciones de exploración, no propiedades del oligo.
    max_mismatches: usize,
    protect_three_prime: bool,

    /// Primer cuyo borrado espera un segundo clic.
    confirm_remove: Option<usize>,

    /// Resultado de la última exportación a CSV.
    status: Option<String>,
    error: Option<String>,
}

impl PrimersState {
    pub fn next_name(&self, items: &[Primer], suffix: &str) -> String {
        let mut number = 1;

        loop {
            let name = if suffix.is_empty() {
                format!("P{number}")
            } else {
                format!("P{number}_{suffix}")
            };

            if !items.iter().any(|primer| primer.name == name) {
                return name;
            }

            number += 1;
        }
    }

    pub fn begin_new(&mut self, primer: Primer, code_idx: usize) {
        self.designer = None;

        self.editor = Some(PrimerEditor::new(primer, None, code_idx));
    }

    fn begin_edit(&mut self, items: &[Primer], index: usize, code_idx: usize) {
        self.confirm_remove = None;

        let Some(primer) = items.get(index).cloned() else {
            return;
        };

        self.designer = None;

        self.editor = Some(PrimerEditor::new(primer, Some(index), code_idx));
    }

    /// Tras deshacer/rehacer los índices del editor pueden apuntar a otro primer.
    pub(crate) fn reset_edit_state(&mut self) {
        self.editor = None;
        self.designer = None;
        self.confirm_remove = None;
    }

    pub(crate) fn begin_design(&mut self, target: std::ops::Range<usize>, items: &[Primer]) {
        self.editor = None;

        self.designer = Some(PrimerDesigner::new(target, items));
    }

    fn click_remove(&mut self, items: &mut Vec<Primer>, index: usize) {
        if self.confirm_remove == Some(index) {
            self.remove(items, index);
        } else {
            self.confirm_remove = Some(index);
        }
    }

    fn remove(&mut self, items: &mut Vec<Primer>, index: usize) {
        self.confirm_remove = None;

        if index >= items.len() {
            return;
        }

        items.remove(index);

        if self
            .editor
            .as_ref()
            .is_some_and(|editor| editor.editing_index() == Some(index))
        {
            self.editor = None;
        } else if let Some(editor) = self.editor.as_mut() {
            editor.removed_before(index);
        }
    }
}

// ---------- Opciones compartidas ----------

pub(crate) fn search_controls(ui: &mut egui::Ui, state: &mut PrimersState, items: &[Primer]) {
    ui.horizontal_wrapped(|ui| {
        ui.label(tr!("Primer binding sites", "Sitios de primers"));
        ui.label(tr!("Max. mismatches", "Desapareamientos máx."));

        ui.add(
            egui::DragValue::new(&mut state.max_mismatches)
                .range(0..=3)
                .speed(0.1),
        )
        .on_hover_text(
            tr!("Zero searches exact sites only. Substitutions are allowed, gaps are not. Options shared between Sequence and Primers.", "Cero busca solo sitios exactos. \
             Se permiten sustituciones, no huecos. \
             Opciones compartidas entre Secuencia y Primers."),
        );

        ui.checkbox(&mut state.protect_three_prime, tr!("Protect 3′ end", "Proteger zona 3′"))
            .on_hover_text(
                tr!("Excludes mismatches in the last five binding bases. A shorter region is protected entirely.", "Excluye desapareamientos en las últimas cinco \
             bases de unión. Si la región es más corta, \
             la protege entera."),
            );

        if state.max_mismatches == 0 {
            ui.weak(tr!("Exact only", "Solo exactos"));
        }
    });

    if state.max_mismatches > 0
        && items
            .iter()
            .any(|primer| primer.binding_region().len() <= state.max_mismatches + 2)
    {
        ui.weak(tr!(
            "Very short primers can produce many approximate sites.",
            "Los primers muy cortos pueden producir \
             muchos sitios aproximados."
        ));
    }
}

// ---------- Construcción de resultados ----------

fn build_search_results(
    sequence: &Sequence,
    primers: &[Primer],
    options: &MatchOptions,
) -> PrimerSearchResults {
    let mut results = PrimerSearchResults {
        marks: Vec::new(),
        mismatch_sets: Vec::new(),
        hits: Vec::with_capacity(primers.len()),
    };

    let mut forward_occupied: Vec<Vec<(i128, i128)>> = Vec::new();

    let mut reverse_occupied: Vec<Vec<(i128, i128)>> = Vec::new();

    for primer in primers {
        let binding = primer.binding_region();

        let mut hits = anneal::find_matches(sequence, binding, options);

        hits.sort_by_key(|hit| {
            (
                hit.mismatch_count(),
                hit.site.start,
                hit.site.direction == Strand::Reverse,
            )
        });

        for hit in &hits {
            let end = hit.site.start + hit.site.len;

            let ranges = if end > sequence.len() {
                vec![(hit.site.start, sequence.len()), (0, end - sequence.len())]
            } else {
                vec![(hit.site.start, end)]
            };

            let visual_ranges = primer_occupied_ranges(
                &hit.site,
                &ranges,
                primer.tail().chars().count(),
                sequence.len(),
            );

            let occupied = match hit.site.direction {
                Strand::Forward => &mut forward_occupied,
                Strand::Reverse => &mut reverse_occupied,
            };

            let free = occupied.iter().position(|lane| {
                visual_ranges.iter().all(|&(start, end)| {
                    lane.iter()
                        .all(|&(other_start, other_end)| end <= other_start || start >= other_end)
                })
            });

            let lane = match free {
                Some(lane) => lane,
                None => {
                    occupied.push(Vec::new());

                    occupied.len() - 1
                }
            };

            occupied[lane].extend(visual_ranges.iter().copied());

            results.marks.push(PrimerMark {
                name: primer.name.clone(),

                tail: primer.tail().to_owned(),

                binding: binding.to_owned(),

                color: primer.color,

                site: hit.site.clone(),

                ranges,
                lane,
            });

            results.mismatch_sets.push(hit.mismatches.clone());
        }

        results.hits.push(hits);
    }

    results
}

// ---------- Tooltip compartido ----------

pub(crate) fn matched_primer_tooltip(
    mark: &PrimerMark,
    mismatches: &[Mismatch],
    template_len: usize,
) -> String {
    let mut text = primer_tooltip(mark, template_len);

    if mismatches.is_empty() {
        text.push_str(tr!("\nExact match", "\nCoincidencia exacta"));

        return text;
    }

    let zone_start = mark.binding.len().saturating_sub(THREE_PRIME_WINDOW);

    let terminal = mismatches
        .iter()
        .filter(|mismatch| mismatch.primer_index >= zone_start)
        .count();

    text.push_str(&trf!(
        "\nMismatches: {} · in 3′ end: {}",
        "\nDesapareamientos: {} · en zona 3′: {}",
        mismatches.len(),
        terminal,
    ));

    for mismatch in mismatches {
        text.push_str(&trf!(
            "\nPrimer {} (5′→3′): {} vs. {} in template · reference {} bp{}",
            "\nPrimer {} (5′→3′): {} frente a {} del molde \
             · referencia {} pb{}",
            mismatch.primer_index + 1,
            mismatch.primer_base,
            mismatch.template_base,
            mismatch.reference_pos + 1,
            if mismatch.primer_index >= zone_start {
                tr!(" · 3′ end", " · zona 3′")
            } else {
                ""
            },
        ));
    }

    text
}

// ---------- Ventanas compartidas ----------

pub(crate) fn show_editor(ctx: &egui::Context, data: &mut DocumentData, view: &mut SeqViewState) {
    let state = &mut view.primers;

    if let Some(mut designer) = state.designer.take() {
        match designer.show(ctx, &data.sequence, &data.reaction, &data.primers) {
            Some(DesignerResult::Cancel) => {
                // Designer closed, don't restore it
                ctx.request_repaint();
            }

            Some(DesignerResult::AddPair { forward, reverse }) => {
                data.primers.push(forward);
                data.primers.push(reverse);

                ctx.request_repaint();
            }

            None => {
                // Still open, restore it
                state.designer = Some(designer);
            }
        }
    }

    let Some(mut editor) = state.editor.take() else {
        return;
    };

    match editor.show(ctx, &data.primers, &data.sequence, &data.reaction) {
        Some(EditorResult::Cancel) => {}

        Some(EditorResult::Save { index, primer }) => {
            match index {
                Some(index) => {
                    if let Some(item) = data.primers.get_mut(index) {
                        *item = primer;
                    }
                }

                None => {
                    data.primers.push(primer);
                }
            }

            ctx.request_repaint();
        }

        None => {
            state.editor = Some(editor);
        }
    }
}

// ---------- Página ----------

pub(crate) fn show(
    ui: &mut egui::Ui,
    data: &mut DocumentData,
    view: &mut SeqViewState,
    derived: &mut PrimerDerived,
) {
    if data.sequence.kind != SeqKind::Dna {
        ui.weak(tr!(
            "Primer tools are currently available for DNA only.",
            "Las herramientas de primers disponibles \
             por ahora son para ADN."
        ));

        return;
    }

    reaction_conditions(ui, &mut data.reaction);

    ui.add_space(8.0);

    search_controls(ui, &mut view.primers, &data.primers);

    ui.add_space(8.0);

    let target = view
        .selection(data.sequence.len())
        .and_then(|span| span.linear(data.sequence.len()))
        .filter(|range| range.end <= data.sequence.len());

    ui.horizontal_wrapped(|ui| {
        if ui.button(tr!("Add primer…", "Añadir primer…")).clicked() {
            let primer = Primer {
                name: view.primers.next_name(&data.primers, ""),
                sequence: String::new(),
                tail_len: 0,
                color: None,
            };

            view.primers.begin_new(primer, view.code_idx);
        }

        let response = ui.add_enabled(
            target.is_some(),
            egui::Button::new(tr!("Design primer pair…", "Diseñar pareja…")),
        );

        if response.clicked()
            && let Some(target) = target.clone()
        {
            view.primers.begin_design(target, &data.primers);
        }

        response.on_hover_text(tr!(
            "First select in Sequence the region that must lie between the primers.",
            "Selecciona primero en Secuencia la región \
             que debe quedar entre los primers."
        ));

        if ui
            .add_enabled(
                !data.primers.is_empty(),
                egui::Button::new(tr!("Export primers (CSV)…", "Exportar primers (CSV)…")),
            )
            .clicked()
        {
            let state = &mut view.primers;
            crate::ui::alignment_results_page::export_text(
                tr!("Export primers", "Exportar primers"),
                &data.sequence.name,
                "primers",
                "csv",
                "CSV",
                &["csv"],
                &primers_csv(&data.primers, &data.reaction),
                &mut state.status,
                &mut state.error,
            );
        }

        if let Some(target) = &target {
            ui.weak(trf!(
                "Target: {}–{} bp",
                "Objetivo: {}–{} pb",
                target.start + 1,
                target.end,
            ));
        } else {
            ui.weak(tr!(
                "Select a region in Sequence to design a primer pair.",
                "Selecciona una región en Secuencia \
                 para diseñar una pareja."
            ));
        }
    });

    if let Some(error) = &view.primers.error {
        ui.colored_label(palette(ui).danger, error);
    } else if let Some(status) = &view.primers.status {
        ui.weak(status);
    }

    ui.separator();

    primer_list(ui, data, view, derived);
}

fn csv_field(value: &str) -> String {
    if value.contains([',', '"', '\n']) {
        format!("\"{}\"", value.replace('"', "\"\""))
    } else {
        value.to_owned()
    }
}

/// CSV con la región de unión: Tm con las condiciones de la reacción y %GC.
pub(crate) fn primers_csv(primers: &[Primer], reaction: &TmParams) -> String {
    let mut csv = String::from("name,sequence,length,binding_tm_c,binding_gc_percent\n");
    for primer in primers {
        let binding = primer.binding_region();
        let tm = tm::tm(binding, reaction)
            .filter(|value| value.is_finite())
            .map_or(String::new(), |value| format!("{value:.1}"));
        let gc = binding
            .bytes()
            .filter(|base| matches!(base.to_ascii_uppercase(), b'G' | b'C'))
            .count() as f64
            * 100.0
            / binding.len().max(1) as f64;
        csv.push_str(&format!(
            "{},{},{},{tm},{gc:.1}\n",
            csv_field(&primer.name),
            csv_field(&primer.sequence.to_ascii_uppercase()),
            primer.sequence.len(),
        ));
    }
    csv
}

// ---------- Condiciones de PCR ----------

fn reaction_conditions(ui: &mut egui::Ui, reaction: &mut TmParams) {
    ui.group(|ui| {
        ui.horizontal_wrapped(|ui| {
            ui.label(tr!("PCR conditions", "Condiciones de PCR"));

            ui.separator();

            ui.label(tr!("Oligo", "Oligonucleótido"));

            ui.add(
                egui::DragValue::new(&mut reaction.oligo_nm)
                    .speed(1.0)
                    .range(0.1..=10_000.0)
                    .suffix(" nM"),
            );

            ui.label(tr!("Na⁺/K⁺", "Na⁺/K⁺"));

            ui.add(
                egui::DragValue::new(&mut reaction.mono_mm)
                    .speed(1.0)
                    .range(0.0..=1000.0)
                    .suffix(" mM"),
            );

            ui.label("Mg²⁺");

            ui.add(
                egui::DragValue::new(&mut reaction.mg_mm)
                    .speed(0.1)
                    .range(0.0..=100.0)
                    .suffix(" mM"),
            );

            ui.label("dNTP");

            ui.add(
                egui::DragValue::new(&mut reaction.dntp_mm)
                    .speed(0.05)
                    .range(0.0..=10.0)
                    .suffix(" mM"),
            )
            .on_hover_text(tr!("Total of all four dNTPs.", "Suma de los cuatro dNTP."));

            if ui.small_button(tr!("Reset", "Restablecer")).clicked() {
                *reaction = TmParams::default();
            }
        });

        if reaction.mono_mm == 0.0 && reaction.mg_mm <= reaction.dntp_mm {
            let p = palette(ui);
            ui.colored_label(
                p.warning,
                tr!(
                    "Tm cannot be calculated: the salt equivalent is zero.",
                    "No se puede calcular la Tm: \
                 la sal equivalente es cero."
                ),
            );
        }
    });
}

// ---------- Lista ----------

fn primer_list(
    ui: &mut egui::Ui,
    data: &mut DocumentData,
    view: &mut SeqViewState,
    derived: &mut PrimerDerived,
) {
    ui.label(format!("Primers ({})", data.primers.len(),));

    if data.primers.is_empty() {
        ui.weak(tr!(
            "Click “Add primer…” or select a region and use “Design primer pair…”.",
            "Pulsa «Añadir primer…» o selecciona \
             una región y usa «Diseñar pareja…»."
        ));

        return;
    }

    ui.weak(
        tr!("Tm and GC of the binding region. Tm assumes a perfect duplex. Click the site count to go to Sequence.", "Tm y GC de la región de unión. \
         La Tm supone un dúplex perfecto. \
         Pulsa el número de sitios para ir a Secuencia."),
    );

    let results = derived.search_results(&data.sequence, &data.primers, &view.primers);

    let confirming = view.primers.confirm_remove;
    let mut acted = false;
    let mut remove = None;
    let mut edit = None;
    let mut jump = None;

    egui::ScrollArea::both()
        .id_salt("primers_list_scroll")
        .auto_shrink([false, false])
        .show(ui, |ui| {
            egui::Grid::new("primers_table_editor")
                .num_columns(11)
                .striped(true)
                .spacing([14.0, 8.0])
                .show(ui, |ui| {
                    for title in [
                        tr!("Name", "Nombre"),
                        tr!("Actions", "Acciones"),
                        tr!("5′ tail", "Cola 5′"),
                        tr!("Binding region", "Región de unión"),
                        tr!("Binding", "Unión"),
                        "GC",
                        tr!("Ideal Tm", "Tm ideal"),
                        tr!("Exact", "Exactos"),
                        tr!("Approx.", "Aprox."),
                        tr!("Sites", "Sitios"),
                        "Total",
                    ] {
                        ui.label(title);
                    }

                    ui.end_row();

                    for (index, primer) in data.primers.iter().enumerate() {
                        let binding = primer.binding_region();

                        let sites = &results.hits[index];

                        let exact = sites.iter().filter(|hit| hit.is_exact()).count();

                        ui.horizontal(|ui| {
                            if let Some([red, green, blue]) = primer.color {
                                let (rect, response) = ui.allocate_exact_size(
                                    egui::vec2(12.0, 12.0),
                                    egui::Sense::hover(),
                                );

                                ui.painter().rect_filled(
                                    rect,
                                    egui::CornerRadius::same(2),
                                    egui::Color32::from_rgb(red, green, blue),
                                );

                                response.widget_info(|| {
                                    egui::WidgetInfo::labeled(
                                        egui::Role::Image,
                                        true,
                                        trf!(
                                            "Custom color of primer {}",
                                            "Color personalizado del primer {}",
                                            primer.name
                                        ),
                                    )
                                });
                                response.on_hover_text(
                                    tr!("Custom primer color", "Color personalizado \
                                 del primer"),
                                );
                            }

                            ui.label(&primer.name);
                        });

                        ui.horizontal(|ui| {
                            if crate::ui::layout::svg_action(ui, crate::ui::icons::copy(), tr!("Copy", "Copiar")).clicked() {
                                ui.ctx().copy_text(primer.sequence.clone());
                                acted = true;
                            }

                            if ui.small_button(tr!("Edit", "Editar")).clicked() {
                                edit = Some(index);
                            }

                            // Los primers no entran en el historial: se confirma.
                            let button = if confirming == Some(index) {
                                egui::Button::new(
                                    egui::RichText::new(tr!("Confirm", "Confirmar"))
                                        .color(palette(ui).danger),
                                )
                            } else {
                                egui::Button::new(tr!("Remove", "Eliminar"))
                            };
                            if ui.add(button.small()).clicked() {
                                remove = Some(index);
                            }
                        });

                        if primer.tail().is_empty() {
                            ui.weak("—");
                        } else {
                            ui.monospace(primer.tail());
                        }

                        ui.monospace(binding);

                        ui.label(format!("{} nt", binding.len(),));

                        let gc = binding
                            .bytes()
                            .filter(|base| matches!(base.to_ascii_uppercase(), b'G' | b'C'))
                            .count();

                        let percent = if binding.is_empty() {
                            0.0
                        } else {
                            gc as f64 * 100.0 / binding.len() as f64
                        };

                        ui.label(format!("{percent:.1}%",));

                        match tm::tm(binding, &data.reaction).filter(|value| value.is_finite()) {
                            Some(value) => {
                                ui.label(format!("{value:.1} °C",));
                            }

                            None => {
                                ui.label("—");
                            }
                        }

                        ui.label(exact.to_string());

                        ui.label((sites.len() - exact).to_string());

                        let response = ui
                            .add_enabled(
                                !sites.is_empty(),
                                egui::Button::new(sites.len().to_string()).frame(false),
                            )
                            .on_hover_ui(|ui| {
                                ui.label(
                                    tr!("Click to go to the best site: exact first, then fewest mismatches.", "Clic para ir al mejor sitio: \
                                 exactos primero, después \
                                 menos desapareamientos."),
                                );

                                ui.weak(
                                    tr!("Each direction counts as a separate site.", "Cada dirección cuenta \
                                 como sitio independiente."),
                                );

                                for hit in sites.iter().take(TOOLTIP_SITE_LIMIT) {
                                    let arrow = match hit.site.direction {
                                        Strand::Forward => "→",
                                        Strand::Reverse => "←",
                                    };

                                    let wrap = if hit.site.wraps_origin(data.sequence.len()) {
                                        tr!(" · crosses the origin", " · cruza el origen")
                                    } else {
                                        ""
                                    };

                                    ui.label(trn!(
    hit.mismatch_count(),
    "{}..{} {} · {} mismatch · {} in 3′ end{}",
    "{}..{} {} · {} mismatches · {} in 3′ end{}",
    "{}..{} {} · {} desapareamiento · {} en zona 3′{}",
    "{}..{} {} · {} desapareamientos · {} en zona 3′{}",
    hit.site.start + 1,
    hit.site.last_base(data.sequence.len()) + 1,
    arrow,
    hit.mismatch_count(),
    hit.three_prime_mismatches,
    wrap
));
                                }

                                if sites.len() > TOOLTIP_SITE_LIMIT {
                                    ui.weak(trn!(
    sites.len() - TOOLTIP_SITE_LIMIT,
    "… and {} more site",
    "… and {} more sites",
    "… y {} sitio más",
    "… y {} sitios más",
    sites.len() - TOOLTIP_SITE_LIMIT
));
                                }
                            });

                        if response.clicked()
                            && let Some(hit) = sites.first()
                        {
                            jump = Some(hit.site.clone());
                        }

                        ui.label(format!("{} nt", primer.sequence.len(),));

                        ui.end_row();
                    }
                });
        });

    if jump.is_some() || edit.is_some() || acted {
        view.primers.confirm_remove = None;
    }

    if let Some(site) = jump {
        view.caret = None;

        if site.wraps_origin(data.sequence.len()) {
            let n = data.sequence.len();
            view.select_span(
                crate::model::Span {
                    start: site.start,
                    len: site.len,
                },
                n,
            );
        } else {
            view.select(site.start, site.last_base(data.sequence.len()));
        }

        view.scroll_to = Some(site.start);

        view.request_tab = Some(DocTab::Sequence);

        ui.ctx().request_repaint();
    }

    if let Some(index) = edit {
        view.primers.begin_edit(&data.primers, index, view.code_idx);
    }

    if let Some(index) = remove {
        view.primers.click_remove(&mut data.primers, index);
    }
}

// ---------- Tests ----------

#[cfg(test)]
mod tests {

    #[test]
    fn primers_csv_quotes_fields_and_reports_binding_gc() {
        let primer = Primer {
            name: "F,1".to_owned(),
            sequence: "ACGTACGTACGTACGTACGT".to_owned(),
            tail_len: 0,
            color: None,
        };
        let csv = primers_csv(&[primer], &TmParams::default());
        let mut lines = csv.lines();

        assert_eq!(
            lines.next(),
            Some("name,sequence,length,binding_tm_c,binding_gc_percent")
        );
        let row = lines.next().unwrap();
        assert!(row.starts_with("\"F,1\",ACGTACGTACGTACGTACGT,20,"), "{row}");
        assert!(row.ends_with(",50.0"), "{row}");
    }
    use super::*;

    use crate::ui::sequence_viewer::primer_lane_counts;

    struct Fixture {
        settings: PrimersState,
        items: Vec<Primer>,
        derived: PrimerDerived,
    }

    impl Fixture {
        fn new(binding: &str) -> Self {
            Self {
                settings: PrimersState::default(),

                items: vec![Primer {
                    name: "P1".to_owned(),
                    sequence: binding.to_owned(),
                    tail_len: 0,
                    color: None,
                }],

                derived: PrimerDerived::default(),
            }
        }

        fn results(&mut self, sequence: &Sequence) -> Arc<PrimerSearchResults> {
            self.derived
                .search_results(sequence, &self.items, &self.settings)
        }
    }

    fn template(residues: &str, circular: bool) -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.residues = residues.to_owned();

        sequence.topology = if circular {
            Topology::Circular
        } else {
            Topology::Linear
        };

        sequence
    }

    #[test]
    fn primers_table_headers_follow_the_language() {
        use egui_kittest::kittest::Queryable;
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(700.0, 120.0))
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui_state(
                |ui, reaction: &mut TmParams| reaction_conditions(ui, reaction),
                TmParams::default(),
            );
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        harness.run();
        let found = harness.query_by_label("Oligonucleótido").is_some();
        crate::i18n::set_lang(crate::i18n::Lang::En);
        assert!(found);
    }

    #[test]
    fn removing_a_primer_needs_a_second_click() {
        let mut fixture = Fixture::new("ACGT");

        fixture.settings.click_remove(&mut fixture.items, 0);
        assert_eq!(fixture.items.len(), 1);

        fixture.settings.click_remove(&mut fixture.items, 0);
        assert!(fixture.items.is_empty());
        assert_eq!(fixture.settings.confirm_remove, None);
    }

    #[test]
    fn default_search_is_exact() {
        let sequence = template("AACG", false);

        let mut fixture = Fixture::new("AATG");

        assert!(fixture.results(&sequence).hits[0].is_empty());
    }

    #[test]
    fn unchanged_input_reuses_results() {
        let sequence = template("AACG", false);

        let mut fixture = Fixture::new("AACG");

        let first = fixture.results(&sequence);

        let second = fixture.results(&sequence);

        assert!(Arc::ptr_eq(&first, &second,));
    }

    #[test]
    fn changing_limit_invalidates_cache() {
        let sequence = template("AACG", false);

        let mut fixture = Fixture::new("AATG");

        let first = fixture.results(&sequence);

        fixture.settings.max_mismatches = 1;

        let second = fixture.results(&sequence);

        assert!(!Arc::ptr_eq(&first, &second,));

        assert_eq!(second.hits[0].len(), 1,);
    }

    #[test]
    fn same_length_sequence_edit_invalidates_cache() {
        let mut sequence = template("AACG", false);

        let mut fixture = Fixture::new("AACG");

        fixture.results(&sequence);

        sequence.residues = "AATG".to_owned();

        assert!(fixture.results(&sequence).hits[0].is_empty());
    }

    #[test]
    fn changing_color_refreshes_marks() {
        let sequence = template("AACG", false);

        let mut fixture = Fixture::new("AACG");

        let first = fixture.results(&sequence);

        fixture.items[0].color = Some([180, 90, 220]);

        let second = fixture.results(&sequence);

        assert!(!Arc::ptr_eq(&first, &second,));

        assert_eq!(second.marks[0].color, Some([180, 90, 220]),);
    }

    #[test]
    fn tail_is_excluded_from_search() {
        let sequence = template("AACG", false);

        let mut fixture = Fixture::new("GGAACG");

        fixture.items[0].tail_len = 2;

        let results = fixture.results(&sequence);

        assert_eq!(results.hits[0].len(), 1,);

        assert_eq!(results.marks[0].tail, "GG",);
    }

    #[test]
    fn protection_excludes_terminal_mismatch() {
        let sequence = template("AACG", false);

        let mut fixture = Fixture::new("AACT");

        fixture.settings.max_mismatches = 1;

        assert_eq!(fixture.results(&sequence).hits[0].len(), 1,);

        fixture.settings.protect_three_prime = true;

        assert!(fixture.results(&sequence).hits[0].is_empty());
    }

    #[test]
    fn circular_hit_uses_two_ranges() {
        let sequence = template("GAAAC", true);

        let mut fixture = Fixture::new("ACGA");

        let results = fixture.results(&sequence);

        assert_eq!(results.marks[0].ranges, vec![(3, 5), (0, 2)],);

        assert_eq!(primer_lane_counts(&results.marks,), (1, 0),);
    }

    #[test]
    fn circular_directions_have_independent_lanes() {
        let sequence = template("GAAAC", true);

        let mut fixture = Fixture::new("ACGA");

        fixture.items.push(Primer {
            sequence: "TCGT".to_owned(),
            ..fixture.items[0].clone()
        });

        let results = fixture.results(&sequence);

        assert_eq!(primer_lane_counts(&results.marks), (1, 1));
    }

    #[test]
    fn exact_site_precedes_approximate_site() {
        let sequence = template("AATGAACG", false);

        let mut fixture = Fixture::new("AACG");

        fixture.settings.max_mismatches = 1;

        let results = fixture.results(&sequence);

        assert!(results.hits[0][0].is_exact());

        assert_eq!(results.hits[0][0].site.start, 4,);
    }

    #[test]
    fn overlapping_sites_use_different_lanes() {
        let sequence = template("AAAAA", false);

        let mut fixture = Fixture::new("AAA");

        let results = fixture.results(&sequence);

        assert_eq!(primer_lane_counts(&results.marks,), (3, 0),);
    }

    #[test]
    fn topology_change_invalidates_cache() {
        let mut sequence = template("GAAAC", false);

        let mut fixture = Fixture::new("ACGA");

        assert!(fixture.results(&sequence).hits[0].is_empty());

        sequence.topology = Topology::Circular;

        assert_eq!(fixture.results(&sequence).hits[0].len(), 1,);
    }

    #[test]
    fn opening_designer_closes_editor() {
        let mut fixture = Fixture::new("AACG");

        fixture.settings.begin_new(fixture.items[0].clone(), 0);

        fixture.settings.begin_design(20..40, &fixture.items);

        assert!(fixture.settings.editor.is_none());

        assert!(fixture.settings.designer.is_some());
    }

    #[test]
    fn opening_editor_closes_designer() {
        let mut fixture = Fixture::new("AACG");

        fixture.settings.begin_design(20..40, &fixture.items);

        fixture.settings.begin_new(fixture.items[0].clone(), 0);

        assert!(fixture.settings.designer.is_none());

        assert!(fixture.settings.editor.is_some());
    }

    #[test]
    fn editing_existing_primer_uses_document_items() {
        let mut fixture = Fixture::new("AACG");

        fixture.settings.begin_edit(&fixture.items, 0, 0);

        assert_eq!(
            fixture.settings.editor.as_ref().unwrap().editing_index(),
            Some(0),
        );
    }
}
