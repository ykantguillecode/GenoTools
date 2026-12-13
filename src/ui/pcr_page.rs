//! Pestaña de simulación de PCR clásica.
//!
//! Solo muestra resultados: la creación del documento es una acción
//! explícita sobre una pareja aceptada. Los productos rechazados se
//! listan con su motivo para que la decisión sea visible.

use std::path::PathBuf;
use std::sync::Arc;

use crate::ui::layout;
use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame;
use eframe::egui;

use crate::analysis::anneal::Mismatch;
use crate::analysis::pcr::{self, PcrOptions, PcrProduct};
use crate::analysis::tm::TmParams;
use crate::model::primer::Primer;
use crate::model::provenance::{PcrProvenance, fingerprint};
use crate::model::{DocumentData, Provenance, SeqKind, Sequence, Topology};
use crate::ui::doc_tabs::DocTab;
use crate::ui::seqview::DocumentDerived;
use crate::ui::seqview::{Document, SeqViewState};

/// Número máximo de parejas dibujadas en la tabla.
const MAX_LISTED: usize = 200;

/// Número máximo de carriles PCR que se pueden añadir al gel.
const MAX_PCR_LANES: usize = 8;

// ---------- Estado de interfaz ----------

/// Producto aceptado añadido al gel.
///
/// Guarda la huella de la plantilla para no dibujar carriles obsoletos
/// después de editar la secuencia.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct PcrLane {
    pub label: String,
    pub template_start: usize,
    pub span_len: usize,
    pub product_len: usize,
    pub template_fingerprint: String,
    pub template_topology: Topology,
    pub template_kind: SeqKind,
}

impl PcrLane {
    fn from_product(template: &Sequence, product: &PcrProduct, label: String) -> Self {
        Self {
            label,

            template_start: product.template_start,
            span_len: product.span_len,
            product_len: product.product_len(),

            template_fingerprint: fingerprint(&template.residues),
            template_topology: template.topology,
            template_kind: template.kind,
        }
    }
}

pub(crate) struct PcrState {
    pub(crate) forward: Option<usize>,
    pub(crate) reverse: Option<usize>,

    pub(crate) options: PcrOptions,

    /// Las parejas rechazadas se muestran con su motivo.
    pub(crate) show_rejected: bool,

    pub(crate) selected: Option<usize>,

    /// Carriles PCR añadidos al gel.
    lanes: Vec<PcrLane>,
}

impl Default for PcrState {
    fn default() -> Self {
        Self {
            forward: None,
            reverse: None,

            options: PcrOptions::default(),

            show_rejected: true,

            selected: None,

            lanes: Vec::new(),
        }
    }
}

impl PcrState {
    pub(crate) fn lanes(&self) -> &[PcrLane] {
        &self.lanes
    }

    /// Añade un carril. Devuelve `false` si ya existía o se alcanzó el límite.
    pub(crate) fn add_lane(&mut self, lane: PcrLane) -> bool {
        if self.lanes.len() >= MAX_PCR_LANES {
            return false;
        }

        let duplicate = self.lanes.iter().any(|existing| {
            existing.template_start == lane.template_start
                && existing.span_len == lane.span_len
                && existing.product_len == lane.product_len
        });

        if duplicate {
            return false;
        }

        self.lanes.push(lane);

        true
    }

    pub(crate) fn remove_lane(&mut self, index: usize) {
        if index < self.lanes.len() {
            self.lanes.remove(index);
        }
    }

    /// Descarta carriles que pertenecen a otra versión de la plantilla.
    pub(crate) fn retain_for_template(&mut self, template: &Sequence) {
        let fingerprint = fingerprint(&template.residues);

        self.lanes.retain(|lane| {
            lane.template_fingerprint == fingerprint
                && lane.template_topology == template.topology
                && lane.template_kind == template.kind
        });
    }
}

// ---------- Resultados derivados ----------

/// Resultado reconstruible de una simulación.
pub(crate) struct PcrResult {
    pub products: Vec<PcrProduct>,

    pub error: Option<String>,
}

struct PcrCache {
    residues: String,
    kind: SeqKind,
    topology: Topology,
    primers: Vec<Primer>,
    forward: usize,
    reverse: usize,
    options: PcrOptions,
    reaction: TmParams,
    revision: Option<u64>,
    lang: crate::i18n::Lang,
    results: Arc<PcrResult>,
}

/// Entradas de secuencia, primers y reacción para la simulación.
pub(crate) struct PcrParts<'a> {
    pub sequence: &'a Sequence,
    pub primers: &'a [Primer],
    pub reaction: &'a TmParams,
}

/// Caché de la simulación, invalidada por plantilla, primers u opciones.
#[derive(Default)]
pub(crate) struct PcrDerived {
    cache: Option<PcrCache>,
}

impl PcrDerived {
    #[cfg(test)]
    fn results(
        &mut self,
        data: &DocumentData,
        state: &PcrState,
        forward: usize,
        reverse: usize,
    ) -> Arc<PcrResult> {
        self.results_for_parts(
            PcrParts {
                sequence: &data.sequence,
                primers: &data.primers,
                reaction: &data.reaction,
            },
            state,
            forward,
            reverse,
            None,
        )
    }

    /// Variante compartida por la pestaña PCR y el panel PCR del mapa.
    ///
    /// El mapa usa la misma cache, así que abrir ambos paneles no repite
    /// la simulación en cada frame.
    pub(crate) fn results_for_parts(
        &mut self,
        parts: PcrParts<'_>,
        state: &PcrState,
        forward: usize,
        reverse: usize,
        revision: Option<u64>,
    ) -> Arc<PcrResult> {
        let PcrParts {
            sequence,
            primers,
            reaction,
        } = parts;

        if let Some(cache) = &self.cache {
            let same_sequence = match revision {
                Some(revision) => cache.revision == Some(revision),
                None => cache.residues == sequence.residues,
            };

            if same_sequence
                && cache.kind == sequence.kind
                && cache.topology == sequence.topology
                && cache.primers == primers
                && cache.forward == forward
                && cache.reverse == reverse
                && cache.options == state.options
                && cache.reaction == *reaction
                && cache.lang == crate::i18n::lang()
            {
                return Arc::clone(&cache.results);
            }
        }

        let result = match pcr::simulate(
            sequence,
            &primers[forward],
            &primers[reverse],
            reaction,
            &state.options,
        ) {
            Ok(products) => PcrResult {
                products,
                error: None,
            },

            Err(error) => PcrResult {
                products: Vec::new(),
                error: Some(error.to_string()),
            },
        };

        let results = Arc::new(result);

        self.cache = Some(PcrCache {
            residues: sequence.residues.clone(),
            kind: sequence.kind,
            topology: sequence.topology,
            primers: primers.to_vec(),
            forward,
            reverse,
            options: state.options.clone(),
            reaction: *reaction,
            revision,
            lang: crate::i18n::lang(),
            results: Arc::clone(&results),
        });

        results
    }
}

// ---------- Interfaz ----------

pub(crate) fn show(
    ui: &mut egui::Ui,
    data: &DocumentData,
    view: &mut SeqViewState,
    derived: &mut DocumentDerived,
    template_source: Option<PathBuf>,
) -> Option<Document> {
    if data.sequence.kind != SeqKind::Dna {
        ui.weak(tr!(
            "PCR is only available for DNA sequences.",
            "La PCR solo está disponible para secuencias de ADN."
        ));

        return None;
    }

    // Read before the fields: Enter that commits a value must not open the product.
    let enter = window_frame::is_front_window(ui) && window_frame::enter_is_free(ui.ctx());
    // No large floor: the footer must stay visible in short windows.
    let body_height = (ui.available_height() - 56.0).max(40.0);

    egui::ScrollArea::vertical()
        .id_salt("pcr_body")
        .max_height(body_height)
        .auto_shrink([false, true])
        .scroll_bar_visibility(egui::scroll_area::ScrollBarVisibility::AlwaysVisible)
        .show(ui, |ui| {
            ui.add_space(spacing::SP_XS);

            ui.horizontal_wrapped(|ui| {
                ui.label(
                    egui::RichText::new(tr!("Standard PCR", "PCR clásica"))
                        .family(crate::ui::fonts::bold()),
                );
                ui.weak(trf!(
                    "· Template: {} · {} · {} bp",
                    "· Plantilla: {} · {} · {} pb",
                    data.sequence.name,
                    data.sequence.topology.label(),
                    data.sequence.len(),
                ));
            });

            let primer_count = data.primers.len();

            if primer_count < 2 {
                ui.add_space(spacing::SP_SM);

                ui.weak(tr!(
                    "At least two primers saved in the document are required.",
                    "Se necesitan al menos dos primers guardados en el documento."
                ));

                if ui
                    .link(tr!("Go to the Primers tab", "Ir a la pestaña Primers"))
                    .clicked()
                {
                    view.request_tab = Some(DocTab::Primers);
                }

                return;
            }

            let forward_index = derived
                .pcr_state
                .forward
                .filter(|&index| index < primer_count)
                .unwrap_or(0);

            let reverse_index = derived
                .pcr_state
                .reverse
                .filter(|&index| index < primer_count)
                .unwrap_or(if primer_count > 1 { 1 } else { 0 });

            derived.pcr_state.forward = Some(forward_index);
            derived.pcr_state.reverse = Some(reverse_index);

            ui.add_space(spacing::SP_XS);

            let compact_primers = ui.available_width() < 430.0;
            let forward_caption = if compact_primers {
                "F:"
            } else {
                tr!("Forward primer:", "Primer directo:")
            };
            let reverse_caption = if compact_primers {
                "R:"
            } else {
                tr!("Reverse primer:", "Primer inverso:")
            };

            ui.horizontal_wrapped(|ui| {
                ui.label(forward_caption)
                    .on_hover_text(tr!("Forward primer", "Primer directo"));

                egui::ComboBox::from_id_salt("pcr_forward_primer")
                    .selected_text(primer_label(&data.primers[forward_index]))
                    .show_ui(ui, |ui| {
                        for (index, primer) in data.primers.iter().enumerate() {
                            if ui
                                .selectable_label(forward_index == index, primer_label(primer))
                                .clicked()
                            {
                                derived.pcr_state.forward = Some(index);
                                derived.pcr_state.selected = None;
                            }
                        }
                    });

                ui.label(reverse_caption)
                    .on_hover_text(tr!("Reverse primer", "Primer inverso"));

                egui::ComboBox::from_id_salt("pcr_reverse_primer")
                    .selected_text(primer_label(&data.primers[reverse_index]))
                    .show_ui(ui, |ui| {
                        for (index, primer) in data.primers.iter().enumerate() {
                            if ui
                                .selectable_label(reverse_index == index, primer_label(primer))
                                .clicked()
                            {
                                derived.pcr_state.reverse = Some(index);
                                derived.pcr_state.selected = None;
                            }
                        }
                    });
            });

            if forward_index == reverse_index {
                ui.weak(tr!(
                    "The same oligo is selected as forward and reverse.",
                    "Se ha elegido el mismo oligo como directo e inverso."
                ));
            }

            ui.add_space(spacing::SP_XS);

            if ui.available_width() < 430.0 {
                layout::collapsing_header(
                    ui,
                    tr!("Reaction options", "Opciones de reacción"),
                    "pcr_options_open",
                    false,
                    |ui| options_ui(ui, &mut derived.pcr_state),
                );
            } else {
                options_ui(ui, &mut derived.pcr_state);
            }

            if derived.pcr_state.options.min_product > derived.pcr_state.options.max_product {
                derived.pcr_state.options.max_product = derived.pcr_state.options.min_product;
            }

            let forward_index = derived.pcr_state.forward.unwrap_or(0).min(primer_count - 1);
            let reverse_index = derived.pcr_state.reverse.unwrap_or(0).min(primer_count - 1);

            let results = derived.pcr.results_for_parts(
                PcrParts {
                    sequence: &data.sequence,
                    primers: &data.primers,
                    reaction: &data.reaction,
                },
                &derived.pcr_state,
                forward_index,
                reverse_index,
                Some(derived.content_revision),
            );

            let p = palette(ui);

            if let Some(error) = &results.error {
                ui.add_space(spacing::SP_SM);
                ui.colored_label(p.danger, error);

                return;
            }

            if results.products.is_empty() {
                ui.add_space(spacing::SP_SM);
                ui.weak(tr!(
                    "No compatible site pairs for these primers.",
                    "No hay parejas de sitios compatibles con estos primers."
                ));

                return;
            }

            let accepted = results
                .products
                .iter()
                .filter(|product| product.accepted())
                .count();

            ui.add_space(spacing::SP_XS);

            ui.weak(format!(
                "{}; {}",
                trn!(
                    results.products.len(),
                    "{} site pair",
                    "{} site pairs",
                    "{} pareja de sitios",
                    "{} parejas de sitios",
                    results.products.len()
                ),
                trn!(
                    accepted,
                    "{} accepted",
                    "{} accepted",
                    "{} aceptada",
                    "{} aceptadas",
                    accepted
                )
            ));

            let selected = derived
                .pcr_state
                .selected
                .filter(|&index| index < results.products.len())
                .or_else(|| {
                    results
                        .products
                        .iter()
                        .position(|product| product.accepted())
                })
                .or(Some(0));

            derived.pcr_state.selected = selected;

            let mut visible = Vec::new();

            for (index, product) in results.products.iter().enumerate() {
                if product.accepted() || derived.pcr_state.show_rejected {
                    visible.push(index);
                }
            }

            let total_visible = visible.len();

            visible.truncate(MAX_LISTED);

            egui::ScrollArea::both()
                .id_salt("pcr_candidates")
                .max_height(230.0)
                .auto_shrink([false, false])
                .show(ui, |ui| {
                    egui::Grid::new("pcr_candidate_grid")
                        .striped(true)
                        .show(ui, |ui| {
                            for title in [
                                "#",
                                tr!("Forward", "Directo"),
                                tr!("Reverse", "Inverso"),
                                tr!("Length", "Longitud"),
                                tr!("Mism.", "Dif."),
                                "3′",
                                "Tm (Δ)",
                                tr!("Status", "Estado"),
                            ] {
                                ui.label(
                                    egui::RichText::new(title).family(crate::ui::fonts::bold()),
                                );
                            }

                            ui.end_row();

                            for &index in &visible {
                                let Some(product) = results.products.get(index) else {
                                    continue;
                                };

                                if ui
                                    .selectable_label(
                                        derived.pcr_state.selected == Some(index),
                                        format!("{}", index + 1),
                                    )
                                    .clicked()
                                {
                                    derived.pcr_state.selected = Some(index);
                                }

                                ui.monospace(format!("{}", product.forward_site.start + 1));
                                ui.monospace(format!("{}", product.reverse_site.start + 1));
                                ui.monospace(trf!("{} bp", "{} pb", product.product_len()));

                                ui.monospace(format!(
                                    "{}/{}",
                                    product.forward_mismatches.len(),
                                    product.reverse_mismatches.len(),
                                ));

                                ui.monospace(format!(
                                    "{}/{}",
                                    product.forward_three_prime_mismatches(
                                        derived.pcr_state.options.three_prime_window
                                    ),
                                    product.reverse_three_prime_mismatches(
                                        derived.pcr_state.options.three_prime_window
                                    ),
                                ));

                                let tm = match (product.tm_forward, product.tm_reverse) {
                                    (Some(forward), Some(reverse)) => {
                                        format!(
                                            "{forward:.1}/{reverse:.1} (Δ{:.1})",
                                            (forward - reverse).abs()
                                        )
                                    }

                                    (Some(forward), None) => format!("{forward:.1}/—"),

                                    (None, Some(reverse)) => format!("—/{reverse:.1}"),

                                    (None, None) => "—".to_owned(),
                                };

                                ui.monospace(tm);

                                if product.accepted() {
                                    ui.colored_label(p.success, tr!("Accepted", "Aceptado"));
                                } else {
                                    let reason = product
                                        .rejection
                                        .as_ref()
                                        .map(|reason| reason.to_string())
                                        .unwrap_or_else(|| tr!("rejected", "rechazado").to_owned());

                                    ui.weak(reason);
                                }

                                ui.end_row();
                            }
                        });
                });

            if total_visible > visible.len() {
                ui.weak(trf!(
                    "Showing the first {} of {} pairs.",
                    "Mostrando las primeras {} de {} parejas.",
                    visible.len(),
                    total_visible,
                ));
            }

            let Some(selected_index) = derived.pcr_state.selected else {
                return;
            };
            let Some(product) = results.products.get(selected_index) else {
                return;
            };

            ui.separator();

            product_details(
                ui,
                data,
                product,
                &data.primers[forward_index],
                &data.primers[reverse_index],
                derived.pcr_state.options.three_prime_window,
            );
        });

    if data.primers.len() < 2 {
        return None;
    }

    let forward_index = derived
        .pcr_state
        .forward
        .filter(|&index| index < data.primers.len())
        .unwrap_or(0);
    let reverse_index = derived
        .pcr_state
        .reverse
        .filter(|&index| index < data.primers.len())
        .unwrap_or(1);

    let results = derived.pcr.results_for_parts(
        PcrParts {
            sequence: &data.sequence,
            primers: &data.primers,
            reaction: &data.reaction,
        },
        &derived.pcr_state,
        forward_index,
        reverse_index,
        Some(derived.content_revision),
    );

    if results.error.is_some() || results.products.is_empty() {
        return None;
    }

    let selected_index = derived.pcr_state.selected?;
    let product = results.products.get(selected_index)?;
    let mut new_document = None;

    let can_open = product.accepted() && product.sequence.is_some();
    let can_add_lane = can_open && derived.pcr_state.lanes().len() < MAX_PCR_LANES;

    let disabled_reason = if !product.accepted() {
        tr!(
            "Only accepted products can be added.",
            "Solo se pueden añadir productos aceptados."
        )
    } else if !can_open {
        tr!(
            "The product has no valid sequence.",
            "El producto no tiene una secuencia válida."
        )
    } else {
        tr!(
            "Maximum number of PCR lanes reached.",
            "Máximo de carriles PCR alcanzado."
        )
    };

    let compact_actions = ui.available_width() < 430.0;
    let open_label = if compact_actions {
        tr!("Open product", "Abrir producto")
    } else {
        tr!("Open product as document", "Abrir producto como documento")
    };
    let lane_label = if compact_actions {
        tr!("Add to gel", "Añadir al gel")
    } else {
        add_lane_label()
    };

    ui.separator();
    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
        ui.spacing_mut().item_spacing.x = spacing::SP_SM;

        let open_clicked =
            layout::action_button(ui, open_label, layout::ActionKind::Primary, can_open)
                .on_disabled_hover_text(tr!(
                    "Only accepted products can be opened.",
                    "Solo se pueden abrir productos aceptados."
                ))
                .clicked();

        if open_clicked || (enter && can_open) {
            match PcrProvenance::from_product(
                &data.sequence,
                template_source.clone(),
                &data.primers[forward_index],
                &data.primers[reverse_index],
                product,
                &derived.pcr_state.options,
            ) {
                Ok(provenance) => {
                    new_document = product_document(data, product, provenance);

                    if new_document.is_none() {
                        derived.pending_message = Some(Err(tr!(
                            "The product has no valid sequence.",
                            "El producto no tiene una secuencia válida."
                        )
                        .to_owned()));
                    }
                }

                Err(error) => derived.pending_message = Some(Err(error)),
            }
        }

        if layout::action_button(ui, lane_label, layout::ActionKind::Secondary, can_add_lane)
            .on_disabled_hover_text(disabled_reason)
            .clicked()
        {
            let lane = PcrLane::from_product(
                &data.sequence,
                product,
                format!("PCR {}", product.template_start + 1),
            );

            derived.pending_message = Some(if derived.pcr_state.add_lane(lane) {
                Ok(tr!("PCR lane added to the gel.", "Carril PCR añadido al gel.").to_owned())
            } else {
                Err(tr!(
                    "That product is already on the gel.",
                    "Ese producto ya está en el gel."
                )
                .to_owned())
            });
        }

        if !derived.pcr_state.lanes().is_empty() && ui.link(view_gel_label()).clicked() {
            view.request_tab = Some(DocTab::Digest);
        }
    });

    new_document
}

fn add_lane_label() -> &'static str {
    tr!("Add lane to gel", "Añadir carril al gel")
}

fn view_gel_label() -> &'static str {
    tr!("View gel", "Ver gel")
}

fn primer_label(primer: &Primer) -> String {
    format!("{} ({} nt)", primer.name, primer.binding_len())
}

fn options_ui(ui: &mut egui::Ui, state: &mut PcrState) {
    layout::form_grid(ui, |ui| {
        ui.label(tr!("Max. mismatches", "Desapareamientos máx."))
            .on_hover_text(tr!(
                "Maximum mismatches in each binding region.",
                "Desapareamientos máximos en cada región de unión."
            ));
        ui.add(
            egui::DragValue::new(&mut state.options.max_mismatches)
                .range(0..=3)
                .speed(0.1),
        );
        ui.end_row();

        ui.label("");
        let mut protect = state.options.max_three_prime_mismatches == Some(0);
        if ui
            .checkbox(&mut protect, tr!("Protect 3′ end", "Proteger zona 3′"))
            .on_hover_text(tr!(
                "No mismatches allowed in the 3′ window.",
                "No admite desapareamientos en la ventana 3′."
            ))
            .changed()
        {
            state.options.max_three_prime_mismatches = protect.then_some(0);
        }
        ui.end_row();

        ui.label("");
        ui.checkbox(
            &mut state.options.require_exact_three_prime_end,
            tr!("Exact 3′ base", "Base 3′ exacta"),
        );
        ui.end_row();

        ui.label(tr!("3′ window", "Ventana 3′"));
        ui.add(
            egui::DragValue::new(&mut state.options.three_prime_window)
                .range(0..=10)
                .speed(0.1),
        );
        ui.end_row();

        ui.label(tr!("Product size (bp)", "Tamaño del producto (pb)"));
        ui.horizontal(|ui| {
            ui.add(
                egui::DragValue::new(&mut state.options.min_product)
                    .range(1..=100_000)
                    .speed(1.0),
            );
            ui.label("–");
            ui.add(
                egui::DragValue::new(&mut state.options.max_product)
                    .range(1..=100_000)
                    .speed(1.0),
            );
        });
        ui.end_row();

        ui.label("");
        ui.checkbox(
            &mut state.options.circular_products,
            tr!("Cross origin", "Cruzar origen"),
        )
        .on_hover_text(tr!(
            "Allows products that cross the origin of a circular template.",
            "Permite productos que cruzan el origen de la plantilla circular."
        ));
        ui.end_row();

        ui.label("");
        ui.checkbox(
            &mut state.show_rejected,
            tr!("Show rejected", "Mostrar rechazadas"),
        )
        .on_hover_text(tr!(
            "Also shows rejected pairs and the reason.",
            "Muestra también las parejas rechazadas y su motivo."
        ));
        ui.end_row();
    });
}

fn product_details(
    ui: &mut egui::Ui,
    data: &DocumentData,
    product: &PcrProduct,
    forward: &Primer,
    reverse: &Primer,
    three_prime_window: usize,
) {
    let p = palette(ui);
    ui.label(
        egui::RichText::new(trf!(
            "Selected pair: {} bp, {} bp from template and {} bp from tails",
            "Pareja seleccionada: {} pb, {} pb de plantilla y {} pb de colas",
            product.product_len(),
            product.span_len,
            product.tail_len,
        ))
        .family(crate::ui::fonts::bold()),
    );

    ui.horizontal_wrapped(|ui| {
        ui.label(trf!(
            "Forward: {} at {} ({})",
            "Directo: {} en {} ({})",
            forward.name,
            product.forward_site.start + 1,
            product.forward_site.direction.symbol(),
        ));

        ui.label(trf!(
            "Reverse: {} at {} ({})",
            "Inverso: {} en {} ({})",
            reverse.name,
            product.reverse_site.start + 1,
            product.reverse_site.direction.symbol(),
        ));

        ui.label(trf!(
            "3′ mismatches: {}/{}",
            "Desapareamientos 3′: {}/{}",
            product.forward_three_prime_mismatches(three_prime_window),
            product.reverse_three_prime_mismatches(three_prime_window),
        ));
    });

    if let (Some(forward_tm), Some(reverse_tm)) = (product.tm_forward, product.tm_reverse) {
        ui.label(trf!(
            "Tm: {forward_tm:.1} °C and {reverse_tm:.1} °C (Δ {:.1} °C)",
            "Tm: {forward_tm:.1} °C y {reverse_tm:.1} °C (Δ {:.1} °C)",
            (forward_tm - reverse_tm).abs(),
        ));
    }

    if product.wraps {
        ui.weak(tr!(
            "The product crosses the origin of the circular template.",
            "El producto cruza el origen de la plantilla circular."
        ));
    }

    if let Some(reason) = &product.rejection {
        ui.colored_label(
            p.danger,
            trf!("Not accepted: {reason}.", "No aceptado: {reason}."),
        );
    }

    if let Some(sequence) = &product.sequence {
        ui.monospace(sequence_ends(sequence));
    }

    mismatch_details(
        ui,
        tr!("Forward", "Directo"),
        &product.forward_mismatches,
        forward,
    );
    mismatch_details(
        ui,
        tr!("Reverse", "Inverso"),
        &product.reverse_mismatches,
        reverse,
    );

    if product.features.is_empty() {
        ui.weak(tr!(
            "The product contains no template features.",
            "El producto no contiene anotaciones de la plantilla."
        ));
    } else {
        ui.weak(trf!(
            "Features transferred: {}",
            "Anotaciones trasladadas: {}",
            product.features.len(),
        ));
    }

    if data.provenance.is_some() {
        ui.weak(tr!(
            "The template already has recorded history; it is not copied to the product.",
            "La plantilla ya tiene procedencia registrada; no se copia al producto."
        ));
    }

    for warning in &product.warnings {
        ui.weak(warning);
    }
}

fn mismatch_details(ui: &mut egui::Ui, label: &str, mismatches: &[Mismatch], primer: &Primer) {
    if mismatches.is_empty() {
        return;
    }

    ui.label(trn!(
        mismatches.len(),
        "{label} “{}”: {} mismatch in the binding region.",
        "{label} “{}”: {} mismatches in the binding region.",
        "{label} «{}»: {} desapareamiento en la región de unión.",
        "{label} «{}»: {} desapareamientos en la región de unión.",
        primer.name,
        mismatches.len()
    ));

    for mismatch in mismatches {
        ui.monospace(trf!(
            "  primer position {}, template base {}: {} → {}",
            "  posición {} del primer, base {} de la plantilla: {} → {}",
            mismatch.primer_index + 1,
            mismatch.reference_pos + 1,
            mismatch.reference_base,
            mismatch.primer_base,
        ));
    }
}

fn sequence_ends(sequence: &str) -> String {
    if sequence.len() <= 60 {
        sequence.to_owned()
    } else {
        format!("{}…{}", &sequence[..30], &sequence[sequence.len() - 30..])
    }
}

pub(crate) fn product_document(
    data: &DocumentData,
    product: &PcrProduct,
    provenance: PcrProvenance,
) -> Option<Document> {
    let residues = product.sequence.clone()?;

    let sequence = Sequence {
        methylation: Default::default(),
        name: trf!("amplicon of {}", "amplicón de {}", data.sequence.name),
        description: trf!(
            "PCR product of “{}”",
            "Producto de PCR de «{}»",
            data.sequence.name
        ),
        kind: SeqKind::Dna,
        topology: Topology::Linear,
        residues,
        features: product.features.clone(),
        warnings: product.warnings.clone(),
    };

    let mut product_data = DocumentData::new(sequence);

    product_data.reaction = data.reaction;
    product_data.provenance = Some(Provenance::Pcr(provenance));

    Some(Document::from_data(product_data))
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::analysis::tm::TmParams;
    use crate::model::primer::Primer;
    use crate::model::{DocumentData, SeqKind, Sequence, Topology};

    fn primer(name: &str, sequence: &str) -> Primer {
        Primer {
            name: name.to_owned(),
            sequence: sequence.to_owned(),
            tail_len: 0,
            color: None,
        }
    }

    fn data() -> DocumentData {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = "Template".to_owned();
        sequence.residues = "AAAACCCCGGGG".to_owned();

        let mut data = DocumentData::new(sequence);

        data.primers.push(primer("F", "CCCC"));
        data.primers.push(primer("R", "CCCC"));

        data
    }

    fn state() -> PcrState {
        PcrState {
            forward: Some(0),
            reverse: Some(1),
            options: PcrOptions {
                min_product: 1,
                ..PcrOptions::default()
            },
            show_rejected: true,
            selected: None,
            lanes: Vec::new(),
        }
    }

    #[test]
    fn adding_a_lane_leaves_a_message_for_the_app() {
        use egui_kittest::Harness;
        use egui_kittest::kittest::Queryable;

        let mut document = Document::from_data(data());
        document.derived.pcr_state = state();

        let mut harness = Harness::builder()
            .with_size(egui::vec2(900.0, 600.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, document: &mut Document| {
                    show(
                        ui,
                        &document.data,
                        &mut document.view,
                        &mut document.derived,
                        None,
                    );
                },
                document,
            );
        harness.run();

        harness.get_by_label(add_lane_label()).click();
        harness.run();
        assert_eq!(
            harness.state_mut().derived.pending_message.take(),
            Some(Ok("PCR lane added to the gel.".to_owned())),
        );
        harness.get_by_label(view_gel_label());

        harness.get_by_label(add_lane_label()).click();
        harness.run();
        assert_eq!(
            harness.state().derived.pending_message,
            Some(Err("That product is already on the gel.".to_owned())),
        );
    }

    #[test]
    fn results_find_the_expected_accepted_product() {
        let data = data();
        let state = state();
        let mut derived = PcrDerived::default();

        let results = derived.results(&data, &state, 0, 1);

        let product = results
            .products
            .iter()
            .find(|product| product.accepted())
            .expect("accepted product");

        assert_eq!(product.sequence.as_deref(), Some("CCCCGGGG"));
        assert_eq!(product.product_len(), 8);
    }

    #[test]
    fn cache_is_invalidated_by_options_and_primers() {
        let data = data();
        let mut state = state();
        let mut derived = PcrDerived::default();

        let first = derived.results(&data, &state, 0, 1);
        let again = derived.results(&data, &state, 0, 1);

        assert!(Arc::ptr_eq(&first, &again));

        state.options.max_mismatches = 1;

        let changed = derived.results(&data, &state, 0, 1);

        assert!(!Arc::ptr_eq(&first, &changed));

        let mut data = data;

        data.reaction = TmParams {
            oligo_nm: 250.0,
            ..TmParams::default()
        };

        let reaction_changed = derived.results(&data, &state, 0, 1);

        assert!(!Arc::ptr_eq(&changed, &reaction_changed));
    }

    #[test]
    fn product_document_carries_provenance_and_independent_state() {
        let data = data();
        let state = state();
        let mut derived = PcrDerived::default();

        let results = derived.results(&data, &state, 0, 1);

        let product = results
            .products
            .iter()
            .find(|product| product.accepted())
            .expect("accepted product");

        let provenance = PcrProvenance::from_product(
            &data.sequence,
            None,
            &data.primers[0],
            &data.primers[1],
            product,
            &state.options,
        )
        .expect("accepted product provenance");

        let document = product_document(&data, product, provenance).expect("product document");

        assert_eq!(document.data.sequence.residues, "CCCCGGGG");
        assert_eq!(document.data.sequence.topology, Topology::Linear);
        assert!(document.data.sequence.name.contains("amplicon"));
        assert_eq!(document.data.sequence.features, product.features);
        match &document.data.provenance {
            Some(Provenance::Pcr(provenance)) => {
                assert_eq!(provenance.template.name, "Template");
                assert_eq!(provenance.template.length, 12);
                assert_eq!(provenance.product_len, 8);
                assert_eq!(provenance.forward.name, "F");
                assert_eq!(provenance.reverse.name, "R");
            }

            other => panic!("unexpected provenance: {other:?}"),
        }

        assert!(document.is_dirty());
        assert!(document.storage.save_path.is_none());
        assert!(document.storage.export_path.is_none());
        assert!(document.storage.source.is_none());
    }

    #[test]
    fn pcr_switches_to_spanish() {
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        assert_eq!(add_lane_label(), "Añadir carril al gel");
        let reason = crate::analysis::pcr::RejectReason::TooManyMismatches {
            found: 1,
            allowed: 0,
        };
        assert_eq!(
            reason.to_string(),
            "hay 1 desapareamiento en la unión y se admiten 0"
        );
    }

    #[test]
    fn primer_labels_use_the_binding_length() {
        assert_eq!(primer_label(&primer("F", "GGGGCCCC")), "F (8 nt)");
    }

    #[test]
    fn sequence_ends_truncate_long_products() {
        let sequence = "A".repeat(120);

        let ends = sequence_ends(&sequence);

        assert!(ends.contains('…'));
        assert_eq!(ends.chars().filter(|&c| c == 'A').count(), 60);
    }

    #[test]
    fn tm_reaction_is_copied_into_the_product_document() {
        let mut data = data();
        data.reaction = TmParams {
            oligo_nm: 250.0,
            mono_mm: 75.0,
            mg_mm: 2.0,
            dntp_mm: 0.8,
        };

        let state = state();
        let mut derived = PcrDerived::default();
        let results = derived.results(&data, &state, 0, 1);

        let product = results
            .products
            .iter()
            .find(|product| product.accepted())
            .expect("accepted product");

        let provenance = PcrProvenance::from_product(
            &data.sequence,
            None,
            &data.primers[0],
            &data.primers[1],
            product,
            &state.options,
        )
        .unwrap();

        let document = product_document(&data, product, provenance).unwrap();

        assert_eq!(document.data.reaction, data.reaction);
    }

    #[test]
    fn product_documents_do_not_reuse_the_template_name() {
        let data = data();
        let state = state();
        let mut derived = PcrDerived::default();
        let results = derived.results(&data, &state, 0, 1);

        let product = results
            .products
            .iter()
            .find(|product| product.accepted())
            .unwrap();

        let provenance = PcrProvenance::from_product(
            &data.sequence,
            None,
            &data.primers[0],
            &data.primers[1],
            product,
            &state.options,
        )
        .unwrap();

        let document = product_document(&data, product, provenance).unwrap();

        assert_ne!(document.data.sequence.name, data.sequence.name);
        assert!(
            document
                .data
                .sequence
                .name
                .starts_with("amplicon of Template")
        );
    }

    #[test]
    fn pcr_lane_uses_product_geometry_and_template_fingerprint() {
        let data = data();
        let state = state();
        let mut derived = PcrDerived::default();
        let results = derived.results(&data, &state, 0, 1);

        let product = results
            .products
            .iter()
            .find(|product| product.accepted())
            .expect("accepted product");

        let lane = PcrLane::from_product(&data.sequence, product, "PCR 5".to_owned());

        assert_eq!(lane.template_start, product.template_start);
        assert_eq!(lane.span_len, product.span_len);
        assert_eq!(lane.product_len, product.product_len());
        assert_eq!(
            lane.template_fingerprint,
            fingerprint(&data.sequence.residues)
        );
        assert_eq!(lane.template_topology, data.sequence.topology);
        assert_eq!(lane.template_kind, data.sequence.kind);
    }

    #[test]
    fn lanes_are_deduplicated_capped_and_removable() {
        let mut state = PcrState::default();

        let lane = PcrLane {
            label: "PCR 1".to_owned(),
            template_start: 0,
            span_len: 8,
            product_len: 8,
            template_fingerprint: "f".to_owned(),
            template_topology: Topology::Linear,
            template_kind: SeqKind::Dna,
        };

        assert!(state.add_lane(lane.clone()));
        assert!(!state.add_lane(lane));
        assert_eq!(state.lanes().len(), 1);

        state.remove_lane(0);
        assert!(state.lanes().is_empty());

        for index in 0..MAX_PCR_LANES {
            assert!(state.add_lane(PcrLane {
                label: format!("PCR {index}"),
                template_start: index,
                span_len: 8,
                product_len: 8,
                template_fingerprint: "f".to_owned(),
                template_topology: Topology::Linear,
                template_kind: SeqKind::Dna,
            }));
        }

        assert_eq!(state.lanes().len(), MAX_PCR_LANES);

        assert!(!state.add_lane(PcrLane {
            label: "extra".to_owned(),
            template_start: 100,
            span_len: 8,
            product_len: 8,
            template_fingerprint: "f".to_owned(),
            template_topology: Topology::Linear,
            template_kind: SeqKind::Dna,
        }));

        state.remove_lane(usize::MAX);
        assert_eq!(state.lanes().len(), MAX_PCR_LANES);
    }

    #[test]
    fn lanes_are_retained_only_for_the_same_template() {
        let data = data();
        let state = state();
        let mut derived = PcrDerived::default();
        let results = derived.results(&data, &state, 0, 1);

        let product = results
            .products
            .iter()
            .find(|product| product.accepted())
            .expect("accepted product");

        let mut pcr = PcrState::default();

        pcr.add_lane(PcrLane::from_product(
            &data.sequence,
            product,
            "PCR".to_owned(),
        ));

        pcr.retain_for_template(&data.sequence);
        assert_eq!(pcr.lanes().len(), 1);

        let mut changed = data.sequence.clone();
        changed.residues = "AAAA".to_owned();
        pcr.retain_for_template(&changed);
        assert!(pcr.lanes().is_empty());
    }

    #[test]
    fn lanes_are_dropped_when_only_the_topology_changes() {
        let data = data();
        let state = state();
        let mut derived = PcrDerived::default();
        let results = derived.results(&data, &state, 0, 1);

        let product = results
            .products
            .iter()
            .find(|product| product.accepted())
            .expect("accepted product");

        let mut pcr = PcrState::default();

        pcr.add_lane(PcrLane::from_product(
            &data.sequence,
            product,
            "PCR".to_owned(),
        ));

        let mut circular = data.sequence.clone();
        circular.topology = Topology::Circular;

        pcr.retain_for_template(&circular);
        assert!(pcr.lanes().is_empty());
    }

    #[test]
    fn description_records_the_template() {
        let data = data();
        let state = state();
        let mut derived = PcrDerived::default();
        let results = derived.results(&data, &state, 0, 1);

        let product = results
            .products
            .iter()
            .find(|product| product.accepted())
            .unwrap();

        let provenance = PcrProvenance::from_product(
            &data.sequence,
            None,
            &data.primers[0],
            &data.primers[1],
            product,
            &state.options,
        )
        .unwrap();

        let document = product_document(&data, product, provenance).unwrap();

        assert!(document.data.sequence.description.contains("Template"));
        assert!(document.data.provenance.is_some());
        assert_eq!(document.data.sequence.kind, SeqKind::Dna);
        assert!(document.data.primers.is_empty());
        assert_eq!(
            document.data.sequence.features.len(),
            product.features.len()
        );
        assert!(document.data.sequence.residues.is_ascii());
    }
}
