//! Mapas lineal y circular.
//!
//! La secuencia recibida es la representación visual.
//! Los análisis y carriles pertenecen a DocumentDerived.

use std::f32::consts::{FRAC_PI_2, TAU};

use crate::ui::theme::{palette, spacing};
use eframe::egui::{
    self, Align2, Color32, FontId, Painter, Pos2, Rect, Sense, Shape, Stroke, vec2,
};

use crate::analysis::gel::{Agarose, Band, Ladder, Lane, LaneKind, bands_of, build_lanes, make_lane, product_lane};
use crate::analysis::pcr::{self, PcrProduct};
use crate::analysis::restriction::{ENZYMES as RE_ENZYMES};
use crate::feature_menu::selection_feature;
use crate::model::{SeqKind, Sequence, Strand, Topology};
use crate::model::primer::Primer;
use crate::model::provenance::PcrProvenance;
use crate::restriction::ENZYMES;
use crate::search::Marks;
use crate::ui::seqview::{
    DocumentDerived, HIDDEN, SeqViewState, display_color, draw_codon_letters, feature_tip,
};
use crate::ui::pcr_page::PcrLane;

const BAND_W: f32 = 14.0;
const BAND_GAP: f32 = 3.0;
const MAX_LABELS: usize = 120;
const MIN_SPAN_BP: f32 = 30.0;
const SEQ_ROW: f32 = 18.0;
const MIN_PX_PER_BASE: f32 = 9.0;

pub(crate) fn show(
    ui: &mut egui::Ui,
    seq: &Sequence,
    view: &mut SeqViewState,
    derived: &mut DocumentDerived,
    marks: &Marks,
    primers: &[crate::model::primer::Primer],
    reaction: &crate::analysis::tm::TmParams,
) {
    if seq.is_empty() {
        ui.weak("Secuencia vacía.");
        return;
    }

    // Right Gel panel (must be created before central content)
    if view.gel_panel_open {
        show_gel_panel(ui, seq, view, derived);
    }

    // Bottom PCR panel (must be created before central content)
    if view.pcr_panel_open {
        show_pcr_panel(ui, seq, view, derived, primers, reaction);
    }

    // Main map view - draws in remaining central space
    if seq.topology == Topology::Circular && view.zoom <= 1.0 {
        show_circular(ui, seq, view, derived, marks);
    } else {
        show_linear(ui, seq, view, derived, marks);
    }
}

// ---------- Bottom PCR Panel ----------

fn show_pcr_panel(
    ui: &mut egui::Ui,
    seq: &Sequence,
    view: &mut SeqViewState,
    derived: &mut DocumentDerived,
    primers: &[Primer],
    reaction: &crate::analysis::tm::TmParams,
) {
    egui::Panel::bottom("pcr_panel")
        .resizable(true)
        .show_separator_line(true)
        .show_collapsible(ui, &mut view.pcr_panel_open, |ui| {
            ui.set_min_width(480.0);

            // Header
            ui.horizontal(|ui| {
                ui.strong("PCR");
            });
            ui.add_space(spacing::SP_SM);
            ui.separator();
            ui.add_space(spacing::SP_SM);

            // Check if sequence is DNA
            if seq.kind != SeqKind::Dna {
                ui.weak("PCR is only available for DNA sequences.");
                return;
            }

            let primer_count = primers.len();

            if primer_count < 2 {
                ui.weak("At least two saved primers are required.");

                if ui.link("Go to Primers tab").clicked() {
                    view.request_tab = Some(crate::ui::doc_tabs::DocTab::Primers);
                }
                return;
            }

            // --- Primers Section ---
            ui.strong("Primers");
            ui.add_space(spacing::SP_XS);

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

            // Two columns for primer selectors
            ui.horizontal_top(|ui| {
                ui.group(|ui| {
                    ui.label("Forward");
                    egui::ComboBox::from_id_salt("pcr_panel_forward_primer")
                        .selected_text(primer_label(&primers[forward_index]))
                        .width(ui.available_width().min(240.0))
                        .show_ui(ui, |ui| {
                            for (index, primer) in primers.iter().enumerate() {
                                if ui
                                    .selectable_label(forward_index == index, primer_label(primer))
                                    .clicked()
                                {
                                    derived.pcr_state.forward = Some(index);
                                    derived.pcr_state.selected = None;
                                }
                            }
                        });
                });

                ui.add_space(spacing::SP_SM);

                ui.group(|ui| {
                    ui.label("Reverse");
                    egui::ComboBox::from_id_salt("pcr_panel_reverse_primer")
                        .selected_text(primer_label(&primers[reverse_index]))
                        .width(ui.available_width().min(240.0))
                        .show_ui(ui, |ui| {
                            for (index, primer) in primers.iter().enumerate() {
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
            });

            if forward_index == reverse_index {
                ui.add_space(spacing::SP_XS);
                ui.colored_label(ui.visuals().warn_fg_color, "Same oligo selected as forward and reverse.");
            }

            ui.add_space(spacing::SP_MD);
            ui.separator();
            ui.add_space(spacing::SP_SM);

            // --- Options Section (distributed in 3 groups horizontally) ---
            ui.strong("Options");
            ui.add_space(spacing::SP_XS);

            ui.horizontal_top(|ui| {
                // Group 1: Mismatches
                ui.group(|ui| {
                    ui.label("Mismatches");
                    egui::Grid::new("pcr_options_mismatch")
                        .num_columns(2)
                        .spacing([spacing::SP_MD as f32, spacing::SP_SM as f32])
                        .show(ui, |ui| {
                            ui.label("Max mismatches:");
                            ui.add(
                                egui::DragValue::new(&mut derived.pcr_state.options.max_mismatches)
                                    .range(0..=3)
                                    .speed(0.1),
                            );
                            ui.end_row();

                            ui.label("3′ window:");
                            ui.add(
                                egui::DragValue::new(&mut derived.pcr_state.options.three_prime_window)
                                    .range(0..=10)
                                    .speed(0.1),
                            );
                            ui.end_row();

                            let mut protect = derived.pcr_state.options.max_three_prime_mismatches == Some(0);
                            if ui
                                .checkbox(&mut protect, "Protect 3′ end")
                                .on_hover_text("No mismatches allowed in 3′ window.")
                                .changed()
                            {
                                derived.pcr_state.options.max_three_prime_mismatches = protect.then_some(0);
                            }
                            ui.end_row();

                            ui.checkbox(
                                &mut derived.pcr_state.options.require_exact_three_prime_end,
                                "Exact 3′ base",
                            );
                        });
                });

                ui.add_space(spacing::SP_SM);

                // Group 2: Product
                ui.group(|ui| {
                    ui.label("Product");
                    egui::Grid::new("pcr_options_product")
                        .num_columns(2)
                        .spacing([spacing::SP_MD as f32, spacing::SP_SM as f32])
                        .show(ui, |ui| {
                            ui.label("Min size:");
                            ui.add(
                                egui::DragValue::new(&mut derived.pcr_state.options.min_product)
                                    .range(1..=100_000)
                                    .speed(1.0)
                                    .suffix(" bp"),
                            );
                            ui.end_row();

                            ui.label("Max size:");
                            ui.add(
                                egui::DragValue::new(&mut derived.pcr_state.options.max_product)
                                    .range(1..=100_000)
                                    .speed(1.0)
                                    .suffix(" bp"),
                            );
                            ui.end_row();

                            ui.checkbox(
                                &mut derived.pcr_state.options.circular_products,
                                "Cross origin",
                            );
                        });
                });

                ui.add_space(spacing::SP_SM);

                // Group 3: Preview/Status
                ui.group(|ui| {
                    ui.label("Status");
                    // This will be filled after simulation runs
                    ui.weak("Run simulation to see results");
                });
            });

            if derived.pcr_state.options.min_product > derived.pcr_state.options.max_product {
                derived.pcr_state.options.max_product = derived.pcr_state.options.min_product;
            }

            ui.add_space(spacing::SP_MD);
            ui.separator();
            ui.add_space(spacing::SP_SM);

            // --- Results Section (full width with columns) ---
            ui.strong("Results");
            ui.add_space(spacing::SP_XS);

            let forward_index = derived.pcr_state.forward.unwrap_or(0).min(primer_count - 1);
            let reverse_index = derived.pcr_state.reverse.unwrap_or(0).min(primer_count - 1);

            let p = palette(ui);

            // Run simulation
            let result = pcr::simulate(
                seq,
                &primers[forward_index],
                &primers[reverse_index],
                reaction,
                &derived.pcr_state.options,
            );

            match result {
                Ok(products) => {
                    let accepted: Vec<_> = products.iter().filter(|p| p.accepted()).collect();

                    if products.is_empty() {
                        ui.weak("No compatible primer pairs found.");
                    } else {
                        // Summary row
                        ui.horizontal(|ui| {
                            ui.weak(format!(
                                "{} pair(s) found; {} accepted",
                                products.len(),
                                accepted.len(),
                            ));
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                if ui.small_button("Show all pairs").clicked() {
                                    view.request_tab = Some(crate::ui::doc_tabs::DocTab::Primers);
                                }
                            });
                        });

                        // Show first accepted product details in a multi-column layout
                        if let Some(product) = accepted.first() {
                            ui.add_space(spacing::SP_SM);
                            ui.separator();
                            ui.add_space(spacing::SP_SM);
                            show_pcr_product_details(
                                ui,
                                seq,
                                product,
                                &primers[forward_index],
                                &primers[reverse_index],
                                derived.pcr_state.options.three_prime_window,
                                derived,
                                reaction,
                            );
                        }
                    }
                }
                Err(error) => {
                    ui.colored_label(p.danger, error.to_string());
                }
            }

            // --- PCR Lanes Section ---
            if !derived.pcr_state.lanes().is_empty() {
                ui.add_space(spacing::SP_MD);
                ui.separator();
                ui.add_space(spacing::SP_SM);

                ui.strong("PCR Lanes (added to gel)");
                ui.add_space(spacing::SP_XS);

                // Collect lanes to avoid borrow issues
                let lanes: Vec<_> = derived.pcr_state.lanes().iter().cloned().enumerate().collect();

                for (index, lane) in lanes {
                    ui.horizontal(|ui| {
                        ui.label(&lane.label);
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            if ui.small_button("×").clicked() {
                                derived.pcr_state.remove_lane(index);
                            }
                        });
                    });
                }
            }
        });
}

fn show_pcr_product_details(
    ui: &mut egui::Ui,
    template: &Sequence,
    product: &PcrProduct,
    forward: &Primer,
    reverse: &Primer,
    three_prime_window: usize,
    derived: &mut DocumentDerived,
    reaction: &crate::analysis::tm::TmParams,
) {
    let p = palette(ui);

    // Product details
    ui.strong(format!(
        "Producto: {} pb ({}..{})",
        product.product_len(),
        product.template_start + 1,
        product.template_start + product.span_len,
    ));

    ui.monospace(format!(
        "Forward: {} (pos {}), Reverse: {} (pos {})",
        forward.name,
        product.forward_site.start + 1,
        reverse.name,
        product.reverse_site.start + 1,
    ));

    ui.monospace(format!(
        "Mismatches: {}/{}",
        product.forward_mismatches.len(),
        product.reverse_mismatches.len(),
    ));

    ui.monospace(format!(
        "3' mismatches: {}/{}",
        product.forward_three_prime_mismatches(three_prime_window),
        product.reverse_three_prime_mismatches(three_prime_window),
    ));

    let tm = match (product.tm_forward, product.tm_reverse) {
        (Some(f), Some(r)) => format!("Tm: {f:.1}/{r:.1} (Δ{:.1})", (f - r).abs()),
        (Some(f), None) => format!("Tm: {f:.1}/—"),
        (None, Some(r)) => format!("Tm: —/{r:.1}"),
        (None, None) => "Tm: —".to_owned(),
    };
    ui.monospace(tm);

    ui.add_space(spacing::SP_XS);

    // Buttons
    let can_open = product.accepted() && product.sequence.is_some();

    if ui
        .add_enabled(can_open, egui::Button::new("Abrir producto como documento"))
        .on_disabled_hover_text("Solo se pueden abrir productos aceptados.")
        .clicked()
    {
        match PcrProvenance::from_product(
            template,
            None, // template_source
            forward,
            reverse,
            product,
            &derived.pcr_state.options,
        ) {
            Ok(provenance) => {
                if let Some(new_doc) = product_document_from_product(template, product, provenance, reaction) {
                    // Add the new document to the app
                    // This will be handled by the caller - we need to signal it
                    derived.pending_pcr_document = Some(new_doc);
                } else {
                    ui.colored_label(p.danger, "El producto no tiene una secuencia válida.");
                }
            }
            Err(error) => {
                ui.colored_label(p.danger, error);
            }
        }
    }

    let can_add_lane = can_open && derived.pcr_state.lanes().len() < 8;
    let disabled_reason = if !product.accepted() {
        "Solo se pueden añadir productos aceptados."
    } else if !can_open {
        "El producto no tiene una secuencia válida."
    } else {
        "Máximo de carriles PCR alcanzado."
    };

    if ui
        .add_enabled(can_add_lane, egui::Button::new("Añadir carril al gel"))
        .on_disabled_hover_text(disabled_reason)
        .clicked()
    {
        // Create PcrLane manually since from_product is private
        let lane = PcrLane {
            label: format!("PCR {}", product.template_start + 1),
            template_start: product.template_start,
            span_len: product.span_len,
            product_len: product.product_len(),
            template_fingerprint: crate::model::provenance::fingerprint(&template.residues),
            template_topology: template.topology,
            template_kind: template.kind,
        };

        let added = derived.pcr_state.add_lane(lane);
        if !added {
            ui.weak("Ese producto ya está en el gel.");
        }
    }
}

fn product_document_from_product(
    template: &Sequence,
    product: &PcrProduct,
    provenance: PcrProvenance,
    reaction: &crate::analysis::tm::TmParams,
) -> Option<crate::model::DocumentData> {
    let sequence = product.sequence.as_ref()?;

    let new_sequence = Sequence {
        name: format!("{} (PCR product)", template.name),
        description: String::new(),
        kind: SeqKind::Dna,
        topology: Topology::Linear,
        residues: sequence.clone(),
        features: Vec::new(),
        warnings: Vec::new(),
    };

    Some(crate::model::DocumentData {
        sequence: new_sequence,
        provenance: Some(crate::model::Provenance::Pcr(provenance)),
        primers: Vec::new(),
        reaction: reaction.clone(),
    })
}

// ---------- Right Gel Panel ----------

fn show_gel_panel(
    ui: &mut egui::Ui,
    seq: &Sequence,
    view: &mut SeqViewState,
    derived: &mut DocumentDerived,
) {
    let panel_width = 280.0;

    egui::Panel::right("gel_panel")
        .exact_size(panel_width)
        .resizable(true)
        .show_separator_line(true)
        .show_collapsible(ui, &mut view.gel_panel_open, |ui| {
            ui.set_min_height(300.0);

            ui.horizontal(|ui| {
                ui.strong("Agarose Gel");
            });

            ui.separator();

            // Ladder and agarose selection
            ui.horizontal_wrapped(|ui| {
                ui.label("Ladder:");

                egui::ComboBox::from_id_salt("gel_ladder_combo")
                    .selected_text(view.ladder.label())
                    .show_ui(ui, |ui| {
                        for ladder in Ladder::ALL {
                            ui.selectable_value(&mut view.ladder, ladder, ladder.label());
                        }
                    });

                ui.label("Agarose:");

                egui::ComboBox::from_id_salt("gel_agarose_combo")
                    .selected_text(view.agarose.label())
                    .show_ui(ui, |ui| {
                        for agarose in Agarose::ALL {
                            ui.selectable_value(&mut view.agarose, agarose, agarose.label());
                        }
                    });
            });

            ui.checkbox(&mut view.show_uncut, "Uncut lane");

            ui.separator();

            // Build lanes
            let enzymes = &*RE_ENZYMES;
            let n = seq.len();
            let circular = seq.topology == Topology::Circular;

            let selected: Vec<usize> = view
                .selected
                .iter()
                .copied()
                .filter(|&index| index < enzymes.len())
                .collect();

            let mut lanes = build_lanes(seq, &selected, &derived.digest.sites);

            if view.show_uncut {
                let mut lane = make_lane("Uncut".to_owned(), n, circular, Vec::new());
                lane.kind = LaneKind::Uncut;
                lanes.insert(0, lane);
            }

            // Add PCR lanes
            for lane in derived.pcr_state.lanes() {
                if let Some(gel_lane) = product_lane(
                    lane.label.clone(),
                    n,
                    lane.template_start,
                    lane.span_len,
                    lane.product_len,
                ) {
                    lanes.push(gel_lane);
                }
            }

            if lanes.is_empty() {
                ui.weak("No lanes to display");
                return;
            }

            // Render gel
            render_gel(ui, &lanes, view.ladder, view.agarose, n);
        });
}

fn primer_label(primer: &Primer) -> String {
    format!("{} ({} nt)", primer.name, primer.binding_len())
}

fn render_gel(
    ui: &mut egui::Ui,
    lanes: &[Lane],
    ladder: Ladder,
    agarose: Agarose,
    n: usize,
) {
    let lane_width = 44.0;
    let gap = 10.0;
    let left = 44.0;

    let width = left + (lanes.len() + 1) as f32 * (lane_width + gap) + 70.0;

    let (rect, response) = ui.allocate_exact_size(egui::vec2(width.min(ui.available_width()), 340.0), egui::Sense::click());

    let painter = ui.painter_at(rect);

    painter.rect_filled(
        rect,
        egui::CornerRadius::same(4),
        egui::Color32::from_rgb(20, 22, 26),
    );

    let top = rect.top() + 24.0;
    let height = rect.height() - 48.0;

    let y_of = |size: usize| top + agarose.pos(size) * height;
    let lane_x = |index: usize| rect.left() + left + index as f32 * (lane_width + gap);

    let samples: Vec<Vec<Band>> = lanes.iter().map(|lane| bands_of(lane, n)).collect();

    let mut hot = None;

    if let Some(position) = response.hover_pos() {
        for (index, bands) in samples.iter().enumerate() {
            let x = lane_x(index + 1);

            if position.x >= x && position.x <= x + lane_width {
                hot = bands
                    .iter()
                    .enumerate()
                    .map(|(band_index, band)| (band_index, (y_of(band.size) - position.y).abs()))
                    .filter(|&(_, distance)| distance <= 5.0)
                    .min_by(|a, b| a.1.total_cmp(&b.1))
                    .map(|(band_index, _)| (index, band_index));
            }
        }
    }

    let small = egui::FontId::monospace(9.0);
    let label_font = egui::FontId::monospace(10.0);
    let dim = egui::Color32::from_gray(150);

    for index in 0..=lanes.len() {
        let well = egui::Rect::from_min_size(
            egui::Pos2::new(lane_x(index), rect.top() + 8.0),
            egui::vec2(lane_width, 6.0),
        );

        painter.rect_filled(well, egui::CornerRadius::same(1), egui::Color32::from_gray(8));
    }

    let mut last_y = f32::MIN;

    for &size in ladder.bands() {
        let y = y_of(size);
        let alpha = (80.0 + 150.0 * ladder.intensity(size)) as u8;

        painter.rect_filled(
            egui::Rect::from_min_size(egui::Pos2::new(lane_x(0), y - 1.0), egui::vec2(lane_width, 2.5)),
            egui::CornerRadius::ZERO,
            egui::Color32::from_white_alpha(alpha),
        );

        if y - last_y >= 10.5 {
            painter.text(
                egui::Pos2::new(lane_x(0) - 4.0, y),
                egui::Align2::RIGHT_CENTER,
                size.to_string(),
                label_font.clone(),
                dim,
            );
            last_y = y;
        }
    }

    painter.text(
        egui::Pos2::new(lane_x(0) + lane_width / 2.0, rect.bottom() - 10.0),
        egui::Align2::CENTER_CENTER,
        "Ladder",
        small.clone(),
        dim,
    );

    for (index, lane) in lanes.iter().enumerate() {
        let x = lane_x(index + 1);

        for (band_index, band) in samples[index].iter().enumerate() {
            let y = y_of(band.size);
            let alpha = (70.0 + 185.0 * band.mass.sqrt()).min(255.0) as u8;

            let band_rect = egui::Rect::from_min_size(
                egui::Pos2::new(x, y - 1.0),
                egui::vec2(lane_width, 2.5 + (band.count - 1) as f32 * 1.5),
            );

            painter.rect_filled(
                band_rect,
                egui::CornerRadius::ZERO,
                egui::Color32::from_white_alpha(alpha),
            );

            if hot == Some((index, band_index)) {
                painter.rect_stroke(
                    band_rect.expand(2.0),
                    egui::CornerRadius::same(2),
                    egui::Stroke::new(1.0, egui::Color32::from_rgb(255, 200, 0)),
                    egui::StrokeKind::Outside,
                );
            }
        }

        painter.text(
            egui::Pos2::new(x + lane_width / 2.0, rect.bottom() - 10.0),
            egui::Align2::CENTER_CENTER,
            &lane.label,
            small.clone(),
            egui::Color32::from_gray(210),
        );

        if index + 1 == lanes.len() {
            let mut last_y = f32::MIN;

            for band in &samples[index] {
                let y = y_of(band.size);

                if y - last_y >= 11.0 {
                    let text = if band.count > 1 {
                        format!("{} ×{}", band.size, band.count)
                    } else {
                        band.size.to_string()
                    };

                    painter.text(
                        egui::Pos2::new(x + lane_width + 4.0, y),
                        egui::Align2::LEFT_CENTER,
                        text,
                        label_font.clone(),
                        egui::Color32::from_gray(210),
                    );

                    last_y = y;
                }
            }
        }
    }

    if let Some((index, band_index)) = hot {
        let band = &samples[index][band_index];
        let count = if band.count > 1 {
            format!(" ×{}", band.count)
        } else {
            String::new()
        };

        response.clone().on_hover_text(format!(
            "{} bp{}\n{}..{}",
            band.size,
            count,
            band.range.0 + 1,
            band.range.1 + 1,
        ));
    }
}

fn nice_step(len: usize) -> usize {
    let target = (len as f32 / 10.0).max(1.0);

    let magnitude = 10f32.powf(target.log10().floor());

    for multiplier in [1.0, 2.0, 5.0, 10.0] {
        if multiplier * magnitude >= target {
            return (multiplier * magnitude) as usize;
        }
    }

    ((10.0 * magnitude) as usize).max(1)
}

fn base_color(base: u8, p: &crate::ui::theme::Palette) -> Color32 {
    match base {
        b'A' => Color32::from_rgb(100, 200, 120),   // green
        b'T' | b'U' => Color32::from_rgb(235, 105, 105), // red
        b'G' => Color32::from_rgb(240, 185, 75),    // yellow
        b'C' => Color32::from_rgb(95, 155, 240),    // blue
        _ => p.fg_subtle,
    }
}

fn comp_byte(base: u8, rna: bool) -> u8 {
    match base {
        b'A' => {
            if rna {
                b'U'
            } else {
                b'T'
            }
        }
        b'T' | b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        other => other,
    }
}

fn feature_lane(derived: &DocumentDerived, index: usize) -> usize {
    derived.lanes.get(index).copied().unwrap_or(HIDDEN)
}

// ---------- Mapa lineal ----------

fn show_linear(
    ui: &mut egui::Ui,
    seq: &Sequence,
    view: &mut SeqViewState,
    derived: &DocumentDerived,
    marks: &Marks,
) {
    let n = seq.len();
    let n_f = n as f32;
    let circular = seq.topology == Topology::Circular;

    let (rect, response) = ui.allocate_exact_size(ui.available_size(), Sense::click_and_drag());

    let painter = ui.painter_at(rect);

    let left = rect.left() + 40.0;

    let width = (rect.width() - 80.0).max(100.0);

    let max_zoom = (n_f / MIN_SPAN_BP).max(1.0);

    view.zoom = view.zoom.clamp(1.0, max_zoom);

    if response.hovered() {
        let (factor, hover, scroll_x) = ui.input(|input| {
            (
                (input.smooth_scroll_delta.y * 0.004).exp() * input.zoom_delta(),
                input.pointer.hover_pos(),
                input.smooth_scroll_delta.x,
            )
        });

        let span = n_f / view.zoom;

        if (factor - 1.0).abs() > 1e-4 {
            let fraction = hover.map_or(0.5, |position| {
                ((position.x - left) / width).clamp(0.0, 1.0)
            });

            let anchor = view.view_start + fraction * span;

            view.zoom = (view.zoom * factor).clamp(1.0, max_zoom);

            view.view_start = anchor - fraction * (n_f / view.zoom);

            ui.ctx().request_repaint();
        }

        view.view_start -= scroll_x / width * (n_f / view.zoom);
    }

    if response.dragged_by(egui::PointerButton::Middle) {
        let delta = ui.input(|input| input.pointer.delta().x);

        view.view_start -= delta / width * (n_f / view.zoom);
    }

    let span = n_f / view.zoom;

    view.view_start = if circular {
        view.view_start.rem_euclid(n_f)
    } else {
        view.view_start.clamp(0.0, (n_f - span).max(0.0))
    };

    let visible_start = view.view_start;

    let x_of = |position: f32| left + width * (position - visible_start) / span;

    let base_at = |x: f32| {
        let position = visible_start + (x - left) / width * span;

        if circular {
            (position.rem_euclid(n_f) as usize).min(n - 1)
        } else {
            position.clamp(0.0, n_f - 1.0) as usize
        }
    };

    let all_shifts = [-n_f, 0.0, n_f];

    let shifts: &[f32] = if circular {
        &all_shifts
    } else {
        &all_shifts[1..2]
    };

    let bar_y = rect.center().y - 20.0;

    let show_bases = seq.kind != SeqKind::Protein && width / span >= MIN_PX_PER_BASE;

    let sequence_top = bar_y + 24.0;

    let features_top = if show_bases {
        sequence_top + 2.0 * SEQ_ROW + 12.0
    } else {
        bar_y + 36.0
    };

    let lane_y = |lane: usize| features_top + lane as f32 * (BAND_W + BAND_GAP);

    let p = palette(ui);
    let text_color = ui.visuals().text_color();

    let weak = ui.visuals().weak_text_color();

    let selection_bg = ui.visuals().selection.bg_fill;

    let panel_bg = ui.visuals().panel_fill;

    let accent = p.accent;

    let small = FontId::proportional(10.0);

    let font = FontId::proportional(13.0);

    let selection = view.selection();

    let hit_bg = Color32::from_rgba_premultiplied(255, 200, 0, 90);

    let draw_marks = |y0: f32, y1: f32| {
        for &shift in shifts {
            let high = visible_start + span - shift;

            if high <= 0.0 {
                continue;
            }

            let lo = (visible_start - shift).max(0.0) as usize;

            let hi = (high.ceil() as usize + 1).min(n);

            for (start, end) in marks.overlapping(lo, hi).take(3000) {
                let x0 = x_of(start as f32 + shift);

                let x1 = x_of(end as f32 + shift).max(x0 + 2.0);

                painter.rect_filled(
                    Rect::from_min_max(Pos2::new(x0, y0), Pos2::new(x1, y1)),
                    egui::CornerRadius::ZERO,
                    hit_bg,
                );
            }
        }
    };

    draw_marks(bar_y - 8.0, bar_y + 8.0);

    if let Some((lo, hi)) = selection {
        for &shift in shifts {
            let x0 = x_of(lo as f32 + shift);

            let x1 = x_of((hi + 1) as f32 + shift).max(x0 + 2.0);

            painter.rect_filled(
                Rect::from_min_max(Pos2::new(x0, bar_y - 7.0), Pos2::new(x1, bar_y + 7.0)),
                egui::CornerRadius::ZERO,
                selection_bg,
            );
        }
    }

    if circular {
        painter.line_segment(
            [
                Pos2::new(rect.left(), bar_y),
                Pos2::new(rect.right(), bar_y),
            ],
            Stroke::new(3.0, text_color),
        );
    } else {
        painter.line_segment(
            [Pos2::new(x_of(0.0), bar_y), Pos2::new(x_of(n_f), bar_y)],
            Stroke::new(3.0, text_color),
        );

        for x in [x_of(0.0), x_of(n_f)] {
            painter.line_segment(
                [Pos2::new(x, bar_y - 6.0), Pos2::new(x, bar_y + 6.0)],
                Stroke::new(2.0, text_color),
            );
        }
    }

    let step = nice_step(span.ceil() as usize).max(1);

    let mut tick = (visible_start as usize / step) * step;

    while tick as f32 <= visible_start + span && (circular || tick <= n) {
        let x = x_of(tick as f32);

        let shown = if circular { tick % n } else { tick };

        painter.line_segment(
            [Pos2::new(x, bar_y), Pos2::new(x, bar_y + 6.0)],
            Stroke::new(1.0, text_color),
        );

        painter.text(
            Pos2::new(x, bar_y + 8.0),
            Align2::CENTER_TOP,
            shown.to_string(),
            small.clone(),
            weak,
        );

        tick += step;
    }

    if show_bases {
        let residues = seq.residues.as_bytes();

        let bottom_y = sequence_top + SEQ_ROW;

        let end_y = bottom_y + SEQ_ROW;

        let first = visible_start.floor() as usize;

        let last = (visible_start + span).ceil() as usize + 1;

        let last = if circular {
            last
        } else {
            last.min(residues.len())
        };

        let rna = seq.kind == SeqKind::Rna;

        if let Some((lo, hi)) = selection {
            for &shift in shifts {
                painter.rect_filled(
                    Rect::from_min_max(
                        Pos2::new(x_of(lo as f32 + shift), sequence_top),
                        Pos2::new(x_of((hi + 1) as f32 + shift), end_y),
                    ),
                    egui::CornerRadius::ZERO,
                    selection_bg,
                );
            }
        }

        draw_marks(sequence_top, end_y);

        let enzymes = &*ENZYMES;

        let site_fill = accent.gamma_multiply(0.30);

        for site in &derived.digest.sites {
            if !view.site_visible(derived, site.enzyme, enzymes[site.enzyme].specific_len()) {
                continue;
            }

            for &shift in shifts {
                let x0 = x_of(site.start as f32 + shift);

                let x1 = x_of((site.start + site.len) as f32 + shift);

                if x1 < rect.left() || x0 > rect.right() {
                    continue;
                }

                painter.rect_filled(
                    Rect::from_min_max(Pos2::new(x0, sequence_top), Pos2::new(x1, end_y)),
                    egui::CornerRadius::ZERO,
                    site_fill,
                );
            }
        }

        let mono = FontId::monospace(13.0);

        for unwrapped in first..last {
            let index = if circular { unwrapped % n } else { unwrapped };

            let Some(&raw) = residues.get(index) else {
                continue;
            };

            let base = raw.to_ascii_uppercase();

            let complementary = comp_byte(base, rna);

            let shown_complement = if raw.is_ascii_lowercase() {
                complementary.to_ascii_lowercase()
            } else {
                complementary
            };

            let center_x = (x_of(unwrapped as f32) + x_of((unwrapped + 1) as f32)) / 2.0;

            painter.text(
                Pos2::new(center_x, sequence_top + SEQ_ROW / 2.0),
                Align2::CENTER_CENTER,
                (raw as char).to_string(),
                mono.clone(),
                base_color(base, &p),
            );

            painter.text(
                Pos2::new(center_x, bottom_y + SEQ_ROW / 2.0),
                Align2::CENTER_CENTER,
                (shown_complement as char).to_string(),
                mono.clone(),
                base_color(complementary, &p),
            );
        }

        let tiny = FontId::proportional(10.0);

        for (x, align, top_label, bottom_label) in [
            (left - 6.0, Align2::RIGHT_CENTER, "5'", "3'"),
            (left + width + 6.0, Align2::LEFT_CENTER, "3'", "5'"),
        ] {
            painter.text(
                Pos2::new(x, sequence_top + SEQ_ROW / 2.0),
                align,
                top_label,
                tiny.clone(),
                weak,
            );

            painter.text(
                Pos2::new(x, bottom_y + SEQ_ROW / 2.0),
                align,
                bottom_label,
                tiny.clone(),
                weak,
            );
        }

        let cut_stroke = Stroke::new(1.5, p.danger);

        for site in &derived.digest.sites {
            if !view.site_visible(derived, site.enzyme, enzymes[site.enzyme].specific_len()) {
                continue;
            }

            for &shift in shifts {
                let top_x = x_of(site.top_cut as f32 + shift);

                let bottom_x = x_of(site.bottom_cut as f32 + shift);

                if top_x.max(bottom_x) < rect.left() || top_x.min(bottom_x) > rect.right() {
                    continue;
                }

                painter.line_segment(
                    [
                        Pos2::new(top_x, sequence_top - 2.0),
                        Pos2::new(top_x, bottom_y),
                    ],
                    cut_stroke,
                );

                painter.line_segment(
                    [
                        Pos2::new(bottom_x, bottom_y),
                        Pos2::new(bottom_x, end_y + 2.0),
                    ],
                    cut_stroke,
                );

                if site.top_cut != site.bottom_cut {
                    painter.line_segment(
                        [Pos2::new(top_x, bottom_y), Pos2::new(bottom_x, bottom_y)],
                        cut_stroke,
                    );
                }
            }
        }
    }

    for (index, feature) in seq.features.iter().enumerate() {
        let lane = feature_lane(derived, index);

        if lane == HIDDEN {
            continue;
        }

        let y0 = lane_y(lane);

        let y1 = y0 + BAND_W;

        let middle_y = (y0 + y1) / 2.0;

        let color = display_color(feature);

        for range in &feature.ranges {
            if range.start >= range.end {
                continue;
            }

            for &shift in shifts {
                let x0 = x_of(range.start as f32 + shift);

                let x1 = x_of(range.end as f32 + shift).max(x0 + 2.0);

                if x1 < rect.left() || x0 > rect.right() {
                    continue;
                }

                let tip = ((y1 - y0) / 2.0).min(x1 - x0);

                let point = Pos2::new;

                let points = match feature.strand {
                    Strand::Forward if range.end == feature.end() => {
                        vec![
                            point(x0, y0),
                            point(x1 - tip, y0),
                            point(x1, middle_y),
                            point(x1 - tip, y1),
                            point(x0, y1),
                        ]
                    }

                    Strand::Reverse if range.start == feature.start() => {
                        vec![
                            point(x0 + tip, y0),
                            point(x1, y0),
                            point(x1, y1),
                            point(x0 + tip, y1),
                            point(x0, middle_y),
                        ]
                    }

                    _ => vec![point(x0, y0), point(x1, y0), point(x1, y1), point(x0, y1)],
                };

                painter.add(Shape::convex_polygon(points, color, Stroke::NONE));

                let visible_x0 = x0.max(rect.left());

                let visible_x1 = x1.min(rect.right());

                let label_width = painter
                    .layout_no_wrap(feature.name.clone(), small.clone(), Color32::BLACK)
                    .size()
                    .x;

                if label_width + 6.0 < visible_x1 - visible_x0 - tip {
                    painter.text(
                        Pos2::new(visible_x0 + 3.0, middle_y),
                        Align2::LEFT_CENTER,
                        &feature.name,
                        small.clone(),
                        Color32::from_black_alpha(220),
                    );
                }
            }
        }

        if 3.0 * width / span >= 14.0 {
            for &shift in shifts {
                let high = visible_start + span - shift;

                if high <= 0.0 {
                    continue;
                }

                let lo = (visible_start - shift).max(0.0) as usize;

                let hi = (high.ceil() as usize + 1).min(n);

                let center_of = |position: usize| x_of(position as f32 + shift + 0.5);

                draw_codon_letters(
                    &painter,
                    feature,
                    lo,
                    hi,
                    &center_of,
                    middle_y,
                    BAND_W / 2.0,
                    &small,
                    width / span,
                );
            }
        }
    }

    struct Item {
        x: f32,
        text: String,
        site: usize,
    }

    struct Placed {
        x: f32,
        a: f32,
        b: f32,
        row: usize,
        text: String,
        site: usize,
        size: egui::Vec2,
    }

    let enzymes = &*ENZYMES;

    let mut items: Vec<Item> = Vec::new();

    'sites: for (site_index, site) in derived.digest.sites.iter().enumerate() {
        let enzyme = &enzymes[site.enzyme];

        if !view.site_visible(derived, site.enzyme, enzyme.specific_len()) {
            continue;
        }

        let position = if site.top_cut == 0 { n } else { site.top_cut };

        for &shift in shifts {
            let x = x_of(site.top_cut as f32 + shift);

            if x < rect.left() || x > rect.right() {
                continue;
            }

            items.push(Item {
                x,
                text: format!("{} ({position})", enzyme.name,),
                site: site_index,
            });

            if items.len() >= MAX_LABELS {
                break 'sites;
            }
        }
    }

    items.sort_by(|a, b| b.x.total_cmp(&a.x));

    let row_height = 18.0;

    let max_rows =
        (((bar_y - 30.0 - rect.top() - 10.0) / row_height).floor() as isize).clamp(1, 14) as usize;

    let mut placed: Vec<Placed> = Vec::new();

    for item in &items {
        painter.line_segment(
            [
                Pos2::new(item.x, bar_y - 7.0),
                Pos2::new(item.x, bar_y + 7.0),
            ],
            Stroke::new(1.5, accent),
        );

        let size = painter
            .layout_no_wrap(item.text.clone(), font.clone(), text_color)
            .size();

        let label_width = size.x + 6.0;

        let (a, b) = if item.x + 2.0 + label_width <= rect.right() - 4.0 {
            (item.x + 2.0, item.x + 2.0 + label_width)
        } else {
            (item.x - 2.0 - label_width, item.x - 2.0)
        };

        let fits = |row: usize| {
            placed.iter().all(|other| {
                if other.row == row && a < other.b + 4.0 && other.a < b + 4.0 {
                    return false;
                }

                if other.row < row && other.a - 0.5 < item.x && item.x < other.b + 2.0 {
                    return false;
                }

                if other.row > row && a - 0.5 < other.x && other.x < b + 2.0 {
                    return false;
                }

                true
            })
        };

        if let Some(row) = (0..max_rows).find(|&row| fits(row)) {
            placed.push(Placed {
                x: item.x,
                a,
                b,
                row,
                text: item.text.clone(),
                site: item.site,
                size,
            });
        }
    }

    for label in &placed {
        let y = bar_y - 30.0 - label.row as f32 * row_height;

        painter.line_segment(
            [Pos2::new(label.x, bar_y - 7.0), Pos2::new(label.x, y)],
            Stroke::new(1.0, accent),
        );
    }

    let mut label_rects: Vec<(Rect, usize)> = Vec::new();

    for label in &placed {
        let y = bar_y - 30.0 - label.row as f32 * row_height;

        let text_rect =
            Rect::from_min_size(Pos2::new(label.a + 3.0, y - label.size.y / 2.0), label.size);

        let site = &derived.digest.sites[label.site];

        let selected = selection == Some((site.start, (site.start + site.len - 1).min(n - 1)));

        let color = if selected {
            painter.rect_filled(
                text_rect.expand2(vec2(4.0, 1.0)),
                egui::CornerRadius::same(4),
                accent,
            );

            Color32::WHITE
        } else {
            painter.rect_filled(
                text_rect.expand2(vec2(3.0, 1.0)),
                egui::CornerRadius::same(3),
                panel_bg,
            );

            accent
        };

        painter.text(
            Pos2::new(label.a + 3.0, y),
            Align2::LEFT_CENTER,
            &label.text,
            font.clone(),
            color,
        );

        label_rects.push((text_rect, label.site));
    }

    painter.text(
        Pos2::new(rect.center().x, rect.bottom() - 22.0),
        Align2::CENTER_CENTER,
        format!("{}  ·  {} {}", seq.name, n, seq.kind.unit(),),
        FontId::proportional(15.0),
        text_color,
    );

    if view.zoom > 1.001 {
        painter.text(
            Pos2::new(rect.right() - 10.0, rect.top() + 8.0),
            Align2::RIGHT_TOP,
            format!("{:.1}×", view.zoom),
            small.clone(),
            weak,
        );

        let track = Rect::from_min_size(Pos2::new(left, rect.bottom() - 10.0), vec2(width, 6.0));

        painter.rect_filled(track, 3.0, weak.gamma_multiply(0.25));

        let thumb_width = (width * span / n_f).max(14.0);

        let thumb_x = (left + width * visible_start / n_f).min(left + width - thumb_width);

        painter.rect_filled(
            Rect::from_min_size(Pos2::new(thumb_x, track.top()), vec2(thumb_width, 6.0)),
            3.0,
            weak,
        );

        let track_response = ui.interact(
            track.expand2(vec2(0.0, 5.0)),
            ui.scope_id().with("map_track"),
            Sense::click_and_drag(),
        );

        if track_response.dragged() {
            view.view_start += track_response.drag_delta().x / width * n_f;
        } else if track_response.clicked() {
            if let Some(position) = track_response.interact_pointer_pos() {
                view.view_start = (position.x - left) / width * n_f - span / 2.0;
            }
        }
    }

    if let Some(position) = response.interact_pointer_pos() {
        let base = base_at(position.x).min(n - 1);

        if response.drag_started_by(egui::PointerButton::Primary) {
            view.anchor = Some(base);
            view.head = base;
            view.caret = None;
        } else if response.dragged_by(egui::PointerButton::Primary) {
            view.head = base;
        } else if response.clicked() {
            let from_label = label_rects
                .iter()
                .find(|(rect, _)| rect.contains(position))
                .map(|(_, index)| {
                    let site = &derived.digest.sites[*index];

                    (site.start, (site.start + site.len - 1).min(n - 1))
                });

            let from_feature = seq
                .features
                .iter()
                .enumerate()
                .find(|(index, feature)| {
                    let lane = feature_lane(derived, *index);

                    lane != HIDDEN
                        && position.y >= lane_y(lane)
                        && position.y <= lane_y(lane) + BAND_W
                        && feature.ranges.iter().any(|range| range.contains(&base))
                })
                .map(|(_, feature)| {
                    (
                        feature.start(),
                        feature.end().saturating_sub(1).max(feature.start()),
                    )
                });

            let from_sequence = (show_bases
                && position.y >= sequence_top
                && position.y <= sequence_top + 2.0 * SEQ_ROW)
                .then_some((base, base));

            match from_label.or(from_feature).or(from_sequence) {
                Some((start, end)) => {
                    view.anchor = Some(start);
                    view.head = end;
                    view.caret = None;
                }
                None => {
                    view.anchor = None;
                }
            }
        }
    }

    if let Some(position) = response.hover_pos() {
        let base = base_at(position.x).min(n - 1);

        let hovered = seq.features.iter().enumerate().find(|(index, feature)| {
            let lane = feature_lane(derived, *index);

            lane != HIDDEN
                && position.y >= lane_y(lane)
                && position.y <= lane_y(lane) + BAND_W
                && feature.ranges.iter().any(|range| range.contains(&base))
        });

        if let Some((_, feature)) = hovered {
            let _ = response.clone().on_hover_text(feature_tip(feature));

            if response.secondary_clicked() {
                view.feature_ui.open_menu(feature, position);
            }
        } else if response.secondary_clicked() {
            if let Some((lo, hi)) = view.selection() {
                if (lo..=hi).contains(&base) {
                    view.feature_ui
                        .open_menu(&selection_feature(lo, hi), position);
                }
            }
        }
    }
}

// ---------- Mapa circular ----------

struct EnzLabel {
    theta: f32,
    text: String,
    site: usize,
    right: bool,
    y: f32,
    rect: Rect,
}

fn ang(position: usize, len: usize) -> f32 {
    -FRAC_PI_2 + TAU * position as f32 / len as f32
}

fn pt(center: Pos2, radius: f32, angle: f32) -> Pos2 {
    center + vec2(angle.cos(), angle.sin()) * radius
}

fn arc(center: Pos2, radius: f32, start: f32, end: f32) -> Vec<Pos2> {
    let steps = (((end - start).abs() / 0.03).ceil() as usize).max(2);

    (0..=steps)
        .map(|index| {
            pt(
                center,
                radius,
                start + (end - start) * index as f32 / steps as f32,
            )
        })
        .collect()
}

fn pos_of(center: Pos2, position: Pos2, len: usize) -> usize {
    let delta = position - center;

    let angle = (delta.y.atan2(delta.x) + FRAC_PI_2).rem_euclid(TAU);

    ((angle / TAU * len as f32) as usize).min(len - 1)
}

fn tangent(theta: f32) -> f32 {
    if theta.sin() <= 0.0 {
        theta + FRAC_PI_2
    } else {
        theta - FRAC_PI_2
    }
}

fn rotated_text(
    painter: &Painter,
    center: Pos2,
    text: &str,
    font: FontId,
    color: Color32,
    angle: f32,
) {
    let galley = painter.layout_no_wrap(text.to_owned(), font, color);

    let half = galley.size() * 0.5;

    let (sin, cos) = angle.sin_cos();

    let offset = vec2(half.x * cos - half.y * sin, half.x * sin + half.y * cos);

    painter.add(egui::epaint::TextShape::new(center - offset, galley, color).with_angle(angle));
}

fn spread(positions: &mut [f32], gap: f32, min: f32, max: f32) {
    let count = positions.len();

    for index in 0..count {
        let low = if index == 0 {
            min
        } else {
            positions[index - 1] + gap
        };

        if positions[index] < low {
            positions[index] = low;
        }
    }

    for index in (0..count).rev() {
        let high = if index == count - 1 {
            max
        } else {
            positions[index + 1] - gap
        };

        if positions[index] > high {
            positions[index] = high;
        }
    }
}

fn show_circular(
    ui: &mut egui::Ui,
    seq: &Sequence,
    view: &mut SeqViewState,
    derived: &DocumentDerived,
    marks: &Marks,
) {
    let n = seq.len();

    let (rect, response) = ui.allocate_exact_size(ui.available_size(), Sense::click_and_drag());

    let painter = ui.painter_at(rect);

    let center = rect.center();

    if response.hovered() {
        let factor =
            ui.input(|input| (input.smooth_scroll_delta.y * 0.004).exp() * input.zoom_delta());

        if factor > 1.001 {
            let base = ui
                .input(|input| input.pointer.hover_pos())
                .map_or(0, |position| pos_of(center, position, n));

            view.zoom = factor.max(1.15);

            view.view_start = base as f32 - n as f32 / view.zoom / 2.0;

            ui.ctx().request_repaint();
        }
    }

    let p = palette(ui);
    let radius = ((rect.width() * 0.5 - 170.0).min(rect.height() * 0.5 - 50.0)).max(60.0);

    let text_color = ui.visuals().text_color();

    let weak = ui.visuals().weak_text_color();

    let selection_bg = ui.visuals().selection.bg_fill;

    let accent = p.accent;

    let small = FontId::proportional(10.0);

    let lane_radius =
        |lane: usize| radius - 12.0 - lane as f32 * (BAND_W + BAND_GAP) - BAND_W / 2.0;

    let selection = view.selection();

    if let Some((lo, hi)) = selection {
        painter.add(Shape::line(
            arc(center, radius, ang(lo, n), ang(hi + 1, n)),
            Stroke::new(10.0, selection_bg),
        ));
    }

    let hit_bg = Color32::from_rgba_premultiplied(255, 200, 0, 90);

    for (start, end) in marks.overlapping(0, n).take(3000) {
        painter.add(Shape::line(
            arc(center, radius, ang(start, n), ang(end, n)),
            Stroke::new(10.0, hit_bg),
        ));
    }

    painter.circle_stroke(center, radius, Stroke::new(2.5, text_color));

    let step = nice_step(n).max(1);

    let mut tick = 0;

    while tick < n {
        let theta = ang(tick, n);

        let tick_len = if tick == 0 { 10.0 } else { 5.0 };

        painter.line_segment(
            [
                pt(center, radius, theta),
                pt(center, radius + tick_len, theta),
            ],
            Stroke::new(1.5, text_color),
        );

        if tick > 0 {
            rotated_text(
                &painter,
                pt(center, radius + 17.0, theta),
                &tick.to_string(),
                small.clone(),
                weak,
                tangent(theta),
            );
        }

        tick += step;
    }

    for (index, feature) in seq.features.iter().enumerate() {
        let lane = feature_lane(derived, index);

        if lane == HIDDEN {
            continue;
        }

        let middle_radius = lane_radius(lane);

        let color = display_color(feature);

        for range in &feature.ranges {
            if range.start >= range.end {
                continue;
            }

            let start = ang(range.start, n);

            let end = ang(range.end, n);

            let tip = (BAND_W / middle_radius).min((end - start) * 0.6);

            let forward_head = feature.strand == Strand::Forward && range.end == feature.end();

            let reverse_head = feature.strand == Strand::Reverse && range.start == feature.start();

            let (body_start, body_end) = if forward_head {
                (start, end - tip)
            } else if reverse_head {
                (start + tip, end)
            } else {
                (start, end)
            };

            painter.add(Shape::line(
                arc(center, middle_radius, body_start, body_end),
                Stroke::new(BAND_W, color),
            ));

            let head = |base: f32, tip_angle: f32| {
                Shape::convex_polygon(
                    vec![
                        pt(center, middle_radius + BAND_W / 2.0 + 2.0, base),
                        pt(center, middle_radius, tip_angle),
                        pt(center, middle_radius - BAND_W / 2.0 - 2.0, base),
                    ],
                    color,
                    Stroke::NONE,
                )
            };

            if forward_head {
                painter.add(head(end - tip, end));
            }

            if reverse_head {
                painter.add(head(start + tip, start));
            }

            let label_width = painter
                .layout_no_wrap(feature.name.clone(), small.clone(), Color32::BLACK)
                .size()
                .x;

            if label_width + 6.0 < (body_end - body_start).abs() * middle_radius {
                let middle = (body_start + body_end) / 2.0;

                rotated_text(
                    &painter,
                    pt(center, middle_radius, middle),
                    &feature.name,
                    small.clone(),
                    Color32::from_black_alpha(220),
                    tangent(middle),
                );
            }
        }
    }

    painter.text(
        center - vec2(0.0, 10.0),
        Align2::CENTER_CENTER,
        &seq.name,
        FontId::proportional(20.0),
        text_color,
    );

    painter.text(
        center + vec2(0.0, 14.0),
        Align2::CENTER_CENTER,
        format!("{} {}", n, seq.kind.unit(),),
        FontId::proportional(13.0),
        weak,
    );

    let enzymes = &*ENZYMES;

    let mut labels: Vec<EnzLabel> = Vec::new();

    for (index, site) in derived.digest.sites.iter().enumerate() {
        let enzyme = &enzymes[site.enzyme];

        if !view.site_visible(derived, site.enzyme, enzyme.specific_len()) {
            continue;
        }

        if labels.len() >= MAX_LABELS {
            break;
        }

        let theta = ang(site.top_cut, n);

        let position = if site.top_cut == 0 { n } else { site.top_cut };

        labels.push(EnzLabel {
            theta,
            text: format!("{} ({position})", enzyme.name,),
            site: index,
            right: theta.cos() >= 0.0,
            y: center.y + (radius + 34.0) * theta.sin(),
            rect: Rect::NOTHING,
        });
    }

    let font = FontId::proportional(13.0);

    for right_side in [true, false] {
        let mut indices: Vec<usize> = (0..labels.len())
            .filter(|&index| labels[index].right == right_side)
            .collect();

        indices.sort_by(|&a, &b| labels[a].y.total_cmp(&labels[b].y));

        let mut positions: Vec<f32> = indices.iter().map(|&index| labels[index].y).collect();

        spread(
            &mut positions,
            17.0,
            rect.top() + 12.0,
            rect.bottom() - 12.0,
        );

        let label_x = center.x
            + if right_side {
                radius + 60.0
            } else {
                -(radius + 60.0)
            };

        for (position_index, &index) in indices.iter().enumerate() {
            labels[index].y = positions[position_index];

            let label = &labels[index];

            let site = &derived.digest.sites[label.site];

            let selected = selection == Some((site.start, (site.start + site.len - 1).min(n - 1)));

            let size = painter
                .layout_no_wrap(label.text.clone(), font.clone(), text_color)
                .size();

            let origin = Pos2::new(
                if right_side {
                    label_x
                } else {
                    label_x - size.x
                },
                label.y - size.y / 2.0,
            );

            let text_rect = Rect::from_min_size(origin, size);

            let edge = Pos2::new(label_x + if right_side { -4.0 } else { 4.0 }, label.y);

            painter.add(Shape::line(
                vec![
                    pt(center, radius, label.theta),
                    pt(center, radius + 26.0, label.theta),
                    edge,
                ],
                Stroke::new(1.0, accent),
            ));

            let color = if selected {
                painter.rect_filled(
                    text_rect.expand2(vec2(4.0, 1.0)),
                    egui::CornerRadius::same(4),
                    accent,
                );

                Color32::WHITE
            } else {
                accent
            };

            painter.text(
                Pos2::new(label_x, label.y),
                if right_side {
                    Align2::LEFT_CENTER
                } else {
                    Align2::RIGHT_CENTER
                },
                &label.text,
                font.clone(),
                color,
            );

            labels[index].rect = text_rect;
        }
    }

    if let Some(position) = response.interact_pointer_pos() {
        let base = pos_of(center, position, n);

        if response.drag_started_by(egui::PointerButton::Primary) {
            view.anchor = Some(base);
            view.head = base;
            view.caret = None;
        } else if response.dragged_by(egui::PointerButton::Primary) {
            view.head = base;
        } else if response.clicked() {
            let from_label = labels
                .iter()
                .find(|label| label.rect.contains(position))
                .map(|label| {
                    let site = &derived.digest.sites[label.site];

                    (site.start, (site.start + site.len - 1).min(n - 1))
                });

            let distance = (position - center).length();

            let from_feature = seq
                .features
                .iter()
                .enumerate()
                .find(|(index, feature)| {
                    let lane = feature_lane(derived, *index);

                    lane != HIDDEN
                        && (distance - lane_radius(lane)).abs() <= BAND_W / 2.0 + 3.0
                        && feature.ranges.iter().any(|range| range.contains(&base))
                })
                .map(|(_, feature)| {
                    (
                        feature.start(),
                        feature.end().saturating_sub(1).max(feature.start()),
                    )
                });

            match from_label.or(from_feature) {
                Some((start, end)) => {
                    view.anchor = Some(start);
                    view.head = end;
                    view.caret = None;
                }
                None => {
                    view.anchor = None;
                }
            }
        }
    }

    if let Some(position) = response.hover_pos() {
        let base = pos_of(center, position, n);

        let distance = (position - center).length();

        let hovered = seq.features.iter().enumerate().find(|(index, feature)| {
            let lane = feature_lane(derived, *index);

            lane != HIDDEN
                && (distance - lane_radius(lane)).abs() <= BAND_W / 2.0 + 3.0
                && feature.ranges.iter().any(|range| range.contains(&base))
        });

        if let Some((_, feature)) = hovered {
            let _ = response.clone().on_hover_text(feature_tip(feature));

            if response.secondary_clicked() {
                view.feature_ui.open_menu(feature, position);
            }
        } else if response.secondary_clicked() {
            if let Some((lo, hi)) = view.selection() {
                if (lo..=hi).contains(&base) {
                    view.feature_ui
                        .open_menu(&selection_feature(lo, hi), position);
                }
            }
        }
    }
}
