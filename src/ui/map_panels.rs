//! Paneles de PCR y gel del mapa.
//!
//! Se mantienen separados del dibujo lineal/circular para que mapview.rs
//! conserve solo la representación del mapa.

use crate::analysis::gel::{
    Agarose, Band, Ladder, Lane, LaneKind, bands_of, build_lanes, make_lane, product_lane,
};
use crate::analysis::restriction::ENZYMES as RE_ENZYMES;
use crate::model::primer::Primer;
use crate::model::{SeqKind, Sequence, Topology};
use crate::ui::pcr_page::PcrParts;
use crate::ui::seqview::{DocumentDerived, SeqViewState};
use crate::ui::theme::{palette, spacing};
use eframe::egui;

pub(crate) fn show_pcr_panel(
    ui: &mut egui::Ui,
    seq: &Sequence,
    view: &mut SeqViewState,
    derived: &mut DocumentDerived,
    primers: &[Primer],
    reaction: &crate::analysis::tm::TmParams,
) {
    // In a short view only the summary line stays, so the map has room.
    let short = ui.available_height() < 300.0;

    egui::Panel::bottom("pcr_panel")
        .resizable(false)
        .show_separator_line(true)
        .show_collapsible(ui, &mut view.pcr_panel_open, |ui| {
            ui.horizontal(|ui| {
                ui.label(egui::RichText::new("PCR").family(crate::ui::fonts::bold()));
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if ui.button(tr!("Open PCR", "Abrir PCR")).clicked() {
                        view.pcr_page_open = true;
                    }
                });
            });

            ui.add_space(spacing::SP_XS);

            if seq.kind != SeqKind::Dna {
                ui.weak(tr!(
                    "PCR is only available for DNA sequences.",
                    "La PCR solo está disponible para secuencias de ADN."
                ));
                return;
            }

            let primer_count = primers.len();

            if primer_count < 2 {
                ui.weak(tr!(
                    "At least two saved primers are required.",
                    "Se necesitan al menos dos primers guardados."
                ));
                if ui.link(tr!("Go to Primers", "Ir a Primers")).clicked() {
                    view.request_tab = Some(crate::ui::doc_tabs::DocTab::Primers);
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
                .unwrap_or(1);

            derived.pcr_state.forward = Some(forward_index);
            derived.pcr_state.reverse = Some(reverse_index);

            let result = derived.pcr.results_for_parts(
                PcrParts {
                    sequence: seq,
                    primers,
                    reaction,
                },
                &derived.pcr_state,
                forward_index,
                reverse_index,
                Some(derived.content_revision),
            );

            let p = palette(ui);

            if let Some(error) = &result.error {
                ui.colored_label(p.danger, error);
                return;
            }

            let accepted: Vec<_> = result
                .products
                .iter()
                .filter(|product| product.accepted())
                .collect();

            ui.horizontal_wrapped(|ui| {
                ui.label(format!(
                    "{} · {}",
                    trn!(
                        result.products.len(),
                        "{} pair",
                        "{} pairs",
                        "{} pareja",
                        "{} parejas",
                        result.products.len()
                    ),
                    trn!(
                        accepted.len(),
                        "{} accepted",
                        "{} accepted",
                        "{} aceptada",
                        "{} aceptadas",
                        accepted.len()
                    )
                ));
            });

            let Some(product) = accepted.first() else {
                ui.weak(tr!(
                    "No accepted product with the current pair.",
                    "Sin producto aceptado con la pareja actual."
                ));
                return;
            };

            if short {
                return;
            }

            ui.weak(trf!(
                "Product: {} bp · {}..{}",
                "Producto: {} pb · {}..{}",
                product.product_len(),
                product.template_start + 1,
                product.template_start + product.span_len
            ));

            let lane_count = derived.pcr_state.lanes().len();
            if lane_count > 0 {
                ui.weak(trn!(
                    lane_count,
                    "{lane_count} PCR lane on the gel.",
                    "{lane_count} PCR lanes on the gel.",
                    "{lane_count} carril PCR en el gel.",
                    "{lane_count} carriles PCR en el gel."
                ));
            }
        });
}

// ---------- Right Gel Panel ----------

pub(crate) fn show_gel_panel(
    ui: &mut egui::Ui,
    seq: &Sequence,
    view: &mut SeqViewState,
    derived: &mut DocumentDerived,
) {
    // The map keeps most of a narrow window.
    let panel_width = (ui.available_width() * 0.4).min(280.0);

    egui::Panel::right("gel_panel")
        .exact_size(panel_width)
        .resizable(true)
        .show_separator_line(true)
        .show_collapsible(ui, &mut view.gel_panel_open, |ui| {
            egui::ScrollArea::vertical()
                .id_salt("gel_panel_scroll")
                .show(ui, |ui| {
                    ui.horizontal(|ui| {
                        ui.label(
                            egui::RichText::new(tr!("Agarose gel", "Gel de agarosa"))
                                .family(crate::ui::fonts::bold()),
                        );
                    });

                    ui.separator();

                    // Ladder and agarose selection
                    ui.horizontal_wrapped(|ui| {
                        ui.label(tr!("Ladder:", "Marcador:"));

                        egui::ComboBox::from_id_salt("gel_ladder_combo")
                            .selected_text(view.ladder.label())
                            .show_ui(ui, |ui| {
                                for ladder in Ladder::ALL {
                                    ui.selectable_value(&mut view.ladder, ladder, ladder.label());
                                }
                            });

                        ui.label(tr!("Agarose:", "Agarosa:"));

                        egui::ComboBox::from_id_salt("gel_agarose_combo")
                            .selected_text(view.agarose.label())
                            .show_ui(ui, |ui| {
                                for agarose in Agarose::ALL {
                                    ui.selectable_value(
                                        &mut view.agarose,
                                        agarose,
                                        agarose.label(),
                                    );
                                }
                            });
                    });

                    ui.checkbox(
                        &mut view.show_uncut,
                        tr!("Uncut lane", "Carril sin digerir"),
                    );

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
                        let mut lane = make_lane(
                            tr!("Uncut", "Sin digerir").to_owned(),
                            n,
                            circular,
                            Vec::new(),
                        );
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
                        ui.weak(tr!("No lanes to show", "No hay carriles para mostrar"));
                        return;
                    }

                    // Render gel
                    render_gel(ui, &lanes, view.ladder, view.agarose, n);
                });
        });
}

fn render_gel(ui: &mut egui::Ui, lanes: &[Lane], ladder: Ladder, agarose: Agarose, n: usize) {
    let lane_width = 44.0;
    let gap = 10.0;
    let left = 44.0;

    let width = left + (lanes.len() + 1) as f32 * (lane_width + gap) + 70.0;

    let (rect, response) = ui.allocate_exact_size(
        egui::vec2(width.min(ui.available_width()), 340.0),
        egui::Sense::click(),
    );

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

        painter.rect_filled(
            well,
            egui::CornerRadius::same(1),
            egui::Color32::from_gray(8),
        );
    }

    let mut last_y = f32::MIN;

    for &size in ladder.bands() {
        let y = y_of(size);
        let alpha = (80.0 + 150.0 * ladder.intensity(size)) as u8;

        painter.rect_filled(
            egui::Rect::from_min_size(
                egui::Pos2::new(lane_x(0), y - 1.0),
                egui::vec2(lane_width, 2.5),
            ),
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
        tr!("Ladder", "Marcador"),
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

        response.clone().on_hover_text(trf!(
            "{} bp{}\n{}..{}",
            "{} pb{}\n{}..{}",
            band.size,
            count,
            band.range.0 + 1,
            band.range.1 + 1,
        ));
    }
}
