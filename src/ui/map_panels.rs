//! Paneles de PCR y gel del mapa.
//!
//! Se mantienen separados del dibujo lineal/circular para que mapview.rs
//! conserve solo la representación del mapa.

use crate::analysis::gel::{Agarose, Ladder};
use crate::model::primer::Primer;
use crate::model::{SeqKind, Sequence};
use crate::ui::digest_ui;
use crate::ui::pcr_page::PcrParts;
use crate::ui::seqview::{DocumentDerived, SeqViewState};
use crate::ui::theme::{palette, spacing};
use eframe::egui;

pub(crate) fn show_gc_panel(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState) {
    // O(n) cada fotograma; por encima de 2 Mb no se dibuja.
    const MAX_BASES: usize = 2_000_000;

    let n = seq.len();
    let window = (n / 100).clamp(20, 1000).min(n);
    let step = (n / 500).max(1);
    let p = palette(ui);
    let highlight = view
        .selection(n)
        .and_then(|span| span.linear(n))
        .map(|range| {
            crate::ui::charts::ChartHighlight::new(range.start / step, (range.end - 1) / step)
        });

    egui::Panel::bottom("gc_panel")
        .resizable(false)
        .show_separator_line(true)
        .show_collapsible(ui, &mut view.gc_panel_open, |ui| {
            ui.horizontal(|ui| {
                ui.label(
                    egui::RichText::new(tr!("GC content", "Contenido en GC"))
                        .family(crate::ui::fonts::bold()),
                );
                ui.weak(trf!("window {} bp", "ventana {} pb", window));
            });
            ui.add_space(spacing::SP_XS);

            if n > MAX_BASES {
                ui.weak(tr!(
                    "The sequence is too long for the GC plot.",
                    "La secuencia es demasiado larga para el gráfico de GC."
                ));
                return;
            }

            let values = crate::analysis::tm::gc_profile(&seq.residues, window, step);
            let whole = seq
                .residues
                .bytes()
                .filter(|b| matches!(b.to_ascii_uppercase(), b'G' | b'C' | b'S'))
                .count() as f32
                * 100.0
                / n as f32;
            crate::ui::charts::line_chart(
                ui,
                &[("GC %", &values, p.accent)],
                &trf!("Position (×{step} bp)", "Posición (×{step} pb)"),
                "GC %",
                Some((0.0, 100.0)),
                &[(whole, p.fg_muted, tr!("mean", "media"))],
                110.0,
                highlight,
            );
        });
}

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

            let forward_index = view
                .pcr_state
                .forward
                .filter(|&index| index < primer_count)
                .unwrap_or(0);
            let reverse_index = view
                .pcr_state
                .reverse
                .filter(|&index| index < primer_count)
                .unwrap_or(1);

            view.pcr_state.forward = Some(forward_index);
            view.pcr_state.reverse = Some(reverse_index);

            let result = derived.pcr.results_for_parts(
                PcrParts {
                    sequence: seq,
                    primers,
                    reaction,
                },
                &view.pcr_state,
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
                        "{} aceptado",
                        "{} aceptados",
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

            let lane_count = view.pcr_state.lanes().len();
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
    extra: &[crate::analysis::gel::GelSource],
) {
    // The map keeps most of a narrow window.
    let panel_width = (ui.available_width() * 0.4).min(280.0);

    // Copia local: el contenido del panel necesita `view` entero.
    let mut open = view.gel_panel_open;

    egui::Panel::right("gel_panel")
        .exact_size(panel_width)
        .resizable(true)
        .show_separator_line(true)
        .show_collapsible(ui, &mut open, |ui| {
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

                    // Cerrado por defecto y solo si hay otros documentos: no mueve el panel de un documento solo.
                    if !extra.is_empty() {
                        egui::CollapsingHeader::new(tr!("Other documents", "Otros documentos"))
                            .id_salt("gel_other_documents")
                            .default_open(false)
                            .show(ui, |ui| {
                                for source in extra {
                                    let mut on = view.gel_documents.contains(&source.uid);
                                    if ui.checkbox(&mut on, &source.name).changed() {
                                        view.gel_documents.retain(|uid| *uid != source.uid);
                                        if on {
                                            view.gel_documents.push(source.uid.clone());
                                        }
                                    }
                                }
                            });
                    }

                    ui.separator();

                    // Build lanes
                    let lanes = digest_ui::gel_lanes(seq, view, derived, extra);

                    if lanes.is_empty() {
                        ui.weak(tr!("No lanes to show", "No hay carriles para mostrar"));
                        return;
                    }

                    // Render gel
                    let width = ui.available_width();
                    digest_ui::gel(ui, &lanes, view.ladder, view.agarose, width);
                });
        });

    view.gel_panel_open = open;
}
