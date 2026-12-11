//! Cabecera y panel Display.
//!
//! La interfaz modifica datos o configuración y devuelve
//! qué análisis deben actualizarse.

use crate::ui::doc_tabs::DocTab;
use crate::ui::icons;
use crate::ui::layout::{SIDE_STRIP_W, SMALL_BUTTON, STRIP_BUTTON, collapsing_header, svg_button};
use crate::ui::overlay;
use crate::ui::theme::{palette, spacing};
use eframe::egui::{self, Align, Layout, RectAlign};

use crate::analysis::genetic_code::CODES;
use crate::analysis::orf_score::Organism;
use crate::model::{SeqKind, Sequence, Topology};
use crate::ui::seqview::{DocumentDerived, EnzymeFilter, SeqViewState};

pub(crate) const ORF_PRESETS: [usize; 7] = [30, 50, 75, 100, 150, 200, 300];

#[derive(Default)]
pub(crate) struct DisplayChanges {
    pub analysis: bool,
    pub layout: bool,
}

pub(crate) fn header(
    ui: &mut egui::Ui,
    sequence: &mut Sequence,
    view: &mut SeqViewState,
    derived: &DocumentDerived,
) -> DisplayChanges {
    let topology_before = sequence.topology;

    let mut changes = DisplayChanges::default();

    let mut anchor: Option<egui::Response> = None;

    ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
        let response = ui.selectable_label(view.display_open, display_label());

        if response.clicked() {
            view.display_open = !view.display_open;
        }

        anchor = Some(response);

        if !sequence.warnings.is_empty() {
            let text = egui::RichText::new(warnings_label(sequence)).color(palette(ui).warning);
            if ui.selectable_label(false, text).clicked() {
                view.display_open = true;
            }
        }

        if sequence.kind != SeqKind::Protein {
            ui.add_space(spacing::SP_SM);
            // Orden inverso: el diseño va de derecha a izquierda.
            ui.selectable_value(
                &mut sequence.topology,
                Topology::Circular,
                tr!("Circular", "Circular"),
            )
            .on_hover_text(topology_hint());
            ui.selectable_value(
                &mut sequence.topology,
                Topology::Linear,
                tr!("Linear", "Lineal"),
            )
            .on_hover_text(topology_hint());
            ui.add_space(spacing::SP_SM);
        }

        // El nombre ocupa lo que quede y se recorta.
        ui.with_layout(Layout::left_to_right(Align::Center), |ui| {
            let meta = format!(
                "{} · {} {}",
                sequence.kind.label(),
                sequence.len(),
                sequence.kind.unit(),
            );
            let meta_width = ui
                .painter()
                .layout_no_wrap(
                    meta.clone(),
                    egui::TextStyle::Body.resolve(ui.style()),
                    palette(ui).fg_muted,
                )
                .size()
                .x;
            let name_width =
                (ui.available_width() - meta_width - ui.spacing().item_spacing.x).max(60.0);
            let name = egui::RichText::new(&sequence.name).family(crate::ui::fonts::bold());
            let response = ui
                .scope(|ui| {
                    ui.set_max_width(name_width);
                    ui.add(egui::Label::new(name).truncate())
                })
                .inner;
            if !sequence.description.is_empty() {
                response.on_hover_text(&sequence.description);
            }
            ui.add(egui::Label::new(egui::RichText::new(meta).weak()).truncate());
        });
    });

    if view.display_open
        && let Some(anchor) = anchor
    {
        let ctx = ui.ctx().clone();

        let id = ui.make_persistent_id("display_panel");

        let mut close = false;
        let mut open = true;
        let width = overlay::constrained_width(&ctx, 280.0);
        let body_height = overlay::popup_body_height(&ctx, anchor.rect.center());

        overlay::popup(&ctx, id, &anchor)
            .align(RectAlign::BOTTOM_END)
            .gap(4.0)
            .width(width)
            .open_bool(&mut open)
            .accessible_name(tr!("Display options", "Opciones de visualización"))
            .show(|ui| {
                ui.set_min_width(230.0);
                ui.set_max_width(width);

                ui.horizontal(|ui| {
                    ui.label(egui::RichText::new(display_label()).family(crate::ui::fonts::bold()));

                    ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                        let label = tr!("Close display panel", "Cerrar panel de visualización");
                        if svg_button(ui, icons::close(), label, SMALL_BUTTON, true, false)
                            .on_hover_text(label)
                            .clicked()
                        {
                            close = true;
                        }
                    });
                });

                ui.separator();

                egui::ScrollArea::vertical()
                    .max_height(body_height)
                    .auto_shrink([false, true])
                    .show(ui, |ui| {
                        if !sequence.warnings.is_empty() {
                            collapsing_header(
                                ui,
                                &warnings_label(sequence),
                                "display_warnings_open",
                                true,
                                |ui| {
                                    for warning in &sequence.warnings {
                                        ui.label(warning);
                                    }
                                },
                            );
                            ui.separator();
                        }
                        display_contents(ui, sequence, view, derived, &mut changes);
                    });
            });

        if close || !open {
            view.display_open = false;
        }
    }

    if sequence.topology != topology_before {
        changes.analysis = true;
    }

    changes
}

fn warnings_label(sequence: &Sequence) -> String {
    trf!(
        "Import warnings ({})",
        "Advertencias de importación ({})",
        sequence.warnings.len()
    )
}

pub(crate) fn show_features_label() -> &'static str {
    tr!("Show features", "Mostrar features")
}

pub(crate) fn show_enzymes_label() -> &'static str {
    tr!("Show enzymes", "Mostrar enzimas")
}

pub(crate) fn show_orfs_label() -> &'static str {
    tr!("Show ORFs", "Mostrar ORFs")
}

/// Barra lateral de Map y Sequence: capas visibles y zoom del mapa.
pub(crate) fn side_strip(
    ui: &mut egui::Ui,
    sequence: &Sequence,
    view: &mut SeqViewState,
) -> DisplayChanges {
    let mut changes = DisplayChanges::default();
    let p = palette(ui);
    let nucleotide = sequence.kind != SeqKind::Protein;
    let margin = ((SIDE_STRIP_W - STRIP_BUTTON) / 2.0) as i8;

    egui::Panel::left("doc_side_strip")
        .exact_size(SIDE_STRIP_W)
        .resizable(false)
        .frame(egui::Frame::new().fill(p.bg).inner_margin(margin))
        .show(ui, |ui| {
            ui.spacing_mut().item_spacing.y = spacing::SP_XS;
            egui::ScrollArea::vertical()
                .scroll_bar_visibility(egui::scroll_area::ScrollBarVisibility::AlwaysHidden)
                .show(ui, |ui| {
                    let nucleotide_only = tr!(
                        "Only for DNA and RNA sequences",
                        "Solo para secuencias de ADN y ARN"
                    );
                    let blocked = (!nucleotide).then_some(nucleotide_only);
                    let on = view.layers.annotations;
                    if strip_button(ui, icons::features(), show_features_label(), None, on) {
                        view.layers.annotations = !on;
                        changes.layout = true;
                    }
                    let on = nucleotide && view.layers.restriction;
                    if strip_button(ui, icons::enzymes(), show_enzymes_label(), blocked, on) {
                        view.layers.restriction = !on;
                    }
                    let on = nucleotide && view.layers.orfs;
                    if strip_button(ui, icons::orf(), show_orfs_label(), blocked, on) {
                        view.layers.orfs = !on;
                        changes.analysis = true;
                    }

                    if view.tab != DocTab::Map {
                        return;
                    }
                    ui.separator();
                    let len = sequence.len();
                    let zoomed = view.zoom > 1.0;
                    let at_max = view.zoom >= crate::ui::mapview::max_zoom(len);
                    let label = tr!("Zoom in", "Acercar");
                    let blocked = at_max.then_some(label);
                    if strip_button(ui, icons::zoom_in(), label, blocked, false) {
                        view.zoom_by(1.5, len);
                    }
                    let label = tr!("Zoom out", "Alejar");
                    let blocked = (!zoomed).then_some(label);
                    if strip_button(ui, icons::zoom_out(), label, blocked, false) {
                        view.zoom_by(1.0 / 1.5, len);
                    }
                    let label = tr!("Reset zoom", "Restablecer zoom");
                    let blocked = (!zoomed).then_some(label);
                    if strip_button(ui, icons::zoom_reset(), label, blocked, false) {
                        view.zoom = 1.0;
                    }
                    let label = tr!("Save map as PNG…", "Guardar mapa como PNG…");
                    let rect = ui.data(|data| data.get_temp(crate::ui::mapview::map_rect_id()));
                    let blocked = (sequence.is_empty() || rect.is_none()).then_some(label);
                    if strip_button(ui, icons::save(), label, blocked, false)
                        && let Some(rect) = rect
                    {
                        let name: String = sequence
                            .name
                            .chars()
                            .map(|c| {
                                if c.is_alphanumeric() || "-_ ".contains(c) {
                                    c
                                } else {
                                    '_'
                                }
                            })
                            .collect();
                        let name = if name.trim().is_empty() {
                            "map"
                        } else {
                            name.trim()
                        };
                        crate::ui::digest_ui::save_png(
                            ui.ctx(),
                            rect,
                            &format!("{name}.png"),
                            crate::ui::mapview::map_save_message,
                        );
                    }
                });
        });

    changes
}

fn strip_button(
    ui: &mut egui::Ui,
    icon: egui::ImageSource<'static>,
    label: &str,
    disabled: Option<&str>,
    selected: bool,
) -> bool {
    svg_button(ui, icon, label, STRIP_BUTTON, disabled.is_none(), selected)
        .on_hover_text(label)
        .on_disabled_hover_text(disabled.unwrap_or(label))
        .clicked()
}

pub(crate) fn display_label() -> &'static str {
    tr!("Display", "Visualización")
}

fn display_contents(
    ui: &mut egui::Ui,
    sequence: &Sequence,
    view: &mut SeqViewState,
    derived: &DocumentDerived,
    changes: &mut DisplayChanges,
) {
    let nucleotide = sequence.kind != SeqKind::Protein;

    let annotation_count = sequence
        .features
        .iter()
        .filter(|feature| feature.kind != "source")
        .count();

    let prediction_count = derived.predicted_orfs.len();

    if ui
        .checkbox(
            &mut view.layers.annotations,
            trf!(
                "Annotations ({annotation_count})",
                "Anotaciones ({annotation_count})"
            ),
        )
        .changed()
    {
        changes.layout = true;
    }

    if !nucleotide {
        ui.separator();
        panel_toggles(ui, view, false);
        return;
    }

    ui.separator();

    ui.checkbox(
        &mut view.layers.restriction,
        tr!("Restriction sites", "Sitios de restricción"),
    );

    ui.add_enabled_ui(view.layers.restriction, |ui| {
        egui::ComboBox::from_id_salt("enz_filter")
            .width(190.0)
            .selected_text(view.filter.label())
            .show_ui(ui, |ui| {
                for mode in EnzymeFilter::MODES {
                    ui.selectable_value(&mut view.filter, mode, mode.label());
                }
            });
    });

    ui.separator();

    let label = if view.layers.orfs {
        format!("ORFs ({prediction_count})",)
    } else {
        "ORFs".to_owned()
    };

    if ui.checkbox(&mut view.layers.orfs, label).changed() {
        changes.analysis = true;
    }

    ui.add_enabled_ui(view.layers.orfs, |ui| {
        ui.horizontal(|ui| {
            ui.label(tr!("Min. length", "Longitud mín."));

            egui::ComboBox::from_id_salt("orf_min")
                .selected_text(format!("≥ {} aa", view.orf_min_aa,))
                .show_ui(ui, |ui| {
                    for minimum in ORF_PRESETS {
                        if ui
                            .selectable_value(
                                &mut view.orf_min_aa,
                                minimum,
                                format!("≥ {minimum} aa",),
                            )
                            .changed()
                        {
                            changes.analysis = true;
                        }
                    }
                });
        });

        ui.label(tr!("Genetic code", "Código genético"));

        let code_idx = view.code_idx.min(CODES.len() - 1);

        let current = &CODES[code_idx];

        egui::ComboBox::from_id_salt("orf_code")
            .width(190.0)
            .selected_text(format!("{} · {}", current.id, current.label()))
            .show_ui(ui, |ui| {
                for (index, code) in CODES.iter().enumerate() {
                    if ui
                        .selectable_value(
                            &mut view.code_idx,
                            index,
                            format!("{} · {}", code.id, code.label(),),
                        )
                        .changed()
                    {
                        changes.analysis = true;
                    }
                }
            });

        if ui
            .checkbox(
                &mut view.alt_starts,
                tr!("Alternative start codons", "Codones de inicio alternativos"),
            )
            .changed()
        {
            changes.analysis = true;
        }

        if ui
            .checkbox(
                &mut view.show_truncated,
                tr!("Truncated ORFs", "ORFs truncados"),
            )
            .changed()
        {
            changes.analysis = true;
        }

        ui.label(tr!("Start signal", "Señal de inicio"));

        egui::ComboBox::from_id_salt("orf_organism")
            .width(190.0)
            .selected_text(view.organism.label())
            .show_ui(ui, |ui| {
                for organism in Organism::ALL {
                    if ui
                        .selectable_value(&mut view.organism, organism, organism.label())
                        .changed()
                    {
                        changes.analysis = true;
                    }
                }
            });

        if ui
            .checkbox(
                &mut view.layers.hide_unlikely,
                tr!("Hide unlikely ORFs", "Ocultar ORFs improbables"),
            )
            .changed()
        {
            changes.layout = true;
        }
    });

    ui.separator();
    panel_toggles(ui, view, true);
}

fn panel_toggles(ui: &mut egui::Ui, view: &mut SeqViewState, nucleotide: bool) {
    ui.checkbox(&mut view.pcr_panel_open, tr!("PCR panel", "Panel de PCR"))
        .on_hover_text(tr!(
            "Show or hide the PCR primer panel at the bottom",
            "Mostrar u ocultar el panel de primers de PCR en la parte inferior"
        ));

    ui.checkbox(&mut view.gel_panel_open, tr!("Gel panel", "Panel de gel"))
        .on_hover_text(tr!(
            "Show or hide the agarose gel panel on the right",
            "Mostrar u ocultar el panel de gel de agarosa a la derecha"
        ));

    if nucleotide {
        ui.checkbox(&mut view.gc_panel_open, tr!("GC plot", "Gráfico de GC"))
            .on_hover_text(tr!(
                "Show or hide the GC content plot at the bottom",
                "Mostrar u ocultar el gráfico de contenido en GC en la parte inferior"
            ));
    }
}

fn topology_hint() -> &'static str {
    tr!(
        "Topology: changes digests, PCR and the map",
        "Topología: cambia digestiones, PCR y mapa"
    )
}
