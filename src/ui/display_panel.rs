//! Cabecera y panel Display.
//!
//! La interfaz modifica datos o configuración y devuelve
//! qué análisis deben actualizarse.

use crate::ui::layout::collapsing_header;
use crate::ui::overlay;
use crate::ui::theme::spacing;
use eframe::egui::{self, Align, Layout, RectAlign};

use crate::genetic_code::CODES;
use crate::model::{SeqKind, Sequence, Topology};
use crate::orf_score::Organism;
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

    ui.add_space(spacing::SP_SM);

    let compact_header = ui.available_width() < 560.0;

    ui.horizontal(|ui| {
        ui.heading(&sequence.name);

        ui.weak(format!(
            "{} · {} {}",
            sequence.kind.label(),
            sequence.len(),
            sequence.kind.unit(),
        ));

        if !compact_header && sequence.kind != SeqKind::Protein {
            ui.separator();

            ui.selectable_value(
                &mut sequence.topology,
                Topology::Linear,
                tr!("Linear", "Lineal"),
            );

            ui.selectable_value(
                &mut sequence.topology,
                Topology::Circular,
                tr!("Circular", "Circular"),
            );
        }

        ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
            let response = ui.selectable_label(view.display_open, display_label());

            if response.clicked() {
                view.display_open = !view.display_open;
            }

            anchor = Some(response);
        });
    });

    if compact_header && sequence.kind != SeqKind::Protein {
        ui.horizontal(|ui| {
            ui.selectable_value(
                &mut sequence.topology,
                Topology::Linear,
                tr!("Linear", "Lineal"),
            );

            ui.selectable_value(
                &mut sequence.topology,
                Topology::Circular,
                tr!("Circular", "Circular"),
            );
        });
    }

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
                        if crate::ui::layout::icon_button(
                            ui,
                            "×",
                            tr!("Close display panel", "Cerrar panel de visualización"),
                        )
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
                        display_contents(ui, sequence, view, derived, &mut changes);
                    });
            });

        if close || !open {
            view.display_open = false;
        }
    }

    if !sequence.description.is_empty() {
        ui.weak(&sequence.description);
    }

    if !sequence.warnings.is_empty() {
        collapsing_header(
            ui,
            &trf!(
                "Import warnings ({})",
                "Advertencias de importación ({})",
                sequence.warnings.len()
            ),
            "display_warnings_open",
            false,
            |ui| {
                egui::ScrollArea::vertical()
                    .max_height(140.0)
                    .auto_shrink([false, true])
                    .show(ui, |ui| {
                        for warning in &sequence.warnings {
                            ui.label(warning);
                        }
                    });
            },
        );
    }

    ui.separator();

    if sequence.topology != topology_before {
        changes.analysis = true;
    }

    changes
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
        panel_toggles(ui, view);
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
    panel_toggles(ui, view);
}

fn panel_toggles(ui: &mut egui::Ui, view: &mut SeqViewState) {
    if ui
        .checkbox(&mut view.pcr_panel_open, tr!("PCR panel", "Panel de PCR"))
        .on_hover_text(tr!(
            "Show or hide the PCR primer panel at the bottom",
            "Mostrar u ocultar el panel de primers de PCR en la parte inferior"
        ))
        .changed()
    {
        // Panel state changes are persisted via WorkspaceState
    }

    if ui
        .checkbox(&mut view.gel_panel_open, tr!("Gel panel", "Panel de gel"))
        .on_hover_text(tr!(
            "Show or hide the agarose gel panel on the right",
            "Mostrar u ocultar el panel de gel de agarosa a la derecha"
        ))
        .changed()
    {
        // Panel state changes are persisted via WorkspaceState
    }
}
