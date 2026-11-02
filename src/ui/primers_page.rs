//! Pestaña Primers: condiciones arriba y lista de oligos debajo.

use eframe::egui;

use crate::analysis::tm::TmParams;
use crate::model::{SeqKind, Sequence};
use crate::ui::seqview::{SeqViewState, TOP_PAD};

pub fn show(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState) {
    // Reserva el espacio del selector flotante de vistas.
    ui.add_space(TOP_PAD);

    if seq.kind != SeqKind::Dna {
        ui.weak("Las herramientas de primers disponibles por ahora son para ADN.");
        return;
    }

    // Fuera del ScrollArea: permanece arriba al desplazar la lista.
    reaction_conditions(ui, &mut view.reaction);

    ui.add_space(6.0);
    ui.separator();
    ui.add_space(6.0);

    egui::ScrollArea::vertical()
        .id_salt("primers_list_scroll")
        .auto_shrink([false, false])
        .show(ui, |ui| {
            ui.heading("Primers");
            ui.weak("Todavía no hay una lista de oligos implementada.");
        });
}

/// Fila superior de condiciones usadas para calcular la Tm.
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
            )
            .on_hover_text("Concentración de oligo usada para calcular la Tm.");

            ui.separator();

            ui.label("Na⁺/K⁺");
            ui.add(
                egui::DragValue::new(&mut r.mono_mm)
                    .speed(1.0)
                    .range(0.0..=1000.0)
                    .suffix(" mM"),
            );

            ui.separator();

            ui.label("Mg²⁺");
            ui.add(
                egui::DragValue::new(&mut r.mg_mm)
                    .speed(0.1)
                    .range(0.0..=100.0)
                    .suffix(" mM"),
            );

            ui.separator();

            ui.label("dNTP");
            ui.add(
                egui::DragValue::new(&mut r.dntp_mm)
                    .speed(0.05)
                    .range(0.0..=10.0)
                    .suffix(" mM"),
            )
            .on_hover_text(
                "Concentración total: suma de los cuatro dNTP, no de cada uno.",
            );

            ui.separator();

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