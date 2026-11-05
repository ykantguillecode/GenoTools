//! Cabecera del documento y panel flotante Display (capas, filtros, parámetros de ORFs).

use eframe::egui::{self, Align, Align2, Color32, Layout, Pos2, vec2};

use crate::analysis::codons::is_orf_kind;
use crate::genetic_code::CODES;
use crate::model::{SeqKind, Sequence, Topology};
use crate::orf_score::Organism;
use crate::restriction::Digest;
use crate::ui::seqview::{AUTO_DIGEST_LIMIT, EnzymeFilter, SeqViewState, refresh_orfs, relayout};

const ORF_PRESETS: [usize; 7] = [30, 50, 75, 100, 150, 200, 300];

pub fn header(ui: &mut egui::Ui, seq: &mut Sequence, view: &mut SeqViewState) {
    let topology_before = seq.topology;
    let mut relayout_needed = false;
    let mut orf_dirty = false;
    let mut anchor: Option<Pos2> = None;

    ui.add_space(6.0);
    ui.horizontal(|ui| {
        ui.heading(&seq.name);
        ui.weak(format!(
            "{} · {} {}",
            seq.kind.label(),
            seq.len(),
            seq.kind.unit()
        ));

        if seq.kind != SeqKind::Protein {
            ui.separator();
            ui.selectable_value(&mut seq.topology, Topology::Linear, "Linear");
            ui.selectable_value(&mut seq.topology, Topology::Circular, "Circular");
        }

        ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
            let resp = ui.selectable_label(view.display_open, "Display");
            if resp.clicked() {
                view.display_open = !view.display_open;
            }
            anchor = Some(resp.rect.right_bottom());
        });
    });

    // Panel flotante anclado bajo el botón. Se cierra con el botón Display o con la ×;
    // no se cierra al hacer clic fuera, porque los desplegables de dentro cuentan como "fuera".
    if view.display_open {
        if let Some(a) = anchor {
            let ctx = ui.ctx().clone();
            let id = ui.make_persistent_id("display_panel");
            let mut close = false;

            egui::Area::new(id)
                .order(egui::Order::Foreground)
                .pivot(Align2::RIGHT_TOP)
                .fixed_pos(a + vec2(0.0, 4.0))
                .show(&ctx, |ui| {
                    egui::Frame::popup(ui.style()).show(ui, |ui| {
                        ui.set_min_width(230.0);
                        ui.horizontal(|ui| {
                            ui.strong("Display");
                            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                                if ui.small_button("×").clicked() {
                                    close = true;
                                }
                            });
                        });
                        ui.separator();
                        display_contents(ui, seq, view, &mut relayout_needed, &mut orf_dirty);
                    });
                });

            if close {
                view.display_open = false;
            }
        }
    }

    if !seq.description.is_empty() {
        ui.weak(&seq.description);
    }
    for w in &seq.warnings {
        ui.colored_label(Color32::YELLOW, format!("⚠ {w}"));
    }
    ui.separator();

    // Al cambiar la topología cambian los sitios y los ORFs que cruzan el origen.
    let topology_changed = seq.topology != topology_before;
    if topology_changed {
        view.digest = if seq.len() <= AUTO_DIGEST_LIMIT {
            Digest::analyse(seq)
        } else {
            Digest::default()
        };
    }
    if orf_dirty || topology_changed {
        refresh_orfs(seq, view);
    } else if relayout_needed {
        relayout(seq, view);
    }
}

/// Contenido del panel Display: una columna estrecha con una sección por capa.
fn display_contents(
    ui: &mut egui::Ui,
    seq: &Sequence,
    view: &mut SeqViewState,
    relayout_needed: &mut bool,
    orf_dirty: &mut bool,
) {
    let nucleotide = seq.kind != SeqKind::Protein;
    let n_annot = seq
        .features
        .iter()
        .filter(|f| f.kind != "source" && !is_orf_kind(&f.kind))
        .count();
    let n_orf = seq.features.iter().filter(|f| is_orf_kind(&f.kind)).count();

    if ui
        .checkbox(
            &mut view.layers.annotations,
            format!("Annotations ({n_annot})"),
        )
        .changed()
    {
        *relayout_needed = true;
    }

    if !nucleotide {
        return;
    }

    ui.separator();
    ui.checkbox(&mut view.layers.restriction, "Restriction sites");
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
        format!("ORFs ({n_orf})")
    } else {
        "ORFs".to_owned()
    };
    if ui.checkbox(&mut view.layers.orfs, label).changed() {
        *orf_dirty = true;
    }

    ui.add_enabled_ui(view.layers.orfs, |ui| {
        ui.horizontal(|ui| {
            ui.label("Min. length");
            egui::ComboBox::from_id_salt("orf_min")
                .selected_text(format!("≥ {} aa", view.orf_min_aa))
                .show_ui(ui, |ui| {
                    for m in ORF_PRESETS {
                        if ui
                            .selectable_value(&mut view.orf_min_aa, m, format!("≥ {m} aa"))
                            .changed()
                        {
                            *orf_dirty = true;
                        }
                    }
                });
        });

        ui.label("Genetic code");
        let current = &CODES[view.code_idx];
        egui::ComboBox::from_id_salt("orf_code")
            .width(190.0)
            .selected_text(format!("{} · {}", current.id, current.name))
            .show_ui(ui, |ui| {
                for (i, c) in CODES.iter().enumerate() {
                    if ui
                        .selectable_value(&mut view.code_idx, i, format!("{} · {}", c.id, c.name))
                        .changed()
                    {
                        *orf_dirty = true;
                    }
                }
            });

        if ui
            .checkbox(&mut view.alt_starts, "Alternative start codons")
            .changed()
        {
            *orf_dirty = true;
        }
        if ui
            .checkbox(&mut view.show_truncated, "Truncated ORFs")
            .changed()
        {
            *orf_dirty = true;
        }

        ui.label("Start signal");
        egui::ComboBox::from_id_salt("orf_organism")
            .width(190.0)
            .selected_text(view.organism.label())
            .show_ui(ui, |ui| {
                for o in Organism::ALL {
                    if ui
                        .selectable_value(&mut view.organism, o, o.label())
                        .changed()
                    {
                        *orf_dirty = true;
                    }
                }
            });
        if ui
            .checkbox(&mut view.layers.hide_unlikely, "Hide unlikely ORFs")
            .changed()
        {
            *relayout_needed = true;
        }
    });
}
