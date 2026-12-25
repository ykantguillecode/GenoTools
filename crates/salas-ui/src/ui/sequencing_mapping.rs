//! "Mapping to {reference}" section of the shotgun results: cards, depth chart, gaps and variants.

use crate::analysis::sequencing::report::{LowRegion, MappingReport, ShotgunReport, Variant};
use crate::ui::charts::{grouped, position_chart};
use crate::ui::layout::section_header;
use crate::ui::sequencing_results_page::percent;
use crate::ui::theme::{palette, spacing};
use egui::{Button, RichText, Ui};

const TABLE_HEIGHT: f32 = 220.0;
/// Characters of a base change shown before cutting it with "…".
const MAX_CHANGE: usize = 12;

/// Mean depth as `12.3×` with the decimal mark of the UI language.
fn depth_text(depth: f64) -> String {
    format!("{depth:.1}×").replace('.', tr!(".", ","))
}

/// Allele text; empty means a gap ("-") and long ones are cut.
fn allele(bases: &str) -> String {
    if bases.is_empty() {
        "-".to_owned()
    } else if bases.chars().count() > MAX_CHANGE {
        let head: String = bases.chars().take(MAX_CHANGE).collect();
        format!("{head}…")
    } else {
        bases.to_owned()
    }
}

fn change_text(v: &Variant) -> String {
    format!("{} → {}", allele(&v.reference), allele(&v.alt))
}

/// Draws the section. Returns the 0-based reference base the user clicked, if any.
/// `clickable`: the reference document is known, so a click can go to it.
pub fn show(ui: &mut Ui, shotgun: &ShotgunReport, clickable: bool) -> Option<usize> {
    let mapping = shotgun.mapping.as_ref()?;
    let tech = shotgun.tech;
    let p = palette(ui);
    let mut goto = None;

    section_header(
        ui,
        &trf!("Mapping to {}", "Mapeo a {}", mapping.reference_name),
    );
    ui.add_space(spacing::SP_XS);

    let depth_label = tech.useful_depth_label();
    let cards = [
        (
            tr!("Mapped", "Mapeadas"),
            // The mapper only sees the reads that passed the filter.
            percent(
                mapping.mapped as f64 / shotgun.filter.reads_kept.max(1) as f64,
                1,
            ),
        ),
        (depth_label.as_str(), depth_text(mapping.mean_depth)),
        ("≥ 1×", percent(mapping.breadth, 1)),
        ("≥ 10×", percent(mapping.callable, 1)),
    ];
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = egui::vec2(spacing::SP_SM, spacing::SP_SM);
        for (label, value) in &cards {
            egui::Frame::new()
                .fill(p.surface)
                .stroke(egui::Stroke::new(1.0, p.border))
                .corner_radius(6.0)
                .inner_margin(spacing::SP_MD)
                .show(ui, |ui| {
                    ui.set_width(110.0);
                    ui.vertical_centered(|ui| {
                        ui.label(
                            RichText::new(value.as_str())
                                .size(20.0)
                                .color(p.fg)
                                .strong(),
                        );
                        ui.add_space(2.0);
                        ui.label(RichText::new(*label).size(12.0).color(p.fg_muted));
                    });
                });
        }
    });
    if mapping.ambiguous > 0 {
        ui.weak(trf!(
            "{} mapped reads fall in repeats and have no unique place; their depth per copy is not reliable.",
            "{} lecturas mapeadas caen en repeticiones y no tienen un sitio único; su profundidad por copia no es fiable.",
            grouped(mapping.ambiguous)
        ));
    }
    ui.add_space(spacing::SP_SM);

    position_chart(
        ui,
        &[
            (
                tr!("Mean useful depth", "Profundidad útil media"),
                mapping.depth_mean.as_slice(),
                p.accent,
            ),
            (
                tr!("Minimum", "Mínimo"),
                mapping.depth_min.as_slice(),
                p.danger,
            ),
        ],
        mapping.bin,
        tr!(
            "Position in the reference (bp)",
            "Posición en la referencia (pb)"
        ),
        &depth_label,
        200.0,
    );
    ui.weak(tech.variant_criterion());
    ui.add_space(spacing::SP_MD);

    gap_table(ui, mapping, clickable, &mut goto);
    ui.add_space(spacing::SP_MD);
    variant_table(ui, mapping, clickable, &mut goto);
    goto
}

fn cell(ui: &mut Ui, width: f32, text: impl Into<RichText>) {
    ui.add_sized(
        [width, ui.spacing().interact_size.y],
        egui::Label::new(text.into()),
    );
}

/// A position cell that goes to the reference when clicked.
fn position_cell(ui: &mut Ui, width: f32, text: String, clickable: bool) -> bool {
    let button = Button::selectable(false, text);
    let response = ui.add_enabled(clickable, |ui: &mut Ui| {
        ui.add_sized([width, ui.spacing().interact_size.y], button)
    });
    response
        .on_hover_text(tr!(
            "Show this base in the reference document",
            "Mostrar esta base en el documento de referencia"
        ))
        .clicked()
}

/// What the user asked for with the consensus and export buttons.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MappingAction {
    OpenConsensus,
    ExportConsensus,
    ExportVariants,
}

/// Why the mapping has no consensus, if it has none.
pub fn no_consensus_reason(mapping: &MappingReport, has_reference: bool) -> Option<&'static str> {
    if mapping.variants_truncated {
        Some(tr!(
            "The variant list was truncated, so the consensus would miss variants.",
            "La lista de variantes se truncó, así que al consenso le faltarían variantes."
        ))
    } else if !has_reference {
        Some(tr!(
            "The reference document is not available.",
            "El documento de referencia no está disponible."
        ))
    } else {
        None
    }
}

/// Buttons under the mapping section. The consensus ones need the reference and a full variant list.
pub fn actions(ui: &mut Ui, mapping: &MappingReport, has_reference: bool) -> Option<MappingAction> {
    let reason = no_consensus_reason(mapping, has_reference);
    let mut action = None;
    ui.add_space(spacing::SP_SM);
    ui.horizontal_wrapped(|ui| {
        let mut consensus_button = |ui: &mut Ui, label: &str, which| {
            let response = ui.add_enabled(reason.is_none(), Button::new(label));
            let response = match reason {
                Some(r) => response.on_disabled_hover_text(r),
                None => response,
            };
            if response.clicked() {
                action = Some(which);
            }
        };
        consensus_button(
            ui,
            tr!(
                "Open consensus as document",
                "Abrir consenso como documento"
            ),
            MappingAction::OpenConsensus,
        );
        consensus_button(
            ui,
            tr!("Export consensus (FASTA)", "Exportar consenso (FASTA)"),
            MappingAction::ExportConsensus,
        );
        if ui
            .button(tr!("Export variants (CSV)", "Exportar variantes (CSV)"))
            .clicked()
        {
            action = Some(MappingAction::ExportVariants);
        }
    });
    action
}

fn gap_table(ui: &mut Ui, mapping: &MappingReport, clickable: bool, goto: &mut Option<usize>) {
    let low: Vec<(&LowRegion, bool)> = (mapping.low.iter().map(|g| (g, false)))
        .chain(mapping.uncallable.iter().map(|g| (g, true)))
        .collect();
    section_header(
        ui,
        tr!("Low-coverage regions", "Regiones de baja cobertura"),
    );
    if low.is_empty() {
        ui.weak(tr!("No gaps.", "Sin huecos."));
        return;
    }
    ui.weak(trn!(
        low.len(),
        "{n} region with useful depth below 10.",
        "{n} regions with useful depth below 10.",
        "{n} región con profundidad útil menor que 10.",
        "{n} regiones con profundidad útil menor que 10.",
        n = low.len()
    ));
    let row = ui.spacing().interact_size.y;
    egui::ScrollArea::vertical()
        .id_salt("mapping_gaps")
        .max_height(TABLE_HEIGHT)
        .auto_shrink([false, true])
        .show_rows(ui, row, low.len(), |ui, rows| {
            for &(gap, ambiguous_only) in &low[rows] {
                ui.horizontal(|ui| {
                    // 1-based and inclusive on screen; `end` is half-open.
                    let text = format!(
                        "{}–{}",
                        grouped(gap.start as u64 + 1),
                        grouped(gap.end as u64)
                    );
                    if position_cell(ui, 150.0, text, clickable) {
                        *goto = Some(gap.start);
                    }
                    cell(
                        ui,
                        90.0,
                        format!("{} bp", grouped((gap.end - gap.start) as u64))
                            .replace("bp", tr!("bp", "pb")),
                    );
                    ui.label(if ambiguous_only {
                        tr!("Ambiguous reads only", "Solo lecturas ambiguas")
                    } else if gap.empty {
                        tr!("No reliable bases", "Sin bases fiables")
                    } else {
                        tr!("Low depth", "Poca profundidad")
                    });
                });
            }
        });
}

fn variant_table(ui: &mut Ui, mapping: &MappingReport, clickable: bool, goto: &mut Option<usize>) {
    let variants = &mapping.variants;
    section_header(ui, tr!("Variants", "Variantes"));
    if variants.is_empty() {
        ui.weak(tr!("No variants found.", "No se encontraron variantes."));
        return;
    }
    if mapping.variants_truncated {
        ui.weak(tr!(
            "The list was cut: only the first variants are shown.",
            "La lista se cortó: solo se muestran las primeras variantes."
        ));
    }
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = spacing::SP_SM;
        for (w, name) in [
            (80.0, tr!("Position", "Posición")),
            (130.0, tr!("Change", "Cambio")),
            (80.0, tr!("Useful depth", "Prof. útil")),
            (70.0, tr!("Frequency", "Frecuencia")),
            (90.0, tr!("Fwd / rev", "Dir. / inv.")),
        ] {
            cell(ui, w, RichText::new(name).weak());
        }
    });
    let row = ui.spacing().interact_size.y;
    egui::ScrollArea::vertical()
        .id_salt("mapping_variants")
        .max_height(TABLE_HEIGHT)
        .auto_shrink([false, true])
        .show_rows(ui, row, variants.len(), |ui, rows| {
            for v in &variants[rows] {
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = spacing::SP_SM;
                    if position_cell(ui, 80.0, grouped(v.pos as u64 + 1), clickable) {
                        *goto = Some(v.pos);
                    }
                    let change = ui.add_sized(
                        [130.0, row],
                        egui::Label::new(change_text(v)),
                    );
                    if v.reference.chars().count() > MAX_CHANGE || v.alt.chars().count() > MAX_CHANGE {
                        change.on_hover_text(format!("{} → {}", v.reference, v.alt));
                    }
                    cell(ui, 60.0, v.depth.to_string());
                    cell(ui, 70.0, percent(f64::from(v.frequency), 1));
                    cell(ui, 90.0, format!("{} / {}", v.forward, v.reverse));
                    if v.strand_bias {
                        ui.label(tr!("strand bias", "sesgo de hebra")).on_hover_text(tr!(
                            "Both strands are well covered but the alternative is missing on one of them.",
                            "Ambas hebras están bien cubiertas pero el alternativo falta en una."
                        ));
                    }
                    if v.homopolymer {
                        ui.label(tr!("homopolymer", "homopolímero")).on_hover_text(tr!(
                            "A one-base indel in a run of four or more equal bases: common sequencing error.",
                            "Indel de una base en una racha de cuatro o más bases iguales: error de secuenciación frecuente."
                        ));
                    }
                });
            }
        });
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::analysis::sequencing::report::{FilterStats, ReadTech};
    use egui_kittest::kittest::Queryable as _;

    pub(crate) fn shotgun_with_mapping() -> ShotgunReport {
        ShotgunReport {
            tech: ReadTech::Short,
            filter: FilterStats {
                reads_in: 1000,
                reads_kept: 800,
                bases_in: 100_000,
                bases_kept: 80_000,
            },
            mapping: Some(MappingReport {
                reference_name: "pUC19".into(),
                reference_len: 3000,
                circular: true,
                mapped: 600,
                ambiguous: 0,
                mean_depth: 25.0,
                breadth: 0.98,
                callable: 0.9,
                bin: 3,
                depth_mean: vec![25.0; 1000],
                depth_min: vec![20.0; 1000],
                low: vec![LowRegion {
                    start: 499,
                    end: 520,
                    empty: true,
                }],
                uncallable: vec![],
                variants: vec![Variant {
                    pos: 149,
                    reference: "A".into(),
                    alt: "G".into(),
                    depth: 30,
                    forward: 15,
                    reverse: 0,
                    frequency: 0.5,
                    strand_bias: true,
                    homopolymer: true,
                }],
                variants_truncated: false,
            }),
            assembly: None,
        }
    }

    fn harness(
        shotgun: ShotgunReport,
    ) -> egui_kittest::Harness<'static, (ShotgunReport, Option<usize>)> {
        egui_kittest::Harness::builder()
            .with_size(egui::vec2(900.0, 1400.0))
            .with_accessibility_check(false)
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui_state(
                |ui, (shotgun, goto): &mut (ShotgunReport, Option<usize>)| {
                    if let Some(position) = show(ui, shotgun, true) {
                        *goto = Some(position);
                    }
                },
                (shotgun, None),
            )
    }

    #[test]
    fn mapping_section_lists_variants_and_gaps() {
        let mut harness = harness(shotgun_with_mapping());
        harness.run_steps(3);
        harness.get_by_label("Mapping to pUC19");
        // 600 of the 800 reads that passed the filter.
        harness.get_by_label("75.0%");
        harness.get_by_label("25.0×");
        harness.get_by_label("98.0%");
        harness.get_by_label("90.0%");
        // One-based on screen: the 0-based gap 499..520 is bases 500 to 520.
        harness.get_by_label("500–520");
        harness.get_by_label("No reliable bases");
        harness.get_by_label("150");
        harness.get_by_label("A → G");
        harness.get_by_label("strand bias");
        harness.get_by_label("homopolymer");
    }

    #[test]
    fn clicking_a_variant_requests_the_reference_position() {
        let mut harness = harness(shotgun_with_mapping());
        harness.run_steps(3);
        harness.get_by_label("150").click();
        harness.run_steps(2);
        assert_eq!(harness.state().1, Some(149));

        harness.get_by_label("500–520").click();
        harness.run_steps(2);
        assert_eq!(harness.state().1, Some(499));
    }
}
