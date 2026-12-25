//! Diseñador de parejas (modal).
//!
//! Lista y detalle utilizan scrolls independientes.

use std::ops::Range;

use crate::analysis::anneal::BindingSite;
use crate::analysis::oligo::{self, Severity};
use crate::analysis::primer_design::{self, DesignOptions, DesignReport, PrimerPair};
use crate::analysis::tm::TmParams;
use crate::model::primer::Primer;
use crate::model::{SeqKind, Sequence, Strand};
use crate::ui::layout::collapsing_header;
use crate::ui::primer_preview::PrimerPreview;
use crate::ui::sequence_viewer::{
    PrimerLayout, PrimerMark, SequenceBlock, base_x, draw_primers_with_mismatches, draw_ruler,
    draw_strands,
};
use crate::ui::theme::spacing;
use crate::ui::window_frame::{self, WindowFrame};
use eframe::egui;

const PANEL_GAP: f32 = 14.0;

pub enum DesignerResult {
    AddPair { forward: Primer, reverse: Primer },
    Cancel,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum DetailTab {
    Product,
    Forward,
    Reverse,
}

struct GeneratedFor {
    residues: String,
    reaction: [f64; 4],
    options: DesignOptions,
    target: Range<usize>,
}

pub struct PrimerDesigner {
    target: Range<usize>,
    options: DesignOptions,
    prefix: String,
    report: Option<DesignReport>,
    generated_for: Option<GeneratedFor>,
    selected: usize,
    detail_tab: DetailTab,
    error: Option<String>,
}

impl PrimerDesigner {
    pub fn new(target: Range<usize>, items: &[Primer]) -> Self {
        let mut number = 1;

        let prefix = loop {
            let prefix = format!("PCR{number}");
            let forward_name = format!("{prefix}_F");
            let reverse_name = format!("{prefix}_R");

            if !items
                .iter()
                .any(|primer| primer.name == forward_name || primer.name == reverse_name)
            {
                break prefix;
            }

            number += 1;
        };

        Self {
            target,
            options: crate::ui::settings::current().primer_design,
            prefix,
            report: None,
            generated_for: None,
            selected: 0,
            detail_tab: DetailTab::Product,
            error: None,
        }
    }

    /// Muestra el diálogo modal de diseño de primers.
    /// Devuelve Some(DesignerResult) si se confirmó, None si se canceló o sigue abierto.
    pub fn show(
        &mut self,
        ctx: &egui::Context,
        seq: &Sequence,
        reaction: &TmParams,
        items: &[Primer],
    ) -> Option<DesignerResult> {
        let mut result = None;

        let available = ctx.content_rect().size();
        // El ancho incluye el marco del diálogo; deja margen para que los
        // controles de la cabecera nunca queden fuera de la ventana.
        let dialog_width = (available.x - 56.0).clamp(520.0, 1200.0);
        let content_height = (available.y - 170.0).clamp(300.0, 700.0);
        let mut add = false;
        let mut cancel = false;

        let enter = window_frame::enter_is_free(ctx);

        let response = WindowFrame::show_modal(
            ctx,
            egui::Id::NULL.with("primer_designer"),
            tr!("Design primer pair", "Diseñar pareja de primers"),
            dialog_width,
            |ui| {
                egui::ScrollArea::vertical()
                    .max_height(content_height)
                    .auto_shrink([false, true])
                    .scroll_bar_visibility(egui::scroll_area::ScrollBarVisibility::AlwaysVisible)
                    .show(ui, |ui| {
                        self.contents(ui, seq, reaction);
                    });

                ui.add_space(spacing::SP_SM);
                ui.separator();
                ui.add_space(spacing::SP_XS);
                self.footer_ui(ui, enter, &mut add, &mut cancel);
            },
        );

        if response.close_requested || cancel {
            return Some(DesignerResult::Cancel);
        }

        if add {
            match self.build_pair(items) {
                Ok((forward, reverse)) => {
                    result = Some(DesignerResult::AddPair { forward, reverse });
                }
                Err(error) => {
                    self.error = Some(error);
                }
            }
        }

        result
    }

    fn contents(&mut self, ui: &mut egui::Ui, seq: &Sequence, reaction: &TmParams) {
        ui.spacing_mut().item_spacing.y = 5.0;

        ui.horizontal_wrapped(|ui| {
            ui.label(trf!(
                "Target: {}–{} bp",
                "Objetivo: {}–{} pb",
                self.target.start + 1,
                self.target.end,
            ));

            ui.separator();

            ui.weak(format!(
                "{} bases",
                self.target.end.saturating_sub(self.target.start),
            ));

            ui.separator();
            ui.weak(tr!(
                "Primers outside the selection",
                "Primers externos a la selección"
            ));
        });

        crate::ui::components::help_text(
            ui,
            tr!(
                "Does not design products that cross the origin. Does not check pair specificity. Hairpins and dimers are reported but do not change the ranking.",
                "No diseña productos que crucen el origen. No evalúa la especificidad de la pareja. Las horquillas y los dímeros se informan pero no cambian la ordenación."
            ),
        );

        collapsing_header(
            ui,
            tr!("Design parameters", "Parámetros de diseño"),
            "primer_designer_parameters_open_v2",
            true,
            |ui| self.options_ui(ui),
        );

        self.invalidate_if_changed(seq, reaction);

        ui.horizontal_wrapped(|ui| {
            if ui
                .button(tr!("Generate pairs", "Generar parejas"))
                .clicked()
            {
                self.generate(seq, reaction);
            }

            ui.add_space(10.0);
            ui.label(tr!("Prefix", "Prefijo"));

            ui.add(
                egui::TextEdit::singleline(&mut self.prefix)
                    .id_salt("primer_designer_prefix")
                    .desired_width(150.0),
            );

            if let Some(report) = &self.report {
                ui.separator();

                ui.weak(trf!(
                    "{} F / {} R · {} combinations",
                    "{} F / {} R · {} combinaciones",
                    report.forward_candidates,
                    report.reverse_candidates,
                    report.evaluated_pairs,
                ));
            }
        });

        ui.separator();

        let body_height = ui.available_height().max(0.0);

        let body_width = ui.available_width();

        ui.allocate_ui_with_layout(
            egui::vec2(body_width, body_height),
            egui::Layout::top_down(egui::Align::Min),
            |ui| {
                ui.set_min_size(egui::vec2(body_width, body_height));

                self.workspace_ui(ui, seq, reaction, body_height);
            },
        );
    }

    fn workspace_ui(
        &mut self,
        ui: &mut egui::Ui,
        seq: &Sequence,
        reaction: &TmParams,
        height: f32,
    ) {
        let usable_width = (ui.available_width() - PANEL_GAP).max(0.0);

        let list_width = (usable_width * 0.40).clamp(370.0, 660.0).min(usable_width);

        let detail_width = (usable_width - list_width).max(0.0);

        ui.horizontal_top(|ui| {
            ui.spacing_mut().item_spacing.x = PANEL_GAP;

            ui.allocate_ui_with_layout(
                egui::vec2(list_width, height),
                egui::Layout::top_down(egui::Align::Min),
                |ui| {
                    ui.set_width(list_width);
                    ui.set_min_height(height);
                    self.candidate_list_ui(ui, height);
                },
            );

            ui.allocate_ui_with_layout(
                egui::vec2(detail_width, height),
                egui::Layout::top_down(egui::Align::Min),
                |ui| {
                    ui.set_width(detail_width);
                    ui.set_min_height(height);
                    self.detail_ui(ui, seq, reaction, height);
                },
            );
        });
    }

    fn candidate_list_ui(&mut self, ui: &mut egui::Ui, height: f32) {
        let count = self.report.as_ref().map_or(0, |report| report.pairs.len());

        ui.horizontal(|ui| {
            ui.label(trf!(
                "Candidate pairs ({count})",
                "Parejas candidatas ({count})"
            ));

            ui.weak(tr!("Lowest score first", "Menor score primero"))
                .on_hover_text(tr!(
                    "Heuristic ranking, not a probability of success.",
                    "Orden heurístico, no probabilidad de éxito."
                ));
        });

        ui.separator();

        egui::ScrollArea::both()
            .id_salt("designer_candidate_list")
            .auto_shrink([false, false])
            .max_height((height - 40.0).max(0.0))
            .show(ui, |ui| {
                let Some(report) = &self.report else {
                    ui.weak(tr!(
                        "Click “Generate pairs” to get candidates.",
                        "Pulsa «Generar parejas» para obtener candidatos."
                    ));
                    return;
                };

                if report.pairs.is_empty() {
                    ui.label(tr!(
                        "No pairs satisfy all the limits.",
                        "No hay parejas compatibles con todos los límites."
                    ));
                    ui.weak(tr!(
                        "Check the design parameters.",
                        "Revisa los parámetros de diseño."
                    ));
                    return;
                }

                self.selected = self.selected.min(report.pairs.len() - 1);

                egui::Grid::new("designer_candidate_grid")
                    .num_columns(6)
                    .striped(true)
                    .spacing([10.0, 7.0])
                    .show(ui, |ui| {
                        for title in [
                            tr!("Pair", "Pareja"),
                            "Tm F",
                            "Tm R",
                            "ΔTm",
                            tr!("Product", "Producto"),
                            "Score",
                        ] {
                            ui.label(title);
                        }

                        ui.end_row();

                        for (index, pair) in report.pairs.iter().enumerate() {
                            ui.selectable_value(&mut self.selected, index, (index + 1).to_string())
                                .on_hover_text(trf!(
                                    "Forward: {}\nReverse: {}",
                                    "Directo: {}\nInverso: {}",
                                    coordinates(&pair.forward.range),
                                    coordinates(&pair.reverse.range),
                                ));

                            ui.label(format!("{:.1}", pair.forward.tm));
                            ui.label(format!("{:.1}", pair.reverse.tm));
                            ui.label(format!("{:.1}", pair.tm_difference));
                            ui.label(trf!("{} bp", "{} pb", pair.product_len()));
                            ui.label(format!("{:.2}", pair.score));
                            ui.end_row();
                        }
                    });
            });
    }

    fn detail_ui(&mut self, ui: &mut egui::Ui, seq: &Sequence, reaction: &TmParams, height: f32) {
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(
                &mut self.detail_tab,
                DetailTab::Product,
                tr!("Pair and product", "Pareja y producto"),
            );

            ui.selectable_value(
                &mut self.detail_tab,
                DetailTab::Forward,
                tr!("Forward sites", "Sitios del directo"),
            );

            ui.selectable_value(
                &mut self.detail_tab,
                DetailTab::Reverse,
                tr!("Reverse sites", "Sitios del inverso"),
            );
        });

        ui.separator();

        egui::ScrollArea::vertical()
            .id_salt("designer_detail_panel")
            .auto_shrink([false, false])
            .max_height((height - 40.0).max(0.0))
            .show(ui, |ui| {
                let Some(pair) = self
                    .report
                    .as_ref()
                    .and_then(|report| report.pairs.get(self.selected))
                else {
                    ui.weak(tr!("Pair details will appear here.", "El detalle de la pareja aparecerá aquí."));
                    return;
                };

                match self.detail_tab {
                    DetailTab::Product => {
                        selected_pair_info(ui, pair, self.selected);
                        ui.separator();
                        pair_preview(ui, seq, pair);
                    }

                    DetailTab::Forward | DetailTab::Reverse => {
                        let forward = self.detail_tab == DetailTab::Forward;

                        let candidate = if forward {
                            &pair.forward
                        } else {
                            &pair.reverse
                        };

                        ui.label(trf!("{} primer of pair {}", "{} de la pareja {}",
                            if forward {
                                tr!("Forward", "Directo")
                            } else {
                                tr!("Reverse", "Inverso")
                            },
                            self.selected + 1,
                        ));

                        ui.monospace(&candidate.sequence);

                        ui.weak(trf!("Designed site: {} bp", "Sitio diseñado: {} pb",
                            coordinates(&candidate.range),
                        ));

                        ui.weak(
                            tr!("Individual oligo exploration. The designed pair is shown under “Pair and product”.", "Exploración individual del oligo. La pareja diseñada se muestra en «Pareja y producto»."),
                        );

                        ui.separator();

                        ui.push_id(
                            if forward {
                                "designer_forward_sites"
                            } else {
                                "designer_reverse_sites"
                            },
                            |ui| {
                                PrimerPreview::new("", &candidate.sequence).show(ui, seq, reaction);
                            },
                        );
                    }
                }
            });
    }

    fn footer_ui(&mut self, ui: &mut egui::Ui, enter: bool, add: &mut bool, cancel: &mut bool) {
        ui.horizontal(|ui| {
            if let Some(error) = &self.error {
                ui.add(
                    egui::Label::new(
                        egui::RichText::new(error).color(crate::ui::theme::palette(ui).warning),
                    )
                    .truncate(),
                )
                .on_hover_text(error);
            } else {
                ui.weak(tr!(
                    "Select a pair to see its details.",
                    "Selecciona una pareja para ver su detalle."
                ));
            }
        });

        let can_add = self
            .report
            .as_ref()
            .is_some_and(|report| !report.pairs.is_empty());
        let reason = (!can_add).then_some(tr!("Generate pairs first.", "Genera parejas primero."));

        let (clicked, secondary) = crate::ui::layout::action_bar(
            ui,
            tr!("Add pair", "Añadir pareja"),
            reason,
            &[cancel_label()],
        );
        *add = clicked || (enter && can_add);
        *cancel = secondary.first().copied().unwrap_or(false);
    }

    fn options_ui(&mut self, ui: &mut egui::Ui) {
        let width = ui.available_width();

        if width >= 980.0 {
            ui.horizontal_top(|ui| {
                self.length_options_ui(ui);
                self.temperature_options_ui(ui);
                self.product_options_ui(ui);
            });
        } else if width >= 640.0 {
            ui.horizontal_top(|ui| {
                self.length_options_ui(ui);
                self.temperature_options_ui(ui);
            });
            ui.add_space(6.0);
            self.product_options_ui(ui);
        } else {
            self.length_options_ui(ui);
            self.temperature_options_ui(ui);
            self.product_options_ui(ui);
        }
    }

    fn length_options_ui(&mut self, ui: &mut egui::Ui) {
        ui.group(|ui| {
            ui.label(tr!("Length and search", "Longitud y búsqueda"));

            egui::Grid::new("designer_length_options")
                .num_columns(2)
                .spacing([10.0, 5.0])
                .show(ui, |ui| {
                    ui.label(tr!("Minimum", "Mínima"));
                    ui.add(egui::DragValue::new(&mut self.options.min_len).range(2..=100));
                    ui.end_row();

                    ui.label(tr!("Optimal", "Preferida"));
                    ui.add(egui::DragValue::new(&mut self.options.preferred_len).range(2..=100));
                    ui.end_row();

                    ui.label(tr!("Maximum", "Máxima"));
                    ui.add(egui::DragValue::new(&mut self.options.max_len).range(2..=100));
                    ui.end_row();

                    ui.label(tr!("Flank per side", "Flanco por lado"));
                    ui.add(
                        egui::DragValue::new(&mut self.options.flank)
                            .range(1..=500)
                            .suffix(tr!(" bp", " pb")),
                    );
                    ui.end_row();
                });
        });
    }

    fn temperature_options_ui(&mut self, ui: &mut egui::Ui) {
        ui.group(|ui| {
            ui.label(tr!("Temperature", "Temperatura"));

            egui::Grid::new("designer_temperature_options")
                .num_columns(2)
                .spacing([10.0, 5.0])
                .show(ui, |ui| {
                    ui.label(tr!("Minimum Tm", "Tm mínima"));
                    temperature(ui, &mut self.options.min_tm);
                    ui.end_row();

                    ui.label(tr!("Optimal Tm", "Tm preferida"));
                    temperature(ui, &mut self.options.preferred_tm);
                    ui.end_row();

                    ui.label(tr!("Maximum Tm", "Tm máxima"));
                    temperature(ui, &mut self.options.max_tm);
                    ui.end_row();

                    ui.label(tr!("Maximum ΔTm", "ΔTm máxima"));
                    ui.add(
                        egui::DragValue::new(&mut self.options.max_tm_difference)
                            .range(0.0..=30.0)
                            .speed(0.1)
                            .suffix(" °C"),
                    );
                    ui.end_row();
                });
        });
    }

    fn product_options_ui(&mut self, ui: &mut egui::Ui) {
        ui.group(|ui| {
            ui.label(tr!("GC and product", "GC y producto"));

            egui::Grid::new("designer_product_options")
                .num_columns(2)
                .spacing([10.0, 5.0])
                .show(ui, |ui| {
                    ui.label(tr!("Minimum GC", "GC mínimo"));
                    percentage(ui, &mut self.options.min_gc);
                    ui.end_row();

                    ui.label(tr!("Maximum GC", "GC máximo"));
                    percentage(ui, &mut self.options.max_gc);
                    ui.end_row();

                    ui.label(tr!("Minimum product", "Producto mínimo"));
                    ui.add(
                        egui::DragValue::new(&mut self.options.min_product)
                            .range(1..=1_000_000)
                            .suffix(tr!(" bp", " pb")),
                    );
                    ui.end_row();

                    ui.label(tr!("Maximum product", "Producto máximo"));
                    ui.add(
                        egui::DragValue::new(&mut self.options.max_product)
                            .range(1..=1_000_000)
                            .suffix(tr!(" bp", " pb")),
                    );
                    ui.end_row();
                });
        });
    }

    fn invalidate_if_changed(&mut self, seq: &Sequence, reaction: &TmParams) {
        let stale = self.generated_for.as_ref().is_some_and(|generated| {
            generated.residues != seq.residues
                || generated.reaction != reaction_key(reaction)
                || generated.options != self.options
                || generated.target != self.target
                || seq.kind != SeqKind::Dna
        });

        if stale {
            self.report = None;
            self.generated_for = None;
            self.error = Some(
                tr!(
                    "The data has changed. Generate again before adding a pair.",
                    "Los datos han cambiado. Genera de nuevo antes de añadir una pareja."
                )
                .to_owned(),
            );
        }
    }

    fn generate(&mut self, seq: &Sequence, reaction: &TmParams) {
        self.report = None;
        self.generated_for = None;
        self.selected = 0;
        self.error = None;

        match primer_design::design_pairs(seq, self.target.clone(), reaction, &self.options) {
            Ok(report) => {
                self.report = Some(report);

                self.generated_for = Some(GeneratedFor {
                    residues: seq.residues.clone(),
                    reaction: reaction_key(reaction),
                    options: self.options.clone(),
                    target: self.target.clone(),
                });
            }
            Err(error) => self.error = Some(error),
        }
    }

    fn build_pair(&self, items: &[Primer]) -> Result<(Primer, Primer), String> {
        let prefix = self.prefix.trim();

        if prefix.is_empty() {
            return Err(tr!(
                "Enter a prefix for the pair.",
                "Escribe un prefijo para la pareja."
            )
            .to_owned());
        }

        let forward_name = format!("{prefix}_F");
        let reverse_name = format!("{prefix}_R");

        if items
            .iter()
            .any(|primer| primer.name == forward_name || primer.name == reverse_name)
        {
            return Err(tr!(
                "One of those names already exists. Change the prefix.",
                "Ya existe uno de esos nombres. Cambia el prefijo."
            )
            .to_owned());
        }

        let pair = self
            .report
            .as_ref()
            .and_then(|report| report.pairs.get(self.selected))
            .ok_or_else(|| {
                tr!(
                    "Generate and select a pair.",
                    "Genera y selecciona una pareja."
                )
                .to_owned()
            })?;

        Ok((
            Primer {
                name: forward_name,
                sequence: pair.forward.sequence.clone(),
                tail_len: 0,
                color: None,
            },
            Primer {
                name: reverse_name,
                sequence: pair.reverse.sequence.clone(),
                tail_len: 0,
                color: None,
            },
        ))
    }
}

pub(crate) fn cancel_label() -> &'static str {
    tr!("Cancel", "Cancelar")
}

fn selected_pair_info(ui: &mut egui::Ui, pair: &PrimerPair, selected: usize) {
    ui.horizontal_wrapped(|ui| {
        ui.heading(trf!("Pair {}", "Pareja {}", selected + 1));
        ui.separator();
        ui.label(trf!("{} bp", "{} pb", pair.product_len()));
        ui.label(format!("ΔTm {:.2} °C", pair.tm_difference));
        worst_dg(ui, pair);
        ui.label(trf!("Score {:.2}", "Puntuación {:.2}", pair.score));
    });

    ui.add_space(5.0);

    for (id, label, candidate) in [
        ("forward", tr!("Forward", "Directo"), &pair.forward),
        ("reverse", tr!("Reverse", "Inverso"), &pair.reverse),
    ] {
        ui.push_id(id, |ui| {
            ui.group(|ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.label(label);

                    ui.weak(trf!(
                        "{} bp · {} nt · {:.2} °C · GC {:.1}%",
                        "{} pb · {} nt · {:.2} °C · GC {:.1}%",
                        coordinates(&candidate.range),
                        candidate.sequence.len(),
                        candidate.tm,
                        candidate.gc,
                    ));

                    if crate::ui::layout::svg_action(
                        ui,
                        crate::ui::icons::copy(),
                        tr!("Copy", "Copiar"),
                    )
                    .clicked()
                    {
                        ui.ctx().copy_text(candidate.sequence.clone());
                    }
                });

                ui.monospace(&candidate.sequence);
            });
        });
    }

    ui.weak(tr!(
        "Both oligos are shown 5′→3′. Tm is for the perfect duplex.",
        "Ambos oligos se muestran en 5′→3′. La Tm corresponde al dúplex perfecto."
    ));
}

/// Peor ΔG entre horquillas, autodímeros y dímero cruzado de la pareja.
fn worst_dg(ui: &mut egui::Ui, pair: &PrimerPair) {
    let (f, r) = (&pair.forward.sequence, &pair.reverse.sequence);

    let Some(worst) = [
        oligo::hairpin(f),
        oligo::hairpin(r),
        oligo::self_dimer(f),
        oligo::self_dimer(r),
        oligo::cross_dimer(f, r),
    ]
    .into_iter()
    .flatten()
    .min_by(|a, b| a.dg.total_cmp(&b.dg)) else {
        return;
    };

    let palette = crate::ui::theme::palette(ui);

    let text = egui::RichText::new(format!("ΔG {:.1}", worst.dg));

    let text = match oligo::severity(&worst) {
        Severity::Bad => text.color(palette.danger),
        Severity::Watch => text.color(palette.warning),
        Severity::Ok => text,
    };

    ui.label(text).on_hover_text(tr!(
        "Worst hairpin, self-dimer or cross-dimer of the pair.",
        "Peor horquilla, autodímero o dímero cruzado de la pareja."
    ));
}

fn reaction_key(reaction: &TmParams) -> [f64; 4] {
    [
        reaction.oligo_nm,
        reaction.mono_mm,
        reaction.mg_mm,
        reaction.dntp_mm,
    ]
}

fn coordinates(range: &Range<usize>) -> String {
    format!("{}–{}", range.start + 1, range.end)
}

fn temperature(ui: &mut egui::Ui, value: &mut f64) {
    ui.add(
        egui::DragValue::new(value)
            .range(-100.0..=150.0)
            .speed(0.1)
            .suffix(" °C"),
    );
}

fn percentage(ui: &mut egui::Ui, value: &mut f64) {
    ui.add(
        egui::DragValue::new(value)
            .range(0.0..=100.0)
            .speed(0.5)
            .suffix("%"),
    );
}

fn pair_preview(ui: &mut egui::Ui, seq: &Sequence, pair: &PrimerPair) {
    let font = egui::FontId::monospace(14.0);
    let small = egui::FontId::monospace(11.0);

    let probe =
        ui.painter()
            .layout_no_wrap("0000000000".to_owned(), font.clone(), egui::Color32::WHITE);

    let small_probe =
        ui.painter()
            .layout_no_wrap("Ag".to_owned(), small.clone(), egui::Color32::WHITE);

    let cw = probe.size().x / 10.0;
    let row_h = probe.size().y;
    let small_h = small_probe.size().y.ceil();
    let ruler_h = small_h + 12.0;
    let lane_h = small_h * 2.0 + row_h.ceil() + 14.0;

    let start = pair.product.start.saturating_sub(5);
    let end = pair.product.end.saturating_add(5).min(seq.len());

    let content_width = base_x(0.0, end - start, cw) + 32.0;
    let height = ruler_h + lane_h * 2.0 + row_h * 2.0 + 16.0;

    let marks = vec![
        PrimerMark {
            name: tr!("Forward", "Directo").to_owned(),
            tail: String::new(),
            binding: pair.forward.sequence.clone(),
            color: None,
            site: BindingSite {
                start: pair.forward.range.start,
                len: pair.forward.sequence.len(),
                direction: Strand::Forward,
            },
            ranges: vec![(pair.forward.range.start, pair.forward.range.end)],
            lane: 0,
        },
        PrimerMark {
            name: tr!("Reverse", "Inverso").to_owned(),
            tail: String::new(),
            binding: pair.reverse.sequence.clone(),
            color: None,
            site: BindingSite {
                start: pair.reverse.range.start,
                len: pair.reverse.sequence.len(),
                direction: Strand::Reverse,
            },
            ranges: vec![(pair.reverse.range.start, pair.reverse.range.end)],
            lane: 0,
        },
    ];

    ui.label(trf!(
        "Product: {}–{} bp",
        "Producto: {}–{} pb",
        pair.product.start + 1,
        pair.product.end,
    ));

    egui::ScrollArea::horizontal()
        .id_salt("designed_pair_preview")
        .auto_shrink([false, true])
        .show(ui, |ui| {
            let width = content_width.max(ui.available_width());

            let (rect, response) =
                ui.allocate_exact_size(egui::vec2(width, height), egui::Sense::hover());
            response.widget_info(|| {
                egui::WidgetInfo::labeled(
                    egui::Role::Canvas,
                    true,
                    trf!(
                        "Primer pair preview, product {} bp, forward {} nt Tm {:.1} °C at {}–{}, reverse {} nt Tm {:.1} °C at {}–{}",
                        "Vista del par de primers, producto {} pb, directo {} nt Tm {:.1} °C en {}–{}, inverso {} nt Tm {:.1} °C en {}–{}",
                        pair.product_len(),
                        pair.forward.sequence.len(),
                        pair.forward.tm,
                        pair.forward.range.start + 1,
                        pair.forward.range.end,
                        pair.reverse.sequence.len(),
                        pair.reverse.tm,
                        pair.reverse.range.start + 1,
                        pair.reverse.range.end
                    ),
                )
            });

            let painter = ui.painter();
            let top = rect.top() + 4.0;
            let forward_top = top + ruler_h;
            let sequence_top = forward_top + lane_h;
            let reverse_top = sequence_top + row_h * 2.0 + 4.0;

            let block = SequenceBlock {
                start,
                end,
                left: rect.left() + 12.0,
                top: sequence_top,
                cell_width: cw,
                row_height: row_h,
            };

            draw_ruler(
                painter,
                &block,
                top,
                ruler_h,
                &small,
                ui.visuals().weak_text_color(),
            );

            draw_strands(
                painter,
                seq,
                &block,
                &font,
                ui.visuals().text_color(),
                ui.visuals().weak_text_color(),
                None,
            );

            draw_primers_with_mismatches(
                painter,
                &marks,
                &[],
                PrimerLayout {
                    block: &block,
                    template_len: seq.len(),
                    forward_top,
                    reverse_top,
                    lane_height: lane_h,
                    base_font: &font,
                    label_font: &small,
                },
            );
        });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn new_designer_starts_from_the_settings() {
        let mut settings = crate::ui::settings::current();
        settings.primer_design.min_len = 20;
        settings.primer_design.max_product = 4000;
        crate::ui::settings::set_current(settings.clone());

        let designer = PrimerDesigner::new(0..10, &[]);

        assert_eq!(designer.options, settings.primer_design);
    }

    fn existing_primer() -> Primer {
        Primer {
            name: "PCR1_F".to_owned(),
            sequence: "ACGTACGTACGTACGTACGT".to_owned(),
            tail_len: 0,
            color: None,
        }
    }

    fn sample_pair() -> PrimerPair {
        use crate::analysis::primer_design::Candidate;

        PrimerPair {
            forward: Candidate {
                sequence: "AACG".to_owned(),
                range: 10..14,
                tm: 60.0,
                gc: 50.0,
                penalty: 0.0,
            },
            reverse: Candidate {
                sequence: "TCGT".to_owned(),
                range: 40..44,
                tm: 60.0,
                gc: 50.0,
                penalty: 0.0,
            },
            product: 10..44,
            tm_difference: 0.0,
            score: 0.0,
        }
    }

    fn designer_with_results() -> PrimerDesigner {
        let mut designer = PrimerDesigner::new(20..30, &[]);

        designer.report = Some(DesignReport {
            pairs: vec![sample_pair()],
            forward_candidates: 1,
            reverse_candidates: 1,
            evaluated_pairs: 1,
        });

        designer
    }

    #[test]
    fn prefix_avoids_existing_pair_names() {
        let designer = PrimerDesigner::new(20..30, &[existing_primer()]);

        assert_eq!(designer.prefix, "PCR2");
    }

    #[test]
    fn builds_both_primers_without_tails_or_custom_color() {
        let designer = designer_with_results();
        let (forward, reverse) = designer.build_pair(&[]).unwrap();

        assert_eq!(forward.name, "PCR1_F");
        assert_eq!(reverse.name, "PCR1_R");
        assert_eq!(forward.sequence, "AACG");
        assert_eq!(reverse.sequence, "TCGT");
        assert_eq!(forward.tail_len, 0);
        assert_eq!(reverse.tail_len, 0);
        assert_eq!(forward.color, None);
        assert_eq!(reverse.color, None);
    }

    #[test]
    fn duplicate_name_prevents_adding_pair() {
        let designer = designer_with_results();
        assert!(designer.build_pair(&[existing_primer()]).is_err());
    }

    #[test]
    fn empty_prefix_is_rejected() {
        let mut designer = designer_with_results();
        designer.prefix = "   ".to_owned();
        assert!(designer.build_pair(&[]).is_err());
    }

    #[test]
    fn cannot_build_without_results() {
        let designer = PrimerDesigner::new(20..30, &[]);
        assert!(designer.build_pair(&[]).is_err());
    }

    #[test]
    fn changed_options_invalidate_results() {
        let mut designer = designer_with_results();
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "ACGT".repeat(20);

        let reaction = TmParams::default();

        designer.generated_for = Some(GeneratedFor {
            residues: seq.residues.clone(),
            reaction: reaction_key(&reaction),
            options: designer.options.clone(),
            target: designer.target.clone(),
        });

        designer.options.preferred_tm += 1.0;
        designer.invalidate_if_changed(&seq, &reaction);

        assert!(designer.report.is_none());
        assert!(designer.generated_for.is_none());
    }

    #[test]
    fn product_tab_is_selected_initially() {
        let designer = PrimerDesigner::new(20..30, &[]);
        assert!(designer.detail_tab == DetailTab::Product);
    }

    #[test]
    fn the_pair_preview_announces_both_primers() {
        use egui_kittest::kittest::Queryable;
        crate::i18n::set_lang(crate::i18n::Lang::En);
        let mut seq = Sequence::new_empty(crate::model::SeqKind::Dna);
        seq.residues = "ACGT".repeat(20);
        let pair = sample_pair();
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(900.0, 400.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui(move |ui| pair_preview(ui, &seq, &pair));
        harness.run();
        harness.get_by_label_contains("Primer pair preview, product 34 bp, forward 4 nt Tm 60.0");
    }
}
