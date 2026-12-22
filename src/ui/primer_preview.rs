//! Preview compacto de un primer con búsqueda aproximada.
//!
//! Información a la izquierda y contexto a la derecha.

use std::ops::Range;
use std::sync::Arc;

use eframe::egui;

use crate::analysis::anneal::{self, AnnealMatch, BindingSite, MatchOptions};
use crate::analysis::iupac::is_acgt;
use crate::analysis::layout::{HIDDEN, LaneFilter, compute_lanes};
use crate::analysis::oligo::{self, Severity, Structure};
use crate::analysis::tm::{self, TmParams};
use crate::model::{SeqKind, Sequence, Strand, Topology};
use crate::ui::primers_page::THREE_PRIME_WINDOW;
use crate::ui::sequence_viewer::{
    PrimerLayout, PrimerMark, SequenceBlock, base_x, draw_features, draw_primers_with_mismatches,
    draw_ruler, draw_strands, primer_lane_counts, primer_tooltip,
};

const INFO_WIDTH: f32 = 220.0;
const CONTEXT_FLANK: usize = 12;
const MAX_PREVIEW_LANES: usize = 3;

#[derive(Clone)]
struct SearchCache {
    template: Arc<str>,
    topology: Topology,
    binding: Arc<str>,
    max_mismatches: usize,
    hits: Arc<Vec<AnnealMatch>>,
}

pub struct PrimerPreview<'a> {
    tail: &'a str,
    binding: &'a str,
    color: Option<[u8; 3]>,
}

impl<'a> PrimerPreview<'a> {
    pub fn new(tail: &'a str, binding: &'a str) -> Self {
        Self {
            tail,
            binding,
            color: None,
        }
    }

    pub fn with_color(mut self, color: Option<[u8; 3]>) -> Self {
        self.color = color;
        self
    }

    pub fn show(&self, ui: &mut egui::Ui, seq: &Sequence, reaction: &TmParams) {
        ui.horizontal_top(|ui| {
            let mut selected_hit = None;

            ui.allocate_ui_with_layout(
                egui::vec2(INFO_WIDTH, 0.0),
                egui::Layout::top_down(egui::Align::Min),
                |ui| {
                    ui.set_width(INFO_WIDTH);
                    self.metrics(ui, reaction);
                    ui.add_space(5.0);
                    ui.separator();
                    selected_hit = self.site_picker(ui, seq);
                },
            );

            ui.add_space(12.0);

            let viewer_width = ui.available_width().max(1.0);

            ui.allocate_ui_with_layout(
                egui::vec2(viewer_width, 0.0),
                egui::Layout::top_down(egui::Align::Min),
                |ui| {
                    ui.set_width(viewer_width);

                    if let Some(hit) = selected_hit {
                        self.sequence_context(ui, seq, &hit);
                    } else {
                        ui.weak(tr!("Preview", "Vista previa"));
                        ui.add_space(8.0);
                        ui.weak(tr!(
                            "Context appears once a binding site is found.",
                            "El contexto aparecerá al encontrar \
                             un sitio de unión."
                        ));
                    }
                },
            );
        });
    }

    fn metrics(&self, ui: &mut egui::Ui, reaction: &TmParams) {
        let tail_len = self.tail.chars().count();
        let binding_len = self.binding.chars().count();

        let gc = if binding_len > 0 && is_acgt(self.binding) {
            let count = self
                .binding
                .bytes()
                .filter(|base| matches!(base, b'G' | b'C'))
                .count();

            Some(count as f64 * 100.0 / binding_len as f64)
        } else {
            None
        };

        let temperature = if is_acgt(self.binding) {
            tm::tm(self.binding, reaction).filter(|value| value.is_finite())
        } else {
            None
        };

        ui.label(tr!("Primer information", "Información del primer"));

        egui::Grid::new("primer_preview_metrics")
            .num_columns(2)
            .spacing([10.0, 4.0])
            .show(ui, |ui| {
                ui.weak(tr!("Binding", "Unión"));
                ui.label(format!("{binding_len} nt"));
                ui.end_row();

                if tail_len > 0 {
                    ui.weak(tr!("5′ tail", "Cola 5′"));
                    ui.label(format!("{tail_len} nt"));
                    ui.end_row();
                }

                ui.weak("GC");
                ui.label(gc.map_or_else(|| "—".to_owned(), |value| format!("{value:.1}%")));
                ui.end_row();

                ui.weak(tr!("Ideal Tm", "Tm ideal"));
                ui.label(
                    temperature.map_or_else(|| "—".to_owned(), |value| format!("{value:.1} °C")),
                )
                .on_hover_text(tr!(
                    "Tm of the perfect duplex, not corrected for mismatches at the site.",
                    "Tm del dúplex perfecto, sin corrección \
                     por los desapareamientos del sitio."
                ));
                ui.end_row();

                let full = format!("{}{}", self.tail, self.binding);
                let palette = crate::ui::theme::palette(ui);

                for (label, structure) in [
                    (tr!("Hairpin ΔG", "ΔG horquilla"), oligo::hairpin(&full)),
                    (
                        tr!("Self-dimer ΔG", "ΔG autodímero"),
                        oligo::self_dimer(&full),
                    ),
                ] {
                    ui.weak(label);
                    structure_label(ui, structure, &palette);
                    ui.end_row();
                }
            });
    }

    fn site_picker(&self, ui: &mut egui::Ui, seq: &Sequence) -> Option<AnnealMatch> {
        let options_id = ui.make_persistent_id("primer_preview_max_mismatches");

        let mut max_mismatches = ui
            .ctx()
            .data_mut(|data| data.get_temp::<usize>(options_id).unwrap_or(1));

        ui.horizontal(|ui| {
            ui.weak(tr!("Mismatches", "Desapareamientos"));
            ui.add(
                egui::DragValue::new(&mut max_mismatches)
                    .range(0..=3)
                    .speed(0.1),
            )
            .on_hover_text(tr!(
                "Maximum substitutions. Zero searches exact only. Gaps are not allowed.",
                "Máximo de sustituciones. Cero busca solo exactos. \
                 No se permiten huecos."
            ));
        });

        ui.ctx().data_mut(|data| {
            data.insert_temp(options_id, max_mismatches);
        });

        if seq.kind != SeqKind::Dna {
            ui.weak(tr!(
                "Annealing is available for DNA.",
                "El apareamiento está disponible para ADN."
            ));
            return None;
        }

        if seq.is_empty() {
            ui.weak(tr!("The reference is empty.", "La referencia está vacía."));
            return None;
        }

        if self.binding.len() < 2 || !is_acgt(self.binding) {
            ui.weak(tr!(
                "Enter at least 2 bases: A, C, G or T.",
                "Introduce al menos 2 bases A, C, G o T."
            ));
            return None;
        }

        if self.binding.len() > seq.len() {
            ui.weak(tr!(
                "The binding region is longer than the template.",
                "La región de unión es más larga que la plantilla."
            ));
            return None;
        }

        let hits = self.cached_matches(ui, seq, max_mismatches);

        if hits.is_empty() {
            ui.weak(tr!(
                "No sites within the limit.",
                "Sin sitios dentro del límite."
            ));
            return None;
        }

        let selection_id =
            ui.make_persistent_id(("primer_preview_selected_hit", self.binding, max_mismatches));

        let mut selected = ui
            .ctx()
            .data_mut(|data| data.get_temp::<usize>(selection_id).unwrap_or(0));

        selected = selected.min(hits.len() - 1);

        ui.horizontal(|ui| {
            ui.weak(tr!("Site", "Sitio"));

            if hits.len() > 1 {
                egui::ComboBox::from_id_salt("primer_preview_site_selector")
                    .width(95.0)
                    .selected_text(trf!("{} of {}", "{} de {}", selected + 1, hits.len(),))
                    .show_ui(ui, |ui| {
                        for (index, hit) in hits.iter().enumerate() {
                            ui.selectable_value(
                                &mut selected,
                                index,
                                trn!(
                                    hit.mismatch_count(),
                                    "{} · {} · {} mismatch",
                                    "{} · {} · {} mismatches",
                                    "{} · {} · {} desapareamiento",
                                    "{} · {} · {} desapareamientos",
                                    index + 1,
                                    site_label(&hit.site, seq.len()),
                                    hit.mismatch_count(),
                                ),
                            );
                        }
                    });
            } else {
                ui.label(tr!("1 of 1", "1 de 1"));
            }
        });

        ui.ctx().data_mut(|data| {
            data.insert_temp(selection_id, selected);
        });

        let hit = &hits[selected];

        ui.label(site_label(&hit.site, seq.len()));

        if hit.is_exact() {
            ui.weak(tr!("Exact match", "Coincidencia exacta"));
        } else {
            ui.label(trf!(
                "Mismatches: {}",
                "Desapareamientos: {}",
                hit.mismatch_count(),
            ));

            if hit.three_prime_mismatches > 0 {
                ui.weak(trf!(
                    "In 3′ end: {}",
                    "En zona 3′: {}",
                    hit.three_prime_mismatches,
                ))
                .on_hover_text(tr!(
                    "Last five binding bases, or the whole region if shorter.",
                    "Últimas cinco bases de unión, \
                     o toda la región si es más corta."
                ));
            }
        }

        if hit.site.wraps_origin(seq.len()) {
            ui.weak(tr!(
                "Crosses the circular origin",
                "Cruza el origen circular"
            ));
        }

        Some(hit.clone())
    }

    fn cached_matches(
        &self,
        ui: &egui::Ui,
        seq: &Sequence,
        max_mismatches: usize,
    ) -> Arc<Vec<AnnealMatch>> {
        let cache_id = ui.make_persistent_id("primer_preview_search_cache");

        let cached = ui
            .ctx()
            .data_mut(|data| data.get_temp::<SearchCache>(cache_id));

        if let Some(cache) = cached
            && cache.template.as_ref() == seq.residues.as_str()
            && cache.topology == seq.topology
            && cache.binding.as_ref() == self.binding
            && cache.max_mismatches == max_mismatches
        {
            return cache.hits;
        }

        let options = MatchOptions {
            max_mismatches,
            three_prime_window: THREE_PRIME_WINDOW,
            max_three_prime_mismatches: None,
        };

        let mut hits = anneal::find_matches(seq, self.binding, &options);

        hits.sort_by_key(|hit| {
            (
                hit.mismatch_count(),
                hit.site.start,
                hit.site.direction == Strand::Reverse,
            )
        });

        let hits = Arc::new(hits);

        ui.ctx().data_mut(|data| {
            data.insert_temp(
                cache_id,
                SearchCache {
                    template: Arc::<str>::from(seq.residues.as_str()),
                    topology: seq.topology,
                    binding: Arc::<str>::from(self.binding),
                    max_mismatches,
                    hits: Arc::clone(&hits),
                },
            );
        });

        hits
    }

    fn sequence_context(&self, ui: &mut egui::Ui, seq: &Sequence, hit: &AnnealMatch) {
        let site = &hit.site;
        let ranges = preview_ranges(seq, site, CONTEXT_FLANK);

        if ranges.is_empty() {
            return;
        }

        let segment_id = ui.make_persistent_id((
            "primer_preview_context_segment",
            self.binding,
            site.start,
            site.direction == Strand::Forward,
        ));

        let mut segment = ui
            .ctx()
            .data_mut(|data| data.get_temp::<usize>(segment_id).unwrap_or(0));

        segment = segment.min(ranges.len() - 1);

        if ranges.len() > 1 {
            ui.horizontal(|ui| {
                ui.weak(tr!("Circular context", "Contexto circular"));
                ui.selectable_value(&mut segment, 0, tr!("Before origin", "Antes del origen"));
                ui.selectable_value(&mut segment, 1, tr!("After origin", "Después del origen"));
            });
        }

        ui.ctx().data_mut(|data| {
            data.insert_temp(segment_id, segment);
        });

        let range = ranges[segment].clone();

        let (lanes, feature_lane_count, omitted_lanes) = preview_feature_lanes(seq, &range);

        ui.horizontal_wrapped(|ui| {
            ui.weak(trf!(
                "View: {}–{} / {} bp",
                "Vista: {}–{} / {} pb",
                range.start + 1,
                range.end,
                seq.len(),
            ));

            if omitted_lanes > 0 {
                ui.weak(trn!(
                    omitted_lanes,
                    "· +{omitted_lanes} lane in Sequence",
                    "· +{omitted_lanes} lanes in Sequence",
                    "· +{omitted_lanes} carril en Secuencia",
                    "· +{omitted_lanes} carriles en Secuencia"
                ));
            }
        });

        let font = egui::FontId::monospace(14.0);
        let small = egui::FontId::monospace(11.0);

        let probe = ui.painter().layout_no_wrap(
            "0000000000".to_owned(),
            font.clone(),
            egui::Color32::WHITE,
        );

        let small_probe =
            ui.painter()
                .layout_no_wrap("Ag".to_owned(), small.clone(), egui::Color32::WHITE);

        let cw = probe.size().x / 10.0;
        let row_h = probe.size().y;
        let small_h = small_probe.size().y.ceil();
        let ruler_h = small_h + 12.0;
        let feature_lane_h = (row_h * 0.95).ceil();
        let primer_lane_h = small_h * 2.0 + row_h.ceil() + 14.0;

        let site_end = site.start + site.len;

        let site_ranges = if site_end > seq.len() {
            vec![(site.start, seq.len()), (0, site_end - seq.len())]
        } else {
            vec![(site.start, site_end)]
        };

        let marks = vec![PrimerMark {
            name: "Primer".to_owned(),
            tail: self.tail.to_owned(),
            binding: self.binding.to_owned(),
            color: self.color,
            site: site.clone(),
            ranges: site_ranges,
            lane: 0,
        }];

        let mismatch_sets = vec![hit.mismatches.clone()];

        let (forward_lanes, reverse_lanes) = primer_lane_counts(&marks);

        let forward_offset = ruler_h;
        let sequence_offset = forward_offset + forward_lanes as f32 * primer_lane_h;

        let reverse_offset = sequence_offset + row_h * 2.0 + 4.0;

        let features_offset = reverse_offset + reverse_lanes as f32 * primer_lane_h + 6.0;

        let content_height = features_offset + feature_lane_count as f32 * feature_lane_h + 16.0;

        let tail_margin =
            self.tail.chars().count() as f32 * cw + if self.tail.is_empty() { 0.0 } else { 10.0 };

        let gutter = 32.0 + tail_margin;

        let content_width = gutter + base_x(0.0, range.end - range.start, cw) + tail_margin + 24.0;

        let text_color = ui.visuals().text_color();
        let weak = ui.visuals().weak_text_color();

        egui::ScrollArea::horizontal()
            .id_salt("primer_preview_shared_sequence")
            .auto_shrink([false, true])
            .show(ui, |ui| {
                let width = content_width.max(ui.available_width());

                let (rect, response) =
                    ui.allocate_exact_size(egui::vec2(width, content_height), egui::Sense::hover());
                response.widget_info(|| {
                    let strand = if matches!(site.direction, Strand::Forward) {
                        tr!("forward", "directa")
                    } else {
                        tr!("reverse", "inversa")
                    };
                    egui::WidgetInfo::labeled(
                        egui::Role::Canvas,
                        true,
                        trf!(
                            "Primer binding preview, {} nt, {} strand, positions {}–{}, {} mismatches",
                            "Vista de unión del primer, {} nt, hebra {}, posiciones {}–{}, {} desajustes",
                            self.binding.chars().count(),
                            strand,
                            site.start + 1,
                            site_end,
                            hit.mismatches.len()
                        ),
                    )
                });

                let painter = ui.painter();
                let top = rect.top() + 4.0;

                let block = SequenceBlock {
                    start: range.start,
                    end: range.end,
                    left: rect.left() + gutter,
                    top: top + sequence_offset,
                    cell_width: cw,
                    row_height: row_h,
                };

                draw_ruler(painter, &block, top, ruler_h, &small, weak);

                draw_strands(painter, seq, &block, &font, text_color, weak, None);

                let right = block.x_end(block.end) + 8.0;

                for (x, align, reference, complementary) in [
                    (block.left - 8.0, egui::Align2::RIGHT_TOP, "5′", "3′"),
                    (right, egui::Align2::LEFT_TOP, "3′", "5′"),
                ] {
                    painter.text(
                        egui::pos2(x, block.top),
                        align,
                        reference,
                        small.clone(),
                        text_color,
                    );

                    painter.text(
                        egui::pos2(x, block.top + row_h),
                        align,
                        complementary,
                        small.clone(),
                        weak,
                    );
                }

                draw_features(
                    painter,
                    seq,
                    &block,
                    &lanes,
                    top + features_offset,
                    feature_lane_h,
                    &small,
                );

                let fragments = draw_primers_with_mismatches(
                    painter,
                    &marks,
                    &mismatch_sets,
                    PrimerLayout {
                        block: &block,
                        template_len: seq.len(),
                        forward_top: top + forward_offset,
                        reverse_top: top + reverse_offset,
                        lane_height: primer_lane_h,
                        base_font: &font,
                        label_font: &small,
                    },
                );

                for fragment in fragments {
                    let response = ui.interact(
                        fragment.rect,
                        ui.make_persistent_id((
                            "preview_primer_fragment",
                            segment,
                            fragment.mark_index,
                            fragment.part_index,
                        )),
                        egui::Sense::hover(),
                    );

                    let mut tooltip = primer_tooltip(&marks[fragment.mark_index], seq.len());

                    if !hit.is_exact() {
                        tooltip.push_str(tr!("\n\nMismatches:", "\n\nDesapareamientos:"));

                        for mismatch in &hit.mismatches {
                            tooltip.push_str(&trf!(
                                "\nPrimer {}: {} vs. {} in template · reference {} bp",
                                "\nPrimer {}: {} frente a {} del molde \
                                 · referencia {} pb",
                                mismatch.primer_index + 1,
                                mismatch.primer_base,
                                mismatch.template_base,
                                mismatch.reference_pos + 1,
                            ));
                        }
                    }

                    let _ = response.on_hover_text(tooltip);
                }
            });
    }
}

fn preview_feature_lanes(seq: &Sequence, visible: &Range<usize>) -> (Vec<usize>, usize, usize) {
    let indices: Vec<usize> = seq
        .features
        .iter()
        .enumerate()
        .filter(|(_, feature)| {
            feature
                .ranges
                .iter()
                .any(|range| range.start < visible.end && range.end > visible.start)
        })
        .map(|(index, _)| index)
        .collect();

    let mut local = Sequence::new_empty(seq.kind);

    local.features = indices
        .iter()
        .map(|&index| seq.features[index].clone())
        .collect();

    let (local_lanes, _) = compute_lanes(
        &local,
        LaneFilter {
            annotations: true,
            orfs: false,
            hide_unlikely: true,
        },
    );

    let mut used: Vec<usize> = local_lanes
        .iter()
        .copied()
        .filter(|&lane| lane != HIDDEN)
        .collect();

    used.sort_unstable();
    used.dedup();

    let omitted = used.len().saturating_sub(MAX_PREVIEW_LANES);
    used.truncate(MAX_PREVIEW_LANES);

    let mut lanes = vec![HIDDEN; seq.features.len()];

    for (&index, &local_lane) in indices.iter().zip(&local_lanes) {
        lanes[index] = used
            .iter()
            .position(|&lane| lane == local_lane)
            .unwrap_or(HIDDEN);
    }

    (lanes, used.len(), omitted)
}

fn preview_ranges(seq: &Sequence, site: &BindingSite, flank: usize) -> Vec<Range<usize>> {
    let n = seq.len();

    if n == 0 {
        return Vec::new();
    }

    if seq.topology == Topology::Linear {
        return crate::model::single_range(
            site.start.saturating_sub(flank)
                ..site
                    .start
                    .saturating_add(site.len)
                    .saturating_add(flank)
                    .min(n),
        );
    }

    let site_len = site.len.min(n);
    let remaining = n - site_len;
    let before = flank.min(remaining / 2);
    let after = flank.min(remaining - before);

    let start = if site.start >= before {
        site.start - before
    } else {
        n - (before - site.start)
    };

    let width = before + site_len + after;
    let until_end = n - start;

    if width <= until_end {
        crate::model::single_range(start..start + width)
    } else {
        vec![start..n, 0..width - until_end]
    }
}

fn site_label(site: &BindingSite, template_len: usize) -> String {
    let direction = match site.direction {
        Strand::Forward => "→",
        Strand::Reverse => "←",
    };

    trf!(
        "{}–{} bp {}",
        "{}–{} pb {}",
        site.start + 1,
        site.last_base(template_len) + 1,
        direction,
    )
}

/// ΔG de una estructura coloreado por gravedad; «—» si no hay estructura.
fn structure_label(
    ui: &mut egui::Ui,
    structure: Option<Structure>,
    palette: &crate::ui::theme::Palette,
) {
    let Some(s) = structure else {
        ui.label("—");
        return;
    };

    let mut text = format!("{:.1} kcal/mol", s.dg);

    if s.three_prime {
        text.push_str(tr!(" · 3′ end", " · zona 3′"));
    }

    let mut rich = egui::RichText::new(text);

    match oligo::severity(&s) {
        Severity::Bad => rich = rich.color(palette.danger),
        Severity::Watch => rich = rich.color(palette.warning),
        Severity::Ok => {}
    }

    ui.label(rich).on_hover_text(tr!(
        "Estimate at 1 M salt, 37 °C. Nearest-neighbour stacks only; no salt or loop-geometry correction.",
        "Estimación a 1 M de sal y 37 °C. Solo apilamientos de vecino más próximo; sin corrección de sal ni de geometría del bucle."
    ));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn template(residues: &str, circular: bool) -> Sequence {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = residues.to_owned();
        seq.topology = if circular {
            Topology::Circular
        } else {
            Topology::Linear
        };
        seq
    }

    #[test]
    fn linear_context_is_clamped() {
        let seq = template("AAAACGAATTCGTT", false);

        let site = BindingSite {
            start: 2,
            len: 4,
            direction: Strand::Forward,
        };

        assert_eq!(
            preview_ranges(&seq, &site, 20),
            crate::model::single_range(0..14)
        );
    }

    #[test]
    fn circular_context_crosses_origin() {
        let seq = template("GAAAC", true);

        let site = BindingSite {
            start: 3,
            len: 4,
            direction: Strand::Forward,
        };

        assert_eq!(preview_ranges(&seq, &site, 0), vec![3..5, 0..2],);
    }

    #[test]
    fn circular_context_does_not_repeat_bases() {
        let seq = template("GAAAC", true);

        let site = BindingSite {
            start: 3,
            len: 4,
            direction: Strand::Reverse,
        };

        let positions: Vec<_> = preview_ranges(&seq, &site, 20)
            .into_iter()
            .flatten()
            .collect();

        let mut unique = positions.clone();
        unique.sort_unstable();
        unique.dedup();

        assert_eq!(positions.len(), seq.len());
        assert_eq!(unique.len(), positions.len());
    }

    #[test]
    fn custom_color_is_optional() {
        let automatic = PrimerPreview::new("", "AACG");
        assert_eq!(automatic.color, None);

        let custom = automatic.with_color(Some([90, 180, 120]));
        assert_eq!(custom.color, Some([90, 180, 120]));
    }

    #[test]
    fn preview_limits_annotation_lanes() {
        use crate::model::Feature;

        let mut seq = template(&"A".repeat(100), false);

        seq.features = (0..4)
            .map(|index| Feature {
                name: format!("gene{index}"),
                kind: "gene".into(),
                strand: Strand::Forward,
                ranges: crate::model::single_range(40..60),
                qualifiers: vec![],
            })
            .collect();

        let (lanes, count, omitted) = preview_feature_lanes(&seq, &(35..65));

        assert_eq!(count, 3);
        assert_eq!(omitted, 1);

        assert_eq!(lanes.iter().filter(|&&lane| lane != HIDDEN).count(), 3,);
    }

    #[test]
    fn primer_preview_switches_to_spanish() {
        let site = BindingSite {
            start: 0,
            len: 4,
            direction: Strand::Forward,
        };
        assert_eq!(site_label(&site, 10), "1–4 bp →");
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        assert_eq!(site_label(&site, 10), "1–4 pb →");
    }

    #[test]
    fn the_binding_preview_announces_the_site() {
        use egui_kittest::kittest::Queryable;
        crate::i18n::set_lang(crate::i18n::Lang::En);
        let seq = template("TTTTAACGTCAGGATCCTTTT", false);
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(900.0, 500.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui(move |ui| {
                PrimerPreview::new("", "AACGTCAGG").show(ui, &seq, &TmParams::default());
            });
        harness.run();
        harness.get_by_label_contains("Primer binding preview, 9 nt, forward strand, positions 5");
    }
}
