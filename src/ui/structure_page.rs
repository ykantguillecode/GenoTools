//! Pestaña de estructura secundaria: plegamiento de ssDNA y ssARN con diagrama de arcos.

use eframe::egui::{self, Align2, FontId, Pos2, Sense, Stroke, vec2};

use crate::analysis::fold::{self, Folded};
use crate::model::{SeqKind, Sequence};
use crate::ui::layout::section_header;
use crate::ui::seqview::SeqViewState;
use crate::ui::theme::{palette, spacing};

pub(crate) struct StructureResult {
    /// `History::version` del documento al plegar.
    pub revision: u64,
    /// Posición de la primera base plegada en el documento.
    pub offset: usize,
    pub len: usize,
    pub structures: Vec<Folded>,
}

pub(crate) struct StructureState {
    pub temp_c: f64,
    /// Lo consume `start_pending_fold`.
    pub request: bool,
    pub running: bool,
    pub result: Option<StructureResult>,
    pub selected: usize,
    pub message: Option<String>,
}

impl Default for StructureState {
    fn default() -> Self {
        Self {
            temp_c: 37.0,
            request: false,
            running: false,
            result: None,
            selected: 0,
            message: None,
        }
    }
}

const ARC_H: f32 = 130.0;

pub(crate) fn show(ui: &mut egui::Ui, sequence: &Sequence, view: &mut SeqViewState, revision: u64) {
    let p = palette(ui);
    let st = &mut view.structure;
    let is_rna = sequence.kind == SeqKind::Rna;
    egui::ScrollArea::vertical().show(ui, |ui| {
        section_header(ui, tr!("Secondary structure", "Estructura secundaria"));
        ui.horizontal(|ui| {
            ui.label(tr!("Temperature", "Temperatura"));
            // shortcut: ARN solo a 37 °C (sin entalpías), añadir tablas ΔH para otras temperaturas
            ui.add_enabled(
                !is_rna,
                egui::DragValue::new(&mut st.temp_c)
                    .range(10.0..=90.0)
                    .suffix(" °C"),
            );
            if ui
                .add_enabled(
                    !st.running,
                    egui::Button::new(tr!("Fold", "Plegar")),
                )
                .clicked()
            {
                st.request = true;
            }
            if st.running {
                ui.spinner();
            }
        });
        ui.label(
            egui::RichText::new(tr!(
                "Folds the selection, or the whole sequence if nothing is selected.",
                "Pliega la selección o, si no hay ninguna, toda la secuencia."
            ))
            .color(p.fg_muted),
        );
        ui.add_space(spacing::SP_XS);
        // Fija y visible: la energía es una estimación, no un resultado experimental.
        if is_rna {
            ui.label(tr!(
                "Estimate: RNA model with Turner 2004 (NNDB) tables for stacking, terminal mismatches, dangling ends, special hairpins and 1×1, 2×1, 2×2, 1×n and 2×3 internal loops, 37 °C only, no pseudoknots. Alternatives are not an exhaustive suboptimal set.",
                "Estimación: modelo de ARN con las tablas de Turner 2004 (NNDB) para apilamiento, mismatches terminales, extremos colgantes, horquillas especiales y bucles internos 1×1, 2×1, 2×2, 1×n y 2×3, solo a 37 °C, sin pseudonudos. Las alternativas no son un conjunto exhaustivo de subóptimos."
            ));
            ui.label(
                egui::RichText::new(tr!(
                    "Left out: the multiloop average-asymmetry and strain terms are only added after the fold (the search does not look for them), the special GU motif, salt and other temperatures, pseudoknots.",
                    "Fuera del modelo: la asimetría media y el strain del multibucle solo se suman después del plegado (la búsqueda no los persigue), el motivo GU especial, las sales, otras temperaturas y los pseudonudos."
                ))
                .color(p.warning),
            );
        } else {
            ui.label(tr!(
                "Estimate: nearest-neighbour model (SantaLucia 1998; SantaLucia & Hicks 2004), DNA only, 1 M Na⁺, no pseudoknots. Alternatives are not an exhaustive suboptimal set.",
                "Estimación: modelo de vecino más próximo (SantaLucia 1998; SantaLucia y Hicks 2004), solo ADN, Na⁺ 1 M, sin pseudonudos. Las alternativas no son un conjunto exhaustivo de subóptimos."
            ));
            ui.label(
                egui::RichText::new(tr!(
                    "Bulge and internal-loop tables are verified against SantaLucia & Hicks 2004. The DNA multiloop uses the paper's preliminary supplementary Table S2 as published for 0 to 6 unpaired bases and 3 to 7 helices (its 4-helix row is the most favorable); outside that range it is extrapolated linearly.",
                    "Las tablas de bulge y bucle interno están verificadas con SantaLucia y Hicks 2004. El multibucle de ADN usa la Tabla S2 preliminar del suplemento tal como se publicó, de 0 a 6 bases libres y de 3 a 7 hélices (su fila de 4 hélices es la más favorable); fuera de ese rango se extrapola linealmente."
                ))
                .color(p.warning),
            );
        }
        if let Some(message) = &st.message {
            ui.colored_label(p.danger, message);
        }
        ui.separator();

        let Some(result) = &st.result else {
            return;
        };
        if result.revision != revision {
            ui.horizontal_wrapped(|ui| {
                ui.colored_label(
                    p.warning,
                    tr!(
                        "The document changed after this fold.",
                        "El documento cambió después de este plegamiento."
                    ),
                );
                if ui
                    .add_enabled(!st.running, egui::Button::new(tr!("Fold again", "Replegar")))
                    .clicked()
                {
                    st.request = true;
                }
            });
        }

        for (i, f) in result.structures.iter().enumerate() {
            let text = trn!(
                f.pairs.len(),
                "{:.2} kcal/mol, {} base pair",
                "{:.2} kcal/mol, {} base pairs",
                "{:.2} kcal/mol, {} par de bases",
                "{:.2} kcal/mol, {} pares de bases",
                f.dg,
                f.pairs.len()
            );
            let text = if i == 0 {
                format!("{text} ({})", tr!("lowest energy", "mínima energía"))
            } else {
                text
            };
            ui.radio_value(&mut st.selected, i, text);
        }
        let Some(folded) = result.structures.get(st.selected) else {
            return;
        };
        ui.add_space(spacing::SP_SM);
        arc_diagram(ui, result.len, result.offset, &folded.pairs, folded.dg);
        let bracket = fold::dot_bracket(result.len, &folded.pairs);
        ui.horizontal(|ui| {
            section_header(ui, "Dot-bracket");
            if ui.button(tr!("Copy", "Copiar")).clicked() {
                ui.ctx().copy_text(bracket.clone());
            }
        });
        ui.add(egui::Label::new(egui::RichText::new(bracket).monospace()).wrap());
    });
}

/// Un semicírculo por par; la altura crece con la distancia entre las bases.
fn arc_diagram(ui: &mut egui::Ui, len: usize, offset: usize, pairs: &[(usize, usize)], dg: f64) {
    let p = palette(ui);
    let (rect, response) =
        ui.allocate_exact_size(vec2(ui.available_width(), ARC_H), Sense::click());
    // Un lector de pantalla no ve el dibujo: lo describe con el número de pares.
    response.widget_info(|| {
        egui::WidgetInfo::labeled(
            egui::Role::Canvas,
            true,
            trn!(
                pairs.len(),
                "Arc diagram, {} base pair, {:.2} kcal/mol, bases {}–{}",
                "Arc diagram, {} base pairs, {:.2} kcal/mol, bases {}–{}",
                "Diagrama de arcos, {} par de bases, {:.2} kcal/mol, bases {}–{}",
                "Diagrama de arcos, {} pares de bases, {:.2} kcal/mol, bases {}–{}",
                pairs.len(),
                dg,
                offset + 1,
                offset + len
            ),
        )
    });
    if len == 0 {
        return;
    }
    let painter = ui.painter_at(rect);
    let base = rect.bottom() - 16.0;
    let x_of = |i: usize| rect.left() + (i as f32 + 0.5) / len as f32 * rect.width();
    painter.hline(rect.x_range(), base, Stroke::new(1.0, p.border));
    let font = FontId::proportional(11.0);
    painter.text(
        Pos2::new(rect.left(), base + 3.0),
        Align2::LEFT_TOP,
        (offset + 1).to_string(),
        font.clone(),
        p.fg_muted,
    );
    painter.text(
        Pos2::new(rect.right(), base + 3.0),
        Align2::RIGHT_TOP,
        (offset + len).to_string(),
        font,
        p.fg_muted,
    );
    for &(i, j) in pairs {
        let (xi, xj) = (x_of(i), x_of(j));
        let (cx, rx) = ((xi + xj) / 2.0, (xj - xi) / 2.0);
        let ry = ((xj - xi) / rect.width()).min(1.0) * (base - rect.top() - 2.0);
        let points = (0..=24)
            .map(|t| {
                let a = std::f32::consts::PI * t as f32 / 24.0;
                Pos2::new(cx - rx * a.cos(), base - ry * a.sin())
            })
            .collect();
        painter.add(egui::Shape::line(points, Stroke::new(1.2, p.accent)));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::i18n::Lang::{En, Es};
    use egui_kittest::kittest::{NodeT, Queryable};

    fn fold_of(seq: &str) -> Vec<Folded> {
        let cancel = std::sync::atomic::AtomicBool::new(false);
        let progress = std::sync::atomic::AtomicU32::new(0);
        fold::fold(seq, SeqKind::Dna, 37.0, &cancel, &progress).unwrap()
    }

    fn harness(
        sequence: Sequence,
        view: SeqViewState,
    ) -> egui_kittest::Harness<'static, (Sequence, SeqViewState)> {
        let mut harness = egui_kittest::Harness::builder()
            .with_size(vec2(900.0, 700.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, (sequence, view): &mut (Sequence, SeqViewState)| {
                    show(ui, sequence, view, 0);
                },
                (sequence, view),
            );
        harness.run();
        harness
    }

    #[test]
    fn structure_page_labels_the_estimate() {
        for (lang, estimate, working) in [
            (
                En,
                "Estimate: nearest-neighbour model",
                "preliminary supplementary Table S2",
            ),
            (
                Es,
                "Estimación: modelo de vecino más próximo",
                "Tabla S2 preliminar del suplemento",
            ),
        ] {
            crate::i18n::set_lang(lang);
            let mut sequence = Sequence::new_empty(SeqKind::Dna);
            sequence.residues = "GGGGAAAACCCC".to_owned();
            let mut view = SeqViewState::new(&sequence);
            view.structure.result = Some(StructureResult {
                revision: 0,
                offset: 0,
                len: 12,
                structures: fold_of("GGGGAAAACCCC"),
            });
            let h = harness(sequence, view);
            assert!(
                h.get_all_by_label_contains(estimate).count() >= 1,
                "{lang:?}"
            );
            assert!(
                h.get_all_by_label_contains(working).count() >= 1,
                "{lang:?}"
            );
            assert!(
                h.get_all_by_label_contains("kcal/mol").count() >= 1,
                "{lang:?}"
            );
            assert!(h.query_by_label_contains("((((....))))").is_some());
        }
        crate::i18n::set_lang(En);
    }

    fn rna_fold_of(seq: &str) -> Vec<Folded> {
        let cancel = std::sync::atomic::AtomicBool::new(false);
        let progress = std::sync::atomic::AtomicU32::new(0);
        fold::fold(seq, SeqKind::Rna, 37.0, &cancel, &progress).unwrap()
    }

    #[test]
    fn structure_page_warns_when_the_document_changed() {
        crate::i18n::set_lang(En);
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "GGGGAAAACCCC".to_owned();
        let mut view = SeqViewState::new(&sequence);
        view.structure.result = Some(StructureResult {
            revision: 5,
            offset: 0,
            len: 12,
            structures: fold_of("GGGGAAAACCCC"),
        });
        let h = harness(sequence, view);
        assert!(h.query_by_label_contains("document changed").is_some());
    }

    #[test]
    fn structure_page_labels_the_rna_model() {
        for (lang, rna_labels, dna_only, dna_model) in [
            (En, ["Turner 2004", "GU motif"], "DNA only", "Turner 2004"),
            (Es, ["Turner 2004", "motivo GU"], "solo ADN", "Turner 2004"),
        ] {
            crate::i18n::set_lang(lang);
            let mut rna = Sequence::new_empty(SeqKind::Rna);
            rna.residues = "GGGGAAAACCCC".to_owned();
            let mut view = SeqViewState::new(&rna);
            view.structure.result = Some(StructureResult {
                revision: 0,
                offset: 0,
                len: 12,
                structures: rna_fold_of("GGGGAAAACCCC"),
            });
            let h = harness(rna, view);
            for label in rna_labels {
                assert!(
                    h.query_by_label_contains(label).is_some(),
                    "{lang:?} {label}"
                );
            }
            assert!(
                h.query_by_label_contains("RNA folding is not available")
                    .is_none()
            );
            assert!(h.query_by_label_contains(dna_only).is_none(), "{lang:?}");

            let mut dna = Sequence::new_empty(SeqKind::Dna);
            dna.residues = "GGGGAAAACCCC".to_owned();
            let h = harness(dna.clone(), SeqViewState::new(&dna));
            assert!(h.query_by_label_contains(dna_only).is_some(), "{lang:?}");
            assert!(h.query_by_label_contains(dna_model).is_none(), "{lang:?}");
        }
        crate::i18n::set_lang(En);
    }

    #[test]
    fn the_model_note_lists_what_is_left_out() {
        for (lang, old) in [
            (En, "no terminal mismatches"),
            (Es, "sin mismatches terminales"),
        ] {
            crate::i18n::set_lang(lang);
            let mut rna = Sequence::new_empty(SeqKind::Rna);
            rna.residues = "GGGGAAAACCCC".to_owned();
            let h = harness(rna.clone(), SeqViewState::new(&rna));
            assert!(
                h.query_by_label_contains(if lang == Es { "motivo GU" } else { "GU motif" })
                    .is_some(),
                "{lang:?}"
            );
            assert!(h.query_by_label_contains(old).is_none(), "{lang:?}");
        }
        crate::i18n::set_lang(En);
    }

    #[test]
    fn the_arc_diagram_is_focusable() {
        crate::i18n::set_lang(En);
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "GGGGAAAACCCC".to_owned();
        let mut view = SeqViewState::new(&sequence);
        view.structure.result = Some(StructureResult {
            revision: 0,
            offset: 0,
            len: 12,
            structures: fold_of("GGGGAAAACCCC"),
        });
        let mut h = harness(sequence, view);
        let arc = h.get_by_label_contains("Arc diagram");
        let label = arc.accesskit_node().label().unwrap();
        assert!(
            label.contains("kcal/mol") && label.contains("bases 1\u{2013}12"),
            "{label}"
        );
        // Los botones y radios anteriores también toman el foco: se tabula hasta el lienzo.
        for _ in 0..12 {
            h.key_press(egui::Key::Tab);
            h.run();
            if h.get_by_label_contains("Arc diagram").is_focused() {
                return;
            }
        }
        panic!("the arc diagram never took focus");
    }
}
