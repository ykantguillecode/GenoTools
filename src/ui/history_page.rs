//! Árbol de linaje del documento: de qué operación y de qué padres procede.

use std::collections::{HashMap, HashSet};

use eframe::egui::{self, Align2, FontId, Pos2, Rect, Sense, Stroke, vec2};

use crate::model::DocumentData;
use crate::model::provenance::{created_at, operation_label};
use crate::ui::layout::section_header;
use crate::ui::theme::{palette, spacing};

const ROW_H: f32 = 26.0;
const INDENT: f32 = 22.0;

#[derive(Clone, Debug, PartialEq)]
pub struct HistoryNode {
    pub depth: usize,
    pub name: String,
    /// Operación ya traducida; vacía si el nodo no tiene procedencia.
    pub label: String,
    pub date: String,
    pub uid: Option<String>,
    pub openable: bool,
    pub trimmed: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub enum HistoryAction {
    Open(String),
    Trim(usize),
}

/// Operación traducida; `operation_label` devuelve el nombre en inglés.
fn operation_text(english: &str) -> &'static str {
    match english {
        "PCR" => "PCR",
        "Overlap assembly" => tr!("Overlap assembly", "Ensamblaje por solapamiento"),
        "Restriction cloning" => tr!("Restriction cloning", "Clonación por restricción"),
        "Golden Gate" => "Golden Gate",
        "Gateway BP/LR" => "Gateway BP/LR",
        "TA/GC cloning" => tr!("TA/GC cloning", "Clonación TA/GC"),
        "TOPO cloning" => tr!("TOPO cloning", "Clonación TOPO"),
        _ => tr!("Unknown", "Desconocida"),
    }
}

fn node_of(data: &DocumentData, depth: usize, uid: Option<String>, openable: bool) -> HistoryNode {
    let (label, date) = data
        .provenance
        .as_ref()
        .map(|p| {
            (
                operation_text(operation_label(p)).to_owned(),
                created_at(p).to_owned(),
            )
        })
        .unwrap_or_default();

    HistoryNode {
        depth,
        name: data.sequence.name.clone(),
        label,
        date,
        uid,
        openable,
        trimmed: false,
    }
}

/// Recorre los padres en profundidad. `pool` reúne los documentos abiertos
/// y los ancestros guardados; un padre fuera del pool se pinta sin abrirse.
pub fn nodes(data: &DocumentData, pool: &HashMap<String, &DocumentData>) -> Vec<HistoryNode> {
    fn walk(
        data: &DocumentData,
        depth: usize,
        pool: &HashMap<String, &DocumentData>,
        seen: &mut HashSet<String>,
        out: &mut Vec<HistoryNode>,
    ) {
        for parent in &data.parents {
            let found = parent
                .uid
                .as_ref()
                .and_then(|uid| pool.get(uid).map(|d| (uid, *d)));

            let mut node = match found {
                // Cada uid sale una vez: protege de ciclos y de padres repetidos.
                Some((uid, _)) if !seen.insert(uid.clone()) => continue,
                Some((uid, d)) => node_of(d, depth, Some(uid.clone()), !parent.trimmed),
                None => HistoryNode {
                    depth,
                    name: parent.reference.name.clone(),
                    label: if parent.trimmed {
                        String::new()
                    } else {
                        tr!("Not available", "No disponible").to_owned()
                    },
                    date: String::new(),
                    uid: parent.uid.clone(),
                    openable: false,
                    trimmed: false,
                },
            };

            node.trimmed = parent.trimmed;
            out.push(node);

            if let (Some((_, d)), false) = (found, parent.trimmed) {
                walk(d, depth + 1, pool, seen, out);
            }
        }
    }

    let mut seen: HashSet<String> = data.uid.iter().cloned().collect();
    let mut out = vec![node_of(data, 0, data.uid.clone(), false)];

    walk(data, 1, pool, &mut seen, &mut out);

    out
}

pub fn show(ui: &mut egui::Ui, nodes: &[HistoryNode]) -> Option<HistoryAction> {
    let p = palette(ui);
    let font = FontId::proportional(13.0);
    let mut action = None;

    section_header(ui, tr!("History", "Historial"));
    ui.add_space(spacing::SP_SM);

    if nodes.len() > 1 {
        let max_depth = nodes.iter().map(|n| n.depth).max().unwrap_or(1).max(1);
        let id = ui.scope_id().with("history_trim_depth");
        let mut keep: usize = ui.data_mut(|d| *d.get_temp_mut_or(id, 1usize));

        ui.horizontal(|ui| {
            ui.label(tr!("Keep depth", "Profundidad a conservar"));
            ui.add(egui::DragValue::new(&mut keep).range(1..=max_depth));

            if ui
                .button(tr!("Trim history…", "Recortar historial…"))
                .clicked()
            {
                action = Some(HistoryAction::Trim(keep));
            }
        });

        ui.data_mut(|d| d.insert_temp(id, keep));
        ui.add_space(spacing::SP_SM);
    }

    let size = vec2(ui.available_width(), ROW_H * nodes.len() as f32);
    let (area, _) = ui.allocate_exact_size(size, Sense::hover());

    // Fila padre de cada nodo: la última anterior con un nivel menos.
    let mut last_at_depth: Vec<usize> = Vec::new();

    for (i, node) in nodes.iter().enumerate() {
        let row = Rect::from_min_size(
            Pos2::new(area.left(), area.top() + ROW_H * i as f32),
            vec2(area.width(), ROW_H),
        );
        let x = row.left() + INDENT * node.depth as f32;

        last_at_depth.truncate(node.depth);
        last_at_depth.push(i);

        if node.depth > 0 {
            let parent_row = last_at_depth[node.depth - 1];
            let line_x = x - INDENT * 0.5;
            let stroke = Stroke::new(1.0, p.divider);
            let mid = row.center().y;
            let parent_mid = area.top() + ROW_H * parent_row as f32 + ROW_H * 0.5;

            ui.painter().vline(line_x, parent_mid..=mid, stroke);
            ui.painter().hline(line_x..=x - spacing::SP_XS, mid, stroke);
        }

        let response = node.openable.then(|| {
            let response = ui.interact(
                row,
                ui.scope_id().with(("history_node", i)),
                Sense::click().union(Sense::hover()),
            );

            response
                .widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, &node.name));

            response
        });

        if response.as_ref().is_some_and(|r| r.hovered()) {
            ui.painter().rect_filled(row, 4.0, p.surface_hover);
        }

        // Los padres que no se pueden abrir van atenuados; el documento actual, no.
        let muted = node.depth > 0 && !node.openable;
        let color = if muted { p.fg_muted } else { p.fg };

        let name = ui.painter().text(
            Pos2::new(x, row.center().y),
            Align2::LEFT_CENTER,
            &node.name,
            font.clone(),
            if node.openable { p.link } else { color },
        );

        let detail = [node.label.as_str(), node.date.as_str()]
            .into_iter()
            .chain(node.trimmed.then_some(tr!("trimmed", "recortado")))
            .filter(|s| !s.is_empty())
            .collect::<Vec<_>>()
            .join("  ·  ");

        ui.painter().text(
            Pos2::new(name.right() + spacing::SP_MD, row.center().y),
            Align2::LEFT_CENTER,
            detail,
            font.clone(),
            p.fg_muted,
        );

        if let (Some(response), Some(uid)) = (response, &node.uid)
            && response.clicked()
        {
            action = Some(HistoryAction::Open(uid.clone()));
        }
    }

    if nodes.len() <= 1 {
        ui.add_space(spacing::SP_SM);
        ui.label(
            egui::RichText::new(tr!(
                "No history yet: this document was not made from other documents.",
                "Sin historial: este documento no se creó a partir de otros."
            ))
            .color(p.fg_muted),
        );
    }

    action
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::i18n::{Lang, set_lang};
    use crate::model::provenance::ParentRef;
    use crate::model::{SeqKind, Sequence};

    fn data(name: &str, uid: &str) -> DocumentData {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.name = name.to_owned();
        sequence.residues = "ACGT".to_owned();

        let mut data = DocumentData::new(sequence);
        data.uid = Some(uid.to_owned());
        data
    }

    fn parent(data: &DocumentData) -> ParentRef {
        ParentRef {
            uid: data.uid.clone(),
            reference: crate::model::provenance::TemplateRef::new(&data.sequence, None),
            trimmed: false,
        }
    }

    fn pcr_of(name: &str, uid: &str, template: &DocumentData) -> DocumentData {
        let mut d = data(name, uid);
        d.provenance = Some(crate::ui::app::tests::pcr((
            &template.sequence.name,
            &template.sequence.residues,
        )));
        d.parents = vec![parent(template)];
        d
    }

    fn render(
        context: &egui::Context,
        nodes: &[HistoryNode],
    ) -> (egui::FullOutput, Option<HistoryAction>) {
        crate::ui::fonts::setup(context);

        let mut action = None;
        let mut output = egui::FullOutput::default();

        for _ in 0..2 {
            output = context.run_ui(egui::RawInput::default(), |ui| {
                action = show(ui, nodes);
            });
            output.textures_delta.clear();
        }

        (output, action)
    }

    fn visible_text(output: &egui::FullOutput) -> String {
        fn collect(shape: &egui::epaint::Shape, parts: &mut Vec<String>) {
            match shape {
                egui::epaint::Shape::Text(text) => parts.push(text.galley.job.text.clone()),
                egui::epaint::Shape::Vec(shapes) => {
                    shapes.iter().for_each(|shape| collect(shape, parts));
                }
                _ => {}
            }
        }

        let mut parts = Vec::new();
        for clipped in &output.shapes {
            collect(&clipped.shape, &mut parts);
        }
        parts.join("\n")
    }

    #[test]
    fn tree_shows_one_node_for_a_document_without_provenance() {
        set_lang(Lang::En);
        let doc = data("solo", "u1");
        let list = nodes(&doc, &HashMap::new());

        assert_eq!(list.len(), 1);
        assert_eq!(list[0].depth, 0);

        let text = visible_text(&render(&egui::Context::default(), &list).0);

        assert!(text.contains("solo"), "{text}");
        assert!(text.contains("No history yet"), "{text}");
    }

    #[test]
    fn tree_lists_each_ancestor_with_its_operation_and_date() {
        set_lang(Lang::En);
        let tpl = data("tpl", "u0");
        let amp = pcr_of("amp", "u1", &tpl);
        let last = pcr_of("last", "u2", &amp);
        let pool = HashMap::from([("u0".to_owned(), &tpl), ("u1".to_owned(), &amp)]);

        let list = nodes(&last, &pool);

        assert_eq!(list.iter().map(|n| n.depth).collect::<Vec<_>>(), [0, 1, 2]);
        assert!(list[1].openable && list[2].openable);

        let text = visible_text(&render(&egui::Context::default(), &list).0);

        for expected in ["last", "amp", "tpl", "PCR", "2026-01-01"] {
            assert!(text.contains(expected), "missing {expected}: {text}");
        }
    }

    #[test]
    fn a_missing_ancestor_renders_but_is_not_clickable() {
        set_lang(Lang::En);
        let tpl = data("gone", "u0");
        let amp = pcr_of("amp", "u1", &tpl);

        let list = nodes(&amp, &HashMap::new());

        assert_eq!(list.len(), 2);
        assert!(!list[1].openable);
        assert_eq!(list[1].name, "gone");

        let context = egui::Context::default();
        let (output, action) = render(&context, &list);

        assert!(visible_text(&output).contains("gone"));
        assert_eq!(action, None);
    }

    #[test]
    fn a_trimmed_node_is_labelled_and_not_clickable() {
        set_lang(Lang::En);
        let tpl = data("tpl", "u0");
        let mut amp = pcr_of("amp", "u1", &tpl);
        amp.parents[0].trimmed = true;
        // El padre sigue en el pool, pero un nodo recortado no se abre.
        let pool = HashMap::from([("u0".to_owned(), &tpl)]);

        let list = nodes(&amp, &pool);

        assert_eq!(list.len(), 2);
        assert!(list[1].trimmed && !list[1].openable);

        let (output, action) = render(&egui::Context::default(), &list);
        let text = visible_text(&output);

        assert!(text.contains("trimmed"), "{text}");
        assert_eq!(action, None);

        set_lang(Lang::Es);
        let text = visible_text(&render(&egui::Context::default(), &list).0);
        set_lang(Lang::En);

        assert!(text.contains("recortado"), "{text}");
    }

    #[test]
    fn labels_follow_the_language() {
        let tpl = data("tpl", "u0");
        let amp = pcr_of("amp", "u1", &tpl);
        let mut cloned = pcr_of("cl", "u2", &tpl);
        cloned.provenance = Some(crate::ui::app::tests::cloning(
            ("tpl", "ACGT"),
            ("ins", "ACGT"),
            None,
        ));
        let pool = HashMap::from([("u0".to_owned(), &tpl), ("u1".to_owned(), &amp)]);

        set_lang(Lang::Es);
        let list = nodes(&cloned, &pool);
        let text = visible_text(&render(&egui::Context::default(), &list).0);
        set_lang(Lang::En);

        assert!(text.contains("Clonación por restricción"), "{text}");
        assert!(!text.contains("Restriction cloning"), "{text}");
    }
}
