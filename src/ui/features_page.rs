//! Pestaña Features: tabla de las anotaciones del documento.

use eframe::egui::{self, RichText, Sense, vec2};
use egui_extras::{Column, TableBuilder};

use crate::model::{DocumentData, SeqKind, Strand, format_location};
use crate::ui::colors::display_color;
use crate::ui::common_features::ScanScope;
use crate::ui::doc_tabs::DocTab;
use crate::ui::layout::empty_state;
use crate::ui::seqview::SeqViewState;
use crate::ui::theme::{palette, spacing};

const ROW_H: f32 = 24.0;

pub(crate) fn show(ui: &mut egui::Ui, data: &DocumentData, view: &mut SeqViewState) {
    let sequence = &data.sequence;
    // "source" cubre toda la secuencia y ninguna vista lo dibuja.
    let rows: Vec<usize> = (0..sequence.features.len())
        .filter(|&index| sequence.features[index].kind != "source")
        .collect();

    if rows.is_empty() {
        // La biblioteca de features comunes es de nucleótidos.
        let can_scan = sequence.kind != SeqKind::Protein && !sequence.is_empty();
        empty_state(
            ui,
            tr!("No features yet.", "Todavía no hay features."),
            can_scan.then_some(tr!("Detect common features", "Buscar features comunes")),
            can_scan.then_some(|_: &mut egui::Ui| {
                view.tab = DocTab::Map;
                view.feature_ui.common.panel_open = true;
                view.feature_ui.common.request_scan(ScanScope::Document);
            }),
        );
        return;
    }

    let p = palette(ui);
    let unit = if sequence.kind == SeqKind::Protein {
        "aa"
    } else {
        tr!("bp", "pb")
    };
    let selection = view
        .selection(sequence.len())
        .and_then(|span| span.linear(sequence.len()))
        .map(|range| (range.start, range.end - 1));

    TableBuilder::new(ui)
        .sense(Sense::click())
        .cell_layout(egui::Layout::left_to_right(egui::Align::Center))
        .column(Column::remainder().at_least(96.0).clip(true))
        .column(Column::exact(128.0).clip(true))
        .column(Column::exact(72.0).clip(true))
        .column(Column::exact(72.0).clip(true))
        .column(Column::exact(104.0).clip(true))
        .header(ROW_H, |mut header| {
            for title in [
                tr!("Name", "Nombre"),
                tr!("Location", "Posición"),
                tr!("Size", "Tamaño"),
                tr!("Direction", "Sentido"),
                tr!("Type", "Tipo"),
            ] {
                header.col(|ui| {
                    ui.label(RichText::new(title).small().color(p.fg_muted));
                });
            }
        })
        .body(|body| {
            body.rows(ROW_H, rows.len(), |mut row| {
                let feature = &sequence.features[rows[row.index()]];
                let span = feature.selectable_span(sequence.len());
                row.set_selected(span.is_some() && selection == span);

                let mut clicked = false;
                row.col(|ui| {
                    let (swatch, _) = ui
                        .allocate_exact_size(vec2(spacing::SP_SM, spacing::SP_SM), Sense::hover());
                    ui.painter()
                        .rect_filled(swatch, 2.0, display_color(feature));
                    clicked = ui
                        .add(egui::Button::new(&feature.name).frame(false).truncate())
                        .clicked();
                });
                let cell = |ui: &mut egui::Ui, text: String| {
                    ui.add(egui::Label::new(text).truncate().selectable(false));
                };
                row.col(|ui| {
                    let location =
                        format_location(&feature.ranges, sequence.len(), sequence.topology);
                    cell(ui, location);
                });
                row.col(|ui| {
                    let size: usize = feature.ranges.iter().map(|range| range.len()).sum();
                    cell(ui, format!("{size} {unit}"));
                });
                row.col(|ui| {
                    let direction = match feature.strand {
                        Strand::Forward => tr!("Forward", "Directo"),
                        Strand::Reverse => tr!("Reverse", "Inverso"),
                    };
                    cell(ui, direction.to_owned());
                });
                row.col(|ui| cell(ui, feature.kind.clone()));

                let response = row.response();
                if clicked || response.clicked() {
                    view.select_feature(feature, sequence.len());
                    // La vista de secuencia salta aquí cuando se abra.
                    view.scroll_to = span.map(|(start, _)| start);
                }
                if response.secondary_clicked()
                    && let Some(position) = response.interact_pointer_pos()
                {
                    view.feature_ui.open_menu(feature, position);
                }
            });
        });
}
