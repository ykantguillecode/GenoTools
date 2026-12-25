//! Panel, navegador y estado de la biblioteca de features comunes.

use std::ops::Range;

use eframe::egui::{self, Align, Color32, Layout, RichText};

use crate::features::{FeatureLibrary, FeatureMatch, FeatureType};
use crate::model::{SeqKind, Sequence};
use crate::ui::layout;
use crate::ui::overlay;
use crate::ui::seqview::{DocumentDerived, SeqViewState};
use crate::ui::window_frame::{self, WindowFrame};

#[derive(Clone, Debug)]
pub(crate) enum ScanScope {
    Document,
    Range(Range<usize>),
}

#[derive(Clone, Debug)]
pub(crate) struct BrowserAdd {
    pub entry: usize,
    pub ranges: Vec<Range<usize>>,
    pub warning: Option<String>,
}

#[derive(Clone, Debug)]
pub(crate) struct AddPlacement {
    pub range: Range<usize>,
    pub warning: Option<String>,
}

/// Calcula un rango que tenga exactamente la longitud de la entrada.
///
/// Si la selección o el cursor no permiten colocar la entrada completa,
/// se ajusta el rango y se devuelve un aviso para que la interfaz no
/// recorte la feature en silencio.
pub(crate) fn placement_for_add(
    sequence_len: usize,
    selection: Option<Range<usize>>,
    caret: usize,
    entry_len: usize,
) -> Result<AddPlacement, String> {
    if entry_len == 0 {
        return Err(tr!(
            "The library entry has no sequence.",
            "La entrada de la biblioteca no tiene secuencia."
        )
        .to_owned());
    }

    if sequence_len == 0 {
        return Err(tr!(
            "The document sequence is empty.",
            "La secuencia del documento está vacía."
        )
        .to_owned());
    }

    if entry_len > sequence_len {
        return Err(trf!(
            "The entry is {entry_len} bp long, but the sequence is only {sequence_len} bp.",
            "La entrada mide {entry_len} pb, pero la secuencia solo tiene {sequence_len} pb."
        ));
    }

    let (start, warning) = match selection {
        Some(r) if !r.is_empty() => {
            let (lo, selected_len) = (r.start, r.len());
            let start = lo.min(sequence_len - entry_len);

            if selected_len == entry_len {
                (start, None)
            } else {
                (
                    start,
                    Some(trf!(
                        "The selection was {selected_len} bp and the entry is {entry_len} bp; the whole entry was annotated at {}..{}.",
                        "La selección medía {selected_len} pb y la entrada mide {entry_len} pb; se anotó la entrada completa en {}..{}.",
                        start + 1,
                        start + entry_len
                    )),
                )
            }
        }
        _ => {
            let caret = caret.min(sequence_len);

            if caret.saturating_add(entry_len) <= sequence_len {
                (caret, None)
            } else {
                let start = sequence_len - entry_len;
                (
                    start,
                    Some(trf!(
                        "There were not {entry_len} bp from the cursor; the whole entry was annotated at {}..{}.",
                        "No había {entry_len} pb desde el cursor; se anotó la entrada completa en {}..{}.",
                        start + 1,
                        start + entry_len
                    )),
                )
            }
        }
    };

    Ok(AddPlacement {
        range: start..start + entry_len,
        warning,
    })
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct BrowserFilterKey {
    query: String,
    kind: Option<String>,
    tag: Option<String>,
}

#[derive(Default)]
pub(crate) struct CommonFeaturesUi {
    pub panel_open: bool,
    pub show_on_map: bool,
    pub browser_open: bool,
    pub browser_query: String,
    pub browser_type: Option<String>,
    pub browser_tag: Option<String>,
    pub browser_selected: usize,
    browser_filter_key: Option<BrowserFilterKey>,
    browser_filtered: Vec<usize>,
    pub browser_notice: Option<String>,
    pub pending_scan: Option<ScanScope>,
    pub pending_annotate: Option<FeatureMatch>,
    pub pending_add: Option<BrowserAdd>,
    pub message: Option<String>,
}

impl CommonFeaturesUi {
    pub(crate) fn request_scan(&mut self, scope: ScanScope) {
        self.panel_open = true;
        self.pending_scan = Some(scope);
    }

    pub(crate) fn take_scan(&mut self) -> Option<ScanScope> {
        self.pending_scan.take()
    }

    pub(crate) fn take_annotate(&mut self) -> Option<FeatureMatch> {
        self.pending_annotate.take()
    }

    pub(crate) fn take_add(&mut self) -> Option<BrowserAdd> {
        self.pending_add.take()
    }
}

pub(crate) fn match_color(feature_type: &FeatureType) -> Color32 {
    match feature_type {
        FeatureType::Promoter => Color32::from_rgb(238, 153, 64),
        FeatureType::Terminator => Color32::from_rgb(220, 92, 92),
        FeatureType::RibosomeBindingSite => Color32::from_rgb(98, 190, 120),
        FeatureType::OriginOfReplication => Color32::from_rgb(92, 151, 232),
        FeatureType::AntibioticResistance | FeatureType::SelectableMarker => {
            Color32::from_rgb(174, 116, 220)
        }
        FeatureType::FusionTag => Color32::from_rgb(80, 195, 200),
        FeatureType::SignalPeptide => Color32::from_rgb(225, 190, 80),
        FeatureType::Enhancer | FeatureType::Insulator => Color32::from_rgb(190, 125, 160),
        FeatureType::Other(_) => Color32::from_rgb(150, 150, 160),
    }
}

pub(crate) fn panel(ui: &mut egui::Ui, view: &mut SeqViewState, derived: &DocumentDerived) {
    let common = &mut view.feature_ui.common;
    if !common.panel_open {
        return;
    }

    let mut open = common.panel_open;
    let mut scan = None;
    let mut annotate = None;

    egui::Panel::bottom("common_features_panel")
        .resizable(true)
        .show_separator_line(true)
        .show_collapsible(ui, &mut open, |ui| {
            ui.set_min_width(480.0);

            ui.horizontal(|ui| {
                ui.label(
                    egui::RichText::new(trf!(
                        "Common features ({})",
                        "Features comunes ({})",
                        derived.common_feature_matches.len()
                    ))
                    .family(crate::ui::fonts::bold()),
                );
                ui.checkbox(
                    &mut common.show_on_map,
                    tr!("Show on map", "Mostrar en el mapa"),
                );

                if ui
                    .button(tr!("Scan document", "Escanear documento"))
                    .clicked()
                {
                    scan = Some(ScanScope::Document);
                }

                if ui.button(tr!("Library…", "Biblioteca…")).clicked() {
                    common.browser_open = true;
                }
            });

            if let Some(message) = &common.message {
                ui.weak(message);
            }

            ui.separator();

            if derived.common_feature_matches.is_empty() {
                ui.weak(tr!(
                    "No results. Scan the sequence to look for known features.",
                    "No hay resultados. Escanea la secuencia para buscar features conocidas."
                ));
                return;
            }

            egui::ScrollArea::vertical()
                .id_salt("common_features_results")
                .max_height(180.0)
                .auto_shrink([false, true])
                .show(ui, |ui| {
                    egui::Grid::new("common_features_results_grid")
                        .num_columns(6)
                        .spacing([12.0, 4.0])
                        .show(ui, |ui| {
                            ui.label(RichText::new(tr!("Name", "Nombre")).weak());
                            ui.label(RichText::new(tr!("Type", "Tipo")).weak());
                            ui.label(RichText::new(tr!("Position", "Posición")).weak());
                            ui.label(RichText::new(tr!("Identity", "Identidad")).weak());
                            ui.label(RichText::new(tr!("Strand", "Hebra")).weak());
                            ui.label("");
                            ui.end_row();

                            for (index, hit) in derived.common_feature_matches.iter().enumerate() {
                                let position = hit
                                    .ranges
                                    .first()
                                    .map(|range| format!("{}..{}", range.start + 1, range.end))
                                    .unwrap_or_else(|| "?".to_owned());

                                ui.label(&hit.entry.name);
                                ui.label(hit.entry.feature_type.label());
                                ui.label(position);
                                ui.label(format!("{:.1} %", hit.identity));
                                ui.label(hit.strand.symbol());

                                if crate::ui::layout::svg_action(
                                    ui,
                                    crate::ui::icons::plus(),
                                    tr!("Annotate", "Anotar"),
                                )
                                .clicked()
                                {
                                    annotate = Some(derived.common_feature_matches[index].clone());
                                }

                                ui.end_row();
                            }
                        });
                });
        });

    common.panel_open = open;

    if let Some(scope) = scan {
        common.request_scan(scope);
    }

    if let Some(hit) = annotate {
        common.pending_annotate = Some(hit);
    }
}

pub(crate) fn browser(ctx: &egui::Context, sequence: &Sequence, view: &mut SeqViewState) {
    if !view.feature_ui.common.browser_open {
        return;
    }

    let library = FeatureLibrary::shared();
    let selection = view
        .selection(sequence.len())
        .and_then(|span| span.linear(sequence.len()));
    let caret = view.caret.unwrap_or(0);
    let common = &mut view.feature_ui.common;
    let mut open = common.browser_open;
    let mut selected = common.browser_selected;
    let mut add = None;
    let mut notice = common.browser_notice.take();
    let width = overlay::dialog_width(ctx, 760.0);
    let height = overlay::dialog_height(ctx, 560.0);
    let list_height = (height - 220.0).clamp(60.0, 320.0);

    WindowFrame::show_window(
        ctx,
        egui::Id::unique("common_features_library"),
        tr!("Feature library", "Biblioteca de features"),
        width,
        Some(height),
        true,
        &mut open,
        |ui| {
            let enter = window_frame::is_front_window(ui) && window_frame::enter_is_free(ui.ctx());
            let search_width = (ui.available_width() * 0.35).clamp(140.0, 280.0);
            let list_width = (ui.available_width() * 0.38).clamp(160.0, 300.0);
            ui.horizontal_wrapped(|ui| {
                ui.label(tr!("Search", "Buscar"));
                ui.add(
                    egui::TextEdit::singleline(&mut common.browser_query)
                        .hint_text(tr!("Search features", "Buscar features"))
                        .desired_width(search_width),
                );

                egui::ComboBox::from_id_salt("common_features_type_filter")
                    .selected_text(
                        common
                            .browser_type
                            .as_deref()
                            .unwrap_or(tr!("All types", "Todos los tipos")),
                    )
                    .show_ui(ui, |ui| {
                        ui.selectable_value(
                            &mut common.browser_type,
                            None,
                            tr!("All types", "Todos los tipos"),
                        );
                        for kind in library.types() {
                            ui.selectable_value(&mut common.browser_type, Some(kind.clone()), kind);
                        }
                    });

                egui::ComboBox::from_id_salt("common_features_tag_filter")
                    .selected_text(
                        common
                            .browser_tag
                            .as_deref()
                            .unwrap_or(tr!("All tags", "Todas las etiquetas")),
                    )
                    .show_ui(ui, |ui| {
                        ui.selectable_value(
                            &mut common.browser_tag,
                            None,
                            tr!("All tags", "Todas las etiquetas"),
                        );
                        for tag in library.tags() {
                            ui.selectable_value(&mut common.browser_tag, Some(tag.clone()), tag);
                        }
                    });
            });

            if let Some(notice) = &notice {
                ui.colored_label(ui.visuals().warn_fg_color, notice);
            }
            for warning in library.warnings() {
                ui.colored_label(ui.visuals().warn_fg_color, warning.to_string());
            }

            let filter_key = BrowserFilterKey {
                query: common.browser_query.trim().to_lowercase(),
                kind: common.browser_type.clone(),
                tag: common.browser_tag.clone(),
            };

            // Filtrar y lowercasear toda la biblioteca solo cuando cambia
            // alguno de los filtros, no en cada frame mientras está abierta.
            if common.browser_filter_key.as_ref() != Some(&filter_key) {
                common.browser_filtered = library
                    .entries()
                    .iter()
                    .enumerate()
                    .filter(|(_, entry)| {
                        (filter_key.query.is_empty()
                            || entry.name.to_lowercase().contains(&filter_key.query)
                            || entry.description.to_lowercase().contains(&filter_key.query)
                            || entry.source.to_lowercase().contains(&filter_key.query)
                            || entry
                                .tags
                                .iter()
                                .any(|tag| tag.to_lowercase().contains(&filter_key.query)))
                            && filter_key
                                .kind
                                .as_ref()
                                .is_none_or(|kind| entry.feature_type.label() == kind)
                            && filter_key
                                .tag
                                .as_ref()
                                .is_none_or(|tag| entry.tags.iter().any(|value| value == tag))
                    })
                    .map(|(index, _)| index)
                    .collect();
                common.browser_filter_key = Some(filter_key);
            }

            let filtered = common.browser_filtered.clone();

            if !filtered.contains(&selected) {
                selected = filtered.first().copied().unwrap_or(0);
            }

            egui::Panel::bottom("common_features_library_footer").show(ui, |ui| {
                ui.separator();
                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    let can_add = sequence.kind != SeqKind::Protein && !sequence.is_empty();

                    if let Some(entry) = library.entries().get(selected)
                        && (layout::action_button(
                            ui,
                            tr!("Add to document", "Añadir al documento"),
                            layout::ActionKind::Primary,
                            can_add,
                        )
                        .on_hover_text(tr!(
                            "Adds the feature at the cursor or the current selection",
                            "Añade la feature en el cursor o en la selección actual"
                        ))
                        .clicked()
                            || (enter && can_add && filtered.contains(&selected)))
                    {
                        match placement_for_add(
                            sequence.len(),
                            selection.clone(),
                            caret,
                            entry.sequence.len(),
                        ) {
                            Ok(placement) => {
                                add = Some(BrowserAdd {
                                    entry: selected,
                                    ranges: vec![placement.range],
                                    warning: placement.warning,
                                });
                                notice = None;
                            }
                            Err(error) => notice = Some(error),
                        }
                    }
                });
            });

            ui.separator();

            ui.horizontal_top(|ui| {
                ui.vertical(|ui| {
                    ui.set_width(list_width);
                    ui.label(
                        egui::RichText::new(tr!("Library", "Biblioteca"))
                            .family(crate::ui::fonts::bold()),
                    );

                    egui::ScrollArea::vertical()
                        .id_salt("common_features_library_list")
                        .max_height(list_height)
                        .auto_shrink([false, false])
                        .show(ui, |ui| {
                            let mut current_type = String::new();

                            for index in &filtered {
                                let entry = &library.entries()[*index];
                                let kind = entry.feature_type.label();

                                if kind != current_type {
                                    current_type = kind.to_owned();
                                    ui.add_space(4.0);
                                    ui.label(RichText::new(kind).family(crate::ui::fonts::bold()));
                                }

                                if ui
                                    .selectable_label(selected == *index, &entry.name)
                                    .clicked()
                                {
                                    selected = *index;
                                }
                            }
                        });
                });

                ui.separator();

                ui.vertical(|ui| {
                    ui.set_min_width((ui.available_width() - 8.0).max(160.0));
                    egui::ScrollArea::vertical()
                        .id_salt("common_features_detail")
                        .max_height(list_height)
                        .auto_shrink([false, false])
                        .show(ui, |ui| {
                            if !filtered.contains(&selected) {
                                ui.weak(tr!(
                                    "No feature selected.",
                                    "Ninguna feature seleccionada."
                                ));
                                return;
                            }

                            let Some(entry) = library.entries().get(selected) else {
                                ui.weak(tr!(
                                    "No feature selected.",
                                    "Ninguna feature seleccionada."
                                ));
                                return;
                            };

                            ui.heading(&entry.name);
                            ui.weak(trf!(
                                "{} · {} · {} bp",
                                "{} · {} · {} pb",
                                entry.feature_type.label(),
                                entry.source,
                                entry.sequence.len()
                            ));
                            ui.label(&entry.description);

                            if !entry.tags.is_empty() {
                                ui.horizontal_wrapped(|ui| {
                                    for tag in &entry.tags {
                                        ui.label(RichText::new(format!("#{tag}")).weak());
                                    }
                                });
                            }

                            let preview = if entry.sequence.len() > 180 {
                                format!("{}…", &entry.sequence[..180])
                            } else {
                                entry.sequence.clone()
                            };

                            ui.add(egui::Label::new(RichText::new(preview).monospace()).wrap());
                        });
                });
            });
        },
    );

    common.browser_selected = selected;
    common.browser_notice = notice;
    common.browser_open = open && add.is_none();

    if let Some(add) = add {
        common.pending_add = Some(add);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn placement_uses_exact_selection() {
        let placement = placement_for_add(100, Some(10..30), 0, 20).unwrap();

        assert_eq!(placement.range, 10..30);
        assert!(placement.warning.is_none());
    }

    #[test]
    fn placement_adjusts_selection_with_warning() {
        let placement = placement_for_add(100, Some(10..40), 0, 20).unwrap();

        assert_eq!(placement.range, 10..30);
        assert!(placement.warning.is_some());
    }

    #[test]
    fn placement_expands_short_selection_with_warning() {
        let placement = placement_for_add(100, Some(10..15), 0, 20).unwrap();

        assert_eq!(placement.range, 10..30);
        assert!(placement.warning.is_some());
    }

    #[test]
    fn placement_single_base_selection_is_used() {
        let placement = placement_for_add(100, Some(10..11), 0, 1).unwrap();

        assert_eq!(placement.range, 10..11);
        assert!(placement.warning.is_none());
    }

    #[test]
    fn placement_keeps_cursor_entry_inside_sequence() {
        let placement = placement_for_add(30, None, 25, 10).unwrap();

        assert_eq!(placement.range, 20..30);
        assert!(placement.warning.is_some());
    }

    #[test]
    fn placement_rejects_entry_longer_than_sequence() {
        let error = placement_for_add(5, None, 0, 6).unwrap_err();

        assert!(error.contains("6 bp"));
    }
}
