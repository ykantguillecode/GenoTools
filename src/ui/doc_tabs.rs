//! Pestañas de vista del documento (barra inferior).

use eframe::egui::{self, Align2, FontId, Sense, Stroke, StrokeKind, vec2};

use crate::ui::layout::VIEW_TABS_H;
use crate::ui::theme::{palette, spacing};

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum DocTab {
    Map,
    Sequence,
    Features,
    Enzymes,
    Digest,
    Primers,
    History,
}

impl DocTab {
    /// Tabs shown in the bottom view tabs (excludes Digest per design)
    const SELECTOR: [DocTab; 6] = [
        DocTab::Map,
        DocTab::Sequence,
        DocTab::Features,
        DocTab::Enzymes,
        DocTab::Primers,
        DocTab::History,
    ];

    pub(crate) fn label(self) -> &'static str {
        match self {
            DocTab::Map => tr!("Map", "Mapa"),
            DocTab::Sequence => tr!("Sequence", "Secuencia"),
            DocTab::Features => tr!("Features", "Features"),
            DocTab::Enzymes => tr!("Enzymes", "Enzimas"),
            DocTab::Digest => tr!("Digest", "Digesto"),
            DocTab::Primers => tr!("Primers", "Primers"),
            DocTab::History => tr!("History", "Historial"),
        }
    }
}

/// Barra inferior con las vistas del documento.
/// `with_history`: the History tab only appears for documents that have a lineage.
pub fn view_tabs(ui: &mut egui::Ui, current: &mut DocTab, with_history: bool) {
    let p = palette(ui);
    egui::Panel::bottom("doc_view_tabs")
        .exact_size(VIEW_TABS_H)
        .resizable(false)
        .frame(egui::Frame::new().fill(p.bg))
        .show(ui, |ui| {
            ui.spacing_mut().item_spacing.x = 0.0;
            ui.horizontal(|ui| {
                ui.add_space(spacing::SP_SM);
                for tab in DocTab::SELECTOR {
                    if tab == DocTab::History && !with_history && *current != DocTab::History {
                        continue;
                    }
                    view_tab(ui, tab, current);
                }
            });
        });
}

fn view_tab(ui: &mut egui::Ui, tab: DocTab, current: &mut DocTab) {
    let p = palette(ui);
    let font = FontId::proportional(13.0);
    let galley = ui
        .painter()
        .layout_no_wrap(tab.label().to_owned(), font.clone(), p.fg);
    let size = vec2(galley.size().x + 2.0 * spacing::SP_MD, VIEW_TABS_H);
    let (rect, response) = ui.allocate_exact_size(size, Sense::click());
    // Digest se abre desde Enzymes y no tiene pestaña propia.
    let active = *current == tab || (tab == DocTab::Enzymes && *current == DocTab::Digest);

    response.widget_info(|| egui::WidgetInfo::selected(egui::Role::Tab, true, active, tab.label()));

    // Un widget con foco recibe también Enter y Espacio como clic.
    if response.clicked() {
        *current = tab;
    }

    if response.hovered() {
        ui.painter().rect_filled(rect, 0.0, p.surface_hover);
    }
    ui.painter().text(
        rect.center(),
        Align2::CENTER_CENTER,
        tab.label(),
        font,
        if active { p.fg } else { p.fg_muted },
    );
    if active {
        ui.painter().hline(
            rect.x_range().shrink(spacing::SP_SM),
            rect.bottom() - 1.0,
            Stroke::new(2.0, p.accent),
        );
    }
    if response.has_focus() {
        ui.painter().rect_stroke(
            rect.shrink(1.0),
            4.0,
            Stroke::new(1.0, p.accent),
            StrokeKind::Inside,
        );
    }
}
