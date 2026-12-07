//! Pestañas del documento y su selector flotante.

use eframe::egui::{self, Align2, Color32, FontId, Pos2, Rect, Sense, Stroke, StrokeKind, vec2};

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum DocTab {
    Map,
    Sequence,
    Enzymes,
    Digest,
    Primers,
}

impl DocTab {
    /// Tabs shown in the floating selector (excludes Digest per design)
    const SELECTOR: [DocTab; 4] = [
        DocTab::Map,
        DocTab::Sequence,
        DocTab::Enzymes,
        DocTab::Primers,
    ];

    pub(crate) fn label(self) -> &'static str {
        match self {
            DocTab::Map => tr!("Map", "Mapa"),
            DocTab::Sequence => tr!("Sequence", "Secuencia"),
            DocTab::Enzymes => tr!("Enzymes", "Enzimas"),
            DocTab::Digest => tr!("Digest", "Digesto"),
            DocTab::Primers => tr!("Primers", "Primers"),
        }
    }
}

/// Píldora flotante con las pestañas, arriba a la izquierda del visor.
pub fn selector(ui: &mut egui::Ui, origin: Pos2, current: &mut DocTab) {
    let font = FontId::proportional(13.0);
    let (h, pad) = (30.0, 12.0);

    let v = ui.visuals();
    let bg = v.window_fill;
    let border = v.widgets.noninteractive.bg_stroke.color;
    let strong = v.strong_text_color();
    let weak = v.weak_text_color();
    let text = v.text_color();
    let accent = v.selection.stroke.color;

    let widths: Vec<f32> = DocTab::SELECTOR
        .iter()
        .map(|t| {
            ui.painter()
                .layout_no_wrap(t.label().to_owned(), font.clone(), text)
                .size()
                .x
                + 2.0 * pad
        })
        .collect();
    let total: f32 = widths.iter().sum();

    let rect = Rect::from_min_size(origin + vec2(12.0, 10.0), vec2(total, h));
    let radius = egui::CornerRadius::same(9);
    let painter = ui.painter();
    painter.rect_filled(
        rect.translate(vec2(0.0, 2.0)).expand(1.0),
        radius,
        Color32::from_black_alpha(50),
    );
    painter.rect_filled(rect, radius, bg);
    painter.rect_stroke(rect, radius, Stroke::new(1.0, border), StrokeKind::Inside);

    let mut x = rect.left();
    for (t, w) in DocTab::SELECTOR.into_iter().zip(widths) {
        let item = Rect::from_min_size(Pos2::new(x, rect.top()), vec2(w, h));
        let resp = ui.interact(
            item,
            ui.make_persistent_id(("doc_tab", t as u8)),
            Sense::click(),
        );

        // Accessibility: mark as tab item
        resp.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Tab, *current == t, t.label()));

        if resp.hovered() {
            ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
        }
        let active = *current == t;
        if resp.clicked() {
            *current = t;
        }

        // Keyboard activation: Enter/Space
        if resp.has_focus()
            && (ui.input(|i| i.key_pressed(egui::Key::Enter))
                || ui.input(|i| i.key_pressed(egui::Key::Space)))
        {
            *current = t;
        }

        let color = if active {
            strong
        } else if resp.hovered() {
            text
        } else {
            weak
        };
        let painter = ui.painter();
        painter.text(
            item.center(),
            Align2::CENTER_CENTER,
            t.label(),
            font.clone(),
            color,
        );
        if resp.has_focus() {
            painter.rect_stroke(
                item.shrink(1.0),
                egui::CornerRadius::same(6),
                Stroke::new(2.0, accent),
                StrokeKind::Inside,
            );
        }
        if active {
            painter.line_segment(
                [
                    Pos2::new(item.left() + pad * 0.6, rect.bottom() - 3.0),
                    Pos2::new(item.right() - pad * 0.6, rect.bottom() - 3.0),
                ],
                Stroke::new(2.0, accent),
            );
        }
        x += w;
    }
}
