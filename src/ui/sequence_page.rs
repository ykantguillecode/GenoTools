//! Pestaña Sequence: bases, restricción, features y sitios de unión de primers.

use eframe::egui::{self, Align2, Color32, FontId, Pos2, Rect, Sense, Stroke, vec2};

use crate::feature_menu;
use crate::model::{SeqKind, Sequence};
use crate::restriction::ENZYMES;
use crate::search::Marks;
use crate::ui::edit_input::{self, EditCmd};

use crate::ui::feature_draw::feature_tip;
use crate::ui::seqview::{SeqViewState, TOP_PAD};

use crate::ui::sequence_viewer::{
    SequenceBlock, base_x, draw_features, draw_primers, draw_ruler, draw_strands,
    primer_lane_counts, primer_marks, primer_tooltip, range_right,
};

// ---------- Geometría ----------

struct Metrics {
    cw: f32,
    row_h: f32,
    lane_h: f32,
    block_h: f32,
    gutter: f32,
    ruler_h: f32,
    enz_h: f32,
    bpl: usize,
    n_rows: usize,
    n_lanes: usize,
    len: usize,
    forward_h: f32,
    reverse_h: f32,
}

impl Metrics {
    fn n_blocks(&self) -> usize {
        self.len.div_ceil(self.bpl)
    }

    fn forward_top(&self) -> f32 {
        self.ruler_h + self.enz_h
    }

    fn sequence_top(&self) -> f32 {
        self.forward_top() + self.forward_h
    }

    fn reverse_top(&self) -> f32 {
        self.sequence_top() + self.n_rows as f32 * self.row_h + 4.0
    }

    fn lanes_top(&self) -> f32 {
        self.reverse_top() + self.reverse_h + 2.0
    }

    fn x_of(&self, left: f32, i: usize) -> f32 {
        base_x(left, i, self.cw)
    }

    fn x_end(&self, left: f32, e: usize) -> f32 {
        range_right(left, e, self.cw)
    }

    fn hit(&self, origin: Pos2, pos: Pos2) -> (usize, Option<usize>) {
        let rel = pos - origin;
        let b = ((rel.y.max(0.0) / self.block_h) as usize).min(self.n_blocks() - 1);

        let in_y = rel.y - b as f32 * self.block_h;

        let lane = if self.n_lanes > 0 && in_y >= self.lanes_top() {
            let l = ((in_y - self.lanes_top()) / self.lane_h) as usize;
            (l < self.n_lanes).then_some(l)
        } else {
            None
        };

        let ux = ((rel.x - self.gutter) / self.cw).max(0.0) as usize;
        let idx = ((ux / 11) * 10 + (ux % 11).min(9)).min(self.bpl - 1);

        ((b * self.bpl + idx).min(self.len - 1), lane)
    }

    fn boundary(&self, origin: Pos2, pos: Pos2) -> usize {
        let rel = pos - origin;
        let b = ((rel.y.max(0.0) / self.block_h) as usize).min(self.n_blocks() - 1);

        let ux = ((rel.x - self.gutter) / self.cw).max(0.0);
        let g = (ux / 11.0).floor();
        let within = (ux - g * 11.0).min(10.0);
        let col = (g * 10.0 + within).round() as usize;

        (b * self.bpl + col.min(self.bpl)).min(self.len)
    }
}

// ---------- Página ----------

pub fn show(
    ui: &mut egui::Ui,
    seq: &Sequence,
    view: &mut SeqViewState,
    marks: &Marks,
) -> Option<EditCmd> {
    ui.add_space(TOP_PAD);

    let cmd = edit_input::read(ui, seq, view);

    if seq.is_empty() {
        ui.weak("Secuencia vacía · escribe bases o pega una secuencia (Ctrl+V).");
        return cmd;
    }

    let unit = if seq.kind == SeqKind::Protein {
        "aa"
    } else {
        "pb"
    };

    ui.horizontal_wrapped(|ui| {
        ui.weak(format!("Coordenadas: 1–{} {}", seq.len(), unit,));

        if seq.kind != SeqKind::Protein {
            ui.separator();
            ui.weak(format!("Topología: {}", seq.topology.label(),));
        }

        ui.separator();
        ui.weak("Numeración base 1");
    });

    ui.add_space(6.0);

    let typing = ui.ctx().egui_wants_keyboard_input();

    let (copy, select_all, esc) = if typing {
        (false, false, false)
    } else {
        ui.input(|i| {
            (
                i.events.iter().any(|e| matches!(e, egui::Event::Copy)),
                i.modifiers.command && i.key_pressed(egui::Key::A),
                i.key_pressed(egui::Key::Escape),
            )
        })
    };

    if select_all {
        view.anchor = Some(0);
        view.head = seq.len() - 1;
        view.caret = None;
    }

    if esc {
        view.anchor = None;
        view.caret = None;
    }

    if copy {
        if let Some((lo, hi)) = view.selection() {
            ui.ctx().copy_text(seq.residues[lo..=hi].to_owned());
        }
    }

    let font = FontId::monospace(14.0);
    let small = FontId::monospace(11.0);

    let probe = ui
        .painter()
        .layout_no_wrap("0000000000".to_owned(), font.clone(), Color32::WHITE);

    let cw = probe.size().x / 10.0;
    let row_h = probe.size().y;

    let probe_small =
        ui.painter()
            .layout_no_wrap("0000000000".to_owned(), small.clone(), Color32::WHITE);

    let small_cw = probe_small.size().x / 10.0;
    let ruler_h = probe_small.size().y.ceil() + 12.0;
    let double = seq.kind != SeqKind::Protein;
    let n_rows = if double { 2 } else { 1 };
    let lane_h = (row_h * 0.95).ceil();
    let gutter = (seq.len().to_string().len() + 2) as f32 * cw;
    let width = ui.available_width();

    let groups = (((width - gutter - cw) / cw + 1.0) / 11.0).floor().max(1.0) as usize;

    let enzymes = &*ENZYMES;
    let mut top_cuts: Vec<(usize, usize)> = Vec::new();
    let mut bottom_cuts: Vec<usize> = Vec::new();

    for s in &view.digest.sites {
        let e = &enzymes[s.enzyme];

        if !view.site_visible(s.enzyme, e.specific_len()) {
            continue;
        }

        top_cuts.push((s.top_cut, s.enzyme));
        bottom_cuts.push(s.bottom_cut);
    }

    top_cuts.sort_by_key(|c| c.0);
    bottom_cuts.sort_unstable();

    let enz_on = !top_cuts.is_empty();
    let enz_row_h = (row_h * 0.85).ceil();
    let enz_h = if enz_on { 2.0 * enz_row_h + 2.0 } else { 0.0 };

    let (primer_marks, _) = primer_marks(seq, &view.primers.items);

    let (forward_lanes, reverse_lanes) = primer_lane_counts(&primer_marks);

    let primer_lane_h = probe_small.size().y.ceil() * 2.0 + row_h.ceil() + 14.0;

    let forward_h = forward_lanes as f32 * primer_lane_h;

    let reverse_h = reverse_lanes as f32 * primer_lane_h;

    let m = Metrics {
        cw,
        row_h,
        lane_h,
        block_h: ruler_h
            + enz_h
            + forward_h
            + n_rows as f32 * row_h
            + 4.0
            + reverse_h
            + 2.0
            + view.n_lanes as f32 * lane_h
            + 14.0,
        gutter,
        ruler_h,
        enz_h,
        forward_h,
        reverse_h,
        bpl: groups * 10,
        n_rows,
        n_lanes: view.n_lanes,
        len: seq.len(),
    };

    let total_h = m.n_blocks() as f32 * m.block_h;
    let tick_color = Color32::from_rgb(220, 70, 60);

    egui::ScrollArea::vertical()
        .auto_shrink([false, false])
        .show_viewport(ui, |ui, viewport| {
            let (rect, resp) =
                ui.allocate_exact_size(vec2(width, total_h), Sense::click_and_drag());

            if let Some(pos) = view.scroll_to.take() {
                let b = pos.min(m.len - 1) / m.bpl;

                let target = Rect::from_min_size(
                    Pos2::new(rect.min.x, rect.min.y + b as f32 * m.block_h),
                    vec2(width, m.block_h),
                );

                ui.scroll_to_rect(target, None);
                ui.ctx().request_repaint();
            }

            if resp.hovered() {
                ui.ctx().set_cursor_icon(egui::CursorIcon::Text);
            }

            if let Some(pos) = resp.interact_pointer_pos() {
                let (base, lane) = m.hit(rect.min, pos);

                if resp.drag_started() {
                    view.anchor = Some(base);
                    view.head = base;
                    view.caret = None;
                } else if resp.dragged() {
                    view.head = base;
                } else if resp.clicked() {
                    let feat = lane.and_then(|l| {
                        seq.features
                            .iter()
                            .enumerate()
                            .find(|(i, f)| {
                                view.lanes[*i] == l && f.ranges.iter().any(|r| r.contains(&base))
                            })
                            .map(|(_, f)| f)
                    });

                    match feat {
                        Some(f) => {
                            view.anchor = Some(f.start());
                            view.head = f.end().saturating_sub(1).max(f.start());
                            view.caret = None;
                        }
                        None => {
                            view.anchor = None;
                            view.caret = Some(m.boundary(rect.min, pos));
                        }
                    }
                }
            }

            if let Some(h) = resp.hover_pos() {
                let (base, lane) = m.hit(rect.min, h);

                if let Some(l) = lane {
                    let hovered = seq.features.iter().enumerate().find(|(i, f)| {
                        view.lanes[*i] == l && f.ranges.iter().any(|r| r.contains(&base))
                    });

                    if let Some((_, f)) = hovered {
                        let _ = resp.clone().on_hover_text(feature_tip(f));
                    }
                }
            }

            // Clic derecho: menú contextual.
            if resp.secondary_clicked() {
                if let Some(h) = resp.interact_pointer_pos().or(resp.hover_pos()) {
                    let (base, lane) = m.hit(rect.min, h);

                    let on_feature = lane.and_then(|l| {
                        seq.features
                            .iter()
                            .enumerate()
                            .find(|(i, f)| {
                                view.lanes[*i] == l && f.ranges.iter().any(|r| r.contains(&base))
                            })
                            .map(|(_, f)| f)
                    });

                    if let Some(f) = on_feature {
                        view.feature_ui.open_menu(f, h);
                    } else {
                        // Si hay selección bajo el cursor, abre el menú contextual existente.
                        if let Some((lo, hi)) = view.selection() {
                            if (lo..=hi).contains(&base) {
                                view.feature_ui
                                    .open_menu(&feature_menu::selection_feature(lo, hi), h);
                            }
                        }
                    }
                }
            }

            let painter = ui.painter();
            let text_left = rect.min.x + m.gutter;
            let sel = view.selection();
            let weak = ui.visuals().weak_text_color();
            let text_color = ui.visuals().text_color();
            let sel_bg = ui.visuals().selection.bg_fill;
            let hit_bg = Color32::from_rgba_unmultiplied(255, 200, 0, 70);

            let first = (viewport.min.y / m.block_h).floor().max(0.0) as usize;
            let last = ((viewport.max.y / m.block_h).ceil() as usize).min(m.n_blocks());

            for b in first..last {
                let bs = b * m.bpl;
                let be = (bs + m.bpl).min(m.len);
                let top = rect.min.y + b as f32 * m.block_h;
                let y_seq = top + m.sequence_top();

                let block = SequenceBlock {
                    start: bs,
                    end: be,
                    left: text_left,
                    top: y_seq,
                    cell_width: m.cw,
                    row_height: m.row_h,
                };

                draw_ruler(painter, &block, top, m.ruler_h, &small, weak);

                for (s, e) in marks.overlapping(bs, be) {
                    let (s, e) = (s.max(bs), e.min(be));

                    if s >= e {
                        continue;
                    }

                    painter.rect_filled(
                        Rect::from_min_max(
                            Pos2::new(m.x_of(text_left, s - bs), y_seq),
                            Pos2::new(
                                m.x_end(text_left, e - bs),
                                y_seq + m.n_rows as f32 * m.row_h,
                            ),
                        ),
                        egui::CornerRadius::ZERO,
                        hit_bg,
                    );
                }

                if let Some((lo, hi)) = sel {
                    let s = lo.max(bs);
                    let e = (hi + 1).min(be);

                    if s < e {
                        painter.rect_filled(
                            Rect::from_min_max(
                                Pos2::new(m.x_of(text_left, s - bs), y_seq),
                                Pos2::new(
                                    m.x_end(text_left, e - bs),
                                    y_seq + m.n_rows as f32 * m.row_h,
                                ),
                            ),
                            egui::CornerRadius::ZERO,
                            sel_bg,
                        );
                    }
                }

                if let Some(c) = view.caret {
                    if (c >= bs && c < be) || (be == m.len && c == be) {
                        let x = if c < be {
                            m.x_of(text_left, c - bs)
                        } else {
                            m.x_end(text_left, c - bs)
                        };

                        painter.line_segment(
                            [
                                Pos2::new(x, y_seq),
                                Pos2::new(x, y_seq + m.n_rows as f32 * m.row_h),
                            ],
                            Stroke::new(1.5, text_color),
                        );
                    }
                }

                painter.text(
                    Pos2::new(rect.min.x + m.gutter - m.cw, y_seq),
                    Align2::RIGHT_TOP,
                    (bs + 1).to_string(),
                    small.clone(),
                    weak,
                );

                draw_strands(painter, seq, &block, &font, text_color, weak);

                if enz_on {
                    let x_at = |c: usize| {
                        if c == bs {
                            text_left
                        } else {
                            m.x_end(text_left, c - bs)
                        }
                    };

                    let hi_bound = if be == m.len { m.len + 1 } else { be };
                    let lo = top_cuts.partition_point(|c| c.0 < bs);
                    let hi = top_cuts.partition_point(|c| c.0 < hi_bound);
                    let mut row_end = [f32::MIN; 2];

                    for &(c, enz) in &top_cuts[lo..hi] {
                        let label = format!(
                            "{} ({})",
                            enzymes[enz].name,
                            if c == 0 { seq.len() } else { c },
                        );

                        let x = x_at(c);
                        let w = label.chars().count() as f32 * small_cw + 6.0;
                        let mut y_start = y_seq;
                        let slot = (0..2).find(|&r| x >= row_end[r]);

                        if let Some(r) = slot {
                            row_end[r] = x + w;
                            let y = top + m.ruler_h + r as f32 * enz_row_h;

                            painter.text(
                                Pos2::new(x + 2.0, y),
                                Align2::LEFT_TOP,
                                label,
                                small.clone(),
                                tick_color,
                            );

                            y_start = y + 2.0;
                        }

                        if m.forward_h > 0.0 {
                            // Mantener la marca sobre la hebra,
                            // sin atravesar los carriles de primers.
                            painter.line_segment(
                                [Pos2::new(x, y_seq), Pos2::new(x, y_seq + m.row_h)],
                                Stroke::new(1.5, tick_color),
                            );
                        } else {
                            painter.line_segment(
                                [Pos2::new(x, y_start), Pos2::new(x, y_seq + m.row_h)],
                                Stroke::new(1.5, tick_color),
                            );
                        }
                    }

                    if double {
                        let lo = bottom_cuts.partition_point(|&c| c < bs);
                        let hi = bottom_cuts.partition_point(|&c| c < hi_bound);

                        for &c in &bottom_cuts[lo..hi] {
                            let x = x_at(c);

                            painter.line_segment(
                                [
                                    Pos2::new(x, y_seq + m.row_h),
                                    Pos2::new(x, y_seq + 2.0 * m.row_h),
                                ],
                                Stroke::new(1.5, tick_color),
                            );
                        }
                    }
                }

                draw_features(
                    painter,
                    seq,
                    &block,
                    &view.lanes,
                    top + m.lanes_top(),
                    m.lane_h,
                    &small,
                );

                let primer_fragments = draw_primers(
                    painter,
                    &primer_marks,
                    &block,
                    m.len,
                    top + m.forward_top(),
                    top + m.reverse_top(),
                    primer_lane_h,
                    &font,
                    &small,
                );

                for fragment in primer_fragments {
                    let mark = &primer_marks[fragment.mark_index];
                    let wraps = mark.site.wraps_origin(m.len);

                    let response = ui.interact(
                        fragment.rect,
                        ui.make_persistent_id((
                            "sequence_primer",
                            b,
                            fragment.mark_index,
                            fragment.part_index,
                        )),
                        Sense::click(),
                    );

                    if response.clicked() {
                        view.caret = None;

                        if wraps {
                            // La selección editable actual solo admite
                            // intervalos continuos: no seleccionar
                            // por error la región central.
                            view.anchor = None;
                            view.scroll_to = Some(mark.site.start);
                        } else {
                            view.anchor = Some(mark.site.start);
                            view.head = mark.site.last_base(m.len);
                        }

                        ui.ctx().request_repaint();
                    }

                    let action = if wraps {
                        "\nClic para ir al inicio del sitio. \
                         La selección circular aún no está habilitada."
                    } else {
                        "\nClic para seleccionar el sitio."
                    };

                    let _ = response.on_hover_text(format!(
                        "{}{}",
                        primer_tooltip(mark, m.len),
                        action,
                    ));
                }
            }
        });

    cmd
}
