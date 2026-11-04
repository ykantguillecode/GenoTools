//! Pestaña Sequence: bases, restricción, features y sitios de unión de primers.

use eframe::egui::{
    self, vec2, Align2, Color32, FontId, Pos2, Rect, Sense, Shape, Stroke,
};

use crate::analysis::anneal;
use crate::analysis::codons::{codon_marks, codon_skip, translation_of};
use crate::analysis::iupac::complement;
use crate::analysis::layout::HIDDEN;
use crate::feature_menu;
use crate::model::{SeqKind, Sequence, Strand};
use crate::restriction::ENZYMES;
use crate::search::Marks;
use crate::ui::colors::display_color;
use crate::ui::edit_input::{self, EditCmd};
use crate::ui::feature_draw::feature_tip;
use crate::ui::seqview::{SeqViewState, TOP_PAD};

// ---------- Primers ----------

struct PrimerMark {
    name: String,
    tail: String,
    binding: String,
    site: anneal::BindingSite,
    ranges: Vec<(usize, usize)>,
    lane: usize,
}

fn primer_marks(seq: &Sequence, view: &SeqViewState) -> (Vec<PrimerMark>, usize) {
    let mut marks = Vec::new();
    let mut occupied: Vec<Vec<(usize, usize)>> = Vec::new();

    for primer in &view.primers.items {
        let binding = primer.binding_region();

        for site in anneal::find_exact(seq, binding) {
            let end = site.start + site.len;

            let ranges = if end > seq.len() {
                vec![(site.start, seq.len()), (0, end - seq.len())]
            } else {
                vec![(site.start, end)]
            };

            let free = occupied.iter().position(|lane| {
                ranges.iter().all(|&(s, e)| {
                    lane.iter().all(|&(os, oe)| e <= os || s >= oe)
                })
            });

            let lane = match free {
                Some(lane) => lane,
                None => {
                    occupied.push(Vec::new());
                    occupied.len() - 1
                }
            };

            occupied[lane].extend(ranges.iter().copied());

            marks.push(PrimerMark {
                name: primer.name.clone(),
                tail: primer.tail().to_owned(),
                binding: binding.to_owned(),
                site,
                ranges,
                lane,
            });
        }
    }

    (marks, occupied.len())
}


// ---------- Geometría ----------

struct Metrics {
    cw: f32,
    row_h: f32,
    lane_h: f32,
    block_h: f32,
    gutter: f32,
    enz_h: f32,
    bpl: usize,
    n_rows: usize,
    n_lanes: usize,
    len: usize,
}

impl Metrics {
    fn n_blocks(&self) -> usize {
        self.len.div_ceil(self.bpl)
    }

    fn lanes_top(&self) -> f32 {
        self.enz_h + self.n_rows as f32 * self.row_h + 2.0
    }

    fn primers_top(&self) -> f32 {
        self.lanes_top() + self.n_lanes as f32 * self.lane_h + 4.0
    }

    fn x_of(&self, left: f32, i: usize) -> f32 {
        left + (i + i / 10) as f32 * self.cw
    }

    fn x_end(&self, left: f32, e: usize) -> f32 {
        self.x_of(left, e - 1) + self.cw
    }

    fn hit(&self, origin: Pos2, pos: Pos2) -> (usize, Option<usize>) {
        let rel = pos - origin;
        let b = ((rel.y.max(0.0) / self.block_h) as usize)
            .min(self.n_blocks() - 1);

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
        let b = ((rel.y.max(0.0) / self.block_h) as usize)
            .min(self.n_blocks() - 1);

        let ux = ((rel.x - self.gutter) / self.cw).max(0.0);
        let g = (ux / 11.0).floor();
        let within = (ux - g * 11.0).min(10.0);
        let col = (g * 10.0 + within).round() as usize;

        (b * self.bpl + col.min(self.bpl)).min(self.len)
    }
}

fn grouped(chars: impl Iterator<Item = char>) -> String {
    let mut s = String::new();

    for (i, c) in chars.enumerate() {
        if i > 0 && i % 10 == 0 {
            s.push(' ');
        }
        s.push(c);
    }

    s
}

fn arrow_points(rect: Rect, left_tip: bool, right_tip: bool) -> Vec<Pos2> {
    let x0 = rect.left();
    let x1 = rect.right();
    let y0 = rect.top();
    let y1 = rect.bottom();
    let ym = rect.center().y;
    let tip = (rect.height() / 2.0).min(rect.width());

    if right_tip {
        vec![
            Pos2::new(x0, y0),
            Pos2::new(x1 - tip, y0),
            Pos2::new(x1, ym),
            Pos2::new(x1 - tip, y1),
            Pos2::new(x0, y1),
        ]
    } else if left_tip {
        vec![
            Pos2::new(x0 + tip, y0),
            Pos2::new(x1, y0),
            Pos2::new(x1, y1),
            Pos2::new(x0 + tip, y1),
            Pos2::new(x0, ym),
        ]
    } else {
        vec![
            Pos2::new(x0, y0),
            Pos2::new(x1, y0),
            Pos2::new(x1, y1),
            Pos2::new(x0, y1),
        ]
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

    let probe = ui.painter().layout_no_wrap(
        "0000000000".to_owned(),
        font.clone(),
        Color32::WHITE,
    );

    let cw = probe.size().x / 10.0;
    let row_h = probe.size().y;

    let probe_small = ui.painter().layout_no_wrap(
        "0000000000".to_owned(),
        small.clone(),
        Color32::WHITE,
    );

    let small_cw = probe_small.size().x / 10.0;
    let double = seq.kind != SeqKind::Protein;
    let n_rows = if double { 2 } else { 1 };
    let lane_h = (row_h * 0.95).ceil();
    let gutter = (seq.len().to_string().len() + 2) as f32 * cw;
    let width = ui.available_width();

    let groups = (((width - gutter - cw) / cw + 1.0) / 11.0)
        .floor()
        .max(1.0) as usize;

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
    let enz_h = if enz_on {
        2.0 * enz_row_h + 2.0
    } else {
        0.0
    };

    let (primer_marks, primer_lanes) = primer_marks(seq, view);

    let primer_h = if primer_lanes > 0 {
        4.0 + primer_lanes as f32 * lane_h
    } else {
        0.0
    };

    let m = Metrics {
        cw,
        row_h,
        lane_h,
        block_h: enz_h
            + n_rows as f32 * row_h
            + 2.0
            + view.n_lanes as f32 * lane_h
            + primer_h
            + 14.0,
        gutter,
        enz_h,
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
                                view.lanes[*i] == l
                                    && f.ranges.iter().any(|r| r.contains(&base))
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
                        view.lanes[*i] == l
                            && f.ranges.iter().any(|r| r.contains(&base))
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
                                view.lanes[*i] == l
                                    && f.ranges.iter().any(|r| r.contains(&base))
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
            let rna = seq.kind == SeqKind::Rna;
            let hit_bg = Color32::from_rgba_unmultiplied(255, 200, 0, 70);

            let first = (viewport.min.y / m.block_h).floor().max(0.0) as usize;
            let last =
                ((viewport.max.y / m.block_h).ceil() as usize).min(m.n_blocks());

            for b in first..last {
                let bs = b * m.bpl;
                let be = (bs + m.bpl).min(m.len);
                let top = rect.min.y + b as f32 * m.block_h;
                let y_seq = top + m.enz_h;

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

                let slice = &seq.residues[bs..be];

                painter.text(
                    Pos2::new(text_left, y_seq),
                    Align2::LEFT_TOP,
                    grouped(slice.chars()),
                    font.clone(),
                    text_color,
                );

                if double {
                    painter.text(
                        Pos2::new(text_left, y_seq + m.row_h),
                        Align2::LEFT_TOP,
                        grouped(slice.chars().map(|c| complement(c, rna))),
                        font.clone(),
                        weak,
                    );
                }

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
                            let y = top + r as f32 * enz_row_h;

                            painter.text(
                                Pos2::new(x + 2.0, y),
                                Align2::LEFT_TOP,
                                label,
                                small.clone(),
                                tick_color,
                            );

                            y_start = y + 2.0;
                        }

                        painter.line_segment(
                            [Pos2::new(x, y_start), Pos2::new(x, y_seq + m.row_h)],
                            Stroke::new(1.5, tick_color),
                        );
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

                for (i, f) in seq.features.iter().enumerate() {
                    let lane = view.lanes[i];

                    if lane == HIDDEN || f.end() <= bs || f.start() >= be {
                        continue;
                    }

                    let y0 = top + m.lanes_top() + lane as f32 * m.lane_h + 1.0;
                    let y1 = y0 + m.lane_h - 2.0;
                    let ym = (y0 + y1) / 2.0;
                    let color = display_color(f);
                    let prot = translation_of(f);

                    for r in &f.ranges {
                        let s = r.start.max(bs);
                        let e = r.end.min(be);

                        if s >= e {
                            continue;
                        }

                        let x0 = m.x_of(text_left, s - bs);
                        let x1 = m.x_end(text_left, e - bs);
                        let feature_rect = Rect::from_min_max(
                            Pos2::new(x0, y0),
                            Pos2::new(x1, y1),
                        );

                        let left_tip =
                            f.strand == Strand::Reverse && s == f.start();
                        let right_tip =
                            f.strand == Strand::Forward && e == f.end();

                        painter.add(Shape::convex_polygon(
                            arrow_points(feature_rect, left_tip, right_tip),
                            color,
                            Stroke::NONE,
                        ));

                        let label = painter.layout_no_wrap(
                            f.name.clone(),
                            small.clone(),
                            Color32::BLACK,
                        );

                        let tip = ((y1 - y0) / 2.0).min(x1 - x0);

                        if prot.is_none() && label.size().x + 6.0 < (x1 - x0) - tip {
                            painter.text(
                                Pos2::new(x0 + 3.0, ym),
                                Align2::LEFT_CENTER,
                                &f.name,
                                small.clone(),
                                Color32::from_black_alpha(220),
                            );
                        }
                    }

                    if let Some(p) = prot {
                        let ink = Color32::from_black_alpha(230);

                        for (pos, k) in codon_marks(f, bs, be, codon_skip(f)) {
                            let cx = m.x_of(text_left, pos - bs) + m.cw / 2.0;

                            match p.as_bytes().get(k) {
                                Some(&a) => {
                                    painter.text(
                                        Pos2::new(cx, ym),
                                        Align2::CENTER_CENTER,
                                        (a as char).to_string(),
                                        small.clone(),
                                        ink,
                                    );
                                }
                                None if k == p.len() => {
                                    let r = Rect::from_center_size(
                                        Pos2::new(cx, ym),
                                        vec2(m.cw * 1.4, (y1 - y0) - 2.0),
                                    );

                                    painter.rect_filled(
                                        r,
                                        egui::CornerRadius::same(2),
                                        Color32::from_rgb(214, 56, 50),
                                    );

                                    painter.text(
                                        r.center(),
                                        Align2::CENTER_CENTER,
                                        "*",
                                        small.clone(),
                                        Color32::WHITE,
                                    );
                                }
                                None => {}
                            }
                        }
                    }
                }

                // Primers.
                for (mark_idx, mark) in primer_marks.iter().enumerate() {
                    let forward = mark.site.direction == Strand::Forward;
                    let color = if forward {
                        Color32::from_rgb(85, 180, 235)
                    } else {
                        Color32::from_rgb(225, 145, 205)
                    };

                    let y0 =
                        top + m.primers_top() + mark.lane as f32 * m.lane_h + 1.0;
                    let y1 = y0 + m.lane_h - 2.0;

                    let last_base = mark.site.last_base(m.len);

                    for (part_idx, &(rs, re)) in mark.ranges.iter().enumerate() {
                        let s = rs.max(bs);
                        let e = re.min(be);

                        if s >= e {
                            continue;
                        }

                        let x0 = m.x_of(text_left, s - bs);
                        let x1 = m.x_end(text_left, e - bs);

                        let primer_rect = Rect::from_min_max(
                            Pos2::new(x0, y0),
                            Pos2::new(x1, y1),
                        );

                        let left_tip = !forward && s == mark.site.start;
                        let right_tip = forward && e - 1 == last_base;

                        painter.add(Shape::convex_polygon(
                            arrow_points(primer_rect, left_tip, right_tip),
                            color,
                            Stroke::NONE,
                        ));

                        let inset = (primer_rect.height() / 2.0)
                            .min(primer_rect.width() / 3.0);

                        let label_rect = Rect::from_min_max(
                            Pos2::new(x0 + inset, y0),
                            Pos2::new(x1 - inset, y1),
                        );

                        if label_rect.width() > 4.0 {
                            painter
                                .with_clip_rect(
                                    painter.clip_rect().intersect(label_rect),
                                )
                                .text(
                                    Pos2::new(
                                        label_rect.left(),
                                        label_rect.center().y,
                                    ),
                                    Align2::LEFT_CENTER,
                                    &mark.name,
                                    small.clone(),
                                    Color32::BLACK,
                                );
                        }

                        let direction = if forward { "→" } else { "←" };
                        let wrap = if mark.site.wraps_origin(m.len) {
                            "\nCruza el origen circular"
                        } else {
                            ""
                        };

                        let primer_resp = ui.interact(
                            primer_rect,
                            ui.make_persistent_id((
                                "sequence_primer",
                                b,
                                mark_idx,
                                part_idx,
                            )),
                            Sense::click(),
                        );

                        // Clic izquierdo: seleccionar el sitio de unión.
                        if primer_resp.clicked() {
                            view.anchor = Some(mark.site.start);
                            view.head = last_base;
                            view.caret = None;
                        }

                        let _ = primer_resp.on_hover_text(format!(
                            "{} {}\nCola 5′: {}\nRegión de unión: 5′-{}-3′\nSitio: {}..{} ({} nt){}\nClic para seleccionar el sitio.",
                            mark.name,
                            direction,
                            if mark.tail.is_empty() {
                                "—".to_owned()
                            } else {
                                mark.tail.clone()
                            },
                            mark.binding,
                            mark.site.start + 1,
                            last_base + 1,
                            mark.site.len,
                            wrap,
                        ));
                    }
                }
            }
        });

    cmd
}