use eframe::egui::{self, Align2, Color32, FontId, Pos2, Rect, Sense, Shape, Stroke, vec2};

use crate::digest_ui;
use crate::model::{SeqKind, Sequence, Strand};
use crate::restriction::{Digest, ENZYMES};

const MAX_LANES: usize = 8;
const HIDDEN: usize = usize::MAX;
const AUTO_DIGEST_LIMIT: usize = 1_000_000;

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum EnzymeFilter {
    Off,
    Unique6,
    Unique,
    UniqueDual,
    All,
}

impl EnzymeFilter {
    const MODES: [EnzymeFilter; 5] = [
        EnzymeFilter::Off,
        EnzymeFilter::Unique6,
        EnzymeFilter::Unique,
        EnzymeFilter::UniqueDual,
        EnzymeFilter::All,
    ];

    fn label(self) -> &'static str {
        match self {
            EnzymeFilter::Off => "None",
            EnzymeFilter::Unique6 => "Unique 6+ cutters",
            EnzymeFilter::Unique => "Unique cutters",
            EnzymeFilter::UniqueDual => "Unique & dual cutters",
            EnzymeFilter::All => "All cutters",
        }
    }

    fn accepts(self, count: usize, specific_len: usize) -> bool {
        match self {
            EnzymeFilter::Off => false,
            EnzymeFilter::Unique6 => count == 1 && specific_len >= 6,
            EnzymeFilter::Unique => count == 1,
            EnzymeFilter::UniqueDual => count == 1 || count == 2,
            EnzymeFilter::All => count >= 1,
        }
    }
}

pub struct Document {
    pub seq: Sequence,
    pub view: SeqViewState,
}

impl Document {
    pub fn new(mut seq: Sequence) -> Self {
        let digest = if seq.len() <= AUTO_DIGEST_LIMIT {
            Digest::analyse(&seq)
        } else {
            seq.warnings
                .push("Secuencia muy larga: análisis de restricción desactivado".into());
            Digest::default()
        };
        let view = SeqViewState::new(&seq, digest);
        Self { seq, view }
    }
}

pub struct SeqViewState {
    pub(crate) anchor: Option<usize>,
    pub(crate) head: usize,
    lanes: Vec<usize>,
    n_lanes: usize,
    pub(crate) digest: Digest,
    pub(crate) filter: EnzymeFilter,
    pub(crate) selected: Vec<usize>, // índices de enzimas elegidos para la digestión
}

impl SeqViewState {
    fn new(seq: &Sequence, digest: Digest) -> Self {
        let mut order: Vec<usize> = (0..seq.features.len())
            .filter(|&i| seq.features[i].kind != "source")
            .collect();
        order.sort_by_key(|&i| {
            (seq.features[i].start(), std::cmp::Reverse(seq.features[i].end()))
        });

        let mut lanes = vec![HIDDEN; seq.features.len()];
        let mut lane_ends: Vec<usize> = Vec::new();
        for i in order {
            let f = &seq.features[i];
            match lane_ends.iter().position(|&end| end <= f.start()) {
                Some(l) => {
                    lane_ends[l] = f.end();
                    lanes[i] = l;
                }
                None if lane_ends.len() < MAX_LANES => {
                    lanes[i] = lane_ends.len();
                    lane_ends.push(f.end());
                }
                None => {}
            }
        }
        Self {
            anchor: None,
            head: 0,
            lanes,
            n_lanes: lane_ends.len(),
            digest,
            filter: EnzymeFilter::Unique6,
            selected: Vec::new(),
        }
    }

    fn selection(&self) -> Option<(usize, usize)> {
        self.anchor.map(|a| (a.min(self.head), a.max(self.head)))
    }
}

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

    fn x_of(&self, left: f32, i: usize) -> f32 {
        left + (i + i / 10) as f32 * self.cw
    }

    fn x_end(&self, left: f32, e: usize) -> f32 {
        self.x_of(left, e - 1) + self.cw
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
}

pub fn show(ui: &mut egui::Ui, doc: &mut Document) {
    let Document { seq, view } = doc;

    header(ui, seq, view);

    if seq.is_empty() {
        ui.add_space(20.0);
        ui.weak("Secuencia vacía (la edición llegará más adelante).");
        return;
    }

    let (copy, select_all, esc) = ui.input(|i| {
        (
            i.events.iter().any(|e| matches!(e, egui::Event::Copy)),
            i.modifiers.command && i.key_pressed(egui::Key::A),
            i.key_pressed(egui::Key::Escape),
        )
    });
    if select_all {
        view.anchor = Some(0);
        view.head = seq.len() - 1;
    }
    if esc {
        view.anchor = None;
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
    let probe_small = ui
        .painter()
        .layout_no_wrap("0000000000".to_owned(), small.clone(), Color32::WHITE);
    let small_cw = probe_small.size().x / 10.0;

    let double = seq.kind != SeqKind::Protein;
    let n_rows = if double { 2 } else { 1 };
    let lane_h = (row_h * 0.95).ceil();
    let gutter = (seq.len().to_string().len() + 2) as f32 * cw;
    let width = ui.available_width();
    let groups = (((width - gutter - cw) / cw + 1.0) / 11.0).floor().max(1.0) as usize;

    // Cortes visibles: los del filtro y siempre los de los enzimas elegidos para digerir.
    let enzymes = &*ENZYMES;
    let mut top_cuts: Vec<(usize, String)> = Vec::new();
    let mut bottom_cuts: Vec<usize> = Vec::new();
    for s in &view.digest.sites {
        let e = &enzymes[s.enzyme];
        let shown = view.filter.accepts(view.digest.counts[s.enzyme], e.specific_len())
            || view.selected.contains(&s.enzyme);
        if !shown {
            continue;
        }
        let pos = if s.top_cut == 0 { seq.len() } else { s.top_cut };
        top_cuts.push((s.top_cut, format!("{} ({})", e.name, pos)));
        bottom_cuts.push(s.bottom_cut);
    }
    top_cuts.sort_by_key(|c| c.0);
    bottom_cuts.sort_unstable();

    let enz_on = !top_cuts.is_empty();
    let enz_row_h = (row_h * 0.85).ceil();
    let enz_h = if enz_on { 2.0 * enz_row_h + 2.0 } else { 0.0 };

    let m = Metrics {
        cw,
        row_h,
        lane_h,
        block_h: enz_h + n_rows as f32 * row_h + 2.0 + view.n_lanes as f32 * lane_h + 14.0,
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

            if resp.hovered() {
                ui.ctx().set_cursor_icon(egui::CursorIcon::Text);
            }

            if let Some(pos) = resp.interact_pointer_pos() {
                let (base, lane) = m.hit(rect.min, pos);
                if resp.drag_started() {
                    view.anchor = Some(base);
                    view.head = base;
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
                        }
                        None => {
                            view.anchor = Some(base);
                            view.head = base;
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

            let first = (viewport.min.y / m.block_h).floor().max(0.0) as usize;
            let last = ((viewport.max.y / m.block_h).ceil() as usize).min(m.n_blocks());

            for b in first..last {
                let bs = b * m.bpl;
                let be = (bs + m.bpl).min(m.len);
                let top = rect.min.y + b as f32 * m.block_h;
                let y_seq = top + m.enz_h;

                if let Some((lo, hi)) = sel {
                    let s = lo.max(bs);
                    let e = (hi + 1).min(be);
                    if s < e {
                        let r = Rect::from_min_max(
                            Pos2::new(m.x_of(text_left, s - bs), y_seq),
                            Pos2::new(
                                m.x_end(text_left, e - bs),
                                y_seq + m.n_rows as f32 * m.row_h,
                            ),
                        );
                        painter.rect_filled(r, egui::CornerRadius::ZERO, sel_bg);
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
                        if c == bs { text_left } else { m.x_end(text_left, c - bs) }
                    };
                    let hi_bound = if be == m.len { m.len + 1 } else { be };

                    let lo = top_cuts.partition_point(|c| c.0 < bs);
                    let hi = top_cuts.partition_point(|c| c.0 < hi_bound);
                    let mut row_end = [f32::MIN; 2];
                    for (c, label) in &top_cuts[lo..hi] {
                        let x = x_at(*c);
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
                    let color = feature_color(&f.kind);

                    for r in &f.ranges {
                        let s = r.start.max(bs);
                        let e = r.end.min(be);
                        if s >= e {
                            continue;
                        }
                        let x0 = m.x_of(text_left, s - bs);
                        let x1 = m.x_end(text_left, e - bs);
                        let tip = ((y1 - y0) / 2.0).min(x1 - x0);
                        let p = Pos2::new;

                        let pts = match f.strand {
                            Strand::Forward if e == f.end() => vec![
                                p(x0, y0), p(x1 - tip, y0), p(x1, ym), p(x1 - tip, y1), p(x0, y1),
                            ],
                            Strand::Reverse if s == f.start() => vec![
                                p(x0 + tip, y0), p(x1, y0), p(x1, y1), p(x0 + tip, y1), p(x0, ym),
                            ],
                            _ => vec![p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)],
                        };
                        painter.add(Shape::convex_polygon(pts, color, Stroke::NONE));

                        let label =
                            painter.layout_no_wrap(f.name.clone(), small.clone(), Color32::BLACK);
                        if label.size().x + 6.0 < (x1 - x0) - tip {
                            painter.text(
                                Pos2::new(x0 + 3.0, ym),
                                Align2::LEFT_CENTER,
                                &f.name,
                                small.clone(),
                                Color32::from_black_alpha(220),
                            );
                        }
                    }
                }
            }
        });
}

fn header(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState) {
    ui.add_space(8.0);
    ui.horizontal(|ui| {
        ui.heading(&seq.name);
        ui.weak(format!(
            "{} · {} · {} {}",
            seq.kind.label(),
            seq.topology.label(),
            seq.len(),
            seq.kind.unit()
        ));
    });
    if !seq.description.is_empty() {
        ui.weak(&seq.description);
    }
    for w in &seq.warnings {
        ui.colored_label(Color32::YELLOW, format!("⚠ {w}"));
    }

    if seq.kind != SeqKind::Protein && !view.digest.counts.is_empty() {
        ui.horizontal(|ui| {
            ui.label("Enzymes:");
            egui::ComboBox::from_id_salt("enz_filter")
                .selected_text(view.filter.label())
                .show_ui(ui, |ui| {
                    for mode in EnzymeFilter::MODES {
                        ui.selectable_value(&mut view.filter, mode, mode.label());
                    }
                });
            let unique = view.digest.counts.iter().filter(|&&c| c == 1).count();
            ui.weak(format!("{unique} unique cutters"));
        });
        digest_ui::restriction_table(ui, seq.len(), view);
        digest_ui::digest_panel(ui, seq, view);
    }

    match view.selection() {
        Some((lo, hi)) => {
            let n = hi - lo + 1;
            let mut text = format!("Selection: {}..{} ({} {})", lo + 1, hi + 1, n, seq.kind.unit());
            if seq.kind != SeqKind::Protein {
                let gc = seq.residues.as_bytes()[lo..=hi]
                    .iter()
                    .filter(|&&c| c == b'G' || c == b'C')
                    .count();
                text.push_str(&format!(" · GC {:.1}%", gc as f32 * 100.0 / n as f32));
            }
            ui.label(text);
        }
        None => {
            ui.weak("Clic o arrastra para seleccionar · Ctrl+A todo · Ctrl+C copiar · Esc quitar");
        }
    }
    ui.separator();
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

fn complement(base: char, rna: bool) -> char {
    match base {
        'A' => {
            if rna { 'U' } else { 'T' }
        }
        'T' | 'U' => 'A',
        'C' => 'G',
        'G' => 'C',
        'R' => 'Y',
        'Y' => 'R',
        'K' => 'M',
        'M' => 'K',
        'B' => 'V',
        'V' => 'B',
        'D' => 'H',
        'H' => 'D',
        c => c,
    }
}

fn feature_color(kind: &str) -> Color32 {
    match kind {
        "CDS" => Color32::from_rgb(120, 190, 120),
        "gene" => Color32::from_rgb(140, 170, 220),
        "promoter" => Color32::from_rgb(240, 170, 80),
        "terminator" => Color32::from_rgb(220, 110, 110),
        "rep_origin" => Color32::from_rgb(170, 140, 210),
        "primer_bind" => Color32::from_rgb(110, 200, 200),
        "misc_feature" => Color32::from_rgb(190, 190, 190),
        _ => {
            const P: [(u8, u8, u8); 5] = [
                (200, 160, 120),
                (150, 200, 170),
                (210, 150, 190),
                (170, 180, 120),
                (140, 190, 220),
            ];
            let h = kind
                .bytes()
                .fold(7u32, |a, b| a.wrapping_mul(31).wrapping_add(b as u32));
            let (r, g, b) = P[(h % 5) as usize];
            Color32::from_rgb(r, g, b)
        }
    }
}