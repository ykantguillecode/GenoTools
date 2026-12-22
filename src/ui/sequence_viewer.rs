//! Geometría y dibujo compartidos del visor de secuencias.

use eframe::egui::text::LayoutJob;
use eframe::egui::{Align2, Color32, FontId, Painter, Pos2, Rect, Shape, Stroke, TextFormat};

use crate::analysis::anneal::{BindingSite, Mismatch};
use crate::analysis::codons::translation_of;
use crate::analysis::genetic_code::GeneticCode;
use crate::analysis::iupac::complement;
use crate::analysis::layout::HIDDEN;
use crate::analysis::translate::frame_letters;
use crate::model::{SeqKind, Sequence, Strand, Topology};
use crate::ui::colors::display_color;
use crate::ui::feature_draw::{CodonStyle, draw_codon_letters, draw_insertion};

pub(crate) const GROUP_SIZE: usize = 10;

/// Geometría de la vista de secuencia, calculada en cada fotograma por `sequence_page::show`.
#[derive(Clone)]
pub struct Metrics {
    pub cw: f32,
    pub row_h: f32,
    pub lane_h: f32,
    pub block_h: f32,
    pub gutter: f32,
    pub ruler_h: f32,
    /// Height of the enzyme label lane, only in the rows listed in `enz_blocks`.
    pub enz_h: f32,
    pub enz_blocks: Vec<usize>,
    pub bpl: usize,
    pub n_rows: usize,
    pub n_lanes: usize,
    pub len: usize,
    pub forward_h: f32,
    pub reverse_h: f32,
    /// Height of chromatogram track (0 if not shown).
    pub chromatogram_h: f32,
    /// Marcos de lectura bajo la secuencia (vacío si no se muestran).
    pub frames: Vec<i8>,
    pub frames_h: f32,
}

impl Metrics {
    /// Completa `block_h` (la altura de un bloque sin la línea de enzimas) a partir del resto
    /// de campos. El orden de las sumas de floats no se toca: los snapshots dependen de él.
    pub fn finish(mut self) -> Self {
        self.block_h = self.ruler_h
            + self.chromatogram_h
            + self.forward_h
            + self.n_rows as f32 * self.row_h
            + 4.0
            + self.frames_h
            + self.reverse_h
            + 2.0
            + self.n_lanes as f32 * self.lane_h
            + 14.0;
        self
    }

    pub fn n_blocks(&self) -> usize {
        self.len.div_ceil(self.bpl)
    }

    /// Y of a block from the top of the view.
    pub fn block_top(&self, block: usize) -> f64 {
        let lanes_above = self.enz_blocks.partition_point(|&other| other < block);

        block as f64 * self.block_h as f64 + lanes_above as f64 * self.enz_h as f64
    }

    pub fn block_height(&self, block: usize) -> f32 {
        (self.block_top(block + 1) - self.block_top(block)) as f32
    }

    /// Block under `y`, clamped to the sequence.
    pub fn block_at(&self, y: f64) -> usize {
        let (mut low, mut high) = (0, self.n_blocks().saturating_sub(1));

        while low < high {
            let middle = (low + high).div_ceil(2);

            if self.block_top(middle) <= y {
                low = middle;
            } else {
                high = middle - 1;
            }
        }

        low
    }

    pub fn chromatogram_top(&self, block: usize) -> f32 {
        let lane = self.enz_blocks.binary_search(&block).is_ok();

        self.ruler_h + if lane { self.enz_h } else { 0.0 }
    }

    pub fn forward_top(&self, block: usize) -> f32 {
        self.chromatogram_top(block) + self.chromatogram_h
    }

    pub fn sequence_top(&self, block: usize) -> f32 {
        self.forward_top(block) + self.forward_h
    }

    pub fn frames_top(&self, block: usize) -> f32 {
        self.sequence_top(block) + self.n_rows as f32 * self.row_h + 2.0
    }

    pub fn reverse_top(&self, block: usize) -> f32 {
        // Con `frames_h == 0` el valor es el de siempre (+4.0), bit a bit.
        self.sequence_top(block) + self.n_rows as f32 * self.row_h + 4.0 + self.frames_h
    }

    pub fn lanes_top(&self, block: usize) -> f32 {
        self.reverse_top(block) + self.reverse_h + 2.0
    }

    pub fn x_of(&self, left: f32, index: usize) -> f32 {
        base_x(left, index, self.cw)
    }

    pub fn x_end(&self, left: f32, end: usize) -> f32 {
        range_right(left, end, self.cw)
    }

    pub fn hit(&self, origin: Pos2, top: f64, pos: Pos2) -> (usize, Option<usize>) {
        let relative = pos - origin;

        let relative_y = pos.y as f64 - origin.y as f64 + top;

        let block = self.block_at(relative_y);

        let local_y = (relative_y - self.block_top(block)) as f32;

        let lane = if self.n_lanes > 0 && local_y >= self.lanes_top(block) {
            let lane = ((local_y - self.lanes_top(block)) / self.lane_h) as usize;

            (lane < self.n_lanes).then_some(lane)
        } else {
            None
        };

        let unit_x = ((relative.x - self.gutter) / self.cw).max(0.0) as usize;

        let index = ((unit_x / (GROUP_SIZE + 1)) * GROUP_SIZE
            + (unit_x % (GROUP_SIZE + 1)).min(GROUP_SIZE - 1))
        .min(self.bpl - 1);

        ((block * self.bpl + index).min(self.len - 1), lane)
    }

    pub fn boundary(&self, origin: Pos2, top: f64, pos: Pos2) -> usize {
        let relative = pos - origin;

        let block = self.block_at(pos.y as f64 - origin.y as f64 + top);

        let unit_x = ((relative.x - self.gutter) / self.cw).max(0.0);

        let group = (unit_x / (GROUP_SIZE + 1) as f32).floor();

        let within = (unit_x - group * (GROUP_SIZE + 1) as f32).min(GROUP_SIZE as f32);

        let column = (group * GROUP_SIZE as f32 + within).round() as usize;

        (block * self.bpl + column.min(self.bpl)).min(self.len)
    }
}

/// Alto máximo del contenido de la barra de desplazamiento (2^22 px: el paso f32 es <= 0,25 px).
pub(crate) const SCROLL_CAP: f64 = 4_194_304.0;

/// Offset de la barra (f32, hasta `SCROLL_CAP`) para un `top` real en píxeles f64.
pub(crate) fn bar_offset(top: f64, total: f64, h: f64) -> f32 {
    if total <= h {
        return 0.0;
    }
    (top / (total - h) * (SCROLL_CAP - h)) as f32
}

/// Inversa de `bar_offset`.
pub(crate) fn bar_to_top(offset: f32, total: f64, h: f64) -> f64 {
    offset as f64 / (SCROLL_CAP - h) * (total - h)
}

/// Nuevo `top` que deja a la vista `[y, y + block_h)` moviendo lo mínimo, o centrado.
/// Un bloque más alto que la ventana muestra su inicio. Sin recortar a `0..total - h`.
pub(crate) fn reveal(top: f64, h: f64, y: f64, block_h: f64, center: bool) -> f64 {
    if center {
        y + block_h / 2.0 - h / 2.0
    } else if block_h >= h || y < top {
        y
    } else if y + block_h > top + h {
        y + block_h - h
    } else {
        top
    }
}

pub(crate) struct PrimerMark {
    pub name: String,
    pub tail: String,
    pub binding: String,
    pub color: Option<[u8; 3]>,
    pub site: BindingSite,
    pub ranges: Vec<(usize, usize)>,
    pub lane: usize,
}

/// Color personalizado o color automático según dirección.
pub(crate) fn primer_display_color(color: Option<[u8; 3]>, direction: Strand) -> Color32 {
    match color {
        Some([red, green, blue]) => Color32::from_rgb(red, green, blue),
        None => match direction {
            Strand::Forward => Color32::from_rgb(85, 180, 235),
            Strand::Reverse => Color32::from_rgb(225, 145, 205),
        },
    }
}

pub(crate) fn primer_lane_counts(marks: &[PrimerMark]) -> (usize, usize) {
    let mut forward = 0;
    let mut reverse = 0;

    for mark in marks {
        match mark.site.direction {
            Strand::Forward => forward = forward.max(mark.lane + 1),
            Strand::Reverse => reverse = reverse.max(mark.lane + 1),
        }
    }

    (forward, reverse)
}

pub(crate) fn base_x(left: f32, index: usize, cell_width: f32) -> f32 {
    left + (index + index / GROUP_SIZE) as f32 * cell_width
}

pub(crate) fn range_right(left: f32, end: usize, cell_width: f32) -> f32 {
    debug_assert!(end > 0);
    base_x(left, end - 1, cell_width) + cell_width
}

pub(crate) fn grouped(chars: impl Iterator<Item = char>) -> String {
    let mut text = String::new();

    for (index, base) in chars.enumerate() {
        if index > 0 && index % GROUP_SIZE == 0 {
            text.push(' ');
        }
        text.push(base);
    }

    text
}

pub(crate) struct SequenceBlock {
    pub start: usize,
    pub end: usize,
    pub left: f32,
    pub top: f32,
    pub cell_width: f32,
    pub row_height: f32,
}

impl SequenceBlock {
    pub fn x_of(&self, absolute: usize) -> f32 {
        base_x(self.left, absolute - self.start, self.cell_width)
    }

    pub fn x_end(&self, absolute_end: usize) -> f32 {
        range_right(self.left, absolute_end - self.start, self.cell_width)
    }

    /// x of an insertion before base `at`, if this row owns it: each site is on
    /// one row, and the end of the sequence (`len`) belongs to the last one.
    pub fn insertion_x(&self, at: usize, len: usize) -> Option<f32> {
        if at == self.start {
            Some(self.x_of(at))
        } else if at > self.start && at < self.end {
            Some((self.x_end(at) + self.x_of(at)) / 2.0)
        } else {
            (at == len && self.end == len).then(|| self.x_end(at))
        }
    }
}

/// `colors`: color por letra; con `None` se dibuja con un solo color por hebra.
pub(crate) fn draw_strands(
    painter: &Painter,
    seq: &Sequence,
    block: &SequenceBlock,
    font: &FontId,
    reference_color: Color32,
    complement_color: Color32,
    colors: Option<&dyn Fn(u8) -> Color32>,
) {
    if block.start >= block.end {
        return;
    }

    let slice = &seq.residues[block.start..block.end];

    let strand = |y: f32, text: String, color: Color32| {
        let pos = Pos2::new(block.left, y);
        let Some(colors) = colors else {
            painter.text(pos, Align2::LEFT_TOP, text, font.clone(), color);
            return;
        };
        let mut job = LayoutJob::default();
        for ch in text.chars() {
            let color = if ch.is_ascii_graphic() {
                colors(ch as u8)
            } else {
                color
            };
            job.append(
                ch.encode_utf8(&mut [0; 4]),
                0.0,
                TextFormat::simple(font.clone(), color),
            );
        }
        painter.galley(pos, painter.layout_job(job), color);
    };

    strand(block.top, grouped(slice.chars()), reference_color);

    if seq.kind != SeqKind::Protein {
        let rna = seq.kind == SeqKind::Rna;

        strand(
            block.top + block.row_height,
            grouped(slice.chars().map(|base| complement(base, rna))),
            complement_color,
        );
    }
}

/// Letras de los marcos de lectura de un bloque, una fila por marco, centradas en la base central.
#[allow(clippy::too_many_arguments)]
pub(crate) fn draw_frames(
    painter: &Painter,
    seq: &Sequence,
    block: &SequenceBlock,
    code: &GeneticCode,
    frames: &[i8],
    top: f32,
    font: &FontId,
    color_normal: Color32,
    color_stop: Color32,
) {
    if block.start >= block.end {
        return;
    }

    let circular = seq.topology == Topology::Circular;

    for (lane, &frame) in frames.iter().enumerate() {
        let y = top + lane as f32 * block.row_height;

        for (pos, letter) in
            frame_letters(&seq.residues, circular, code, frame, block.start, block.end)
        {
            let x = (block.x_of(pos) + block.x_end(pos + 1)) / 2.0;

            painter.text(
                Pos2::new(x, y),
                Align2::CENTER_TOP,
                letter,
                font.clone(),
                if letter == '*' {
                    color_stop
                } else {
                    color_normal
                },
            );
        }
    }
}

pub(crate) fn draw_features(
    painter: &Painter,
    seq: &Sequence,
    block: &SequenceBlock,
    lanes: &[usize],
    lanes_top: f32,
    lane_height: f32,
    font: &FontId,
) {
    for (index, feature) in seq.features.iter().enumerate() {
        let lane = lanes.get(index).copied().unwrap_or(HIDDEN);

        if lane == HIDDEN || feature.end() < block.start || feature.start() > block.end {
            continue;
        }

        let y0 = lanes_top + lane as f32 * lane_height + 1.0;
        let y1 = y0 + lane_height - 2.0;
        let middle_y = (y0 + y1) / 2.0;
        let color = display_color(feature);
        let translated = translation_of(feature).is_some();

        for range in &feature.ranges {
            if range.is_empty() {
                if let Some(x) = block.insertion_x(range.start, seq.len()) {
                    draw_insertion(painter, Pos2::new(x, y0), Pos2::new(x, y1), color);
                }
                continue;
            }

            let start = range.start.max(block.start);
            let end = range.end.min(block.end);

            if start >= end {
                continue;
            }

            let x0 = block.x_of(start);
            let x1 = block.x_end(end);

            let rect = Rect::from_min_max(Pos2::new(x0, y0), Pos2::new(x1, y1));

            let left_tip = feature.strand == Strand::Reverse
                && start == range.start
                && Some(range.start) == feature.head(seq.len());

            let right_tip = feature.strand == Strand::Forward
                && end == range.end
                && Some(range.end) == feature.head(seq.len());

            painter.add(Shape::convex_polygon(
                arrow_points(rect, left_tip, right_tip),
                color,
                Stroke::NONE,
            ));

            if !translated {
                let label =
                    painter.layout_no_wrap(feature.name.clone(), font.clone(), Color32::BLACK);

                let tip = ((y1 - y0) / 2.0).min(x1 - x0);

                if label.size().x + 6.0 < x1 - x0 - tip {
                    painter.text(
                        Pos2::new(x0 + 3.0, middle_y),
                        Align2::LEFT_CENTER,
                        &feature.name,
                        font.clone(),
                        Color32::from_black_alpha(220),
                    );
                }
            }
        }

        if translated {
            draw_codon_letters(
                painter,
                feature,
                block.start,
                block.end,
                CodonStyle {
                    cx_of: &|position| block.x_of(position) + block.cell_width / 2.0,
                    ym: middle_y,
                    half_h: (y1 - y0) / 2.0,
                    font,
                    cw: block.cell_width,
                },
            );
        }
    }
}

pub(crate) fn arrow_points(rect: Rect, left_tip: bool, right_tip: bool) -> Vec<Pos2> {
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

fn ruler_positions(start: usize, end: usize) -> impl Iterator<Item = usize> {
    (start..end).step_by(GROUP_SIZE)
}

pub(crate) fn draw_ruler(
    painter: &Painter,
    block: &SequenceBlock,
    top: f32,
    height: f32,
    font: &FontId,
    color: Color32,
) {
    if block.start >= block.end {
        return;
    }

    let baseline = top + height - 4.0;

    painter.line_segment(
        [
            Pos2::new(block.x_of(block.start), baseline),
            Pos2::new(block.x_end(block.end), baseline),
        ],
        Stroke::new(1.0, color.gamma_multiply(0.45)),
    );

    for position in ruler_positions(block.start, block.end) {
        let x = block.x_of(position) + block.cell_width / 2.0;

        painter.text(
            Pos2::new(x, top),
            Align2::CENTER_TOP,
            (position + 1).to_string(),
            font.clone(),
            color,
        );

        painter.line_segment(
            [Pos2::new(x, baseline - 5.0), Pos2::new(x, baseline)],
            Stroke::new(1.0, color),
        );
    }
}

pub(crate) struct PrimerFragment {
    pub rect: Rect,
    pub mark_index: usize,
    pub part_index: usize,
}

pub(crate) struct PrimerLayout<'a> {
    pub block: &'a SequenceBlock,
    pub template_len: usize,
    pub forward_top: f32,
    pub reverse_top: f32,
    pub lane_height: f32,
    pub base_font: &'a FontId,
    pub label_font: &'a FontId,
}

pub(crate) fn draw_primers_with_mismatches(
    painter: &Painter,
    marks: &[PrimerMark],
    mismatch_sets: &[Vec<Mismatch>],
    layout: PrimerLayout<'_>,
) -> Vec<PrimerFragment> {
    let PrimerLayout {
        block,
        template_len,
        forward_top,
        reverse_top,
        lane_height,
        base_font,
        label_font,
    } = layout;

    let mut fragments = Vec::new();

    if template_len == 0 || block.start >= block.end {
        return fragments;
    }

    let label_height = painter
        .layout_no_wrap("Ag".to_owned(), label_font.clone(), Color32::WHITE)
        .size()
        .y;

    let lift = (lane_height - label_height * 2.0 - block.row_height - 4.0).clamp(0.0, 8.0);

    let tail_color = Color32::from_rgb(225, 160, 80);

    for (mark_index, mark) in marks.iter().enumerate() {
        let forward = mark.site.direction == Strand::Forward;

        let color = primer_display_color(mark.color, mark.site.direction);

        let mismatches = mismatch_sets
            .get(mark_index)
            .map(Vec::as_slice)
            .unwrap_or(&[]);

        let direction_top = if forward { forward_top } else { reverse_top };

        let lane_top = direction_top + mark.lane as f32 * lane_height;

        let arrow_top = lane_top + label_height + 1.0 + if forward { lift } else { 0.0 };

        let arrow_height = block.row_height + 2.0;

        let last_base = mark.site.last_base(template_len);

        let five_prime_base = if forward { mark.site.start } else { last_base };

        let tail_shift = if forward { -lift } else { lift };

        for (part_index, &(range_start, range_end)) in mark.ranges.iter().enumerate() {
            let start = range_start.max(block.start);
            let end = range_end.min(block.end);

            if start >= end {
                continue;
            }

            let x0 = block.x_of(start);
            let x1 = block.x_end(end);

            let left_tip = !forward && start == mark.site.start;

            let right_tip = forward && end - 1 == last_base;

            // La cola aparece únicamente en el fragmento
            // que contiene el extremo biológico 5′.
            let shows_tail = !mark.tail.is_empty() && (start..end).contains(&five_prime_base);

            let tail_len = if shows_tail {
                mark.tail.chars().count()
            } else {
                0
            };

            let left_tail = if forward { tail_len } else { 0 };

            let right_tail = if forward { 0 } else { tail_len };

            let shifts: Vec<f32> = (start..end)
                .map(|position| mismatch_shift(mismatches, position, mark.site.direction, lift))
                .collect();

            let outline = extended_primer_outline(
                PrimerOutline {
                    block,
                    start,
                    end,
                    top: arrow_top,
                    height: arrow_height,
                    shifts: &shifts,
                    left_tip,
                    right_tip,
                },
                left_tail,
                right_tail,
                tail_shift,
            );

            painter.add(Shape::closed_line(outline, Stroke::new(1.3, color)));

            // El nombre permanece sobre la región de unión.
            let name_clip = painter.clip_rect().intersect(Rect::from_min_max(
                Pos2::new(x0, lane_top),
                Pos2::new(x1, lane_top + lane_height),
            ));

            let name_painter = painter.with_clip_rect(name_clip);

            let heading = if forward {
                format!("{}  5′ → 3′", mark.name)
            } else {
                format!("{}  3′ ← 5′", mark.name)
            };

            name_painter.text(
                Pos2::new(x0, lane_top),
                Align2::LEFT_TOP,
                heading,
                label_font.clone(),
                color,
            );

            // Bases de unión: conservan las coordenadas
            // horizontales del molde.
            for (offset, position) in (start..end).enumerate() {
                let Some(base) = primer_base_at(mark, position, template_len) else {
                    continue;
                };

                painter.text(
                    Pos2::new(
                        block.x_of(position) + block.cell_width / 2.0,
                        arrow_top + arrow_height / 2.0 + shifts[offset],
                    ),
                    Align2::CENTER_CENTER,
                    base.to_string(),
                    base_font.clone(),
                    color,
                );
            }

            // Bases de la extensión:
            // sin posiciones ficticias sobre la referencia.
            if shows_tail {
                let tail_center_y = arrow_top + arrow_height / 2.0 + tail_shift;

                if forward {
                    let tail_start_x = x0 - tail_len as f32 * block.cell_width;

                    for (index, base) in mark.tail.chars().enumerate() {
                        painter.text(
                            Pos2::new(
                                tail_start_x + (index as f32 + 0.5) * block.cell_width,
                                tail_center_y,
                            ),
                            Align2::CENTER_CENTER,
                            base.to_string(),
                            base_font.clone(),
                            tail_color,
                        );
                    }
                } else {
                    // La referencia se dibuja de izquierda
                    // a derecha. Un reverse aparece 3′→5′.
                    for (index, base) in mark.tail.chars().rev().enumerate() {
                        painter.text(
                            Pos2::new(x1 + (index as f32 + 0.5) * block.cell_width, tail_center_y),
                            Align2::CENTER_CENTER,
                            base.to_string(),
                            base_font.clone(),
                            tail_color,
                        );
                    }
                }
            }

            let interaction_left = x0 - left_tail as f32 * block.cell_width - 8.0;

            let interaction_right = x1 + right_tail as f32 * block.cell_width + 8.0;

            fragments.push(PrimerFragment {
                rect: Rect::from_min_max(
                    Pos2::new(interaction_left, lane_top),
                    Pos2::new(interaction_right, lane_top + lane_height),
                ),
                mark_index,
                part_index,
            });
        }
    }

    fragments
}

fn mismatch_shift(
    mismatches: &[Mismatch],
    reference_pos: usize,
    direction: Strand,
    lift: f32,
) -> f32 {
    if !mismatches
        .iter()
        .any(|mismatch| mismatch.reference_pos == reference_pos)
    {
        return 0.0;
    }

    match direction {
        Strand::Forward => -lift,
        Strand::Reverse => lift,
    }
}

fn stepped_upper_edge(
    block: &SequenceBlock,
    start: usize,
    end: usize,
    top: f32,
    shifts: &[f32],
) -> Vec<Pos2> {
    debug_assert!(start < end);
    debug_assert_eq!(shifts.len(), end - start);

    let left = block.x_of(start) - 2.0;
    let right = block.x_end(end) + 2.0;

    let mut upper = vec![Pos2::new(left, top + shifts[0])];

    for offset in 1..shifts.len() {
        let previous = shifts[offset - 1];
        let current = shifts[offset];

        if previous == current {
            continue;
        }

        let position = start + offset;

        let boundary = (block.x_end(position) + block.x_of(position)) / 2.0;

        upper.push(Pos2::new(boundary, top + previous));

        upper.push(Pos2::new(boundary, top + current));
    }

    upper.push(Pos2::new(right, top + shifts[shifts.len() - 1]));

    upper
}

fn close_primer_outline(
    upper: Vec<Pos2>,
    height: f32,
    left_tip: bool,
    right_tip: bool,
) -> Vec<Pos2> {
    let first = upper[0];
    let last = upper[upper.len() - 1];

    let mut outline = upper.clone();

    if right_tip {
        outline.push(Pos2::new(last.x + 6.0, last.y + height / 2.0));
    }

    outline.extend(
        upper
            .iter()
            .rev()
            .map(|point| Pos2::new(point.x, point.y + height)),
    );

    if left_tip {
        outline.push(Pos2::new(first.x - 6.0, first.y + height / 2.0));
    }

    outline
}

struct PrimerOutline<'a> {
    block: &'a SequenceBlock,
    start: usize,
    end: usize,
    top: f32,
    height: f32,
    shifts: &'a [f32],
    left_tip: bool,
    right_tip: bool,
}

fn stepped_outline(outline: PrimerOutline<'_>) -> Vec<Pos2> {
    let PrimerOutline {
        block,
        start,
        end,
        top,
        height,
        shifts,
        left_tip,
        right_tip,
    } = outline;

    close_primer_outline(
        stepped_upper_edge(block, start, end, top, shifts),
        height,
        left_tip,
        right_tip,
    )
}

fn extended_primer_outline(
    outline: PrimerOutline<'_>,
    left_tail: usize,
    right_tail: usize,
    tail_shift: f32,
) -> Vec<Pos2> {
    let PrimerOutline {
        block,
        start,
        end,
        top,
        height,
        shifts,
        left_tip,
        right_tip,
    } = outline;

    if left_tail == 0 && right_tail == 0 {
        return stepped_outline(PrimerOutline {
            block,
            start,
            end,
            top,
            height,
            shifts,
            left_tip,
            right_tip,
        });
    }

    let binding_upper = stepped_upper_edge(block, start, end, top, shifts);

    let first = binding_upper[0];

    let last = binding_upper[binding_upper.len() - 1];

    let mut upper = Vec::new();

    if left_tail > 0 {
        upper.push(Pos2::new(
            first.x - left_tail as f32 * block.cell_width,
            top + tail_shift,
        ));

        upper.push(Pos2::new(first.x, top + tail_shift));
    }

    upper.extend(binding_upper);

    if right_tail > 0 {
        upper.push(Pos2::new(last.x, top + tail_shift));

        upper.push(Pos2::new(
            last.x + right_tail as f32 * block.cell_width,
            top + tail_shift,
        ));
    }

    close_primer_outline(upper, height, left_tip, right_tip)
}

/// Intervalos conservadores para evitar solapamientos
/// gráficos entre regiones de unión y extensiones.
///
/// Las coordenadas negativas o posteriores al final
/// pertenecen exclusivamente al espacio gráfico.
pub(crate) fn primer_occupied_ranges(
    site: &BindingSite,
    ranges: &[(usize, usize)],
    tail_len: usize,
    template_len: usize,
) -> Vec<(i128, i128)> {
    if template_len == 0 {
        return Vec::new();
    }

    let forward = site.direction == Strand::Forward;

    let five_prime_base = if forward {
        site.start
    } else {
        site.last_base(template_len)
    };

    ranges
        .iter()
        .map(|&(start, end)| {
            let mut visual_start = start as i128;

            let mut visual_end = end as i128;

            if (start..end).contains(&five_prime_base) {
                if forward {
                    visual_start -= tail_len as i128;
                } else {
                    visual_end += tail_len as i128;
                }
            }

            (visual_start, visual_end)
        })
        .collect()
}

pub(crate) fn primer_tooltip(mark: &PrimerMark, template_len: usize) -> String {
    let direction = match mark.site.direction {
        Strand::Forward => "→",
        Strand::Reverse => "←",
    };

    let tail = if mark.tail.is_empty() {
        "—"
    } else {
        &mark.tail
    };

    let wrap = if mark.site.wraps_origin(template_len) {
        tr!(
            "\nCrosses the circular origin",
            "\nCruza el origen circular"
        )
    } else {
        ""
    };

    trf!(
        "{} {}\n\
         5′ tail: {}\n\
         Binding region: 5′-{}-3′\n\
         Site: {}..{} ({} nt){}",
        "{} {}\n\
         Cola 5′: {}\n\
         Región de unión: 5′-{}-3′\n\
         Sitio: {}..{} ({} nt){}",
        mark.name,
        direction,
        tail,
        mark.binding,
        mark.site.start + 1,
        mark.site.last_base(template_len) + 1,
        mark.site.len,
        wrap,
    )
}

pub(crate) fn primer_base_at(
    mark: &PrimerMark,
    position: usize,
    template_len: usize,
) -> Option<char> {
    if template_len == 0 || position >= template_len || mark.site.start >= template_len {
        return None;
    }

    let offset = if position >= mark.site.start {
        position - mark.site.start
    } else {
        template_len - mark.site.start + position
    };

    if offset >= mark.site.len {
        return None;
    }

    let index = match mark.site.direction {
        Strand::Forward => offset,
        Strand::Reverse => mark.site.len - 1 - offset,
    };

    mark.binding.as_bytes().get(index).copied().map(char::from)
}

#[cfg(test)]
mod tests {
    use super::*;
    use eframe::egui::vec2;

    fn mark(binding: &str, direction: Strand, start: usize) -> PrimerMark {
        PrimerMark {
            name: "P".to_owned(),
            tail: String::new(),
            binding: binding.to_owned(),
            color: None,
            site: BindingSite {
                start,
                len: binding.len(),
                direction,
            },
            // `primer_base_at` solo mira `site` y `binding`.
            ranges: Vec::new(),
            lane: 0,
        }
    }

    fn block() -> SequenceBlock {
        SequenceBlock {
            start: 0,
            end: 20,
            left: 20.0,
            top: 0.0,
            cell_width: 8.0,
            row_height: 18.0,
        }
    }

    fn big_metrics(len: usize) -> Metrics {
        Metrics {
            cw: 10.0,
            row_h: 18.0,
            lane_h: 16.0,
            block_h: 100.0,
            gutter: 0.0,
            ruler_h: 12.0,
            enz_h: 0.0,
            enz_blocks: Vec::new(),
            bpl: 80,
            n_rows: 2,
            n_lanes: 0,
            len,
            forward_h: 7.3,
            reverse_h: 5.0,
            chromatogram_h: 0.1,
            frames: Vec::new(),
            frames_h: 0.0,
        }
    }

    #[test]
    fn rows_stay_evenly_spaced_at_100_mb() {
        let metrics = big_metrics(100_000_000);
        let last = metrics.n_blocks() - 1;
        assert_eq!(metrics.block_top(last) - metrics.block_top(last - 1), 100.0);
        assert_eq!(metrics.block_at(metrics.block_top(last) + 1.0), last);
    }

    #[test]
    fn hit_round_trips_block_top_at_100_mb() {
        let metrics = big_metrics(100_000_000);
        let block = metrics.n_blocks() - 3;
        let y = (metrics.block_top(block) + 5.0) as f32;
        let (base, _) = metrics.hit(Pos2::ZERO, 0.0, Pos2::new(100.0, y));
        assert_eq!(base / metrics.bpl, block);
    }

    #[test]
    fn bar_mapping_round_trips_at_100_mb_and_1_gb() {
        for len in [100_000_000usize, 1_000_000_000] {
            let metrics = big_metrics(len);
            let total = metrics.block_top(metrics.n_blocks());
            let h = 800.0;
            assert!(total > SCROLL_CAP);
            let k = total / SCROLL_CAP;
            assert_eq!(bar_offset(0.0, total, h), 0.0);
            assert_eq!(bar_offset(total - h, total, h) as f64, SCROLL_CAP - h);
            assert_eq!(bar_to_top(0.0, total, h), 0.0);
            assert!((bar_to_top((SCROLL_CAP - h) as f32, total, h) - (total - h)).abs() <= 0.5 * k);
            let mid = (total - h) / 2.0;
            let back = bar_to_top(bar_offset(mid, total, h), total, h);
            assert!((back - mid).abs() <= 0.5 * k, "{back} vs {mid}");
        }
    }

    #[test]
    fn bar_mapping_is_identity_at_the_cap() {
        let h = 500.0;
        for top in [0.0, 1234.5, SCROLL_CAP - h] {
            assert_eq!(bar_offset(top, SCROLL_CAP, h) as f64, top);
            assert_eq!(bar_to_top(top as f32, SCROLL_CAP, h), top);
        }
    }

    #[test]
    fn reveal_moves_the_minimum_and_centres_on_request() {
        // Ya visible: no se mueve.
        assert_eq!(reveal(100.0, 200.0, 150.0, 50.0, false), 100.0);
        // Por encima: alinea el inicio. Por debajo: alinea el final.
        assert_eq!(reveal(100.0, 200.0, 40.0, 50.0, false), 40.0);
        assert_eq!(reveal(100.0, 200.0, 400.0, 50.0, false), 250.0);
        // Bloque más alto que la ventana: su inicio.
        assert_eq!(reveal(100.0, 200.0, 400.0, 300.0, false), 400.0);
        assert_eq!(reveal(0.0, 200.0, 400.0, 100.0, true), 350.0);
    }

    #[test]
    fn hit_is_exact_at_1_gb_with_a_scrolled_top() {
        let metrics = big_metrics(1_000_000_000);
        let total = metrics.block_top(metrics.n_blocks());
        let block = metrics.n_blocks() - 5;
        let top = metrics.block_top(block) - 30.0;
        assert!(total > SCROLL_CAP);
        let origin = Pos2::new(0.0, 50.0);
        // Pantalla y = origin + (offset dentro del bloque - top).
        let y = origin.y + (metrics.block_top(block) + 5.0 - top) as f32;
        let (base, _) = metrics.hit(origin, top, Pos2::new(100.0, y));
        assert_eq!(base / metrics.bpl, block);
        assert_eq!(
            metrics.boundary(origin, top, Pos2::new(0.0, y)) / metrics.bpl,
            block
        );
    }

    #[test]
    fn frames_shift_the_reverse_lanes() {
        let mut metrics = Metrics {
            cw: 10.0,
            row_h: 18.0,
            lane_h: 16.0,
            block_h: 100.0,
            gutter: 0.0,
            ruler_h: 12.0,
            enz_h: 0.0,
            enz_blocks: Vec::new(),
            bpl: 20,
            n_rows: 2,
            n_lanes: 0,
            len: 40,
            forward_h: 7.3,
            reverse_h: 5.0,
            chromatogram_h: 0.1,
            frames: Vec::new(),
            frames_h: 0.0,
        };
        // Today's geometry, bit for bit.
        let before = metrics.sequence_top(0) + 2.0 * 18.0 + 4.0;
        assert_eq!(metrics.reverse_top(0).to_bits(), before.to_bits());
        assert_eq!(metrics.lanes_top(0), before + 5.0 + 2.0);

        metrics.frames = vec![1, 2, 3];
        metrics.frames_h = 3.0 * 18.0;
        assert_eq!(metrics.frames_top(0), metrics.sequence_top(0) + 36.0 + 2.0);
        assert_eq!(
            metrics.reverse_top(0),
            metrics.frames_top(0) + metrics.frames_h + 2.0
        );
        assert_eq!(metrics.reverse_top(0), before + 54.0);
    }

    #[test]
    fn groups_bases_by_ten() {
        assert_eq!(grouped("ACGTACGTACGT".chars()), "ACGTACGTAC GT",);
        assert_eq!(grouped("".chars()), "");
    }

    #[test]
    fn coordinates_respect_group_gaps() {
        assert_eq!(base_x(20.0, 0, 8.0), 20.0);
        assert_eq!(base_x(20.0, 9, 8.0), 92.0);
        assert_eq!(base_x(20.0, 10, 8.0), 108.0);
        assert_eq!(range_right(20.0, 10, 8.0), 100.0);
        assert_eq!(range_right(20.0, 11, 8.0), 116.0);
    }

    #[test]
    fn arrow_points_follow_direction() {
        let rect = Rect::from_min_size(Pos2::new(10.0, 20.0), vec2(100.0, 16.0));

        assert_eq!(
            arrow_points(rect, false, true)[2],
            Pos2::new(rect.right(), rect.center().y),
        );

        assert_eq!(
            arrow_points(rect, true, false)[4],
            Pos2::new(rect.left(), rect.center().y),
        );
    }

    #[test]
    fn short_arrows_stay_inside_rectangle() {
        let rect = Rect::from_min_size(Pos2::ZERO, vec2(3.0, 16.0));

        for (left, right) in [(true, false), (false, true)] {
            for point in arrow_points(rect, left, right) {
                assert!(rect.contains(point));
            }
        }
    }

    #[test]
    fn block_uses_absolute_positions() {
        let block = SequenceBlock {
            start: 100,
            end: 120,
            ..block()
        };

        assert_eq!(block.x_of(100), 20.0);
        assert_eq!(block.x_of(109), 92.0);
        assert_eq!(block.x_of(110), 108.0);
        assert_eq!(block.x_end(110), 100.0);
    }

    #[test]
    fn primer_bases_follow_both_directions() {
        for (direction, start, expected) in
            [(Strand::Forward, 2, "AACG"), (Strand::Reverse, 10, "GCAA")]
        {
            let mark = mark("AACG", direction, start);

            let displayed: String = (start..start + 4)
                .map(|position| primer_base_at(&mark, position, 14).unwrap())
                .collect();

            assert_eq!(displayed, expected);
        }
    }

    #[test]
    fn circular_bases_continue_across_origin() {
        for (sequence, direction, expected) in [
            ("ACGA", Strand::Forward, "ACGA"),
            ("TCGT", Strand::Reverse, "TGCT"),
        ] {
            let mark = mark(sequence, direction, 3);

            let displayed: String = [3, 4, 0, 1]
                .into_iter()
                .map(|position| primer_base_at(&mark, position, 5).unwrap())
                .collect();

            assert_eq!(displayed, expected);
            assert_eq!(primer_base_at(&mark, 2, 5), None);
        }
    }

    #[test]
    fn adjacent_mismatches_form_one_plateau() {
        let points = stepped_outline(PrimerOutline {
            block: &block(),
            start: 0,
            end: 4,
            top: 30.0,
            height: 20.0,
            shifts: &[0.0, -8.0, -8.0, 0.0],
            left_tip: false,
            right_tip: false,
        });

        assert_eq!(points.len(), 12);
        assert_eq!(points[2].y, 22.0);
        assert_eq!(points[3].y, 22.0);
    }

    #[test]
    fn custom_color_overrides_both_directions() {
        let expected = Color32::from_rgb(120, 80, 200);

        for direction in [Strand::Forward, Strand::Reverse] {
            assert_eq!(
                primer_display_color(Some([120, 80, 200]), direction),
                expected,
            );
        }
    }
    #[test]
    fn forward_extension_expands_outline_to_the_left() {
        let block = block();

        let normal = stepped_outline(PrimerOutline {
            block: &block,
            start: 2,
            end: 6,
            top: 30.0,
            height: 20.0,
            shifts: &[0.0; 4],
            left_tip: false,
            right_tip: true,
        });

        let extended = extended_primer_outline(
            PrimerOutline {
                block: &block,
                start: 2,
                end: 6,
                top: 30.0,
                height: 20.0,
                shifts: &[0.0; 4],
                left_tip: false,
                right_tip: true,
            },
            3,
            0,
            -8.0,
        );

        assert_eq!(extended[0].x, normal[0].x - 3.0 * block.cell_width,);

        assert_eq!(extended[0].y, 22.0,);
    }

    #[test]
    fn reverse_extension_expands_outline_to_the_right() {
        let block = block();

        let extended = extended_primer_outline(
            PrimerOutline {
                block: &block,
                start: 2,
                end: 6,
                top: 30.0,
                height: 20.0,
                shifts: &[0.0; 4],
                left_tip: true,
                right_tip: false,
            },
            0,
            3,
            8.0,
        );

        let rightmost = extended
            .iter()
            .map(|point| point.x)
            .fold(f32::NEG_INFINITY, f32::max);

        assert_eq!(rightmost, block.x_end(6) + 2.0 + 3.0 * block.cell_width,);

        assert!(
            extended
                .iter()
                .any(|point| { point.x == rightmost && point.y == 38.0 })
        );
    }

    #[test]
    fn extension_reserves_graphical_space_not_binding_coordinates() {
        let site = BindingSite {
            start: 10,
            len: 4,
            direction: Strand::Forward,
        };

        let occupied = primer_occupied_ranges(&site, &[(10, 14)], 6, 100);

        assert_eq!(occupied, vec![(4, 14)],);

        assert_eq!(site.start, 10,);

        assert_eq!(site.len, 4,);
    }
}
