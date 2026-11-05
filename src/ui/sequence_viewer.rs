//! Componentes compartidos del visor de secuencias.
//!
//! La página principal gestiona edición y selección.
//! Este módulo contiene geometría y dibujo reutilizables.

use eframe::egui::{Pos2, Rect};

use eframe::egui::{Align2, Color32, FontId, Painter, Shape, Stroke};

use crate::analysis::codons::translation_of;
use crate::analysis::iupac::complement;
use crate::analysis::layout::HIDDEN;
use crate::model::{SeqKind, Sequence, Strand};
use crate::ui::colors::display_color;
use crate::ui::feature_draw::draw_codon_letters;

use crate::analysis::anneal::{self, BindingSite};
use crate::model::primer::Primer;

/// Agrupa las bases de diez en diez.
///
/// El dibujo y los cálculos de coordenadas deben utilizar
/// el mismo tamaño de grupo.
pub(crate) const GROUP_SIZE: usize = 10;

/// Primer colocado sobre un sitio concreto de la referencia.
pub(crate) struct PrimerMark {
    pub name: String,
    pub tail: String,
    pub binding: String,
    pub site: BindingSite,
    pub ranges: Vec<(usize, usize)>,
    pub lane: usize,
}

/// Prepara sitios y carriles sin depender de SeqViewState.
///
/// Un sitio circular se divide en dos intervalos de referencia,
/// pero conserva un único BindingSite y un único carril.
pub(crate) fn primer_marks(seq: &Sequence, primers: &[Primer]) -> (Vec<PrimerMark>, usize) {
    let mut marks = Vec::new();
    let mut forward_occupied: Vec<Vec<(usize, usize)>> = Vec::new();
    let mut reverse_occupied: Vec<Vec<(usize, usize)>> = Vec::new();

    for primer in primers {
        let binding = primer.binding_region();

        for site in anneal::find_exact(seq, binding) {
            let end = site.start + site.len;

            let ranges = if end > seq.len() {
                vec![(site.start, seq.len()), (0, end - seq.len())]
            } else {
                vec![(site.start, end)]
            };

            let occupied = match site.direction {
                Strand::Forward => &mut forward_occupied,
                Strand::Reverse => &mut reverse_occupied,
            };

            let free = occupied.iter().position(|lane| {
                ranges.iter().all(|&(start, end)| {
                    lane.iter()
                        .all(|&(other_start, other_end)| end <= other_start || start >= other_end)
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

    let lane_count = forward_occupied.len() + reverse_occupied.len();

    (marks, lane_count)
}

/// Número de carriles de cada dirección: (forward, reverse).
pub(crate) fn primer_lane_counts(marks: &[PrimerMark]) -> (usize, usize) {
    let mut forward = 0;
    let mut reverse = 0;

    for mark in marks {
        match mark.site.direction {
            Strand::Forward => {
                forward = forward.max(mark.lane + 1);
            }
            Strand::Reverse => {
                reverse = reverse.max(mark.lane + 1);
            }
        }
    }

    (forward, reverse)
}

/// Coordenada horizontal de una base relativa al bloque.
///
/// Añade una celda de separación entre grupos.
pub(crate) fn base_x(left: f32, index: usize, cell_width: f32) -> f32 {
    left + (index + index / GROUP_SIZE) as f32 * cell_width
}

/// Geometría del fragmento que se está dibujando.
///
/// `start..end` son coordenadas absolutas base 0.
/// `left` es la x de la primera base del fragmento.
/// `top` es la y de la hebra de referencia.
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
}

/// Dibuja la referencia y, para ácidos nucleicos, la complementaria.
///
/// No modifica el documento ni gestiona interacción.
pub(crate) fn draw_strands(
    painter: &Painter,
    seq: &Sequence,
    block: &SequenceBlock,
    font: &FontId,
    reference_color: Color32,
    complement_color: Color32,
) {
    if block.start >= block.end {
        return;
    }

    let slice = &seq.residues[block.start..block.end];

    painter.text(
        Pos2::new(block.left, block.top),
        Align2::LEFT_TOP,
        grouped(slice.chars()),
        font.clone(),
        reference_color,
    );

    if seq.kind != SeqKind::Protein {
        let rna = seq.kind == SeqKind::Rna;

        painter.text(
            Pos2::new(block.left, block.top + block.row_height),
            Align2::LEFT_TOP,
            grouped(slice.chars().map(|c| complement(c, rna))),
            font.clone(),
            complement_color,
        );
    }
}

/// Dibuja las features del fragmento utilizando carriles ya calculados.
///
/// `lanes_top` es una coordenada vertical absoluta.
/// El cálculo de carriles pertenece a analysis::layout.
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

        if lane == HIDDEN || feature.end() <= block.start || feature.start() >= block.end {
            continue;
        }

        let y0 = lanes_top + lane as f32 * lane_height + 1.0;
        let y1 = y0 + lane_height - 2.0;
        let middle_y = (y0 + y1) / 2.0;

        let color = display_color(feature);
        let translated = translation_of(feature).is_some();

        for range in &feature.ranges {
            let start = range.start.max(block.start);
            let end = range.end.min(block.end);

            if start >= end {
                continue;
            }

            let x0 = block.x_of(start);
            let x1 = block.x_end(end);

            let rect = Rect::from_min_max(Pos2::new(x0, y0), Pos2::new(x1, y1));

            // Conservamos el criterio actual de los extremos.
            let left_tip = feature.strand == Strand::Reverse && start == feature.start();

            let right_tip = feature.strand == Strand::Forward && end == feature.end();

            painter.add(Shape::convex_polygon(
                arrow_points(rect, left_tip, right_tip),
                color,
                Stroke::NONE,
            ));

            if !translated {
                let label =
                    painter.layout_no_wrap(feature.name.clone(), font.clone(), Color32::BLACK);

                let tip = ((y1 - y0) / 2.0).min(x1 - x0);

                if label.size().x + 6.0 < (x1 - x0) - tip {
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
                &|position| block.x_of(position) + block.cell_width / 2.0,
                middle_y,
                (y1 - y0) / 2.0,
                font,
                block.cell_width,
            );
        }
    }
}

/// Coordenada derecha de un intervalo no vacío [start, end).
///
/// `end` es relativo al bloque y debe ser mayor que cero.
pub(crate) fn range_right(left: f32, end: usize, cell_width: f32) -> f32 {
    debug_assert!(end > 0);

    base_x(left, end - 1, cell_width) + cell_width
}

/// Texto con separaciones entre grupos de bases.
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

/// Contorno de una anotación o primer.
///
/// Solo debe aparecer una punta cuando el extremo biológico
/// correspondiente esté dentro del fragmento dibujado.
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

/// Posiciones absolutas base 0 que llevarán una marca principal.
///
/// Cada bloque comienza con una marca y continúa cada diez bases.
pub(crate) fn ruler_positions(start: usize, end: usize) -> impl Iterator<Item = usize> {
    (start..end).step_by(GROUP_SIZE)
}

/// Regla del bloque, con coordenadas absolutas mostradas en base 1.
///
/// `top` indica la parte superior del espacio reservado a la regla.
/// `height` incluye números, marcas y separación respecto al contenido.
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

    let first_x = block.x_of(block.start);
    let last_x = block.x_end(block.end);

    painter.line_segment(
        [Pos2::new(first_x, baseline), Pos2::new(last_x, baseline)],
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

/// Fragmento gráfico de un primer.
///
/// La página que utiliza el visor decide qué hacer al pulsarlo.
pub(crate) struct PrimerFragment {
    pub rect: Rect,
    pub mark_index: usize,
    pub part_index: usize,
}

/// Dibuja nombre, bases dentro de una flecha y detalle de cola.
///
/// Las bases de unión utilizan las coordenadas de la referencia.
/// La cola se muestra aparte: no ocupa posiciones del molde.
pub(crate) fn draw_primers(
    painter: &Painter,
    marks: &[PrimerMark],
    block: &SequenceBlock,
    template_len: usize,
    forward_top: f32,
    reverse_top: f32,
    lane_height: f32,
    base_font: &FontId,
    label_font: &FontId,
) -> Vec<PrimerFragment> {
    let mut fragments = Vec::new();

    if template_len == 0 || block.start >= block.end {
        return fragments;
    }

    let label_height = painter
        .layout_no_wrap("Ag".to_owned(), label_font.clone(), Color32::WHITE)
        .size()
        .y;

    let tail_color = Color32::from_rgb(225, 160, 80);

    for (mark_index, mark) in marks.iter().enumerate() {
        let forward = mark.site.direction == Strand::Forward;

        let color = if forward {
            Color32::from_rgb(85, 180, 235)
        } else {
            Color32::from_rgb(225, 145, 205)
        };

        let direction_top = if forward { forward_top } else { reverse_top };

        let lane_top = direction_top + mark.lane as f32 * lane_height;

        let arrow_top = lane_top + label_height + 3.0;
        let arrow_bottom = arrow_top + block.row_height + 4.0;

        let last_base = mark.site.last_base(template_len);

        // El extremo 5′ está al inicio del sitio forward
        // y en la última base del sitio reverse.
        let five_prime_base = if forward { mark.site.start } else { last_base };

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

            // La punta sobresale ligeramente del área de bases,
            // para no pintar la última letra dentro del vértice.
            let tip_padding = 6.0;

            let arrow_rect = Rect::from_min_max(
                Pos2::new(x0 - if left_tip { tip_padding } else { 2.0 }, arrow_top),
                Pos2::new(x1 + if right_tip { tip_padding } else { 2.0 }, arrow_bottom),
            );

            painter.add(Shape::convex_polygon(
                arrow_points(arrow_rect, left_tip, right_tip),
                Color32::TRANSPARENT,
                Stroke::new(1.3, color),
            ));

            let local_clip = painter.clip_rect().intersect(Rect::from_min_max(
                Pos2::new(x0, lane_top),
                Pos2::new(x1, lane_top + lane_height),
            ));

            let local_painter = painter.with_clip_rect(local_clip);

            // Nombre y orientación espacial del primer.
            let heading = if forward {
                format!("{}  5′ → 3′", mark.name)
            } else {
                format!("{}  3′ ← 5′", mark.name)
            };

            local_painter.text(
                Pos2::new(x0, lane_top),
                Align2::LEFT_TOP,
                heading,
                label_font.clone(),
                color,
            );

            // Una base por celda, respetando las separaciones
            // de grupos de diez que utiliza el molde.
            for position in start..end {
                let Some(base) = primer_base_at(mark, position, template_len) else {
                    continue;
                };

                let center = Pos2::new(
                    block.x_of(position) + block.cell_width / 2.0,
                    (arrow_top + arrow_bottom) / 2.0,
                );

                local_painter.text(
                    center,
                    Align2::CENTER_CENTER,
                    base.to_string(),
                    base_font.clone(),
                    color,
                );
            }

            // Cola solo en el fragmento que contiene el extremo 5′.
            // No se alinea con bases del molde.
            if !mark.tail.is_empty() && (start..end).contains(&five_prime_base) {
                let five_prime_x = block.x_of(five_prime_base) + block.cell_width / 2.0;

                painter.line_segment(
                    [
                        Pos2::new(five_prime_x, arrow_bottom),
                        Pos2::new(five_prime_x, arrow_bottom + 3.0),
                    ],
                    Stroke::new(1.3, tail_color),
                );

                local_painter.text(
                    Pos2::new(x0, arrow_bottom + 3.0),
                    Align2::LEFT_TOP,
                    format!("Cola 5′: {}", mark.tail),
                    label_font.clone(),
                    tail_color,
                );
            }

            // Todo el fragmento responde al ratón:
            // nombre, flecha y detalle de cola.
            let interaction_rect = Rect::from_min_max(
                Pos2::new(arrow_rect.left(), lane_top),
                Pos2::new(arrow_rect.right(), lane_top + lane_height),
            );

            fragments.push(PrimerFragment {
                rect: interaction_rect,
                mark_index,
                part_index,
            });
        }
    }

    fragments
}

/// Información del sitio para cualquier vista que dibuje primers.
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
        "\nCruza el origen circular"
    } else {
        ""
    };

    format!(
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

/// Base del primer que corresponde a una posición de referencia.
///
/// La referencia siempre se representa de izquierda a derecha.
/// Un primer reverse se dibuja, por tanto, en orden 3′→5′.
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

    #[test]
    fn groups_bases_by_ten() {
        assert_eq!(grouped("ACGTACGTACGT".chars()), "ACGTACGTAC GT",);
    }

    #[test]
    fn grouping_empty_sequence_is_empty() {
        assert_eq!(grouped("".chars()), "");
    }

    #[test]
    fn base_position_accounts_for_group_gap() {
        let left = 20.0;
        let cw = 8.0;

        assert_eq!(base_x(left, 0, cw), 20.0);
        assert_eq!(base_x(left, 9, cw), 92.0);
        assert_eq!(base_x(left, 10, cw), 108.0);
    }

    #[test]
    fn interval_right_edge_excludes_trailing_group_gap() {
        let left = 20.0;
        let cw = 8.0;

        assert_eq!(range_right(left, 10, cw), 100.0);
        assert_eq!(range_right(left, 11, cw), 116.0);
    }

    #[test]
    fn forward_arrow_has_tip_on_right() {
        let rect = Rect::from_min_size(Pos2::new(10.0, 20.0), vec2(100.0, 16.0));

        let points = arrow_points(rect, false, true);

        assert_eq!(points.len(), 5);
        assert_eq!(points[2], Pos2::new(rect.right(), rect.center().y),);
    }

    #[test]
    fn reverse_arrow_has_tip_on_left() {
        let rect = Rect::from_min_size(Pos2::new(10.0, 20.0), vec2(100.0, 16.0));

        let points = arrow_points(rect, true, false);

        assert_eq!(points.len(), 5);
        assert_eq!(points[4], Pos2::new(rect.left(), rect.center().y),);
    }

    #[test]
    fn clipped_fragment_can_have_no_tip() {
        let rect = Rect::from_min_size(Pos2::ZERO, vec2(40.0, 16.0));

        let points = arrow_points(rect, false, false);

        assert_eq!(
            points,
            vec![
                rect.left_top(),
                rect.right_top(),
                rect.right_bottom(),
                rect.left_bottom(),
            ],
        );
    }

    #[test]
    fn short_arrow_stays_inside_its_rectangle() {
        let rect = Rect::from_min_size(Pos2::ZERO, vec2(3.0, 16.0));

        for (left_tip, right_tip) in [(false, true), (true, false)] {
            for point in arrow_points(rect, left_tip, right_tip) {
                assert!(point.x >= rect.left());
                assert!(point.x <= rect.right());
                assert!(point.y >= rect.top());
                assert!(point.y <= rect.bottom());
            }
        }
    }

    #[test]
    fn block_maps_absolute_positions_to_local_coordinates() {
        let block = SequenceBlock {
            start: 100,
            end: 120,
            left: 20.0,
            top: 0.0,
            cell_width: 8.0,
            row_height: 18.0,
        };

        assert_eq!(block.x_of(100), 20.0);
        assert_eq!(block.x_of(109), 92.0);
        assert_eq!(block.x_of(110), 108.0);
    }

    #[test]
    fn block_interval_end_does_not_include_group_gap() {
        let block = SequenceBlock {
            start: 100,
            end: 120,
            left: 20.0,
            top: 0.0,
            cell_width: 8.0,
            row_height: 18.0,
        };

        assert_eq!(block.x_end(110), 100.0);
        assert_eq!(block.x_end(111), 116.0);
    }
    #[test]
    fn circular_primer_mark_is_split_into_two_ranges() {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "GAAAC".to_owned();
        seq.topology = crate::model::Topology::Circular;

        let primer = Primer {
            name: "F".to_owned(),
            sequence: "GGACGA".to_owned(),
            tail_len: 2,
        };

        let (marks, lane_count) = primer_marks(&seq, &[primer]);

        assert_eq!(marks.len(), 1);
        assert_eq!(lane_count, 1);

        let mark = &marks[0];

        assert_eq!(mark.tail, "GG");
        assert_eq!(mark.binding, "ACGA");
        assert_eq!(mark.site.start, 3);
        assert_eq!(mark.site.len, 4);
        assert_eq!(mark.ranges, vec![(3, 5), (0, 2)]);
        assert_eq!(mark.lane, 0);
        assert_eq!(mark.site.direction, Strand::Forward);
    }

    #[test]
    fn circular_reverse_primer_preserves_direction() {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "GAAAC".to_owned();
        seq.topology = crate::model::Topology::Circular;

        let primer = Primer {
            name: "R".to_owned(),
            sequence: "TCGT".to_owned(),
            tail_len: 0,
        };

        let (marks, _) = primer_marks(&seq, &[primer]);

        assert_eq!(marks.len(), 1);
        assert_eq!(marks[0].site.direction, Strand::Reverse);
        assert_eq!(marks[0].ranges, vec![(3, 5), (0, 2)]);
    }

    #[test]
    fn circular_primers_use_independent_direction_lanes() {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "GAAAC".to_owned();
        seq.topology = crate::model::Topology::Circular;

        let primers = [
            Primer {
                name: "F".to_owned(),
                sequence: "ACGA".to_owned(),
                tail_len: 0,
            },
            Primer {
                name: "R".to_owned(),
                sequence: "TCGT".to_owned(),
                tail_len: 0,
            },
        ];

        let (marks, total_lanes) = primer_marks(&seq, &primers);

        assert_eq!(marks.len(), 2);
        assert_eq!(total_lanes, 2);
        assert_eq!(primer_lane_counts(&marks), (1, 1));

        assert_eq!(marks[0].lane, 0);
        assert_eq!(marks[1].lane, 0);
    }

    #[test]
    fn overlapping_forward_primers_need_two_forward_lanes() {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "AAAACGAATTCGTT".to_owned();

        let primers = [
            Primer {
                name: "F1".to_owned(),
                sequence: "AAAC".to_owned(),
                tail_len: 0,
            },
            Primer {
                name: "F2".to_owned(),
                sequence: "AACG".to_owned(),
                tail_len: 0,
            },
        ];

        let (marks, _) = primer_marks(&seq, &primers);

        let forward: Vec<_> = marks
            .iter()
            .filter(|mark| mark.site.direction == Strand::Forward)
            .collect();

        assert_eq!(forward.len(), 2);
        assert_ne!(forward[0].lane, forward[1].lane);
        assert_eq!(primer_lane_counts(&marks).0, 2);
    }

    #[test]
    fn forward_primer_bases_follow_reference_coordinates() {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "AAAACGAATTCGTT".to_owned();

        let primer = Primer {
            name: "F".to_owned(),
            sequence: "AACG".to_owned(),
            tail_len: 0,
        };

        let (marks, _) = primer_marks(&seq, &[primer]);

        let mark = marks
            .iter()
            .find(|m| m.site.direction == Strand::Forward)
            .unwrap();

        let displayed: String = (2..6)
            .map(|position| primer_base_at(mark, position, seq.len()).unwrap())
            .collect();

        assert_eq!(displayed, "AACG");
    }

    #[test]
    fn reverse_primer_bases_are_displayed_three_to_five() {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "AAAACGAATTCGTT".to_owned();

        let primer = Primer {
            name: "R".to_owned(),
            sequence: "AACG".to_owned(),
            tail_len: 0,
        };

        let (marks, _) = primer_marks(&seq, &[primer]);

        let mark = marks
            .iter()
            .find(|m| m.site.direction == Strand::Reverse)
            .unwrap();

        let displayed: String = (10..14)
            .map(|position| primer_base_at(mark, position, seq.len()).unwrap())
            .collect();

        assert_eq!(displayed, "GCAA");
    }

    #[test]
    fn circular_forward_bases_continue_across_origin() {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "GAAAC".to_owned();
        seq.topology = crate::model::Topology::Circular;

        let primer = Primer {
            name: "F".to_owned(),
            sequence: "GGACGA".to_owned(),
            tail_len: 2,
        };

        let (marks, _) = primer_marks(&seq, &[primer]);
        let mark = &marks[0];

        let displayed: String = [3, 4, 0, 1]
            .into_iter()
            .map(|position| primer_base_at(mark, position, seq.len()).unwrap())
            .collect();

        assert_eq!(displayed, "ACGA");
        assert_eq!(primer_base_at(mark, 2, seq.len()), None);
    }

    #[test]
    fn circular_reverse_bases_continue_across_origin() {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "GAAAC".to_owned();
        seq.topology = crate::model::Topology::Circular;

        let primer = Primer {
            name: "R".to_owned(),
            sequence: "TCGT".to_owned(),
            tail_len: 0,
        };

        let (marks, _) = primer_marks(&seq, &[primer]);

        let mark = marks
            .iter()
            .find(|m| m.site.direction == Strand::Reverse)
            .unwrap();

        let displayed: String = [3, 4, 0, 1]
            .into_iter()
            .map(|position| primer_base_at(mark, position, seq.len()).unwrap())
            .collect();

        assert_eq!(displayed, "TGCT");
        assert_eq!(primer_base_at(mark, 2, seq.len()), None);
    }
}
