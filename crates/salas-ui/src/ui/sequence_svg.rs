//! SVG de la vista Secuencia para imprimir: líneas con regla, hebra superior,
//! complementaria y nombres de feature. Se escribe a mano (sin egui) y pasa por
//! el mismo camino SVG -> PDF que el mapa.
//!
//! shortcut: una sola página alta (sin saltos de página), y solo el nombre del feature en su
//! trozo de cada línea; paginar si alguien imprime secuencias de cientos de kb.

use std::fmt::Write;
use std::ops::Range;

use crate::model::{SeqKind, Sequence};
use crate::ui::colors::display_color;
use crate::ui::seqview::SeqViewState;
use crate::ui::svg_writer::{n, paint, xml_escape};

/// Ancho de un carácter monoespaciado de 12 px.
const CW: f32 = 7.2;
const GUTTER: f32 = 64.0;
const MARGIN: f32 = 16.0;
const LANE_H: f32 = 14.0;
const ROW_H: f32 = 16.0;

/// Altura de una línea sin features: regla + dos hebras + hueco.
fn base_height(two_strands: bool) -> f32 {
    ROW_H + ROW_H * if two_strands { 2.0 } else { 1.0 } + 10.0
}

/// Trozos `(feature, rango dentro de la línea, es el primero)` asignados a carriles.
fn lanes(sequence: &Sequence, line: &Range<usize>) -> Vec<(usize, Range<usize>, usize, bool)> {
    let mut pieces = Vec::new();
    for (k, f) in sequence.features.iter().enumerate() {
        for (r, range) in f.ranges.iter().enumerate() {
            let (s, e) = (range.start.max(line.start), range.end.min(line.end));
            if s < e {
                pieces.push((k, s..e, r == 0 && range.start >= line.start));
            }
        }
    }
    pieces.sort_by_key(|(_, r, _)| r.start);
    let mut ends: Vec<usize> = Vec::new();
    pieces
        .into_iter()
        .map(|(k, r, first)| {
            let lane = ends
                .iter()
                .position(|&end| end <= r.start)
                .unwrap_or(ends.len());
            if lane == ends.len() {
                ends.push(0);
            }
            ends[lane] = r.end;
            (k, r, lane, first)
        })
        .collect()
}

pub(crate) fn sequence_svg(
    sequence: &Sequence,
    view: &SeqViewState,
    width_px: f32,
    chars_per_line: usize,
) -> String {
    let cpl = chars_per_line.max(10);
    let residues: Vec<char> = sequence.residues.chars().collect();
    let total = residues.len();
    let two = sequence.kind != SeqKind::Protein;
    let rna = sequence.kind == SeqKind::Rna;
    let lines: Vec<Range<usize>> = (0..total)
        .step_by(cpl)
        .map(|s| s..(s + cpl).min(total))
        .collect();
    let selected = view
        .selection(total)
        .map(|s| s.ranges(total))
        .unwrap_or_default();

    let laid: Vec<_> = lines.iter().map(|l| lanes(sequence, l)).collect();
    let height_of = |i: usize| {
        let used = laid[i].iter().map(|p| p.2 + 1).max().unwrap_or(0);
        base_height(two) + used as f32 * LANE_H
    };
    let title_h = 28.0;
    let height = MARGIN * 2.0 + title_h + (0..lines.len()).map(height_of).sum::<f32>();
    let width = width_px.max(GUTTER + MARGIN * 2.0 + cpl as f32 * CW);

    let mut out = String::new();
    let _ = writeln!(out, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>");
    let _ = writeln!(
        out,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\">",
        w = n(width),
        h = n(height)
    );
    let _ = writeln!(out, "<title>{}</title>", xml_escape(&sequence.name));
    let _ = writeln!(
        out,
        "<rect x=\"0\" y=\"0\" width=\"{}\" height=\"{}\" fill=\"#ffffff\"/>",
        n(width),
        n(height)
    );
    let text = |out: &mut String,
                x: f32,
                y: f32,
                size: f32,
                mono: bool,
                fill: &str,
                s: &str,
                w: f32| {
        let family = if mono { "monospace" } else { "sans-serif" };
        let _ = writeln!(
            out,
            "<text x=\"{}\" y=\"{}\" font-size=\"{}\" font-family=\"{family}\" textLength=\"{}\" xml:space=\"preserve\" fill=\"{fill}\">{}</text>",
            n(x),
            n(y),
            n(size),
            n(w),
            xml_escape(s)
        );
    };
    let title = format!(
        "{} ({} {})",
        sequence.name,
        total,
        if two { "bp" } else { "aa" }
    );
    let w = title.chars().count() as f32 * 8.4;
    text(
        &mut out,
        MARGIN,
        MARGIN + 14.0,
        14.0,
        false,
        "#000000",
        &title,
        w,
    );

    let mut top = MARGIN + title_h;
    for (i, line) in lines.iter().enumerate() {
        let x0 = MARGIN + GUTTER;
        // Regla: marca y número cada 10 bases (posiciones de 1 en 1).
        let ruler_y = top + 11.0;
        for p in line.clone().filter(|p| (p + 1) % 10 == 0) {
            let x = x0 + (p - line.start) as f32 * CW + CW / 2.0;
            let label = (p + 1).to_string();
            let lw = label.len() as f32 * 5.4;
            text(
                &mut out,
                x - lw / 2.0,
                ruler_y - 3.0,
                9.0,
                true,
                "#666666",
                &label,
                lw,
            );
        }
        let _ = writeln!(
            out,
            "<line x1=\"{}\" y1=\"{y}\" x2=\"{}\" y2=\"{y}\" stroke=\"#999999\" stroke-width=\"0.5\"/>",
            n(x0),
            n(x0 + line.len() as f32 * CW),
            y = n(ruler_y)
        );
        let strand_y = top + ROW_H;
        let label = (line.start + 1).to_string();
        let lw = label.len() as f32 * 6.6;
        text(
            &mut out,
            x0 - 8.0 - lw,
            strand_y + 11.0,
            11.0,
            true,
            "#666666",
            &label,
            lw,
        );
        for r in &selected {
            let (s, e) = (r.start.max(line.start), r.end.min(line.end));
            if s < e {
                let _ = writeln!(
                    out,
                    "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" fill=\"#cfe3ff\"/>",
                    n(x0 + (s - line.start) as f32 * CW),
                    n(strand_y),
                    n((e - s) as f32 * CW),
                    n(base_height(two) - ROW_H - 10.0)
                );
            }
        }
        let top_strand: String = residues[line.clone()].iter().collect();
        let tw = line.len() as f32 * CW;
        text(
            &mut out,
            x0,
            strand_y + 11.0,
            12.0,
            true,
            "#000000",
            &top_strand,
            tw,
        );
        if two {
            let bottom: String = residues[line.clone()]
                .iter()
                .map(|&c| crate::analysis::iupac::complement(c, rna))
                .collect();
            text(
                &mut out,
                x0,
                strand_y + ROW_H + 11.0,
                12.0,
                true,
                "#777777",
                &bottom,
                tw,
            );
        }
        let feat_top = top + base_height(two) - 10.0;
        for (k, r, lane, first) in &laid[i] {
            let f = &sequence.features[*k];
            let y = feat_top + *lane as f32 * LANE_H;
            let x = x0 + (r.start - line.start) as f32 * CW;
            let bw = r.len() as f32 * CW;
            let color = display_color(f).gamma_multiply(0.7);
            let _ = writeln!(
                out,
                "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\"{}/>",
                n(x),
                n(y),
                n(bw),
                n(LANE_H - 2.0),
                paint("fill", color)
            );
            let fits = r.len().min(f.name.chars().count());
            if *first && fits > 0 {
                let name: String = f.name.chars().take(fits).collect();
                let nw = fits as f32 * 5.6;
                text(
                    &mut out,
                    x + 2.0,
                    y + LANE_H - 4.0,
                    9.0,
                    false,
                    "#000000",
                    &name,
                    nw.min(bw - 2.0).max(1.0),
                );
            }
        }
        top += height_of(i);
    }
    out.push_str("</svg>\n");
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{Feature, Strand};

    fn fixture() -> (Sequence, SeqViewState) {
        let mut s = Sequence::new_empty(SeqKind::Dna);
        s.name = "demo".into();
        s.residues = "ACGT".repeat(25);
        s.features.push(Feature {
            name: "myGene".into(),
            kind: "CDS".into(),
            strand: Strand::Forward,
            ranges: vec![5..30],
            qualifiers: Vec::new(),
        });
        let view = SeqViewState::new(&s);
        (s, view)
    }

    #[test]
    fn sequence_svg_has_one_block_per_line() {
        let (s, v) = fixture();
        let svg = sequence_svg(&s, &v, 900.0, 40);
        // 100 bases / 40 por línea = 3 líneas; cada una con hebra superior y complementaria.
        assert_eq!(svg.matches("fill=\"#000000\">ACGT").count(), 3, "{svg}");
        assert_eq!(svg.matches("fill=\"#777777\">TGCA").count(), 3);
        assert!(svg.contains(">41<") && svg.contains(">81<"));
    }

    #[test]
    fn sequence_svg_marks_feature_names() {
        let (s, v) = fixture();
        let svg = sequence_svg(&s, &v, 900.0, 40);
        assert!(svg.contains(">myGene</text>"), "{svg}");
        assert!(svg.starts_with("<?xml") && svg.trim_end().ends_with("</svg>"));
    }
}
