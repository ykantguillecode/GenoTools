//! Utilidades de dibujo y texto de features: tooltip y letras de aminoácidos.

use eframe::egui::{self, Align2, Color32, FontId, Pos2, Rect, Shape, Stroke, vec2};

use crate::analysis::codons::{codon_marks, codon_skip, protein_kda, translation_of};
use crate::analysis::orf::qualifier;
use crate::model::{Feature, Sequence, format_location};

/// Half-width of an insertion site's hit area, in points.
pub(crate) const INSERTION_REACH: f32 = 4.0;

/// Feature under the pointer among those `in_lane`. Insertion sites go first:
/// they are thin and may sit on the edge of a neighbor. `near(p)` says whether
/// the pointer is within reach of the boundary before base `p`.
pub(crate) fn feature_hit(
    features: &[Feature],
    in_lane: impl Fn(usize) -> bool,
    base: usize,
    near: impl Fn(usize) -> bool,
) -> Option<(usize, &Feature)> {
    let lane = || features.iter().enumerate().filter(|(i, _)| in_lane(*i));

    lane()
        .find(|(_, f)| f.ranges.iter().any(|r| r.is_empty() && near(r.start)))
        .or_else(|| lane().find(|(_, f)| f.ranges.iter().any(|r| r.contains(&base))))
}

/// 2 pt line from `cap` to `foot` with a small triangle at `cap`.
pub(crate) fn draw_insertion(painter: &egui::Painter, cap: Pos2, foot: Pos2, color: Color32) {
    let along = (foot - cap).normalized() * 5.0;
    let across = along.rot90() * 0.8;
    painter.line_segment([cap, foot], Stroke::new(2.0, color));
    painter.add(Shape::convex_polygon(
        vec![cap - across, cap + across, cap + along],
        color,
        Stroke::NONE,
    ));
}

/// Letras de aminoácidos (y cuadro rojo de parada) de un feature con traducción.
/// `cx_of` da la x del centro de la base `pos`; [lo, hi) es el tramo visible.
pub struct CodonStyle<'a> {
    pub cx_of: &'a dyn Fn(usize) -> f32,
    pub ym: f32,
    pub half_h: f32,
    pub font: &'a FontId,
    pub cw: f32,
}

pub fn draw_codon_letters(
    p: &egui::Painter,
    f: &Feature,
    lo: usize,
    hi: usize,
    style: CodonStyle<'_>,
) {
    let CodonStyle {
        cx_of,
        ym,
        half_h,
        font,
        cw,
    } = style;

    let Some(prot) = translation_of(f) else {
        return;
    };
    let ink = Color32::from_black_alpha(230);
    for (pos, k) in codon_marks(f, lo, hi, codon_skip(f)) {
        let cx = cx_of(pos);
        match prot.as_bytes().get(k) {
            Some(&a) => {
                p.text(
                    Pos2::new(cx, ym),
                    Align2::CENTER_CENTER,
                    (a as char).to_string(),
                    font.clone(),
                    ink,
                );
            }
            None if k == prot.len() => {
                let r =
                    Rect::from_center_size(Pos2::new(cx, ym), vec2(cw * 0.9, half_h * 2.0 - 2.0));
                p.rect_filled(
                    r,
                    egui::CornerRadius::same(2),
                    Color32::from_rgb(214, 56, 50),
                );
                p.text(
                    r.center(),
                    Align2::CENTER_CENTER,
                    "*",
                    font.clone(),
                    Color32::WHITE,
                );
            }
            None => {}
        }
    }
}

pub fn feature_tip(f: &Feature, sequence: &Sequence) -> String {
    let bp: usize = f.ranges.iter().map(|r| r.end - r.start).sum();
    let ranges = format_location(&f.ranges, sequence.len(), sequence.topology);
    let mut s = trf!(
        "{} ({})\n{} = {} bp",
        "{} ({})\n{} = {} pb",
        f.name,
        f.strand.symbol(),
        ranges,
        bp
    );
    if let Some(fr) = f.qualifier(qualifier::FRAME) {
        s.push_str(&trf!(" · frame {fr}", " · marco {fr}"));
    }
    if let Some(p) = translation_of(f) {
        s.push_str(&trf!(
            "\n{} amino acids = {:.1} kDa",
            "\n{} aminoácidos = {:.1} kDa",
            p.len(),
            protein_kda(p)
        ));
    }
    for (at, shift) in crate::analysis::codons::slip_points(f) {
        s.push_str(&trf!(
            "\nRibosomal slip at {} ({shift:+})",
            "\nSalto ribosómico en {} ({shift:+})",
            at + 1
        ));
    }
    for (key, label) in [
        (qualifier::START_SIGNAL, tr!("Start", "Inicio")),
        (qualifier::CHANCE_E, tr!("Expected E", "E esperado")),
        (qualifier::VERDICT, tr!("Verdict", "Veredicto")),
    ] {
        if let Some(v) = f.qualifier(key) {
            s.push_str(&format!("\n{label}: {v}"));
        }
    }
    if f.selectable_span(sequence.len()).is_some() {
        s.push_str(tr!(
            "\nClick to select the whole feature",
            "\nHaz clic para seleccionar toda la feature"
        ));
    }
    s.push_str(tr!(
        "\nRight-click for more options",
        "\nClic derecho para más opciones"
    ));
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn insertion_wins_over_its_neighbor_only_within_reach() {
        let feature = |range| Feature {
            ranges: crate::model::single_range(range),
            ..crate::ui::feature_menu::selection_feature_ranges(vec![0..1])
        };
        let features = [feature(5..10), feature(5..5)];
        let hit = |lane: bool, near: bool| {
            feature_hit(&features, |i| lane || i == 0, 6, |at| near && at == 5).map(|(i, _)| i)
        };
        assert_eq!(hit(true, true), Some(1));
        assert_eq!(hit(true, false), Some(0));
        assert_eq!(hit(false, true), Some(0), "other lanes are ignored");
    }
}
