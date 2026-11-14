//! Utilidades de dibujo y texto de features: tooltip y letras de aminoácidos.

use eframe::egui::{self, Align2, Color32, FontId, Pos2, Rect, vec2};

use crate::analysis::codons::{codon_marks, codon_skip, protein_kda, translation_of};
use crate::model::Feature;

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

pub fn feature_tip(f: &Feature) -> String {
    let bp: usize = f.ranges.iter().map(|r| r.end - r.start).sum();
    let ranges = f
        .ranges
        .iter()
        .map(|r| format!("{}..{}", r.start + 1, r.end))
        .collect::<Vec<_>>()
        .join(", ");
    let mut s = format!("{} ({})\n{} = {} bp", f.name, f.strand.symbol(), ranges, bp);
    if let Some(fr) = f.qualifier("frame") {
        s.push_str(&format!(" · marco {fr}"));
    }
    if let Some(p) = translation_of(f) {
        s.push_str(&format!(
            "\n{} aminoácidos = {:.1} kDa",
            p.len(),
            protein_kda(p)
        ));
    }
    for (key, label) in [
        ("start_signal", "Inicio"),
        ("chance_e", "E esperado"),
        ("orf_verdict", "Veredicto"),
    ] {
        if let Some(v) = f.qualifier(key) {
            s.push_str(&format!("\n{label}: {v}"));
        }
    }
    s.push_str("\nHaz clic para seleccionar toda la feature");
    s
}
