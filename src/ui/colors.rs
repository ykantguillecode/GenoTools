//! Colores de features y ORFs.

use eframe::egui::Color32;

use crate::analysis::codons::is_orf_kind;
use crate::analysis::orf_score::Verdict;
use crate::model::{Feature, Strand};

pub fn feature_color(kind: &str) -> Color32 {
    match kind {
        "CDS" => Color32::from_rgb(120, 190, 120),
        "gene" => Color32::from_rgb(140, 170, 220),
        "promoter" => Color32::from_rgb(240, 170, 80),
        "terminator" => Color32::from_rgb(220, 110, 110),
        "rep_origin" => Color32::from_rgb(170, 140, 210),
        "primer_bind" => Color32::from_rgb(110, 200, 200),
        "misc_feature" => Color32::from_rgb(190, 190, 190),
        "ORF" => Color32::from_rgb(200, 185, 235),
        "ORF_partial" => Color32::from_rgb(225, 215, 245),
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

/// Color de un ORF según hebra y marco (+1..+3 / −1..−3), pensado para tema oscuro.
fn orf_color(f: &Feature) -> Color32 {
    const FWD: [(u8, u8, u8); 3] = [(240, 170, 80), (236, 198, 96), (226, 146, 98)];
    const REV: [(u8, u8, u8); 3] = [(120, 192, 120), (104, 202, 162), (152, 196, 100)];
    let frame = f
        .qualifier("frame")
        .and_then(|v| v.trim().parse::<i32>().ok())
        .unwrap_or(1);
    let k = (frame.unsigned_abs() as usize).clamp(1, 3) - 1;
    let (r, g, b) = if f.strand == Strand::Reverse {
        REV[k]
    } else {
        FWD[k]
    };
    let c = Color32::from_rgb(r, g, b);
    if f.qualifier("orf_verdict") == Some(Verdict::Unlikely.label()) {
        c.gamma_multiply(0.55)
    } else {
        c
    }
}

/// Color de un feature en cualquier vista: los ORFs usan hebra, marco y veredicto.
pub fn display_color(f: &Feature) -> Color32 {
    if is_orf_kind(&f.kind) {
        orf_color(f)
    } else {
        feature_color(&f.kind)
    }
}
