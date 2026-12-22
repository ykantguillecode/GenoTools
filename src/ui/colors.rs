//! Colores de features y ORFs.

use eframe::egui::Color32;

use crate::analysis::codons::is_orf_kind;
use crate::analysis::orf::qualifier;
use crate::analysis::orf_score::Verdict;
use crate::model::{Feature, Strand};
use crate::ui::theme::Palette;

pub fn feature_color(kind: &str) -> Color32 {
    if let Some([r, g, b]) = crate::ui::settings::custom_kind_color(kind) {
        return Color32::from_rgb(r, g, b);
    }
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

pub(crate) fn base_color(base: u8, p: &Palette) -> Color32 {
    match base {
        b'A' => Color32::from_rgb(100, 200, 120),        // green
        b'T' | b'U' => Color32::from_rgb(235, 105, 105), // red
        b'G' => Color32::from_rgb(240, 185, 75),         // yellow
        b'C' => Color32::from_rgb(95, 155, 240),         // blue
        _ => p.fg_subtle,
    }
}

/// Hidrofobicidad por el signo del índice de Kyte-Doolittle (1982, J. Mol. Biol. 157:105).
/// Positivos: I V L F C M A; el resto es negativo (W −0.9, G −0.4 incluidos).
pub(crate) fn hydropathy_color(aa: u8, p: &Palette) -> Color32 {
    match aa {
        b'I' | b'V' | b'L' | b'F' | b'C' | b'M' | b'A' => Color32::from_rgb(240, 150, 70),
        b'G' | b'W' | b'P' | b'S' | b'T' | b'Y' | b'H' | b'N' | b'Q' | b'D' | b'E' | b'K'
        | b'R' => Color32::from_rgb(95, 155, 240),
        _ => p.fg_subtle,
    }
}

/// Carga neta a pH 7: K y R positivos, D y E negativos. H (pKa ~6) se deja neutra.
pub(crate) fn charge_color(aa: u8, p: &Palette) -> Color32 {
    match aa {
        b'K' | b'R' => Color32::from_rgb(95, 155, 240),
        b'D' | b'E' => Color32::from_rgb(235, 105, 105),
        _ => p.fg_subtle,
    }
}

/// Color de un ORF según hebra y marco (+1..+3 / −1..−3), pensado para tema oscuro.
fn orf_color(f: &Feature) -> Color32 {
    const FWD: [(u8, u8, u8); 3] = [(240, 170, 80), (236, 198, 96), (226, 146, 98)];
    const REV: [(u8, u8, u8); 3] = [(120, 192, 120), (104, 202, 162), (152, 196, 100)];
    let frame = f
        .qualifier(qualifier::FRAME)
        .and_then(|v| v.trim().parse::<i32>().ok())
        .unwrap_or(1);
    let k = (frame.unsigned_abs() as usize).clamp(1, 3) - 1;
    let (r, g, b) = if f.strand == Strand::Reverse {
        REV[k]
    } else {
        FWD[k]
    };
    let c = Color32::from_rgb(r, g, b);
    if f.qualifier(qualifier::VERDICT) == Some(Verdict::Unlikely.label()) {
        c.gamma_multiply(0.55)
    } else {
        c
    }
}

/// Color estable por nombre de ancestro (matiz a partir de un hash FNV-1a del nombre).
pub fn ancestor_color(name: &str) -> Color32 {
    let hash = u64::from_str_radix(&crate::model::provenance::fingerprint(name), 16).unwrap_or(0);
    let hue = (hash % 360) as f32 / 360.0;
    Color32::from(eframe::egui::ecolor::Hsva::new(hue, 0.5, 0.85, 1.0))
}

/// Color de un feature en cualquier vista: los ORFs usan hebra, marco y veredicto.
pub fn display_color(f: &Feature) -> Color32 {
    if f.kind == "ancestry" {
        ancestor_color(f.qualifier("ancestor").unwrap_or(&f.name))
    } else if is_orf_kind(&f.kind) {
        orf_color(f)
    } else {
        feature_color(&f.kind)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ui::settings::{FeatureKind, Settings, set_current};

    fn pal() -> Palette {
        Palette::DARK
    }

    #[test]
    fn ancestry_colours_are_stable_per_ancestor_name() {
        assert_eq!(ancestor_color("pUC19"), ancestor_color("pUC19"));
        assert_ne!(ancestor_color("pUC19"), ancestor_color("insert"));
        let feature = |name: &str| Feature {
            name: "x".to_owned(),
            kind: "ancestry".to_owned(),
            strand: Strand::Forward,
            ranges: vec![0..1],
            qualifiers: vec![("ancestor".to_owned(), name.to_owned())],
        };
        assert_eq!(display_color(&feature("pUC19")), ancestor_color("pUC19"));
    }

    #[test]
    fn nucleotide_colours_cover_acgtu() {
        let p = pal();
        let all = b"ACGT".map(|b| base_color(b, &p));
        for (i, c) in all.iter().enumerate() {
            assert_ne!(*c, p.fg_subtle);
            assert!(all[i + 1..].iter().all(|o| o != c));
        }
        assert_eq!(base_color(b'U', &p), base_color(b'T', &p));
        assert_eq!(base_color(b'N', &p), p.fg_subtle);
    }

    #[test]
    fn hydropathy_follows_the_kyte_doolittle_sign() {
        let p = pal();
        let kd = [
            (b'A', 1.8),
            (b'R', -4.5),
            (b'N', -3.5),
            (b'D', -3.5),
            (b'C', 2.5),
            (b'Q', -3.5),
            (b'E', -3.5),
            (b'G', -0.4),
            (b'H', -3.2),
            (b'I', 4.5),
            (b'L', 3.8),
            (b'K', -3.9),
            (b'M', 1.9),
            (b'F', 2.8),
            (b'P', -1.6),
            (b'S', -0.8),
            (b'T', -0.7),
            (b'W', -0.9),
            (b'Y', -1.3),
            (b'V', 4.2),
        ];
        let (hydrophobic, hydrophilic) = (hydropathy_color(b'I', &p), hydropathy_color(b'R', &p));
        assert_ne!(hydrophobic, hydrophilic);
        for (aa, value) in kd {
            let expected = if value > 0.0 {
                hydrophobic
            } else {
                hydrophilic
            };
            assert_eq!(hydropathy_color(aa, &p), expected, "{}", aa as char);
        }
        assert_eq!(hydropathy_color(b'*', &p), p.fg_subtle);
    }

    #[test]
    fn charge_marks_k_r_d_e_only() {
        let p = pal();
        for aa in b"ACDEFGHIKLMNPQRSTVWY" {
            let marked = charge_color(*aa, &p) != p.fg_subtle;
            assert_eq!(marked, b"KRDE".contains(aa), "{}", *aa as char);
        }
        assert_eq!(charge_color(b'K', &p), charge_color(b'R', &p));
        assert_eq!(charge_color(b'D', &p), charge_color(b'E', &p));
        assert_ne!(charge_color(b'K', &p), charge_color(b'D', &p));
    }

    #[test]
    fn custom_kind_colour_overrides_the_palette() {
        let before = feature_color("CDS");
        assert_ne!(before, Color32::from_rgb(1, 2, 3));
        set_current(Settings {
            feature_kinds: vec![
                FeatureKind {
                    name: "CDS".into(),
                    color: [1, 2, 3],
                },
                FeatureKind {
                    name: "my_part".into(),
                    color: [4, 5, 6],
                },
            ],
            ..Settings::default()
        });
        assert_eq!(feature_color("CDS"), Color32::from_rgb(1, 2, 3));
        assert_eq!(feature_color("my_part"), Color32::from_rgb(4, 5, 6));
        assert_eq!(feature_color("gene"), Color32::from_rgb(140, 170, 220));
    }
}
