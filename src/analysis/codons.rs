//! Utilidades sobre features con traducción: ORFs, CDS, codones y masa proteica.

use crate::model::{Feature, Strand};

pub fn is_orf_kind(kind: &str) -> bool {
    kind.starts_with("ORF")
}

/// Traducción guardada en el feature (ORFs detectados y CDS anotadas).
pub fn translation_of(f: &Feature) -> Option<&str> {
    if is_orf_kind(&f.kind) || f.kind == "CDS" {
        f.qualifier("translation").filter(|t| !t.is_empty())
    } else {
        None
    }
}

/// Bases que se saltan al principio de la lectura (codon_start de una CDS).
pub fn codon_skip(f: &Feature) -> usize {
    if f.kind == "CDS" {
        f.qualifier("codon_start")
            .and_then(|v| v.trim().parse::<usize>().ok())
            .map_or(0, |c| c.clamp(1, 3) - 1)
    } else {
        0
    }
}

/// Codones cuya base central cae en [bs, be): (posición de esa base, índice de codón).
/// El índice cuenta en orden de lectura, también en la hebra reversa.
pub fn codon_marks(f: &Feature, bs: usize, be: usize, skip: usize) -> Vec<(usize, usize)> {
    let total: usize = f.ranges.iter().map(|r| r.end - r.start).sum();
    let mut out = Vec::new();
    let mut off = 0;
    for r in &f.ranges {
        for pos in r.start.max(bs)..r.end.min(be) {
            let j = off + pos - r.start;
            let i = if f.strand == Strand::Reverse {
                total - 1 - j
            } else {
                j
            };
            if i >= skip && (i - skip) % 3 == 1 {
                out.push((pos, (i - skip) / 3));
            }
        }
        off += r.end - r.start;
    }
    out
}

/// Masa molecular media en kDa (residuos + agua).
pub fn protein_kda(p: &str) -> f32 {
    let da: f32 = p
        .chars()
        .map(|c| match c {
            'A' => 71.079,
            'R' => 156.188,
            'N' => 114.104,
            'D' => 115.089,
            'C' => 103.139,
            'E' => 129.116,
            'Q' => 128.131,
            'G' => 57.052,
            'H' => 137.141,
            'I' | 'L' => 113.159,
            'K' => 128.174,
            'M' => 131.193,
            'F' => 147.177,
            'P' => 97.117,
            'S' => 87.078,
            'T' => 101.105,
            'W' => 186.213,
            'Y' => 163.176,
            'V' => 99.133,
            _ => 0.0,
        })
        .sum::<f32>()
        + 18.015;
    da / 1000.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn orf_kinds() {
        assert!(is_orf_kind("ORF"));
        assert!(is_orf_kind("ORF_partial"));
        assert!(!is_orf_kind("CDS"));
    }

    #[test]
    fn kda_of_glycine_is_residue_plus_water() {
        assert!((protein_kda("G") - 0.075067).abs() < 1e-5);
        assert!((protein_kda("") - 0.018015).abs() < 1e-6);
    }
}
