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

/// Número del primer residuo de la traducción (`/number_from`; 1 si falta o no es un entero).
pub fn number_from(f: &Feature) -> i64 {
    f.qualifier("number_from")
        .and_then(|v| v.trim().parse().ok())
        .unwrap_or(1)
}

/// Divide la proteína en líneas de `per_line` residuos; cada una lleva el número de su primer
/// residuo, contando desde `first`.
pub fn numbered_lines(protein: &str, first: i64, per_line: usize) -> Vec<(i64, &str)> {
    let per_line = per_line.max(1);
    let cuts: Vec<usize> = protein
        .char_indices()
        .map(|(i, _)| i)
        .step_by(per_line)
        .chain([protein.len()])
        .collect();
    cuts.windows(2)
        .enumerate()
        .filter(|(_, w)| w[0] < w[1])
        .map(|(k, w)| (first + (k * per_line) as i64, &protein[w[0]..w[1]]))
        .collect()
}

/// Primer y último índice de codón (desde 0) de cada rango, en orden de lectura (también en la
/// hebra reversa, como `codon_marks`). Los rangos que caen enteros antes de `skip` no cuentan.
pub fn exon_codon_bounds(f: &Feature, skip: usize) -> Vec<(usize, usize)> {
    let ranges: Vec<_> = if f.strand == Strand::Reverse {
        f.ranges.iter().rev().collect()
    } else {
        f.ranges.iter().collect()
    };
    let mut off = 0;
    let mut out = Vec::new();
    for r in ranges {
        let len = r.end - r.start;
        if len > 0 && off + len > skip {
            out.push(((off.max(skip) - skip) / 3, (off + len - 1 - skip) / 3));
        }
        off += len;
    }
    out
}

/// Puntos de salto ribosómico: `(posición, desplazamiento)` entre rangos consecutivos, con
/// desplazamiento negativo si se solapan y positivo si hay hueco. La posición es la que acepta
/// `annotate_slippage` (hebra superior; en la reversa, el inicio del segundo rango en el documento).
pub fn slip_points(f: &Feature) -> Vec<(usize, i8)> {
    f.ranges
        .windows(2)
        .filter_map(|w| {
            let diff = w[1].start as i64 - w[0].end as i64;
            let at = if f.strand == Strand::Reverse {
                w[1].start
            } else {
                w[0].end
            };
            (diff != 0).then_some((at, diff.clamp(-127, 127) as i8))
        })
        .collect()
}

/// Reescribe una feature de un solo rango como `join` con solape (`shift` -1) o hueco (`shift` +1)
/// en la frontera `at` (índice de la primera base del segundo tramo, hebra superior) y añade
/// `/ribosomal_slippage`. `None` si no se puede: otro desplazamiento, varios rangos, un salto ya
/// anotado, o `at` sin bases a ambos lados.
/// shortcut: un punto de salto por feature, sin /transl_except ni parada reprogramada; la
/// traducción guardada en /translation gana al cálculo, y un rango que cruza el origen no se admite.
pub(crate) fn annotate_slippage(f: &Feature, at: usize, shift: i8, n: usize) -> Option<Feature> {
    if !matches!(shift, -1 | 1)
        || f.ranges.len() != 1
        || f.qualifier("ribosomal_slippage").is_some()
        || f.ranges[0].end > n
    {
        return None;
    }
    if f.strand == Strand::Reverse {
        // en el sentido de lectura la frontera espejada es n - at
        let m = annotate_slippage(&f.mirrored(n), n.checked_sub(at)?, shift, n)?;
        return Some(m.mirrored(n));
    }
    let r = &f.ranges[0];
    let second = if shift < 0 {
        at.checked_sub(1)?
    } else {
        at + 1
    };
    if at <= r.start || at >= r.end || second >= r.end || (shift < 0 && second < r.start) {
        return None;
    }
    let mut out = f.clone();
    out.ranges = vec![r.start..at, second..r.end];
    out.qualifiers
        .push(("ribosomal_slippage".into(), String::new()));
    Some(out)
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

/// Masa monoisotópica en Da (residuos + agua); ignora lo que no sea uno de los 20 residuos.
pub fn protein_mono_da(p: &str) -> f64 {
    p.bytes()
        .map(|c| match c.to_ascii_uppercase() {
            b'G' => 57.02146,
            b'A' => 71.03711,
            b'S' => 87.03203,
            b'P' => 97.05276,
            b'V' => 99.06841,
            b'T' => 101.04768,
            b'C' => 103.00919,
            b'L' | b'I' => 113.08406,
            b'N' => 114.04293,
            b'D' => 115.02694,
            b'Q' => 128.05858,
            b'K' => 128.09496,
            b'E' => 129.04259,
            b'M' => 131.04049,
            b'H' => 137.05891,
            b'F' => 147.06841,
            b'R' => 156.10111,
            b'Y' => 163.06333,
            b'W' => 186.07931,
            _ => 0.0,
        })
        .sum::<f64>()
        + 18.01056
}

/// Punto isoeléctrico con los pKa de EMBOSS; `None` si no hay residuos estándar.
pub fn isoelectric_point(p: &str) -> Option<f64> {
    let (mut c, mut d, mut e, mut h, mut k, mut r, mut y) = (0, 0, 0, 0, 0, 0, 0);
    let mut any = false;
    for b in p.bytes() {
        match b.to_ascii_uppercase() {
            b'C' => c += 1,
            b'D' => d += 1,
            b'E' => e += 1,
            b'H' => h += 1,
            b'K' => k += 1,
            b'R' => r += 1,
            b'Y' => y += 1,
            b'A' | b'F' | b'G' | b'I' | b'L' | b'M' | b'N' | b'P' | b'Q' | b'S' | b'T' | b'V'
            | b'W' => {}
            _ => continue,
        }
        any = true;
    }
    if !any {
        return None;
    }
    let pos = |ph: f64, pka: f64| 1.0 / (1.0 + 10f64.powf(ph - pka));
    let neg = |ph: f64, pka: f64| 1.0 / (1.0 + 10f64.powf(pka - ph));
    let charge = |ph: f64| {
        pos(ph, 7.5) - neg(ph, 3.6)
            + f64::from(h) * pos(ph, 6.5)
            + f64::from(k) * pos(ph, 10.8)
            + f64::from(r) * pos(ph, 12.5)
            - f64::from(c) * neg(ph, 8.5)
            - f64::from(d) * neg(ph, 3.9)
            - f64::from(e) * neg(ph, 4.1)
            - f64::from(y) * neg(ph, 10.1)
    };
    let (mut lo, mut hi) = (0.0, 14.0);
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        if charge(mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some((lo + hi) / 2.0)
}

/// Coeficiente de extinción a 280 nm (Pace 1995): (reducida, con cistinas).
pub fn extinction_280(p: &str) -> (u32, u32) {
    let count = |x: u8| p.bytes().filter(|b| b.to_ascii_uppercase() == x).count() as u32;
    let reduced = 5500 * count(b'W') + 1490 * count(b'Y');
    (reduced, reduced + 125 * (count(b'C') / 2))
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

    #[test]
    fn mono_mass() {
        assert!((protein_mono_da("ACDEFGHIKLMNPQRSTVWY") - 2394.12488).abs() < 1e-3);
        assert!((protein_mono_da("G") - 75.03202).abs() < 1e-3);
        assert!((protein_mono_da("") - 18.01056).abs() < 1e-3);
    }

    #[test]
    fn isoelectric_points() {
        let pi = |p| isoelectric_point(p).unwrap();
        assert!((pi("G") - 5.55).abs() < 1e-2);
        assert!((pi("ACDEFGHIKLMNPQRSTVWY") - 6.97).abs() < 1e-2);
        assert!((pi("KKKK") - 11.28).abs() < 1e-2);
        assert!((pi("DDDD") - 3.23).abs() < 1e-2);
        assert!((pi("MASWYCCK") - 7.80).abs() < 1e-2);
        assert_eq!(isoelectric_point(""), None);
        assert_eq!(isoelectric_point("G*"), isoelectric_point("G"));
        assert_eq!(isoelectric_point("masw"), isoelectric_point("MASW"));
    }

    #[test]
    fn extinction() {
        assert_eq!(extinction_280("MASWYCCK"), (6990, 7115));
        assert_eq!(extinction_280("ACDEFGHIKLMNPQRSTVWY"), (6990, 6990));
        assert_eq!(extinction_280("G"), (0, 0));
    }

    fn feature(strand: Strand, ranges: Vec<std::ops::Range<usize>>) -> Feature {
        Feature {
            name: "f".into(),
            kind: "CDS".into(),
            strand,
            ranges,
            qualifiers: vec![],
        }
    }

    #[test]
    fn numbered_lines_start_at_the_custom_number() {
        assert_eq!(
            numbered_lines("ABCDEFG", 10, 3),
            vec![(10, "ABC"), (13, "DEF"), (16, "G")]
        );
        assert!(numbered_lines("", 1, 3).is_empty());
    }

    #[test]
    fn a_missing_number_from_starts_at_one() {
        let mut f = feature(Strand::Forward, vec![0..3]);
        assert_eq!(number_from(&f), 1);
        f.qualifiers = vec![("number_from".into(), "x".into())];
        assert_eq!(number_from(&f), 1);
        f.qualifiers = vec![("number_from".into(), " -5 ".into())];
        assert_eq!(number_from(&f), -5);
    }

    #[test]
    fn exon_bounds_split_a_join_at_codon_level() {
        let f = feature(Strand::Forward, vec![0..3, 10..19]);
        assert_eq!(exon_codon_bounds(&f, 0), vec![(0, 0), (1, 3)]);
        assert_eq!(exon_codon_bounds(&f, 1), vec![(0, 0), (0, 3)]);
    }

    #[test]
    fn exon_bounds_follow_the_reverse_strand() {
        let f = feature(Strand::Reverse, vec![0..3, 10..19]);
        assert_eq!(exon_codon_bounds(&f, 0), vec![(0, 2), (3, 3)]);
    }

    #[test]
    fn slip_points_report_overlap_and_gap() {
        let f = feature(Strand::Forward, vec![0..10, 9..20]);
        assert_eq!(slip_points(&f), vec![(10, -1)]);
        let g = feature(Strand::Forward, vec![0..10, 11..20]);
        assert_eq!(slip_points(&g), vec![(10, 1)]);
        assert!(slip_points(&feature(Strand::Forward, vec![0..10, 10..20])).is_empty());
    }

    #[test]
    fn annotating_slippage_rewrites_the_ranges() {
        let f = feature(Strand::Forward, vec![0..20]);
        let o = annotate_slippage(&f, 10, -1, 30).unwrap();
        assert_eq!(o.ranges, vec![0..10, 9..20]);
        assert_eq!(o.qualifier("ribosomal_slippage"), Some(""));
        assert_eq!(slip_points(&o), vec![(10, -1)]);
        let g = annotate_slippage(&f, 10, 1, 30).unwrap();
        assert_eq!(g.ranges, vec![0..10, 11..20]);
        assert_eq!(slip_points(&g), vec![(10, 1)]);
    }

    #[test]
    fn a_join_with_one_overlapping_base_translates_with_the_minus_one_shift() {
        // 0..6 + 5..11 lee ATGAAA + AAGGGT... concatenado: la base 5 se lee dos veces
        let top = "ATGAAAGGGTT";
        let f = annotate_slippage(&feature(Strand::Forward, vec![0..11]), 6, -1, 11).unwrap();
        let read: String = f.ranges.iter().map(|r| &top[r.clone()]).collect();
        assert_eq!(read, "ATGAAAAGGGTT");
    }

    #[test]
    fn slippage_on_the_reverse_strand_mirrors_the_position() {
        let f = feature(Strand::Reverse, vec![0..20]);
        let o = annotate_slippage(&f, 10, -1, 30).unwrap();
        assert_eq!(o.ranges, vec![0..11, 10..20]);
        assert_eq!(slip_points(&o), vec![(10, -1)]);
        let g = annotate_slippage(&f, 10, 1, 30).unwrap();
        assert_eq!(g.ranges, vec![0..9, 10..20]);
        assert_eq!(slip_points(&g), vec![(10, 1)]);
        assert_eq!(g.strand, Strand::Reverse);
    }

    #[test]
    fn annotating_slippage_outside_the_feature_is_refused() {
        let f = feature(Strand::Forward, vec![5..20]);
        for at in [5, 4, 20, 25] {
            assert!(annotate_slippage(&f, at, -1, 30).is_none(), "{at}");
        }
        assert!(annotate_slippage(&f, 19, 1, 30).is_none());
        assert!(annotate_slippage(&f, 10, 2, 30).is_none());
        let twice = annotate_slippage(&f, 10, 1, 30).unwrap();
        assert!(annotate_slippage(&twice, 15, 1, 30).is_none());
    }
}
