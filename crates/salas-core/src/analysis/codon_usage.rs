//! Tablas de uso de codones: lectura tolerante, RSCU y elección de codones sinónimos.

use crate::analysis::genetic_code::GeneticCode;
use crate::analysis::translate::codon_index;

pub const TABLE_LEN: usize = 64;
const MIN_CODONS: usize = 32;

/// Peso (frecuencia) de cada codón en el orden de índice NCBI (`16*b1 + 4*b2 + b3`, T C A G).
#[derive(Clone, Debug, PartialEq)]
pub struct CodonWeights(pub [f32; TABLE_LEN]);

/// Texto del codón (`index` en orden NCBI) con T, p. ej. 0 -> "TTT".
pub fn codon_text(index: usize) -> String {
    (0..3)
        .map(|i| b"TCAG"[index >> (4 - 2 * i) & 3] as char)
        .collect()
}

/// Lee Kazusa, TSV, CSV o JSON: cada triplete ACGTU aislado toma el primer número que le sigue
/// (antes del siguiente triplete). Pide al menos 32 codones distintos.
pub fn parse(text: &str) -> Result<CodonWeights, String> {
    let mut w = [0f32; TABLE_LEN];
    let mut seen = [false; TABLE_LEN];
    let mut pending: Option<usize> = None;
    let tokens = text
        .split(|c: char| !(c.is_ascii_alphanumeric() || c == '.'))
        .filter(|t| !t.is_empty());
    for tok in tokens {
        let b = tok.as_bytes();
        if let [x, y, z] = *b
            && let Some(i) = codon_index(x, y, z)
        {
            pending = Some(i);
        } else if let Some(i) = pending
            && let Ok(v) = tok.parse::<f32>()
            && v.is_finite()
        {
            if !seen[i] {
                seen[i] = true;
                w[i] = v;
            }
            pending = None;
        }
    }
    let n = seen.iter().filter(|s| **s).count();
    if n < MIN_CODONS {
        return Err(trf!(
            "Only {} codons found; at least 32 are needed.",
            "Solo se encontraron {} codones; hacen falta al menos 32.",
            n
        ));
    }
    if w.iter().sum::<f32>() <= 0.0 {
        return Err(tr!("All weights are zero.", "Todos los pesos son cero.").to_owned());
    }
    Ok(CodonWeights(w))
}

/// Mínimo de codones para que una tabla calculada del propio documento sirva.
const MIN_CDS_CODONS: usize = 100;

/// Cuenta los codones de sentido de los CDS de `sequence` (en su hebra, con `codon_start`; los
/// `join` se concatenan y los cruces del origen ya vienen como rangos) y los normaliza a por mil.
/// Devuelve los pesos y los codones contados. Los codones incompletos, con bases ambiguas y los
/// de parada no cuentan.
pub fn weights_from_cds(
    sequence: &crate::model::Sequence,
    code: &GeneticCode,
) -> Result<(CodonWeights, usize), String> {
    use crate::model::{SeqKind, Strand};
    let rna = sequence.kind == SeqKind::Rna;
    let mut counts = [0f32; TABLE_LEN];
    let mut total = 0usize;
    let mut found_cds = false;
    for feature in sequence.features.iter().filter(|f| f.kind == "CDS") {
        let mut bases = String::new();
        for range in &feature.ranges {
            if let Some(part) = sequence.residues.get(range.clone()) {
                bases.push_str(part);
            }
        }
        if bases.is_empty() {
            continue;
        }
        found_cds = true;
        if feature.strand == Strand::Reverse {
            bases = crate::analysis::iupac::reverse_complement(&bases, rna);
        }
        let skip = crate::analysis::codons::codon_skip(feature).min(bases.len());
        for codon in bases.as_bytes()[skip..].as_chunks::<3>().0 {
            if let Some(i) = codon_index(codon[0], codon[1], codon[2])
                && !code.is_stop(i)
            {
                counts[i] += 1.0;
                total += 1;
            }
        }
    }
    if !found_cds {
        return Err(tr!(
            "This document has no CDS features.",
            "Este documento no tiene CDS."
        )
        .to_owned());
    }
    if total < MIN_CDS_CODONS {
        return Err(trf!(
            "Only {} codons in the CDS; at least {} are needed.",
            "Solo hay {} codones en los CDS; hacen falta al menos {}.",
            total,
            MIN_CDS_CODONS
        ));
    }
    for c in &mut counts {
        *c = *c * 1000.0 / total as f32;
    }
    Ok((CodonWeights(counts), total))
}

impl CodonWeights {
    /// Codones sinónimos de `aa` en `code`.
    fn group<'a>(code: &'a GeneticCode, aa: char) -> impl Iterator<Item = usize> + 'a {
        (0..TABLE_LEN).filter(move |&i| code.aa(i) == aa)
    }

    /// Uso relativo: peso / media de los sinónimos (1.0 si el grupo no tiene peso).
    pub fn rscu(&self, code: &GeneticCode) -> [f32; TABLE_LEN] {
        let mut out = [1.0; TABLE_LEN];
        for (i, value) in out.iter_mut().enumerate() {
            let (n, sum) =
                Self::group(code, code.aa(i)).fold((0, 0.0), |(n, s), j| (n + 1, s + self.0[j]));
            if sum > 0.0 {
                *value = self.0[i] * n as f32 / sum;
            }
        }
        out
    }

    /// Codón más frecuente de `aa` (el primero en caso de empate); `None` si no hay codones.
    pub fn best(&self, code: &GeneticCode, aa: char) -> Option<usize> {
        Self::group(code, aa).reduce(|a, b| if self.0[b] > self.0[a] { b } else { a })
    }

    /// Codón de `aa` elegido al azar con probabilidad proporcional al peso (SplitMix64 sobre `seed`).
    pub fn pick(&self, code: &GeneticCode, aa: char, seed: &mut u64) -> Option<usize> {
        let group: Vec<usize> = Self::group(code, aa).collect();
        let first = *group.first()?;
        *seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = *seed;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        let r = ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64;
        let total: f64 = group.iter().map(|&i| f64::from(self.0[i])).sum();
        if total <= 0.0 {
            return Some(group[(r * group.len() as f64) as usize]);
        }
        let mut acc = 0.0;
        for &i in &group {
            acc += f64::from(self.0[i]);
            if r * total < acc {
                return Some(i);
            }
        }
        Some(*group.last().unwrap_or(&first))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::genetic_code::CODES;

    fn table(f: impl Fn(usize) -> f32, sep: &str) -> String {
        (0..64)
            .map(|i| format!("{}{sep}{}", codon_text(i), f(i)))
            .collect::<Vec<_>>()
            .join("\n")
    }

    #[test]
    fn parses_kazusa_style_lines() {
        let t =
            "UUU 17.6(   714298)  UCU 15.2(   618711)  UAU 12.2(   495699)  UGU 10.6(   430311)\n"
                .to_string()
                + &(4..64)
                    .map(|i| format!("{} {}.5( 100)", codon_text(i).replace('T', "U"), i))
                    .collect::<Vec<_>>()
                    .join("  ");
        let w = parse(&t).unwrap();
        assert_eq!(w.0[0], 17.6);
        assert_eq!(w.0[codon_index(b'U', b'C', b'U').unwrap()], 15.2);
        assert_eq!(w.0[10], 10.5);
    }

    #[test]
    fn parses_json_and_tsv() {
        let tsv = format!("codon\tfreq\n{}", table(|i| i as f32 + 1.0, "\t"));
        let json = format!(
            "{{{}}}",
            (0..64)
                .map(|i| format!("\"{}\": {}", codon_text(i), i + 1))
                .collect::<Vec<_>>()
                .join(", ")
        );
        let csv = table(|i| i as f32 + 1.0, ",");
        for t in [tsv, json, csv] {
            let w = parse(&t).unwrap();
            assert_eq!((w.0[0], w.0[63]), (1.0, 64.0));
        }
    }

    #[test]
    fn rejects_a_text_with_too_few_codons() {
        assert!(parse("ATG 1\nTGG 2\nhello").is_err());
        assert!(parse("").is_err());
    }

    #[test]
    fn rscu_of_a_flat_table_is_one() {
        let r = CodonWeights([5.0; 64]).rscu(&CODES[0]);
        assert!(r.iter().all(|v| (v - 1.0).abs() < 1e-6));
    }

    #[test]
    fn best_codon_follows_the_weights() {
        let mut w = CodonWeights([1.0; 64]);
        let ctg = codon_index(b'C', b'T', b'G').unwrap();
        w.0[ctg] = 9.0;
        assert_eq!(w.best(&CODES[0], 'L'), Some(ctg));
        assert_eq!(w.best(&CODES[0], 'M'), codon_index(b'A', b'T', b'G'));
        assert_eq!(w.best(&CODES[0], 'Z'), None);
        assert!(w.rscu(&CODES[0])[ctg] > 1.0);
    }

    #[test]
    fn weighted_pick_is_deterministic_for_a_seed() {
        let mut w = CodonWeights([0.0; 64]);
        let (gcc, gca) = (
            codon_index(b'G', b'C', b'C').unwrap(),
            codon_index(b'G', b'C', b'A').unwrap(),
        );
        w.0[gcc] = 3.0;
        w.0[gca] = 1.0;
        let run = |s: u64| {
            let mut seed = s;
            (0..200)
                .map(|_| w.pick(&CODES[0], 'A', &mut seed).unwrap())
                .collect::<Vec<_>>()
        };
        assert_eq!(run(7), run(7));
        let r = run(7);
        assert!(r.iter().all(|&i| i == gcc || i == gca));
        assert!(r.iter().filter(|&&i| i == gcc).count() > 100);
        assert_eq!(w.pick(&CODES[0], 'Z', &mut 1), None);
    }

    fn doc_with_cds(residues: &str, strand: crate::model::Strand) -> crate::model::Sequence {
        use crate::model::{Feature, SeqKind, Sequence, single_range};
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = residues.to_owned();
        sequence.features.push(Feature {
            name: "cds".into(),
            kind: "CDS".into(),
            strand,
            ranges: single_range(0..residues.len()),
            qualifiers: Vec::new(),
        });
        sequence
    }

    #[test]
    fn weights_from_cds_counts_only_complete_codons() {
        // 120 GCT, un TAA de parada y 2 bases sueltas: solo cuentan los 120 GCT.
        let residues = format!("{}TAAGC", "GCT".repeat(120));
        let sequence = doc_with_cds(&residues, crate::model::Strand::Forward);
        let (w, n) = weights_from_cds(&sequence, &CODES[0]).unwrap();
        assert_eq!(n, 120);
        assert_eq!(w.0[codon_index(b'G', b'C', b'T').unwrap()], 1000.0);
        assert_eq!(w.0[codon_index(b'T', b'A', b'A').unwrap()], 0.0);
    }

    #[test]
    fn weights_from_cds_uses_the_reverse_strand_of_a_complement_feature() {
        // AGC es el complemento inverso de GCT.
        let sequence = doc_with_cds(&"AGC".repeat(120), crate::model::Strand::Reverse);
        let (w, n) = weights_from_cds(&sequence, &CODES[0]).unwrap();
        assert_eq!(n, 120);
        assert_eq!(w.0[codon_index(b'G', b'C', b'T').unwrap()], 1000.0);
    }

    #[test]
    fn weights_from_cds_rejects_a_document_without_cds() {
        let mut sequence = doc_with_cds(&"GCT".repeat(120), crate::model::Strand::Forward);
        sequence.features.clear();
        assert!(weights_from_cds(&sequence, &CODES[0]).is_err());
    }

    #[test]
    fn weights_from_cds_warns_about_too_few_codons() {
        let sequence = doc_with_cds(&"GCT".repeat(99), crate::model::Strand::Forward);
        assert!(
            weights_from_cds(&sequence, &CODES[0])
                .unwrap_err()
                .contains("99")
        );
    }
}
