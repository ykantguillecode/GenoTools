//! Traducción inversa: de proteína a ADN con la tabla de uso, al azar ponderado o degenerada.

use crate::analysis::codon_usage::{CodonWeights, TABLE_LEN, codon_text};
use crate::analysis::genetic_code::GeneticCode;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RtMode {
    MostFrequent,
    Random,
    Degenerate,
}

#[derive(Clone, Debug, PartialEq)]
pub struct RtResult {
    pub dna: String,
    pub warnings: Vec<String>,
}

/// Codón IUPAC que cubre exactamente los codones `group`; `Err(codón)` si no existe y se da un
/// aproximado: el bloque `XYN` completo si lo hay, o el primer sinónimo.
fn degenerate_codon(group: &[usize]) -> Result<String, String> {
    let bit = |b: usize| [8u8, 2, 1, 4][b]; // orden NCBI T, C, A, G
    let mut masks = [0u8; 3];
    for &i in group {
        for (p, m) in masks.iter_mut().enumerate() {
            *m |= bit(i >> (4 - 2 * p) & 3);
        }
    }
    let product: usize = masks.iter().map(|m| m.count_ones() as usize).product();
    if product == group.len() {
        return Ok(masks
            .iter()
            .map(|&m| crate::analysis::iupac::letter(m))
            .collect());
    }
    let block = group
        .iter()
        .map(|i| i & !3)
        .find(|p| (0..4).all(|k| group.contains(&(p | k))));
    Err(match block {
        Some(p) => format!("{}N", &codon_text(p)[..2]),
        None => codon_text(group[0]),
    })
}

pub fn reverse_translate(
    protein: &str,
    code: &GeneticCode,
    mode: RtMode,
    weights: Option<&CodonWeights>,
    mut seed: u64,
) -> Result<RtResult, String> {
    if mode != RtMode::Degenerate && weights.is_none() {
        return Err(tr!(
            "A codon usage table is needed for this mode.",
            "Este modo necesita una tabla de uso de codones."
        )
        .to_owned());
    }
    let mut dna = String::new();
    let mut warnings: Vec<String> = Vec::new();
    let mut warned: Vec<char> = Vec::new();
    let mut warn = |c: char, msg: String| {
        if !warned.contains(&c) {
            warned.push(c);
            warnings.push(msg);
        }
    };
    for aa in protein.chars().filter(|c| !c.is_whitespace()) {
        let aa = aa.to_ascii_uppercase();
        let group: Vec<usize> = (0..TABLE_LEN).filter(|&i| code.aa(i) == aa).collect();
        if group.is_empty() {
            dna.push_str("NNN");
            warn(
                aa,
                trf!(
                    "Unknown residue '{}' became NNN.",
                    "El residuo desconocido '{}' se convirtió en NNN.",
                    aa
                ),
            );
            continue;
        }
        match (mode, weights) {
            (RtMode::MostFrequent, Some(w)) => {
                dna.push_str(&codon_text(w.best(code, aa).unwrap_or(group[0])))
            }
            (RtMode::Random, Some(w)) => {
                dna.push_str(&codon_text(w.pick(code, aa, &mut seed).unwrap_or(group[0])))
            }
            _ => match degenerate_codon(&group) {
                Ok(c) => dna.push_str(&c),
                Err(c) => {
                    warn(
                        aa,
                        trf!(
                            "{} has no single degenerate codon; {} was used, which does not cover exactly its synonyms.",
                            "{} no tiene un único codón degenerado; se usó {}, que no cubre exactamente sus sinónimos.",
                            aa,
                            c
                        ),
                    );
                    dna.push_str(&c);
                }
            },
        }
    }
    if dna.is_empty() {
        return Err(tr!("The protein is empty.", "La proteína está vacía.").to_owned());
    }
    Ok(RtResult { dna, warnings })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::genetic_code::CODES;
    use crate::analysis::translate::codon_index;
    use crate::i18n::{Lang, set_lang};

    fn flat() -> CodonWeights {
        CodonWeights([1.0; 64])
    }

    #[test]
    fn most_frequent_mode_uses_the_top_codon() {
        let mut w = [1.0; 64];
        w[codon_index(b'A', b'T', b'G').unwrap()] = 9.0;
        w[codon_index(b'T', b'G', b'G').unwrap()] = 9.0;
        let r = reverse_translate(
            "MW",
            &CODES[0],
            RtMode::MostFrequent,
            Some(&CodonWeights(w)),
            0,
        )
        .unwrap();
        assert_eq!(r.dna, "ATGTGG");
        assert!(r.warnings.is_empty());
    }

    #[test]
    fn random_mode_is_deterministic_for_a_seed() {
        let p = "LLLLRRRRSSSSAAAA";
        let run = |s| {
            reverse_translate(p, &CODES[0], RtMode::Random, Some(&flat()), s)
                .unwrap()
                .dna
        };
        assert_eq!(run(7), run(7));
        assert_ne!(run(7), run(8));
        assert_eq!(run(7).len(), 48);
    }

    #[test]
    fn degenerate_mode_reports_leucine_arginine_and_serine() {
        let r = reverse_translate("LRS", &CODES[0], RtMode::Degenerate, None, 0).unwrap();
        assert_eq!(r.dna, "CTNCGNTCN");
        assert_eq!(r.warnings.len(), 3);
    }

    #[test]
    fn degenerate_mode_is_exact_for_alanine_and_glycine() {
        let r = reverse_translate("AGMFKD", &CODES[0], RtMode::Degenerate, None, 0).unwrap();
        assert_eq!(r.dna, "GCNGGNATGTTYAARGAY");
        assert!(r.warnings.is_empty());
    }

    #[test]
    fn unknown_residues_become_nnn_with_a_warning() {
        let r = reverse_translate("M?M?", &CODES[0], RtMode::Degenerate, None, 0).unwrap();
        assert_eq!(r.dna, "ATGNNNATGNNN");
        assert_eq!(r.warnings.len(), 1);
        assert!(reverse_translate("MK", &CODES[0], RtMode::Random, None, 0).is_err());
    }

    #[test]
    fn warnings_follow_the_language() {
        let en = reverse_translate("L", &CODES[0], RtMode::Degenerate, None, 0).unwrap();
        set_lang(Lang::Es);
        let es = reverse_translate("L", &CODES[0], RtMode::Degenerate, None, 0).unwrap();
        set_lang(Lang::En);
        assert_ne!(en.warnings, es.warnings);
        assert!(es.warnings[0].contains("degenerado"));
    }
}
