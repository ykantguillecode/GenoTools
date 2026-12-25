//! Cambios sinónimos de codones: sustitución por uso de codones y creación/eliminación de sitios de restricción.

use std::ops::Range;

use crate::analysis::codon_usage::{CodonWeights, TABLE_LEN, codon_text};
use crate::analysis::genetic_code::GeneticCode;
use crate::analysis::iupac::{dna_base, mask, mask_fits, revcomp};
use crate::analysis::restriction::Enzyme;
use crate::analysis::translate::codon_index;

/// Cambio de un codón: `at` es la base (0-based) donde empieza, `from`/`to` van en ADN mayúsculas.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CodonChange {
    pub at: usize,
    pub from: String,
    pub to: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CodonMode {
    /// Solo codones con RSCU < `RARE_RSCU`.
    RareOnly,
    /// Todos al codón más frecuente.
    AllToTop,
}

/// Región máxima (bases) que aceptan `modify_codons` y `silent_site`; fuera de ella devuelven `RangeError`.
// Medido: silent_site sobre 10 kb en debug tarda < 1 s (ver test), no hizo falta bajarla.
pub const MAX_REGION: usize = 10_000;
pub const RARE_RSCU: f32 = 0.3;
const MAX_HITS: usize = 50;
const MAX_WINDOW: usize = 3;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SiteGoal {
    Add,
    Remove,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SilentHit {
    pub changes: Vec<CodonChange>,
    /// Inicio del sitio creado (Add) o del primer sitio eliminado (Remove).
    pub at: usize,
    pub changed_bases: usize,
}

/// Por qué un rango no sirve para cambiar codones (distinto de "no hay nada que cambiar").
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RangeError {
    Empty,
    /// El largo no es múltiplo de 3: el marco lo fija el inicio de la selección.
    NotInFrame,
    TooLong,
    OutOfBounds,
}

impl RangeError {
    pub fn message(self) -> String {
        match self {
            Self::Empty => tr!("The selection is empty.", "La selección está vacía.").to_owned(),
            Self::NotInFrame => tr!(
                "The selection must be a multiple of 3 bases.",
                "La selección debe ser un múltiplo de 3 bases."
            )
            .to_owned(),
            Self::TooLong => trf!(
                "The selection is too long: at most {} bases.",
                "La selección es demasiado larga: máximo {} bases.",
                MAX_REGION
            ),
            Self::OutOfBounds => tr!(
                "The selection is outside the sequence.",
                "La selección queda fuera de la secuencia."
            )
            .to_owned(),
        }
    }
}

/// Valida `range` sobre una secuencia de `len` bases.
pub fn check_range(len: usize, range: &Range<usize>) -> Result<(), RangeError> {
    if range.end > len {
        return Err(RangeError::OutOfBounds);
    }
    match range.end.checked_sub(range.start) {
        None | Some(0) => Err(RangeError::Empty),
        Some(n) if n % 3 != 0 => Err(RangeError::NotInFrame),
        Some(n) if n > MAX_REGION => Err(RangeError::TooLong),
        Some(_) => Ok(()),
    }
}

/// ADN mayúsculas con T, o el motivo por el que el rango no es válido.
fn prepare(residues: &str, range: &Range<usize>) -> Result<Vec<u8>, RangeError> {
    check_range(residues.len(), range)?;
    Ok(residues.bytes().map(dna_base).collect())
}

fn codon_at(seq: &[u8], at: usize) -> Option<usize> {
    codon_index(seq[at], seq[at + 1], seq[at + 2])
}

pub fn modify_codons(
    residues: &str,
    range: Range<usize>,
    code: &GeneticCode,
    weights: &CodonWeights,
    mode: CodonMode,
) -> Result<Vec<CodonChange>, RangeError> {
    let seq = prepare(residues, &range)?;
    let rscu = weights.rscu(code);
    let mut out = Vec::new();
    for at in range.clone().step_by(3) {
        let Some(i) = codon_at(&seq, at) else {
            continue;
        };
        let Some(best) = weights.best(code, code.aa(i)) else {
            continue;
        };
        let wanted = match mode {
            CodonMode::RareOnly => rscu[i] < RARE_RSCU,
            CodonMode::AllToTop => true,
        };
        if wanted && weights.0[best] > weights.0[i] {
            out.push(CodonChange {
                at,
                from: codon_text(i),
                to: codon_text(best),
            });
        }
    }
    Ok(out)
}

pub fn apply_changes(residues: &str, changes: &[CodonChange]) -> String {
    let mut bytes = residues.as_bytes().to_vec();
    for c in changes {
        let Some(slot) = bytes.get_mut(c.at..c.at + c.to.len()) else {
            continue;
        };
        for (b, n) in slot.iter_mut().zip(c.to.bytes()) {
            *b = if b.is_ascii_lowercase() {
                n.to_ascii_lowercase()
            } else {
                n
            };
        }
    }
    String::from_utf8(bytes).unwrap_or_else(|_| residues.to_owned())
}

/// Inicio de cada coincidencia del patrón IUPAC `pat` en `seq[lo..hi]` que solapa `[w0, w1)`.
fn matches_at(
    seq: &[u8],
    pats: &[Vec<u8>],
    lo: usize,
    hi: usize,
    w0: usize,
    w1: usize,
) -> Vec<usize> {
    let n = pats[0].len();
    let mut out = Vec::new();
    for p in lo..hi.saturating_sub(n - 1) {
        if p >= w1 || p + n <= w0 {
            continue;
        }
        let hit = pats.iter().any(|pat| {
            seq[p..p + n]
                .iter()
                .zip(pat)
                .all(|(&b, &q)| mask_fits(mask(b), mask(q)))
        });
        if hit {
            out.push(p);
        }
    }
    out
}

// shortcut: ventana local de <= 3 codones; un cambio puede crear un sitio fuera de la ventana y solo se miran linealmente (sin cruzar el origen), mejorar si hace falta
pub fn silent_site(
    residues: &str,
    range: Range<usize>,
    code: &GeneticCode,
    enzyme: &Enzyme,
    goal: SiteGoal,
) -> Result<Vec<SilentHit>, RangeError> {
    let mut seq = prepare(residues, &range)?;
    let site = enzyme.site.to_ascii_uppercase();
    if site.is_empty() {
        return Ok(Vec::new());
    }
    let n = site.len();
    let pats = vec![site.clone().into_bytes(), revcomp(&site).into_bytes()];
    let synonyms: Vec<Vec<usize>> = (0..TABLE_LEN)
        .map(|i| {
            (0..TABLE_LEN)
                .filter(|&j| code.aa(j) == code.aa(i))
                .collect()
        })
        .collect();
    let mut hits = Vec::new();
    for w in 1..=MAX_WINDOW {
        let span = 3 * w;
        if range.len() < span {
            break;
        }
        for w0 in (range.start..=range.end - span).step_by(3) {
            let w1 = w0 + span;
            let originals: Option<Vec<usize>> =
                (0..w).map(|k| codon_at(&seq, w0 + 3 * k)).collect();
            let Some(originals) = originals else { continue };
            let (lo, hi) = (w0.saturating_sub(n - 1), (w1 + n - 1).min(seq.len()));
            let before = matches_at(&seq, &pats, lo, hi, w0, w1);
            if goal == SiteGoal::Remove && before.is_empty() {
                continue;
            }
            // Recorre el producto de sinónimos; el primero y el último codón deben cambiar (sin duplicar ventanas menores).
            let mut choice = vec![0usize; w];
            'combos: loop {
                let picked: Vec<usize> =
                    (0..w).map(|k| synonyms[originals[k]][choice[k]]).collect();
                let changed = |k: usize| picked[k] != originals[k];
                if changed(0) && changed(w - 1) {
                    for (k, &c) in picked.iter().enumerate() {
                        for (j, b) in codon_text(c).bytes().enumerate() {
                            seq[w0 + 3 * k + j] = b;
                        }
                    }
                    let after = matches_at(&seq, &pats, lo, hi, w0, w1);
                    let at = match goal {
                        SiteGoal::Add => after.iter().find(|p| !before.contains(p)).copied(),
                        SiteGoal::Remove => after.is_empty().then(|| before[0]),
                    };
                    let mut changes = Vec::new();
                    if let Some(at) = at {
                        for k in 0..w {
                            if changed(k) {
                                changes.push(CodonChange {
                                    at: w0 + 3 * k,
                                    from: codon_text(originals[k]),
                                    to: codon_text(picked[k]),
                                });
                            }
                        }
                        let changed_bases = changes
                            .iter()
                            .map(|c| {
                                c.from
                                    .bytes()
                                    .zip(c.to.bytes())
                                    .filter(|(a, b)| a != b)
                                    .count()
                            })
                            .sum();
                        hits.push(SilentHit {
                            changes,
                            at,
                            changed_bases,
                        });
                    }
                    // Restaura el original.
                    for (k, &c) in originals.iter().enumerate() {
                        for (j, b) in codon_text(c).bytes().enumerate() {
                            seq[w0 + 3 * k + j] = b;
                        }
                    }
                }
                // Odómetro.
                for k in 0..w {
                    choice[k] += 1;
                    if choice[k] < synonyms[originals[k]].len() {
                        continue 'combos;
                    }
                    choice[k] = 0;
                }
                break;
            }
        }
    }
    hits.sort_by_key(|h| (h.changed_bases, h.at, h.changes[0].at));
    hits.truncate(MAX_HITS);
    Ok(hits)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::genetic_code::CODES;
    use crate::analysis::restriction::ENZYMES;
    use crate::analysis::translate::translate_bases;

    fn enzyme(name: &str) -> &'static Enzyme {
        ENZYMES.iter().find(|e| e.name == name).unwrap()
    }

    fn tr_std(s: &str) -> String {
        translate_bases(s, &CODES[0], 0)
    }

    fn weights_with_top(top: &[&str]) -> CodonWeights {
        let mut w = CodonWeights([1.0; 64]);
        for c in top {
            let b = c.as_bytes();
            w.0[codon_index(b[0], b[1], b[2]).unwrap()] = 10.0;
        }
        w
    }

    #[test]
    fn modify_codons_replaces_only_rare_codons() {
        // Leu: CTG dominante; CTA tiene RSCU = 0.1 * 6 / 14.5 < 0.3; CTC (RSCU ~ 0.41) se queda.
        let mut w = CodonWeights([1.0; 64]);
        let idx = |c: &str| codon_index(c.as_bytes()[0], c.as_bytes()[1], c.as_bytes()[2]).unwrap();
        w.0[idx("CTG")] = 10.0;
        w.0[idx("CTA")] = 0.1;
        w.0[idx("CTC")] = 2.0;
        let ch = modify_codons("CTACTCCTG", 0..9, &CODES[0], &w, CodonMode::RareOnly).unwrap();
        assert_eq!(
            ch,
            vec![CodonChange {
                at: 0,
                from: "CTA".into(),
                to: "CTG".into()
            }]
        );
    }

    #[test]
    fn modify_codons_all_to_top_keeps_the_translation() {
        let w = weights_with_top(&["CTG", "GCC", "AAA", "TAA"]);
        let seq = "CTTGCTAAGTAG";
        let ch = modify_codons(seq, 0..12, &CODES[0], &w, CodonMode::AllToTop).unwrap();
        let out = apply_changes(seq, &ch);
        assert_eq!(out, "CTGGCCAAATAA");
        assert_eq!(tr_std(&out), tr_std(seq));
    }

    #[test]
    #[allow(clippy::reversed_empty_ranges)] // el rango invertido es lo que se prueba
    fn modify_codons_says_why_a_range_is_invalid() {
        let w = weights_with_top(&["CTG"]);
        let run =
            |seq: &str, r: Range<usize>| modify_codons(seq, r, &CODES[0], &w, CodonMode::AllToTop);
        assert_eq!(run("CTTCTTCTT", 0..8), Err(RangeError::NotInFrame));
        assert_eq!(run("CTTCTTCTT", 0..12), Err(RangeError::OutOfBounds));
        assert_eq!(run("CTTCTTCTT", 3..3), Err(RangeError::Empty));
        assert_eq!(run("CTTCTTCTT", 6..3), Err(RangeError::Empty));
        let big = "CTT".repeat(MAX_REGION / 3 + 1);
        assert_eq!(run(&big, 0..big.len()), Err(RangeError::TooLong));
        // Un rango válido sin nada que cambiar no es un error.
        assert_eq!(run("CTGCTGCTG", 0..9), Ok(Vec::new()));
    }

    #[test]
    fn silent_insertion_of_an_ecori_site_keeps_the_translation() {
        // GAG TTC -> GAA TTC crea GAATTC cambiando una base.
        let seq = "AAAGAGTTCAAA";
        let hits = silent_site(seq, 0..12, &CODES[0], enzyme("EcoRI"), SiteGoal::Add).unwrap();
        assert!(!hits.is_empty());
        for h in &hits {
            let out = apply_changes(seq, &h.changes);
            assert_eq!(tr_std(&out), tr_std(seq));
            assert!(out.contains("GAATTC"), "{out}");
        }
        assert_eq!(hits[0].changed_bases, 1);
        assert_eq!(hits[0].at, 3);
    }

    #[test]
    fn silent_removal_of_an_ecori_site_removes_every_occurrence_in_the_window() {
        // GATCGATCA contiene GATC en 0 y 4; un solo grupo de 3 codones los solapa a los dos.
        let seq = "GATCGATCA";
        let hits = silent_site(seq, 0..9, &CODES[0], enzyme("MboI"), SiteGoal::Remove).unwrap();
        assert!(!hits.is_empty());
        for h in &hits {
            let out = apply_changes(seq, &h.changes);
            let from = h.changes.iter().map(|c| c.at).min().unwrap();
            let to = h.changes.iter().map(|c| c.at + 3).max().unwrap();
            // Ninguna ocurrencia solapa la ventana modificada.
            assert!(
                (0..=out.len() - 4).all(|p| &out[p..p + 4] != "GATC" || p + 4 <= from || p >= to),
                "{out}"
            );
            assert_eq!(tr_std(&out), tr_std(seq));
        }
        let ecori = "GAATTC";
        let hits = silent_site(ecori, 0..6, &CODES[0], enzyme("EcoRI"), SiteGoal::Remove).unwrap();
        assert!(!hits.is_empty());
        assert!(
            hits.iter()
                .all(|h| !apply_changes(ecori, &h.changes).contains("GAATTC"))
        );
    }

    #[test]
    fn silent_site_returns_nothing_when_unreachable() {
        // Met y Trp no tienen sinónimos: nada puede cambiar.
        let run = |seq: &str, r: Range<usize>, goal| {
            silent_site(seq, r, &CODES[0], enzyme("EcoRI"), goal)
        };
        assert_eq!(run("ATGTGGATG", 0..9, SiteGoal::Add), Ok(Vec::new()));
        assert_eq!(run("ATGTGG", 0..6, SiteGoal::Remove), Ok(Vec::new()));
        // Un rango fuera de marco es un error, no "sin cambios".
        assert_eq!(
            run("AAAGAGTTCAAA", 0..11, SiteGoal::Add),
            Err(RangeError::NotInFrame)
        );
    }

    #[test]
    fn silent_hits_are_ranked_by_changed_bases() {
        let hits = silent_site(
            "AAAGAGTTCAAA",
            0..12,
            &CODES[0],
            enzyme("EcoRI"),
            SiteGoal::Add,
        )
        .unwrap();
        assert!(
            hits.windows(2)
                .all(|p| p[0].changed_bases <= p[1].changed_bases)
        );
        assert!(hits.len() <= MAX_HITS);
        let remove = silent_site(
            "GATCGATCA",
            0..9,
            &CODES[0],
            enzyme("MboI"),
            SiteGoal::Remove,
        )
        .unwrap();
        assert!(
            remove
                .windows(2)
                .all(|p| p[0].changed_bases <= p[1].changed_bases)
        );
    }

    #[test]
    fn apply_changes_keeps_the_length() {
        let seq = "ctgGCTaaa";
        let ch = [CodonChange {
            at: 3,
            from: "GCT".into(),
            to: "GCC".into(),
        }];
        let out = apply_changes(seq, &ch);
        assert_eq!(out.len(), seq.len());
        assert_eq!(out, "ctgGCCaaa");
        let past = [CodonChange {
            at: 8,
            from: "AAA".into(),
            to: "AAG".into(),
        }];
        assert_eq!(apply_changes(seq, &past), seq);
    }

    #[test]
    fn silent_site_on_10kb_takes_under_a_second() {
        let seq = "GAGTTCAAACTG".repeat(MAX_REGION / 12);
        let range = 0..seq.len() / 3 * 3;
        let t = std::time::Instant::now();
        let hits = silent_site(&seq, range, &CODES[0], enzyme("EcoRI"), SiteGoal::Add).unwrap();
        let dt = t.elapsed();
        eprintln!("silent_site 10 kb: {dt:?}, {} hits", hits.len());
        assert!(!hits.is_empty());
        assert!(dt.as_secs_f32() < 1.0, "{dt:?}");
    }
}
