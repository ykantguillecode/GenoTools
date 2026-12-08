//! Comparación de una lectura Sanger con una secuencia de referencia.
//!
//! Alinea la lectura (y, si se permite, su complemento inverso) contra la
//! referencia en modo semiglobal y lista las discrepancias columna a columna.

use std::sync::atomic::AtomicBool;

use crate::analysis::alignment::{
    Alignment, AlignmentConfig, AlignmentMode, MAX_DP_CELLS, align_pairwise_cancellable,
};
use crate::analysis::iupac::revcomp;

/// Margen (pb) en que una lectura sobre referencia circular puede cruzar el origen.
const ORIGIN_MARGIN: usize = 50;

/// Una discrepancia entre la lectura y la referencia.
///
/// Las posiciones son 0-based. `read_pos` indexa la lectura ya orientada
/// (`ReadAlignment::alignment.query`): con `reverse` es el complemento inverso.
/// En una inserción `ref_pos` es la base de referencia que sigue al punto de
/// inserción y `ref_base` es 0; en una deleción `read_pos` y `read_base` son `None`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Diff {
    pub ref_pos: usize,
    pub read_pos: Option<usize>,
    pub ref_base: u8,
    pub read_base: Option<u8>,
    pub quality: Option<u8>,
}

impl Diff {
    /// `substitution`, `insertion` o `deletion` (vista de la lectura).
    pub fn kind(&self) -> &'static str {
        match (self.ref_base, self.read_base) {
            (0, _) => "insertion",
            (_, None) => "deletion",
            _ => "substitution",
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ReadAlignment {
    pub read_name: String,
    /// La lectura alineó como complemento inverso.
    pub reverse: bool,
    /// `query` es la lectura orientada y `target` la referencia.
    pub alignment: Alignment,
    pub diffs: Vec<Diff>,
    /// Referencia circular y alineamiento a ≤ 50 pb de un extremo: la lectura
    /// podría cruzar el origen y no se alinearía a través de él.
    pub crosses_origin_possible: bool,
}

impl ReadAlignment {
    pub fn substitutions(&self) -> usize {
        self.diffs
            .iter()
            .filter(|d| d.kind() == "substitution")
            .count()
    }
    pub fn insertions(&self) -> usize {
        self.diffs
            .iter()
            .filter(|d| d.kind() == "insertion")
            .count()
    }
    pub fn deletions(&self) -> usize {
        self.diffs.iter().filter(|d| d.kind() == "deletion").count()
    }
}

/// Si la matriz de programación dinámica cabe en el presupuesto de celdas.
pub fn fits_budget(read_len: usize, ref_len: usize) -> bool {
    read_len
        .checked_mul(ref_len)
        .is_some_and(|c| c <= MAX_DP_CELLS)
}

/// Alinea una lectura a la referencia (sin cancelación); la interfaz usa la variante cancelable.
#[cfg(test)]
pub fn align_read(
    read_name: &str,
    reference: &str,
    circular: bool,
    read: &str,
    quality: &[u8],
    reverse_allowed: bool,
) -> ReadAlignment {
    let never = AtomicBool::new(false);
    align_read_cancellable(
        read_name,
        reference,
        circular,
        read,
        quality,
        reverse_allowed,
        &never,
    )
    .expect("sin cancelación, el trabajo termina")
}

/// Variante para trabajos en segundo plano; `None` si se cancela.
/// El llamador debe comprobar antes [`fits_budget`].
pub fn align_read_cancellable(
    read_name: &str,
    reference: &str,
    circular: bool,
    read: &str,
    quality: &[u8],
    reverse_allowed: bool,
    cancel: &AtomicBool,
) -> Option<ReadAlignment> {
    let config = AlignmentConfig {
        mode: AlignmentMode::SemiGlobal,
        ..AlignmentConfig::default()
    };
    let reference = reference.to_ascii_uppercase();
    let read = read.to_ascii_uppercase();
    let mut alignment = align_pairwise_cancellable(&read, &reference, &config, cancel)?;
    let mut reverse = false;
    if reverse_allowed {
        let rc = revcomp(&read);
        let other = align_pairwise_cancellable(&rc, &reference, &config, cancel)?;
        if other.score > alignment.score {
            alignment = other;
            reverse = true;
        }
    }
    let quality: Vec<u8> = if reverse {
        quality.iter().rev().copied().collect()
    } else {
        quality.to_vec()
    };
    let diffs = collect_diffs(&alignment, &quality);
    let crosses_origin_possible = circular
        && alignment.query_end > alignment.query_start
        && (alignment.target_start < ORIGIN_MARGIN
            || alignment.target_end + ORIGIN_MARGIN > reference.len());
    Some(ReadAlignment {
        read_name: read_name.to_owned(),
        reverse,
        alignment,
        diffs,
        crosses_origin_possible,
    })
}

fn collect_diffs(a: &Alignment, quality: &[u8]) -> Vec<Diff> {
    let (mut rpos, mut tpos) = (a.query_start, a.target_start);
    let mut diffs = Vec::new();
    for (q, t) in a.query_aligned.bytes().zip(a.target_aligned.bytes()) {
        let quality = |pos: usize| quality.get(pos).copied();
        match (q, t) {
            (b'-', b'-') => {}
            (b'-', _) => {
                diffs.push(Diff {
                    ref_pos: tpos,
                    read_pos: None,
                    ref_base: t,
                    read_base: None,
                    quality: None,
                });
                tpos += 1;
            }
            (_, b'-') => {
                diffs.push(Diff {
                    ref_pos: tpos,
                    read_pos: Some(rpos),
                    ref_base: 0,
                    read_base: Some(q),
                    quality: quality(rpos),
                });
                rpos += 1;
            }
            _ => {
                if q != t {
                    diffs.push(Diff {
                        ref_pos: tpos,
                        read_pos: Some(rpos),
                        ref_base: t,
                        read_base: Some(q),
                        quality: quality(rpos),
                    });
                }
                rpos += 1;
                tpos += 1;
            }
        }
    }
    diffs
}

/// CSV `ref_pos,ref_base,read_pos,read_base,quality,kind` (posiciones 1-based).
pub fn diffs_to_csv(ra: &ReadAlignment) -> String {
    let mut out = String::from("ref_pos,ref_base,read_pos,read_base,quality,kind\n");
    for d in &ra.diffs {
        let base = |b: Option<u8>| b.map(|b| (b as char).to_string()).unwrap_or_default();
        let num = |n: Option<usize>| n.map(|n| (n + 1).to_string()).unwrap_or_default();
        out.push_str(&format!(
            "{},{},{},{},{},{}\n",
            d.ref_pos + 1,
            base(Some(d.ref_base).filter(|&b| b != 0)),
            num(d.read_pos),
            base(d.read_base),
            d.quality.map(|q| q.to_string()).unwrap_or_default(),
            d.kind()
        ));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    const REF: &str = "AAAACCCCGGGGTTTTAAAACCCC";

    fn read() -> String {
        let mut r: Vec<u8> = REF[4..20].bytes().collect();
        r[6] = b'A'; // ref 10: G -> A
        String::from_utf8(r).unwrap()
    }

    #[test]
    fn substitution_and_identity() {
        let ra = align_read("r", REF, false, &read(), &[], false);
        assert!(!ra.reverse);
        assert_eq!(ra.diffs.len(), 1);
        let d = &ra.diffs[0];
        assert_eq!((d.ref_pos, d.ref_base, d.read_base), (10, b'G', Some(b'A')));
        assert_eq!(d.read_pos, Some(6));
        assert!((ra.alignment.identity - 93.75).abs() < 0.01);
        assert_eq!(ra.substitutions(), 1);
    }

    #[test]
    fn reverse_read_gives_same_diff() {
        let rc = revcomp(&read());
        let ra = align_read("r", REF, false, &rc, &[], true);
        assert!(ra.reverse);
        assert_eq!(ra.diffs.len(), 1);
        assert_eq!(ra.diffs[0].ref_pos, 10);
        assert_eq!(ra.diffs[0].read_base, Some(b'A'));
        // Sin permiso para invertir no hay alineamiento razonable.
        assert!(!align_read("r", REF, false, &rc, &[], false).reverse);
    }

    #[test]
    fn deletion_in_read() {
        let mut r = REF[2..22].to_owned();
        r.remove(8); // ref 10 (G de GGGG)
        let ra = align_read("r", REF, false, &r, &[], false);
        assert_eq!(ra.diffs.len(), 1);
        assert_eq!(ra.diffs[0].read_base, None);
        assert_eq!(ra.diffs[0].kind(), "deletion");
        assert_eq!(ra.deletions(), 1);
    }

    #[test]
    fn insertion_in_read() {
        let mut r = REF[2..22].to_owned();
        r.insert(8, 'T');
        let ra = align_read("r", REF, false, &r, &[], false);
        assert_eq!(ra.diffs.len(), 1);
        assert_eq!(ra.diffs[0].ref_base, 0);
        assert_eq!(ra.insertions(), 1);
    }

    #[test]
    fn quality_follows_orientation() {
        let q: Vec<u8> = (0..16).collect();
        let ra = align_read("r", REF, false, &read(), &q, false);
        assert_eq!(ra.diffs[0].quality, Some(6));
        let rc = revcomp(&read());
        let ra = align_read("r", REF, false, &rc, &q, true);
        assert!(ra.reverse);
        assert_eq!(ra.diffs[0].quality, Some(9)); // posición 9 de la lectura original
    }

    #[test]
    fn circular_warning_and_csv() {
        let ra = align_read("r", REF, true, &read(), &[], false);
        assert!(ra.crosses_origin_possible); // la referencia mide 24 pb
        let ra = align_read("r", REF, false, &read(), &[30; 16], false);
        assert!(!ra.crosses_origin_possible);
        assert_eq!(
            diffs_to_csv(&ra),
            "ref_pos,ref_base,read_pos,read_base,quality,kind\n11,G,7,A,30,substitution\n"
        );
        assert!(fits_budget(1000, 10_000) && !fits_budget(10_000, 10_000));
    }
}
