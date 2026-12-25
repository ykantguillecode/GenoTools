//! Comparación de una lectura Sanger con una secuencia de referencia.
//!
//! Alinea la lectura (y, si se permite, su complemento inverso) contra la
//! referencia en modo semiglobal y lista las discrepancias columna a columna.

use std::sync::atomic::AtomicBool;

use crate::analysis::alignment::{
    Alignment, AlignmentConfig, AlignmentMode, MAX_DP_CELLS, align_pairwise_cancellable,
};
use crate::analysis::iupac::{mask, revcomp};
use crate::analysis::sequencing::accumulator::mott_trim;

/// Límite de error del recorte de Mott aplicado a la lectura antes de alinear.
const TRIM_CUTOFF: f64 = 0.05;
/// Si el recorte deja menos bases, se alinea la lectura entera.
const MIN_TRIMMED_LEN: usize = 20;

/// Margen (pb) en que una lectura sobre referencia circular puede cruzar el origen.
const ORIGIN_MARGIN: usize = 50;

/// Una discrepancia entre la lectura y la referencia.
///
/// Las posiciones son 0-based. `read_pos` indexa la lectura entera ya orientada
/// (con `reverse`, el complemento inverso), no solo el tramo recortado.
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
    /// `query` es el tramo recortado de la lectura, orientado, y `target` la referencia.
    /// `identity` excluye las columnas con N y cuenta como acierto un IUPAC compatible.
    pub alignment: Alignment,
    pub diffs: Vec<Diff>,
    /// Tramo [inicio, fin) de la lectura original que se alineó (recorte de Mott);
    /// la lectura entera si no hay calidades.
    pub trimmed: (usize, usize),
    /// Longitud de la lectura original.
    pub read_len: usize,
    /// Columnas con N (no informativas): no son discrepancias ni cuentan en la identidad.
    pub uninformative: usize,
    /// Columnas con un código IUPAC compatible con la referencia: coincidencia ambigua.
    pub ambiguous: usize,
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
#[cfg(any(test, feature = "test-support"))]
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
    let full_read = read.to_ascii_uppercase();
    let read_len = full_read.len();
    // Recorte de calidad: las colas malas no deben inflar las discrepancias.
    let trimmed = if quality.len() == read_len {
        let (start, end) = mott_trim(quality, TRIM_CUTOFF);
        if end - start >= MIN_TRIMMED_LEN {
            (start, end)
        } else {
            (0, read_len)
        }
    } else {
        (0, read_len)
    };
    let read = full_read[trimmed.0..trimmed.1].to_owned();
    let ref_len = reference.len();
    // Referencia circular: se duplica el inicio para alinear a través del origen.
    let extra = if circular { read.len().min(ref_len) } else { 0 };
    let extended = extra > 0 && fits_budget(read.len(), ref_len + extra);
    let target = if extended {
        format!("{reference}{}", &reference[..extra])
    } else {
        reference.clone()
    };
    let mut alignment = align_pairwise_cancellable(&read, &target, &config, cancel)?;
    let mut reverse = false;
    if reverse_allowed {
        let rc = revcomp(&read);
        let other = align_pairwise_cancellable(&rc, &target, &config, cancel)?;
        if other.score > alignment.score {
            alignment = other;
            reverse = true;
        }
    }
    if extended {
        if alignment.target_start >= ref_len {
            alignment.target_start -= ref_len;
            alignment.target_end -= ref_len;
        }
        alignment.target = reference.clone();
    }
    let quality: Vec<u8> = if reverse {
        quality.iter().rev().copied().collect()
    } else {
        quality.to_vec()
    };
    // Posición del tramo alineado dentro de la lectura entera orientada.
    let offset = if reverse {
        read_len - trimmed.1
    } else {
        trimmed.0
    };
    let (mut diffs, uninformative, ambiguous) = collect_diffs(&alignment, &quality, offset);
    if extended {
        for d in &mut diffs {
            d.ref_pos %= ref_len;
        }
    }
    let matches = alignment.midline.bytes().filter(|&c| c == b'|').count() + ambiguous;
    let informative = alignment.query_aligned.len().saturating_sub(uninformative);
    if informative > 0 {
        alignment.identity = (matches as f64 * 100.0 / informative as f64) as f32;
    }
    let crosses_origin_possible = circular
        && !extended
        && alignment.query_end > alignment.query_start
        && (alignment.target_start < ORIGIN_MARGIN
            || alignment.target_end + ORIGIN_MARGIN > reference.len());
    Some(ReadAlignment {
        read_name: read_name.to_owned(),
        reverse,
        alignment,
        diffs,
        trimmed,
        read_len,
        uninformative,
        ambiguous,
        crosses_origin_possible,
    })
}

/// Discrepancias reales más los recuentos de columnas con N y de IUPAC compatible,
/// que no son discrepancias.
fn collect_diffs(a: &Alignment, quality: &[u8], read_offset: usize) -> (Vec<Diff>, usize, usize) {
    let (mut rpos, mut tpos) = (a.query_start + read_offset, a.target_start);
    let (mut diffs, mut uninformative, mut ambiguous) = (Vec::new(), 0, 0);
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
                    if q == b'N' || t == b'N' {
                        uninformative += 1;
                    } else if mask(q) & mask(t) != 0 {
                        ambiguous += 1;
                    } else {
                        diffs.push(Diff {
                            ref_pos: tpos,
                            read_pos: Some(rpos),
                            ref_base: t,
                            read_base: Some(q),
                            quality: quality(rpos),
                        });
                    }
                }
                rpos += 1;
                tpos += 1;
            }
        }
    }
    (diffs, uninformative, ambiguous)
}

fn csv_field(s: &str) -> String {
    if s.contains([',', '"', '\n']) {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_owned()
    }
}

/// CSV `ref_pos,ref_base,read_pos,read_base,quality,kind,read,strand,identity`
/// (posiciones 1-based; `read_pos` sobre la lectura orientada; identidad en %).
pub fn diffs_to_csv(ra: &ReadAlignment) -> String {
    let mut out =
        String::from("ref_pos,ref_base,read_pos,read_base,quality,kind,read,strand,identity\n");
    for d in &ra.diffs {
        let base = |b: Option<u8>| b.map(|b| (b as char).to_string()).unwrap_or_default();
        let num = |n: Option<usize>| n.map(|n| (n + 1).to_string()).unwrap_or_default();
        out.push_str(&format!(
            "{},{},{},{},{},{},{},{},{:.2}\n",
            d.ref_pos + 1,
            base(Some(d.ref_base).filter(|&b| b != 0)),
            num(d.read_pos),
            base(d.read_base),
            d.quality.map(|q| q.to_string()).unwrap_or_default(),
            d.kind(),
            csv_field(&ra.read_name),
            if ra.reverse { '-' } else { '+' },
            ra.alignment.identity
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
        // Con el inicio duplicado el origen se resuelve y no queda aviso.
        assert!(!ra.crosses_origin_possible);
        let ra = align_read("r", REF, false, &read(), &[30; 16], false);
        assert!(!ra.crosses_origin_possible);
        assert_eq!(
            diffs_to_csv(&ra),
            "ref_pos,ref_base,read_pos,read_base,quality,kind,read,strand,identity\n11,G,7,A,30,substitution,r,+,93.75\n"
        );
        assert!(fits_budget(1000, 10_000) && !fits_budget(10_000, 10_000));
    }

    /// Referencia aleatoria determinista sin repeticiones cortas.
    fn random_ref(n: usize) -> String {
        let mut x = 12345u32;
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(1664525).wrapping_add(1013904223);
                b"ACGT"[(x >> 24) as usize & 3] as char
            })
            .collect()
    }

    #[test]
    fn low_quality_tail_gives_no_diffs() {
        let reference = random_ref(200);
        let mut read = reference[50..130].to_owned();
        let mut quality = vec![40u8; 80];
        // Cola de 20 bases con basura y calidad 2.
        read.push_str("ATATATATTTTTATATATAT");
        quality.extend([2u8; 20]);
        let ra = align_read("r", &reference, false, &read, &quality, false);
        assert_eq!(ra.trimmed, (0, 80));
        assert_eq!(ra.read_len, 100);
        assert!(ra.diffs.is_empty(), "{:?}", ra.diffs);
        assert!(ra.alignment.identity > 99.9);
    }

    #[test]
    fn n_is_not_a_substitution() {
        let reference = random_ref(120);
        let mut read: Vec<u8> = reference.as_bytes()[10..90].to_vec();
        read[20] = b'N';
        let b = reference.as_bytes()[10 + 40];
        read[40] = match b {
            b'A' => b'R',
            b'G' => b'R',
            b'C' => b'Y',
            _ => b'Y',
        };
        read[60] = if reference.as_bytes()[70] == b'A' {
            b'C'
        } else {
            b'A'
        };
        let read = String::from_utf8(read).unwrap();
        let ra = align_read("r", &reference, false, &read, &[], false);
        assert_eq!(ra.uninformative, 1);
        assert_eq!(ra.ambiguous, 1);
        assert_eq!(ra.substitutions(), 1, "{:?}", ra.diffs);
        assert_eq!(ra.diffs[0].read_pos, Some(60));
    }

    #[test]
    fn read_across_origin_aligns() {
        let reference = random_ref(300);
        let read = format!("{}{}", &reference[270..], &reference[..40]);
        for read in [read.clone(), revcomp(&read)] {
            let ra = align_read("r", &reference, true, &read, &[], true);
            assert!(ra.alignment.identity > 99.9, "{}", ra.alignment.identity);
            assert!(ra.diffs.is_empty());
            assert!(!ra.crosses_origin_possible);
            assert_eq!(ra.alignment.target_start, 270);
        }
        // Una sustitución tras el origen se informa en coordenadas de la referencia.
        let mut r = read.into_bytes();
        r[40] = if r[40] == b'A' { b'C' } else { b'A' };
        let r = String::from_utf8(r).unwrap();
        let ra = align_read("r", &reference, true, &r, &[], false);
        assert_eq!(ra.diffs.len(), 1);
        assert_eq!(ra.diffs[0].ref_pos, 10);
    }
}
