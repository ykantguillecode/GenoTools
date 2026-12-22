//! Procedencia por base de un documento derivado, deducida de su `Provenance`.
//!
//! No registra nada nuevo: reutiliza las longitudes ya guardadas y, si no
//! cuadran con el producto, no devuelve nada en lugar de inventar tramos.
//!
//! shortcut: solo el padre directo (no se recorre el árbol de ancestros) y solo si las
//! longitudes cuadran con product_len; una edición posterior desplaza los tramos y por eso
//! la capa se apaga tras editar.

use std::ops::Range;

use crate::model::DocumentData;
use crate::model::provenance::Provenance;

/// Tramo del producto que procede de un ancestro (plantilla, primer, vector, inserto...).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Segment {
    pub range: Range<usize>,
    pub source: String,
}

fn push(out: &mut Vec<Segment>, start: usize, len: usize, source: &str) -> usize {
    if len > 0 {
        out.push(Segment {
            range: start..start + len,
            source: source.to_owned(),
        });
    }
    start + len
}

/// Tramos consecutivos del documento; vacío si no hay procedencia o no cuadra con la secuencia.
pub fn segments(data: &DocumentData) -> Vec<Segment> {
    let mut out = Vec::new();
    let product_len = match &data.provenance {
        Some(Provenance::Pcr(p)) => {
            let (f, r) = (p.forward.tail_len, p.reverse.tail_len);
            if f + r > p.product_len {
                return Vec::new();
            }
            let at = push(&mut out, 0, f, &p.forward.name);
            let at = push(&mut out, at, p.product_len - f - r, &p.template.name);
            push(&mut out, at, r, &p.reverse.name);
            p.product_len
        }
        Some(Provenance::Cloning(c)) => {
            let mut at = 0;
            let mut ends = Vec::new();
            for part in std::iter::once(&c.vector).chain(&c.inserts) {
                at = push(&mut out, at, part.fragment_len, &part.name);
                ends.push(at);
            }
            // Cada unión debe caer donde acaba un tramo (la última cierra en 0 si es circular).
            let n = c.product_len.max(1);
            let joined = ends
                .iter()
                .all(|end| c.junctions.iter().any(|j| j.position % n == end % n));
            if at != c.product_len || !joined {
                return Vec::new();
            }
            c.product_len
        }
        Some(Provenance::Overlap(o)) => {
            let mut at = 0;
            for (i, f) in o.fragments.iter().enumerate() {
                // El solapamiento se asigna al fragmento izquierdo.
                let overlap = if i == 0 { 0 } else { f.overlap_with_previous };
                if overlap > f.length {
                    return Vec::new();
                }
                at = push(&mut out, at, f.length - overlap, &f.name);
            }
            if at != o.product_len {
                return Vec::new();
            }
            o.product_len
        }
        Some(Provenance::Unknown) | None => return Vec::new(),
    };
    if product_len != data.sequence.len() {
        return Vec::new();
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::overlap::Orientation;
    use crate::model::provenance::{
        CloningPartRef, CloningProvenance, JunctionRef, OverlapFragmentRef, OverlapParameters,
        OverlapProvenance, PcrParameters, PcrProvenance, PrimerRef, TemplateRef,
    };
    use crate::model::{SeqKind, Sequence, Topology};

    fn data_of(len: usize, provenance: Provenance) -> DocumentData {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "A".repeat(len);
        let mut data = DocumentData::new(sequence);
        data.provenance = Some(provenance);
        data
    }

    fn part(name: &str, len: usize) -> CloningPartRef {
        CloningPartRef {
            name: name.to_owned(),
            topology: Topology::Linear,
            length: len,
            source: None,
            fingerprint: String::new(),
            enzymes: Vec::new(),
            fragment_start: 0,
            fragment_len: len,
            orientation: Orientation::Forward,
        }
    }

    fn cloning(product_len: usize, positions: &[usize]) -> Provenance {
        Provenance::Cloning(CloningProvenance {
            created_at: String::new(),
            application: String::new(),
            vector: part("vec", 44),
            inserts: vec![part("ins", 33)],
            junctions: positions
                .iter()
                .map(|&position| JunctionRef {
                    position,
                    end: String::new(),
                    enzymes: String::new(),
                })
                .collect(),
            product_len,
            topology: Topology::Circular,
            dropped_features: Vec::new(),
            protocol: None,
        })
    }

    #[test]
    fn cloning_segments_cover_the_whole_product() {
        let data = data_of(77, cloning(77, &[44, 0]));
        let segs = segments(&data);
        assert_eq!(segs.len(), 2);
        assert_eq!(
            (segs[0].range.clone(), segs[0].source.as_str()),
            (0..44, "vec")
        );
        assert_eq!(
            (segs[1].range.clone(), segs[1].source.as_str()),
            (44..77, "ins")
        );
    }

    #[test]
    fn segments_are_empty_when_the_lengths_do_not_match_the_product() {
        assert!(segments(&data_of(80, cloning(80, &[44, 0]))).is_empty());
        // Unión que no coincide con el final de ningún tramo.
        assert!(segments(&data_of(77, cloning(77, &[40, 0]))).is_empty());
        // Secuencia editada desde la clonación.
        assert!(segments(&data_of(78, cloning(77, &[44, 0]))).is_empty());
        assert!(segments(&DocumentData::new(Sequence::new_empty(SeqKind::Dna))).is_empty());
        assert!(segments(&data_of(5, Provenance::Unknown)).is_empty());
    }

    fn primer(name: &str, tail_len: usize) -> PrimerRef {
        PrimerRef {
            name: name.to_owned(),
            sequence: String::new(),
            tail_len,
            site_start: None,
            site_direction: None,
            mismatches: Vec::new(),
        }
    }

    #[test]
    fn pcr_tails_are_not_part_of_the_template_segment() {
        let pcr = Provenance::Pcr(PcrProvenance {
            created_at: String::new(),
            application: String::new(),
            template: TemplateRef {
                name: "tpl".to_owned(),
                topology: Topology::Circular,
                length: 500,
                source: None,
                fingerprint: String::new(),
            },
            forward: primer("F", 6),
            reverse: primer("R", 4),
            product_len: 50,
            parameters: PcrParameters {
                max_mismatches: 0,
                three_prime_window: 0,
                max_three_prime_mismatches: None,
                require_exact_three_prime_end: false,
                min_product: 0,
                max_product: 0,
                circular_products: false,
            },
        });
        let segs = segments(&data_of(50, pcr));
        let got: Vec<_> = segs
            .iter()
            .map(|s| (s.range.clone(), s.source.as_str()))
            .collect();
        assert_eq!(got, [(0..6, "F"), (6..46, "tpl"), (46..50, "R")]);
    }

    #[test]
    fn overlap_segments_assign_the_overlap_to_the_left_fragment() {
        let fragment = |name: &str, length, overlap| OverlapFragmentRef {
            name: name.to_owned(),
            topology: Topology::Linear,
            length,
            source: None,
            fingerprint: String::new(),
            orientation: Orientation::Forward,
            overlap_with_previous: overlap,
        };
        let overlap = Provenance::Overlap(OverlapProvenance {
            created_at: String::new(),
            application: String::new(),
            fragments: vec![
                fragment("a", 30, 0),
                fragment("b", 25, 10),
                fragment("c", 20, 8),
            ],
            parameters: OverlapParameters::from(&Default::default()),
            product_len: 57,
            external_primers: None,
            designed_junctions: Vec::new(),
        });
        let segs = segments(&data_of(57, overlap));
        let got: Vec<_> = segs
            .iter()
            .map(|s| (s.range.clone(), s.source.as_str()))
            .collect();
        assert_eq!(got, [(0..30, "a"), (30..45, "b"), (45..57, "c")]);
    }
}
