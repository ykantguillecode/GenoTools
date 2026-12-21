//! Comprobación de marcos de lectura entre partes consecutivas de una fusión génica.

use crate::analysis::codons::codon_skip;
use crate::analysis::genetic_code::CODES;
use crate::analysis::iupac::reverse_complement;
use crate::analysis::translate::translate_bases;
use crate::model::{Feature, Sequence, Strand};

/// Tipos de feature que se consideran partes de una fusión.
/// `gene` no entra: en GenBank cada CDS lleva un gene con el mismo rango.
pub const KINDS: [&str; 3] = ["CDS", "mat_peptide", "sig_peptide"];

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FramePair {
    pub upstream: String,
    pub downstream: String,
    /// Bases de desfase entre los marcos (0 = en marco).
    pub offset: usize,
    /// Bases entre el final de la parte de arriba y el inicio de la de abajo (0 si solapan).
    pub gap: usize,
    /// Bases que solapan las dos partes (0 si no solapan).
    pub overlap: usize,
    /// Índice (base 0) del primer stop dentro de la parte de arriba, salvo su último codón.
    pub stop_before: Option<usize>,
}

/// Fase del marco de lectura; en la hebra inversa se mide desde el extremo 3' de la secuencia.
fn phase(f: &Feature, n: usize) -> usize {
    let r = &f.ranges[0];
    match f.strand {
        Strand::Forward => (r.start + codon_skip(f)) % 3,
        Strand::Reverse => (n - r.end + codon_skip(f)) % 3,
    }
}

fn first_stop(seq: &Sequence, f: &Feature) -> Option<usize> {
    let r = f.ranges[0].clone();
    let bases = seq.residues.get(r)?;
    let protein = match f.strand {
        Strand::Forward => translate_bases(bases, &CODES[0], codon_skip(f)),
        Strand::Reverse => {
            translate_bases(&reverse_complement(bases, false), &CODES[0], codon_skip(f))
        }
    };
    let last = protein.chars().count().saturating_sub(1);
    protein
        .chars()
        .position(|c| c == '*')
        .filter(|&i| i != last)
}

// shortcut: se saltan las features que cruzan el origen o tienen varios rangos, mejorar si hacen falta fusiones sobre el origen
pub fn check_frames(seq: &Sequence) -> Vec<FramePair> {
    let n = seq.len();
    let mut parts: Vec<&Feature> = seq
        .features
        .iter()
        .filter(|f| KINDS.contains(&f.kind.as_str()) && f.ranges.len() == 1 && f.ranges[0].end <= n)
        .collect();
    parts.sort_by_key(|f| f.ranges[0].start);
    parts
        .windows(2)
        .filter(|w| w[0].strand == w[1].strand)
        .map(|w| {
            let (lo, hi) = (&w[0].ranges[0], &w[1].ranges[0]);
            // en la hebra inversa se transcribe de mayor a menor coordenada
            let (up, down) = match w[0].strand {
                Strand::Forward => (w[0], w[1]),
                Strand::Reverse => (w[1], w[0]),
            };
            FramePair {
                upstream: up.name.clone(),
                downstream: down.name.clone(),
                offset: (phase(down, n) + 3 - phase(up, n)) % 3,
                gap: hi.start.saturating_sub(lo.end),
                overlap: lo.end.saturating_sub(hi.start),
                stop_before: first_stop(seq, up),
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::SeqKind;
    use std::ops::Range;

    fn part(name: &str, strand: Strand, range: Range<usize>) -> Feature {
        Feature {
            name: name.into(),
            kind: "CDS".into(),
            strand,
            ranges: vec![range],
            qualifiers: Vec::new(),
        }
    }

    fn seq(residues: &str, features: Vec<Feature>) -> Sequence {
        let mut s = Sequence::new_empty(SeqKind::Dna);
        s.residues = residues.into();
        s.features = features;
        s
    }

    #[test]
    fn two_parts_in_the_same_frame_are_in_frame() {
        let s = seq(
            &"GCT".repeat(10),
            vec![
                part("a", Strand::Forward, 0..9),
                part("b", Strand::Forward, 9..18),
            ],
        );
        let p = check_frames(&s);
        assert_eq!(
            (p.len(), p[0].offset, p[0].gap, p[0].stop_before),
            (1, 0, 0, None)
        );
    }

    #[test]
    fn a_one_base_gap_shifts_the_frame_by_one() {
        let s = seq(
            &"GCT".repeat(10),
            vec![
                part("a", Strand::Forward, 0..9),
                part("b", Strand::Forward, 10..19),
            ],
        );
        let p = check_frames(&s);
        assert_eq!((p[0].offset, p[0].gap), (1, 1));
    }

    #[test]
    fn a_stop_codon_in_the_upstream_part_is_reported() {
        let s = seq(
            &format!("GCTTAAGCT{}", "GCT".repeat(3)),
            vec![
                part("a", Strand::Forward, 0..9),
                part("b", Strand::Forward, 9..18),
            ],
        );
        assert_eq!(check_frames(&s)[0].stop_before, Some(1));
        // un stop en el último codón es el final normal de la parte
        let s = seq(
            &format!("GCTGCTTAA{}", "GCT".repeat(3)),
            vec![
                part("a", Strand::Forward, 0..9),
                part("b", Strand::Forward, 9..18),
            ],
        );
        assert_eq!(check_frames(&s)[0].stop_before, None);
    }

    #[test]
    fn reverse_strand_pairs_are_measured_from_the_other_end() {
        // 20 bases: mismo hueco que en directa, pero el marco se cuenta desde el final.
        let mut a = part("a", Strand::Reverse, 0..9);
        let mut b = part("b", Strand::Reverse, 11..20);
        let s = seq(&"GCT".repeat(7)[..20], vec![a.clone(), b.clone()]);
        // arriba es b (mayor coordenada): fases (20-20)%3=0 y (20-9)%3=2 -> desfase 2
        let p = &check_frames(&s)[0];
        assert_eq!((p.upstream.as_str(), p.downstream.as_str()), ("b", "a"));
        assert_eq!((p.offset, p.gap), (2, 2));
        // con codon_start=2 en la primera parte el desfase cambia
        a.qualifiers.push(("codon_start".into(), "2".into()));
        b.qualifiers.clear();
        let s = seq(&"GCT".repeat(7)[..20], vec![a, b]);
        assert_eq!(check_frames(&s)[0].offset, 0);
    }

    #[test]
    fn a_stop_in_the_reverse_upstream_cds_is_reported_on_it() {
        // b (9..18) inversa es la de arriba; su revcomp es GCT TAA GCT: stop en el codón 2
        let s = seq(
            &format!("{}AGCTTAAGC", "GCT".repeat(3)),
            vec![
                part("a", Strand::Reverse, 0..9),
                part("b", Strand::Reverse, 9..18),
            ],
        );
        let p = &check_frames(&s)[0];
        assert_eq!((p.upstream.as_str(), p.stop_before), ("b", Some(1)));
    }

    #[test]
    fn overlapping_parts_report_the_overlap_not_a_silent_zero_gap() {
        let s = seq(
            &"GCT".repeat(10),
            vec![
                part("a", Strand::Forward, 0..12),
                part("b", Strand::Forward, 9..18),
            ],
        );
        let p = &check_frames(&s)[0];
        assert_eq!((p.gap, p.overlap), (0, 3));
    }

    #[test]
    fn genes_are_not_fusion_parts() {
        let mut g = part("g", Strand::Forward, 0..9);
        g.kind = "gene".into();
        let s = seq(
            &"GCT".repeat(10),
            vec![g, part("b", Strand::Forward, 9..18)],
        );
        assert!(check_frames(&s).is_empty());
    }

    #[test]
    fn features_crossing_the_origin_are_left_out() {
        let mut wrap = part("w", Strand::Forward, 0..3);
        wrap.ranges = vec![15..18, 0..3];
        let s = seq(
            &"GCT".repeat(6),
            vec![wrap, part("a", Strand::Forward, 3..9)],
        );
        assert!(check_frames(&s).is_empty());
    }
}
