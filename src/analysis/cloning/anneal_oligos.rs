//! Anillado de dos oligos complementarios en un fragmento bicatenario.

use crate::analysis::cloning::ends::{DsFragment, End};
use crate::analysis::iupac::revcomp;
use crate::analysis::iupac::{is_acgt, strip_whitespace_upper};
use crate::model::{Feature, SeqKind, Sequence, Strand, Topology};

/// Solape mínimo (nt) para aceptar el anillado.
pub const MIN_OVERLAP: usize = 4;

fn clean(s: &str) -> Result<String, String> {
    let s = strip_whitespace_upper(s);
    if s.is_empty() || !is_acgt(&s) {
        return Err(tr!(
            "Oligos must be non-empty and contain only A, C, G and T.",
            "Los oligos deben tener bases y solo A, C, G y T."
        )
        .to_owned());
    }
    Ok(s)
}

/// Pares (desplazamiento de `rc` respecto a `top`, solape) con complementariedad exacta.
fn overlaps(top: &[u8], rc: &[u8]) -> Vec<(isize, usize)> {
    let (n, m) = (top.len() as isize, rc.len() as isize);
    (1 - m..n)
        .filter_map(|d| {
            let (from, to) = (d.max(0), (d + m).min(n));
            let ok = (from..to).all(|i| top[i as usize] == rc[(i - d) as usize]);
            (to > from && ok).then_some((d, (to - from) as usize))
        })
        .collect()
}

/// Anilla `top` y `bottom` (ambos 5'→3'). Elige el solape exacto más largo.
pub fn anneal_oligos(top: &str, bottom: &str) -> Result<DsFragment, String> {
    let (top, bottom) = (clean(top)?, clean(bottom)?);
    let rc = revcomp(&bottom);
    let found = overlaps(top.as_bytes(), rc.as_bytes());
    let best = found.iter().map(|&(_, o)| o).max().unwrap_or(0);
    if best < MIN_OVERLAP {
        return Err(trf!(
            "The oligos need at least {} complementary nt to anneal.",
            "Los oligos necesitan al menos {} nt complementarios para anillarse.",
            MIN_OVERLAP
        ));
    }
    let mut at_best = found.iter().filter(|&&(_, o)| o == best);
    let (d, _) = *at_best.next().expect("hay un máximo");
    if at_best.next().is_some() {
        return Err(tr!(
            "The oligos can anneal in more than one register; the result is ambiguous.",
            "Los oligos pueden anillarse en más de un registro; el resultado es ambiguo."
        )
        .to_owned());
    }

    let off = (-d).max(0) as usize;
    let b0 = (d + off as isize) as usize;
    let len = (off + top.len()).max(b0 + rc.len());
    let mut residues = vec![b'N'; len];
    residues[off..off + top.len()].copy_from_slice(top.as_bytes());
    residues[b0..b0 + rc.len()].copy_from_slice(rc.as_bytes());
    Ok(DsFragment {
        residues: String::from_utf8(residues).expect("ASCII"),
        top: off..off + top.len(),
        bottom: b0..b0 + rc.len(),
        parent: "annealed".to_owned(),
        parent_start: 0,
        features: Vec::new(),
        left_enzyme: None,
        right_enzyme: None,
        left_forward: None,
        right_forward: None,
    })
}

/// ADN lineal con la unión y una `misc_feature` por voladizo.
pub fn annealed_sequence(frag: &DsFragment, name: &str) -> Sequence {
    let mut seq = Sequence::new_empty(SeqKind::Dna);
    seq.name = name.to_owned();
    seq.topology = Topology::Linear;
    seq.residues = frag.residues.clone();
    let (t, b) = (&frag.top, &frag.bottom);
    // (rango, tipo de extremo, hebra): el voladizo es de la hebra que sobresale.
    let ends = [
        (
            t.start.min(b.start)..t.start.max(b.start),
            frag.five_end(),
            b.start > t.start,
        ),
        (
            t.end.min(b.end)..t.end.max(b.end),
            frag.three_end(),
            b.end < t.end,
        ),
    ];
    for (range, end, top_strand) in ends {
        if end != End::Blunt {
            seq.features.push(Feature {
                name: end.label(),
                kind: "misc_feature".to_owned(),
                strand: if top_strand {
                    Strand::Forward
                } else {
                    Strand::Reverse
                },
                ranges: vec![range],
                qualifiers: Vec::new(),
            });
        }
    }
    seq
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn anneal_gives_two_five_prime_gatc_overhangs() {
        // revcomp(GATCCCCTTT) = AAAGGGGATC; solape AAAGGG
        let f = anneal_oligos("GATCAAAGGG", "GATCCCCTTT").unwrap();
        assert_eq!(f.residues, "GATCAAAGGGGATC");
        assert_eq!(f.residues.len(), 14);
        assert_eq!(f.five_end(), End::Five("GATC".into()));
        assert_eq!(f.three_end(), End::Five("GATC".into()));
        let s = annealed_sequence(&f, "x");
        assert_eq!(s.features.len(), 2);
        assert!(s.features.iter().all(|x| x.kind == "misc_feature"));
        assert_eq!(s.topology, Topology::Linear);
    }

    #[test]
    fn anneal_reports_three_prime_overhangs() {
        // rc(ACGTGGCCC) = GGGCCACGT solapa CCACGT con el inicio de top
        let f = anneal_oligos("CCACGTAAAA", "ACGTGGCCC").unwrap();
        assert_eq!(f.residues, "GGGCCACGTAAAA");
        assert_eq!(f.five_end(), End::Three("CCC".into()));
        assert_eq!(f.three_end(), End::Three("AAAA".into()));
        let s = annealed_sequence(&f, "x");
        assert_eq!(s.features.len(), 2);
        assert_eq!(s.features[0].strand, Strand::Reverse);
        assert_eq!(s.features[1].strand, Strand::Forward);
    }

    #[test]
    fn blunt_duplex_has_blunt_ends() {
        let f = anneal_oligos("ACGTACGG", "CCGTACGT").unwrap();
        assert_eq!(f.five_end(), End::Blunt);
        assert_eq!(f.three_end(), End::Blunt);
        assert!(annealed_sequence(&f, "x").features.is_empty());
    }

    #[test]
    fn anneal_refuses_oligos_without_overlap() {
        assert!(anneal_oligos("AAAAAAAA", "AAAAAAAA").is_err());
        assert!(anneal_oligos("ACGT", "ACGX").is_err());
        assert!(anneal_oligos("", "ACGT").is_err());
    }

    #[test]
    fn anneal_refuses_tied_offsets() {
        // rc(ATAT) = ATAT cabe en tres posiciones de ATATATAT con solape 4.
        let found = overlaps(b"ATATATAT", b"ATAT");
        let best = found.iter().map(|x| x.1).max().unwrap();
        assert!(found.iter().filter(|x| x.1 == best).count() > 1);
        assert!(anneal_oligos("ATATATAT", "ATAT").is_err());
    }
}
