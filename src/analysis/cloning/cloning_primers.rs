//! Primers automáticos para clonación por restricción: cada primer lleva una
//! cola `espaciador + sitio` y una región de unión en el extremo del inserto.

use crate::analysis::iupac::is_acgt;
use crate::analysis::iupac::revcomp;
use crate::analysis::primer_design::{self, Candidate, DesignOptions};
use crate::analysis::restriction::{Digest, ENZYMES};
use crate::analysis::tails::TailKind;
use crate::analysis::tm::TmParams;
use crate::model::primer::Primer;
use crate::model::{SeqKind, Sequence};

/// Bases de relleno 5′ para que el enzima corte cerca del extremo del producto.
const SPACER: &str = "GGG";

#[derive(Clone, Debug)]
pub struct CloningPrimers {
    pub forward: Primer,
    pub reverse: Primer,
    /// Tm de la región de unión (sin cola).
    pub forward_tm: f64,
    pub reverse_tm: f64,
    pub warnings: Vec<String>,
}

fn tail(enzyme: usize, reverse: bool) -> Result<String, String> {
    let e = &ENZYMES[enzyme];
    if !is_acgt(&e.site) {
        return Err(trf!(
            "The site of {} has ambiguous bases and cannot be written in a primer.",
            "El sitio de {} tiene bases ambiguas y no se puede escribir en un primer.",
            e.name,
        ));
    }
    // La pareja inversa lleva el sitio en su propia hebra: revcomp del que
    // queda en la hebra superior del producto.
    let site = if reverse {
        revcomp(&e.site)
    } else {
        e.site.clone()
    };
    Ok(TailKind::Restriction {
        enzyme: e.name.into(),
        site,
        spacer: SPACER.into(),
    }
    .tail_sequence())
}

fn best<'a>(list: &'a [Candidate], other: Option<&Candidate>) -> Option<&'a Candidate> {
    list.iter().min_by(|a, b| {
        let cost = |c: &Candidate| c.penalty + other.map_or(0.0, |o| 2.0 * (c.tm - o.tm).abs());
        cost(a).total_cmp(&cost(b))
    })
}

/// `five` y `three` son índices en `ENZYMES`: el sitio de `five` queda en el
/// extremo 5′ del inserto y el de `three` en el 3′.
pub fn cloning_primers(
    insert: &Sequence,
    five: usize,
    three: usize,
    reaction: &TmParams,
    options: &DesignOptions,
) -> Result<CloningPrimers, String> {
    if insert.kind != SeqKind::Dna || !insert.residues.is_ascii() {
        return Err(tr!(
            "Primer design is available for DNA.",
            "El diseño está disponible para ADN."
        )
        .to_owned());
    }
    options.check()?;
    let ftail = tail(five, false)?;
    let rtail = tail(three, true)?;

    // Candidatos anclados al extremo: el inicio (directo) o el final (inverso).
    let fwd = primer_design::candidates_anchored(insert, false, reaction, options);
    let rev = primer_design::candidates_anchored(insert, true, reaction, options);

    let f0 = best(&fwd, None);
    let r0 = best(&rev, f0);
    let (Some(_), Some(r)) = (f0, r0) else {
        return Err(tr!(
            "No primer ends fit the Tm window at the insert ends.",
            "Ningún extremo de primer cumple la ventana de Tm en los extremos del inserto."
        )
        .to_owned());
    };
    let f = best(&fwd, Some(r)).expect("non-empty");

    let mut warnings = Vec::new();
    if (f.tm - r.tm).abs() > options.max_tm_difference {
        warnings.push(trf!(
            "The primers differ by {:.1} °C in Tm.",
            "Los primers difieren {:.1} °C en Tm.",
            (f.tm - r.tm).abs(),
        ));
    }
    let counts = Digest::analyse(insert).counts;
    for (idx, side) in [(five, "5'"), (three, "3'")] {
        if counts[idx] > 0 {
            warnings.push(trf!(
                "{} ({}) cuts inside the insert ({} site(s)).",
                "{} ({}) corta dentro del inserto ({} sitio(s)).",
                ENZYMES[idx].name,
                side,
                counts[idx],
            ));
        }
    }

    let make = |label: &str, tail: &str, enzyme: usize, c: &Candidate| Primer {
        name: format!("{}-{label}-{}", insert.name, ENZYMES[enzyme].name),
        sequence: format!("{tail}{}", c.sequence),
        tail_len: tail.len(),
        color: None,
    };
    Ok(CloningPrimers {
        forward: make("F", &ftail, five, f),
        reverse: make("R", &rtail, three, r),
        forward_tm: f.tm,
        reverse_tm: r.tm,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn enz(name: &str) -> usize {
        ENZYMES.iter().position(|e| e.name == name).unwrap()
    }

    fn insert(residues: &str) -> Sequence {
        let mut s = Sequence::new_empty(SeqKind::Dna);
        s.name = "Ins".into();
        s.residues = residues.into();
        s
    }

    // Sin GAATTC, GGATCC ni GGTCTC dentro.
    const BODY: &str =
        "ATGACCGTTAAGCTGCACGATCTGAAAGTCCGTAACCTGGACTTCATCGGTTACGCTAAGCAGTTCGACCTGATCTAA";

    #[test]
    fn cloning_primers_carry_the_chosen_sites() {
        let ins = insert(BODY);
        let p = cloning_primers(
            &ins,
            enz("EcoRI"),
            enz("BamHI"),
            &TmParams::default(),
            &DesignOptions::default(),
        )
        .unwrap();
        assert!(p.forward.sequence.starts_with("GGGGAATTC"));
        assert!(
            p.forward.binding_region().len() >= 18 && BODY.starts_with(p.forward.binding_region())
        );
        // El inverso lleva el sitio en su hebra: revcomp(GGATCC) = GGATCC (palíndromo).
        assert!(p.reverse.sequence.starts_with("GGGGGATCC"));
        assert_eq!(
            revcomp(p.reverse.binding_region()),
            BODY[BODY.len() - p.reverse.binding_len()..]
        );
        assert!(p.warnings.is_empty(), "{:?}", p.warnings);

        // No palíndromo: BsaI GGTCTC se escribe como GAGACC en el inverso.
        let q = cloning_primers(
            &ins,
            enz("BsaI"),
            enz("BsaI"),
            &TmParams::default(),
            &DesignOptions::default(),
        )
        .unwrap();
        assert!(q.forward.sequence.starts_with("GGGGGTCTC"));
        assert!(q.reverse.sequence.starts_with("GGGGAGACC"));
    }

    #[test]
    fn cloning_primers_warn_when_the_site_is_internal() {
        let ins = insert(&format!("{}GAATTC{}", &BODY[..40], &BODY[40..]));
        let p = cloning_primers(
            &ins,
            enz("EcoRI"),
            enz("BamHI"),
            &TmParams::default(),
            &DesignOptions::default(),
        )
        .unwrap();
        assert_eq!(p.warnings.len(), 1);
        assert!(p.warnings[0].contains("EcoRI"));
    }

    #[test]
    fn cloning_primers_respect_the_tm_window() {
        let ins = insert(BODY);
        let o = DesignOptions::default();
        let p =
            cloning_primers(&ins, enz("EcoRI"), enz("BamHI"), &TmParams::default(), &o).unwrap();
        for tm in [p.forward_tm, p.reverse_tm] {
            assert!((o.min_tm..=o.max_tm).contains(&tm), "{tm}");
        }
        let impossible = DesignOptions {
            min_tm: 90.0,
            max_tm: 95.0,
            preferred_tm: 92.0,
            ..o
        };
        assert!(
            cloning_primers(
                &ins,
                enz("EcoRI"),
                enz("BamHI"),
                &TmParams::default(),
                &impossible
            )
            .is_err()
        );
    }

    #[test]
    fn incoherent_design_options_are_rejected() {
        let bad = DesignOptions {
            min_len: 30,
            max_len: 10,
            ..DesignOptions::default()
        };
        let r = cloning_primers(
            &insert(BODY),
            enz("EcoRI"),
            enz("BamHI"),
            &TmParams::default(),
            &bad,
        );
        assert!(r.is_err());
    }
}
