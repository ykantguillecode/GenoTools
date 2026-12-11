use crate::analysis::iupac::revcomp;

use super::ends::End;

/// Motivo por el que dos extremos no se pueden ligar.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Incompat {
    BluntVsOverhang,
    FiveVsThree,
    LengthDiffers(usize, usize),
    SequenceDiffers(String, String),
}

impl Incompat {
    #[cfg(test)]
    pub fn text(&self) -> String {
        match self {
            Self::BluntVsOverhang => tr!(
                "A blunt end cannot ligate to a sticky end.",
                "Un extremo romo no se liga a un extremo cohesivo."
            )
            .to_owned(),
            Self::FiveVsThree => tr!(
                "A 5' overhang cannot ligate to a 3' overhang.",
                "Un voladizo 5' no se liga a un voladizo 3'."
            )
            .to_owned(),
            Self::LengthDiffers(a, b) => trf!(
                "The overhangs have different lengths ({} nt vs {} nt).",
                "Los voladizos tienen distinta longitud ({} nt frente a {} nt).",
                a,
                b
            ),
            Self::SequenceDiffers(a, b) => trf!(
                "The overhangs {} and {} are not complementary.",
                "Los voladizos {} y {} no son complementarios.",
                a,
                b
            ),
        }
    }
}

/// `left` (extremo 3' del primer fragmento) y `right` (extremo 5' del siguiente).
pub fn compatible(left: &End, right: &End) -> Result<(), Incompat> {
    match (left, right) {
        (End::Blunt, End::Blunt) => Ok(()),
        (End::Five(a), End::Five(b)) | (End::Three(a), End::Three(b)) => {
            if a.len() != b.len() {
                Err(Incompat::LengthDiffers(a.len(), b.len()))
            } else if a.eq_ignore_ascii_case(&revcomp(b)) {
                Ok(())
            } else {
                Err(Incompat::SequenceDiffers(a.clone(), b.clone()))
            }
        }
        (End::Blunt, _) | (_, End::Blunt) => Err(Incompat::BluntVsOverhang),
        _ => Err(Incompat::FiveVsThree),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::restriction::{Digest, ENZYMES};
    use crate::model::{SeqKind, Sequence, Topology};

    fn five(s: &str) -> End {
        End::Five(s.to_owned())
    }

    /// Extremo izquierdo del fragmento que sigue al corte de `name` en `site`.
    fn left_end(site: &str, name: &str) -> End {
        let mut s = Sequence::new_empty(SeqKind::Dna);
        s.residues = format!("AA{site}AA");
        s.topology = Topology::Linear;
        let d = Digest::analyse(&s);
        let x = d
            .sites
            .iter()
            .find(|x| ENZYMES[x.enzyme].name == name)
            .unwrap();
        let (t, b) = (x.top_cut, x.bottom_cut);
        if b > t {
            End::Five(s.residues[t..b].to_owned())
        } else {
            assert_eq!(t, b);
            End::Blunt
        }
    }

    #[test]
    fn blunt_pair_ligates() {
        assert_eq!(compatible(&End::Blunt, &End::Blunt), Ok(()));
    }

    #[test]
    fn matching_five_prime_overhangs_ligate() {
        assert_eq!(compatible(&five("AATT"), &five("AATT")), Ok(()));
        assert_eq!(compatible(&five("GATC"), &five("gatc")), Ok(()));
        assert_eq!(
            compatible(&End::Three("ACGT".into()), &End::Three("ACGT".into())),
            Ok(())
        );
    }

    #[test]
    fn blunt_against_five_prime_overhang_is_incompatible() {
        let r = Err(Incompat::BluntVsOverhang);
        assert_eq!(compatible(&End::Blunt, &five("AATT")), r);
        assert_eq!(compatible(&five("AATT"), &End::Blunt), r);
    }

    #[test]
    fn smai_against_xmai_is_incompatible() {
        let smai = left_end("CCCGGG", "SmaI");
        let xmai = left_end("CCCGGG", "XmaI");
        assert_eq!(smai, End::Blunt);
        assert_eq!(xmai, five("CCGG"));
        assert_eq!(compatible(&smai, &xmai), Err(Incompat::BluntVsOverhang));
    }

    #[test]
    fn five_against_three_overhang_is_incompatible() {
        let r = compatible(&five("AATT"), &End::Three("AATT".into()));
        assert_eq!(r, Err(Incompat::FiveVsThree));
    }

    #[test]
    fn different_overhang_sequences_name_both() {
        let e = compatible(&five("AATT"), &five("GATC")).unwrap_err();
        let t = e.text();
        assert!(t.contains("AATT") && t.contains("GATC"), "{t}");
        let e = compatible(&five("AATT"), &five("AATTC")).unwrap_err();
        let t = e.text();
        assert!(t.contains('4') && t.contains('5'), "{t}");
    }
}
