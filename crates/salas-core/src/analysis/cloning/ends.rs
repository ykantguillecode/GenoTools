use std::ops::Range;

use crate::analysis::iupac::{complement, revcomp};
use crate::analysis::overlap::Orientation;
use crate::analysis::restriction::ENZYMES;
use crate::model::Feature;
use crate::model::provenance::fingerprint;

/// Extremo de un fragmento bicatenario; el voladizo se lee 5'->3'.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum End {
    Blunt,
    Five(String),
    Three(String),
}

impl End {
    pub fn label(&self) -> String {
        match self {
            Self::Blunt => tr!("blunt", "romo").to_owned(),
            Self::Five(s) => format!("5' {s}"),
            Self::Three(s) => format!("3' {s}"),
        }
    }
}

/// Fragmento de doble hebra derivado de una digestión; nunca se persiste.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DsFragment {
    /// Unión de ambas hebras, en sentido de la hebra superior.
    pub residues: String,
    pub top: Range<usize>,
    pub bottom: Range<usize>,
    pub parent: String,
    /// `residues[0]` es la base `parent_start` (mod len) del padre; tras
    /// `reverse_complement` conserva el valor del fragmento original.
    pub parent_start: usize,
    pub features: Vec<Feature>,
    pub left_enzyme: Option<&'static str>,
    pub right_enzyme: Option<&'static str>,
    /// `Some(true)`: el sitio que hizo el corte izquierdo apunta a la derecha (queda a su izquierda).
    /// `None` en un extremo romo de entrada lineal.
    pub left_forward: Option<bool>,
    pub right_forward: Option<bool>,
}

impl DsFragment {
    pub fn five_end(&self) -> End {
        let (t, b) = (self.top.start, self.bottom.start);
        match b.cmp(&t) {
            std::cmp::Ordering::Equal => End::Blunt,
            std::cmp::Ordering::Greater => End::Five(self.residues[t..b].to_owned()),
            std::cmp::Ordering::Less => End::Three(revcomp(&self.residues[b..t])),
        }
    }

    pub fn three_end(&self) -> End {
        let (t, b) = (self.top.end, self.bottom.end);
        match b.cmp(&t) {
            std::cmp::Ordering::Equal => End::Blunt,
            std::cmp::Ordering::Greater => End::Five(revcomp(&self.residues[t..b])),
            std::cmp::Ordering::Less => End::Three(self.residues[b..t].to_owned()),
        }
    }

    pub fn reverse_complement(&self) -> DsFragment {
        let n = self.residues.len();
        let mirror = |r: &Range<usize>| n - r.end..n - r.start;
        DsFragment {
            residues: revcomp(&self.residues),
            top: mirror(&self.bottom),
            bottom: mirror(&self.top),
            parent: self.parent.clone(),
            parent_start: self.parent_start,
            features: self.features.iter().map(|f| f.mirrored(n)).collect(),
            left_enzyme: self.right_enzyme,
            right_enzyme: self.left_enzyme,
            left_forward: self.right_forward.map(|f| !f),
            right_forward: self.left_forward.map(|f| !f),
        }
    }

    pub fn top_residues(&self) -> &str {
        &self.residues[self.top.clone()]
    }
}

/// Dos líneas alineadas alrededor de `at` (±`flank` bases): la hebra superior y
/// la inferior (complemento, sin invertir). La inferior empieza en `bottom_offset`;
/// antes de él se rellena con espacios.
pub fn junction_text(top: &str, bottom_offset: usize, at: usize, flank: usize) -> (String, String) {
    let from = at.saturating_sub(flank).min(top.len());
    let to = (at + flank).min(top.len());
    let window = &top[from..to];
    let bottom = window
        .chars()
        .enumerate()
        .map(|(i, c)| {
            if from + i >= bottom_offset {
                complement(c, false)
            } else {
                ' '
            }
        })
        .collect();
    (window.to_owned(), bottom)
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Junction {
    pub position: usize,
    pub end: String,
    pub left_enzyme: Option<&'static str>,
    pub right_enzyme: Option<&'static str>,
}

/// Menor rotación lexicográfica (O(n^2); las construcciones son pequeñas).
fn min_rotation(s: &str) -> String {
    let doubled = format!("{s}{s}");
    (0..s.len())
        .map(|i| &doubled[i..i + s.len()])
        .min()
        .unwrap_or("")
        .to_owned()
}

pub(super) fn canonical_fingerprint(top: &str) -> String {
    fingerprint(&min_rotation(top).min(min_rotation(&revcomp(top))))
}

/// Rasgos del fragmento en coordenadas de su hebra superior, desplazados `offset`.
pub(super) fn shifted(f: &DsFragment, offset: usize) -> impl Iterator<Item = Feature> + '_ {
    f.features.iter().filter_map(move |feat| {
        let ok = feat
            .ranges
            .iter()
            .all(|r| r.start >= f.top.start && r.end <= f.top.end);
        ok.then(|| Feature {
            ranges: feat
                .ranges
                .iter()
                .map(|r| r.start - f.top.start + offset..r.end - f.top.start + offset)
                .collect(),
            ..feat.clone()
        })
    })
}

/// El fragmento del inserto en la orientación pedida.
pub(super) fn oriented(f: &DsFragment, o: Orientation) -> DsFragment {
    match o {
        Orientation::Forward => f.clone(),
        Orientation::Reverse => f.reverse_complement(),
    }
}

pub(super) fn enzyme_names(enzymes: &[usize]) -> Vec<String> {
    enzymes
        .iter()
        .map(|&e| ENZYMES[e].name.to_owned())
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::restriction::{Digest, ENZYMES};
    use crate::model::{SeqKind, Sequence, Strand, Topology};

    fn frag(residues: &str, top: Range<usize>, bottom: Range<usize>) -> DsFragment {
        DsFragment {
            residues: residues.to_owned(),
            top,
            bottom,
            parent: "p".to_owned(),
            parent_start: 0,
            features: Vec::new(),
            left_enzyme: Some("L"),
            right_enzyme: Some("R"),
            left_forward: None,
            right_forward: None,
        }
    }

    /// Cortes (top, bottom) reales de `name` en `residues` (lineal).
    fn cut(residues: &str, name: &str) -> (usize, usize) {
        let mut s = Sequence::new_empty(SeqKind::Dna);
        s.residues = residues.to_owned();
        s.topology = Topology::Linear;
        let d = Digest::analyse(&s);
        let site = d
            .sites
            .iter()
            .find(|x| ENZYMES[x.enzyme].name == name)
            .unwrap();
        (site.top_cut, site.bottom_cut)
    }

    #[test]
    fn blunt_ends_from_equal_cuts() {
        let f = frag("AAAA", 0..4, 0..4);
        assert_eq!((f.five_end(), f.three_end()), (End::Blunt, End::Blunt));
        // SmaI corta romo: cortes iguales en ambas hebras.
        let (t, b) = cut("AACCCGGGAA", "SmaI");
        assert_eq!(t, b);
        assert_eq!(f.five_end().label(), "blunt");
    }

    #[test]
    fn five_prime_overhang_reads_top_strand() {
        // Derecha del corte de EcoRI en AAGAATTCAA: top desde 3, bottom desde 7.
        let (t, b) = cut("AAGAATTCAA", "EcoRI");
        assert_eq!((t, b), (3, 7));
        let f = frag("AATTCAA", 0..7, 4..7);
        assert_eq!(f.five_end(), End::Five("AATT".into()));
        assert_eq!(f.five_end().label(), "5' AATT");
        // Izquierda del corte: top termina en 3, bottom en 7.
        let g = frag("AAGAATT", 0..3, 0..7);
        assert_eq!(g.three_end(), End::Five("AATT".into()));
        // Tipo IIS: BsaI deja 4 nt 5'.
        let (t, b) = cut("GGTCTCAAAAAAAAAA", "BsaI");
        assert_eq!(b - t, 4);
    }

    #[test]
    fn three_prime_overhang_reads_bottom_strand() {
        // PstI CTGCA^G: top_cut > bottom_cut.
        let (t, b) = cut("AACTGCAGAA", "PstI");
        assert_eq!((t, b), (7, 3));
        // Fragmento derecho: residues = base 3..10 = "GCAGAA"+..., top desde 7.
        let f = frag("TGCAGAA", 4..7, 0..7);
        assert_eq!(f.five_end(), End::Three("TGCA".into()));
        // Fragmento izquierdo: top acaba en 7, bottom en 3.
        let g = frag("AACTGCA", 0..7, 0..3);
        assert_eq!(g.three_end(), End::Three("TGCA".into()));
    }

    #[test]
    fn reverse_complement_swaps_strand_ranges() {
        let mut f = frag("AATTCAA", 0..7, 4..7);
        f.features.push(Feature {
            name: "x".into(),
            kind: "misc".into(),
            strand: Strand::Forward,
            ranges: vec![1..3],
            qualifiers: Vec::new(),
        });
        let r = f.reverse_complement();
        assert_eq!(r.residues, "TTGAATT");
        assert_eq!((r.top.clone(), r.bottom.clone()), (0..3, 0..7));
        assert_eq!(r.three_end(), End::Five("AATT".into()));
        assert_eq!(r.features[0].ranges, vec![4..6]);
        assert_eq!(r.features[0].strand, Strand::Reverse);
        assert_eq!((r.left_enzyme, r.right_enzyme), (Some("R"), Some("L")));
        assert_eq!(r.reverse_complement().residues, f.residues);
        assert_eq!(f.top_residues(), "AATTCAA");
    }

    #[test]
    fn junction_text_shows_both_strands() {
        let (t, b) = junction_text("AAGAATTCAA", 4, 5, 3);
        assert_eq!(t, "GAATTC");
        assert_eq!(b, "  TAAG");
    }
}
