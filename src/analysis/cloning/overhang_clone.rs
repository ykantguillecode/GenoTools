use std::path::PathBuf;

use super::part_ref;
use crate::analysis::iupac::complement;
use crate::analysis::overlap::Orientation;
use crate::model::provenance::{
    CloningProvenance, GC, JunctionRef, TA, TOPO_BLUNT, TOPO_DIRECTIONAL, TOPO_TA,
};
use crate::model::{DocumentData, Feature, Sequence, Topology};
use crate::time::utc_timestamp;

use super::ends::{DsFragment, Junction, canonical_fingerprint, oriented, shifted};
use super::ligate::compatible;

/// Prefijo 5' del inserto en TOPO direccional; el voladizo 5' del vector es su revcomp
/// (la bibliografía del fabricante lo escribe "GTGG", misma hebra leída 3'->5'). Se deriva, no se fija.
pub const DIRECTIONAL_PREFIX: &str = "CACC";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Chemistry {
    Ta,
    Gc,
    TopoTa,
    TopoDirectional,
    TopoBlunt,
}

impl Chemistry {
    pub fn label(&self) -> String {
        match self {
            Self::Ta => tr!("TA cloning", "Clonación TA"),
            Self::Gc => tr!("GC cloning", "Clonación GC"),
            Self::TopoTa => tr!("TOPO TA cloning", "Clonación TOPO TA"),
            Self::TopoDirectional => tr!("Directional TOPO cloning", "Clonación TOPO direccional"),
            Self::TopoBlunt => tr!("Blunt TOPO cloning", "Clonación TOPO de extremos romos"),
        }
        .to_owned()
    }

    pub fn protocol(&self) -> &'static str {
        match self {
            Self::Ta => TA,
            Self::Gc => GC,
            Self::TopoTa => TOPO_TA,
            Self::TopoDirectional => TOPO_DIRECTIONAL,
            Self::TopoBlunt => TOPO_BLUNT,
        }
    }

    /// (base 3' del vector, base 3' del inserto) en las químicas con cola de una base.
    fn tails(&self) -> Option<(char, char)> {
        match self {
            Self::Ta | Self::TopoTa => Some(('T', 'A')),
            Self::Gc => Some(('G', 'C')),
            Self::TopoDirectional | Self::TopoBlunt => None,
        }
    }
}

#[derive(Clone, Debug)]
pub struct OverhangProduct {
    pub residues: String,
    pub features: Vec<Feature>,
    pub orientation: Orientation,
    pub junctions: Vec<Junction>,
    pub warnings: Vec<String>,
    pub fingerprint: String,
}

#[derive(Clone, Debug, Default)]
pub struct OverhangResult {
    pub products: Vec<OverhangProduct>,
    pub warnings: Vec<String>,
    /// Si existe, `products` está vacío.
    pub refusal: Option<String>,
}

fn base_fragment(
    seq: &Sequence,
    residues: String,
    top: std::ops::Range<usize>,
    bottom: std::ops::Range<usize>,
    shift: usize,
) -> DsFragment {
    DsFragment {
        residues,
        top,
        bottom,
        parent: seq.name.clone(),
        parent_start: 0,
        features: seq
            .features
            .iter()
            .map(|f| Feature {
                ranges: f
                    .ranges
                    .iter()
                    .map(|r| r.start + shift..r.end + shift)
                    .collect(),
                ..f.clone()
            })
            .collect(),
        left_enzyme: None,
        right_enzyme: None,
        left_forward: None,
        right_forward: None,
    }
}

/// Duplex con un único voladizo 3' de una base (`tail`) en cada extremo.
fn tailed(seq: &Sequence, tail: char) -> DsFragment {
    let n = seq.residues.len();
    let residues = format!("{}{}{tail}", complement(tail, false), seq.residues);
    // La hebra superior lleva la cola 3' (1..n+2); la inferior, la suya a la izquierda (0..n+1).
    base_fragment(seq, residues, 1..n + 2, 0..n + 1, 1)
}

fn blunt(seq: &Sequence) -> DsFragment {
    let n = seq.residues.len();
    base_fragment(seq, seq.residues.clone(), 0..n, 0..n, 0)
}

/// Inserto con `n` bases 5' monocatenarias a la izquierda (hebra inferior desde `n`).
fn five_overhang_insert(seq: &Sequence, n: usize) -> DsFragment {
    let m = seq.residues.len();
    base_fragment(seq, seq.residues.clone(), 0..m, n..m, 0)
}

/// Vector romo a la izquierda con voladizo 5' a la derecha: la hebra inferior sobresale
/// `prefix.len()` bases, de modo que `three_end()` lee `revcomp(prefix)`.
fn five_overhang_vector(seq: &Sequence, prefix: &str) -> DsFragment {
    let n = seq.residues.len();
    let residues = format!("{}{prefix}", seq.residues);
    base_fragment(seq, residues, 0..n, 0..n + prefix.len(), 0)
}

fn refuse(msg: String) -> OverhangResult {
    OverhangResult {
        refusal: Some(msg),
        ..Default::default()
    }
}

pub fn overhang_clone(vector: &Sequence, insert: &Sequence, chem: Chemistry) -> OverhangResult {
    for s in [vector, insert] {
        if s.topology == Topology::Circular {
            return refuse(trf!(
                "\"{}\" is circular; {} needs linear molecules",
                "\"{}\" es circular; {} necesita moléculas lineales",
                s.name,
                chem.label()
            ));
        }
        if s.residues.is_empty() {
            return refuse(trf!("\"{}\" is empty", "\"{}\" está vacía", s.name));
        }
    }
    let mut warnings = Vec::new();
    let (v, i0, orientations): (DsFragment, DsFragment, &[Orientation]) = match chem.tails() {
        Some((tv, ti)) => (
            tailed(vector, tv),
            tailed(insert, ti),
            &[Orientation::Forward, Orientation::Reverse],
        ),
        None if chem == Chemistry::TopoBlunt => (
            blunt(vector),
            blunt(insert),
            &[Orientation::Forward, Orientation::Reverse],
        ),
        None => {
            if !insert
                .residues
                .get(..DIRECTIONAL_PREFIX.len())
                .is_some_and(|p| p.eq_ignore_ascii_case(DIRECTIONAL_PREFIX))
            {
                return refuse(trf!(
                    "Directional TOPO needs the insert to start with {} (5' end of the top strand)",
                    "TOPO direccional necesita que el inserto empiece por {} (extremo 5' de la hebra superior)",
                    DIRECTIONAL_PREFIX
                ));
            }
            if insert
                .residues
                .get(4..7)
                .is_some_and(|c| c.eq_ignore_ascii_case("ATG"))
            {
                warnings.push(
                    tr!(
                        "ATG follows CACC directly: the start codon is in frame with the vector's upstream sequence",
                        "ATG sigue directamente a CACC: el codón de inicio queda en fase con la secuencia anterior del vector"
                    )
                    .to_owned(),
                );
            }
            (
                five_overhang_vector(vector, DIRECTIONAL_PREFIX),
                five_overhang_insert(insert, DIRECTIONAL_PREFIX.len()),
                &[Orientation::Forward],
            )
        }
    };
    let mut products: Vec<OverhangProduct> = Vec::new();
    for &o in orientations {
        let i = oriented(&i0, o);
        if compatible(&v.three_end(), &i.five_end()).is_err()
            || compatible(&i.three_end(), &v.five_end()).is_err()
        {
            continue;
        }
        let vtop = v.top_residues();
        let top = format!("{vtop}{}", i.top_residues());
        let fp = canonical_fingerprint(&top);
        if products.iter().any(|p| p.fingerprint == fp) {
            continue;
        }
        let mut features: Vec<Feature> = shifted(&v, 0).collect();
        features.extend(shifted(&i, vtop.len()));
        let pwarn = if orientations.len() > 1 {
            vec![
                tr!(
                    "the insert has no directionality: both orientations are possible",
                    "el inserto no tiene direccionalidad: son posibles ambas orientaciones"
                )
                .to_owned(),
            ]
        } else {
            Vec::new()
        };
        products.push(OverhangProduct {
            junctions: vec![
                Junction {
                    position: vtop.len(),
                    end: v.three_end().label(),
                    left_enzyme: None,
                    right_enzyme: None,
                },
                Junction {
                    position: 0,
                    end: i.three_end().label(),
                    left_enzyme: None,
                    right_enzyme: None,
                },
            ],
            residues: top,
            features,
            orientation: o,
            warnings: pwarn,
            fingerprint: fp,
        });
    }
    OverhangResult {
        products,
        warnings,
        refusal: None,
    }
}

pub fn overhang_provenance(
    vector: &Sequence,
    insert: &Sequence,
    chem: Chemistry,
    p: &OverhangProduct,
    sources: [Option<PathBuf>; 2],
) -> CloningProvenance {
    let [vector_source, insert_source] = sources;
    let dropped = [vector, insert]
        .iter()
        .flat_map(|s| s.features.iter())
        .filter(|f| !p.features.iter().any(|x| x.name == f.name))
        .map(|f| f.name.clone())
        .collect();
    CloningProvenance {
        created_at: utc_timestamp(),
        application: env!("CARGO_PKG_VERSION").to_owned(),
        vector: part_ref(
            vector,
            vector_source,
            Vec::new(),
            (0, vector.len()),
            Orientation::Forward,
        ),
        inserts: vec![part_ref(
            insert,
            insert_source,
            Vec::new(),
            (0, insert.len()),
            p.orientation,
        )],
        junctions: p
            .junctions
            .iter()
            .map(|j| JunctionRef {
                position: j.position,
                end: j.end.clone(),
                enzymes: "-/-".to_owned(),
            })
            .collect(),
        product_len: p.residues.len(),
        topology: Topology::Circular,
        dropped_features: dropped,
        protocol: Some(chem.protocol().to_owned()),
    }
}

/// Documento circular del producto con sus rasgos y su procedencia.
pub fn product_document(
    chem: Chemistry,
    p: &OverhangProduct,
    prov: CloningProvenance,
    name: String,
) -> DocumentData {
    super::product_document(
        trf!("{} product", "Producto de {}", chem.label()),
        Topology::Circular,
        &p.residues,
        &p.features,
        prov,
        name,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::cloning::ends::End;
    use crate::analysis::fixtures::{dna, feat};
    use crate::analysis::iupac::revcomp;
    use crate::model::Provenance;

    const FILLER: &str = "GATTACAGGCTTAACCGGTCATGCAGTCCATTGGACCTAGGTCAAGCTTCGAGCTAGACG";

    fn vector() -> Sequence {
        assert_eq!(FILLER.len(), 60);
        let mut v = dna("vec", FILLER, false);
        v.features = vec![feat("ori", 10..30), feat("edge", 50..60)];
        v
    }

    fn insert() -> Sequence {
        let mut i = dna("ins", "ACGTTGCAAGCTTGACCGATAGCTAGGCTA", false);
        assert_eq!(i.residues.len(), 30);
        i.features = vec![feat("cds", 5..20)];
        i
    }

    fn directional() -> Sequence {
        let mut i = dna(
            "dir",
            &format!("CACCATG{}", "GCTAGGTCCATGAGTCAATGGCAT"),
            false,
        );
        assert_eq!(i.residues.len(), 31);
        i.features = vec![feat("orf", 4..20)];
        i
    }

    fn count(hay: &str, needle: &str) -> usize {
        let wrapped = format!("{hay}{}", &hay[..needle.len() - 1]);
        wrapped.matches(needle).count()
    }

    #[test]
    fn provenance_json_is_pinned() {
        let (v, i) = (vector(), insert());
        let r = overhang_clone(&v, &i, Chemistry::Ta);
        let p = overhang_provenance(
            &v,
            &i,
            Chemistry::Ta,
            &r.products[0],
            [Some("/v.gb".into()), Some("/i.gb".into())],
        );
        assert_eq!(
            crate::analysis::fixtures::provenance_json(&p),
            r#"{"created_at":"T","application":"V","vector":{"name":"vec","topology":"Linear","length":60,"source":"/v.gb","fingerprint":"03b72c290add0491","enzymes":[],"fragment_start":0,"fragment_len":60,"orientation":"forward"},"inserts":[{"name":"ins","topology":"Linear","length":30,"source":"/i.gb","fingerprint":"3470982ad3218184","enzymes":[],"fragment_start":0,"fragment_len":30,"orientation":"forward"}],"junctions":[{"position":61,"end":"3' T","enzymes":"-/-"},{"position":0,"end":"3' A","enzymes":"-/-"}],"product_len":92,"topology":"Circular","protocol":"ta"}"#
        );
    }

    #[test]
    fn tailed_ends_are_single_base_three_prime() {
        let f = tailed(&insert(), 'A');
        assert_eq!(f.five_end(), End::Three("A".into()));
        assert_eq!(f.three_end(), End::Three("A".into()));
        assert_eq!(f.top_residues().len(), 31);
        assert_eq!(f.top_residues().len() + 1, f.residues.len());
        let g = tailed(&vector(), 'T');
        assert_eq!(compatible(&g.three_end(), &f.five_end()), Ok(()));
        assert_eq!(compatible(&f.three_end(), &g.five_end()), Ok(()));
    }

    #[test]
    fn ta_cloning_gives_exactly_two_oriented_products() {
        let r = overhang_clone(&vector(), &insert(), Chemistry::Ta);
        assert_eq!(r.refusal, None);
        assert_eq!(r.products.len(), 2);
        let o: Vec<_> = r.products.iter().map(|p| p.orientation).collect();
        assert_eq!(o, [Orientation::Forward, Orientation::Reverse]);
        let (v, i) = (vector().residues, insert().residues);
        assert_eq!(r.products[0].residues, format!("{v}T{i}A"));
        assert_eq!(r.products[1].residues, format!("{v}T{}A", revcomp(&i)));
    }

    #[test]
    fn both_ta_products_carry_the_orientation_warning() {
        let r = overhang_clone(&vector(), &insert(), Chemistry::Ta);
        for p in &r.products {
            assert!(p.warnings.iter().any(|w| w.contains("both orientations")));
        }
    }

    #[test]
    fn ta_product_length_adds_the_two_tails() {
        let r = overhang_clone(&vector(), &insert(), Chemistry::Ta);
        assert_eq!(r.products[0].residues.len(), 60 + 30 + 2);
        assert_eq!(r.products[0].junctions[0].end, "3' T");
        assert_eq!(r.products[0].junctions[0].position, 61);
        assert_eq!(r.products[0].junctions[1].end, "3' A");
    }

    #[test]
    fn gc_cloning_uses_g_and_c_tails() {
        let r = overhang_clone(&vector(), &insert(), Chemistry::Gc);
        assert_eq!(r.products.len(), 2);
        let (v, i) = (vector().residues, insert().residues);
        assert_eq!(r.products[0].residues, format!("{v}G{i}C"));
        assert_eq!(r.products[0].junctions[0].end, "3' G");
        assert_eq!(r.products[0].junctions[1].end, "3' C");
    }

    #[test]
    fn a_palindromic_insert_dedups_to_one_product() {
        let pal = dna("pal", "GGATCCAAAGGGCCCTTTGGATCC", false);
        let r = overhang_clone(&vector(), &pal, Chemistry::Ta);
        assert_eq!(r.products.len(), 1);
    }

    #[test]
    fn a_circular_input_is_refused_with_a_reason() {
        let circ = dna("ring", FILLER, true);
        for (v, i, name) in [(&circ, &insert(), "ring"), (&vector(), &circ, "ring")] {
            let r = overhang_clone(v, i, Chemistry::Ta);
            assert!(r.products.is_empty());
            let why = r.refusal.unwrap();
            assert!(why.contains(name) && why.contains("circular"), "{why}");
        }
    }

    #[test]
    fn features_of_both_parts_are_carried() {
        let (v, i) = (vector(), insert());
        let r = overhang_clone(&v, &i, Chemistry::Ta);
        let p = &r.products[0];
        let at = |n: &str| p.features.iter().find(|f| f.name == n).unwrap().ranges[0].clone();
        assert_eq!(&p.residues[at("ori")], &v.residues[10..30]);
        assert_eq!(&p.residues[at("edge")], &v.residues[50..60]);
        assert_eq!(&p.residues[at("cds")], &i.residues[5..20]);
        let prov = overhang_provenance(&v, &i, Chemistry::Ta, p, [None, None]);
        assert!(prov.dropped_features.is_empty());
        assert_eq!(prov.protocol.as_deref(), Some(TA));
        let d = product_document(Chemistry::Ta, p, prov.clone(), "x".into());
        assert_eq!(d.provenance, Some(Provenance::Cloning(prov)));
    }

    #[test]
    fn directional_topo_without_cacc_is_refused_with_the_cacc_message() {
        let i = dna("nocacc", "GGGGATGGCTAGGTCCATGAGTCAATGGCAT", false);
        let r = overhang_clone(&vector(), &i, Chemistry::TopoDirectional);
        assert!(r.products.is_empty());
        assert!(r.refusal.unwrap().contains("CACC"));
    }

    #[test]
    fn directional_topo_with_cacc_gives_one_product_in_frame() {
        let r = overhang_clone(&vector(), &directional(), Chemistry::TopoDirectional);
        assert_eq!(r.refusal, None);
        assert_eq!(r.products.len(), 1);
        assert!(r.warnings.iter().any(|w| w.contains("in frame")));
        assert_eq!(r.products[0].orientation, Orientation::Forward);
        assert_eq!(r.products[0].junctions[0].end, "5' GGTG");
        assert_eq!(r.products[0].residues.len(), 60 + 31);
    }

    #[test]
    fn directional_topo_keeps_the_cacc_exactly_once() {
        let d = directional();
        let r = overhang_clone(&vector(), &d, Chemistry::TopoDirectional);
        let p = &r.products[0];
        assert_eq!(p.residues, format!("{}{}", vector().residues, d.residues));
        assert_eq!(count(&p.residues, "CACCATG"), 1);
        assert_eq!(count(&p.residues, "CACC"), 1);
    }

    #[test]
    fn the_directional_overhang_is_derived_from_cacc() {
        let v = five_overhang_vector(&vector(), DIRECTIONAL_PREFIX);
        let i = five_overhang_insert(&directional(), 4);
        assert_eq!(i.five_end(), End::Five("CACC".into()));
        assert_eq!(v.three_end(), End::Five(revcomp("CACC")));
        assert_eq!(v.three_end(), End::Five("GGTG".into()));
        assert_ne!(v.three_end(), End::Five("GTGG".into()));
        assert_eq!(compatible(&v.three_end(), &i.five_end()), Ok(()));
        assert_eq!(compatible(&i.three_end(), &v.five_end()), Ok(()));
        // el voladizo vendor "GTGG" no liga: confirma el signo
        assert!(compatible(&End::Five("GTGG".into()), &i.five_end()).is_err());
    }

    #[test]
    fn blunt_topo_gives_both_orientations() {
        let r = overhang_clone(&vector(), &insert(), Chemistry::TopoBlunt);
        assert_eq!(r.products.len(), 2);
        let (v, i) = (vector().residues, insert().residues);
        assert_eq!(r.products[0].residues, format!("{v}{i}"));
        assert_eq!(r.products[1].residues, format!("{v}{}", revcomp(&i)));
    }

    #[test]
    fn topo_ta_matches_ta_cloning_geometry() {
        let a = overhang_clone(&vector(), &insert(), Chemistry::Ta);
        let b = overhang_clone(&vector(), &insert(), Chemistry::TopoTa);
        let key = |r: &OverhangResult| {
            r.products
                .iter()
                .map(|p| (p.residues.clone(), p.fingerprint.clone()))
                .collect::<Vec<_>>()
        };
        assert_eq!(key(&a), key(&b));
    }

    #[test]
    fn each_chemistry_reports_its_own_protocol() {
        let (v, i) = (vector(), insert());
        let want = [
            (Chemistry::Ta, TA, &i),
            (Chemistry::Gc, GC, &i),
            (Chemistry::TopoTa, TOPO_TA, &i),
            (Chemistry::TopoBlunt, TOPO_BLUNT, &i),
        ];
        for (c, proto, ins) in want {
            let r = overhang_clone(&v, ins, c);
            let prov = overhang_provenance(&v, ins, c, &r.products[0], [None, None]);
            assert_eq!(prov.protocol.as_deref(), Some(proto));
        }
        let d = directional();
        let r = overhang_clone(&v, &d, Chemistry::TopoDirectional);
        let prov = overhang_provenance(
            &v,
            &d,
            Chemistry::TopoDirectional,
            &r.products[0],
            [None, None],
        );
        assert_eq!(prov.protocol.as_deref(), Some(TOPO_DIRECTIONAL));
    }
}
