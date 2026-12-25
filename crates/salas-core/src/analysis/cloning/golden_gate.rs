//! Ensamblaje Golden Gate: un enzima Tipo IIS por reacción; cada parte aporta el fragmento
//! cuyos dos sitios quedan fuera (sitio directo a la izquierda, inverso a la derecha).

use std::path::PathBuf;

use super::part_ref;
use crate::analysis::iupac::revcomp;
use crate::analysis::overlap::Orientation;
use crate::analysis::restriction::ENZYMES;
use crate::model::provenance::{CloningPartRef, CloningProvenance, GOLDEN_GATE, JunctionRef};
use crate::model::{DocumentData, Feature, Sequence, Topology};
use crate::time::utc_timestamp;

use super::ends::{
    DsFragment, End, Junction, canonical_fingerprint, enzyme_names, oriented, shifted,
};
use super::fragments::ds_fragments;
use super::ligate::compatible;

pub const MAX_PARTS: usize = 9; // vector + 8 insertos
const MAX_ORDERS: usize = 8;
const ORIENTATIONS: [Orientation; 2] = [Orientation::Forward, Orientation::Reverse];

/// Índices de `ENZYMES` utilizables: Tipo IIS y no palindrómicos.
pub fn enzymes() -> Vec<usize> {
    ENZYMES
        .iter()
        .enumerate()
        .filter(|(_, e)| e.type_iis() && !e.palindromic())
        .map(|(i, _)| i)
        .collect()
}

/// Voladizo de un extremo tal como se escribe en la hebra superior del dúplex.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OverhangRef {
    pub part: usize,
    pub left: bool,
    pub overhang: String,
}

#[derive(Clone, Debug)]
pub struct Product {
    pub residues: String,
    pub features: Vec<Feature>,
    /// Orden circular a partir del vector (parte 0).
    pub order: Vec<(usize, Orientation)>,
    pub junctions: Vec<Junction>,
    #[cfg(any(test, feature = "test-support"))]
    pub fingerprint: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RiskKind {
    Duplicate,
    NearMatch,
    Palindromic,
}

/// Aviso sobre los voladizos; nunca bloquea el producto por sí mismo.
#[derive(Clone, Debug)]
pub struct Risk {
    pub kind: RiskKind,
    pub ends: Vec<OverhangRef>,
    pub text: String,
}

#[derive(Clone, Debug, Default)]
pub struct GoldenGateResult {
    pub overhangs: Vec<OverhangRef>,
    pub risks: Vec<Risk>,
    pub product: Option<Product>,
    pub warnings: Vec<String>,
}

fn top_overhang(left: bool, end: &End) -> String {
    match (left, end) {
        (true, End::Five(s)) | (false, End::Three(s)) => s.clone(),
        (false, End::Five(s)) | (true, End::Three(s)) => revcomp(s),
        (_, End::Blunt) => String::new(),
    }
}

fn hamming1(a: &str, b: &str) -> bool {
    a.len() == b.len() && a.bytes().zip(b.bytes()).filter(|(x, y)| x != y).count() == 1
}

fn risks_of(table: &[OverhangRef]) -> Vec<Risk> {
    let pool: Vec<&OverhangRef> = table.iter().filter(|o| !o.overhang.is_empty()).collect();
    let with = |s: &[&str]| -> Vec<OverhangRef> {
        pool.iter()
            .filter(|o| s.contains(&o.overhang.as_str()))
            .map(|o| (*o).clone())
            .collect()
    };
    let mut distinct: Vec<&str> = pool.iter().map(|o| o.overhang.as_str()).collect();
    distinct.sort_unstable();
    distinct.dedup();
    let mut risks = Vec::new();
    for &s in &distinct {
        let ends = with(&[s]);
        if ends.len() > 2 {
            let n = ends.len();
            risks.push(Risk {
                kind: RiskKind::Duplicate,
                text: trf!(
                    "Overhang {s} appears {n} times; ends can pair in the wrong place",
                    "El voladizo {s} aparece {n} veces; los extremos pueden unirse donde no toca"
                ),
                ends,
            });
        }
    }
    for (i, &a) in distinct.iter().enumerate() {
        for &b in &distinct[i + 1..] {
            if hamming1(a, b) {
                risks.push(Risk {
                    kind: RiskKind::NearMatch,
                    text: trf!(
                        "Overhangs {a} and {b} differ by one base and may mis-ligate",
                        "Los voladizos {a} y {b} difieren en una base y pueden ligarse mal"
                    ),
                    ends: with(&[a, b]),
                });
            }
        }
    }
    for o in &pool {
        let s = &o.overhang;
        if *s == revcomp(s) {
            risks.push(Risk {
                kind: RiskKind::Palindromic,
                text: trf!(
                    "Overhang {s} is palindromic and can ligate to itself",
                    "El voladizo {s} es palindrómico y puede ligarse consigo mismo"
                ),
                ends: vec![(*o).clone()],
            });
        }
    }
    risks
}

/// El único fragmento de `seq` con ambos sitios fuera de él; avisa si no hay uno solo.
fn clean_fragment(
    seq: &Sequence,
    enzyme: usize,
    part: usize,
    warnings: &mut Vec<String>,
) -> Option<DsFragment> {
    let (frags, w) = ds_fragments(seq, &[enzyme]);
    warnings.extend(w);
    let mut clean = frags
        .iter()
        .filter(|f| f.left_forward == Some(true) && f.right_forward == Some(false));
    let first = clean.next();
    let (n, name) = (part + 1, &seq.name);
    let msg = if first.is_none() && frags.iter().any(|f| f.left_enzyme.is_some()) {
        trf!(
            "Part {n} \"{name}\": the Type IIS site would stay in the product",
            "Parte {n} \"{name}\": el sitio Tipo IIS quedaría en el producto"
        )
    } else if first.is_none() {
        trf!(
            "Part {n} \"{name}\": no cassette delimited by two sites",
            "Parte {n} \"{name}\": ningún casete delimitado por dos sitios"
        )
    } else if clean.next().is_some() {
        trf!(
            "Part {n} \"{name}\": more than one cassette between sites",
            "Parte {n} \"{name}\": más de un casete entre sitios"
        )
    } else {
        return first.cloned();
    };
    warnings.push(msg);
    None
}

/// Ciclos hamiltonianos válidos (parte 0 fija y directa), sin duplicados, hasta `MAX_ORDERS`.
fn chain(frags: &[DsFragment]) -> Vec<Vec<(usize, Orientation)>> {
    struct Walk {
        ors: Vec<[DsFragment; 2]>,
        found: Vec<Vec<(usize, Orientation)>>,
        prints: Vec<String>,
    }
    impl Walk {
        fn at(&self, (p, o): (usize, Orientation)) -> &DsFragment {
            &self.ors[p][o as usize]
        }
        fn go(&mut self, path: &mut Vec<(usize, Orientation)>) {
            if self.found.len() >= MAX_ORDERS {
                return;
            }
            let last = self.at(*path.last().unwrap()).three_end();
            if path.len() == self.ors.len() {
                if compatible(&last, &self.at(path[0]).five_end()).is_ok() {
                    let top: String = path.iter().map(|&k| self.at(k).top_residues()).collect();
                    let fp = canonical_fingerprint(&top);
                    if !self.prints.contains(&fp) {
                        self.prints.push(fp);
                        self.found.push(path.clone());
                    }
                }
                return;
            }
            for p in 1..self.ors.len() {
                if path.iter().any(|&(q, _)| q == p) {
                    continue;
                }
                for o in ORIENTATIONS {
                    if compatible(&last, &self.at((p, o)).five_end()).is_ok() {
                        path.push((p, o));
                        self.go(path);
                        path.pop();
                    }
                }
            }
        }
    }
    let mut w = Walk {
        ors: frags
            .iter()
            .map(|f| ORIENTATIONS.map(|o| oriented(f, o)))
            .collect(),
        found: Vec::new(),
        prints: Vec::new(),
    };
    w.go(&mut vec![(0, Orientation::Forward)]);
    w.found
}

/// `parts[0]` es el vector; el resto, los insertos (el orden se calcula, no se elige).
pub fn golden_gate(parts: &[&Sequence], enzyme: usize) -> GoldenGateResult {
    let mut r = GoldenGateResult::default();
    if parts.len() < 2 || parts.len() > MAX_PARTS || !enzymes().contains(&enzyme) {
        r.warnings.push(
            tr!(
                "Choose a Type IIS enzyme and between 2 and 9 parts",
                "Elige un enzima Tipo IIS y entre 2 y 9 partes"
            )
            .to_owned(),
        );
        return r;
    }
    let cleans: Vec<Option<DsFragment>> = parts
        .iter()
        .enumerate()
        .map(|(i, s)| clean_fragment(s, enzyme, i, &mut r.warnings))
        .collect();
    for (part, f) in cleans.iter().enumerate() {
        if let Some(f) = f {
            for (left, end) in [(true, f.five_end()), (false, f.three_end())] {
                r.overhangs.push(OverhangRef {
                    part,
                    left,
                    overhang: top_overhang(left, &end),
                });
            }
        }
    }
    r.risks = risks_of(&r.overhangs);
    let Some(frags) = cleans.into_iter().collect::<Option<Vec<_>>>() else {
        return r;
    };
    let orders = chain(&frags);
    match orders.as_slice() {
        [] => r.warnings.push(
            tr!(
                "The part ends do not close into one circle",
                "Los extremos de las partes no cierran un círculo"
            )
            .to_owned(),
        ),
        [order] => r.product = Some(build(&frags, order)),
        _ => r.warnings.push(trf!(
            "{} circular orders are possible; the assembly is ambiguous",
            "Hay {} órdenes circulares posibles; el ensamblaje es ambiguo",
            orders.len()
        )),
    }
    r
}

fn build(frags: &[DsFragment], order: &[(usize, Orientation)]) -> Product {
    let mut residues = String::new();
    let mut features = Vec::new();
    let mut junctions = Vec::new();
    let mut prev: Option<DsFragment> = None;
    for &(p, o) in order {
        let f = oriented(&frags[p], o);
        if let Some(l) = &prev {
            junctions.push(Junction {
                position: residues.len(),
                end: l.three_end().label(),
                left_enzyme: l.right_enzyme,
                right_enzyme: f.left_enzyme,
            });
        }
        features.extend(shifted(&f, residues.len()));
        residues.push_str(f.top_residues());
        prev = Some(f);
    }
    let (first, last) = (oriented(&frags[order[0].0], order[0].1), prev.unwrap());
    junctions.push(Junction {
        position: 0,
        end: last.three_end().label(),
        left_enzyme: last.right_enzyme,
        right_enzyme: first.left_enzyme,
    });
    Product {
        #[cfg(any(test, feature = "test-support"))]
        fingerprint: canonical_fingerprint(&residues),
        residues,
        features,
        order: order.to_vec(),
        junctions,
    }
}

/// Procedencia del producto: vector = parte 0, insertos en el orden circular.
pub fn golden_gate_provenance(
    parts: &[&Sequence],
    enzyme: usize,
    p: &Product,
    sources: &[Option<PathBuf>],
) -> Option<CloningProvenance> {
    let names = enzyme_names(&[enzyme]);
    let mut dropped = Vec::new();
    let refs: Vec<CloningPartRef> = p
        .order
        .iter()
        .map(|&(i, o)| {
            let s = parts.get(i)?;
            let f = clean_fragment(s, enzyme, i, &mut Vec::new())?;
            let kept: Vec<_> = f.features.iter().map(|x| x.name.as_str()).collect();
            dropped.extend(
                s.features
                    .iter()
                    .filter(|x| !kept.contains(&x.name.as_str()))
                    .map(|x| x.name.clone()),
            );
            Some(part_ref(
                s,
                sources.get(i).cloned().flatten(),
                names.clone(),
                (f.parent_start, f.top.len()),
                o,
            ))
        })
        .collect::<Option<_>>()?;
    let mut refs = refs.into_iter();
    Some(CloningProvenance {
        created_at: utc_timestamp(),
        application: env!("CARGO_PKG_VERSION").to_owned(),
        vector: refs.next()?,
        inserts: refs.collect(),
        junctions: p
            .junctions
            .iter()
            .map(|j| JunctionRef {
                position: j.position,
                end: j.end.clone(),
                enzymes: format!(
                    "{}/{}",
                    j.left_enzyme.unwrap_or("-"),
                    j.right_enzyme.unwrap_or("-")
                ),
            })
            .collect(),
        product_len: p.residues.len(),
        topology: Topology::Circular,
        dropped_features: dropped,
        protocol: Some(GOLDEN_GATE.to_owned()),
    })
}

/// Documento circular del producto con sus rasgos y su procedencia.
pub fn product_document(p: &Product, provenance: CloningProvenance, name: String) -> DocumentData {
    super::product_document(
        tr!(
            "Golden Gate cloning product",
            "Producto de clonación Golden Gate"
        )
        .to_owned(),
        Topology::Circular,
        &p.residues,
        &p.features,
        provenance,
        name,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::fixtures::{dna, feat, idx};
    use crate::analysis::restriction::Digest;
    use crate::model::{Provenance, Topology};

    const BSAI: &str = "GGTCTC";
    const BSAI_RC: &str = "GAGACC";
    const FILLER: &str = "TTAACCGGTTAACCGGTTAACCGGTTAACC";

    /// Vector circular: esqueleto `left .. right` entre los dos sitios.
    fn vector(left: &str, right: &str) -> Sequence {
        let r = format!("{left}{FILLER}{right}A{BSAI_RC}TTAACC{BSAI}A");
        let mut v = dna("vec", &r, true);
        v.features = vec![feat("ori", 10..20), feat("across-cut", 30..40)];
        v
    }

    fn insert_with(
        name: &str,
        site_l: &str,
        l: &str,
        payload: &str,
        r: &str,
        site_r: &str,
    ) -> Sequence {
        let mut s = dna(
            name,
            &format!("CC{site_l}A{l}{payload}{r}A{site_r}CC"),
            false,
        );
        let at = 2 + 6 + 1 + 4;
        s.features = vec![feat("cds", at..at + payload.len())];
        s
    }

    fn insert(name: &str, l: &str, payload: &str, r: &str) -> Sequence {
        insert_with(name, BSAI, l, payload, r, BSAI_RC)
    }

    fn i1() -> Sequence {
        insert("i1", "CGCT", "CCCTTTCCCTTT", "GCTT")
    }
    fn i2() -> Sequence {
        insert("i2", "GCTT", "CCCTTTCCCTTTCCC", "AATG")
    }

    fn run(parts: &[&Sequence]) -> GoldenGateResult {
        golden_gate(parts, idx("BsaI"))
    }

    fn sites_left(product: &Product) -> usize {
        let p = dna("p", &product.residues, true);
        Digest::analyse(&p).counts[idx("BsaI")]
    }

    #[test]
    fn provenance_json_is_pinned() {
        let parts = [vector("AATG", "CGCT"), i1(), i2()];
        let refs: Vec<_> = parts.iter().collect();
        let p = run(&refs).product.unwrap();
        let sources: Vec<_> = (0..3)
            .map(|i| Some(std::path::PathBuf::from(format!("/p{i}.gb"))))
            .collect();
        let prov = golden_gate_provenance(&refs, idx("BsaI"), &p, &sources).unwrap();
        assert_eq!(
            crate::analysis::fixtures::provenance_json(&prov),
            r#"{"created_at":"T","application":"V","vector":{"name":"vec","topology":"Circular","length":58,"source":"/p0.gb","fingerprint":"0ace52fe9147ea6b","enzymes":["BsaI"],"fragment_start":0,"fragment_len":34,"orientation":"forward"},"inserts":[{"name":"i1","topology":"Linear","length":38,"source":"/p1.gb","fingerprint":"87eaa285341d2666","enzymes":["BsaI"],"fragment_start":9,"fragment_len":16,"orientation":"forward"},{"name":"i2","topology":"Linear","length":41,"source":"/p2.gb","fingerprint":"ad8c9535ac97d411","enzymes":["BsaI"],"fragment_start":9,"fragment_len":19,"orientation":"forward"}],"junctions":[{"position":34,"end":"5' AGCG","enzymes":"BsaI/BsaI"},{"position":50,"end":"5' AAGC","enzymes":"BsaI/BsaI"},{"position":0,"end":"5' CATT","enzymes":"BsaI/BsaI"}],"product_len":69,"topology":"Circular","dropped_features":["across-cut"],"protocol":"golden_gate"}"#
        );
    }

    #[test]
    fn excision_drops_the_recognition_site_for_every_type_iis_enzyme() {
        for &e in &enzymes() {
            let en = &ENZYMES[e];
            let site = en.site.replace('R', "A");
            let t = format!("TT{site}{}{}TT", "AT".repeat(25), revcomp(&site));
            let seq = dna("t", &t, false);
            let mut w = Vec::new();
            let f =
                clean_fragment(&seq, e, 0, &mut w).unwrap_or_else(|| panic!("{}: {w:?}", en.name));
            assert_eq!((f.left_forward, f.right_forward), (Some(true), Some(false)));
            let left = dna("f", &f.residues, false);
            assert_eq!(Digest::analyse(&left).counts[e], 0, "{}", en.name);
        }
    }

    #[test]
    fn excision_is_orientation_independent() {
        for &e in &enzymes() {
            let site = ENZYMES[e].site.replace('R', "A");
            let t = format!("TT{site}{}{}TT", "AT".repeat(25), revcomp(&site));
            let (mut w1, mut w2) = (Vec::new(), Vec::new());
            let a = clean_fragment(&dna("t", &t, false), e, 0, &mut w1).unwrap();
            let b = clean_fragment(&dna("t", &revcomp(&t), false), e, 0, &mut w2).unwrap();
            let a = a.reverse_complement();
            assert_eq!(
                (&b.residues, &b.top, &b.bottom),
                (&a.residues, &a.top, &a.bottom)
            );
        }
    }

    #[test]
    fn a_part_whose_site_points_the_wrong_way_is_reported() {
        let bad = insert_with("bad", BSAI, "GCTT", "CCCTTTCCC", "AATG", BSAI);
        let r = run(&[&vector("AATG", "CGCT"), &i1(), &bad]);
        assert!(r.product.is_none());
        assert!(
            r.warnings
                .iter()
                .any(|w| w.contains("bad") && w.contains("stay")),
            "{:?}",
            r.warnings
        );
    }

    #[test]
    fn overhangs_follow_the_top_strand() {
        let r = run(&[&vector("AATG", "CGCT"), &i1(), &i2()]);
        let at = |p, l| {
            r.overhangs
                .iter()
                .find(|o| o.part == p && o.left == l)
                .unwrap()
                .overhang
                .as_str()
        };
        assert_eq!((at(0, true), at(0, false)), ("AATG", "CGCT"));
        assert_eq!((at(1, true), at(1, false)), ("CGCT", "GCTT"));
        assert_eq!((at(2, true), at(2, false)), ("GCTT", "AATG"));
    }

    #[test]
    fn vector_and_two_inserts_give_one_circular_product() {
        let r = run(&[&vector("AATG", "CGCT"), &i1(), &i2()]);
        // Solo avisa del rasgo que cruza el corte del vector.
        assert_eq!(r.warnings.len(), 1, "{:?}", r.warnings);
        assert!(r.warnings[0].contains("across-cut"));
        let p = r.product.unwrap();
        assert_eq!(
            p.order,
            vec![
                (0, Orientation::Forward),
                (1, Orientation::Forward),
                (2, Orientation::Forward)
            ]
        );
        assert_eq!(p.junctions.len(), 3);
        assert!(p.residues.starts_with("AATG"));
        assert!(p.residues.contains("CGCTCCCTTT") && p.residues.contains("GCTTCCCTTT"));
    }

    #[test]
    fn the_product_keeps_no_recognition_site() {
        let p = run(&[&vector("AATG", "CGCT"), &i1(), &i2()])
            .product
            .unwrap();
        assert_eq!(sites_left(&p), 0);
    }

    #[test]
    fn product_length_is_the_sum_of_the_part_top_strands() {
        let parts = [vector("AATG", "CGCT"), i1(), i2()];
        let p = run(&parts.iter().collect::<Vec<_>>()).product.unwrap();
        // esqueleto 4 + 30 ; insertos: 4 + payload
        assert_eq!(p.residues.len(), (4 + 30) + (4 + 12) + (4 + 15));
    }

    #[test]
    fn a_reverse_written_part_still_assembles() {
        let fwd = run(&[&vector("AATG", "CGCT"), &i1(), &i2()])
            .product
            .unwrap();
        let mut rev = i1();
        rev.residues = revcomp(&rev.residues);
        rev.features.clear();
        let r = run(&[&vector("AATG", "CGCT"), &rev, &i2()]);
        let p = r.product.clone().unwrap_or_else(|| panic!("{r:?}"));
        assert_eq!(p.fingerprint, fwd.fingerprint);
        assert_eq!(p.order[1], (1, Orientation::Reverse));
    }

    #[test]
    fn two_valid_orders_report_an_ambiguity() {
        // Todos los extremos AATT (palindrómico): cualquier orden cierra.
        let a = insert("a", "AATT", "CCCTTTCCC", "AATT");
        let b = insert("b", "AATT", "CCCTTTCCCTTT", "AATT");
        let r = run(&[&vector("AATT", "AATT"), &a, &b]);
        assert!(r.product.is_none());
        assert!(
            r.warnings.iter().any(|w| w.contains("ambiguous")),
            "{:?}",
            r.warnings
        );
    }

    #[test]
    fn features_of_every_part_are_carried() {
        let p = run(&[&vector("AATG", "CGCT"), &i1(), &i2()])
            .product
            .unwrap();
        let names: Vec<_> = p.features.iter().map(|f| f.name.as_str()).collect();
        assert_eq!(
            names.iter().filter(|n| **n == "cds").count(),
            2,
            "{names:?}"
        );
        assert!(
            names.contains(&"ori") && !names.contains(&"across-cut"),
            "{names:?}"
        );
        for f in p.features.iter().filter(|f| f.name == "cds") {
            assert!(p.residues[f.ranges[0].clone()].starts_with("CCCTTT"));
        }
        let ori = p.features.iter().find(|f| f.name == "ori").unwrap();
        assert_eq!(
            &p.residues[ori.ranges[0].clone()],
            &vector("AATG", "CGCT").residues[10..20]
        );
    }

    fn kinds(r: &GoldenGateResult) -> Vec<RiskKind> {
        r.risks.iter().map(|k| k.kind).collect()
    }

    #[test]
    fn overhang_table_uses_the_top_strand() {
        let r = run(&[&vector("AATG", "CGCT"), &i1(), &i2()]);
        let all: Vec<_> = r.overhangs.iter().map(|o| o.overhang.as_str()).collect();
        assert_eq!(all, ["AATG", "CGCT", "CGCT", "GCTT", "GCTT", "AATG"]);
    }

    #[test]
    fn risks_are_empty_for_the_clean_fixture() {
        let r = run(&[&vector("AATG", "CGCT"), &i1(), &i2()]);
        assert!(r.risks.is_empty(), "{:?}", r.risks);
    }

    #[test]
    fn duplicate_overhangs_are_flagged_and_no_product_is_claimed() {
        let dup = insert("i2", "CGCT", "CCCTTTCCCTTTCCC", "AATG");
        let r = run(&[&vector("AATG", "CGCT"), &i1(), &dup]);
        assert_eq!(kinds(&r), [RiskKind::Duplicate], "{:?}", r.risks);
        assert_eq!(r.risks[0].ends.len(), 3);
        assert!(r.product.is_none(), "{:?}", r.warnings);
    }

    #[test]
    fn near_match_overhangs_are_flagged() {
        let near = insert("i2", "GCTT", "CCCTTTCCCTTTCCC", "AATC");
        let r = run(&[&vector("AATG", "CGCT"), &i1(), &near]);
        assert!(kinds(&r).contains(&RiskKind::NearMatch), "{:?}", r.risks);
        // Cierre imposible (AATC no liga con AATG), pero el aviso se da igualmente.
        assert!(r.overhangs.iter().any(|o| o.overhang == "AATC"));
    }

    #[test]
    fn palindromic_overhang_is_flagged() {
        let pal = insert("i2", "GCTT", "CCCTTTCCCTTTCCC", "AATT");
        let r = run(&[&vector("AATT", "CGCT"), &i1(), &pal]);
        let n = r
            .risks
            .iter()
            .filter(|k| k.kind == RiskKind::Palindromic)
            .count();
        assert_eq!(n, 2, "{:?}", r.risks);
    }

    #[test]
    fn risks_are_translated() {
        let dup = insert("i2", "CGCT", "CCCTTTCCCTTTCCC", "AATG");
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        let r = run(&[&vector("AATG", "CGCT"), &i1(), &dup]);
        crate::i18n::set_lang(crate::i18n::Lang::En);
        assert!(r.risks[0].text.contains("aparece"), "{}", r.risks[0].text);
    }

    #[test]
    fn provenance_and_document_follow_the_product() {
        let parts = [vector("AATG", "CGCT"), i1(), i2()];
        let refs: Vec<_> = parts.iter().collect();
        let p = run(&refs).product.unwrap();
        let prov = golden_gate_provenance(&refs, idx("BsaI"), &p, &[]).unwrap();
        assert_eq!(prov.protocol.as_deref(), Some(GOLDEN_GATE));
        assert_eq!(prov.vector.name, "vec");
        assert_eq!(prov.vector.enzymes, ["BsaI"]);
        assert_eq!(prov.inserts.len(), 2);
        assert_eq!(prov.dropped_features, ["across-cut"]);
        assert_eq!(prov.junctions.len(), 3);
        let d = product_document(&p, prov.clone(), "gg".into());
        assert_eq!(d.sequence.topology, Topology::Circular);
        assert_eq!(d.provenance, Some(Provenance::Cloning(prov)));
    }

    #[test]
    fn blocked_type_iis_site_is_reported_not_used() {
        let _table = crate::analysis::methylation::set_test_table(
            crate::analysis::methylation::Table::from_json(
                r#"{"entries":[{"enzyme":"BsaI","dcm":"blocked","source":"test"}]}"#,
            )
            .unwrap(),
        );
        let mut a = i1();
        // CCGGTCTC -> CCAGGTCTC: the left BsaI site now overlaps a Dcm CCWGG motif.
        a.residues.insert(2, 'A');
        for r in &mut a.features[0].ranges {
            *r = r.start + 1..r.end + 1;
        }
        let ok = run(&[&vector("AATG", "CGCT"), &a, &i2()]);
        assert!(ok.product.is_some(), "{:?}", ok.warnings);
        a.methylation = crate::analysis::methylation::Host::EcoliDamDcm;
        let r = run(&[&vector("AATG", "CGCT"), &a, &i2()]);
        assert!(r.product.is_none());
        assert!(
            r.warnings
                .iter()
                .any(|w| w.contains("BsaI") && w.contains("Dcm") && w.contains("blocked")),
            "{:?}",
            r.warnings
        );
    }
}
