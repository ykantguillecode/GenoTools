use std::path::PathBuf;

use super::part_ref;
use crate::analysis::overlap::Orientation;
use crate::model::provenance::{CloningProvenance, JunctionRef};
use crate::model::{DocumentData, Feature, Sequence, Topology};
use crate::time::utc_timestamp;

use super::ends::{DsFragment, Junction, canonical_fingerprint, enzyme_names, oriented, shifted};
use super::fragments::ds_fragments;
use super::ligate::compatible;

pub const MAX_CANDIDATES: usize = 50;
// shortcut: hasta 4 insertos, subirlo si alguien lo pide (el orden se busca por fuerza bruta).
pub const MAX_INSERTS: usize = 4;

/// Un documento de inserto y los enzimas con que se corta.
pub type InsertInput<'a> = (&'a Sequence, &'a [usize]);

/// Fragmento de un inserto colocado en el producto.
#[derive(Clone, Debug)]
pub struct Placed {
    /// Posición en la lista de insertos de entrada.
    pub insert: usize,
    pub fragment: usize,
    pub orientation: Orientation,
}

#[derive(Clone, Debug)]
pub struct Candidate {
    pub residues: String,
    pub features: Vec<Feature>,
    pub topology: Topology,
    pub vector_index: usize,
    /// Insertos en el orden en que quedan en el producto.
    pub placed: Vec<Placed>,
    pub junctions: Vec<Junction>,
    pub warnings: Vec<String>,
    pub fingerprint: String,
}

#[derive(Clone, Debug, Default)]
pub struct CloneResult {
    pub candidates: Vec<Candidate>,
    pub warnings: Vec<String>,
}

pub fn restriction_clone(
    vector: &Sequence,
    vector_enzymes: &[usize],
    inserts: &[InsertInput<'_>],
) -> CloneResult {
    clone_capped(vector, vector_enzymes, inserts, MAX_CANDIDATES)
}

/// Búsqueda del orden y la orientación de los insertos sobre el esqueleto del vector.
struct Search<'a> {
    v: &'a DsFragment,
    vi: usize,
    inf: &'a [Vec<DsFragment>],
    max: usize,
    candidates: Vec<Candidate>,
    capped: bool,
}

impl Search<'_> {
    fn walk(&mut self, path: &mut Vec<(Placed, DsFragment)>) {
        let tail = path
            .last()
            .map_or_else(|| self.v.three_end(), |(_, f)| f.three_end());
        if path.len() == self.inf.len() {
            if compatible(&tail, &self.v.five_end()).is_ok() {
                self.finish(path);
            }
            return;
        }
        for k in 0..self.inf.len() {
            if path.iter().any(|(p, _)| p.insert == k) {
                continue;
            }
            for (ii, i0) in self.inf[k].iter().enumerate() {
                // shortcut: con varios insertos solo cuentan los fragmentos cortados en ambos
                // extremos (un cabo lineal romo daría uniones espurias); permitirlo si se pide.
                if self.inf.len() > 1 && (i0.left_enzyme.is_none() || i0.right_enzyme.is_none()) {
                    continue;
                }
                for o in [Orientation::Forward, Orientation::Reverse] {
                    let i = oriented(i0, o);
                    if compatible(&tail, &i.five_end()).is_err() {
                        continue;
                    }
                    let placed = Placed {
                        insert: k,
                        fragment: ii,
                        orientation: o,
                    };
                    path.push((placed, i));
                    self.walk(path);
                    path.pop();
                }
            }
        }
    }

    fn finish(&mut self, path: &[(Placed, DsFragment)]) {
        let v = self.v;
        let frags: Vec<&DsFragment> = std::iter::once(v)
            .chain(path.iter().map(|(_, f)| f))
            .collect();
        let top: String = frags.iter().map(|f| f.top_residues()).collect();
        let fp = canonical_fingerprint(&top);
        if self.candidates.iter().any(|c| c.fingerprint == fp) {
            return;
        }
        if self.candidates.len() >= self.max {
            self.capped = true;
            return;
        }
        let mut features = Vec::new();
        let mut junctions = Vec::new();
        let mut offset = 0;
        for (j, f) in frags.iter().enumerate() {
            features.extend(shifted(f, offset));
            offset += f.top_residues().len();
            let next = frags.get(j + 1).copied().unwrap_or(v);
            junctions.push(Junction {
                position: if j + 1 < frags.len() { offset } else { 0 },
                end: f.three_end().label(),
                left_enzyme: f.right_enzyme,
                right_enzyme: next.left_enzyme,
            });
        }
        let mut warnings = Vec::new();
        for (_, f) in path {
            if f.left_enzyme.is_some() && f.left_enzyme == f.right_enzyme {
                warnings.push(
                    tr!(
                        "insert cut with a single enzyme: both orientations are possible",
                        "inserto cortado con una sola enzima: son posibles ambas orientaciones"
                    )
                    .to_owned(),
                );
            }
        }
        self.candidates.push(Candidate {
            junctions,
            residues: top,
            features,
            topology: Topology::Circular,
            vector_index: self.vi,
            placed: path.iter().map(|(p, _)| p.clone()).collect(),
            warnings,
            fingerprint: fp,
        });
    }
}

fn clone_capped(
    vector: &Sequence,
    vector_enzymes: &[usize],
    inserts: &[InsertInput<'_>],
    max: usize,
) -> CloneResult {
    if inserts.len() > MAX_INSERTS {
        return CloneResult {
            candidates: Vec::new(),
            warnings: vec![trf!(
                "At most {n} inserts are supported",
                "Se admiten como máximo {n} insertos",
                n = MAX_INSERTS
            )],
        };
    }
    let (vf, mut warnings) = ds_fragments(vector, vector_enzymes);
    let inf: Vec<Vec<DsFragment>> = inserts
        .iter()
        .map(|(s, e)| {
            let (f, w) = ds_fragments(s, e);
            warnings.extend(w);
            f
        })
        .collect();

    // Solo el esqueleto (fragmento más largo): los fragmentos relleno no son vector.
    let backbone = (0..vf.len()).max_by_key(|&k| vf[k].top.len());
    let mut search = Search {
        v: &vf[0],
        vi: 0,
        inf: &inf,
        max,
        candidates: Vec::new(),
        capped: false,
    };
    if let Some(vi) = backbone {
        search.v = &vf[vi];
        search.vi = vi;
        search.walk(&mut Vec::new());
    }
    let Search {
        mut candidates,
        capped,
        ..
    } = search;
    if inserts.len() > 1 {
        let order = |c: &Candidate| c.placed.iter().map(|p| p.insert).collect::<Vec<_>>();
        if candidates.iter().any(|c| order(c) != order(&candidates[0])) {
            candidates.clear();
            warnings.push(
                tr!(
                    "The inserts can be ligated in more than one order; use enzymes with distinct ends",
                    "Los insertos se pueden ligar en más de un orden; usa enzimas con extremos distintos"
                )
                .to_owned(),
            );
        }
    }
    if capped {
        warnings.push(trf!(
            "More than {max} products; only the first {max} are listed",
            "Más de {max} productos; solo se listan los primeros {max}"
        ));
    }
    CloneResult {
        candidates,
        warnings,
    }
}

/// Procedencia de un candidato; recalcula los fragmentos para registrar su posición.
pub fn cloning_provenance(
    vector: &Sequence,
    vector_enzymes: &[usize],
    inserts: &[InsertInput<'_>],
    c: &Candidate,
    sources: &[Option<PathBuf>],
) -> CloningProvenance {
    let v = &ds_fragments(vector, vector_enzymes).0[c.vector_index];
    let part = |s: &Sequence, src, f: &DsFragment, enz: &[usize], o| {
        part_ref(s, src, enzyme_names(enz), (f.parent_start, f.top.len()), o)
    };
    let carried = |f: &DsFragment| {
        f.features
            .iter()
            .map(|x| x.name.clone())
            .collect::<Vec<_>>()
    };
    let mut dropped = Vec::new();
    let mut parts = Vec::new();
    let mut sides = vec![(vector, v.clone())];
    for p in &c.placed {
        let (s, e) = inserts[p.insert];
        let f = ds_fragments(s, e).0[p.fragment].clone();
        parts.push(part(
            s,
            sources.get(p.insert + 1).cloned().flatten(),
            &f,
            e,
            p.orientation,
        ));
        sides.push((s, f));
    }
    for (s, f) in &sides {
        let kept = carried(f);
        dropped.extend(
            s.features
                .iter()
                .filter(|x| !kept.contains(&x.name))
                .map(|x| x.name.clone()),
        );
    }
    CloningProvenance {
        created_at: utc_timestamp(),
        application: env!("CARGO_PKG_VERSION").to_owned(),
        vector: part(
            vector,
            sources.first().cloned().flatten(),
            v,
            vector_enzymes,
            Orientation::Forward,
        ),
        inserts: parts,
        junctions: c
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
        product_len: c.residues.len(),
        topology: c.topology,
        dropped_features: dropped,
        protocol: None,
    }
}

/// Documento circular del producto con sus rasgos y su procedencia.
pub fn product_document(
    c: &Candidate,
    provenance: CloningProvenance,
    name: String,
) -> DocumentData {
    super::product_document(
        tr!(
            "Restriction-ligation cloning product",
            "Producto de clonación por restricción y ligación"
        )
        .to_owned(),
        c.topology,
        &c.residues,
        &c.features,
        provenance,
        name,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::fixtures::{dna, feat, idx};
    use crate::model::Provenance;

    fn vector() -> Sequence {
        let mut s = String::from("GGGGGGGGGG") + "GAATTC" + "AAAAAAAAAA" + "GGATCC";
        s.extend(std::iter::repeat_n('C', 60 - s.len()));
        let mut v = dna("vec", &s, true);
        v.features = vec![feat("ori", 36..50), feat("across-cut", 8..20)];
        v
    }

    fn insert(flank: &str, flank2: &str) -> Sequence {
        let mut s = format!("{flank}CCCTTTCCCTTTCCCTTTCCCTTTCCC{flank2}");
        s.extend(std::iter::repeat_n('A', 40usize.saturating_sub(s.len())));
        let mut i = dna("ins", &s, false);
        i.features = vec![feat("cds", 10..25)];
        i
    }

    fn both() -> Vec<usize> {
        vec![idx("EcoRI"), idx("BamHI")]
    }

    fn one(v: &Sequence, ve: &[usize], i: &Sequence, ie: &[usize]) -> CloneResult {
        restriction_clone(v, ve, &[(i, ie)])
    }

    fn sites(s: &str, site: &str) -> usize {
        let wrapped = format!("{s}{}", &s[..site.len() - 1]);
        wrapped.matches(site).count()
    }

    #[test]
    fn provenance_json_is_pinned() {
        let (v, i) = (vector(), insert("GAATTC", "GGATCC"));
        let r = one(&v, &both(), &i, &both());
        let p = cloning_provenance(
            &v,
            &both(),
            &[(&i, &both())],
            &r.candidates[0],
            &[Some("/v.gb".into()), Some("/i.gb".into())],
        );
        assert_eq!(
            crate::analysis::fixtures::provenance_json(&p),
            r#"{"created_at":"T","application":"V","vector":{"name":"vec","topology":"Circular","length":60,"source":"/v.gb","fingerprint":"b24ccfc431d816a8","enzymes":["EcoRI","BamHI"],"fragment_start":27,"fragment_len":44,"orientation":"forward"},"inserts":[{"name":"ins","topology":"Linear","length":40,"source":"/i.gb","fingerprint":"aa0ab37b4092b758","enzymes":["EcoRI","BamHI"],"fragment_start":1,"fragment_len":33,"orientation":"forward"}],"junctions":[{"position":44,"end":"5' AATT","enzymes":"EcoRI/EcoRI"},{"position":0,"end":"5' GATC","enzymes":"BamHI/BamHI"}],"product_len":77,"topology":"Circular","dropped_features":["across-cut"]}"#
        );
    }

    #[test]
    fn ecori_bamhi_gives_exactly_one_circular_product() {
        let r = one(&vector(), &both(), &insert("GAATTC", "GGATCC"), &both());
        assert_eq!(r.candidates.len(), 1, "{:?}", r.warnings);
        assert_eq!(r.candidates[0].topology, Topology::Circular);
    }

    #[test]
    fn product_length_is_the_sum_of_top_strands() {
        let (vf, _) = ds_fragments(&vector(), &both());
        let big = vf.iter().find(|f| f.left_enzyme == Some("BamHI")).unwrap();
        let ins = insert("GAATTC", "GGATCC");
        let (inf, _) = ds_fragments(&ins, &both());
        let mid = inf.iter().find(|f| f.left_enzyme == Some("EcoRI")).unwrap();
        let r = one(&vector(), &both(), &ins, &both());
        assert_eq!(
            r.candidates[0].residues.len(),
            big.top.len() + mid.top.len()
        );
    }

    #[test]
    fn single_enzyme_insert_gives_both_orientations_with_a_warning() {
        let r = one(
            &vector(),
            &[idx("BamHI")],
            &insert("GGATCC", "GGATCC"),
            &[idx("BamHI")],
        );
        assert_eq!(r.candidates.len(), 2, "{:?}", r.warnings);
        for c in &r.candidates {
            assert!(c.warnings.iter().any(|w| w.contains("single enzyme")));
        }
    }

    #[test]
    fn regenerated_sites_appear_once_in_the_product() {
        let r = one(&vector(), &both(), &insert("GAATTC", "GGATCC"), &both());
        let p = &r.candidates[0].residues;
        assert_eq!(sites(p, "GAATTC"), 1);
        assert_eq!(sites(p, "GGATCC"), 1);
    }

    #[test]
    fn palindromic_insert_dedups_to_one_product() {
        // Inserto palíndromo con extremos BamHI: ambas orientaciones dan el mismo plásmido.
        let ins = dna("pal", "GGATCCAAAGGGCCCTTTGGATCC", false);
        let r = one(&vector(), &[idx("BamHI")], &ins, &[idx("BamHI")]);
        assert_eq!(r.candidates.len(), 1, "{:?}", r.warnings);
    }

    #[test]
    fn candidate_cap_is_reported() {
        // Inserto circular con SmaI repetido: varios fragmentos romos distintos.
        let body: String = (0..5)
            .map(|k| format!("{}CCCGGG", "ACGT".repeat(2 + k)))
            .collect();
        let v = dna("v", &body, true);
        let i = dna("i", &body, true);
        let e = [idx("SmaI")];
        let r = clone_capped(&v, &e, &[(&i, &e)], 2);
        assert_eq!(r.candidates.len(), 2);
        assert!(
            r.warnings.iter().any(|w| w.contains("2 products")),
            "{:?}",
            r.warnings
        );
    }

    #[test]
    fn product_document_carries_features_and_provenance() {
        let (v, i) = (vector(), insert("GAATTC", "GGATCC"));
        let r = one(&v, &both(), &i, &both());
        let c = &r.candidates[0];
        let p = cloning_provenance(&v, &both(), &[(&i, &both())], c, &[None, None]);
        assert_eq!(p.vector.enzymes, ["EcoRI", "BamHI"]);
        assert_eq!(p.dropped_features, ["across-cut"]);
        let d = product_document(c, p.clone(), "prod".into());
        let names: Vec<_> = d
            .sequence
            .features
            .iter()
            .map(|f| f.name.as_str())
            .collect();
        assert!(
            names.contains(&"ori") && names.contains(&"cds"),
            "{names:?}"
        );
        let cds = d
            .sequence
            .features
            .iter()
            .find(|f| f.name == "cds")
            .unwrap();
        assert_eq!(
            &d.sequence.residues[cds.ranges[0].clone()],
            &i.residues[10..25]
        );
        assert_eq!(d.provenance, Some(Provenance::Cloning(p)));
    }

    fn clai_clone(host: crate::analysis::methylation::Host) -> CloneResult {
        let _table = crate::analysis::methylation::set_test_table(
            crate::analysis::methylation::Table::from_json(
                r#"{"entries":[{"enzyme":"ClaI","dam":"blocked","source":"test"}]}"#,
            )
            .unwrap(),
        );
        let mut ins = insert("ATCGAT", "ATCGAT");
        // GATCGAT: the Dam GATC now overlaps the left ClaI site.
        ins.residues.insert(0, 'G');
        ins.methylation = host;
        let mut vec = vector();
        vec.residues.replace_range(10..16, "ATCGAT");
        one(&vec, &[idx("ClaI")], &ins, &[idx("ClaI")])
    }

    #[test]
    fn clai_insert_is_not_cloned_in_a_dam_host() {
        let r = clai_clone(crate::analysis::methylation::Host::EcoliDamDcm);
        assert!(r.candidates.is_empty(), "{:?}", r.warnings);
        assert!(
            r.warnings
                .iter()
                .any(|w| w.contains("ClaI") && w.contains("Dam")),
            "{:?}",
            r.warnings
        );
    }

    #[test]
    fn same_insert_is_cloned_with_no_host_methylation() {
        let r = clai_clone(crate::analysis::methylation::Host::None);
        assert!(!r.candidates.is_empty(), "{:?}", r.warnings);
    }

    fn flanked(name: &str, l: &str, r: &str) -> Sequence {
        dna(name, &format!("AA{l}CCCTTTCCCTTTCCCTTTCCC{r}AA"), false)
    }

    fn two() -> (Sequence, Sequence, Vec<usize>, Vec<usize>) {
        (
            flanked("a", "GAATTC", "TCTAGA"),
            flanked("b", "TCTAGA", "GGATCC"),
            vec![idx("EcoRI"), idx("XbaI")],
            vec![idx("XbaI"), idx("BamHI")],
        )
    }

    #[test]
    fn two_inserts_ligate_in_the_only_possible_order() {
        let (a, b, ea, eb) = two();
        // El orden de entrada no importa: el producto es A luego B.
        for list in [
            [(&a, &ea[..]), (&b, &eb[..])],
            [(&b, &eb[..]), (&a, &ea[..])],
        ] {
            let r = restriction_clone(&vector(), &both(), &list);
            assert_eq!(
                r.candidates.len(),
                1,
                "{:?} {:?}",
                r.warnings,
                r.candidates
                    .iter()
                    .map(|c| (&c.placed, &c.residues))
                    .collect::<Vec<_>>()
            );
            let c = &r.candidates[0];
            let names: Vec<_> = c
                .placed
                .iter()
                .map(|p| list[p.insert].0.name.as_str())
                .collect();
            assert_eq!(names, ["a", "b"]);
            assert_eq!(c.junctions.len(), 3);
            assert_eq!(sites(&c.residues, "TCTAGA"), 1);
            let p = cloning_provenance(&vector(), &both(), &list, c, &[]);
            assert_eq!(p.inserts.len(), 2);
        }
    }

    #[test]
    fn ambiguous_insert_order_is_an_error() {
        let bam = [idx("BamHI")];
        let a = insert("GGATCC", "GGATCC");
        let mut b = insert("GGATCC", "GGATCC");
        b.residues = b.residues.replace("CCCTTT", "CCCTAT");
        let r = restriction_clone(&vector(), &bam, &[(&a, &bam), (&b, &bam)]);
        assert!(r.candidates.is_empty());
        assert!(
            r.warnings.iter().any(|w| w.contains("more than one order")),
            "{:?}",
            r.warnings
        );
    }

    #[test]
    fn a_single_insert_still_works() {
        let r = one(&vector(), &both(), &insert("GAATTC", "GGATCC"), &both());
        assert_eq!(r.candidates.len(), 1);
        assert_eq!(r.candidates[0].placed.len(), 1);
        assert_eq!(r.candidates[0].junctions.len(), 2);
    }

    #[test]
    fn more_than_four_inserts_is_refused() {
        let i = insert("GAATTC", "GGATCC");
        let e = both();
        let list = vec![(&i, &e[..]); 5];
        let r = restriction_clone(&vector(), &both(), &list);
        assert!(r.candidates.is_empty());
        assert!(
            r.warnings.iter().any(|w| w.contains("At most 4")),
            "{:?}",
            r.warnings
        );
    }
}
