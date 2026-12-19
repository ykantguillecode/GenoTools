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

#[derive(Clone, Debug)]
pub struct Candidate {
    pub residues: String,
    pub features: Vec<Feature>,
    pub topology: Topology,
    pub vector_index: usize,
    pub insert_index: usize,
    pub insert_orientation: Orientation,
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
    insert: &Sequence,
    insert_enzymes: &[usize],
) -> CloneResult {
    clone_capped(
        vector,
        vector_enzymes,
        insert,
        insert_enzymes,
        MAX_CANDIDATES,
    )
}

fn clone_capped(
    vector: &Sequence,
    vector_enzymes: &[usize],
    insert: &Sequence,
    insert_enzymes: &[usize],
    max: usize,
) -> CloneResult {
    let (vf, mut warnings) = ds_fragments(vector, vector_enzymes);
    let (inf, w) = ds_fragments(insert, insert_enzymes);
    warnings.extend(w);

    let mut candidates: Vec<Candidate> = Vec::new();
    let mut capped = false;
    // Solo el esqueleto (fragmento más largo): los fragmentos relleno no son vector.
    let backbone = (0..vf.len()).max_by_key(|&k| vf[k].top.len());
    for (vi, v) in vf.iter().enumerate().filter(|(k, _)| Some(*k) == backbone) {
        for (ii, i0) in inf.iter().enumerate() {
            for o in [Orientation::Forward, Orientation::Reverse] {
                let i = oriented(i0, o);
                if compatible(&v.three_end(), &i.five_end()).is_err()
                    || compatible(&i.three_end(), &v.five_end()).is_err()
                {
                    continue;
                }
                let vtop = v.top_residues();
                let top = format!("{vtop}{}", i.top_residues());
                let fp = canonical_fingerprint(&top);
                if candidates.iter().any(|c| c.fingerprint == fp) {
                    continue;
                }
                if candidates.len() >= max {
                    capped = true;
                    continue;
                }
                let mut features: Vec<Feature> = shifted(v, 0).collect();
                features.extend(shifted(&i, vtop.len()));
                let mut cwarn = Vec::new();
                if i0.left_enzyme.is_some() && i0.left_enzyme == i0.right_enzyme {
                    cwarn.push(
                        tr!(
                            "insert cut with a single enzyme: both orientations are possible",
                            "inserto cortado con una sola enzima: son posibles ambas orientaciones"
                        )
                        .to_owned(),
                    );
                }
                candidates.push(Candidate {
                    junctions: vec![
                        Junction {
                            position: vtop.len(),
                            end: v.three_end().label(),
                            left_enzyme: v.right_enzyme,
                            right_enzyme: i.left_enzyme,
                        },
                        Junction {
                            position: 0,
                            end: i.three_end().label(),
                            left_enzyme: i.right_enzyme,
                            right_enzyme: v.left_enzyme,
                        },
                    ],
                    residues: top,
                    features,
                    topology: Topology::Circular,
                    vector_index: vi,
                    insert_index: ii,
                    insert_orientation: o,
                    warnings: cwarn,
                    fingerprint: fp,
                });
            }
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
    insert: &Sequence,
    insert_enzymes: &[usize],
    c: &Candidate,
    sources: [Option<PathBuf>; 2],
) -> CloningProvenance {
    let v = &ds_fragments(vector, vector_enzymes).0[c.vector_index];
    let i = &ds_fragments(insert, insert_enzymes).0[c.insert_index];
    let [vector_source, insert_source] = sources;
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
    for (s, f) in [(vector, v), (insert, i)] {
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
            vector_source,
            v,
            vector_enzymes,
            Orientation::Forward,
        ),
        inserts: vec![part(
            insert,
            insert_source,
            i,
            insert_enzymes,
            c.insert_orientation,
        )],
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

    fn sites(s: &str, site: &str) -> usize {
        let wrapped = format!("{s}{}", &s[..site.len() - 1]);
        wrapped.matches(site).count()
    }

    #[test]
    fn provenance_json_is_pinned() {
        let (v, i) = (vector(), insert("GAATTC", "GGATCC"));
        let r = restriction_clone(&v, &both(), &i, &both());
        let p = cloning_provenance(
            &v,
            &both(),
            &i,
            &both(),
            &r.candidates[0],
            [Some("/v.gb".into()), Some("/i.gb".into())],
        );
        assert_eq!(
            crate::analysis::fixtures::provenance_json(&p),
            r#"{"created_at":"T","application":"V","vector":{"name":"vec","topology":"Circular","length":60,"source":"/v.gb","fingerprint":"b24ccfc431d816a8","enzymes":["EcoRI","BamHI"],"fragment_start":27,"fragment_len":44,"orientation":"forward"},"inserts":[{"name":"ins","topology":"Linear","length":40,"source":"/i.gb","fingerprint":"aa0ab37b4092b758","enzymes":["EcoRI","BamHI"],"fragment_start":1,"fragment_len":33,"orientation":"forward"}],"junctions":[{"position":44,"end":"5' AATT","enzymes":"EcoRI/EcoRI"},{"position":0,"end":"5' GATC","enzymes":"BamHI/BamHI"}],"product_len":77,"topology":"Circular","dropped_features":["across-cut"]}"#
        );
    }

    #[test]
    fn ecori_bamhi_gives_exactly_one_circular_product() {
        let r = restriction_clone(&vector(), &both(), &insert("GAATTC", "GGATCC"), &both());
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
        let r = restriction_clone(&vector(), &both(), &ins, &both());
        assert_eq!(
            r.candidates[0].residues.len(),
            big.top.len() + mid.top.len()
        );
    }

    #[test]
    fn single_enzyme_insert_gives_both_orientations_with_a_warning() {
        let r = restriction_clone(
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
        let r = restriction_clone(&vector(), &both(), &insert("GAATTC", "GGATCC"), &both());
        let p = &r.candidates[0].residues;
        assert_eq!(sites(p, "GAATTC"), 1);
        assert_eq!(sites(p, "GGATCC"), 1);
    }

    #[test]
    fn palindromic_insert_dedups_to_one_product() {
        // Inserto palíndromo con extremos BamHI: ambas orientaciones dan el mismo plásmido.
        let ins = dna("pal", "GGATCCAAAGGGCCCTTTGGATCC", false);
        let r = restriction_clone(&vector(), &[idx("BamHI")], &ins, &[idx("BamHI")]);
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
        let r = clone_capped(&v, &e, &i, &e, 2);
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
        let r = restriction_clone(&v, &both(), &i, &both());
        let c = &r.candidates[0];
        let p = cloning_provenance(&v, &both(), &i, &both(), c, [None, None]);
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
        restriction_clone(&vec, &[idx("ClaI")], &ins, &[idx("ClaI")])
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
}
