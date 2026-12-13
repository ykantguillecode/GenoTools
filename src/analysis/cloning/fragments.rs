use crate::analysis::methylation::Effect;
use crate::analysis::restriction::{Digest, ENZYMES};
use crate::model::{Feature, Sequence, Topology, keeps_feature};

use super::ends::DsFragment;

const MAX_FRAGMENTS: usize = 16;

/// Corte normalizado: (corte hebra superior, corte hebra inferior, enzima, sitio directo).
type Cut = (usize, usize, &'static str, bool);

/// Fragmentos bicatenarios de la digestión de `seq` con `enzymes` (índices en `ENZYMES`).
// shortcut: linear inputs are assumed blunt-ended; upgrade when Sequence stores strand extents (Phase 12 anneal-oligos needs it too).
pub fn ds_fragments(seq: &Sequence, enzymes: &[usize]) -> (Vec<DsFragment>, Vec<String>) {
    let n = seq.len();
    let circular = seq.topology == Topology::Circular;
    let mut warnings = Vec::new();

    let digest = Digest::analyse(seq);
    let mut cuts: Vec<Cut> = digest
        .sites
        .iter()
        .filter(|s| enzymes.contains(&s.enzyme))
        .filter(|s| {
            let Some((m, effect)) = digest.block(s, seq.methylation) else {
                return true;
            };
            let (enzyme, methylase, pos) = (ENZYMES[s.enzyme].name, m.label(), s.start + 1);
            if effect == Effect::Blocked {
                warnings.push(trf!(
                    "{enzyme} site at {pos} is blocked by {methylase} methylation and does not cut",
                    "El sitio de {enzyme} en {pos} está bloqueado por la metilación {methylase} y no corta"
                ));
                false
            } else {
                warnings.push(trf!(
                    "{enzyme} site at {pos} is impaired by {methylase} methylation: it may cut poorly",
                    "El sitio de {enzyme} en {pos} está dañado por la metilación {methylase}: puede cortar mal"
                ));
                true
            }
        })
        .map(|s| {
            (
                s.top_cut % n.max(1),
                s.bottom_cut % n.max(1),
                ENZYMES[s.enzyme].name,
                s.forward,
            )
        })
        .collect();
    if !circular {
        // Un corte en el extremo no separa nada (los extremos lineales son romos).
        cuts.retain(|c| c.0 > 0);
    }
    cuts.sort_by_key(|c| (c.0, c.1));
    cuts.dedup_by_key(|c| (c.0, c.1));

    if circular && cuts.is_empty() {
        warnings.push(
            tr!(
                "The sequence is uncut by the selected enzymes",
                "Las enzimas elegidas no cortan la secuencia"
            )
            .to_owned(),
        );
        return (Vec::new(), warnings);
    }
    let count = cuts.len() + usize::from(!circular);
    if count > MAX_FRAGMENTS {
        warnings.push(trf!(
            "{count} fragments exceed the limit of {MAX_FRAGMENTS}; choose fewer enzymes",
            "{count} fragmentos superan el límite de {MAX_FRAGMENTS}; elige menos enzimas"
        ));
        return (Vec::new(), warnings);
    }

    // Cortes en coordenadas desenrolladas: (top, bottom, enzima); lineal añade extremos romos.
    let ni = n as isize;
    type Bound = (isize, isize, Option<&'static str>, Option<bool>);
    let mut bounds: Vec<Bound> = Vec::new();
    if !circular {
        bounds.push((0, 0, None, None));
    }
    for &(tc, bc, name, fwd) in &cuts {
        // Diferencia con signo mínima entre cortes (el voladizo es corto frente a n).
        let mut d = bc as isize - tc as isize;
        if d > ni / 2 {
            d -= ni;
        } else if d < -(ni / 2) {
            d += ni;
        }
        bounds.push((tc as isize, tc as isize + d, Some(name), Some(fwd)));
    }
    if circular {
        let (t, b, e, f) = bounds[0];
        bounds.push((t + ni, b + ni, e, f));
    } else {
        bounds.push((ni, ni, None, None));
    }

    let mut out = Vec::new();
    for w in bounds.windows(2) {
        let ((t0, b0, left, lf), (t1, b1, right, rf)) = (w[0], w[1]);
        let (s, e) = (t0.min(b0), t1.max(b1));
        let label = |l: Option<&str>, r: Option<&str>| {
            format!("{}-{}", l.unwrap_or("end"), r.unwrap_or("end"))
        };
        if t1 < t0 || b1 < b0 {
            warnings.push(trf!(
                "Fragment {label} dropped: the cuts are closer than the overhang",
                "Fragmento {label} descartado: los cortes están más cerca que el voladizo",
                label = label(left, right)
            ));
            continue;
        }
        let start = s.rem_euclid(ni) as usize;
        let len = (e - s) as usize;
        let residues: String = (0..len)
            .map(|i| seq.residues.as_bytes()[(start + i) % n] as char)
            .collect();
        let top_len = (t1 - t0) as usize;
        let features = carry_features(
            seq,
            start,
            len,
            top_len,
            (t0 - s) as usize,
            circular,
            &mut warnings,
        );
        out.push(DsFragment {
            residues,
            top: (t0 - s) as usize..(t1 - s) as usize,
            bottom: (b0 - s) as usize..(b1 - s) as usize,
            parent: seq.name.clone(),
            parent_start: start,
            features,
            left_enzyme: left,
            right_enzyme: right,
            left_forward: lf,
            right_forward: rf,
        });
    }
    (out, warnings)
}

/// Rasgos del padre cuyos rangos caen todos dentro del tramo `start..start+len`.
/// Los parciales se descartan y se nombran si tocan la hebra superior del fragmento.
fn carry_features(
    seq: &Sequence,
    start: usize,
    len: usize,
    top_len: usize,
    top_off: usize,
    circular: bool,
    warnings: &mut Vec<String>,
) -> Vec<Feature> {
    let n = seq.len();
    let mut kept = Vec::new();
    for f in &seq.features {
        // Desplazamiento de cada rango respecto al inicio del fragmento.
        let offs: Vec<usize> = f
            .ranges
            .iter()
            .map(|r| {
                if circular {
                    (r.start + n - start) % n
                } else {
                    r.start.wrapping_sub(start)
                }
            })
            .collect();
        let inside = |o: usize, l: usize| o <= len && o + l <= len;
        if f.ranges.iter().zip(&offs).all(|(r, &o)| inside(o, r.len())) {
            let ranges: Vec<_> = f
                .ranges
                .iter()
                .zip(&offs)
                .map(|(r, &o)| o..o + r.len())
                .collect();
            if keeps_feature(&f.ranges, &ranges) {
                kept.push(Feature {
                    ranges,
                    ..f.clone()
                });
            }
        } else {
            // Toca la hebra superior del fragmento (antes de su inicio o dentro de ella).
            let touches = f.ranges.iter().zip(&offs).any(|(r, &o)| {
                let before = circular && o + r.len() > n;
                let overlaps_top = o < top_off + top_len && o + r.len() > top_off;
                (o < len && overlaps_top) || before
            });
            let msg = trf!(
                "Feature \"{}\" spans a cut and was dropped",
                "El rasgo \"{}\" cruza un corte y se descartó",
                f.name
            );
            if touches && !warnings.contains(&msg) {
                warnings.push(msg);
            }
        }
    }
    kept
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::cloning::ends::End;
    use crate::model::{SeqKind, Strand};

    fn dna(name: &str, residues: &str, circular: bool) -> Sequence {
        let mut s = Sequence::new_empty(SeqKind::Dna);
        s.name = name.to_owned();
        s.residues = residues.to_owned();
        s.topology = if circular {
            Topology::Circular
        } else {
            Topology::Linear
        };
        s
    }

    fn feat(name: &str, range: std::ops::Range<usize>) -> Feature {
        Feature {
            name: name.to_owned(),
            kind: "misc_feature".to_owned(),
            strand: Strand::Forward,
            ranges: vec![range],
            qualifiers: Vec::new(),
        }
    }

    fn idx(name: &str) -> usize {
        ENZYMES.iter().position(|e| e.name == name).unwrap()
    }

    #[test]
    fn linear_template_keeps_blunt_outer_ends() {
        let s = dna("lin", "AAGAATTCAAAAAAGGATCCAA", false);
        let (f, w) = ds_fragments(&s, &[idx("EcoRI"), idx("BamHI")]);
        assert!(w.is_empty());
        assert_eq!(f.len(), 3);
        assert_eq!(f[0].five_end(), End::Blunt);
        assert_eq!(f[2].three_end(), End::Blunt);
        assert_eq!(f[0].three_end(), End::Five("AATT".into()));
        assert_eq!(f[1].five_end(), End::Five("AATT".into()));
        assert_eq!(f[1].three_end(), End::Five("GATC".into()));
        let (none, _) = ds_fragments(&s, &[]);
        assert_eq!(none.len(), 1);
        assert_eq!(none[0].residues, s.residues);
    }

    #[test]
    fn circular_single_cut_gives_one_linear_fragment() {
        let s = dna("circ", "AAAAAGAATTCCCCCCCCCC", true);
        let (f, w) = ds_fragments(&s, &[idx("EcoRI")]);
        assert!(w.is_empty());
        assert_eq!(f.len(), 1);
        // n + voladizo: ambas puntas pegajosas AATT.
        assert_eq!(f[0].residues.len(), 20 + 4);
        assert_eq!(f[0].five_end(), End::Five("AATT".into()));
        assert_eq!(f[0].three_end(), End::Five("AATT".into()));
        assert_eq!(f[0].top_residues().len(), 20);
        let (none, w) = ds_fragments(&s, &[idx("BamHI")]);
        assert!(none.is_empty() && w.len() == 1);
    }

    #[test]
    fn ecori_fragment_ends_are_aatt_overhangs() {
        // Corte que cruza el origen: AATTC..G.
        let s = dna("wrap", "AATTCAAAAGAAAAAGAATTCAAG", true);
        let (f, _) = ds_fragments(&s, &[idx("EcoRI")]);
        assert_eq!(f.len(), 2);
        for x in &f {
            assert_eq!(x.five_end(), End::Five("AATT".into()));
            assert_eq!(x.three_end(), End::Five("AATT".into()));
            assert_eq!(x.left_enzyme, Some("EcoRI"));
        }
        let total: usize = f.iter().map(|x| x.top_residues().len()).sum();
        assert_eq!(total, 24);
    }

    #[test]
    fn psti_fragment_ends_are_three_prime() {
        let s = dna("pst", "AACCCCTGCAGAAAAAAAAA", false);
        let (f, _) = ds_fragments(&s, &[idx("PstI")]);
        assert_eq!(f.len(), 2);
        assert_eq!(f[0].three_end(), End::Three("TGCA".into()));
        assert_eq!(f[1].five_end(), End::Three("TGCA".into()));
        let (sm, _) = ds_fragments(&dna("sma", "AACCCGGGAA", false), &[idx("SmaI")]);
        assert_eq!(sm[0].three_end(), End::Blunt);
        // BsaI: sitio fuera del voladizo, 4 nt 5'.
        let (b, _) = ds_fragments(&dna("bsa", "GGTCTCAAAAAAAAAAAA", false), &[idx("BsaI")]);
        assert_eq!(b[1].five_end(), End::Five("AAAA".into()));
    }

    #[test]
    fn cuts_too_close_drop_the_fragment_with_a_warning() {
        // FokI corta en (14,18) y PstI en (15,11): el tramo entre ambos invierte la hebra inferior.
        let s = dna("close", "GGATGAAAAACTGCAGAAAAA", false);
        let (f, w) = ds_fragments(&s, &[idx("FokI"), idx("PstI")]);
        assert_eq!(f.len(), 2, "{f:?}");
        assert!(w.iter().any(|m| m.contains("FokI-PstI")), "{w:?}");
    }

    fn vector() -> Sequence {
        let mut s = String::from("GGGGGGGGGGGAATTCAAAAAAAAAAGGATCC");
        s.extend(std::iter::repeat_n('C', 60 - s.len()));
        let mut v = dna("vec", &s, true);
        v.features = vec![feat("ori", 36..50), feat("across-cut", 8..20)];
        v
    }

    #[test]
    fn feature_inside_the_fragment_is_kept() {
        let (f, _) = ds_fragments(&vector(), &[idx("EcoRI"), idx("BamHI")]);
        assert_eq!(f.len(), 2);
        let big = f.iter().find(|x| x.left_enzyme == Some("BamHI")).unwrap();
        let ori = big.features.iter().find(|x| x.name == "ori").unwrap();
        let o = &ori.ranges[0];
        assert_eq!(&big.residues[o.clone()], &vector().residues[36..50]);
    }

    #[test]
    fn feature_spanning_a_cut_is_dropped() {
        let (f, w) = ds_fragments(&vector(), &[idx("EcoRI"), idx("BamHI")]);
        assert!(
            f.iter()
                .all(|x| x.features.iter().all(|g| g.name != "across-cut"))
        );
        assert!(w.iter().any(|m| m.contains("across-cut")), "{w:?}");
    }

    fn dam_table() {
        crate::analysis::methylation::set_test_table(
            crate::analysis::methylation::Table::from_json(
                r#"{"entries":[
                  {"enzyme":"ClaI","dam":"blocked","source":"test"},
                  {"enzyme":"XbaI","dam":"impaired","source":"test"}]}"#,
            )
            .unwrap(),
        );
    }

    #[test]
    fn dam_blocked_site_does_not_cut() {
        dam_table();
        let mut s = dna("m", "AAGATCGATAAAAAAA", true);
        assert_eq!(ds_fragments(&s, &[idx("ClaI")]).0.len(), 1);
        s.methylation = crate::analysis::methylation::Host::EcoliDamDcm;
        let (f, w) = ds_fragments(&s, &[idx("ClaI")]);
        assert!(f.is_empty(), "{f:?}");
        assert!(
            w.iter()
                .any(|m| m.contains("ClaI") && m.contains("Dam") && m.contains("blocked")),
            "{w:?}"
        );
    }

    #[test]
    fn impaired_site_still_cuts_with_a_warning() {
        dam_table();
        let mut s = dna("m", "AATCTAGATCAAAAAAAA", true);
        s.methylation = crate::analysis::methylation::Host::EcoliDamDcm;
        let (f, w) = ds_fragments(&s, &[idx("XbaI")]);
        assert_eq!(f.len(), 1);
        assert!(
            w.iter()
                .any(|m| m.contains("XbaI") && m.contains("Dam") && m.contains("impaired")),
            "{w:?}"
        );
    }
}
