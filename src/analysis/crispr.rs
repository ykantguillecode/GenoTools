//! Búsqueda de guías SpCas9 (PAM NGG) en ambas hebras.

use std::collections::HashMap;

use crate::analysis::iupac::{dna_base, is_acgt_base, reverse_complement};
use crate::model::{Feature, Sequence, Span, Strand, Topology};

const GUIDE_LEN: usize = 20;
const SEED_LEN: usize = 12;
const PAM_LEN: usize = 3;
const SITE_LEN: usize = GUIDE_LEN + PAM_LEN;

#[derive(Clone, Debug, PartialEq)]
pub struct Guide {
    /// Primera base (base 0, hebra superior) del protospaciador de 20 nt; módulo `n` en circulares.
    pub start: usize,
    pub strand: Strand,
    /// Guía de 20 nt en sentido 5'->3' de su propia hebra.
    pub guide: String,
    pub pam: String,
    /// Porcentaje de G+C sobre los 20 nt.
    pub gc: f32,
    /// Otras guías (de cualquiera de las dos hebras) con el mismo seed de 12 nt 3' del protospaciador; la PAM no entra en la comparación.
    pub seed_hits: usize,
}

/// Guías de todo el documento.
// shortcut: sin puntuación de eficiencia (no hay tabla publicada verificada), añadirla si se incorpora una fuente citable
pub fn find_guides(seq: &Sequence) -> Vec<Guide> {
    let n = seq.len();
    let bytes = seq.residues.as_bytes();
    let circular = seq.topology == Topology::Circular;
    if n < SITE_LEN {
        return Vec::new();
    }
    let sites = if circular { n } else { n - SITE_LEN + 1 };
    let mut guides = Vec::new();
    for i in 0..sites {
        let window: Vec<u8> = (0..SITE_LEN)
            // en ARN la U se lee como T (las guías se devuelven en ADN)
            .map(|k| dna_base(bytes[(i + k) % n]))
            .collect();
        if !window.iter().copied().all(is_acgt_base) {
            continue;
        }
        let text = String::from_utf8_lossy(&window).into_owned();
        if &window[GUIDE_LEN + 1..] == b"GG" {
            guides.push(make(
                i,
                Strand::Forward,
                &text[..GUIDE_LEN],
                &text[GUIDE_LEN..],
            ));
        }
        if &window[..2] == b"CC" {
            let guide = reverse_complement(&text[PAM_LEN..], false);
            let pam = reverse_complement(&text[..PAM_LEN], false);
            guides.push(make((i + PAM_LEN) % n, Strand::Reverse, &guide, &pam));
        }
    }
    let mut seeds: HashMap<String, usize> = HashMap::new();
    for g in &guides {
        *seeds.entry(seed(g).to_owned()).or_default() += 1;
    }
    for g in &mut guides {
        g.seed_hits = seeds[seed(g)] - 1;
    }
    guides.sort_by_key(|g| (g.start, g.strand == Strand::Reverse));
    guides
}

impl Guide {
    /// El protospaciador cabe entero en `span` (que puede cruzar el origen en circulares).
    pub fn within(&self, span: Span, n: usize) -> bool {
        (self.start + n - span.start % n) % n + GUIDE_LEN <= span.len
    }
}

fn seed(g: &Guide) -> &str {
    &g.guide[GUIDE_LEN - SEED_LEN..]
}

fn make(start: usize, strand: Strand, guide: &str, pam: &str) -> Guide {
    let gc = guide.bytes().filter(|b| matches!(b, b'G' | b'C')).count();
    Guide {
        start,
        strand,
        guide: guide.to_owned(),
        pam: pam.to_owned(),
        gc: gc as f32 * 100.0 / GUIDE_LEN as f32,
        seed_hits: 0,
    }
}

/// `misc_feature` sobre el protospaciador (dos rangos si cruza el origen).
pub fn guide_feature(guide: &Guide, name: &str, len: usize) -> Feature {
    Feature {
        name: name.to_owned(),
        kind: "misc_feature".to_owned(),
        strand: guide.strand,
        ranges: Span {
            start: guide.start,
            len: GUIDE_LEN,
        }
        .ranges(len),
        qualifiers: vec![(
            "note".to_owned(),
            format!("sgRNA (SpCas9), PAM {}", guide.pam),
        )],
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::fixtures::dna;
    use crate::export::feature_annotation;
    use crate::ui::settings::MAX_KIND_LEN;

    const G: &str = "ACGTTGCAAGTACATGCAAT"; // 20 nt sin NGG/CCN accidentales

    #[test]
    fn an_ngg_pam_gives_a_twenty_nucleotide_guide() {
        let s = dna("x", &format!("TT{G}TGGTT"), false);
        let g = find_guides(&s);
        assert_eq!(g.len(), 1);
        assert_eq!(
            (
                g[0].start,
                g[0].strand,
                g[0].guide.as_str(),
                g[0].pam.as_str()
            ),
            (2, Strand::Forward, G, "TGG")
        );
    }

    #[test]
    fn guides_are_found_on_both_strands() {
        let rc = reverse_complement(G, false);
        let s = dna("x", &format!("TTCCA{rc}TT"), false);
        let g = find_guides(&s);
        assert_eq!(g.len(), 1);
        assert_eq!(
            (
                g[0].start,
                g[0].strand,
                g[0].guide.as_str(),
                g[0].pam.as_str()
            ),
            (5, Strand::Reverse, G, "TGG")
        );
    }

    #[test]
    fn a_guide_can_cross_the_origin_in_a_plasmid() {
        // protospaciador: últimas 5 bases + primeras 15; PAM TGG en las bases 15..18
        let (a, b) = G.split_at(15);
        let s = dna("x", &format!("{b}TGGTTTTTTT{a}"), true);
        let g = find_guides(&s);
        assert_eq!(g.len(), 1);
        assert_eq!((g[0].start, g[0].guide.as_str()), (s.len() - 15, G));
        assert_eq!(
            guide_feature(&g[0], "sgRNA 1", s.len()).ranges,
            vec![s.len() - 15..s.len(), 0..5]
        );
    }

    #[test]
    fn a_linear_sequence_has_no_guide_across_its_end() {
        let (a, b) = G.split_at(15);
        let s = dna("x", &format!("{b}TGGTTTTTTT{a}"), false);
        assert!(find_guides(&s).is_empty());
    }

    #[test]
    fn gc_percent_counts_only_the_protospacer() {
        // protospaciador 10/20 G+C; la PAM GGG no cuenta
        let s = dna("x", "AAAAAAAAAACCCCCCCCCCGGG", false);
        let g = find_guides(&s);
        assert_eq!(
            g.iter().find(|g| g.strand == Strand::Forward).unwrap().gc,
            50.0
        );
    }

    #[test]
    fn a_repeated_seed_is_counted_as_another_site() {
        let other = format!("{}{}", "TTTTTTTT", &G[8..]); // mismo seed de 12 nt 3'
        let s = dna("x", &format!("{G}TGGAA{other}AGGAA"), false);
        let g = find_guides(&s);
        assert_eq!(g.len(), 2);
        assert!(g.iter().all(|g| g.seed_hits == 1));
        let single = find_guides(&dna("x", &format!("{G}TGGAA"), false));
        assert_eq!(single[0].seed_hits, 0);
    }

    #[test]
    fn rna_uracil_is_read_as_thymine() {
        let dna_seq = dna("x", &format!("{G}TGGAA"), false);
        let mut rna = dna_seq.clone();
        rna.residues = rna.residues.replace('T', "U");
        let g = find_guides(&rna);
        assert_eq!(g.len(), 1);
        assert_eq!(g[0].guide, find_guides(&dna_seq)[0].guide);
    }

    #[test]
    fn guide_feature_uses_a_genbank_key_that_exports() {
        let (a, b) = G.split_at(15);
        let s = dna("x", &format!("{b}TGGTTTTTTT{a}"), true);
        let g = find_guides(&s);
        let f = guide_feature(&g[0], "sgRNA 1", s.len());
        assert!(f.kind.chars().count() <= MAX_KIND_LEN);
        let text = feature_annotation(&f, &s);
        assert!(text.contains("join("), "{text}");
        assert!(text.contains("sgRNA (SpCas9), PAM TGG"), "{text}");
    }

    #[test]
    fn a_guide_is_within_a_selection_that_crosses_the_origin() {
        let (a, b) = G.split_at(15);
        let s = dna("x", &format!("{b}TGGTTTTTTT{a}"), true);
        let n = s.len();
        let g = &find_guides(&s)[0];
        assert_eq!(g.start, n - 15);
        assert!(g.within(
            Span {
                start: n - 20,
                len: 30
            },
            n
        ));
        assert!(g.within(
            Span {
                start: n - 15,
                len: 20
            },
            n
        ));
        assert!(!g.within(
            Span {
                start: n - 15,
                len: 19
            },
            n
        ));
        assert!(!g.within(Span { start: 0, len: 20 }, n));
    }
}
