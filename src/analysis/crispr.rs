//! Búsqueda de guías SpCas9 (PAM NGG) en ambas hebras.

use std::collections::HashMap;
use std::sync::OnceLock;

use crate::analysis::iupac::{dna_base, is_acgt_base, reverse_complement};
use crate::model::{Feature, Sequence, Span, Strand, Topology};

const GUIDE_LEN: usize = 20;
const SEED_LEN: usize = 12;
const PAM_LEN: usize = 3;
const SITE_LEN: usize = GUIDE_LEN + PAM_LEN;
/// Contexto de Doench 2014: 4 nt 5' + guía + PAM + 3 nt 3'.
const CONTEXT_LEN: usize = 30;
const CONTEXT_UP: usize = 4;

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
    /// Puntuación de Doench 2014 (Rule Set 1); `None` si faltan bases del contexto de 30 nt (bordes de secuencias lineales, bases no ACGT).
    pub efficiency: Option<Efficiency>,
}

/// Probabilidad de actividad alta (0-1) del modelo de regresión logística de Doench et al. 2014.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Efficiency {
    pub score: f64,
}

/// Pesos de Doench et al. 2014 (Nat. Biotechnol. 32:1262-1267, doi:10.1038/nbt.3026), Supplementary Table 9.
///
/// Decisiones y su fuente (Methods del artículo, PMC4262738, y la propia tabla):
/// - `score = 1/(1+exp(-(intercepto + Σ pesos de las features activas)))`: «f(s_j) = 1/(1+e^-g(s_j)), g(s_j) = int + Σ w_i».
/// - Features binarias (one-hot) «individual nucleotides and all pairs of adjacent nucleotides indexed by position in the 30 mer target site»; 4 nt antes de la guía, 20 nt, PAM y 3 nt después.
/// - Dos features de GC, «one for deviations below ten and one for deviations above ten»: `gc_low` multiplica max(10-GC, 0) y `gc_high` max(GC-10, 0), con GC = G+C de los 20 nt de la guía. El plan de fase 17 decía |10-GC|·peso; el artículo manda.
/// - Posiciones base 1 (la tabla va de 02 a 30 en mononucleótidos); el dinucleótido se nombra por su primera posición. Lo confirma la propia tabla: con la PAM en 25-27, AG25/CG25/TG25 pesan igual que A25/C25/T25 (la G de la PAM está en 26) y GT27 pesa igual que T28 (la G de la PAM está en 27).
/// - El artículo reporta 72 de 586 features con los dos GC: 70 de nucleótido + 2 de GC (más el intercepto = 73 filas).
struct Weights {
    intercept: f64,
    gc_low: f64,
    gc_high: f64,
    single: [[f64; 4]; CONTEXT_LEN],
    pair: [[f64; 16]; CONTEXT_LEN - 1],
    rows: usize,
}

fn weights() -> &'static Weights {
    static W: OnceLock<Weights> = OnceLock::new();
    W.get_or_init(|| {
        parse_weights(include_str!(
            "../../assets/crispr/doench2014_rule_set_1.txt"
        ))
    })
}

fn base_index(b: u8) -> Option<usize> {
    "ACGT".bytes().position(|x| x == b)
}

fn parse_weights(text: &str) -> Weights {
    let mut w = Weights {
        intercept: 0.0,
        gc_low: 0.0,
        gc_high: 0.0,
        single: [[0.0; 4]; CONTEXT_LEN],
        pair: [[0.0; 16]; CONTEXT_LEN - 1],
        rows: 0,
    };
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let (name, value) = line.split_once('\t').expect("fila feature<TAB>peso");
        let v: f64 = value.trim().parse().expect("peso numérico");
        let b = name.as_bytes();
        match name {
            "Intercept" => w.intercept = v,
            "gc_low" => w.gc_low = v,
            "gc_high" => w.gc_high = v,
            _ => {
                let k = b.len() - 2;
                let pos: usize = name[k..].parse().expect("posición");
                let first = base_index(b[0]).expect("base");
                if k == 1 {
                    w.single[pos - 1][first] = v;
                } else {
                    let second = base_index(b[1]).expect("base");
                    w.pair[pos - 1][first * 4 + second] = v;
                }
            }
        }
        w.rows += 1;
    }
    w
}

/// Puntuación de un contexto de 30 nt (4 nt 5' + guía de 20 + PAM NGG + 3 nt 3'), en el sentido de la guía.
/// `None` si no son exactamente 30 bases ACGT o la PAM no es NGG.
pub fn efficiency(context: &str) -> Option<Efficiency> {
    let c = context.as_bytes();
    if c.len() != CONTEXT_LEN || c[CONTEXT_UP + GUIDE_LEN + 1..CONTEXT_UP + SITE_LEN] != *b"GG" {
        return None;
    }
    let idx: Vec<usize> = c
        .iter()
        .map(|&b| base_index(b.to_ascii_uppercase()))
        .collect::<Option<_>>()?;
    let w = weights();
    let mut g = w.intercept;
    for (i, &b) in idx.iter().enumerate() {
        g += w.single[i][b];
        if let Some(&next) = idx.get(i + 1) {
            g += w.pair[i][b * 4 + next];
        }
    }
    let gc = idx[CONTEXT_UP..CONTEXT_UP + GUIDE_LEN]
        .iter()
        .filter(|&&b| b == 1 || b == 2)
        .count() as f64;
    g += w.gc_low * (10.0 - gc).max(0.0) + w.gc_high * (gc - 10.0).max(0.0);
    Some(Efficiency {
        score: 1.0 / (1.0 + (-g).exp()),
    })
}

/// Contexto de 30 nt desde `start` (puede ser negativo) hacia la derecha; en circulares da la vuelta.
/// `None` si se sale de una secuencia lineal, si es circular de menos de 30 bases o hay bases no ACGT.
fn context_at(bytes: &[u8], circular: bool, start: isize) -> Option<String> {
    let n = bytes.len() as isize;
    if (circular && n < CONTEXT_LEN as isize)
        || (!circular && (start < 0 || start + CONTEXT_LEN as isize > n))
    {
        return None;
    }
    let ctx: Vec<u8> = (0..CONTEXT_LEN as isize)
        .map(|k| dna_base(bytes[(start + k).rem_euclid(n) as usize]))
        .collect();
    ctx.iter()
        .copied()
        .all(is_acgt_base)
        .then(|| String::from_utf8_lossy(&ctx).into_owned())
}

/// Guías de todo el documento.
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
            let mut g = make(i, Strand::Forward, &text[..GUIDE_LEN], &text[GUIDE_LEN..]);
            let ctx = context_at(bytes, circular, i as isize - CONTEXT_UP as isize);
            g.efficiency = ctx.and_then(|c| efficiency(&c));
            guides.push(g);
        }
        if &window[..2] == b"CC" {
            let guide = reverse_complement(&text[PAM_LEN..], false);
            let pam = reverse_complement(&text[..PAM_LEN], false);
            let mut g = make((i + PAM_LEN) % n, Strand::Reverse, &guide, &pam);
            // en la hebra superior: 3 nt (los 3' de la guía), CCN, protospaciador y 4 nt (los 5'), todo en complemento inverso
            let ctx = context_at(bytes, circular, i as isize - 3)
                .and_then(|c| efficiency(&reverse_complement(&c, false)));
            g.efficiency = ctx;
            guides.push(g);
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
        efficiency: None,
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

    /// 30-mer con GC = 10 y solo AG24 activa de toda la tabla (con PAM NGG no existe un contexto sin ninguna feature: A24 es la única base 24 sin peso y AG24 pesa 0.649).
    const BASE: &str = "CTGAAGAAAAACACGGCAGCAGCAGGGAGT";

    fn logit(context: &str) -> f64 {
        let p = efficiency(context).unwrap().score;
        (p / (1.0 - p)).ln()
    }

    fn sigmoid(x: f64) -> f64 {
        1.0 / (1.0 + (-x).exp())
    }

    #[test]
    fn doench_weights_parse_to_the_expected_rows() {
        let w = weights();
        // intercepto + 39 mononucleótidos + 31 dinucleótidos + 2 de GC (el artículo: 72 features con ambas de GC)
        assert_eq!(w.rows, 73);
        assert_eq!(w.intercept, 0.59763615);
        assert_eq!((w.gc_low, w.gc_high), (-0.2026259, -0.1665878));
        let non_zero = |s: &[f64]| s.iter().filter(|&&v| v != 0.0).count();
        assert_eq!(w.single.iter().map(|r| non_zero(r)).sum::<usize>(), 39);
        assert_eq!(w.pair.iter().map(|r| non_zero(r)).sum::<usize>(), 31);
        // G02, GG12 (posición 12 = índice 11) y GT27
        assert_eq!(w.single[1][2], -0.2753771);
        assert_eq!(w.pair[11][2 * 4 + 2], -1.5169074);
        assert_eq!(w.pair[26][2 * 4 + 3], 0.11787758);
    }

    #[test]
    fn doench_score_of_a_context_matches_the_table_by_hand() {
        // CTGAAGAAAAACACGGCAGCAGCAGGGAGT: GC de la guía = 10, solo AG24 (+0.64907554)
        let s = efficiency(BASE).unwrap().score;
        assert!((s - sigmoid(0.59763615 + 0.64907554)).abs() < 1e-12);
        assert!((s - 0.77673012).abs() < 1e-8);
    }

    #[test]
    fn a_shifted_position_changes_the_score_by_the_table_weight() {
        // posición 2 (CTG... -> CGG...): G02 = -0.2753771; una base 1 mal contada leería G01/G03 (sin peso)
        let g02 = BASE.replacen("CT", "CG", 1);
        assert!((logit(&g02) - logit(BASE) - (-0.2753771)).abs() < 1e-9);
        // posición 3 (CTG -> CTC): C03 = +0.17212887
        let c03 = BASE.replacen("CTG", "CTC", 1);
        assert!((logit(&c03) - logit(BASE) - 0.17212887).abs() < 1e-9);
        // dinucleótido GG12 (CA -> GG en 12-13) = -1.5169074 y un G+C más en la guía: gc_high
        let gg12 = format!("{}GG{}", &BASE[..11], &BASE[13..]);
        assert!((logit(&gg12) - logit(BASE) - (-1.5169074 - 0.1665878)).abs() < 1e-9);
        // posición 28 (A -> T): T28 y GT27 (la G de la PAM en 27) pesan 0.11787758 cada uno
        let t28 = format!("{}T{}", &BASE[..27], &BASE[28..]);
        assert!((logit(&t28) - logit(BASE) - 2.0 * 0.11787758).abs() < 1e-9);
    }

    #[test]
    fn efficiency_needs_thirty_acgt_nucleotides_and_an_ngg_pam() {
        assert!(efficiency(&BASE[1..]).is_none());
        assert!(efficiency(&format!("{BASE}A")).is_none());
        assert!(efficiency(&BASE.replacen("GGGAGT", "GGNAGT", 1)).is_none());
        assert!(efficiency(&BASE.replacen("GGGAGT", "GACAGT", 1)).is_none());
        assert!(efficiency("").is_none());
    }

    #[test]
    fn guide_context_is_read_from_both_strands() {
        // BASE tiene otros NGG accidentales: se elige la guía por su texto
        let want = efficiency(BASE).unwrap();
        let guide = &BASE[4..24];
        let pick = |s: &Sequence, strand| {
            find_guides(s)
                .into_iter()
                .find(|g| g.strand == strand && g.guide == guide)
                .unwrap()
        };
        let fwd = pick(&dna("x", BASE, false), Strand::Forward);
        assert_eq!((fwd.start, fwd.efficiency), (4, Some(want)));
        let rc = dna("x", &reverse_complement(BASE, false), false);
        assert_eq!(pick(&rc, Strand::Reverse).efficiency, Some(want));
    }

    #[test]
    fn guides_without_enough_context_have_no_score() {
        // 3 nt antes de la guía (faltan 4) y lineal
        let s = dna("x", &format!("TTT{G}TGGTTT"), false);
        assert_eq!(find_guides(&s)[0].efficiency, None);
        // 3 nt después de la PAM: faltan 3
        let s = dna("x", &format!("TTTT{G}TGGT"), false);
        assert_eq!(find_guides(&s)[0].efficiency, None);
        // con contexto completo sí hay
        let s = dna("x", &format!("TTTT{G}TGGTTT"), false);
        assert!(find_guides(&s)[0].efficiency.is_some());
        // una base no ACGT en el contexto
        let s = dna("x", &format!("NTTT{G}TGGTTT"), false);
        assert_eq!(find_guides(&s)[0].efficiency, None);
        // circular: el contexto da la vuelta al origen
        let s = dna("x", &format!("{G}TGGTTTTTTTTTTTT"), true);
        assert!(find_guides(&s)[0].efficiency.is_some());
    }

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
