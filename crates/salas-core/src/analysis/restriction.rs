use crate::model::{SeqKind, Sequence, Span, Topology};
use std::cmp::Ordering;
use std::sync::LazyLock;

use crate::analysis::iupac::revcomp;
use crate::analysis::iupac::{mask, masks_wrapped, matches_pattern};
use crate::analysis::methylation::{self, Effect, Host, Methylase, methylated};

const MAX_SITE: usize = 32;

/// Notación NEB: "G^AATTC" (palindrómica, corte en hebra superior)
/// o "GGATG(9/13)" (Tipo IIS: cortes a 9 y 13 nt tras el sitio).
const TABLE: &[(&str, &str)] = &[
    ("EcoRI", "G^AATTC"),
    ("BamHI", "G^GATCC"),
    ("HindIII", "A^AGCTT"),
    ("XbaI", "T^CTAGA"),
    ("SalI", "G^TCGAC"),
    ("PstI", "CTGCA^G"),
    ("SphI", "GCATG^C"),
    ("KpnI", "GGTAC^C"),
    ("SacI", "GAGCT^C"),
    ("SmaI", "CCC^GGG"),
    ("XmaI", "C^CCGGG"),
    ("NotI", "GC^GGCCGC"),
    ("XhoI", "C^TCGAG"),
    ("NcoI", "C^CATGG"),
    ("NdeI", "CA^TATG"),
    ("NheI", "G^CTAGC"),
    ("SpeI", "A^CTAGT"),
    ("EcoRV", "GAT^ATC"),
    ("ClaI", "AT^CGAT"),
    ("BglII", "A^GATCT"),
    ("ApaI", "GGGCC^C"),
    ("AscI", "GG^CGCGCC"),
    ("PacI", "TTAAT^TAA"),
    ("SwaI", "ATTT^AAAT"),
    ("PmeI", "GTTT^AAAC"),
    ("SbfI", "CCTGCA^GG"),
    ("AvrII", "C^CTAGG"),
    ("MluI", "A^CGCGT"),
    ("BsrGI", "T^GTACA"),
    ("BspEI", "T^CCGGA"),
    ("AgeI", "A^CCGGT"),
    ("NaeI", "GCC^GGC"),
    ("NarI", "GG^CGCC"),
    ("KasI", "G^GCGCC"),
    ("BstBI", "TT^CGAA"),
    ("HpaI", "GTT^AAC"),
    ("StuI", "AGG^CCT"),
    ("ScaI", "AGT^ACT"),
    ("PvuI", "CGAT^CG"),
    ("PvuII", "CAG^CTG"),
    ("SnaBI", "TAC^GTA"),
    ("NruI", "TCG^CGA"),
    ("EagI", "C^GGCCG"),
    ("BsiWI", "C^GTACG"),
    ("AflII", "C^TTAAG"),
    ("DraI", "TTT^AAA"),
    ("BspHI", "T^CATGA"),
    ("AatII", "GACGT^C"),
    ("ApaLI", "G^TGCAC"),
    ("BclI", "T^GATCA"),
    ("PspOMI", "G^GGCCC"),
    ("SacII", "CCGC^GG"),
    ("RsrII", "CG^GWCCG"),
    ("SgrAI", "CR^CCGGYG"),
    ("BsrFI", "R^CCGGY"),
    ("BsaAI", "YAC^GTR"),
    ("HincII", "GTY^RAC"),
    ("AccI", "GT^MKAC"),
    ("AvaI", "C^YCGRG"),
    ("BanI", "G^GYRCC"),
    ("BanII", "GRGCY^C"),
    ("HaeII", "RGCGC^Y"),
    ("BsaHI", "GR^CGYC"),
    ("XmnI", "GAANN^NNTTC"),
    ("SfiI", "GGCCNNNN^NGGCC"),
    ("BglI", "GCCNNNN^NGGC"),
    ("AlwNI", "CAGNNN^CTG"),
    ("EcoNI", "CCTNN^NNNAGG"),
    ("BstXI", "CCANNNNN^NTGG"),
    ("AluI", "AG^CT"),
    ("HaeIII", "GG^CC"),
    ("HhaI", "GCG^C"),
    ("HpaII", "C^CGG"),
    ("MspI", "C^CGG"),
    ("MboI", "^GATC"),
    ("Sau3AI", "^GATC"),
    ("TaqI", "T^CGA"),
    ("RsaI", "GT^AC"),
    ("NlaIII", "CATG^"),
    ("BfaI", "C^TAG"),
    ("MseI", "T^TAA"),
    ("HinfI", "G^ANTC"),
    ("DdeI", "C^TNAG"),
    ("Sau96I", "G^GNCC"),
    ("ScrFI", "CC^NGG"),
    ("BstNI", "CC^WGG"),
    ("NciI", "CC^SGG"),
    // Tipo IIS
    ("FokI", "GGATG(9/13)"),
    ("BsaI", "GGTCTC(1/5)"),
    ("BbsI", "GAAGAC(2/6)"),
    ("BsmBI", "CGTCTC(1/5)"),
    ("SapI", "GCTCTTC(1/4)"),
    ("EarI", "CTCTTC(1/4)"),
    ("BsmAI", "GTCTC(1/5)"),
    ("PleI", "GAGTC(4/5)"),
    ("MboII", "GAAGA(8/7)"),
    ("BbvI", "GCAGC(8/12)"),
    ("BfuAI", "ACCTGC(4/8)"),
    ("PaqCI", "CACCTGC(4/8)"),
    ("BpmI", "CTGGAG(16/14)"),
    ("MmeI", "TCCRAC(20/18)"),
    ("HgaI", "GACGC(5/10)"),
    ("BtsI", "GCAGTG(2/0)"),
    ("BsrDI", "GCAATG(2/0)"),
];

pub struct Enzyme {
    pub name: &'static str,
    pub site: String,
    /// Corte en la hebra propia del enzima, medido desde el inicio del sitio.
    pub top: usize,
    /// Corte en la hebra complementaria, medido en la misma coordenada.
    pub bottom: usize,
    rc: String,
}

impl Enzyme {
    fn parse(name: &'static str, notation: &str) -> Option<Self> {
        let (site, top, bottom) = if let Some(pos) = notation.find('^') {
            let site = notation.replace('^', "");
            let len = site.len();
            (site, pos, len - pos)
        } else {
            let (site, rest) = notation.split_once('(')?;
            let (a, b) = rest.strip_suffix(')')?.split_once('/')?;
            let len = site.len();
            (
                site.to_owned(),
                len + a.parse::<usize>().ok()?,
                len + b.parse::<usize>().ok()?,
            )
        };
        let rc = revcomp(&site);
        Some(Self {
            name,
            site,
            top,
            bottom,
            rc,
        })
    }

    /// Tipo IIS: los cortes caen fuera del sitio (los de caret suman exactamente su longitud).
    pub fn type_iis(&self) -> bool {
        self.top + self.bottom > self.site.len()
    }

    pub fn palindromic(&self) -> bool {
        self.site == self.rc
    }

    /// Longitud del sitio sin contar las N.
    pub fn specific_len(&self) -> usize {
        self.site.chars().filter(|&c| c != 'N').count()
    }

    pub fn ends(&self) -> String {
        let d = self.bottom as isize - self.top as isize;
        match d.cmp(&0) {
            Ordering::Equal => tr!("blunt", "romo").to_owned(),
            Ordering::Greater => trf!("5' overhang ({d})", "extremo 5' saliente ({d})"),
            Ordering::Less => trf!("3' overhang ({})", "extremo 3' saliente ({})", -d),
        }
    }
}

/// Enzimas del catálogo con el mismo sitio y los mismos cortes que `name` (sin incluirlo).
pub fn isoschizomers(name: &str) -> Vec<&'static str> {
    let Some(e) = ENZYMES.iter().find(|e| e.name == name) else {
        return Vec::new();
    };
    ENZYMES
        .iter()
        .filter(|o| o.name != name && o.site == e.site && o.top == e.top && o.bottom == e.bottom)
        .map(|o| o.name)
        .collect()
}

pub static ENZYMES: LazyLock<Vec<Enzyme>> = LazyLock::new(|| {
    TABLE
        .iter()
        .filter_map(|&(n, s)| Enzyme::parse(n, s))
        .collect()
});

/// Ordena únicamente los índices.
///
/// ENZYMES conserva su orden original, que puede ser
/// utilizado por otras partes de la aplicación.
pub fn alphabetical_enzyme_indices() -> Vec<usize> {
    let mut indices: Vec<usize> = (0..ENZYMES.len()).collect();

    indices.sort_by_cached_key(|&index| (ENZYMES[index].name.to_ascii_lowercase(), index));

    indices
}

/// Filtra por nombre sin distinguir mayúsculas.
///
/// Mantiene el orden recibido y devuelve los índices
/// originales dentro de ENZYMES.
pub fn filtered_enzyme_indices(order: &[usize], query: &str) -> Vec<usize> {
    let query = query.trim().to_ascii_lowercase();

    order
        .iter()
        .copied()
        .filter(|&index| {
            ENZYMES
                .get(index)
                .is_some_and(|enzyme| enzyme.name.to_ascii_lowercase().contains(&query))
        })
        .collect()
}

/// Posiciones de corte como límites entre bases: c = corte entre la base c-1 y la c (base 0).
/// En 1-based equivale a "corta tras la base c".
#[derive(Clone)]
pub struct Site {
    pub enzyme: usize,
    pub start: usize,
    pub len: usize,
    pub forward: bool,
    pub top_cut: usize,
    pub bottom_cut: usize,
}

/// Posición mostrada de un corte superior en una secuencia de `n` bases: 0 se muestra como `n`.
fn display_cut(top_cut: usize, n: usize) -> usize {
    if top_cut == 0 { n } else { top_cut }
}

/// Etiqueta «Enzima (posición)» de un corte.
pub fn cut_label(name: &str, top_cut: usize, n: usize) -> String {
    format!("{name} ({})", display_cut(top_cut, n))
}

impl Site {
    /// Posición mostrada del corte superior (ver [`display_cut`]).
    pub fn display_cut(&self, n: usize) -> usize {
        display_cut(self.top_cut, n)
    }

    /// Bases del sitio de reconocimiento; da la vuelta por el origen si hace falta.
    pub fn span(&self) -> Span {
        Span {
            start: self.start,
            len: self.len,
        }
    }
}

#[derive(Default)]
pub struct Digest {
    pub sites: Vec<Site>,
    pub counts: Vec<usize>, // por índice de enzima
    /// Máscara de metilación por base (`methylation::methylated`); vacía si no hay ADN.
    pub methyl: Vec<u8>,
}

impl Digest {
    pub fn analyse(seq: &Sequence) -> Digest {
        let enzymes = &*ENZYMES;
        let mut d = Digest {
            sites: Vec::new(),
            counts: vec![0; enzymes.len()],
            methyl: Vec::new(),
        };
        if seq.kind == SeqKind::Protein || seq.is_empty() {
            return d;
        }

        d.methyl = methylated(seq);
        let n = seq.len();
        let circular = seq.topology == Topology::Circular;
        let masks = masks_wrapped(&seq.residues, circular, MAX_SITE - 1);
        let (patterns, by_prefix) = &*PATTERNS;

        // Una pasada: en cada posición solo se prueban los patrones compatibles
        // con sus dos primeras bases (todos los sitios tienen 4 o más).
        for start in 0..n {
            let Some(&[a, b]) = masks.get(start..start + 2) else {
                break;
            };
            for &p in &by_prefix[usize::from(a) * 16 + usize::from(b)] {
                let p = &patterns[p];
                let m = p.masks.len();
                if m > n || (!circular && start > n - m) {
                    continue;
                }
                // La base de la secuencia debe ser compatible (subconjunto) con el patrón.
                if matches_pattern(&masks[start..start + m], &p.masks) {
                    push_site(start, n, circular, p, &mut d.sites);
                }
            }
        }
        // Por posición de corte; directo antes que inverso dentro de cada enzima.
        d.sites
            .sort_unstable_by_key(|s| (s.top_cut, s.enzyme, !s.forward, s.start));

        for s in &d.sites {
            d.counts[s.enzyme] += 1;
        }
        d
    }

    /// Metilasa y efecto más grave del huésped sobre el sitio; `None` si no hay efecto conocido.
    pub fn block(&self, site: &Site, host: Host) -> Option<(Methylase, Effect)> {
        let name = ENZYMES[site.enzyme].name;
        let mut found = None;
        for m in Methylase::ALL.into_iter().filter(|&m| host.has(m)) {
            let touched = site.span().ranges(self.methyl.len()).into_iter().any(|r| {
                self.methyl
                    .get(r)
                    .is_some_and(|s| s.iter().any(|b| b & m.bit() != 0))
            });
            if !touched {
                continue;
            }
            match methylation::effect(name, m) {
                Some(Effect::Blocked) => return Some((m, Effect::Blocked)),
                Some(Effect::Impaired) => found = Some((m, Effect::Impaired)),
                _ => {}
            }
        }
        found
    }

    pub fn blocked(&self, site: &Site, host: Host) -> bool {
        matches!(self.block(site, host), Some((_, Effect::Blocked)))
    }

    /// Sitios que realmente cortan en ese huésped (los bloqueados no; los dañados sí).
    pub fn cuts<'a>(&'a self, host: Host) -> impl Iterator<Item = &'a Site> + 'a {
        self.sites.iter().filter(move |s| !self.blocked(s, host))
    }
}

struct Pattern {
    enzyme: usize,
    forward: bool,
    masks: Vec<u8>,
}

/// Patrones de ambas hebras e índice por las máscaras (a, b) de las dos primeras bases.
static PATTERNS: LazyLock<(Vec<Pattern>, Vec<Vec<usize>>)> = LazyLock::new(|| {
    let patterns: Vec<Pattern> = ENZYMES
        .iter()
        .enumerate()
        .flat_map(|(enzyme, e)| {
            let strand = |forward: bool, site: &str| Pattern {
                enzyme,
                forward,
                masks: site.bytes().map(mask).collect(),
            };
            let reverse = (!e.palindromic()).then(|| strand(false, &e.rc));
            [Some(strand(true, &e.site)), reverse].into_iter().flatten()
        })
        .collect();
    let by_prefix = (0..256u16)
        .map(|key| {
            let prefix = [(key / 16) as u8, (key % 16) as u8];
            (0..patterns.len())
                .filter(|&i| matches_pattern(&prefix, &patterns[i].masks))
                .collect()
        })
        .collect();
    (patterns, by_prefix)
});

fn push_site(start: usize, n: usize, circular: bool, p: &Pattern, out: &mut Vec<Site>) {
    let e = &ENZYMES[p.enzyme];
    let m = p.masks.len();
    let (tc, bc) = if p.forward {
        ((start + e.top) as isize, (start + e.bottom) as isize)
    } else {
        (
            (start + m) as isize - e.bottom as isize,
            (start + m) as isize - e.top as isize,
        )
    };

    let (tc, bc) = if circular {
        (tc.rem_euclid(n as isize), bc.rem_euclid(n as isize))
    } else if (0..=n as isize).contains(&tc) && (0..=n as isize).contains(&bc) {
        (tc, bc)
    } else {
        return; // el corte cae fuera de una secuencia lineal
    };

    out.push(Site {
        enzyme: p.enzyme,
        start,
        len: m,
        forward: p.forward,
        top_cut: tc as usize,
        bottom_cut: bc as usize,
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::fixtures;

    #[test]
    fn isoschizomers_are_computed_from_the_table() {
        assert_eq!(isoschizomers("MboI"), vec!["Sau3AI"]);
        // Mismo sitio pero otro corte: no son isoesquizómeros.
        assert!(!isoschizomers("BamHI").contains(&"MboI"));
    }

    #[test]
    fn an_enzyme_without_isoschizomers_shows_none() {
        assert!(isoschizomers("NotI").is_empty());
        assert!(isoschizomers("NoSuchEnzyme").is_empty());
    }

    #[test]
    fn isoschizomers_are_symmetric() {
        for e in ENZYMES.iter() {
            for o in isoschizomers(e.name) {
                assert!(isoschizomers(o).contains(&e.name), "{} / {o}", e.name);
            }
        }
    }

    fn find<'a>(d: &'a Digest, name: &str) -> Vec<&'a Site> {
        let en = &*ENZYMES;
        d.sites
            .iter()
            .filter(|s| en[s.enzyme].name == name)
            .collect()
    }

    #[test]
    fn all_notations_parse() {
        assert_eq!(ENZYMES.len(), TABLE.len());
    }

    #[test]
    fn caret_enzymes_are_palindromic() {
        for e in ENZYMES.iter() {
            if e.top + e.bottom == e.site.len() {
                assert!(e.palindromic(), "{} no es palindrómico", e.name);
            }
        }
    }

    #[test]
    fn sites_are_sorted_by_position() {
        let d = Digest::analyse(&fixtures::dna("t", &pseudo_random(5_000), true));
        assert!(d.sites.len() > 100);
        assert!(d.sites.is_sorted_by_key(|s| (s.top_cut, s.enzyme)));
    }

    /// Bases pseudoaleatorias (xorshift); de vez en cuando una ambigua IUPAC.
    fn pseudo_random(len: usize) -> String {
        let mut x = 0x2545_f491_4f6c_dd1du64;
        (0..len)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                let alphabet = if x.is_multiple_of(50) {
                    "RYSWKMN"
                } else {
                    "ACGT"
                };
                alphabet.as_bytes()[(x >> 8) as usize % alphabet.len()] as char
            })
            .collect()
    }

    /// Referencia: cada patrón contra cada posición.
    fn naive(residues: &str, circular: bool) -> Vec<(usize, usize, bool, usize, usize)> {
        let n = residues.len();
        let masks = masks_wrapped(residues, circular, MAX_SITE - 1);
        let mut out = Vec::new();
        for p in &PATTERNS.0 {
            let m = p.masks.len();
            if m > n {
                continue;
            }
            for start in 0..if circular { n } else { n - m + 1 } {
                if matches_pattern(&masks[start..start + m], &p.masks) {
                    let mut sites = Vec::new();
                    push_site(start, n, circular, p, &mut sites);
                    out.extend(
                        sites
                            .iter()
                            .map(|s| (s.enzyme, s.start, s.forward, s.top_cut, s.bottom_cut)),
                    );
                }
            }
        }
        out.sort_unstable();
        out
    }

    #[test]
    fn indexed_scan_matches_the_naive_scan() {
        for len in [1, 3, 4, 7, 40, 3_000] {
            let residues = pseudo_random(len);
            for circular in [false, true] {
                let d = Digest::analyse(&fixtures::dna("t", &residues, circular));
                let mut got: Vec<_> = d
                    .sites
                    .iter()
                    .map(|s| (s.enzyme, s.start, s.forward, s.top_cut, s.bottom_cut))
                    .collect();
                got.sort_unstable();
                assert_eq!(got, naive(&residues, circular), "len {len} {circular}");
            }
        }
    }

    #[test]
    #[ignore = "medición en release"]
    fn time_of_a_5_mb_digest() {
        let seq = fixtures::dna("t", &pseudo_random(5_000_000), true);
        for _ in 0..3 {
            let t = std::time::Instant::now();
            let d = Digest::analyse(&seq);
            println!("{} sites in {:?}", d.sites.len(), t.elapsed());
        }
    }

    #[test]
    fn ecori_cuts() {
        let d = Digest::analyse(&fixtures::dna("t", "AAGAATTCAA", false));
        let s = find(&d, "EcoRI");
        assert_eq!(s.len(), 1);
        assert_eq!((s[0].start, s[0].top_cut, s[0].bottom_cut), (2, 3, 7));
    }

    #[test]
    fn counts_two_sites() {
        let d = Digest::analyse(&fixtures::dna("t", "GAATTCAAGAATTC", false));
        assert_eq!(find(&d, "EcoRI").len(), 2);
    }

    #[test]
    fn type_iis_both_strands() {
        let f = Digest::analyse(&fixtures::dna("t", "GGTCTCAAAAAAAAAA", false));
        let s = find(&f, "BsaI");
        assert_eq!(s.len(), 1);
        assert!(s[0].forward);
        assert_eq!((s[0].start, s[0].top_cut, s[0].bottom_cut), (0, 7, 11));

        let r = Digest::analyse(&fixtures::dna("t", "TTTTTTTTTTGAGACC", false));
        let s = find(&r, "BsaI");
        assert_eq!(s.len(), 1);
        assert!(!s[0].forward);
        assert_eq!((s[0].start, s[0].top_cut, s[0].bottom_cut), (10, 5, 9));
    }

    #[test]
    fn circular_wraps_origin() {
        let c = Digest::analyse(&fixtures::dna("t", "AATTCAAAAG", true));
        let s = find(&c, "EcoRI");
        assert_eq!(s.len(), 1);
        assert_eq!((s[0].start, s[0].top_cut, s[0].bottom_cut), (9, 0, 4));

        let l = Digest::analyse(&fixtures::dna("t", "AATTCAAAAG", false));
        assert!(find(&l, "EcoRI").is_empty());
    }

    #[test]
    fn degenerate_and_ends() {
        let d = Digest::analyse(&fixtures::dna("t", "AAGTTAACAAGTCGACAA", false));
        assert_eq!(find(&d, "HincII").len(), 2);

        let en = &*ENZYMES;
        let ends = |n: &str| en.iter().find(|e| e.name == n).unwrap().ends();
        assert_eq!(ends("EcoRI"), "5' overhang (4)");
        assert_eq!(ends("PstI"), "3' overhang (4)");
        assert_eq!(ends("SmaI"), "blunt");
        assert_eq!(ends("FokI"), "5' overhang (4)");
    }

    /// Filas `(n/m)` de la tabla: (nombre, n, m).
    fn offset_rows() -> Vec<(&'static str, usize, usize)> {
        TABLE
            .iter()
            .filter_map(|&(name, nt)| {
                let (_, rest) = nt.split_once('(')?;
                let (a, b) = rest.strip_suffix(')')?.split_once('/')?;
                Some((name, a.parse().ok()?, b.parse().ok()?))
            })
            .collect()
    }

    #[test]
    fn type_iis_enzymes_are_detected_by_cut_offsets() {
        let rows = offset_rows();
        assert!(rows.len() >= 17);
        for e in ENZYMES.iter() {
            assert_eq!(
                e.type_iis(),
                rows.iter().any(|r| r.0 == e.name),
                "{}",
                e.name
            );
        }
    }

    #[test]
    fn type_iis_cut_offsets_match_the_notation() {
        for (name, n, m) in offset_rows() {
            let e = ENZYMES.iter().find(|e| e.name == name).unwrap();
            let site = e.site.replace('R', "A");
            let len = site.len();
            // Sitio directo en 4: cortes aguas abajo.
            let f = format!("TTTT{site}{}", "A".repeat(40));
            let d = Digest::analyse(&fixtures::dna("t", &f, false));
            let s = find(&d, name);
            assert_eq!(s.len(), 1, "{name}");
            assert!(s[0].forward);
            assert_eq!(
                (s[0].start, s[0].top_cut, s[0].bottom_cut),
                (4, 4 + len + n, 4 + len + m),
                "{name}"
            );
            // Sitio inverso: cortes aguas arriba, par espejo.
            let r = format!("{}{}TTTT", "A".repeat(40), revcomp(&site));
            let d = Digest::analyse(&fixtures::dna("t", &r, false));
            let s = find(&d, name);
            assert_eq!(s.len(), 1, "{name}");
            assert!(!s[0].forward);
            assert_eq!((s[0].top_cut, s[0].bottom_cut), (40 - m, 40 - n), "{name}");
        }
    }

    #[test]
    fn enzymes_are_sorted_alphabetically() {
        let order = alphabetical_enzyme_indices();

        for pair in order.windows(2) {
            let first = ENZYMES[pair[0]].name.to_ascii_lowercase();

            let second = ENZYMES[pair[1]].name.to_ascii_lowercase();

            assert!(first <= second);
        }
    }

    #[test]
    fn sorted_indices_cover_original_catalog() {
        let mut indices = alphabetical_enzyme_indices();

        indices.sort_unstable();

        let expected: Vec<usize> = (0..ENZYMES.len()).collect();

        assert_eq!(indices, expected,);
    }

    #[test]
    fn empty_search_keeps_every_enzyme_in_order() {
        let order = alphabetical_enzyme_indices();

        assert_eq!(filtered_enzyme_indices(&order, "",), order,);
    }

    #[test]
    fn search_ignores_case_and_surrounding_spaces() {
        let order = alphabetical_enzyme_indices();

        let index = order[0];

        let name = ENZYMES[index].name;

        let lowercase = name.to_ascii_lowercase();

        let uppercase = format!("  {}  ", name.to_ascii_uppercase(),);

        assert!(filtered_enzyme_indices(&order, &lowercase).contains(&index));
        assert!(filtered_enzyme_indices(&order, &uppercase).contains(&index));
    }

    #[test]
    fn search_preserves_original_indices() {
        let order = alphabetical_enzyme_indices();

        let index = order[0];

        let name = ENZYMES[index].name;

        let filtered = filtered_enzyme_indices(&order, name);

        assert!(filtered.contains(&index));
    }

    #[test]
    fn unmatched_search_returns_no_results() {
        let order = alphabetical_enzyme_indices();

        assert!(filtered_enzyme_indices(&order, "__no_such_enzyme__",).is_empty());
    }

    #[test]
    fn a_cut_at_zero_is_shown_at_the_end() {
        assert_eq!(display_cut(0, 30), 30);
        assert_eq!(display_cut(7, 30), 7);
        assert_eq!(cut_label("EcoRI", 0, 30), "EcoRI (30)");
    }
}
