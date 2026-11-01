use crate::model::{SeqKind, Sequence, Topology};
use std::cmp::Ordering;
use std::sync::LazyLock;

const MAX_SITE: usize = 32;

/// Notación NEB: "G^AATTC" (palindrómica, corte en hebra superior)
/// o "GGATG(9/13)" (Tipo IIS: cortes a 9 y 13 nt tras el sitio).
const TABLE: &[(&str, &str)] = &[
    ("EcoRI", "G^AATTC"), ("BamHI", "G^GATCC"), ("HindIII", "A^AGCTT"),
    ("XbaI", "T^CTAGA"), ("SalI", "G^TCGAC"), ("PstI", "CTGCA^G"),
    ("SphI", "GCATG^C"), ("KpnI", "GGTAC^C"), ("SacI", "GAGCT^C"),
    ("SmaI", "CCC^GGG"), ("XmaI", "C^CCGGG"), ("NotI", "GC^GGCCGC"),
    ("XhoI", "C^TCGAG"), ("NcoI", "C^CATGG"), ("NdeI", "CA^TATG"),
    ("NheI", "G^CTAGC"), ("SpeI", "A^CTAGT"), ("EcoRV", "GAT^ATC"),
    ("ClaI", "AT^CGAT"), ("BglII", "A^GATCT"), ("ApaI", "GGGCC^C"),
    ("AscI", "GG^CGCGCC"), ("PacI", "TTAAT^TAA"), ("SwaI", "ATTT^AAAT"),
    ("PmeI", "GTTT^AAAC"), ("SbfI", "CCTGCA^GG"), ("AvrII", "C^CTAGG"),
    ("MluI", "A^CGCGT"), ("BsrGI", "T^GTACA"), ("BspEI", "T^CCGGA"),
    ("AgeI", "A^CCGGT"), ("NaeI", "GCC^GGC"), ("NarI", "GG^CGCC"),
    ("KasI", "G^GCGCC"), ("BstBI", "TT^CGAA"), ("HpaI", "GTT^AAC"),
    ("StuI", "AGG^CCT"), ("ScaI", "AGT^ACT"), ("PvuI", "CGAT^CG"),
    ("PvuII", "CAG^CTG"), ("SnaBI", "TAC^GTA"), ("NruI", "TCG^CGA"),
    ("EagI", "C^GGCCG"), ("BsiWI", "C^GTACG"), ("AflII", "C^TTAAG"),
    ("DraI", "TTT^AAA"), ("BspHI", "T^CATGA"), ("AatII", "GACGT^C"),
    ("ApaLI", "G^TGCAC"), ("BclI", "T^GATCA"), ("PspOMI", "G^GGCCC"),
    ("SacII", "CCGC^GG"), ("RsrII", "CG^GWCCG"), ("SgrAI", "CR^CCGGYG"),
    ("BsrFI", "R^CCGGY"), ("BsaAI", "YAC^GTR"), ("HincII", "GTY^RAC"),
    ("AccI", "GT^MKAC"), ("AvaI", "C^YCGRG"), ("BanI", "G^GYRCC"),
    ("BanII", "GRGCY^C"), ("HaeII", "RGCGC^Y"), ("BsaHI", "GR^CGYC"),
    ("XmnI", "GAANN^NNTTC"), ("SfiI", "GGCCNNNN^NGGCC"),
    ("BglI", "GCCNNNN^NGGC"), ("AlwNI", "CAGNNN^CTG"),
    ("EcoNI", "CCTNN^NNNAGG"), ("BstXI", "CCANNNNN^NTGG"),
    ("AluI", "AG^CT"), ("HaeIII", "GG^CC"), ("HhaI", "GCG^C"),
    ("HpaII", "C^CGG"), ("MspI", "C^CGG"), ("MboI", "^GATC"),
    ("Sau3AI", "^GATC"), ("TaqI", "T^CGA"), ("RsaI", "GT^AC"),
    ("NlaIII", "CATG^"), ("BfaI", "C^TAG"), ("MseI", "T^TAA"),
    ("HinfI", "G^ANTC"), ("DdeI", "C^TNAG"), ("Sau96I", "G^GNCC"),
    ("ScrFI", "CC^NGG"), ("BstNI", "CC^WGG"), ("NciI", "CC^SGG"),
    // Tipo IIS
    ("FokI", "GGATG(9/13)"), ("BsaI", "GGTCTC(1/5)"), ("BbsI", "GAAGAC(2/6)"),
    ("BsmBI", "CGTCTC(1/5)"), ("SapI", "GCTCTTC(1/4)"), ("EarI", "CTCTTC(1/4)"),
    ("BsmAI", "GTCTC(1/5)"), ("PleI", "GAGTC(4/5)"), ("MboII", "GAAGA(8/7)"),
    ("BbvI", "GCAGC(8/12)"), ("BfuAI", "ACCTGC(4/8)"), ("PaqCI", "CACCTGC(4/8)"),
    ("BpmI", "CTGGAG(16/14)"), ("MmeI", "TCCRAC(20/18)"), ("HgaI", "GACGC(5/10)"),
    ("BtsI", "GCAGTG(2/0)"), ("BsrDI", "GCAATG(2/0)"),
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
        Some(Self { name, site, top, bottom, rc })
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
            Ordering::Equal => "blunt".to_owned(),
            Ordering::Greater => format!("5' overhang ({d})"),
            Ordering::Less => format!("3' overhang ({})", -d),
        }
    }
}

pub static ENZYMES: LazyLock<Vec<Enzyme>> =
    LazyLock::new(|| TABLE.iter().filter_map(|&(n, s)| Enzyme::parse(n, s)).collect());

/// Máscara de bits A=1, C=2, G=4, T/U=8 (códigos IUPAC).
pub fn mask(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' | b'U' => 8,
        b'R' => 5,
        b'Y' => 10,
        b'S' => 6,
        b'W' => 9,
        b'K' => 12,
        b'M' => 3,
        b'B' => 14,
        b'D' => 13,
        b'H' => 11,
        b'V' => 7,
        b'N' => 15,
        _ => 0,
    }
}

fn complement_iupac(c: char) -> char {
    match c {
        'A' => 'T',
        'T' | 'U' => 'A',
        'C' => 'G',
        'G' => 'C',
        'R' => 'Y',
        'Y' => 'R',
        'K' => 'M',
        'M' => 'K',
        'B' => 'V',
        'V' => 'B',
        'D' => 'H',
        'H' => 'D',
        c => c,
    }
}

pub fn revcomp(s: &str) -> String {
    s.chars().rev().map(complement_iupac).collect()
}

/// Posiciones de corte como límites entre bases: c = corte entre la base c-1 y la c (base 0).
/// En 1-based equivale a "corta tras la base c".
pub struct Site {
    pub enzyme: usize,
    pub start: usize,
    pub len: usize,
    pub forward: bool,
    pub top_cut: usize,
    pub bottom_cut: usize,
}

#[derive(Default)]
pub struct Digest {
    pub sites: Vec<Site>,
    pub counts: Vec<usize>, // por índice de enzima
}

impl Digest {
    pub fn analyse(seq: &Sequence) -> Digest {
        let enzymes = &*ENZYMES;
        let mut d = Digest {
            sites: Vec::new(),
            counts: vec![0; enzymes.len()],
        };
        if seq.kind == SeqKind::Protein || seq.is_empty() {
            return d;
        }

        let n = seq.len();
        let circular = seq.topology == Topology::Circular;
        let mut masks: Vec<u8> = seq.residues.bytes().map(mask).collect();
        if circular {
            let extra = (MAX_SITE - 1).min(n);
            masks.extend_from_within(..extra);
        }

        for (idx, e) in enzymes.iter().enumerate() {
            let m = e.site.len();
            if m > n {
                continue;
            }
            let limit = if circular { n } else { n - m + 1 };
            scan(&masks, limit, n, circular, idx, e, true, &mut d.sites);
            if !e.palindromic() {
                scan(&masks, limit, n, circular, idx, e, false, &mut d.sites);
            }
        }

        for s in &d.sites {
            d.counts[s.enzyme] += 1;
        }
        d
    }
}

#[allow(clippy::too_many_arguments)]
fn scan(
    masks: &[u8],
    limit: usize,
    n: usize,
    circular: bool,
    idx: usize,
    e: &Enzyme,
    forward: bool,
    out: &mut Vec<Site>,
) {
    let pattern = if forward { &e.site } else { &e.rc };
    let pm: Vec<u8> = pattern.bytes().map(mask).collect();
    let m = pm.len();

    for start in 0..limit {
        let window = &masks[start..start + m];
        // La base de la secuencia debe ser compatible (subconjunto) con el patrón.
        if !pm.iter().zip(window).all(|(&p, &b)| b != 0 && b & !p == 0) {
            continue;
        }

        let (tc, bc) = if forward {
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
            continue; // el corte cae fuera de una secuencia lineal
        };

        out.push(Site {
            enzyme: idx,
            start,
            len: m,
            forward,
            top_cut: tc as usize,
            bottom_cut: bc as usize,
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn seq(residues: &str, circular: bool) -> Sequence {
        let mut s = Sequence::new_empty(SeqKind::Dna);
        s.residues = residues.to_owned();
        s.topology = if circular { Topology::Circular } else { Topology::Linear };
        s
    }

    fn find<'a>(d: &'a Digest, name: &str) -> Vec<&'a Site> {
        let en = &*ENZYMES;
        d.sites.iter().filter(|s| en[s.enzyme].name == name).collect()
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
    fn ecori_cuts() {
        let d = Digest::analyse(&seq("AAGAATTCAA", false));
        let s = find(&d, "EcoRI");
        assert_eq!(s.len(), 1);
        assert_eq!((s[0].start, s[0].top_cut, s[0].bottom_cut), (2, 3, 7));
    }

    #[test]
    fn counts_two_sites() {
        let d = Digest::analyse(&seq("GAATTCAAGAATTC", false));
        assert_eq!(find(&d, "EcoRI").len(), 2);
    }

    #[test]
    fn type_iis_both_strands() {
        let f = Digest::analyse(&seq("GGTCTCAAAAAAAAAA", false));
        let s = find(&f, "BsaI");
        assert_eq!(s.len(), 1);
        assert!(s[0].forward);
        assert_eq!((s[0].start, s[0].top_cut, s[0].bottom_cut), (0, 7, 11));

        let r = Digest::analyse(&seq("TTTTTTTTTTGAGACC", false));
        let s = find(&r, "BsaI");
        assert_eq!(s.len(), 1);
        assert!(!s[0].forward);
        assert_eq!((s[0].start, s[0].top_cut, s[0].bottom_cut), (10, 5, 9));
    }

    #[test]
    fn circular_wraps_origin() {
        let c = Digest::analyse(&seq("AATTCAAAAG", true));
        let s = find(&c, "EcoRI");
        assert_eq!(s.len(), 1);
        assert_eq!((s[0].start, s[0].top_cut, s[0].bottom_cut), (9, 0, 4));

        let l = Digest::analyse(&seq("AATTCAAAAG", false));
        assert!(find(&l, "EcoRI").is_empty());
    }

    #[test]
    fn degenerate_and_ends() {
        let d = Digest::analyse(&seq("AAGTTAACAAGTCGACAA", false));
        assert_eq!(find(&d, "HincII").len(), 2);

        let en = &*ENZYMES;
        let ends = |n: &str| en.iter().find(|e| e.name == n).unwrap().ends();
        assert_eq!(ends("EcoRI"), "5' overhang (4)");
        assert_eq!(ends("PstI"), "3' overhang (4)");
        assert_eq!(ends("SmaI"), "blunt");
        assert_eq!(ends("FokI"), "5' overhang (4)");
    }
}