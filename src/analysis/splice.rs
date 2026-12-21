//! Alineamiento reducido de un cDNA contra un genómico con intrones: semillas
//! exactas de 12 nt, cadena colineal, extensión sin huecos y ajuste de las
//! uniones a GT..AG.

use std::fmt;

use crate::analysis::iupac;
use crate::model::Strand;

const K: usize = 12;
const MAX_OCCURRENCES: usize = 32;
const MAX_GENOMIC: usize = 2_000_000;
const MAX_CDNA: usize = 200_000;
// shortcut: `chain` es O(n²) en el nº de tramos (tope MAX_SEGMENTS), un cDNA enorme o repetitivo puede tardar; pasar a un índice/estructura por diagonales si hace falta.
// shortcut: intrones de hasta 100 kb, mejorar si se alinea un gen con intrones mayores.
const MAX_INTRON: usize = 100_000;
const MAX_SHIFT: usize = 8;
// shortcut: exones de menos de 20 pb se descartan (en un genómico grande, 12-meros casuales se encadenan como exones falsos); un microexón real se pierde, bajar el mínimo o puntuar por significación si hace falta.
const MIN_EXON: usize = 20;
const MAX_SEGMENTS: usize = 20_000;

/// Tramo sin huecos del cDNA sobre el genómico (semiabierto, base 0).
/// `cdna_start` se mide en el cDNA ya orientado: el complemento inverso si la hebra es `Reverse`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Exon {
    pub cdna_start: usize,
    pub genomic_start: usize,
    pub len: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SplicedAlignment {
    /// En orden creciente del genómico.
    pub exons: Vec<Exon>,
    pub strand: Strand,
    pub identity: f32,
    /// Bases del cDNA alineadas.
    pub covered: usize,
    pub canonical_junctions: usize,
    pub junctions: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SpliceError {
    Empty,
    TooLong,
    CdnaTooLong,
    NoSeeds,
}

impl fmt::Display for SpliceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let s = match self {
            Self::Empty => tr!(
                "Both sequences must have residues.",
                "Las dos secuencias deben tener residuos."
            )
            .to_owned(),
            Self::TooLong => trf!(
                "The genomic sequence is longer than {} bp.",
                "La secuencia genómica supera {} pb.",
                MAX_GENOMIC
            ),
            Self::CdnaTooLong => trf!(
                "The cDNA is longer than {} bp.",
                "El cDNA supera {} pb.",
                MAX_CDNA
            ),
            Self::NoSeeds => tr!(
                "No shared 12-mer was found: the cDNA does not match this sequence.",
                "No hay ningún 12-mero compartido: el cDNA no coincide con esta secuencia."
            )
            .to_owned(),
        };
        f.write_str(&s)
    }
}

#[derive(Clone, Copy, Debug)]
struct Seg {
    c: usize,
    g: usize,
    len: usize,
}

/// Acierto: bases iguales y de ACGT (N contra N no cuenta).
fn same(a: u8, b: u8) -> bool {
    a == b && code(a).is_some()
}

fn code(base: u8) -> Option<u32> {
    match base {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// (código del 12-mero, posición) ordenado, sin los 12-meros demasiado repetidos.
fn index(genomic: &[u8]) -> Vec<(u32, u32)> {
    let mut all: Vec<(u32, u32)> = kmers(genomic)
        .into_iter()
        .map(|(pos, code)| (code, pos as u32))
        .collect();
    all.sort_unstable();
    let mut out = Vec::with_capacity(all.len());
    for group in all.chunk_by(|a, b| a.0 == b.0) {
        if group.len() <= MAX_OCCURRENCES {
            out.extend_from_slice(group);
        }
    }
    out
}

fn kmers(s: &[u8]) -> Vec<(usize, u32)> {
    let mask = (1u32 << (2 * K)) - 1;
    let (mut acc, mut valid) = (0u32, 0usize);
    let mut out = Vec::new();
    for (i, &b) in s.iter().enumerate() {
        match code(b) {
            Some(c) => {
                acc = ((acc << 2) | c) & mask;
                valid += 1;
                if valid >= K {
                    out.push((i + 1 - K, acc));
                }
            }
            None => valid = 0,
        }
    }
    out
}

/// Coincidencias exactas maximales: semillas consecutivas de una misma diagonal se unen.
fn segments(cdna: &[u8], index: &[(u32, u32)]) -> Vec<Seg> {
    let mut segs: Vec<Seg> = Vec::new();
    let mut open: std::collections::HashMap<isize, usize> = Default::default();
    for (i, code) in kmers(cdna) {
        let first = index.partition_point(|e| e.0 < code);
        for &(_, g) in index[first..].iter().take_while(|e| e.0 == code) {
            let g = g as usize;
            let diag = g as isize - i as isize;
            match open.get(&diag) {
                Some(&k) if segs[k].c + segs[k].len == i + K - 1 => segs[k].len += 1,
                _ => {
                    open.insert(diag, segs.len());
                    segs.push(Seg { c: i, g, len: K });
                }
            }
        }
    }
    if segs.len() > MAX_SEGMENTS {
        // shortcut: se descartan los tramos más cortos si hay más de 20 000, mejorar con un filtro por diagonal.
        segs.sort_by_key(|s| std::cmp::Reverse(s.len));
        segs.truncate(MAX_SEGMENTS);
    }
    segs
}

/// Ganancia de bases del cDNA al encadenar `c` tras `p` (`None` si no son colineales).
fn gain(p: &Seg, c: &Seg) -> Option<usize> {
    let (pce, pge) = (p.c + p.len, p.g + p.len);
    if c.c + c.len <= pce || c.g + c.len <= pge || c.g > pge + MAX_INTRON {
        return None;
    }
    let shift = pce.saturating_sub(c.c).max(pge.saturating_sub(c.g));
    Some(c.len - shift)
}

/// Cadena colineal que más bases cubre; el inicio de cada tramo se recorta contra el anterior.
fn chain(mut segs: Vec<Seg>) -> Vec<Seg> {
    segs.sort_by_key(|s| (s.c, s.g));
    let n = segs.len();
    let mut score = vec![0usize; n];
    let mut prev = vec![usize::MAX; n];
    for j in 0..n {
        score[j] = segs[j].len;
        for i in 0..j {
            if let Some(g) = gain(&segs[i], &segs[j])
                && score[i] + g > score[j]
            {
                score[j] = score[i] + g;
                prev[j] = i;
            }
        }
    }
    let Some(mut at) = (0..n).max_by_key(|&j| (score[j], std::cmp::Reverse(j))) else {
        return Vec::new();
    };
    let mut order = vec![at];
    while prev[at] != usize::MAX {
        at = prev[at];
        order.push(at);
    }
    let mut out: Vec<Seg> = Vec::new();
    for &k in order.iter().rev() {
        let mut s = segs[k];
        if let Some(p) = out.last() {
            let shift = (p.c + p.len)
                .saturating_sub(s.c)
                .max((p.g + p.len).saturating_sub(s.g));
            s = Seg {
                c: s.c + shift,
                g: s.g + shift,
                len: s.len - shift,
            };
        }
        out.push(s);
    }
    out
}

fn mismatches(cdna: &[u8], genomic: &[u8], c: usize, g: usize, len: usize) -> usize {
    (0..len)
        .filter(|&k| !same(cdna[c + k], genomic[g + k]))
        .count()
}

/// Une tramos de la misma diagonal si el hueco entre ellos tiene ≤10 % de desajustes.
fn merge_same_diagonal(pieces: Vec<Seg>, cdna: &[u8], genomic: &[u8]) -> Vec<Seg> {
    let mut out: Vec<Seg> = Vec::new();
    for s in pieces {
        if let Some(p) = out.last_mut()
            && p.g as isize - p.c as isize == s.g as isize - s.c as isize
        {
            let total = s.c + s.len - p.c;
            let gap = s.c - (p.c + p.len);
            if mismatches(cdna, genomic, p.c + p.len, p.g + p.len, gap) * 10 <= total {
                p.len = total;
                continue;
            }
        }
        out.push(s);
    }
    out
}

/// Cuántas bases se extienden mientras puntúe (+1 acierto, −4 fallo) con ≤10 % de fallos.
fn extend(base: usize, max: usize, at: impl Fn(usize) -> (u8, u8)) -> usize {
    let (mut score, mut best, mut best_k, mut miss) = (0i32, 0i32, 0usize, 0usize);
    for k in 0..max {
        let (a, b) = at(k);
        if same(a, b) {
            score += 1;
            if score > best && miss * 10 <= base + k + 1 {
                (best, best_k) = (score, k + 1);
            }
        } else {
            score -= 4;
            miss += 1;
        }
        if score < best - 8 {
            break;
        }
    }
    best_k
}

fn extend_pieces(pieces: &mut [Seg], cdna: &[u8], genomic: &[u8]) {
    for k in 0..pieces.len() {
        let (lc, lg) = if k == 0 {
            (0, 0)
        } else {
            (
                pieces[k - 1].c + pieces[k - 1].len,
                pieces[k - 1].g + pieces[k - 1].len,
            )
        };
        let (rc, rg) = pieces
            .get(k + 1)
            .map_or((cdna.len(), genomic.len()), |n| (n.c, n.g));
        let s = pieces[k];
        let left = extend(s.len, (s.c - lc).min(s.g - lg), |i| {
            (cdna[s.c - 1 - i], genomic[s.g - 1 - i])
        });
        let right = extend(
            s.len + left,
            (rc - s.c - s.len).min(rg - s.g - s.len),
            |i| (cdna[s.c + s.len + i], genomic[s.g + s.len + i]),
        );
        pieces[k] = Seg {
            c: s.c - left,
            g: s.g - left,
            len: s.len + left + right,
        };
    }
}

fn canonical(genomic: &[u8], from: usize, to: usize, reverse: bool) -> bool {
    let (head, tail): (&[u8], &[u8]) = if reverse {
        (b"CT", b"AC")
    } else {
        (b"GT", b"AG")
    };
    to >= from + 4 && &genomic[from..from + 2] == head && &genomic[to - 2..to] == tail
}

/// Mueve el límite exón-intrón `s` bases (con signo) si las bases que cambian de lado coinciden.
fn shift_ok(e: &(Exon, Exon), s: isize, cdna: &[u8], genomic: &[u8]) -> bool {
    let (p, c) = e;
    let (pend, ci) = (p.genomic_start + p.len, c.cdna_start);
    if s > 0 {
        let s = s as usize;
        s < c.len && (0..s).all(|k| same(cdna[ci + k], genomic[pend + k]))
    } else {
        let m = (-s) as usize;
        m < p.len
            && c.genomic_start >= m
            && (0..m).all(|k| same(cdna[ci - 1 - k], genomic[c.genomic_start - 1 - k]))
    }
}

fn align_oriented(cdna: &[u8], genomic: &[u8], index: &[(u32, u32)], reverse: bool) -> Vec<Exon> {
    let mut pieces = chain(segments(cdna, index));
    if pieces.is_empty() {
        return Vec::new();
    }
    pieces = merge_same_diagonal(pieces, cdna, genomic);
    extend_pieces(&mut pieces, cdna, genomic);
    let mut exons: Vec<Exon> = Vec::new();
    for s in pieces {
        match exons.last_mut() {
            Some(p) if p.cdna_start + p.len == s.c && p.genomic_start + p.len == s.g => {
                p.len += s.len
            }
            _ => exons.push(Exon {
                cdna_start: s.c,
                genomic_start: s.g,
                len: s.len,
            }),
        }
    }
    for k in 1..exons.len() {
        let (p, c) = (exons[k - 1], exons[k]);
        if p.cdna_start + p.len != c.cdna_start
            || canonical(genomic, p.genomic_start + p.len, c.genomic_start, reverse)
        {
            continue;
        }
        let candidates = (1..=MAX_SHIFT as isize).flat_map(|d| [d, -d]);
        for s in candidates {
            if !shift_ok(&(p, c), s, cdna, genomic) {
                continue;
            }
            let (a, b) = (
                (p.genomic_start + p.len).wrapping_add_signed(s),
                c.genomic_start.wrapping_add_signed(s),
            );
            if canonical(genomic, a, b, reverse) {
                exons[k - 1].len = p.len.wrapping_add_signed(s);
                exons[k] = Exon {
                    cdna_start: c.cdna_start.wrapping_add_signed(s),
                    genomic_start: b,
                    len: c.len.wrapping_add_signed(-s),
                };
                break;
            }
        }
    }
    exons
}

fn covered(exons: &[Exon]) -> usize {
    exons.iter().map(|e| e.len).sum()
}

/// Alinea `cdna` (sentido del transcrito) contra `genomic`, que puede tener varios intrones.
/// shortcut: genómico circular y exones que cruzan el origen no se contemplan (el genómico se trata como lineal), mejorar duplicando el genómico o alineando en módulo n.
/// shortcut: sin huecos dentro de un exón (un indel lo parte en dos), genómico ≤ 2 Mb y sin puntuación estadística, mejorar con un alineador con huecos.
pub fn align_cdna(cdna: &str, genomic: &str) -> Result<SplicedAlignment, SpliceError> {
    let norm = |s: &str| iupac::strip_whitespace_upper(s).replace('U', "T");
    let (cdna, genomic) = (norm(cdna), norm(genomic));
    if cdna.is_empty() || genomic.is_empty() {
        return Err(SpliceError::Empty);
    }
    if genomic.len() > MAX_GENOMIC {
        return Err(SpliceError::TooLong);
    }
    if cdna.len() > MAX_CDNA {
        return Err(SpliceError::CdnaTooLong);
    }
    let genomic = genomic.as_bytes();
    let index = index(genomic);
    let reversed = iupac::reverse_complement(&cdna, false);
    let forward = align_oriented(cdna.as_bytes(), genomic, &index, false);
    let backward = align_oriented(reversed.as_bytes(), genomic, &index, true);
    let (exons, strand, oriented) = if covered(&backward) > covered(&forward) {
        (backward, Strand::Reverse, reversed.as_bytes())
    } else {
        (forward, Strand::Forward, cdna.as_bytes())
    };
    let exons = if exons.iter().any(|e| e.len >= MIN_EXON) {
        exons.into_iter().filter(|e| e.len >= MIN_EXON).collect()
    } else {
        exons
    };
    if exons.is_empty() {
        return Err(SpliceError::NoSeeds);
    }
    let covered = covered(&exons);
    let matches: usize = exons
        .iter()
        .map(|e| e.len - mismatches(oriented, genomic, e.cdna_start, e.genomic_start, e.len))
        .sum();
    let reverse = strand == Strand::Reverse;
    let canonical_junctions = exons
        .windows(2)
        .filter(|w| {
            canonical(
                genomic,
                w[0].genomic_start + w[0].len,
                w[1].genomic_start,
                reverse,
            )
        })
        .count();
    Ok(SplicedAlignment {
        junctions: exons.len() - 1,
        exons,
        strand,
        identity: matches as f32 / covered as f32,
        covered,
        canonical_junctions,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn base(&mut self) -> char {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            ['A', 'C', 'G', 'T'][(self.0 >> 32) as usize % 4]
        }
        fn seq(&mut self, n: usize) -> String {
            (0..n).map(|_| self.base()).collect()
        }
    }

    /// Genómico con flancos, exones aleatorios e intrones GT..AG; devuelve también el cDNA y los exones esperados.
    fn gene(seed: u64, exon_lens: &[usize], intron_lens: &[usize]) -> (String, String, Vec<Exon>) {
        let mut rng = Rng(seed);
        let mut genomic = rng.seq(100);
        let (mut cdna, mut exons) = (String::new(), Vec::new());
        for (i, &len) in exon_lens.iter().enumerate() {
            let exon = rng.seq(len);
            exons.push(Exon {
                cdna_start: cdna.len(),
                genomic_start: genomic.len(),
                len,
            });
            genomic.push_str(&exon);
            cdna.push_str(&exon);
            if let Some(&n) = intron_lens.get(i) {
                genomic.push_str(&format!("GT{}AG", rng.seq(n - 4)));
            }
        }
        genomic.push_str(&rng.seq(100));
        (genomic, cdna, exons)
    }

    #[test]
    fn a_three_exon_cdna_is_recovered_from_a_genomic_with_introns() {
        let (genomic, cdna, exons) = gene(7, &[180, 220, 150], &[80, 300]);
        let a = align_cdna(&cdna, &genomic).unwrap();
        assert_eq!(a.strand, Strand::Forward);
        assert_eq!(a.exons, exons);
        assert_eq!((a.junctions, a.canonical_junctions), (2, 2));
        assert_eq!(a.covered, 550);
        assert!((a.identity - 1.0).abs() < 1e-6);
    }

    #[test]
    fn a_reverse_complemented_cdna_is_aligned_on_the_reverse_strand() {
        // gen en la hebra inferior: el genómico es el complemento inverso y los intrones salen CT..AC
        let (genomic, cdna, exons) = gene(11, &[180, 220, 150], &[80, 300]);
        let bottom = iupac::revcomp(&genomic);
        let a = align_cdna(&cdna, &bottom).unwrap();
        assert_eq!(a.strand, Strand::Reverse);
        assert_eq!(a.exons.len(), 3);
        assert_eq!(a.canonical_junctions, 2);
        let n = genomic.len();
        let mirrored: Vec<usize> = exons
            .iter()
            .rev()
            .map(|e| n - e.genomic_start - e.len)
            .collect();
        assert_eq!(
            a.exons.iter().map(|e| e.genomic_start).collect::<Vec<_>>(),
            mirrored
        );
    }

    #[test]
    fn a_junction_is_shifted_to_the_canonical_boundary() {
        // el segundo exón empieza por GT: el límite exacto cae 2 bases dentro del intrón
        let mut rng = Rng(23);
        let e1 = format!("{}C", rng.seq(150));
        let e2 = format!("GT{}", rng.seq(160));
        let genomic = format!("{}{e1}GT{}AG{e2}{}", rng.seq(60), rng.seq(100), rng.seq(60));
        let a = align_cdna(&format!("{e1}{e2}"), &genomic).unwrap();
        assert_eq!(a.exons.len(), 2);
        assert_eq!(a.exons[0].genomic_start + a.exons[0].len, 60 + e1.len());
        assert_eq!(a.exons[1].genomic_start, 60 + e1.len() + 2 + 100 + 2);
        assert_eq!(a.canonical_junctions, 1);
    }

    #[test]
    fn an_unrelated_cdna_gives_no_seeds() {
        let genomic = "ACGTGCA".repeat(100);
        assert_eq!(
            align_cdna(&"T".repeat(40), &genomic),
            Err(SpliceError::NoSeeds)
        );
    }

    #[test]
    fn a_cdna_with_a_substitution_keeps_its_exon() {
        let (genomic, cdna, exons) = gene(31, &[200, 160], &[90]);
        let mut bytes = cdna.into_bytes();
        bytes[100] = if bytes[100] == b'A' { b'C' } else { b'A' };
        let a = align_cdna(std::str::from_utf8(&bytes).unwrap(), &genomic).unwrap();
        assert_eq!(a.exons, exons);
        assert!(a.identity < 1.0 && a.identity > 0.99);
    }

    #[test]
    fn non_acgt_bases_never_count_as_matches() {
        assert_eq!(mismatches(b"NNNN", b"NNNN", 0, 0, 4), 4);
        assert_eq!(extend(12, 5, |_| (b'N', b'N')), 0);
        assert_eq!(extend(12, 5, |_| (b'A', b'A')), 5);
    }

    #[test]
    fn an_oversized_cdna_is_rejected() {
        assert_eq!(
            align_cdna(&"A".repeat(MAX_CDNA + 1), "ACGT"),
            Err(SpliceError::CdnaTooLong)
        );
    }

    #[test]
    fn an_intron_longer_than_the_limit_is_not_spanned() {
        let (genomic, cdna, _) = gene(41, &[200, 150], &[MAX_INTRON + 200]);
        let a = align_cdna(&cdna, &genomic).unwrap();
        assert_eq!(a.exons.len(), 1, "{:?}", a.exons);
        assert_eq!(a.exons[0].len, 200);
    }

    #[test]
    fn an_unaligned_stretch_between_exons_stays_a_gap_in_the_cdna() {
        let (genomic, cdna, _) = gene(53, &[200, 160], &[90]);
        let junk = Rng(99).seq(60);
        let cdna = format!("{}{junk}{}", &cdna[..200], &cdna[200..]);
        let a = align_cdna(&cdna, &genomic).unwrap();
        assert_eq!(a.exons.len(), 2);
        let gap = a.exons[1].cdna_start - (a.exons[0].cdna_start + a.exons[0].len);
        assert!(gap >= 40, "gap {gap}");
        assert!(a.covered <= 360 + 4);
    }

    #[test]
    fn empty_input_is_rejected() {
        assert_eq!(align_cdna("", "ACGT"), Err(SpliceError::Empty));
        assert_eq!(align_cdna(" \n", "ACGT"), Err(SpliceError::Empty));
        assert_eq!(align_cdna("ACGT", ""), Err(SpliceError::Empty));
    }

    #[test]
    #[ignore = "medición de tiempo: cargo test -j2 --release splice_timing -- --ignored --nocapture"]
    fn splice_timing() {
        let (genomic, cdna, exons) = gene(5, &[250; 8], &[7000; 7]);
        assert!(genomic.len() > 50_000);
        let t = std::time::Instant::now();
        let a = align_cdna(&cdna, &genomic).unwrap();
        println!(
            "{} pb genómico, {} pb cDNA: {:?}",
            genomic.len(),
            cdna.len(),
            t.elapsed()
        );
        assert_eq!(a.exons, exons);
    }
}
