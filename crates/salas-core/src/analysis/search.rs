use crate::analysis::anneal::{MatchOptions, find_matches};
use crate::analysis::iupac::revcomp;
use crate::analysis::iupac::{mask, masks_wrapped, matches_pattern, strip_whitespace_upper};
use crate::analysis::restriction::{Digest, ENZYMES};
use crate::model::primer::Primer;
use crate::model::{SeqKind, Sequence, Strand, Topology};

#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub enum Mode {
    #[default]
    Sequence,
    Enzyme,
    Feature,
    Primer,
}

pub struct Hit {
    pub start: usize,
    pub len: usize,
    pub forward: bool,
}

#[derive(Default)]
pub struct SearchState {
    pub open: bool,
    pub focus: bool,
    pub mode: Mode,
    pub query: String,
    pub hits: Vec<Hit>,
    pub current: Option<usize>,
    /// Hay que recalcular los resultados (cambió la consulta o la secuencia).
    pub dirty: bool,
    /// Tras recalcular, saltar al primer resultado (solo cuando cambia la consulta).
    pub jump: bool,
    /// Tramos a resaltar (los que cruzan el origen se parten en dos), ordenados por inicio.
    pub segs: Vec<(usize, usize)>,
    pub max_seg: usize,
}

impl SearchState {
    pub fn refresh(&mut self, seq: &Sequence, digest: &Digest, primers: &[Primer], from: usize) {
        self.hits = match self.mode {
            Mode::Sequence => find_sequence(seq, &self.query),
            Mode::Enzyme => find_enzymes(digest, &self.query),
            Mode::Feature => find_features(seq, &self.query),
            Mode::Primer => find_primers(seq, primers, &self.query),
        };
        self.current = if self.hits.is_empty() {
            None
        } else {
            Some(self.hits.iter().position(|h| h.start >= from).unwrap_or(0))
        };
        let n = seq.len();
        let mut segs: Vec<(usize, usize)> = Vec::new();
        for h in &self.hits {
            let end = h.start + h.len;
            if end > n {
                segs.push((h.start, n));
                segs.push((0, end - n));
            } else {
                segs.push((h.start, end));
            }
        }
        segs.sort_unstable();
        self.max_seg = segs.iter().map(|&(s, e)| e - s).max().unwrap_or(0);
        self.segs = segs;
        self.dirty = false;
    }

    /// Avanza (o retrocede) al resultado siguiente, dando la vuelta al llegar al final.
    pub fn step(&mut self, forward: bool) -> Option<usize> {
        let n = self.hits.len();
        if n == 0 {
            return None;
        }
        let i = match (self.current, forward) {
            (Some(i), true) => (i + 1) % n,
            (Some(i), false) => (i + n - 1) % n,
            (None, true) => 0,
            (None, false) => n - 1,
        };
        self.current = Some(i);
        Some(i)
    }
}

impl SearchState {
    /// Resaltado actual: vacío si la barra está cerrada.
    pub fn marks(&self) -> Marks<'_> {
        if self.open {
            Marks {
                segs: &self.segs,
                max: self.max_seg,
            }
        } else {
            Marks::empty()
        }
    }
}

/// Tramos resaltados, ya ordenados por inicio.
pub struct Marks<'a> {
    pub segs: &'a [(usize, usize)],
    pub max: usize,
}

impl<'a> Marks<'a> {
    pub fn empty() -> Marks<'static> {
        Marks { segs: &[], max: 0 }
    }

    /// Tramos que tocan el intervalo [lo, hi).
    pub fn overlapping(&self, lo: usize, hi: usize) -> impl Iterator<Item = (usize, usize)> + '_ {
        let max = self.max;
        let from = self.segs.partition_point(|&(s, _)| s + max <= lo);
        self.segs[from..]
            .iter()
            .copied()
            .take_while(move |&(s, _)| s < hi)
            .filter(move |&(_, e)| e > lo)
    }
}

pub fn find_sequence(seq: &Sequence, query: &str) -> Vec<Hit> {
    let q = strip_whitespace_upper(query);
    let n = seq.len();
    let m = q.len();
    if m == 0 || n == 0 || m > n {
        return Vec::new();
    }

    // Proteínas: texto exacto en una sola hebra, admitiendo solapes.
    if seq.kind == SeqKind::Protein {
        let hay = seq.residues.to_ascii_uppercase();
        let mut hits = Vec::new();
        let mut from = 0;
        while let Some(p) = hay[from..].find(&q) {
            hits.push(Hit {
                start: from + p,
                len: m,
                forward: true,
            });
            from += p + 1;
        }
        return hits;
    }

    let to_masks = |s: &str| -> Vec<u8> { s.bytes().map(mask).collect() };
    let fwd = to_masks(&q);
    if fwd.contains(&0) {
        return Vec::new(); // la consulta tiene caracteres que no son bases
    }
    let rc_str = revcomp(&q);
    let rc = to_masks(&rc_str);
    let both = rc_str != q;

    let circular = seq.topology == Topology::Circular;
    let masks = masks_wrapped(&seq.residues, circular, m - 1);
    let limit = if circular { n } else { n - m + 1 };

    let mut hits = Vec::new();
    for start in 0..limit {
        let window = &masks[start..start + m];
        let matches = |p: &[u8]| matches_pattern(window, p);
        if matches(&fwd) {
            hits.push(Hit {
                start,
                len: m,
                forward: true,
            });
        }
        if both && matches(&rc) {
            hits.push(Hit {
                start,
                len: m,
                forward: false,
            });
        }
    }
    hits
}

pub fn find_enzymes(digest: &Digest, query: &str) -> Vec<Hit> {
    let q = query.trim().to_ascii_lowercase();
    if q.is_empty() {
        return Vec::new();
    }
    let enzymes = &*ENZYMES;
    let mut hits: Vec<Hit> = digest
        .sites
        .iter()
        .filter(|s| enzymes[s.enzyme].name.to_ascii_lowercase().contains(&q))
        .map(|s| Hit {
            start: s.start,
            len: s.len,
            forward: s.forward,
        })
        .collect();
    hits.sort_by_key(|h| h.start);
    hits
}

/// Sitios exactos de la región de unión de los primers cuyo nombre o secuencia contiene la consulta.
pub fn find_primers(seq: &Sequence, primers: &[Primer], query: &str) -> Vec<Hit> {
    let q = query.trim();
    if q.is_empty() {
        return Vec::new();
    }
    let (name_q, seq_q) = (q.to_lowercase(), q.to_ascii_uppercase());
    let exact = MatchOptions::exact();
    let mut hits: Vec<Hit> = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for p in primers {
        if !(p.name.to_lowercase().contains(&name_q)
            || p.sequence.to_ascii_uppercase().contains(&seq_q))
        {
            continue;
        }
        let len = p.binding_region().len();
        for m in find_matches(seq, p.binding_region(), &exact) {
            let forward = m.site.direction == Strand::Forward;
            // HashSet en vez de sort+dedup: conserva el orden de inserción entre hits con igual inicio.
            if seen.insert((m.site.start, len, forward)) {
                hits.push(Hit {
                    start: m.site.start,
                    len,
                    forward,
                });
            }
        }
    }
    hits.sort_by_key(|h| h.start);
    hits
}

pub fn find_features(seq: &Sequence, query: &str) -> Vec<Hit> {
    const KEYS: [&str; 6] = [
        "label",
        "gene",
        "product",
        "note",
        "locus_tag",
        "standard_name",
    ];
    let q = query.trim().to_lowercase();
    if q.is_empty() {
        return Vec::new();
    }
    let mut hits: Vec<Hit> = seq
        .features
        .iter()
        .filter(|f| f.kind != "source")
        .filter(|f| {
            f.name.to_lowercase().contains(&q)
                || f.kind.to_lowercase().contains(&q)
                || f.qualifiers
                    .iter()
                    .any(|(k, v)| KEYS.contains(&k.as_str()) && v.to_lowercase().contains(&q))
        })
        .map(|f| {
            // A feature crossing the origin is a wrapped hit, not the whole molecule.
            let (start, len) = if f.crosses_origin(seq.len()) {
                let start = f.ranges[0].start;
                (
                    start,
                    seq.len() - start + f.ranges.last().map_or(0, |r| r.end),
                )
            } else {
                (f.start(), (f.end() - f.start()).max(1))
            };
            Hit {
                start,
                len,
                forward: f.strand == Strand::Forward,
            }
        })
        .collect();
    hits.sort_by_key(|h| h.start);
    hits
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dna(s: &str, circular: bool) -> Sequence {
        let mut x = Sequence::new_empty(SeqKind::Dna);
        x.residues = s.to_owned();
        x.topology = if circular {
            Topology::Circular
        } else {
            Topology::Linear
        };
        x
    }

    fn pos(h: &[Hit]) -> Vec<(usize, bool)> {
        h.iter().map(|x| (x.start, x.forward)).collect()
    }

    #[test]
    fn palindromic_gives_one_hit() {
        let h = find_sequence(&dna("AAGAATTCAA", false), "gaattc");
        assert_eq!(pos(&h), vec![(2, true)]);
    }

    #[test]
    fn finds_reverse_strand() {
        // CCCG en 3; su complemento inverso CGGG en 5
        let h = find_sequence(&dna("AAACCCGGG", false), "CCCG");
        assert_eq!(pos(&h), vec![(3, true), (5, false)]);
    }

    #[test]
    fn degenerate_query() {
        let h = find_sequence(&dna("AAGTTAACAA", false), "GTYRAC");
        assert_eq!(pos(&h), vec![(2, true)]);
    }

    #[test]
    fn feature_hit_crossing_the_origin_wraps() {
        let mut s = dna("AACCGGTTAC", true);
        s.features.push(crate::model::Feature {
            name: "wrap".to_owned(),
            kind: "gene".to_owned(),
            strand: Strand::Forward,
            ranges: vec![8..10, 0..2],
            qualifiers: Vec::new(),
        });
        let h = find_features(&s, "wrap");
        assert_eq!((h[0].start, h[0].len), (8, 4));
    }

    #[test]
    fn circular_wraps_origin() {
        let s = "AATTCAAAAG";
        assert_eq!(
            pos(&find_sequence(&dna(s, true), "GAATTC")),
            vec![(9, true)]
        );
        assert!(find_sequence(&dna(s, false), "GAATTC").is_empty());
    }

    #[test]
    fn protein_overlaps_and_invalid_query() {
        let mut p = Sequence::new_empty(SeqKind::Protein);
        p.residues = "MAAAM".to_owned();
        assert_eq!(pos(&find_sequence(&p, "aa")), vec![(1, true), (2, true)]);
        assert!(find_sequence(&dna("ACGT", false), "xyz").is_empty());
    }

    fn primer(name: &str, sequence: &str) -> Primer {
        Primer {
            name: name.to_owned(),
            sequence: sequence.to_owned(),
            tail_len: 0,
            color: None,
        }
    }

    #[test]
    fn primer_is_found_at_its_binding_site_by_name() {
        let s = dna("AAACCCGGGTTTAAAC", false);
        let h = find_primers(&s, &[primer("FwdA", "CCCGGG")], "fwda");
        assert_eq!(h.len(), 2); // palindromo: una por dirección, misma posición
        assert!(h.iter().all(|x| x.start == 3 && x.len == 6));
        let h = find_primers(&s, &[primer("FwdA", "AACCC")], "FWD");
        assert_eq!(pos(&h), vec![(1, true), (6, false)]);
    }

    #[test]
    fn primer_is_found_by_sequence_on_the_reverse_strand() {
        // CCCG está en 3; el primer CGGG se une por la otra hebra en 5 (y es 3 en rc)
        let s = dna("AAACCCGGG", false);
        let h = find_primers(&s, &[primer("r", "CGGG")], "cggg");
        assert_eq!(h.len(), 2);
        assert!(h.iter().any(|x| x.start == 5 && x.forward));
        assert!(h.iter().any(|x| x.start == 3 && !x.forward));
    }

    #[test]
    fn primer_hits_wrap_the_origin() {
        let s = dna("AATTCAAAAG", true);
        let h = find_primers(&s, &[primer("e", "GAATTC")], "e");
        assert_eq!((h[0].start, h[0].len), (9, 6));
    }

    #[test]
    fn empty_query_finds_no_primer() {
        let s = dna("AAACCCGGG", false);
        assert!(find_primers(&s, &[primer("a", "AAAC")], "  ").is_empty());
    }
}
