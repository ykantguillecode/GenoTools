//! Ensamblador voraz de lecturas Sanger por solapamientos (sin binarios externos).
//!
//! Ancla con 16-meros, extiende sin huecos y funde siempre el mayor solape
//! sufijo-prefijo. Las lecturas se ordenan por (nombre, secuencia, calidad)
//! antes de empezar, así el resultado no depende del orden de entrada.

use std::collections::BTreeMap;
use std::fmt;

use crate::analysis::iupac::{reverse_complement, strip_whitespace_upper};
use crate::model::{Feature, Strand};

pub const MIN_OVERLAP: usize = 30;
pub const MAX_READS: usize = 32;
pub const MAX_READ_LEN: usize = 5000;
pub const SEED: usize = 16;
pub const MAX_MISMATCH_RATE: f64 = 0.10;
/// shortcut: un 16-mero con más de 64 copias en la lectura no ancla (evita explosión en repeticiones), mejorar con un índice de minimizadores.
const MAX_SEED_HITS: usize = 64;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ContigRead {
    pub name: String,
    pub sequence: String,
    /// Phred por base; vacío si no hay calidades.
    pub quality: Vec<u8>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Contig {
    pub sequence: String,
    pub members: Vec<ContigMember>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ContigMember {
    pub name: String,
    /// Desplazamiento en el contig.
    pub offset: usize,
    /// Longitud de la secuencia limpia de la lectura usada en el análisis.
    pub len: usize,
    pub strand: Strand,
}

impl Contig {
    /// Un `misc_feature` por lectura.
    pub fn read_features(&self) -> Vec<Feature> {
        self.members
            .iter()
            .filter_map(|m| {
                let end = (m.offset + m.len).min(self.sequence.len());
                (m.offset < end).then(|| Feature {
                    name: m.name.clone(),
                    kind: "misc_feature".to_owned(),
                    strand: m.strand,
                    ranges: vec![m.offset..end],
                    qualifiers: Vec::new(),
                })
            })
            .collect()
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ContigError {
    TooFewReads,
    TooManyReads,
    ReadTooLong(String),
    /// Lectura vacía o con caracteres que no son letras.
    InvalidRead(String),
    NoOverlap,
}

impl fmt::Display for ContigError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let s = match self {
            Self::TooFewReads => trf!(
                "Assembling contigs needs at least 3 reads.",
                "Ensamblar contigs necesita al menos 3 lecturas."
            ),
            Self::TooManyReads => trf!(
                "Too many reads (the limit is {MAX_READS}).",
                "Demasiadas lecturas (el límite es {MAX_READS})."
            ),
            Self::ReadTooLong(n) => trf!(
                "The read “{n}” is longer than {MAX_READ_LEN} bp.",
                "La lectura «{n}» supera {MAX_READ_LEN} pb."
            ),
            Self::InvalidRead(n) => trf!(
                "The read “{n}” is empty or has characters that are not letters.",
                "La lectura «{n}» está vacía o tiene caracteres que no son letras."
            ),
            Self::NoOverlap => trf!(
                "No two reads overlap by at least {MIN_OVERLAP} bp.",
                "Ninguna pareja de lecturas solapa al menos {MIN_OVERLAP} pb."
            ),
        };
        f.write_str(&s)
    }
}

struct Read {
    name: String,
    seq: Vec<u8>,
    qual: Vec<u8>,
    /// Bases no ACGT (N, IUPAC): se guardan como `A` (marcadas en `ambiguous`) pero no votan en el consenso.
    ambiguous: Vec<bool>,
}

#[derive(Clone)]
struct Placed {
    read: usize,
    offset: usize,
    rev: bool,
}

#[derive(Clone)]
struct Cluster {
    members: Vec<Placed>,
    seq: Vec<u8>,
    idx: Index,
    rc_seq: Vec<u8>,
    rc_idx: Index,
}

impl Cluster {
    fn new(members: Vec<Placed>, seq: Vec<u8>) -> Self {
        let rc_seq = rc_bytes(&seq);
        Cluster {
            idx: build_index(&seq),
            rc_idx: build_index(&rc_seq),
            members,
            seq,
            rc_seq,
        }
    }
}

/// shortcut: solape sin huecos, un indel real parte el contig; pasar a alineamiento semiglobal si aparece.
/// Solape sin huecos: `y` empieza en la posición `d` de `x`.
#[derive(Clone, Copy)]
struct Overlap {
    d: usize,
    len: usize,
    mismatches: usize,
}

impl Overlap {
    fn better_than(&self, o: &Overlap) -> bool {
        (
            self.len,
            std::cmp::Reverse(self.mismatches),
            std::cmp::Reverse(self.d),
        ) > (
            o.len,
            std::cmp::Reverse(o.mismatches),
            std::cmp::Reverse(o.d),
        )
    }
}

pub(super) type Index = Vec<(u32, u32)>;

fn base_code(b: u8) -> u32 {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        _ => 3,
    }
}

/// 16-meros de `s` con su posición, con código rodante (2 bits por base en un u32).
pub(super) fn kmers(s: &[u8]) -> impl Iterator<Item = (usize, u32)> + '_ {
    let mut code = 0u32;
    s.iter().enumerate().filter_map(move |(i, &b)| {
        code = (code << 2) | base_code(b);
        (i + 1 >= SEED).then(|| (i + 1 - SEED, code))
    })
}

fn build_index(y: &[u8]) -> Index {
    let mut idx: Index = kmers(y).map(|(j, c)| (c, j as u32)).collect();
    idx.sort_unstable();
    idx
}

/// Mejor solape en el que `y` empieza dentro de `x` (`d >= 0`); incluye contención.
fn best_overlap(x: &[u8], y: &[u8], y_index: &Index) -> Option<Overlap> {
    let mut diagonals: Vec<usize> = Vec::new();
    for (i, code) in kmers(x) {
        let start = y_index.partition_point(|e| e.0 < code);
        let hits = y_index[start..].iter().take_while(|e| e.0 == code);
        if hits.clone().count() > MAX_SEED_HITS {
            continue;
        }
        diagonals.extend(hits.filter(|e| e.1 as usize <= i).map(|e| i - e.1 as usize));
    }
    diagonals.sort_unstable();
    diagonals.dedup();
    let mut best: Option<Overlap> = None;
    for d in diagonals {
        let len = (x.len() - d).min(y.len());
        if len < MIN_OVERLAP {
            continue;
        }
        let allowed = (len as f64 * MAX_MISMATCH_RATE) as usize;
        let mut mm = 0;
        for k in 0..len {
            if x[d + k] != y[k] {
                mm += 1;
                if mm > allowed {
                    break;
                }
            }
        }
        if mm > allowed {
            continue;
        }
        let cand = Overlap {
            d,
            len,
            mismatches: mm,
        };
        if best.as_ref().is_none_or(|b| cand.better_than(b)) {
            best = Some(cand);
        }
    }
    best
}

fn rc_bytes(s: &[u8]) -> Vec<u8> {
    reverse_complement(std::str::from_utf8(s).unwrap_or_default(), false).into_bytes()
}

/// Consenso por suma de calidades; empate → la lectura de menor índice.
fn consensus(reads: &[Read], members: &[Placed], weighted: bool) -> Vec<u8> {
    let mut sorted: Vec<&Placed> = members.iter().collect();
    sorted.sort_by_key(|m| m.read);
    let len = members
        .iter()
        .map(|m| m.offset + reads[m.read].seq.len())
        .max()
        .unwrap_or(0);
    // por columna y base: (peso, índice de la primera lectura)
    let mut cols = vec![[(0u32, usize::MAX); 4]; len];
    // columnas con al menos una base no ambigua (aunque tenga Q0)
    let mut called = vec![false; len];
    for (order, m) in sorted.iter().enumerate() {
        let r = &reads[m.read];
        let seq = if m.rev {
            rc_bytes(&r.seq)
        } else {
            r.seq.clone()
        };
        for (k, &b) in seq.iter().enumerate() {
            let orig = if m.rev { seq.len() - 1 - k } else { k };
            let q = if r.ambiguous[orig] {
                0
            } else if !weighted {
                1
            } else {
                r.qual[orig]
            };
            if !r.ambiguous[orig] {
                called[m.offset + k] = true;
            }
            let slot = &mut cols[m.offset + k][base_code(b) as usize];
            slot.0 += q as u32;
            slot.1 = slot.1.min(order);
        }
    }
    cols.iter()
        .zip(&called)
        .map(|(c, &called)| {
            if !called {
                return b'N';
            }
            let best = (0..4)
                .max_by_key(|&i| (c[i].0, std::cmp::Reverse(c[i].1)))
                .unwrap_or(0);
            b"ACGT"[best]
        })
        .collect()
}

fn flip(c: &Cluster, reads: &[Read]) -> Cluster {
    let n = c.seq.len();
    let members = c
        .members
        .iter()
        .map(|m| Placed {
            read: m.read,
            offset: n - m.offset - reads[m.read].seq.len(),
            rev: !m.rev,
        })
        .collect();
    Cluster::new(members, c.rc_seq.clone())
}

fn join(x: &Cluster, y: &Cluster, d: usize, reads: &[Read], weighted: bool) -> Cluster {
    let mut members = x.members.clone();
    members.extend(y.members.iter().map(|m| Placed {
        offset: m.offset + d,
        ..m.clone()
    }));
    let seq = consensus(reads, &members, weighted);
    Cluster::new(members, seq)
}

/// Mejor fusión de dos grupos: variantes (A,B), (B,A), (A,rcB), (rcB,A).
fn best_pair(a: &Cluster, b: &Cluster) -> Option<(Overlap, usize)> {
    let tries = [
        best_overlap(&a.seq, &b.seq, &b.idx),
        best_overlap(&b.seq, &a.seq, &a.idx),
        best_overlap(&a.seq, &b.rc_seq, &b.rc_idx),
        best_overlap(&b.rc_seq, &a.seq, &a.idx),
    ];
    let mut best: Option<(Overlap, usize)> = None;
    for (v, o) in tries.into_iter().enumerate() {
        if let Some(o) = o
            && best.as_ref().is_none_or(|(bo, _)| o.better_than(bo))
        {
            best = Some((o, v));
        }
    }
    best
}

pub fn assemble(input: &[ContigRead]) -> Result<Vec<Contig>, ContigError> {
    if input.len() < 3 {
        return Err(ContigError::TooFewReads);
    }
    if input.len() > MAX_READS {
        return Err(ContigError::TooManyReads);
    }
    let mut reads = Vec::with_capacity(input.len());
    for r in input {
        let mut seq = strip_whitespace_upper(&r.sequence).into_bytes();
        if seq.len() > MAX_READ_LEN {
            return Err(ContigError::ReadTooLong(r.name.clone()));
        }
        if seq.is_empty() || !seq.iter().all(u8::is_ascii_alphabetic) {
            return Err(ContigError::InvalidRead(r.name.clone()));
        }
        let ambiguous: Vec<bool> = seq.iter().map(|b| !b"ACGT".contains(b)).collect();
        for (b, &amb) in seq.iter_mut().zip(&ambiguous) {
            if amb {
                *b = b'A';
            }
        }
        reads.push(Read {
            name: r.name.clone(),
            seq,
            ambiguous,
            qual: r.quality.clone(),
        });
    }
    reads.sort_by(|a, b| (&a.name, &a.seq, &a.qual).cmp(&(&b.name, &b.seq, &b.qual)));
    let weighted = reads.iter().all(|r| r.qual.len() == r.seq.len());

    let mut clusters: BTreeMap<usize, Cluster> = (0..reads.len())
        .map(|i| {
            let members = vec![Placed {
                read: i,
                offset: 0,
                rev: false,
            }];
            (i, Cluster::new(members, reads[i].seq.clone()))
        })
        .collect();
    let mut pairs: BTreeMap<(usize, usize), (Overlap, usize)> = BTreeMap::new();
    let keys: Vec<usize> = clusters.keys().copied().collect();
    for (n, &a) in keys.iter().enumerate() {
        for &b in &keys[n + 1..] {
            if let Some(p) = best_pair(&clusters[&a], &clusters[&b]) {
                pairs.insert((a, b), p);
            }
        }
    }
    let mut merged_any = false;
    loop {
        // gana el mayor solape; a igualdad, menos desajustes y claves menores (el recorrido es ascendente).
        let mut pick: Option<((usize, usize), (Overlap, usize))> = None;
        for (&k, &(o, v)) in &pairs {
            if pick.as_ref().is_none_or(|(_, (po, _))| o.better_than(po)) {
                pick = Some((k, (o, v)));
            }
        }
        let Some(((a, b), (o, v))) = pick else { break };
        let (ca, cb) = (clusters.remove(&a).unwrap(), clusters.remove(&b).unwrap());
        let merged = match v {
            0 => join(&ca, &cb, o.d, &reads, weighted),
            1 => join(&cb, &ca, o.d, &reads, weighted),
            2 => join(&ca, &flip(&cb, &reads), o.d, &reads, weighted),
            _ => join(&flip(&cb, &reads), &ca, o.d, &reads, weighted),
        };
        merged_any = true;
        pairs.retain(|&(x, y), _| x != a && x != b && y != a && y != b);
        clusters.insert(a, merged);
        for &k in clusters.keys() {
            if k != a {
                let (lo, hi) = (k.min(a), k.max(a));
                if let Some(p) = best_pair(&clusters[&lo], &clusters[&hi]) {
                    pairs.insert((lo, hi), p);
                }
            }
        }
    }
    if !merged_any {
        return Err(ContigError::NoOverlap);
    }

    let mut out: Vec<Contig> = clusters
        .into_values()
        .map(|mut c| {
            // el miembro de menor índice queda en directo: orientación determinista.
            let first = c.members.iter().min_by_key(|m| m.read).unwrap();
            if first.rev {
                c = flip(&c, &reads);
            }
            let seq = consensus(&reads, &c.members, weighted);
            let mut members: Vec<_> = c.members.iter().collect();
            members.sort_by_key(|m| (m.offset, m.read));
            Contig {
                sequence: String::from_utf8(seq).unwrap_or_default(),
                members: members
                    .into_iter()
                    .map(|m| ContigMember {
                        name: reads[m.read].name.clone(),
                        offset: m.offset,
                        len: reads[m.read].seq.len(),
                        strand: if m.rev {
                            Strand::Reverse
                        } else {
                            Strand::Forward
                        },
                    })
                    .collect(),
            }
        })
        .collect();
    out.sort_by(|a, b| {
        b.sequence
            .len()
            .cmp(&a.sequence.len())
            .then_with(|| a.members[0].name.cmp(&b.members[0].name))
    });
    Ok(out)
}

#[cfg(test)]
mod tests {
    #[test]
    fn uncalled_column_stays_n() {
        let reads = vec![
            Read {
                name: "a".into(),
                seq: b"AAAA".to_vec(),
                qual: vec![30; 4],
                ambiguous: vec![false, false, true, false],
            },
            Read {
                name: "b".into(),
                seq: b"AAAA".to_vec(),
                qual: vec![0; 4],
                ambiguous: vec![false, false, true, false],
            },
        ];
        let m = [
            Placed {
                read: 0,
                offset: 0,
                rev: false,
            },
            Placed {
                read: 1,
                offset: 0,
                rev: false,
            },
        ];
        // Q0 real bases still call; the ambiguous column stays N
        assert_eq!(consensus(&reads, &m, true), b"AANA");
    }

    use super::*;

    /// ADN pseudoaleatorio reproducible (LCG).
    fn dna(len: usize, seed: u64) -> String {
        let mut s = seed;
        (0..len)
            .map(|_| {
                s = s
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(s >> 33) as usize % 4] as char
            })
            .collect()
    }

    fn read(name: &str, seq: &str) -> ContigRead {
        ContigRead {
            name: name.into(),
            sequence: seq.into(),
            quality: Vec::new(),
        }
    }

    fn three(truth: &str) -> Vec<ContigRead> {
        vec![
            read("a", &truth[0..120]),
            read("b", &truth[80..200]),
            read("c", &truth[160..280]),
        ]
    }

    #[test]
    fn three_reads_assemble_into_one_contig() {
        let truth = dna(280, 1);
        let out = assemble(&three(&truth)).unwrap();
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].sequence, truth);
        assert_eq!(out[0].members.len(), 3);
    }

    #[test]
    fn read_features_use_each_reads_own_length_with_duplicate_names() {
        let truth = dna(280, 4);
        let reads = vec![
            read("a", &truth[0..120]),
            read("a", &truth[80..230]),
            read("c", &truth[160..280]),
        ];
        let out = assemble(&reads).unwrap();
        let mut ranges: Vec<_> = out[0]
            .read_features()
            .into_iter()
            .map(|f| (f.name, f.ranges[0].clone()))
            .collect();
        ranges.sort_by_key(|r| r.1.start);
        assert_eq!(
            ranges,
            vec![
                ("a".to_owned(), 0..120),
                ("a".to_owned(), 80..230),
                ("c".to_owned(), 160..280)
            ]
        );
    }

    #[test]
    fn a_reverse_complemented_read_is_flipped_into_the_contig() {
        let truth = dna(280, 2);
        let mut reads = three(&truth);
        reads[1].sequence = reverse_complement(&reads[1].sequence, false);
        let out = assemble(&reads).unwrap();
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].sequence, truth);
        let b = out[0].members.iter().find(|m| m.name == "b").unwrap();
        assert_eq!(b.strand, Strand::Reverse);
        assert_eq!(b.offset, 80);
    }

    #[test]
    fn a_read_with_no_overlap_is_left_out_as_its_own_contig() {
        let truth = dna(280, 3);
        let mut reads = three(&truth);
        reads.push(read("z", &dna(100, 99)));
        let out = assemble(&reads).unwrap();
        assert_eq!(out.len(), 2);
        assert_eq!(
            out[1].members,
            vec![ContigMember {
                name: "z".to_owned(),
                offset: 0,
                len: 100,
                strand: Strand::Forward
            }]
        );
        assert!(matches!(
            assemble(&[
                read("a", &dna(100, 5)),
                read("b", &dna(100, 6)),
                read("c", &dna(100, 7))
            ]),
            Err(ContigError::NoOverlap)
        ));
    }

    #[test]
    fn a_mismatch_is_fixed_by_the_higher_quality_base() {
        let truth = dna(280, 4);
        let mut reads = three(&truth);
        for r in &mut reads {
            r.quality = vec![30; r.sequence.len()];
        }
        // en la zona a/b (80..120) la lectura b tiene una base mala con calidad baja
        let mut b: Vec<u8> = reads[1].sequence.bytes().collect();
        b[20] = if b[20] == b'A' { b'C' } else { b'A' };
        reads[1].sequence = String::from_utf8(b).unwrap();
        reads[1].quality[20] = 5;
        let out = assemble(&reads).unwrap();
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].sequence, truth);
    }

    #[test]
    fn an_internal_n_does_not_stop_assembly_nor_win_the_consensus() {
        let truth = dna(280, 5);
        let mut reads = three(&truth);
        // N en la zona a/b (80..120): la lectura b dice N, la a conserva la base
        let mut b: Vec<u8> = reads[1].sequence.bytes().collect();
        b[20] = b'N';
        reads[1].sequence = String::from_utf8(b).unwrap();
        let out = assemble(&reads).unwrap();
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].sequence, truth);
    }

    #[test]
    fn fewer_than_three_reads_are_refused() {
        let truth = dna(280, 5);
        assert_eq!(assemble(&three(&truth)[..2]), Err(ContigError::TooFewReads));
    }

    #[test]
    fn reads_longer_than_the_limit_are_refused() {
        let mut reads = three(&dna(280, 6));
        reads[2].sequence = dna(MAX_READ_LEN + 1, 7);
        assert_eq!(assemble(&reads), Err(ContigError::ReadTooLong("c".into())));
        reads[2].sequence = "AC-T".into();
        assert_eq!(assemble(&reads), Err(ContigError::InvalidRead("c".into())));
        reads[2].sequence = String::new();
        assert_eq!(assemble(&reads), Err(ContigError::InvalidRead("c".into())));
        let many: Vec<_> = (0..=MAX_READS)
            .map(|i| read(&i.to_string(), "ACGT"))
            .collect();
        assert_eq!(assemble(&many), Err(ContigError::TooManyReads));
    }

    #[test]
    fn assembly_is_deterministic_regardless_of_read_order() {
        let truth = dna(500, 8);
        let mut reads: Vec<ContigRead> = (0..6)
            .map(|i| {
                let s = &truth[i * 70..i * 70 + 150];
                // alternas en complemento inverso
                let s = if i % 2 == 1 {
                    reverse_complement(s, false)
                } else {
                    s.to_string()
                };
                read(&format!("r{i}"), &s)
            })
            .collect();
        reads.push(read("dup", &truth[0..150])); // empates entre lecturas idénticas
        let expected = assemble(&reads).unwrap();
        // permutaciones rotando e invirtiendo
        for k in 0..reads.len() {
            let mut p = reads.clone();
            p.rotate_left(k);
            assert_eq!(assemble(&p).unwrap(), expected);
            p.reverse();
            assert_eq!(assemble(&p).unwrap(), expected);
        }
        assert_eq!(expected.len(), 1);
    }

    /// Medición puntual: `cargo test -j2 -- --ignored --nocapture assembly_timing`.
    #[test]
    #[ignore]
    fn assembly_timing_32_reads_of_5000() {
        let truth = dna(5000 * 32 / 2 + 2500, 11);
        let reads: Vec<_> = (0..32)
            .map(|i| read(&format!("r{i:02}"), &truth[i * 2500..i * 2500 + 5000]))
            .collect();
        let t = std::time::Instant::now();
        let out = assemble(&reads).unwrap();
        eprintln!("32x5000 pb: {:?}, {} contigs", t.elapsed(), out.len());
        assert_eq!(out.len(), 1);
    }
}
