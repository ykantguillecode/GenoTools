use std::path::PathBuf;

use super::part_ref;
use std::ops::Range;
use std::sync::OnceLock;

use serde::Deserialize;

use crate::analysis::iupac::revcomp;
use crate::analysis::overlap::Orientation;
use crate::model::provenance::{CloningProvenance, GATEWAY_BP, GATEWAY_LR, JunctionRef};
use crate::model::{DocumentData, Feature, Sequence, Strand, Topology};
use crate::time::utc_timestamp;

/// Longitud mínima del núcleo compartido por dos sitios que recombinan.
pub const MIN_CORE: usize = 7;

const BUNDLED_TABLE: &str = include_str!("../../../assets/cloning/att_sites.json");

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AttKind {
    B,
    P,
    L,
    R,
}

impl AttKind {
    pub fn letter(self) -> char {
        match self {
            Self::B => 'B',
            Self::P => 'P',
            Self::L => 'L',
            Self::R => 'R',
        }
    }

    fn from_letter(c: char) -> Option<Self> {
        match c.to_ascii_uppercase() {
            'B' => Some(Self::B),
            'P' => Some(Self::P),
            'L' => Some(Self::L),
            'R' => Some(Self::R),
            _ => None,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AttSite {
    pub kind: AttKind,
    pub number: u8,
    pub range: Range<usize>,
    pub strand: Strand,
    pub name: String,
}

/// Entrada de `assets/cloning/att_sites.json`.
#[derive(Clone, Debug, Deserialize)]
pub struct TableEntry {
    pub name: String,
    pub kind: String,
    pub number: u8,
    pub sequence: String,
    // Only the tests check that every entry cites a source.
    #[cfg(any(test, feature = "test-support"))]
    pub source: String,
}

#[derive(Deserialize)]
struct TableFile {
    sites: Vec<TableEntry>,
}

pub fn parse_table(text: &str) -> Result<Vec<TableEntry>, serde_json::Error> {
    serde_json::from_str::<TableFile>(text).map(|f| f.sites)
}

fn bundled_table() -> &'static [TableEntry] {
    static TABLE: OnceLock<Vec<TableEntry>> = OnceLock::new();
    TABLE.get_or_init(|| parse_table(BUNDLED_TABLE).unwrap_or_default())
}

/// `attB1`..`attR4` (sin distinguir mayúsculas); el resto de nombres no son sitios att.
fn parse_att_name(name: &str) -> Option<(AttKind, u8)> {
    let b = name.as_bytes();
    if b.len() != 5 || !b[..3].eq_ignore_ascii_case(b"att") {
        return None;
    }
    let kind = AttKind::from_letter(b[3] as char)?;
    let number = (b[4] as char).to_digit(10)? as u8;
    (1..=4).contains(&number).then_some((kind, number))
}

/// Sitios att del documento: primero las anotaciones, luego la tabla incluida.
pub fn att_sites(seq: &Sequence) -> Vec<AttSite> {
    att_sites_with(seq, bundled_table())
}

pub fn att_sites_with(seq: &Sequence, table: &[TableEntry]) -> Vec<AttSite> {
    let n = seq.residues.len();
    let mut out: Vec<AttSite> = seq
        .features
        .iter()
        .filter_map(|f| {
            let (kind, number) = parse_att_name(&f.name)?;
            let [range] = f.ranges.as_slice() else {
                return None;
            };
            (range.start < range.end && range.end <= n).then(|| AttSite {
                kind,
                number,
                range: range.clone(),
                strand: f.strand,
                name: f.name.clone(),
            })
        })
        .collect();
    let fwd = seq.residues.to_ascii_uppercase();
    let rev = revcomp(&fwd);
    for e in table {
        let Some(kind) = e.kind.chars().next().and_then(AttKind::from_letter) else {
            continue;
        };
        let pat = e.sequence.to_ascii_uppercase();
        if !(1..=4).contains(&e.number) || pat.len() < MIN_CORE {
            continue;
        }
        // La anotación del usuario manda sobre la tabla.
        if out.iter().any(|s| s.kind == kind && s.number == e.number) {
            continue;
        }
        // shortcut: sites that span the origin of a circular sequence are not found, rotate the document
        for (hay, strand) in [(&fwd, Strand::Forward), (&rev, Strand::Reverse)] {
            for (i, _) in hay.match_indices(&pat) {
                let range = match strand {
                    Strand::Forward => i..i + pat.len(),
                    Strand::Reverse => n - i - pat.len()..n - i,
                };
                if !out
                    .iter()
                    .any(|s| s.kind == kind && s.number == e.number && s.range == range)
                {
                    out.push(AttSite {
                        kind,
                        number: e.number,
                        range,
                        strand,
                        name: e.name.clone(),
                    });
                }
            }
        }
    }
    out
}

fn occurrences(hay: &str, needle: &str) -> usize {
    (0..=hay.len() - needle.len())
        .filter(|&i| hay[i..].starts_with(needle))
        .count()
}

/// Mayor subcadena común de `a` y `b` (rango en `a`), de al menos `MIN_CORE` bases y única
/// en ambas; si hay empate entre subcadenas distintas o se repite, no hay núcleo fiable.
fn shared_core(a: &str, b: &str) -> Option<Range<usize>> {
    let (a, b) = (a.to_ascii_uppercase(), b.to_ascii_uppercase());
    let (x, y) = (a.as_bytes(), b.as_bytes());
    let mut prev = vec![0usize; y.len() + 1];
    let (mut best, mut ends): (usize, Vec<usize>) = (0, Vec::new());
    for i in 1..=x.len() {
        let mut cur = vec![0usize; y.len() + 1];
        for j in 1..=y.len() {
            if x[i - 1] == y[j - 1] {
                cur[j] = prev[j - 1] + 1;
                if cur[j] > best {
                    (best, ends) = (cur[j], vec![i]);
                } else if cur[j] == best && !ends.contains(&i) {
                    ends.push(i);
                }
            }
        }
        prev = cur;
    }
    if best < MIN_CORE {
        return None;
    }
    let first = ends[0] - best..ends[0];
    let text = &a[first.clone()];
    let unique = ends.iter().all(|&e| &a[e - best..e] == text)
        && occurrences(&a, text) == 1
        && occurrences(&b, text) == 1;
    unique.then_some(first)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Reaction {
    Bp,
    Lr,
}

impl Reaction {
    pub fn clone_kind(&self) -> AttKind {
        match self {
            Self::Bp => AttKind::L,
            Self::Lr => AttKind::B,
        }
    }

    pub fn byproduct_kind(&self) -> AttKind {
        match self {
            Self::Bp => AttKind::R,
            Self::Lr => AttKind::P,
        }
    }

    pub fn protocol(&self) -> &'static str {
        match self {
            Self::Bp => GATEWAY_BP,
            Self::Lr => GATEWAY_LR,
        }
    }
}

#[derive(Clone, Debug)]
pub struct GatewayProduct {
    pub residues: String,
    pub features: Vec<Feature>,
    pub topology: Topology,
    pub byproduct: bool,
    pub sites: Vec<(AttKind, u8)>,
    pub insert_orientation: Orientation,
}

#[derive(Clone, Debug, Default)]
pub struct GatewayResult {
    pub reaction: Option<Reaction>,
    pub vector_sites: Vec<AttSite>,
    pub insert_sites: Vec<AttSite>,
    /// `[clon, subproducto]`.
    pub products: Vec<GatewayProduct>,
    pub warnings: Vec<String>,
    pub refusal: Option<String>,
}

fn refuse(mut r: GatewayResult, msg: String) -> GatewayResult {
    r.products.clear();
    r.refusal = Some(msg);
    r
}

/// Secuencia complementaria inversa con sus rasgos (rangos espejados, hebra invertida).
fn reverse_seq(s: &Sequence) -> Sequence {
    let n = s.residues.len();
    let mut out = s.clone();
    out.residues = revcomp(&s.residues);
    out.features = s.features.iter().map(|f| f.mirrored(n)).collect();
    out
}

/// Un compañero ya validado: sus dos sitios ordenados por número, ambos en hebra directa.
struct Partner {
    seq: Sequence,
    kind: AttKind,
    sites: [AttSite; 2],
    flipped: bool,
}

fn site_list(sites: &[AttSite]) -> String {
    sites
        .iter()
        .map(|s| s.name.as_str())
        .collect::<Vec<_>>()
        .join(", ")
}

fn partner(seq: &Sequence, sites: &[AttSite]) -> Result<Partner, String> {
    if sites.is_empty() {
        return Err(trf!(
            "\"{}\" has no att sites: annotate them as features named attB1..attR4",
            "\"{}\" no tiene sitios att: anótalos como rasgos llamados attB1..attR4",
            seq.name
        ));
    }
    let kind = sites[0].kind;
    if sites.iter().any(|s| s.kind != kind) {
        return Err(trf!(
            "\"{}\" mixes att site kinds ({}); Gateway needs exactly one pair",
            "\"{}\" mezcla tipos de sitio att ({}); Gateway necesita exactamente un par",
            seq.name,
            site_list(sites)
        ));
    }
    if sites.len() != 2 {
        return Err(if sites.len().is_multiple_of(2) {
            trf!(
                "\"{}\" carries {} att pairs; Gateway needs exactly one ({})",
                "\"{}\" lleva {} pares att; Gateway necesita exactamente uno ({})",
                seq.name,
                sites.len() / 2,
                site_list(sites)
            )
        } else {
            trf!(
                "\"{}\" has {} att sites ({}); Gateway needs exactly two",
                "\"{}\" tiene {} sitios att ({}); Gateway necesita exactamente dos",
                seq.name,
                sites.len(),
                site_list(sites)
            )
        });
    }
    let mut pair = [sites[0].clone(), sites[1].clone()];
    pair.sort_by_key(|s| s.number);
    if pair[0].number == pair[1].number {
        return Err(trf!(
            "\"{}\" carries att{}{} twice; the two sites need different numbers",
            "\"{}\" lleva att{}{} dos veces; los dos sitios necesitan números distintos",
            seq.name,
            kind.letter(),
            pair[0].number
        ));
    }
    if pair[0].strand != pair[1].strand {
        return Err(trf!(
            "\"{}\": {} and {} lie on opposite strands",
            "\"{}\": {} y {} están en hebras opuestas",
            seq.name,
            pair[0].name,
            pair[1].name
        ));
    }
    let (a, b) = (&pair[0].range, &pair[1].range);
    if a.start < b.end && b.start < a.end {
        return Err(trf!(
            "\"{}\": {} and {} overlap",
            "\"{}\": {} y {} se solapan",
            seq.name,
            pair[0].name,
            pair[1].name
        ));
    }
    if pair[0].strand == Strand::Forward {
        return Ok(Partner {
            seq: seq.clone(),
            kind,
            sites: pair,
            flipped: false,
        });
    }
    let n = seq.residues.len();
    for s in &mut pair {
        s.range = n - s.range.end..n - s.range.start;
        s.strand = Strand::Forward;
    }
    Ok(Partner {
        seq: reverse_seq(seq),
        kind,
        sites: pair,
        flipped: true,
    })
}

/// Ensamblado de un producto a partir de trozos de las dos moléculas.
#[derive(Default)]
struct Asm {
    residues: String,
    features: Vec<Feature>,
}

impl Asm {
    /// Copia `seq[start..end]` (cruza el origen si `seq` es circular y `end <= start`) con los rasgos que caben enteros.
    fn put(&mut self, seq: &Sequence, start: usize, end: usize) {
        let n = seq.residues.len();
        let circular = seq.topology == Topology::Circular;
        let len = if circular {
            (end + n - start) % n
        } else {
            end - start
        };
        let off = |p: usize| {
            if circular {
                (p + n - start) % n
            } else {
                p - start
            }
        };
        let base = self.residues.len();
        for f in &seq.features {
            let fits = !f.ranges.is_empty()
                && f.ranges.iter().all(|r| {
                    r.start < r.end
                        && (circular || r.start >= start)
                        && off(r.start) + (r.end - r.start) <= len
                });
            if fits {
                self.features.push(Feature {
                    ranges: f
                        .ranges
                        .iter()
                        .map(|r| base + off(r.start)..base + off(r.start) + (r.end - r.start))
                        .collect(),
                    ..f.clone()
                });
            }
        }
        if circular && end <= start {
            self.residues.push_str(&seq.residues[start..]);
            self.residues.push_str(&seq.residues[..end]);
        } else {
            self.residues.push_str(&seq.residues[start..end]);
        }
    }

    fn len(&self) -> usize {
        self.residues.len()
    }

    fn mark(&mut self, kind: AttKind, number: u8, range: Range<usize>) {
        self.features.push(Feature {
            name: format!("att{}{number}", kind.letter()),
            kind: "misc_recomb".to_owned(),
            strand: Strand::Forward,
            ranges: vec![range],
            qualifiers: Vec::new(),
        });
    }
}

/// Núcleo de un sitio: su rango absoluto en la secuencia del compañero.
struct Cores {
    vec: [Range<usize>; 2],
    don: [Range<usize>; 2],
    text: [String; 2],
}

fn site_text(p: &Partner, i: usize) -> &str {
    &p.seq.residues[p.sites[i].range.clone()]
}

pub fn gateway(vector: &Sequence, insert: &Sequence) -> GatewayResult {
    let mut res = GatewayResult::default();
    if vector.topology != Topology::Circular {
        return refuse(
            res,
            trf!(
                "\"{}\" is not circular; the vector must be a circular molecule",
                "\"{}\" no es circular; el vector debe ser una molécula circular",
                vector.name
            ),
        );
    }
    res.vector_sites = att_sites(vector);
    res.insert_sites = att_sites(insert);
    let (v, d) = match (
        partner(vector, &res.vector_sites),
        partner(insert, &res.insert_sites),
    ) {
        (Ok(v), Ok(d)) => (v, d),
        (Err(e), _) | (_, Err(e)) => return refuse(res, e),
    };
    let reaction = match (v.kind, d.kind) {
        (AttKind::P, AttKind::B) => Reaction::Bp,
        (AttKind::R, AttKind::L) => Reaction::Lr,
        (vk, ik) => {
            return refuse(
                res,
                trf!(
                    "att{} (vector) x att{} (insert) is not a Gateway reaction: use attP vector x attB insert (BP) or attR vector x attL insert (LR)",
                    "att{} (vector) x att{} (inserto) no es una reacción Gateway: usa vector attP x inserto attB (BP) o vector attR x inserto attL (LR)",
                    vk.letter(),
                    ik.letter()
                ),
            );
        }
    };
    res.reaction = Some(reaction);
    if v.sites[0].number != d.sites[0].number || v.sites[1].number != d.sites[1].number {
        let why = trf!(
            "att numbers do not match: \"{}\" has {}, \"{}\" has {}",
            "los números att no coinciden: \"{}\" tiene {}, \"{}\" tiene {}",
            vector.name,
            site_list(&res.vector_sites),
            insert.name,
            site_list(&res.insert_sites)
        );
        return refuse(res, why);
    }
    if d.seq.topology == Topology::Linear && d.sites[0].range.start > d.sites[1].range.start {
        return refuse(
            res,
            trf!(
                "in \"{}\" {} comes after {}; the insert must run {} to {}",
                "en \"{}\" {} va después de {}; el inserto debe ir de {} a {}",
                insert.name,
                d.sites[0].name,
                d.sites[1].name,
                d.sites[0].name,
                d.sites[1].name
            ),
        );
    }
    let mut cores = Cores {
        vec: [0..0, 0..0],
        don: [0..0, 0..0],
        text: [String::new(), String::new()],
    };
    for k in 0..2 {
        let (a, b) = (site_text(&v, k), site_text(&d, k));
        let Some(r) = shared_core(a, b) else {
            return refuse(
                res,
                trf!(
                    "{} and {} share no unique core of at least {} bp",
                    "{} y {} no comparten un núcleo único de al menos {} pb",
                    v.sites[k].name,
                    d.sites[k].name,
                    MIN_CORE
                ),
            );
        };
        let core = a[r.clone()].to_owned();
        let at = b
            .to_ascii_uppercase()
            .find(&core.to_ascii_uppercase())
            .unwrap_or(0);
        cores.vec[k] = v.sites[k].range.start + r.start..v.sites[k].range.start + r.end;
        cores.don[k] = d.sites[k].range.start + at..d.sites[k].range.start + at + core.len();
        cores.text[k] = core;
    }
    if v.flipped {
        res.warnings.push(
            tr!(
                "the vector's att sites were on the reverse strand; the product is written on the opposite strand of the vector",
                "los sitios att del vector estaban en la hebra inversa; el producto se escribe en la hebra opuesta del vector"
            )
            .to_owned(),
        );
    }
    let orientation = if d.flipped {
        Orientation::Reverse
    } else {
        Orientation::Forward
    };
    let (vs, ds) = (&v.sites, &d.sites);
    let (vseq, dseq) = (&v.seq, &d.seq);
    let nums = [vs[0].number, vs[1].number];

    // Clon: núcleo 1 + donante entre núcleos + núcleo 2 + esqueleto del vector.
    let mut clone = Asm::default();
    clone.put(vseq, vs[0].range.start, cores.vec[0].start);
    clone.residues.push_str(&cores.text[0]);
    let c1_end = clone.len();
    clone.put(dseq, cores.don[0].end, cores.don[1].start);
    let c2_start = clone.len();
    clone.residues.push_str(&cores.text[1]);
    let c2_end = clone.len();
    clone.put(vseq, cores.vec[1].end, vs[0].range.start);
    let h1 = 0..c1_end + (ds[0].range.end - cores.don[0].end);
    let h2 = c2_start - (cores.don[1].start - ds[1].range.start)
        ..c2_end + (vs[1].range.end - cores.vec[1].end);
    let ck = reaction.clone_kind();
    clone.mark(ck, nums[0], h1);
    clone.mark(ck, nums[1], h2);

    // Subproducto: lo que el donante deja fuera y la casete del vector. Circular solo si el donante lo es.
    let donor_circular = dseq.topology == Topology::Circular;
    let (from, to) = if donor_circular {
        (ds[0].range.start, ds[0].range.start)
    } else {
        (0, dseq.residues.len())
    };
    let mut by = Asm::default();
    by.put(dseq, from, cores.don[0].start);
    by.residues.push_str(&cores.text[0]);
    let b1_end = by.len();
    by.put(vseq, cores.vec[0].end, cores.vec[1].start);
    let b2_start = by.len();
    by.residues.push_str(&cores.text[1]);
    let b2_end = by.len();
    by.put(dseq, cores.don[1].end, to);
    let bh1 = ds[0].range.start - from..b1_end + (vs[0].range.end - cores.vec[0].end);
    let bh2 = b2_start - (cores.vec[1].start - vs[1].range.start)
        ..b2_end + (ds[1].range.end - cores.don[1].end);
    let bk = reaction.byproduct_kind();
    by.mark(bk, nums[0], bh1);
    by.mark(bk, nums[1], bh2);

    let topologies = [
        Topology::Circular,
        if donor_circular {
            Topology::Circular
        } else {
            Topology::Linear
        },
    ];
    for (i, (asm, kind)) in [(clone, ck), (by, bk)].into_iter().enumerate() {
        res.products.push(GatewayProduct {
            residues: asm.residues,
            features: asm.features,
            topology: topologies[i],
            byproduct: i == 1,
            sites: nums.iter().map(|&n| (kind, n)).collect(),
            insert_orientation: orientation,
        });
    }
    res
}

pub fn gateway_provenance(
    vector: &Sequence,
    insert: &Sequence,
    r: Reaction,
    p: &GatewayProduct,
    sources: [Option<PathBuf>; 2],
) -> CloningProvenance {
    // shortcut: fragment_start/len record the whole partner, not the segment kept; refine if the report needs it.
    let [vector_source, insert_source] = sources;
    let dropped = [vector, insert]
        .iter()
        .flat_map(|s| s.features.iter())
        .filter(|f| !p.features.iter().any(|x| x.name == f.name))
        .map(|f| f.name.clone())
        .collect();
    CloningProvenance {
        created_at: utc_timestamp(),
        application: env!("CARGO_PKG_VERSION").to_owned(),
        vector: part_ref(
            vector,
            vector_source,
            Vec::new(),
            (0, vector.len()),
            Orientation::Forward,
        ),
        inserts: vec![part_ref(
            insert,
            insert_source,
            Vec::new(),
            (0, insert.len()),
            p.insert_orientation,
        )],
        junctions: p
            .features
            .iter()
            .filter(|f| f.kind == "misc_recomb")
            .map(|f| JunctionRef {
                position: f.ranges[0].start,
                end: f.name.clone(),
                enzymes: "-/-".to_owned(),
            })
            .collect(),
        product_len: p.residues.len(),
        topology: p.topology,
        dropped_features: dropped,
        protocol: Some(r.protocol().to_owned()),
    }
}

/// Documento del producto (clon o subproducto) con sus rasgos y su procedencia.
pub fn product_document(
    r: Reaction,
    p: &GatewayProduct,
    prov: CloningProvenance,
    name: String,
) -> DocumentData {
    let what = if p.byproduct {
        tr!("by-product", "subproducto")
    } else {
        tr!("clone", "clon")
    };
    let description = trf!(
        "Gateway {} {}",
        "Gateway {} {}",
        if r == Reaction::Bp { "BP" } else { "LR" },
        what
    );
    super::product_document(
        description,
        p.topology,
        &p.residues,
        &p.features,
        prov,
        name,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{Provenance, SeqKind, Topology};

    // Synthetic cores for the tests only: NOT real att sequences. Never copy them into att_sites.json.
    const PLACEHOLDER_CORE_1: &str = "TCAGGATCCAGTCAT";
    const PLACEHOLDER_CORE_2: &str = "ATGCCGTTAACGGCT";
    const FILLER: &str = "GATTACAGGCTTAACCGGTCATGCAGTCC";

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

    fn feat(name: &str, range: Range<usize>, strand: Strand) -> Feature {
        Feature {
            name: name.to_owned(),
            kind: "misc_recomb".to_owned(),
            strand,
            ranges: vec![range],
            qualifiers: Vec::new(),
        }
    }

    fn entry(name: &str, kind: &str, number: u8, sequence: &str) -> TableEntry {
        TableEntry {
            name: name.to_owned(),
            kind: kind.to_owned(),
            number,
            sequence: sequence.to_owned(),
            source: "synthetic test entry".to_owned(),
        }
    }

    #[test]
    fn provenance_json_is_pinned() {
        let r = gateway(&pdonr(), &pcr());
        let p = gateway_provenance(
            &pdonr(),
            &pcr(),
            Reaction::Bp,
            &r.products[0],
            [Some("/v.gb".into()), Some("/i.gb".into())],
        );
        assert_eq!(
            crate::analysis::fixtures::provenance_json(&p),
            r#"{"created_at":"T","application":"V","vector":{"name":"pDONR","topology":"Circular","length":96,"source":"/v.gb","fingerprint":"a7ddfea528a98296","enzymes":[],"fragment_start":0,"fragment_len":96,"orientation":"forward"},"inserts":[{"name":"pcr","topology":"Linear","length":83,"source":"/i.gb","fingerprint":"2885d571059a89a1","enzymes":[],"fragment_start":0,"fragment_len":83,"orientation":"forward"}],"junctions":[{"position":25,"end":"gene","enzymes":"-/-"},{"position":76,"end":"ori","enzymes":"-/-"},{"position":0,"end":"attL1","enzymes":"-/-"},{"position":46,"end":"attL2","enzymes":"-/-"}],"product_len":101,"topology":"Circular","dropped_features":["attP1","ccdB","attP2","attB1","attB2"],"protocol":"gateway_bp"}"#
        );
    }

    #[test]
    fn the_bundled_att_table_parses() {
        let table = parse_table(BUNDLED_TABLE).unwrap();
        assert!(table.iter().all(|e| !e.source.trim().is_empty()));
    }

    #[test]
    fn att_sites_are_read_from_feature_names() {
        let mut s = dna("s", &FILLER.repeat(3), true);
        s.features = vec![
            feat("attB1", 3..20, Strand::Forward),
            feat("ATTp2", 30..50, Strand::Reverse),
            feat("ccdB", 60..80, Strand::Forward),
        ];
        let sites = att_sites_with(&s, &[]);
        let got: Vec<_> = sites.iter().map(|x| (x.kind, x.number, x.strand)).collect();
        assert_eq!(
            got,
            [
                (AttKind::B, 1, Strand::Forward),
                (AttKind::P, 2, Strand::Reverse)
            ]
        );
        assert_eq!(sites[1].range, 30..50);
    }

    #[test]
    fn att_sites_from_the_bundled_table_match_both_strands() {
        let site = format!("ACACA{PLACEHOLDER_CORE_1}TGTGT");
        let fwd = dna("f", &format!("{FILLER}{site}{FILLER}"), false);
        let start = FILLER.len();
        let table = [entry("attP1", "P", 1, &site)];
        let hit = att_sites_with(&fwd, &table);
        assert_eq!(hit.len(), 1);
        assert_eq!(
            (hit[0].kind, hit[0].number, hit[0].strand),
            (AttKind::P, 1, Strand::Forward)
        );
        assert_eq!(hit[0].range, start..start + site.len());
        let rev = dna("r", &revcomp(&fwd.residues), false);
        let hit = att_sites_with(&rev, &table);
        assert_eq!(hit.len(), 1);
        assert_eq!(hit[0].strand, Strand::Reverse);
        let r = hit[0].range.clone();
        assert_eq!(revcomp(&rev.residues[r]), site);
        // el JSON incluido va vacío hasta que haya una fuente citada: sin tabla, sin sitios
        // (si se añade la tabla, este assert debe cambiar a propósito)
        assert!(bundled_table().is_empty());
        assert!(att_sites(&fwd).is_empty());
    }

    #[test]
    fn att_numbers_outside_one_to_four_are_ignored() {
        let mut s = dna("s", &FILLER.repeat(3), true);
        s.features = vec![
            feat("attB5", 3..20, Strand::Forward),
            feat("attB0", 20..30, Strand::Forward),
            feat("attX1", 30..40, Strand::Forward),
            feat("attB12", 40..50, Strand::Forward),
        ];
        assert!(att_sites_with(&s, &[]).is_empty());
        let site = format!("ACACA{PLACEHOLDER_CORE_1}TGTGT");
        let t = dna("t", &format!("{FILLER}{site}"), false);
        assert!(att_sites_with(&t, &[entry("attB5", "B", 5, &site)]).is_empty());
    }

    #[test]
    fn shared_core_finds_the_crossover() {
        let a = format!("ACACA{PLACEHOLDER_CORE_1}TGTGT");
        let b = format!("CTCTC{PLACEHOLDER_CORE_1}GAGAG");
        assert_eq!(shared_core(&a, &b), Some(5..5 + PLACEHOLDER_CORE_1.len()));
        // sin distinguir mayúsculas
        assert_eq!(
            shared_core(&a.to_lowercase(), &b),
            Some(5..5 + PLACEHOLDER_CORE_1.len())
        );
    }

    #[test]
    fn too_short_or_repeated_a_core_is_refused() {
        // 6 bases en común: por debajo de MIN_CORE
        assert_eq!(shared_core("AAAAGCTAGC", "TTTTGCTAGC"), None);
        // el núcleo se repite en uno de los sitios
        let rep = format!("{PLACEHOLDER_CORE_1}GG{PLACEHOLDER_CORE_1}");
        assert_eq!(shared_core(&rep, PLACEHOLDER_CORE_1), None);
        assert_eq!(shared_core(PLACEHOLDER_CORE_1, &rep), None);
        // dos subcadenas distintas empatadas
        let two = format!("{PLACEHOLDER_CORE_1}CC{PLACEHOLDER_CORE_2}");
        assert_eq!(shared_core(&two, &two[..0]), None);
        assert_eq!(
            shared_core(
                &format!("{PLACEHOLDER_CORE_1}GG{PLACEHOLDER_CORE_2}"),
                &format!("{PLACEHOLDER_CORE_2}AA{PLACEHOLDER_CORE_1}")
            ),
            None
        );
    }

    // Arms are labels only (5 bp each); neighbours of a core differ between partners so the
    // longest common substring is exactly the core.
    const P1L: &str = "ACACA";
    const P1R: &str = "TGTGT";
    const B1L: &str = "CTCTC";
    const B1R: &str = "GAGAG";
    const P2L: &str = "AAGTC";
    const P2R: &str = "GCATT";
    const B2L: &str = "GGATG";
    const B2R: &str = "CTAGA";
    const R1L: &str = "CCGGC";
    const R1R: &str = "ATATA";
    const R2L: &str = "TCCGT";
    const R2R: &str = "TACGA";
    const INSERT: &str = "ATGGCTAGCTTCAGGACTTAA";
    const BACKBONE: &str = "GGTCAGCTAGTCCGATTACGGATCCATGCA";

    fn site(l: &str, core: &str, r: &str) -> String {
        format!("{l}{core}{r}")
    }
    fn c1() -> &'static str {
        PLACEHOLDER_CORE_1
    }
    fn c2() -> &'static str {
        PLACEHOLDER_CORE_2
    }

    fn annotated(name: &str, parts: &[(&str, Option<&str>)], circular: bool) -> Sequence {
        let mut residues = String::new();
        let mut features = Vec::new();
        for (text, label) in parts {
            if let Some(l) = label {
                features.push(feat(
                    l,
                    residues.len()..residues.len() + text.len(),
                    Strand::Forward,
                ));
            }
            residues.push_str(text);
        }
        let mut s = dna(name, &residues, circular);
        s.features = features;
        s
    }

    /// Circular `attP1 + CCDB*4 + attP2 + backbone`.
    fn pdonr() -> Sequence {
        let (p1, p2) = (site(P1L, c1(), P1R), site(P2L, c2(), P2R));
        let mut s = annotated(
            "pDONR",
            &[
                (&p1, Some("attP1")),
                (&"CCDB".repeat(4), Some("ccdB")),
                (&p2, Some("attP2")),
                (BACKBONE, None),
            ],
            true,
        );
        s.features.push(feat("ori", 71..91, Strand::Forward));
        s
    }

    fn pcr() -> Sequence {
        let (b1, b2) = (site(B1L, c1(), B1R), site(B2L, c2(), B2R));
        annotated(
            "pcr",
            &[
                ("TTGACC", None),
                (&b1, Some("attB1")),
                (INSERT, Some("gene")),
                (&b2, Some("attB2")),
                ("GGCATA", None),
            ],
            false,
        )
    }

    fn entry_clone() -> Sequence {
        let (l1, l2) = (site(P1L, c1(), B1R), site(B2L, c2(), P2R));
        annotated(
            "entry",
            &[
                (&l1, Some("attL1")),
                (INSERT, Some("gene")),
                (&l2, Some("attL2")),
                (BACKBONE, None),
            ],
            true,
        )
    }

    fn destination() -> Sequence {
        let (r1, r2) = (site(R1L, c1(), R1R), site(R2L, c2(), R2R));
        annotated(
            "dest",
            &[
                (&r1, Some("attR1")),
                (&"CCDB".repeat(4), Some("ccdB")),
                (&r2, Some("attR2")),
                ("TTAGCCGTAGGATCCAAG", None),
            ],
            true,
        )
    }

    fn at(p: &GatewayProduct, name: &str) -> Range<usize> {
        p.features
            .iter()
            .find(|f| f.name == name)
            .unwrap_or_else(|| panic!("no {name}"))
            .ranges[0]
            .clone()
    }

    fn expected_clone() -> String {
        format!("{P1L}{}{B1R}{INSERT}{B2L}{}{P2R}{BACKBONE}", c1(), c2())
    }

    fn expected_byproduct_linear() -> String {
        format!(
            "TTGACC{B1L}{}{P1R}{}{P2L}{}{B2R}GGCATA",
            c1(),
            "CCDB".repeat(4),
            c2()
        )
    }

    #[test]
    fn pdonr_times_attb_pcr_gives_an_attl_entry_clone_and_a_linear_byproduct() {
        let r = gateway(&pdonr(), &pcr());
        assert_eq!(r.refusal, None);
        assert_eq!(r.reaction, Some(Reaction::Bp));
        assert_eq!(r.products.len(), 2);
        let (clone, by) = (&r.products[0], &r.products[1]);
        assert_eq!(clone.residues, expected_clone());
        assert_eq!(clone.topology, Topology::Circular);
        assert!(!clone.byproduct);
        assert_eq!(clone.sites, [(AttKind::L, 1), (AttKind::L, 2)]);
        assert_eq!(
            &clone.residues[at(clone, "attL1")],
            format!("{P1L}{}{B1R}", c1())
        );
        assert_eq!(
            &clone.residues[at(clone, "attL2")],
            format!("{B2L}{}{P2R}", c2())
        );
        assert_eq!(&clone.residues[at(clone, "gene")], INSERT);
        assert_eq!(&clone.residues[at(clone, "ori")], &pdonr().residues[71..91]);
        assert!(
            clone
                .features
                .iter()
                .all(|f| f.name != "ccdB" && f.name != "attP1" && f.name != "attB1")
        );
        assert_eq!(by.residues, expected_byproduct_linear());
        assert_eq!(by.topology, Topology::Linear);
        assert!(by.byproduct);
        assert_eq!(by.sites, [(AttKind::R, 1), (AttKind::R, 2)]);
        assert_eq!(&by.residues[at(by, "attR1")], format!("{B1L}{}{P1R}", c1()));
        assert_eq!(&by.residues[at(by, "attR2")], format!("{P2L}{}{B2R}", c2()));
        assert_eq!(&by.residues[at(by, "ccdB")], "CCDB".repeat(4));
        // los dos productos conservan todas las bases menos las que no se mezclan
        assert_eq!(
            clone.residues.len() + by.residues.len(),
            pdonr().residues.len() + pcr().residues.len()
        );
    }

    #[test]
    fn the_entry_clone_keeps_the_insert_orientation() {
        let r = gateway(&pdonr(), &pcr());
        assert_eq!(r.products[0].insert_orientation, Orientation::Forward);
        let p = &r.products[0];
        let (l1, l2) = (at(p, "attL1"), at(p, "attL2"));
        assert_eq!(
            &p.residues[l1.end - B1R.len()..l2.start + B2L.len()],
            format!("{B1R}{INSERT}{B2L}")
        );
        let prov = gateway_provenance(&pdonr(), &pcr(), Reaction::Bp, p, [None, None]);
        assert_eq!(prov.protocol.as_deref(), Some(GATEWAY_BP));
        assert_eq!(prov.inserts[0].orientation, Orientation::Forward);
        let d = product_document(Reaction::Bp, p, prov.clone(), "x".into());
        assert_eq!(d.provenance, Some(Provenance::Cloning(prov)));
    }

    #[test]
    fn a_reversed_partner_keeps_the_reading_order_of_split_features() {
        let mut s = dna("x", "AAAACCCCGG", true);
        let mut f = feat("wrap", 8..10, Strand::Forward);
        f.ranges.push(0..2);
        s.features = vec![f];
        let r = reverse_seq(&s);
        assert_eq!(r.features[0].ranges, vec![8..10, 0..2]);
        assert_eq!(r.features[0].strand, Strand::Reverse);
    }

    #[test]
    fn a_reverse_annotated_insert_still_recombines() {
        let rev = reverse_seq(&pcr());
        assert!(
            rev.features
                .iter()
                .any(|f| f.name == "attB1" && f.strand == Strand::Reverse)
        );
        let r = gateway(&pdonr(), &rev);
        assert_eq!(r.refusal, None);
        assert_eq!(r.products[0].insert_orientation, Orientation::Reverse);
        assert_eq!(r.products[0].residues, expected_clone());
        assert_eq!(&r.products[0].residues[at(&r.products[0], "gene")], INSERT);
        assert_eq!(r.products[1].residues, expected_byproduct_linear());
    }

    #[test]
    fn attl_times_attr_gives_an_attb_clone_and_an_attp_byproduct() {
        let r = gateway(&destination(), &entry_clone());
        assert_eq!(r.refusal, None);
        assert_eq!(r.reaction, Some(Reaction::Lr));
        let (clone, by) = (&r.products[0], &r.products[1]);
        let dest_tail = "TTAGCCGTAGGATCCAAG";
        assert_eq!(
            clone.residues,
            format!("{R1L}{}{B1R}{INSERT}{B2L}{}{R2R}{dest_tail}", c1(), c2())
        );
        assert_eq!(clone.sites, [(AttKind::B, 1), (AttKind::B, 2)]);
        assert_eq!(
            &clone.residues[at(clone, "attB1")],
            format!("{R1L}{}{B1R}", c1())
        );
        assert_eq!(
            &clone.residues[at(clone, "attB2")],
            format!("{B2L}{}{R2R}", c2())
        );
        assert_eq!(&clone.residues[at(clone, "gene")], INSERT);
        assert_eq!(
            by.residues,
            format!(
                "{P1L}{}{R1R}{}{R2L}{}{P2R}{BACKBONE}",
                c1(),
                "CCDB".repeat(4),
                c2()
            )
        );
        assert_eq!(by.sites, [(AttKind::P, 1), (AttKind::P, 2)]);
        assert_eq!(&by.residues[at(by, "attP1")], format!("{P1L}{}{R1R}", c1()));
        assert_eq!(&by.residues[at(by, "ccdB")], "CCDB".repeat(4));
        assert_eq!(
            Reaction::Lr.protocol(),
            gateway_provenance(
                &destination(),
                &entry_clone(),
                Reaction::Lr,
                clone,
                [None, None]
            )
            .protocol
            .unwrap()
        );
    }

    #[test]
    fn lr_products_are_both_circular() {
        let r = gateway(&destination(), &entry_clone());
        assert!(r.products.iter().all(|p| p.topology == Topology::Circular));
        // el origen del vector no cambia el producto: se rota la destinación por dentro de ccdB
        let d = destination();
        let k = 30;
        let mut rot = dna(
            "rot",
            &format!("{}{}", &d.residues[k..], &d.residues[..k]),
            true,
        );
        let n = d.residues.len();
        rot.features = d
            .features
            .iter()
            .filter(|f| f.name.starts_with("att"))
            .map(|f| {
                let r = &f.ranges[0];
                feat(
                    &f.name,
                    (r.start + n - k) % n..(r.start + n - k) % n + r.len(),
                    Strand::Forward,
                )
            })
            .collect();
        let r2 = gateway(&rot, &entry_clone());
        assert_eq!(r2.refusal, None);
        assert_eq!(r2.products[0].residues, r.products[0].residues);
        assert_eq!(r2.products[1].residues.len(), r.products[1].residues.len());
    }

    #[test]
    fn a_vector_with_two_att_pairs_is_refused_with_the_reason() {
        let mut v = pdonr();
        v.features.push(feat("attP1", 80..90, Strand::Forward));
        v.features.push(feat("attP2", 90..95, Strand::Forward));
        let r = gateway(&v, &pcr());
        assert!(r.products.is_empty());
        let why = r.refusal.unwrap();
        assert!(
            why.contains("pDONR") && why.contains("2 att pairs"),
            "{why}"
        );
    }

    #[test]
    fn mismatched_att_numbers_are_refused() {
        let (b1, b3) = (site(B1L, c1(), B1R), site(B2L, c2(), B2R));
        let ins = annotated(
            "pcr3",
            &[(&b1, Some("attB1")), (INSERT, None), (&b3, Some("attB3"))],
            false,
        );
        let r = gateway(&pdonr(), &ins);
        let why = r.refusal.unwrap();
        assert!(
            why.contains("numbers do not match") && why.contains("attB3"),
            "{why}"
        );
    }

    #[test]
    fn attb_times_attl_is_refused() {
        let mut vector = pdonr();
        vector.features = vec![
            feat("attB1", 0..25, Strand::Forward),
            feat("attB2", 41..66, Strand::Forward),
        ];
        let r = gateway(&vector, &entry_clone());
        let why = r.refusal.unwrap();
        assert!(
            why.contains("attB") && why.contains("attL") && why.contains("not a Gateway reaction"),
            "{why}"
        );
        assert!(r.reaction.is_none());
    }

    #[test]
    fn a_linear_vector_is_refused() {
        let mut v = pdonr();
        v.topology = Topology::Linear;
        let r = gateway(&v, &pcr());
        assert!(r.products.is_empty());
        assert!(r.refusal.unwrap().contains("not circular"));
    }

    #[test]
    fn a_document_without_att_sites_is_refused() {
        let v = dna("plain", FILLER, true);
        let r = gateway(&v, &pcr());
        let why = r.refusal.unwrap();
        assert!(
            why.contains("plain") && why.contains("no att sites"),
            "{why}"
        );
        let r = gateway(&pdonr(), &dna("bare", FILLER, false));
        assert!(r.refusal.unwrap().contains("bare"));
    }
}
