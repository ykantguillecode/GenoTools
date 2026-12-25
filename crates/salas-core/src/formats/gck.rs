//! Gene Construction Kit (`.gck`), formato binario de Textco. Escrito a partir de la
//! especificación de Damien Goutte-Gattat (CC BY-SA 3.0,
//! <https://incenp.org/dvlpt/docs/binary-sequence-formats/index.html>).
//!
//! Se extraen secuencia, topología, nombre y features de la versión actual (con nombre y
//! comentario). La especificación omite un paquete de contenido desconocido entre los sitios y
//! las versiones (visto en la muestra real); aquí se salta. No se extraen sitios de restricción (se recalculan), versiones ni bloques
//! desconocidos. El tipo de feature solo distingue `misc_feature` de `CDS`, como dice la
//! especificación.

use super::binreader::{Reader, format_error, residues, truncated};
use super::{ImportedSequence, ParseError};
use crate::model::{Feature, SeqKind, Sequence, Strand, Topology, single_range};

const HEADER_LEN: usize = 24;
const FEATURE_LEN: usize = 92;
const SITE_LEN: usize = 88;
const VERSION_LEN: usize = 260;
const UNKNOWN_BLOCK_LEN: usize = 706;
const FLAGS_LEN: usize = 17;

/// Paquete con longitud de 4 bytes delante.
fn packet<'a>(reader: &mut Reader<'a>) -> Result<&'a [u8], ParseError> {
    let len = reader.u32()? as usize;
    reader.take(len)
}

fn be32(block: &[u8], at: usize) -> u32 {
    u32::from_be_bytes(block[at..at + 4].try_into().unwrap())
}

struct RawFeature {
    start: u32,
    end: u32,
    kind: u16,
    strand: u8,
    has_name: bool,
    has_comment: bool,
    current: bool,
}

pub fn parse(bytes: &[u8]) -> Result<ImportedSequence, ParseError> {
    let mut reader = Reader::new(bytes);
    let header = reader.take(HEADER_LEN)?;
    if be32(header, 0) != 0x0C || be32(header, 4) != 0x0C {
        return Err(format_error(tr!(
            "not a Gene Construction Kit file",
            "no es un archivo de Gene Construction Kit"
        )));
    }

    let sequence_packet = packet(&mut reader)?;
    let mut inner = Reader::new(sequence_packet);
    let length = inner.u32()? as usize;
    let residues = residues(inner.take(length)?)?;
    packet(&mut reader)?; // contenido desconocido

    // Features y sus cadenas (nombre de 1 byte de longitud, comentario de 4).
    let features_packet = packet(&mut reader)?;
    let mut inner = Reader::new(features_packet);
    let _ = inner.u32()?;
    let count = inner.u16()? as usize;
    if count * FEATURE_LEN > inner.remaining() {
        return Err(truncated());
    }
    let raw: Vec<RawFeature> = (0..count)
        .map(|_| {
            let b = inner.take(FEATURE_LEN).expect("bounded above");
            RawFeature {
                start: be32(b, 0),
                end: be32(b, 4),
                kind: u16::from_be_bytes([b[14], b[15]]),
                strand: b[30],
                has_name: be32(b, 48) != 0,
                has_comment: be32(b, 52) != 0,
                current: b[FEATURE_LEN - 1] == 0,
            }
        })
        .collect();

    let mut warnings = Vec::new();
    let mut features = Vec::new();
    for f in &raw {
        let name = if f.has_name {
            reader.pstring()?
        } else {
            String::new()
        };
        let comment = if f.has_comment {
            reader.pstring32()?
        } else {
            String::new()
        };
        if !f.current {
            continue; // versión anterior del documento
        }
        let (start, end) = (f.start as usize, f.end as usize);
        if start < 1 || start > end || end > residues.len() {
            warnings.push(trf!(
                "Feature “{name}” has invalid coordinates {start}..{end}; skipped.",
                "La feature «{name}» tiene coordenadas inválidas {start}..{end}; se omitió."
            ));
            continue;
        }
        features.push(Feature {
            name,
            kind: if f.kind == 0 { "misc_feature" } else { "CDS" }.to_owned(),
            strand: if f.strand == 1 {
                Strand::Reverse
            } else {
                Strand::Forward
            },
            ranges: single_range(start - 1..end),
            qualifiers: if comment.is_empty() {
                Vec::new()
            } else {
                vec![("note".to_owned(), comment)]
            },
        });
    }

    // Sitios: solo se consumen para llegar a lo que sigue.
    let sites_packet = packet(&mut reader)?;
    let mut inner = Reader::new(sites_packet);
    let _ = inner.u32()?;
    let count = inner.u16()? as usize;
    if count * SITE_LEN > inner.remaining() {
        return Err(truncated());
    }
    for _ in 0..count {
        let b = inner.take(SITE_LEN)?;
        if be32(b, 32) != 0 {
            reader.pstring()?;
        }
        if be32(b, 36) != 0 {
            reader.pstring32()?;
        }
    }

    // Paquete sin documentar entre los sitios y las versiones (2 bytes en las muestras reales).
    packet(&mut reader)?;

    // Versiones: 260 bytes cada una; el último dword indica un comentario.
    let count = reader.u16()? as usize;
    if count * VERSION_LEN > reader.remaining() {
        return Err(truncated());
    }
    let versions = reader.take(count * VERSION_LEN)?;
    for v in versions.as_chunks::<VERSION_LEN>().0 {
        if be32(v, VERSION_LEN - 4) != 0 {
            reader.pstring32()?;
        }
    }

    reader.take(UNKNOWN_BLOCK_LEN)?;
    let name = reader.pstring()?;
    let flags = reader.take(FLAGS_LEN)?;
    let topology = if flags[FLAGS_LEN - 1] != 0 {
        Topology::Circular
    } else {
        Topology::Linear
    };

    let mut sequence = Sequence::new_empty(SeqKind::Dna);
    sequence.name = name;
    sequence.topology = topology;
    sequence.residues = residues;
    sequence.features = features;
    sequence.warnings = warnings;
    Ok(ImportedSequence {
        sequence,
        primers: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p32(out: &mut Vec<u8>, data: &[u8]) {
        out.extend((data.len() as u32).to_be_bytes());
        out.extend(data);
    }

    /// (start, end, tipo, strand, nombre, comentario, versión)
    type F<'a> = (u32, u32, u16, u8, &'a str, &'a str, u8);

    fn build(seq: &str, feats: &[F], circular: bool, name: &str) -> Vec<u8> {
        let mut out = Vec::new();
        out.extend(0x0Cu32.to_be_bytes());
        out.extend(0x0Cu32.to_be_bytes());
        out.extend([0u8; 16]);
        let mut sp = (seq.len() as u32).to_be_bytes().to_vec();
        sp.extend(seq.as_bytes());
        p32(&mut out, &sp);
        p32(&mut out, b"00");
        let mut fp = (seq.len() as u32).to_be_bytes().to_vec();
        fp.extend((feats.len() as u16).to_be_bytes());
        let mut strings = Vec::new();
        for &(s, e, t, strand, n, c, v) in feats {
            let mut b = [0u8; FEATURE_LEN];
            b[0..4].copy_from_slice(&s.to_be_bytes());
            b[4..8].copy_from_slice(&e.to_be_bytes());
            b[14..16].copy_from_slice(&t.to_be_bytes());
            b[30] = strand;
            if !n.is_empty() {
                b[48..52].copy_from_slice(&1u32.to_be_bytes());
                strings.push(n.len() as u8);
                strings.extend(n.as_bytes());
            }
            if !c.is_empty() {
                b[52..56].copy_from_slice(&1u32.to_be_bytes());
                p32(&mut strings, c.as_bytes());
            }
            b[91] = v;
            fp.extend(b);
        }
        p32(&mut out, &fp);
        out.extend(strings);
        // un sitio con nombre y comentario
        let mut sites = (seq.len() as u32).to_be_bytes().to_vec();
        sites.extend(1u16.to_be_bytes());
        let mut b = [0u8; SITE_LEN];
        b[0..4].copy_from_slice(&1u32.to_be_bytes());
        b[4..8].copy_from_slice(&1u32.to_be_bytes());
        b[32..36].copy_from_slice(&1u32.to_be_bytes());
        b[36..40].copy_from_slice(&1u32.to_be_bytes());
        sites.extend(b);
        p32(&mut out, &sites);
        out.extend([2, b'E', b'c']);
        p32(&mut out, b"cmt");
        p32(&mut out, b"00");
        // una versión con comentario
        out.extend(1u16.to_be_bytes());
        let mut v = [0u8; VERSION_LEN];
        v[VERSION_LEN - 1] = 1;
        out.extend(v);
        p32(&mut out, b"v1");
        out.extend([0u8; UNKNOWN_BLOCK_LEN]);
        out.push(name.len() as u8);
        out.extend(name.as_bytes());
        let mut flags = [0u8; FLAGS_LEN];
        flags[FLAGS_LEN - 1] = circular as u8;
        out.extend(flags);
        out
    }

    #[test]
    fn parses_sequence_topology_name_and_features() {
        let bytes = build(
            "ACGTACGTACGT",
            &[
                (2, 6, 0, 2, "A", "first", 0),
                (7, 8, 1, 1, "B", "", 0),
                (1, 3, 0, 2, "old", "", 1),
                (9, 99, 0, 2, "bad", "", 0),
            ],
            true,
            "pTest",
        );
        let s = parse(&bytes).unwrap().sequence;
        assert_eq!(s.residues, "ACGTACGTACGT");
        assert_eq!(s.name, "pTest");
        assert_eq!(s.topology, Topology::Circular);
        assert_eq!(s.features.len(), 2);
        assert_eq!(s.features[0].ranges, single_range(1..6));
        assert_eq!(s.features[0].qualifiers[0].1, "first");
        assert_eq!(s.features[1].strand, Strand::Reverse);
        assert_eq!(s.features[1].kind, "CDS");
        assert_eq!(s.warnings.len(), 1);
        let lin = parse(&build("ACGT", &[], false, "x")).unwrap().sequence;
        assert_eq!(lin.topology, Topology::Linear);
    }

    #[test]
    fn every_truncation_is_an_error_without_panic() {
        let bytes = build("ACGTACGT", &[(1, 4, 0, 2, "A", "c", 0)], true, "n");
        for n in 0..bytes.len() {
            assert!(parse(&bytes[..n]).is_err(), "n={n}");
        }
        assert!(parse(&bytes).is_ok());
    }

    #[test]
    fn absurd_declared_lengths_are_rejected() {
        let mut bytes = build("ACGT", &[], false, "n");
        bytes[HEADER_LEN..HEADER_LEN + 4].copy_from_slice(&u32::MAX.to_be_bytes());
        assert!(parse(&bytes).is_err());
        let mut bytes = build("ACGT", &[], false, "n");
        bytes[HEADER_LEN + 4..HEADER_LEN + 8].copy_from_slice(&u32::MAX.to_be_bytes());
        assert!(parse(&bytes).is_err());
        assert!(parse(&[0; 100]).is_err());
    }

    #[test]
    #[ignore = "usa muestras/binarios/gck (no están en CI)"]
    fn real_gck_sample_opens() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../muestras/binarios/gck/artificial.gck");
        let Ok(bytes) = std::fs::read(path) else {
            return;
        };
        let s = parse(&bytes).unwrap().sequence;
        assert_eq!(s.residues, "ACGTACGTACGT");
        assert_eq!(s.name, "Sample construct");
        assert_eq!(s.topology, Topology::Linear); // flags del fichero: todo a cero
        let names: Vec<_> = s.features.iter().map(|f| f.name.as_str()).collect();
        assert_eq!(names, ["FeatureA", "FeatureB"]);
        assert_eq!(s.features[0].ranges, single_range(1..6));
        assert_eq!(s.features[0].strand, Strand::Forward);
        assert_eq!(s.features[1].ranges, single_range(6..11));
        assert_eq!(s.features[1].strand, Strand::Reverse);
        assert_eq!(s.features[0].qualifiers[0].1, "Sample feature A");
    }
}
