//! Xdna (`.xdna`, `.xprt`): formato de DNA Strider y Serial Cloner. Escrito a partir de la
//! especificación de Damien Goutte-Gattat (CC BY-SA 3.0,
//! <https://incenp.org/dvlpt/docs/binary-sequence-formats/index.html>); `.xprt` es el mismo
//! contenedor con tipo 4 (proteína).
//!
//! Se extraen secuencia, tipo (ADN, ARN, proteína), topología, comentario (descripción y
//! nombre) y las features de la sección ampliada de Serial Cloner (nombre, tipo, rango,
//! hebra y calificadores de la descripción). No se extraen salientes (overhangs), colores,
//! la marca de visibilidad ni el origen desplazado (campo de longitud negativa).

use super::binreader::{Reader, format_error, residues};
use super::{ImportedSequence, ParseError};
use crate::model::{Feature, SeqKind, Sequence, Strand, Topology, single_range};

const HEADER_LEN: usize = 112;

fn be32(block: &[u8], at: usize) -> usize {
    u32::from_be_bytes(block[at..at + 4].try_into().unwrap()) as usize
}

/// Saliente: texto con la longitud con signo y después esos residuos.
fn skip_overhang(reader: &mut Reader) -> Result<(), ParseError> {
    let len: i64 = reader.pstring()?.trim().parse().map_err(|_| {
        format_error(tr!(
            "invalid overhang length",
            "longitud de saliente inválida"
        ))
    })?;
    reader.take(len.unsigned_abs().min(usize::MAX as u64) as usize)?;
    Ok(())
}

/// Descripción: primera línea libre (nota) y líneas `clave="valor"`, separadas por `\r`.
fn qualifiers(description: &str) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for line in description.split('\r').filter(|l| !l.is_empty()) {
        match line.split_once('=') {
            Some((key, value)) if value.starts_with('"') => {
                out.push((key.to_owned(), value.trim_matches('"').to_owned()));
            }
            _ if !line.contains('"') => out.push(("note".to_owned(), line.to_owned())),
            _ => {} // calificador mal formado
        }
    }
    out
}

pub fn parse(bytes: &[u8]) -> Result<ImportedSequence, ParseError> {
    let mut reader = Reader::new(bytes);
    let header = reader.take(HEADER_LEN)?;
    if header[0] != 0 {
        return Err(format_error(tr!(
            "unsupported Xdna version",
            "versión de Xdna no soportada"
        )));
    }
    let kind = match header[1] {
        1 | 2 => SeqKind::Dna,
        3 => SeqKind::Rna,
        4 => SeqKind::Protein,
        _ => {
            return Err(format_error(tr!(
                "unknown sequence type",
                "tipo de secuencia desconocido"
            )));
        }
    };
    let topology = if header[2] == 1 {
        Topology::Circular
    } else {
        Topology::Linear
    };
    let (seq_len, origin_offset, comment_len) =
        (be32(header, 28), be32(header, 32), be32(header, 96));

    let residues = residues(reader.take(seq_len)?)?;
    let comment: String = reader
        .take(comment_len)?
        .iter()
        .map(|&b| char::from(b))
        .collect();

    let mut warnings = Vec::new();
    if origin_offset != 0 {
        warnings.push(
            tr!(
                "The file defines an origin other than the first base; it was ignored.",
                "El archivo define un origen distinto de la primera base; se ignoró."
            )
            .to_owned(),
        );
    }

    let mut features = Vec::new();
    if reader.remaining() > 0 {
        reader.u8()?; // marca de la sección ampliada
        skip_overhang(&mut reader)?;
        skip_overhang(&mut reader)?;
        for _ in 0..reader.u8()? {
            let name = reader.pstring()?;
            let description = reader.pstring()?;
            let kind_text = reader.pstring()?;
            let start = reader.pstring()?;
            let end = reader.pstring()?;
            let flags = reader.take(4)?;
            reader.pstring()?; // color
            let forward = flags[0] != 0;
            let (Ok(a), Ok(b)) = (start.trim().parse::<usize>(), end.trim().parse::<usize>())
            else {
                warnings.push(trf!(
                    "Feature “{name}” has unreadable coordinates; skipped.",
                    "La feature «{name}» tiene coordenadas ilegibles; se omitió."
                ));
                continue;
            };
            // Las de la hebra inversa se guardan con inicio y fin intercambiados.
            let (start, end) = if forward { (a, b) } else { (b, a) };
            if start < 1 || start > end || end > residues.len() {
                warnings.push(trf!(
                    "Feature “{name}” has invalid coordinates {a}..{b}; skipped.",
                    "La feature «{name}» tiene coordenadas inválidas {a}..{b}; se omitió."
                ));
                continue;
            }
            features.push(Feature {
                name,
                kind: if kind_text.is_empty() {
                    "misc_feature".to_owned()
                } else {
                    kind_text
                },
                strand: if forward {
                    Strand::Forward
                } else {
                    Strand::Reverse
                },
                ranges: single_range(start - 1..end),
                qualifiers: qualifiers(&description),
            });
        }
    }

    let mut sequence = Sequence::new_empty(kind);
    let first_line = comment.split(['\r', '\n']).next().unwrap_or("").trim();
    if !first_line.is_empty() {
        sequence.name = first_line.to_owned();
    }
    sequence.description = comment;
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

    fn ps(out: &mut Vec<u8>, s: &str) {
        out.push(s.len() as u8);
        out.extend(s.as_bytes());
    }

    /// (nombre, descripción, tipo, inicio, fin, adelante)
    type F<'a> = (&'a str, &'a str, &'a str, &'a str, &'a str, bool);

    fn build(
        seq_type: u8,
        circular: bool,
        seq: &str,
        comment: &str,
        feats: Option<&[F]>,
    ) -> Vec<u8> {
        let mut out = vec![0u8; HEADER_LEN];
        out[1] = seq_type;
        out[2] = circular as u8;
        out[28..32].copy_from_slice(&(seq.len() as u32).to_be_bytes());
        out[96..100].copy_from_slice(&(comment.len() as u32).to_be_bytes());
        out[111] = 0xFF;
        out.extend(seq.as_bytes());
        out.extend(comment.as_bytes());
        if let Some(feats) = feats {
            out.push(0);
            ps(&mut out, "0");
            ps(&mut out, "-2");
            out.extend(b"AA");
            out.push(feats.len() as u8);
            for &(n, d, t, s, e, fwd) in feats {
                for field in [n, d, t, s, e] {
                    ps(&mut out, field);
                }
                out.extend([fwd as u8, 1, 1, 1]);
                ps(&mut out, "1,2,3,");
            }
        }
        out
    }

    #[test]
    fn parses_dna_with_features() {
        let bytes = build(
            1,
            true,
            "acgtacgtac",
            "My plasmid\rrest",
            Some(&[
                ("A", "note one\rgene=\"bla\"", "CDS", "2", "5", true),
                ("B", "", "", "9", "4", false),
                ("bad", "", "", "x", "4", true),
                ("far", "", "", "1", "99", true),
            ]),
        );
        let s = parse(&bytes).unwrap().sequence;
        assert_eq!((s.kind, s.topology), (SeqKind::Dna, Topology::Circular));
        assert_eq!(s.residues, "acgtacgtac");
        assert_eq!(s.name, "My plasmid");
        assert_eq!(s.features.len(), 2);
        assert_eq!(s.features[0].ranges, single_range(1..5));
        assert_eq!(
            s.features[0].qualifiers,
            [
                ("note".into(), "note one".into()),
                ("gene".into(), "bla".into())
            ]
        );
        assert_eq!(s.features[1].strand, Strand::Reverse);
        assert_eq!(s.features[1].ranges, single_range(3..9));
        assert_eq!(s.features[1].kind, "misc_feature");
        assert_eq!(s.warnings.len(), 2);
    }

    #[test]
    fn protein_and_plain_files_without_annotation_section() {
        let s = parse(&build(4, false, "MKT", "", None)).unwrap().sequence;
        assert_eq!(s.kind, SeqKind::Protein);
        assert!(s.features.is_empty());
        assert_eq!(
            parse(&build(3, false, "ACGU", "c", None))
                .unwrap()
                .sequence
                .kind,
            SeqKind::Rna
        );
        assert!(parse(&build(9, false, "ACGT", "", None)).is_err());
    }

    #[test]
    fn every_truncation_is_an_error_without_panic() {
        let bytes = build(
            1,
            false,
            "ACGTAC",
            "cm",
            Some(&[("A", "d", "CDS", "1", "3", true)]),
        );
        for n in 0..bytes.len() {
            // Cortar justo tras el comentario deja un archivo básico válido.
            assert_eq!(parse(&bytes[..n]).is_ok(), n == HEADER_LEN + 6 + 2, "n={n}");
        }
        assert!(parse(&bytes).is_ok());
    }

    #[test]
    fn absurd_declared_lengths_are_rejected() {
        for at in [28, 96] {
            let mut bytes = build(1, false, "ACGT", "x", None);
            bytes[at..at + 4].copy_from_slice(&u32::MAX.to_be_bytes());
            assert!(parse(&bytes).is_err());
        }
        let mut bytes = build(1, false, "ACGT", "", Some(&[]));
        let at = bytes.len() - 4; // el '2' de "-2": el saliente izquierdo pide 9 bytes
        bytes[at] = b'9';
        assert!(parse(&bytes).is_err());
    }

    fn real(file: &str) -> Option<Sequence> {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../muestras/binarios/xdna")
            .join(file);
        std::fs::read(path)
            .ok()
            .map(|b| parse(&b).unwrap().sequence)
    }

    #[test]
    #[ignore = "usa muestras/binarios/xdna (no están en CI)"]
    fn real_xdna_samples_open() {
        for (file, topology, name, kind) in [
            (
                "sample-a.xdna",
                Topology::Linear,
                "Sample sequence A",
                SeqKind::Dna,
            ),
            (
                "sample-b.xdna",
                Topology::Circular,
                "Sample sequence B",
                SeqKind::Dna,
            ),
            (
                "sample-c.xprt",
                Topology::Linear,
                "Sample Sequence C",
                SeqKind::Protein,
            ),
        ] {
            let Some(s) = real(file) else { return };
            assert_eq!(
                (s.topology, s.name.as_str(), s.kind),
                (topology, name, kind),
                "{file}"
            );
            assert!(s.warnings.is_empty(), "{file}: {:?}", s.warnings);
            assert!(!s.residues.is_empty() && s.features.len() == 2, "{file}");
            if kind == SeqKind::Dna {
                assert!(
                    s.residues.bytes().all(|b| b"acgtACGT".contains(&b)),
                    "{file}"
                );
            }
        }
        let a = real("sample-a.xdna").unwrap();
        assert_eq!(a.features[0].name, "FeatureA");
        assert_eq!(a.features[0].kind, "promoter");
        assert_eq!(a.features[0].ranges, single_range(49..150));
        assert_eq!(a.features[1].kind, "misc_binding");
    }
}
