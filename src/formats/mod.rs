pub mod abi;
pub mod alignment;
mod binreader;
pub mod dna;
pub mod embl;
pub mod fasta;
pub mod fastq;
pub mod gck;
pub mod genbank;
pub mod gff3;
pub mod swissprot;
pub mod xdna;

use crate::model::Sequence;
use crate::model::primer::Primer;
use std::fmt;
use std::path::{Path, PathBuf};

#[derive(Debug)]
pub enum ParseError {
    Io(std::io::Error),
    Format {
        line: usize,
        msg: String,
    },
    Unsupported(String),
    Path {
        path: PathBuf,
        source: Box<ParseError>,
    },
}

#[derive(Debug)]
pub struct ImportedSequence {
    pub sequence: Sequence,
    pub primers: Vec<Primer>,
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ParseError::Io(e) => f.write_str(&trf!("read error: {e}", "error de lectura: {e}")),
            ParseError::Format { line, msg } => {
                f.write_str(&trf!("line {line}: {msg}", "línea {line}: {msg}"))
            }
            ParseError::Unsupported(ext) => f.write_str(&trf!(
                "format not supported yet ({ext})",
                "formato no soportado todavía ({ext})"
            )),
            ParseError::Path { path, source } => f.write_str(&trf!(
                "file “{}”: {source}",
                "archivo «{}»: {source}",
                path.display()
            )),
        }
    }
}

impl std::error::Error for ParseError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            ParseError::Io(error) => Some(error),
            ParseError::Path { source, .. } => Some(source.as_ref()),
            ParseError::Format { .. } | ParseError::Unsupported(_) => None,
        }
    }
}

impl From<std::io::Error> for ParseError {
    fn from(e: std::io::Error) -> Self {
        ParseError::Io(e)
    }
}

pub(crate) const FASTA_EXTENSIONS: &[&str] = &["fa", "fasta", "fna", "faa", "fas"];
pub(crate) const GENBANK_EXTENSIONS: &[&str] = &["gb", "gbk", "genbank", "gbff", "ape"];
pub(crate) const EMBL_EXTENSIONS: &[&str] = &["embl"];
pub(crate) const GFF3_EXTENSIONS: &[&str] = &["gff3", "gff"];
pub(crate) const SWISSPROT_EXTENSIONS: &[&str] = &["dat", "sp", "swiss"];
pub(crate) const FASTQ_EXTENSIONS: &[&str] = &["fastq", "fq", "gz"];
pub(crate) const GCK_EXTENSIONS: &[&str] = &["gck"];
pub(crate) const XDNA_EXTENSIONS: &[&str] = &["xdna", "xprt"];
pub(crate) const ABI_EXTENSIONS: &[&str] = &["ab1", "abi"];
/// Lecturas de secuenciación: FASTQ y Sanger.
pub(crate) const READ_EXTENSIONS: &[&str] = &["fastq", "fq", "gz", "ab1", "abi"];

/// Extensions accepted by Open and drag-and-drop.
pub(crate) fn openable_extensions() -> Vec<&'static str> {
    [
        FASTA_EXTENSIONS,
        GENBANK_EXTENSIONS,
        EMBL_EXTENSIONS,
        GFF3_EXTENSIONS,
        SWISSPROT_EXTENSIONS,
        &["dna"],
        GCK_EXTENSIONS,
        XDNA_EXTENSIONS,
        ABI_EXTENSIONS,
    ]
    .concat()
}

pub(crate) fn lowercase_extension(path: &Path) -> String {
    path.extension()
        .and_then(|extension| extension.to_str())
        .unwrap_or("")
        .to_ascii_lowercase()
}

#[cfg(test)]
pub fn read_path(path: &Path) -> Result<Vec<Sequence>, ParseError> {
    Ok(read_imported_path(path)?
        .into_iter()
        .map(|imported| imported.sequence)
        .collect())
}

/// Los formatos de texto no traen cebadores.
fn without_primers(
    parsed: Result<Vec<Sequence>, ParseError>,
) -> Result<Vec<ImportedSequence>, ParseError> {
    parsed.map(|sequences| {
        sequences
            .into_iter()
            .map(|sequence| ImportedSequence {
                sequence,
                primers: Vec::new(),
            })
            .collect()
    })
}

/// Invierte `export::with_primer_features`: las `primer_bind` con `/note="sequence: ..."` pasan a
/// `Primer` (la cola 5′ es lo que sobra de la secuencia sobre el sitio) y salen de las features;
/// las ajenas se quedan. Un primer con varios sitios se importa una vez (nombre y secuencia).
pub fn primers_from_features(sequence: &mut Sequence) -> Vec<Primer> {
    let mut primers: Vec<Primer> = Vec::new();
    sequence.features.retain(|feature| {
        let Some(text) = (feature.kind == "primer_bind")
            .then(|| feature.qualifier("note"))
            .flatten()
            .and_then(|note| note.strip_prefix("sequence: "))
        else {
            return true;
        };
        let text = text.trim();
        if text.is_empty() || !text.bytes().all(|b| b.is_ascii_alphabetic()) {
            return true;
        }
        let site: usize = feature.ranges.iter().map(|r| r.len()).sum();
        let tail_len = if site <= text.len() {
            text.len() - site
        } else {
            0
        };
        if !primers
            .iter()
            .any(|p| p.name == feature.name && p.sequence == text)
        {
            primers.push(Primer {
                name: feature.name.clone(),
                sequence: text.to_owned(),
                tail_len,
                color: None,
            });
        }
        false
    });
    primers
}

/// GenBank y EMBL: los primers exportados vuelven como `Primer`.
fn with_imported_primers(
    parsed: Result<Vec<Sequence>, ParseError>,
) -> Result<Vec<ImportedSequence>, ParseError> {
    parsed.map(|sequences| {
        sequences
            .into_iter()
            .map(|mut sequence| {
                let primers = primers_from_features(&mut sequence);
                ImportedSequence { sequence, primers }
            })
            .collect()
    })
}

pub fn read_imported_path(path: &Path) -> Result<Vec<ImportedSequence>, ParseError> {
    let ext = lowercase_extension(path);

    let result = match ext.as_str() {
        e if FASTA_EXTENSIONS.contains(&e) => {
            let text = std::fs::read_to_string(path).map_err(ParseError::Io)?;
            without_primers(fasta::parse(&text))
        }
        e if GENBANK_EXTENSIONS.contains(&e)
            || EMBL_EXTENSIONS.contains(&e)
            || GFF3_EXTENSIONS.contains(&e) =>
        {
            let text = std::fs::read_to_string(path).map_err(ParseError::Io)?;
            if EMBL_EXTENSIONS.contains(&e) {
                with_imported_primers(embl::parse(&text))
            } else if GFF3_EXTENSIONS.contains(&e) {
                without_primers(gff3::parse(&text))
            } else {
                with_imported_primers(genbank::parse(&text))
            }
        }
        e if SWISSPROT_EXTENSIONS.contains(&e) || e == "txt" => {
            let text = std::fs::read_to_string(path).map_err(ParseError::Io)?;
            let text = text.trim_start_matches('\u{feff}');
            // .txt y .dat son genéricos: solo se aceptan si parecen UniProt.
            if matches!(e, "txt" | "dat") && !text.starts_with("ID   ") {
                Err(ParseError::Unsupported(format!(".{e}")))
            } else {
                without_primers(swissprot::parse(text))
            }
        }
        "dna" => {
            let bytes = std::fs::read(path).map_err(ParseError::Io)?;
            dna::parse(&bytes).map(|mut imported| {
                // SnapGene no guarda nombre: se usa el del archivo.
                imported.sequence.name = path
                    .file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("dna_sequence")
                    .to_string();
                vec![imported]
            })
        }
        e if GCK_EXTENSIONS.contains(&e) || XDNA_EXTENSIONS.contains(&e) => {
            let bytes = std::fs::read(path).map_err(ParseError::Io)?;
            let parsed = if GCK_EXTENSIONS.contains(&e) {
                gck::parse(&bytes)
            } else {
                xdna::parse(&bytes)
            };
            parsed.map(|mut imported| {
                // Un nombre vacío o el genérico de `new_empty` se sustituye por el del archivo.
                if imported.sequence.name.trim().is_empty()
                    || imported.sequence.name == Sequence::new_empty(imported.sequence.kind).name
                {
                    imported.sequence.name = path
                        .file_stem()
                        .and_then(|s| s.to_str())
                        .unwrap_or("sequence")
                        .to_string();
                }
                vec![imported]
            })
        }
        e if ABI_EXTENSIONS.contains(&e) => {
            // For general import, read ABI and extract sequence only (no quality)
            let mut dataset = abi::open_abi(path).map_err(ParseError::Io)?;
            let (sequence, _, _) =
                abi::read_base_calls(&mut *dataset, path).map_err(|e| ParseError::Format {
                    line: 0,
                    msg: e.to_string(),
                })?;
            let mut sequence_data = Sequence::new_empty(crate::model::SeqKind::Dna);
            sequence_data.name = path
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("abi_sequence")
                .to_string();
            sequence_data.residues = sequence;
            Ok(vec![ImportedSequence {
                sequence: sequence_data,
                primers: Vec::new(),
            }])
        }
        other => Err(ParseError::Unsupported(format!(".{other}"))),
    };
    result.map_err(|source| ParseError::Path {
        path: path.to_owned(),
        source: Box::new(source),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_dat_file_that_is_not_uniprot_is_unsupported() {
        let dir = std::env::temp_dir().join(format!("genotools_dat_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("x.dat");
        std::fs::write(&path, "just some data\n1 2 3\n").unwrap();
        let result = read_path(&path);
        std::fs::remove_dir_all(&dir).ok();
        let Err(ParseError::Path { source, .. }) = result else {
            panic!("se esperaba un error");
        };
        assert!(matches!(*source, ParseError::Unsupported(e) if e == ".dat"));
    }

    #[test]
    fn a_uniprot_dat_file_with_a_bom_is_read() {
        let dir = std::env::temp_dir().join(format!("genotools_bom_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("x.dat");
        let entry = "\u{feff}ID   TEST_HUMAN              Reviewed;          10 AA.\nAC   P12345;\nSQ   SEQUENCE   10 AA;  1000 MW;  0000 CRC64;\n     MKTAYIAKQR\n//\n";
        std::fs::write(&path, entry).unwrap();
        let result = read_path(&path);
        std::fs::remove_dir_all(&dir).ok();
        assert_eq!(result.unwrap()[0].residues, "MKTAYIAKQR");
    }

    #[test]
    fn gck_and_xdna_extensions_are_openable() {
        let all = openable_extensions();
        for ext in ["gck", "xdna", "xprt"] {
            assert!(all.contains(&ext), "{ext}");
        }
        let dir = std::env::temp_dir().join(format!("genotools_xdna_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("my plasmid.xdna");
        let mut bytes = vec![0u8; 112];
        bytes[1] = 1;
        bytes[31] = 4;
        bytes.extend(b"ACGT");
        std::fs::write(&path, bytes).unwrap();
        let result = read_path(&path);
        std::fs::remove_dir_all(&dir).ok();
        assert_eq!(result.unwrap()[0].name, "my plasmid");
    }

    #[test]
    fn read_extensions_are_fastq_and_abi() {
        assert_eq!(
            READ_EXTENSIONS,
            [FASTQ_EXTENSIONS, ABI_EXTENSIONS].concat().as_slice()
        );
    }

    fn packet(kind: u8, payload: &[u8]) -> Vec<u8> {
        let mut result = vec![kind];
        result.extend((payload.len() as u32).to_be_bytes());
        result.extend(payload);
        result
    }

    #[test]
    fn dna_import_uses_file_stem_as_name() {
        let dir = std::env::temp_dir().join(format!("genotools_dna_stem_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("my construct.dna");
        let mut bytes = packet(0x09, b"SnapGene\0\x01\0\x0f\0\x14");
        bytes.extend(packet(0x00, b"\x01ACGT"));
        std::fs::write(&path, bytes).unwrap();
        let imported = read_imported_path(&path);
        std::fs::remove_dir_all(&dir).ok();
        let imported = imported.unwrap();
        let seq = &imported[0].sequence;
        assert_eq!(seq.name, "my construct");
        assert!(!seq.warnings.iter().any(|w| w.contains("Untitled")));
    }

    #[test]
    fn ape_extension_opens_as_genbank() {
        assert!(openable_extensions().contains(&"ape"));
        let dir = std::env::temp_dir().join(format!("genotools_ape_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("p.ape");
        std::fs::write(
            &path,
            "LOCUS       pApe   8 bp    DNA     linear SYN 01-JAN-2000\nORIGIN\n        1 acgtacgt\n//\n",
        )
        .unwrap();
        let r = read_imported_path(&path);
        std::fs::remove_dir_all(&dir).ok();
        assert_eq!(r.unwrap()[0].sequence.name, "pApe");
    }

    fn round_trip(sequence: &Sequence, primers: &[Primer], ext: &str) -> ImportedSequence {
        // Un contador por llamada: dos tests con la misma extensión y nº de primers
        // corren en paralelo y compartirían carpeta.
        static NEXT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let dir = std::env::temp_dir().join(format!(
            "genotools_primers_{}_{ext}_{}_{}",
            std::process::id(),
            primers.len(),
            NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join(format!("x.{ext}"));
        let exported = crate::export::with_primer_features(sequence, primers);
        crate::export::write_path(&exported, &path).unwrap();
        let mut imported = read_imported_path(&path);
        std::fs::remove_dir_all(&dir).ok();
        imported.as_mut().unwrap().remove(0)
    }

    fn template() -> Sequence {
        let mut sequence = Sequence::new_empty(crate::model::SeqKind::Dna);
        sequence.name = "t".into();
        sequence.residues = "AAAACCCCGGTTACGATCGATCGGGATTTT".into();
        sequence
    }

    fn primer(name: &str, sequence: &str, tail_len: usize) -> Primer {
        Primer {
            name: name.into(),
            sequence: sequence.into(),
            tail_len,
            color: None,
        }
    }

    #[test]
    fn exported_primers_come_back_as_primers() {
        for ext in ["gb", "embl"] {
            let got = round_trip(&template(), &[primer("P1", "CCCCGGTT", 0)], ext);
            assert_eq!(got.primers, vec![primer("P1", "CCCCGGTT", 0)], "{ext}");
            assert!(got.sequence.features.is_empty(), "{ext}");
        }
    }

    #[test]
    fn primer_tail_survives_the_round_trip() {
        for ext in ["gb", "embl"] {
            let got = round_trip(&template(), &[primer("P1", "GGAATTCCCCGGTT", 6)], ext);
            assert_eq!(
                got.primers,
                vec![primer("P1", "GGAATTCCCCGGTT", 6)],
                "{ext}"
            );
        }
    }

    #[test]
    fn a_foreign_primer_bind_stays_a_feature() {
        let mut sequence = template();
        sequence.features.push(crate::model::Feature {
            name: "ext".into(),
            kind: "primer_bind".into(),
            strand: crate::model::Strand::Forward,
            ranges: crate::model::single_range(0..4),
            qualifiers: vec![("note".into(), "from another tool".into())],
        });
        let got = round_trip(&sequence, &[], "gb");
        assert!(got.primers.is_empty());
        assert_eq!(got.sequence.features.len(), 1);
    }

    #[test]
    fn one_primer_with_two_sites_is_imported_once() {
        let mut sequence = template();
        sequence.residues.push_str("CCCCGGTT");
        let got = round_trip(&sequence, &[primer("P1", "CCCCGGTT", 0)], "gb");
        assert_eq!(got.primers.len(), 1);
        assert!(got.sequence.features.is_empty());
    }
}
