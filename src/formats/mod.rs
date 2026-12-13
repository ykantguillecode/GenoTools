pub mod abi;
pub mod dna;
pub mod fasta;
pub mod fastq;
pub mod genbank;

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
pub(crate) const GENBANK_EXTENSIONS: &[&str] = &["gb", "gbk", "genbank", "gbff"];

/// Extensions accepted by Open and drag-and-drop.
pub(crate) fn openable_extensions() -> Vec<&'static str> {
    [FASTA_EXTENSIONS, GENBANK_EXTENSIONS, &["dna", "ab1", "abi"]].concat()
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

pub fn read_imported_path(path: &Path) -> Result<Vec<ImportedSequence>, ParseError> {
    let ext = path
        .extension()
        .map(|e| e.to_string_lossy().to_lowercase())
        .unwrap_or_default();

    let result = match ext.as_str() {
        e if FASTA_EXTENSIONS.contains(&e) => {
            let text = std::fs::read_to_string(path).map_err(ParseError::Io)?;
            fasta::parse(&text).map(|sequences| {
                sequences
                    .into_iter()
                    .map(|sequence| ImportedSequence {
                        sequence,
                        primers: Vec::new(),
                    })
                    .collect()
            })
        }
        e if GENBANK_EXTENSIONS.contains(&e) => {
            let text = std::fs::read_to_string(path).map_err(ParseError::Io)?;
            genbank::parse(&text).map(|sequences| {
                sequences
                    .into_iter()
                    .map(|sequence| ImportedSequence {
                        sequence,
                        primers: Vec::new(),
                    })
                    .collect()
            })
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
        "ab1" | "abi" => {
            // For general import, read ABI and extract sequence only (no quality)
            let mut dataset = abi::open_abi(path).map_err(ParseError::Io)?;
            let (sequence, _, _) =
                abi::read_base_calls(&mut *dataset, path).map_err(|e| ParseError::Format {
                    line: 0,
                    msg: e.to_string(),
                })?;
            use crate::model::Sequence;
            use crate::model::Topology;
            Ok(vec![ImportedSequence {
                sequence: Sequence {
                    methylation: Default::default(),
                    name: path
                        .file_stem()
                        .and_then(|s| s.to_str())
                        .unwrap_or("abi_sequence")
                        .to_string(),
                    description: String::new(),
                    residues: sequence,
                    kind: crate::model::SeqKind::Dna,
                    topology: Topology::Linear,
                    features: Vec::new(),
                    warnings: Vec::new(),
                },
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
    fn dna_import_uses_file_stem_as_name() {
        let path = Path::new(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/construct 273 HA-NLS-control DARPin-SPOP.dna"
        ));
        let imported = read_imported_path(path).unwrap();
        let seq = &imported[0].sequence;
        assert_eq!(seq.name, "construct 273 HA-NLS-control DARPin-SPOP");
        assert!(!seq.warnings.iter().any(|w| w.contains("Untitled")));
    }
}
