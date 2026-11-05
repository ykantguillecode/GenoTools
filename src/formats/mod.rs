pub mod fasta;
pub mod genbank;

use crate::model::Sequence;
use std::fmt;
use std::path::Path;

#[derive(Debug)]
pub enum ParseError {
    Io(std::io::Error),
    Format { line: usize, msg: String },
    Unsupported(String),
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ParseError::Io(e) => write!(f, "error de lectura: {e}"),
            ParseError::Format { line, msg } => write!(f, "línea {line}: {msg}"),
            ParseError::Unsupported(ext) => write!(f, "formato no soportado todavía ({ext})"),
        }
    }
}

impl std::error::Error for ParseError {}

impl From<std::io::Error> for ParseError {
    fn from(e: std::io::Error) -> Self {
        ParseError::Io(e)
    }
}

pub fn read_path(path: &Path) -> Result<Vec<Sequence>, ParseError> {
    let ext = path
        .extension()
        .map(|e| e.to_string_lossy().to_lowercase())
        .unwrap_or_default();

    match ext.as_str() {
        "fa" | "fasta" | "fna" | "faa" | "fas" => {
            let text = std::fs::read_to_string(path)?;
            fasta::parse(&text)
        }
        "gb" | "gbk" | "genbank" | "gbff" => {
            let text = std::fs::read_to_string(path)?;
            genbank::parse(&text)
        }
        other => Err(ParseError::Unsupported(format!(".{other}"))),
    }
}
