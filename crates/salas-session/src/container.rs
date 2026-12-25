//! Contenedor ZIP para sesiones `.grsx`.
//!
//! Las sesiones se leen íntegramente en memoria.
//! No se extraen entradas al sistema de archivos,
//! lo que evita escrituras inesperadas y reduce la
//! superficie de rutas maliciosas.

use std::fs::File;
use std::io::{self, Read, Seek, Write};
use std::path::PathBuf;

use zip::{CompressionMethod, ZipWriter, read::ZipArchive, write::SimpleFileOptions};

#[cfg(test)]
use super::MANIFEST_ENTRY;
use super::SESSION_EXTENSION;

/// Tamaño máximo de una entrada descomprimida (protege de zip bombs).
const MAX_ENTRY_BYTES: u64 = 1 << 30;

fn read_capped(reader: &mut impl Read, limit: u64) -> io::Result<Vec<u8>> {
    let mut bytes = Vec::new();
    reader.take(limit + 1).read_to_end(&mut bytes)?;
    if bytes.len() as u64 > limit {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "entry too large",
        ));
    }
    Ok(bytes)
}

/// Contenedor asociado a una ruta de sesión.
pub struct SessionContainer {
    path: PathBuf,
}

/// Lector genérico de un archivo ZIP ya abierto.
pub struct SessionReader<R: Read + Seek> {
    archive: ZipArchive<R>,
}

impl SessionContainer {
    pub fn open(path: impl Into<PathBuf>) -> io::Result<Self> {
        let path = path.into();

        let extension = path
            .extension()
            .and_then(|extension| extension.to_str())
            .unwrap_or("");

        if !extension.eq_ignore_ascii_case(SESSION_EXTENSION) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                trf!(
                    "The session must have the “.{SESSION_EXTENSION}” extension.",
                    "La sesión debe tener extensión \
                     «.{SESSION_EXTENSION}»."
                ),
            ));
        }

        Ok(Self { path })
    }

    pub fn reader(&self) -> io::Result<SessionReader<File>> {
        let file = File::open(&self.path)?;

        let archive = ZipArchive::new(file)?;

        Ok(SessionReader { archive })
    }
}

impl<R: Read + Seek> SessionReader<R> {
    pub fn contains(&mut self, entry: &str) -> bool {
        self.archive.by_name(entry).is_ok()
    }

    pub fn read_entry(&mut self, entry: &str) -> Result<Vec<u8>, SessionReadError> {
        validate_entry_name(entry)?;

        let mut file =
            self.archive
                .by_name(entry)
                .map_err(|source| SessionReadError::MissingEntry {
                    entry: entry.to_owned(),
                    source,
                })?;

        read_capped(&mut file, MAX_ENTRY_BYTES).map_err(|source| SessionReadError::Io {
            entry: entry.to_owned(),
            source,
        })
    }

    pub fn read_text(&mut self, entry: &str) -> Result<String, SessionReadError> {
        let bytes = self.read_entry(entry)?;

        let text = String::from_utf8(bytes).map_err(|error| SessionReadError::Io {
            entry: entry.to_owned(),
            source: io::Error::new(io::ErrorKind::InvalidData, error),
        })?;

        Ok(text)
    }
}

#[derive(Debug)]
pub enum SessionReadError {
    MissingEntry {
        entry: String,
        source: zip::result::ZipError,
    },

    Io {
        entry: String,
        source: io::Error,
    },
}

impl std::fmt::Display for SessionReadError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::MissingEntry { entry, .. } => formatter.write_str(&trf!(
                "The session does not contain “{entry}”.",
                "La sesión no contiene «{entry}»."
            )),

            Self::Io { entry, source } => formatter.write_str(&trf!(
                "Could not read “{entry}”: {source}.",
                "No se pudo leer «{entry}»: {source}."
            )),
        }
    }
}

impl std::error::Error for SessionReadError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::MissingEntry { source, .. } => Some(source),

            Self::Io { source, .. } => Some(source),
        }
    }
}

pub fn validate_entry_name(entry: &str) -> Result<(), SessionReadError> {
    let invalid = entry.is_empty()
        || entry.starts_with('/')
        || entry.contains('\\')
        || entry
            .split('/')
            .any(|part| part.is_empty() || part == "." || part == "..");

    if invalid {
        return Err(SessionReadError::Io {
            entry: entry.to_owned(),
            source: io::Error::new(
                io::ErrorKind::InvalidInput,
                tr!("Entry path not allowed.", "Ruta de entrada no permitida."),
            ),
        });
    }

    Ok(())
}

/// Escritor incremental para una sesión nueva.
pub struct SessionWriter<W: Write + Seek> {
    writer: ZipWriter<W>,
}

impl<W: Write + Seek> SessionWriter<W> {
    pub fn new(writer: W) -> io::Result<Self> {
        Ok(Self {
            writer: ZipWriter::new(writer),
        })
    }

    pub fn add_text(&mut self, entry: &str, text: &str) -> io::Result<()> {
        validate_entry_name(entry)
            .map_err(|error| io::Error::new(io::ErrorKind::InvalidInput, error.to_string()))?;

        self.writer.start_file(
            entry,
            SimpleFileOptions::default().compression_method(CompressionMethod::Deflated),
        )?;

        self.writer.write_all(text.as_bytes())
    }

    /// Finaliza el ZIP y devuelve el escritor subyacente.
    pub fn finish(self) -> Result<W, zip::result::ZipError> {
        self.writer.finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::io::Cursor;

    const TEST_ENTRY: &str = "documents/document-0000.json";

    fn sample_bytes() -> Vec<u8> {
        let writer = SessionWriter::new(Cursor::new(Vec::new())).unwrap();

        let mut writer = writer;

        writer
            .add_text(TEST_ENTRY, "{\"hello\":\"world\"}\n")
            .unwrap();

        let cursor = writer.finish().unwrap();

        cursor.into_inner()
    }

    fn reader(bytes: Vec<u8>) -> SessionReader<Cursor<Vec<u8>>> {
        let archive = ZipArchive::new(Cursor::new(bytes)).unwrap();

        SessionReader { archive }
    }

    #[test]
    fn write_and_read_round_trip() {
        let bytes = sample_bytes();

        let mut reader = reader(bytes);

        assert!(reader.contains(TEST_ENTRY),);

        let text = reader.read_text(TEST_ENTRY).unwrap();

        assert_eq!(text, "{\"hello\":\"world\"}\n",);
    }

    #[test]
    fn missing_entry_is_reported() {
        let bytes = sample_bytes();

        let mut reader = reader(bytes);

        let error = reader.read_text("missing.json").unwrap_err();

        assert!(matches!(error, SessionReadError::MissingEntry { .. }),);
    }

    #[test]
    fn parent_paths_are_rejected() {
        assert!(validate_entry_name("../evil.json").is_err(),);

        assert!(validate_entry_name("a/../../evil.json").is_err(),);

        assert!(validate_entry_name("/absolute.json").is_err(),);

        assert!(validate_entry_name("a//b.json").is_err(),);
    }

    #[test]
    fn valid_paths_are_accepted() {
        assert!(validate_entry_name(TEST_ENTRY).is_ok(),);

        assert!(validate_entry_name(MANIFEST_ENTRY).is_ok(),);
    }

    #[test]
    fn read_capped_rejects_oversized_entry() {
        assert!(read_capped(&mut &[0u8; 11][..], 10).is_err());
        assert_eq!(read_capped(&mut &[0u8; 10][..], 10).unwrap().len(), 10);
    }
}
