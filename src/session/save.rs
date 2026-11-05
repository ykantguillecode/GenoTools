//! Escritura atómica de sesiones `.grsx`.

use std::fs::File;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use crate::seqview::Document;

use super::{
    MANIFEST_ENTRY,
    container::SessionWriter,
    grsx::StoredDocument,
    manifest::{DocumentRef, SessionManifest},
};

#[derive(Debug)]
pub enum SessionSaveError {
    Io {
        path: PathBuf,
        source: io::Error,
    },

    Serialization {
        path: PathBuf,
        source: serde_json::Error,
    },

    InvalidSession {
        path: Option<PathBuf>,
        message: String,
    },
}

impl std::fmt::Display for SessionSaveError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Io { path, source } => {
                write!(
                    formatter,
                    "No se pudo escribir «{}»: {source}.",
                    path.display(),
                )
            }

            Self::Serialization { path, source } => {
                write!(
                    formatter,
                    "No se pudo serializar la sesión «{}»: {source}.",
                    path.display(),
                )
            }

            Self::InvalidSession { path, message } => {
                if let Some(path) = path {
                    write!(
                        formatter,
                        "No se pudo guardar «{}»: {message}.",
                        path.display(),
                    )
                } else {
                    write!(formatter, "{message}.")
                }
            }
        }
    }
}

impl std::error::Error for SessionSaveError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io { source, .. } => Some(source),

            Self::Serialization { source, .. } => Some(source),

            Self::InvalidSession { .. } => None,
        }
    }
}

pub fn save_session(
    path: impl Into<PathBuf>,
    documents: &[&Document],
    active_document: Option<usize>,
) -> Result<(), SessionSaveError> {
    let path = path.into();

    if documents.is_empty() {
        return Err(SessionSaveError::InvalidSession {
            path: Some(path),
            message: "No hay documentos que guardar.".to_owned(),
        });
    }

    if let Some(active) = active_document {
        if active >= documents.len() {
            return Err(SessionSaveError::InvalidSession {
                path: Some(path),
                message: format!("El documento activo {active} no existe.",),
            });
        }
    }

    let temporary = temporary_path(&path)?;

    let result = write_session(&temporary, documents, active_document);

    match result {
        Ok(()) => {
            if let Err(source) = replace_file(&temporary, &path) {
                let _ = std::fs::remove_file(&temporary);

                return Err(SessionSaveError::Io { path, source });
            }

            Ok(())
        }

        Err(error) => {
            let _ = std::fs::remove_file(&temporary);

            Err(error.with_destination(path))
        }
    }
}

impl SessionSaveError {
    fn with_destination(self, destination: PathBuf) -> Self {
        match self {
            Self::Io { source, .. } => Self::Io {
                path: destination,
                source,
            },
            Self::Serialization { source, .. } => Self::Serialization {
                path: destination,
                source,
            },
            error => error,
        }
    }
}

fn write_session(
    temporary: &Path,
    documents: &[&Document],
    active_document: Option<usize>,
) -> Result<(), SessionSaveError> {
    if let Some(parent) = temporary.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|source| SessionSaveError::Io {
                path: temporary.to_path_buf(),
                source,
            })?;
        }
    }

    let file = File::create(temporary).map_err(|source| SessionSaveError::Io {
        path: temporary.to_path_buf(),
        source,
    })?;

    let mut writer = SessionWriter::new(file).map_err(|source| SessionSaveError::Io {
        path: temporary.to_path_buf(),
        source,
    })?;

    let now = timestamp();

    let mut manifest = SessionManifest::new(now.clone(), now);

    manifest.active_document = active_document;

    for (index, _) in documents.iter().enumerate() {
        manifest.documents.push(DocumentRef {
            id: SessionManifest::document_id(index),

            entry: SessionManifest::document_entry(index),
        });
    }

    manifest
        .validate()
        .map_err(|message| SessionSaveError::InvalidSession {
            path: Some(temporary.to_path_buf()),
            message,
        })?;

    let manifest_json = manifest
        .to_json()
        .map_err(|source| SessionSaveError::Serialization {
            path: temporary.to_path_buf(),
            source,
        })?;

    writer
        .add_text(MANIFEST_ENTRY, &manifest_json)
        .map_err(|source| SessionSaveError::Io {
            path: temporary.to_path_buf(),
            source,
        })?;

    for (index, document) in documents.iter().enumerate() {
        let entry = SessionManifest::document_entry(index);

        let stored = StoredDocument::from_document(document);

        let json = stored
            .to_json()
            .map_err(|source| SessionSaveError::Serialization {
                path: temporary.to_path_buf(),
                source,
            })?;

        writer
            .add_text(&entry, &json)
            .map_err(|source| SessionSaveError::Io {
                path: temporary.to_path_buf(),
                source,
            })?;
    }

    writer.finish().map_err(|source| SessionSaveError::Io {
        path: temporary.to_path_buf(),
        source: io::Error::new(io::ErrorKind::InvalidData, source),
    })?;

    sync_file(temporary).map_err(|source| SessionSaveError::Io {
        path: temporary.to_path_buf(),
        source,
    })?;

    Ok(())
}

fn temporary_path(destination: &Path) -> Result<PathBuf, SessionSaveError> {
    let parent = destination
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));

    let file_name = destination
        .file_name()
        .and_then(|name| name.to_str())
        .unwrap_or("session");

    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|duration| duration.as_nanos())
        .unwrap_or(0);

    let process = std::process::id();

    Ok(parent.join(format!(".{file_name}.{process}.{nanos}.tmp",)))
}

fn replace_file(temporary: &Path, destination: &Path) -> io::Result<()> {
    std::fs::rename(temporary, destination)
}

fn sync_file(path: &Path) -> io::Result<()> {
    let mut file = std::fs::OpenOptions::new().write(true).open(path)?;

    file.sync_all()?;

    file.flush()
}

/// Marca temporal UTC en formato `YYYY-MM-DDTHH:MM:SSZ`.
fn timestamp() -> String {
    let seconds = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|duration| duration.as_secs() as i64)
        .unwrap_or(0);

    let days = seconds.div_euclid(86_400);

    let time_of_day = seconds.rem_euclid(86_400);

    let (year, month, day) = civil_from_days(days);

    let hour = time_of_day / 3_600;

    let minute = (time_of_day % 3_600) / 60;

    let second = time_of_day % 60;

    format!(
        "{year:04}-{month:02}-{day:02}T\
         {hour:02}:{minute:02}:{second:02}Z",
    )
}

fn civil_from_days(days: i64) -> (i64, u32, u32) {
    let shifted = days + 719_468;

    let era = shifted.div_euclid(146_097);

    let day_of_era = shifted.rem_euclid(146_097);

    let year_of_era =
        (day_of_era - day_of_era / 1460 + day_of_era / 36_524 - day_of_era / 146_096) / 365;

    let day_of_year = day_of_era - (365 * year_of_era + year_of_era / 4 - year_of_era / 100);

    let month_index = (5 * day_of_year + 2) / 153;

    let day = day_of_year - (153 * month_index + 2) / 5 + 1;

    let month = if month_index < 10 {
        month_index + 3
    } else {
        month_index - 9
    };

    let year = year_of_era + era * 400 + if month <= 2 { 1 } else { 0 };

    (year, month as u32, day as u32)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::session::container::SessionContainer;

    use crate::model::SeqKind;
    use crate::session::grsx::StoredDocument;

    fn document(name: &str) -> Document {
        let mut sequence = crate::model::Sequence::new_empty(SeqKind::Dna);

        sequence.name = name.to_owned();

        sequence.residues = "ACGT".to_owned();

        Document::new(sequence)
    }

    fn temporary_directory() -> PathBuf {
        let directory =
            std::env::temp_dir().join(format!("gene-rs-session-test-{}", std::process::id(),));

        std::fs::create_dir_all(&directory).unwrap();

        directory
    }

    #[test]
    fn saves_and_replaces_session() {
        let directory = temporary_directory();

        let path = directory.join("round-trip.grsx");

        let first = document("First");

        let second = document("Second");

        save_session(&path, &[&first, &second], Some(1)).unwrap();

        assert!(path.exists(),);

        let mut reader = SessionContainer::open(&path).unwrap().reader().unwrap();

        let manifest_text = reader.read_text(MANIFEST_ENTRY).unwrap();

        let manifest = SessionManifest::from_json(&manifest_text).unwrap();

        assert_eq!(manifest.documents.len(), 2,);

        assert_eq!(manifest.active_document, Some(1),);

        let document_text = reader
            .read_text(&SessionManifest::document_entry(0))
            .unwrap();

        let stored = StoredDocument::from_json(&document_text).unwrap();

        assert_eq!(stored.data.sequence.name, "First",);

        let _ = std::fs::remove_file(&path);

        let _ = std::fs::remove_dir(directory);
    }

    #[test]
    fn empty_session_is_rejected() {
        let directory = temporary_directory();

        let path = directory.join("empty.grsx");

        let error = save_session(&path, &[], None).unwrap_err();

        assert!(matches!(error, SessionSaveError::InvalidSession { .. }),);

        assert!(!path.exists(),);

        let _ = std::fs::remove_dir(directory);
    }

    #[test]
    fn invalid_active_document_is_rejected() {
        let directory = temporary_directory();

        let path = directory.join("invalid-active.grsx");

        let first = document("First");

        let error = save_session(&path, &[&first], Some(1)).unwrap_err();

        assert!(matches!(error, SessionSaveError::InvalidSession { .. }),);

        assert!(!path.exists(),);

        let _ = std::fs::remove_dir(directory);
    }

    #[test]
    fn failed_replacement_preserves_destination_and_cleans_temporary() {
        let directory =
            std::env::temp_dir().join(format!("gene-rs-atomic-save-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let path = directory.join("existing.grsx");
        std::fs::create_dir(&path).unwrap();

        let error = save_session(&path, &[&document("Invalid")], Some(0)).unwrap_err();
        let message = error.to_string();

        assert!(message.contains(&path.display().to_string()));
        assert!(message.contains("directorio") || message.contains("directory"));
        assert!(path.is_dir());

        let temporary_prefix = format!(".{}.", path.file_name().unwrap().to_string_lossy());
        let leftovers: Vec<_> = std::fs::read_dir(&directory)
            .unwrap()
            .filter_map(Result::ok)
            .map(|entry| entry.file_name())
            .filter(|name| name.to_string_lossy().starts_with(&temporary_prefix))
            .collect();
        assert!(leftovers.is_empty());

        let _ = std::fs::remove_dir(&path);
        let _ = std::fs::remove_dir(directory);
    }

    #[test]
    fn timestamp_has_utc_shape() {
        let stamp = timestamp();

        assert_eq!(stamp.len(), 20,);

        assert!(stamp.ends_with('Z'),);

        assert_eq!(&stamp[4..5], "-",);

        assert_eq!(&stamp[10..11], "T",);
    }
}
