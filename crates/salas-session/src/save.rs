//! Escritura atómica de sesiones `.grsx`.

use std::fs::File;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use crate::time::utc_timestamp;

use super::{
    MANIFEST_ENTRY,
    container::SessionWriter,
    grsx::{AncestorBlob, StoredDocument},
    manifest::{AncestorRef, DocumentRef, SessionManifest},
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
            Self::Io { path, source } => formatter.write_str(&trf!(
                "Could not write “{}”: {source}.",
                "No se pudo escribir «{}»: {source}.",
                path.display()
            )),

            Self::Serialization { path, source } => formatter.write_str(&trf!(
                "Could not serialize the session “{}”: {source}.",
                "No se pudo serializar la sesión «{}»: {source}.",
                path.display()
            )),

            Self::InvalidSession { path, message } => {
                if let Some(path) = path {
                    formatter.write_str(&trf!(
                        "Could not save “{}”: {message}.",
                        "No se pudo guardar «{}»: {message}.",
                        path.display()
                    ))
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

/// Guarda una sesión a partir de snapshots ya preparados.
///
/// El autoguardado construye los snapshots en el frame y deja aquí la
/// serialización y la escritura, que son la parte lenta.
pub fn save_session(
    path: impl Into<PathBuf>,
    documents: &[StoredDocument],
    active_document: Option<usize>,
    ancestors: &[AncestorBlob],
) -> Result<(), SessionSaveError> {
    let path = path.into();

    if documents.is_empty() {
        return Err(SessionSaveError::InvalidSession {
            path: Some(path),
            message: tr!(
                "There are no documents to save.",
                "No hay documentos que guardar."
            )
            .to_owned(),
        });
    }

    if let Some(active) = active_document
        && active >= documents.len()
    {
        return Err(SessionSaveError::InvalidSession {
            path: Some(path),
            message: trf!(
                "The active document {active} does not exist.",
                "El documento activo {active} no existe."
            ),
        });
    }

    let temporary = temporary_path(&path)?;

    let result = write_session(&temporary, documents, active_document, ancestors);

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
    documents: &[StoredDocument],
    active_document: Option<usize>,
    ancestors: &[AncestorBlob],
) -> Result<(), SessionSaveError> {
    if let Some(parent) = temporary.parent()
        && !parent.as_os_str().is_empty()
    {
        std::fs::create_dir_all(parent).map_err(|source| SessionSaveError::Io {
            path: temporary.to_path_buf(),
            source,
        })?;
    }

    let file = File::create(temporary).map_err(|source| SessionSaveError::Io {
        path: temporary.to_path_buf(),
        source,
    })?;

    let mut writer = SessionWriter::new(file).map_err(|source| SessionSaveError::Io {
        path: temporary.to_path_buf(),
        source,
    })?;

    let now = utc_timestamp();

    let mut manifest = SessionManifest::new(now.clone(), now);

    manifest.active_document = active_document;

    for (index, _) in documents.iter().enumerate() {
        manifest.documents.push(DocumentRef {
            id: SessionManifest::document_id(index),

            entry: SessionManifest::document_entry(index),
        });
    }

    for (index, ancestor) in ancestors.iter().enumerate() {
        manifest.ancestors.push(AncestorRef {
            uid: ancestor.uid.clone(),

            entry: SessionManifest::ancestor_entry(index),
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

        let json = document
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

    for (index, ancestor) in ancestors.iter().enumerate() {
        let json = serde_json::to_string_pretty(&ancestor.data).map_err(|source| {
            SessionSaveError::Serialization {
                path: temporary.to_path_buf(),
                source,
            }
        })?;

        writer
            .add_text(&SessionManifest::ancestor_entry(index), &json)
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
