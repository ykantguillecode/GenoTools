//! Lectura y validación de sesiones `.grsx`.

use std::path::{Path, PathBuf};

use super::{
    MANIFEST_ENTRY,
    container::{SessionContainer, SessionReadError, SessionReader},
    grsx::{AncestorBlob, StoredDocument},
    manifest::SessionManifest,
};

/// Sesión válida, lista para incorporarse a la aplicación.
pub struct LoadedSession {
    pub documents: Vec<StoredDocument>,

    pub active_document: Option<usize>,

    pub ancestors: Vec<AncestorBlob>,

    /// Ancestros ausentes o corruptos que se descartaron al cargar.
    pub dropped_ancestors: usize,
}

#[derive(Debug)]
pub enum SessionLoadError {
    Open {
        path: PathBuf,
        source: std::io::Error,
    },

    Read {
        path: PathBuf,
        source: SessionReadError,
    },

    Manifest {
        path: PathBuf,
        source: serde_json::Error,
    },

    Document {
        path: PathBuf,
        entry: String,
        source: serde_json::Error,
    },

    Invalid {
        path: PathBuf,
        message: String,
    },
}

impl std::fmt::Display for SessionLoadError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Open { path, source } => formatter.write_str(&trf!(
                "Could not open “{}”: {source}.",
                "No se pudo abrir «{}»: {source}.",
                path.display()
            )),

            Self::Read { path, source } => formatter.write_str(&trf!(
                "Could not read “{}”: {source}.",
                "No se pudo leer «{}»: {source}.",
                path.display()
            )),

            Self::Manifest { path, source } => formatter.write_str(&trf!(
                "The manifest of “{}” is not valid: {source}.",
                "El manifiesto de «{}» no es válido: {source}.",
                path.display()
            )),

            Self::Document {
                path,
                entry,
                source,
            } => formatter.write_str(&trf!(
                "The document “{entry}” in “{}” is not valid: {source}.",
                "El documento «{entry}» de «{}» no es válido: {source}.",
                path.display()
            )),

            Self::Invalid { path, message } => formatter.write_str(&trf!(
                "The session “{}” is not valid: {message}.",
                "La sesión «{}» no es válida: {message}.",
                path.display()
            )),
        }
    }
}

impl std::error::Error for SessionLoadError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Open { source, .. } => Some(source),

            Self::Read { source, .. } => Some(source),

            Self::Manifest { source, .. } => Some(source),

            Self::Document { source, .. } => Some(source),

            Self::Invalid { .. } => None,
        }
    }
}

pub fn load_session(path: impl Into<PathBuf>) -> Result<LoadedSession, SessionLoadError> {
    let path = path.into();

    let container =
        SessionContainer::open(path.clone()).map_err(|source| SessionLoadError::Open {
            path: path.to_path_buf(),
            source,
        })?;

    let mut reader = container
        .reader()
        .map_err(|source| SessionLoadError::Open {
            path: path.to_path_buf(),
            source,
        })?;

    let manifest = read_manifest(&mut reader, &path)?;

    manifest
        .validate()
        .map_err(|message| SessionLoadError::Invalid {
            path: path.to_path_buf(),
            message,
        })?;

    let mut documents = Vec::with_capacity(manifest.documents.len());

    for document in &manifest.documents {
        let mut stored = read_document(&mut reader, &path, &document.entry)?;

        stored.data = stored
            .validated_data()
            .map_err(|message| SessionLoadError::Invalid {
                path: path.to_path_buf(),
                message,
            })?;

        documents.push(stored);
    }

    // Un ancestro ausente o corrupto no impide abrir la sesión: se descarta y se cuenta.
    let ancestors: Vec<AncestorBlob> = manifest
        .ancestors
        .iter()
        .filter_map(|ancestor| {
            let text = reader.read_text(&ancestor.entry).ok()?;
            let data = serde_json::from_str(&text).ok()?;
            let stored = StoredDocument {
                data,
                storage: Default::default(),
                workspace: None,
            };

            Some(AncestorBlob {
                uid: ancestor.uid.clone(),
                data: stored.validated_data().ok()?,
            })
        })
        .collect();

    Ok(LoadedSession {
        documents,

        dropped_ancestors: manifest.ancestors.len() - ancestors.len(),

        ancestors,

        active_document: manifest.active_document,
    })
}

fn read_manifest<R: std::io::Read + std::io::Seek>(
    reader: &mut SessionReader<R>,
    path: &Path,
) -> Result<SessionManifest, SessionLoadError> {
    if !reader.contains(MANIFEST_ENTRY) {
        return Err(SessionLoadError::Invalid {
            path: path.to_path_buf(),
            message: trf!(
                "“{MANIFEST_ENTRY}” is missing.",
                "Falta «{MANIFEST_ENTRY}»."
            ),
        });
    }

    let text = reader
        .read_text(MANIFEST_ENTRY)
        .map_err(|source| SessionLoadError::Read {
            path: path.to_path_buf(),
            source,
        })?;

    SessionManifest::from_json(&text).map_err(|source| SessionLoadError::Manifest {
        path: path.to_path_buf(),
        source,
    })
}

fn read_document<R: std::io::Read + std::io::Seek>(
    reader: &mut SessionReader<R>,
    path: &Path,
    entry: &str,
) -> Result<StoredDocument, SessionLoadError> {
    if !reader.contains(entry) {
        return Err(SessionLoadError::Invalid {
            path: path.to_path_buf(),
            message: trf!(
                "The document “{entry}” is missing.",
                "Falta el documento «{entry}»."
            ),
        });
    }

    let text = reader
        .read_text(entry)
        .map_err(|source| SessionLoadError::Read {
            path: path.to_path_buf(),
            source,
        })?;

    StoredDocument::from_json(&text).map_err(|source| SessionLoadError::Document {
        path: path.to_path_buf(),
        entry: entry.to_owned(),
        source,
    })
}
