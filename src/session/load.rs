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

#[cfg(test)]
mod tests {
    use super::*;

    use crate::model::SeqKind;
    use crate::session::MANIFEST_ENTRY;
    use crate::session::container::SessionWriter;
    use crate::ui::seqview::{Document, save_documents};
    fn document(name: &str) -> Document {
        let mut sequence = crate::model::Sequence::new_empty(SeqKind::Dna);

        sequence.name = name.to_owned();

        sequence.residues = "ACGTACGT".to_owned();

        Document::new(sequence)
    }

    fn temporary_directory() -> PathBuf {
        static NEXT_DIRECTORY: std::sync::atomic::AtomicUsize =
            std::sync::atomic::AtomicUsize::new(0);

        let id = NEXT_DIRECTORY.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let directory =
            std::env::temp_dir().join(format!("genotools-load-test-{}-{id}", std::process::id()));

        std::fs::create_dir_all(&directory).unwrap();

        directory
    }

    #[test]
    fn loads_saved_session() {
        let directory = temporary_directory();

        let path = directory.join("load.grsx");

        let first = document("First");

        let second = document("Second");

        save_documents(&path, &[&first, &second], Some(1), &[]).unwrap();

        let loaded = load_session(&path).unwrap();

        assert_eq!(loaded.documents.len(), 2,);

        assert_eq!(loaded.active_document, Some(1),);

        assert_eq!(loaded.documents[0].data.sequence.name, "First",);

        assert_eq!(loaded.documents[1].data.sequence.name, "Second",);

        for document in &loaded.documents {
            assert!(!Document::from_stored(document.clone()).is_dirty(),);
        }

        let _ = std::fs::remove_file(&path);

        let _ = std::fs::remove_dir(directory);
    }

    #[test]
    fn rejects_missing_manifest() {
        let directory = temporary_directory();

        let path = directory.join("no-manifest.grsx");

        let first = document("First");

        save_documents(&path, &[&first], None, &[]).unwrap();

        let mut writer = SessionWriter::new(std::fs::File::create(&path).unwrap()).unwrap();

        writer
            .add_text("documents/document-0000.json", "{}")
            .unwrap();

        writer.finish().unwrap();

        let error = match load_session(&path) {
            Ok(_) => {
                panic!("La sesión inválida se cargó correctamente.");
            }

            Err(error) => error,
        };
        assert!(matches!(error, SessionLoadError::Invalid { .. }),);

        let _ = std::fs::remove_file(&path);

        let _ = std::fs::remove_dir(directory);
    }

    #[test]
    fn rejects_missing_document_entry() {
        let directory = temporary_directory();

        let path = directory.join("missing-doc.grsx");

        let first = document("First");

        save_documents(&path, &[&first], None, &[]).unwrap();

        let manifest_json = r#"{
            "format":"genotools-session",
            "version":1,
            "created_at":"2026-01-01T00:00:00Z",
            "modified_at":"2026-01-01T00:00:00Z",
            "application":"GenoTools",
            "documents":[
                {
                    "id":"document-0000",
                    "entry":"documents/document-0000.json"
                },
                {
                    "id":"document-0001",
                    "entry":"documents/document-0001.json"
                }
            ],
            "active_document":0
        }"#;

        let document_json = r#"{
            "data":{
                "sequence":{
                    "name":"First",
                    "description":"",
                    "kind":"Dna",
                    "topology":"Linear",
                    "residues":"ACGT",
                    "features":[]
                },
                "primers":[],
                "reaction":{
                    "oligo_nm":50.0,
                    "mono_mm":50.0,
                    "mg_mm":1.5,
                    "dntp_mm":0.6
                }
            },
            "storage":{
                "source":null,
                "save_path":null,
                "export_path":null
            }
        }"#;

        let mut writer = SessionWriter::new(std::fs::File::create(&path).unwrap()).unwrap();

        writer.add_text(MANIFEST_ENTRY, manifest_json).unwrap();

        writer
            .add_text("documents/document-0000.json", document_json)
            .unwrap();

        writer.finish().unwrap();

        let error = match load_session(&path) {
            Ok(_) => {
                panic!("La sesión inválida se cargó correctamente.");
            }

            Err(error) => error,
        };

        assert!(matches!(error, SessionLoadError::Invalid { .. }),);

        let _ = std::fs::remove_file(&path);

        let _ = std::fs::remove_dir(directory);
    }

    #[test]
    fn rejects_invalid_document_json() {
        let directory = temporary_directory();

        let path = directory.join("bad-doc.grsx");

        let manifest_json = r#"{
            "format":"genotools-session",
            "version":1,
            "created_at":"2026-01-01T00:00:00Z",
            "modified_at":"2026-01-01T00:00:00Z",
            "application":"GenoTools",
            "documents":[
                {
                    "id":"document-0000",
                    "entry":"documents/document-0000.json"
                }
            ],
            "active_document":null
        }"#;

        let mut writer = SessionWriter::new(std::fs::File::create(&path).unwrap()).unwrap();

        writer.add_text(MANIFEST_ENTRY, manifest_json).unwrap();

        writer
            .add_text("documents/document-0000.json", "{ not json")
            .unwrap();

        writer.finish().unwrap();

        let error = match load_session(&path) {
            Ok(_) => {
                panic!("La sesión inválida se cargó correctamente.");
            }

            Err(error) => error,
        };
        assert!(matches!(error, SessionLoadError::Document { .. }),);

        let _ = std::fs::remove_file(&path);

        let _ = std::fs::remove_dir(directory);
    }

    #[test]
    fn a_corrupt_ancestor_is_dropped_and_counted() {
        let directory = temporary_directory();

        let path = directory.join("bad-ancestor.grsx");

        let manifest_json = format!(
            r#"{{
            "format":"genotools-session",
            "version":1,
            "created_at":"2026-01-01T00:00:00Z",
            "modified_at":"2026-01-01T00:00:00Z",
            "application":"GenoTools",
            "documents":[{{"id":"{}","entry":"{}"}}],
            "active_document":null,
            "ancestors":[{{"uid":"a","entry":"{}"}}]
        }}"#,
            SessionManifest::document_id(0),
            SessionManifest::document_entry(0),
            SessionManifest::ancestor_entry(0)
        );

        let mut writer = SessionWriter::new(std::fs::File::create(&path).unwrap()).unwrap();

        writer.add_text(MANIFEST_ENTRY, &manifest_json).unwrap();

        writer
            .add_text(
                &SessionManifest::document_entry(0),
                &StoredDocument::from_document(&document("Main"))
                    .to_json()
                    .unwrap(),
            )
            .unwrap();

        writer
            .add_text(&SessionManifest::ancestor_entry(0), "{ not json")
            .unwrap();

        writer.finish().unwrap();

        let loaded = load_session(&path).unwrap();

        assert_eq!(loaded.documents.len(), 1);

        assert!(loaded.ancestors.is_empty());

        assert_eq!(loaded.dropped_ancestors, 1);

        let _ = std::fs::remove_file(&path);

        let _ = std::fs::remove_dir(directory);
    }
}
