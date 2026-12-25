//! Pruebas movidas de salas-session (necesitan `ui::seqview::Document`).

use std::path::PathBuf;

use crate::ui::seqview::StoredDocumentExt;
use salas_session::container::SessionWriter;
use salas_session::grsx::StoredDocument;
use salas_session::load::SessionLoadError;
use salas_session::manifest::SessionManifest;
use salas_session::{MANIFEST_ENTRY, load_session};

use crate::model::SeqKind;
use crate::ui::seqview::{Document, save_documents};
fn document(name: &str) -> Document {
    let mut sequence = crate::model::Sequence::new_empty(SeqKind::Dna);

    sequence.name = name.to_owned();

    sequence.residues = "ACGTACGT".to_owned();

    Document::new(sequence)
}

fn temporary_directory() -> PathBuf {
    static NEXT_DIRECTORY: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

    let id = NEXT_DIRECTORY.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let directory =
        std::env::temp_dir().join(format!("salas-load-test-{}-{id}", std::process::id()));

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
        "application":"Salas",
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
