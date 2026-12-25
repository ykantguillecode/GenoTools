//! Pruebas movidas de salas-session (necesitan `ui::seqview::Document`).

use std::path::PathBuf;

use salas_session::container::SessionContainer;
use salas_session::grsx::StoredDocument;
use salas_session::manifest::SessionManifest;
use salas_session::{MANIFEST_ENTRY, SessionSaveError};

use crate::model::SeqKind;
use crate::ui::seqview::{Document, save_documents};

fn document(name: &str) -> Document {
    let mut sequence = crate::model::Sequence::new_empty(SeqKind::Dna);

    sequence.name = name.to_owned();

    sequence.residues = "ACGT".to_owned();

    Document::new(sequence)
}

fn temporary_directory() -> PathBuf {
    static NEXT_DIRECTORY: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

    let id = NEXT_DIRECTORY.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let directory =
        std::env::temp_dir().join(format!("salas-session-test-{}-{id}", std::process::id()));

    std::fs::create_dir_all(&directory).unwrap();

    directory
}

#[test]
fn saves_and_replaces_session() {
    let directory = temporary_directory();

    let path = directory.join("round-trip.grsx");

    let first = document("First");

    let second = document("Second");

    save_documents(&path, &[&first, &second], Some(1), &[]).unwrap();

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

    let error = save_documents(&path, &[], None, &[]).unwrap_err();

    assert!(matches!(error, SessionSaveError::InvalidSession { .. }),);

    assert!(!path.exists(),);

    let _ = std::fs::remove_dir(directory);
}

#[test]
fn invalid_active_document_is_rejected() {
    let directory = temporary_directory();

    let path = directory.join("invalid-active.grsx");

    let first = document("First");

    let error = save_documents(&path, &[&first], Some(1), &[]).unwrap_err();

    assert!(matches!(error, SessionSaveError::InvalidSession { .. }),);

    assert!(!path.exists(),);

    let _ = std::fs::remove_dir(directory);
}

#[test]
fn failed_replacement_preserves_destination_and_cleans_temporary() {
    let directory = std::env::temp_dir().join(format!("salas-atomic-save-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    let path = directory.join("existing.grsx");
    std::fs::create_dir(&path).unwrap();

    let error = save_documents(&path, &[&document("Invalid")], Some(0), &[]).unwrap_err();
    let message = error.to_string();

    assert!(message.contains(&path.display().to_string()));
    // El texto del sistema varía (Windows: «Access is denied»).
    assert!(matches!(error, SessionSaveError::Io { .. }));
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
