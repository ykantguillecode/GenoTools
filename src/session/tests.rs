//! Pruebas de integración del formato `.grsx`.

use std::path::PathBuf;

use crate::analysis::tm::TmParams;
use crate::model::primer::Primer;
use crate::model::{DocumentData, Feature, SeqKind, Strand, Topology};
use crate::seqview::Document;

use super::{load_session, save_session};

use crate::session::container::SessionWriter;
use crate::session::grsx::StoredDocument;

fn temporary_directory() -> PathBuf {
    let directory =
        std::env::temp_dir().join(format!("gene-rs-session-it-{}", std::process::id(),));

    std::fs::create_dir_all(&directory).unwrap();

    directory
}

fn sequence(name: &str) -> crate::model::Sequence {
    let mut sequence = crate::model::Sequence::new_empty(SeqKind::Dna);

    sequence.name = name.to_owned();

    sequence.description = format!("Secuencia de prueba: {name}",);

    sequence.topology = Topology::Circular;

    sequence.residues = "ATGAAACCCTTTGGGCCCTAA".to_owned();

    sequence.features.push(Feature {
        name: "CDS".to_owned(),
        kind: "CDS".to_owned(),
        strand: Strand::Forward,
        ranges: vec![0..9],
        qualifiers: vec![
            ("label".to_owned(), "CDS".to_owned()),
            ("gene".to_owned(), "test_gene".to_owned()),
        ],
    });

    sequence
}

fn primer(name: &str) -> Primer {
    Primer {
        name: name.to_owned(),

        sequence: "GGGGAATTCATGAAACCC".to_owned(),

        tail_len: 9,

        color: Some([120, 190, 80]),
    }
}

fn document(name: &str) -> Document {
    let mut data = DocumentData::new(sequence(name));

    data.primers.push(primer("Forward"));

    data.primers.push(Primer {
        name: "Reverse".to_owned(),

        sequence: "TTTGGGCCCTAA".to_owned(),

        tail_len: 0,

        color: None,
    });

    data.reaction = TmParams {
        oligo_nm: 250.0,
        mono_mm: 75.0,
        mg_mm: 2.0,
        dntp_mm: 0.8,
    };

    Document::from_data(data)
}

#[test]
fn session_round_trip_preserves_documents() {
    let directory = temporary_directory();

    let path = directory.join("round-trip.grsx");

    let first = document("First");

    let second = document("Second");

    let mut third = document("Third");

    third.storage.source = Some(PathBuf::from("/tmp/source.gb"));

    third.storage.export_path = Some(PathBuf::from("/tmp/export.gb"));

    save_session(&path, &[&first, &second, &third], Some(2)).unwrap();

    let loaded = load_session(&path).unwrap();

    assert_eq!(loaded.documents.len(), 3,);

    assert_eq!(loaded.active_document, Some(2),);

    for (index, original) in [&first, &second, &third].into_iter().enumerate() {
        let restored = &loaded.documents[index];

        assert_eq!(restored.data.sequence.name, original.data.sequence.name,);

        assert_eq!(
            restored.data.sequence.description,
            original.data.sequence.description,
        );

        assert_eq!(
            restored.data.sequence.residues,
            original.data.sequence.residues,
        );

        assert_eq!(restored.data.sequence.topology, Topology::Circular,);

        assert_eq!(
            restored.data.sequence.features,
            original.data.sequence.features,
        );

        assert_eq!(restored.data.primers, original.data.primers,);

        assert_eq!(restored.data.reaction, original.data.reaction,);

        assert!(!restored.is_dirty(),);
    }

    assert_eq!(
        loaded.documents[2].storage.source,
        Some(PathBuf::from("/tmp/source.gb")),
    );

    assert_eq!(
        loaded.documents[2].storage.export_path,
        Some(PathBuf::from("/tmp/export.gb")),
    );

    let _ = std::fs::remove_file(&path);

    let _ = std::fs::remove_dir(directory);
}

#[test]
fn edited_session_restores_clean_state() {
    let directory = temporary_directory();

    let path = directory.join("edited.grsx");

    let mut original = document("Edited");

    original.mark_saved();

    original.data.primers.push(primer("Additional"));

    original.data.reaction.oligo_nm = 500.0;

    save_session(&path, &[&original], Some(0)).unwrap();

    let loaded = load_session(&path).unwrap();

    let restored = &loaded.documents[0];

    assert_eq!(restored.data.primers.len(), 3,);

    assert_eq!(restored.data.reaction.oligo_nm, 500.0,);

    assert!(!restored.is_dirty(),);

    let _ = std::fs::remove_file(&path);

    let _ = std::fs::remove_dir(directory);
}

#[test]
fn session_does_not_persist_warnings() {
    let directory = temporary_directory();

    let path = directory.join("warnings.grsx");

    let mut original = document("Warnings");

    original
        .data
        .sequence
        .warnings
        .push("Aviso temporal de ejecución".to_owned());

    save_session(&path, &[&original], Some(0)).unwrap();

    let loaded = load_session(&path).unwrap();

    assert!(loaded.documents[0].data.sequence.warnings.is_empty(),);

    let _ = std::fs::remove_file(&path);

    let _ = std::fs::remove_dir(directory);
}

#[test]
fn stored_document_json_is_self_describing() {
    let original = document("Json");

    let stored = StoredDocument::from_document(&original);

    let json = stored.to_json().unwrap();

    assert!(json.contains("\"sequence\""),);

    assert!(json.contains("\"primers\""),);

    assert!(json.contains("\"reaction\""),);

    assert!(json.contains("\"storage\""),);

    assert!(json.contains("\"tail_len\""),);

    assert!(json.contains("\"color\""),);
}

#[test]
fn invalid_session_does_not_return_documents() {
    let directory = temporary_directory();

    let path = directory.join("invalid.grsx");

    let first = document("First");

    save_session(&path, &[&first], Some(0)).unwrap();

    // Sobrescribimos con un manifiesto que
    // anuncia un documento inexistente.
    let mut writer = SessionWriter::new(std::fs::File::create(&path).unwrap()).unwrap();

    writer
        .add_text(
            super::MANIFEST_ENTRY,
            r#"{
                "format":"gene-rs-session",
                "version":1,
                "created_at":"2026-01-01T00:00:00Z",
                "modified_at":"2026-01-01T00:00:00Z",
                "application":"gene-rs",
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
            }"#,
        )
        .unwrap();

    writer
        .add_text(
            "documents/document-0000.json",
            r#"{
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
            }"#,
        )
        .unwrap();

    writer.finish().unwrap();

    let result = load_session(&path);

    assert!(result.is_err(),);

    let _ = std::fs::remove_file(&path);

    let _ = std::fs::remove_dir(directory);
}
