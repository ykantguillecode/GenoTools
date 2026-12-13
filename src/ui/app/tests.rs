use super::*;
use crate::ui::sequencing_results_page::OpenSequenceRequest;
use std::time::{SystemTime, UNIX_EPOCH};

#[test]
fn assembly_product_name_is_preserved_until_a_collision() {
    let mut app = GenoTools::for_tests();

    app.tabs.clear();

    assert_eq!(app.available_document_name("Product"), "Product");

    let mut sequence = Sequence::new_empty(SeqKind::Dna);

    sequence.name = "Product".to_owned();

    app.tabs.push(Tab::sequence(Document::from_data(
        crate::model::DocumentData::new(sequence),
    )));

    assert_eq!(app.available_document_name("Product"), "Product (copy)");

    let mut sequence = Sequence::new_empty(SeqKind::Dna);

    sequence.name = "Other".to_owned();

    app.tabs.push(Tab::sequence(Document::from_data(
        crate::model::DocumentData::new(sequence),
    )));

    assert_eq!(app.available_document_name("Free"), "Free");
    assert_eq!(app.available_document_name("Product"), "Product (copy)");
}

#[test]
fn sequencing_sequence_opens_in_the_normal_viewer() {
    let mut app = GenoTools::for_tests();
    app.tabs.clear();

    app.open_sequence_in_viewer(OpenSequenceRequest {
        name: "consenso".to_owned(),
        sequence: "ACGTACGT".to_owned(),
    });

    let Some(Tab::Sequence(document)) = app.tabs.first() else {
        panic!("the sequencing sequence must open as a normal document");
    };

    assert_eq!(document.data.sequence.name, "consenso");
    assert_eq!(document.data.sequence.residues, "ACGTACGT");
    assert!(matches!(app.tabs.get(app.active), Some(Tab::Sequence(_))));
}

#[test]
fn versioned_path_skips_existing_destinations() {
    let directory = std::env::temp_dir().join(format!(
        "genotools-version-{}",
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|value| value.as_nanos())
            .unwrap_or(0)
    ));
    std::fs::create_dir_all(&directory).expect("temporary test directory");
    let source = directory.join("session.grsx");
    let version_two = directory.join("session-v2.grsx");
    std::fs::write(&source, "source").expect("source session");
    std::fs::write(&version_two, "version two").expect("versioned session");

    let version_three = next_versioned_path(&source);

    assert_eq!(version_three, directory.join("session-v3.grsx"));
    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

fn temp_dir(label: &str) -> PathBuf {
    let directory = std::env::temp_dir().join(format!(
        "genotools-{label}-{}-{}",
        std::process::id(),
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|value| value.as_nanos())
            .unwrap_or(0)
    ));
    std::fs::create_dir_all(&directory).expect("temporary test directory");
    directory
}

fn test_document(name: &str) -> Document {
    let mut sequence = Sequence::new_empty(SeqKind::Dna);
    sequence.name = name.to_owned();
    sequence.residues = "ATGCGTAC".to_owned();
    Document::new(sequence)
}

#[test]
fn native_session_save_writes_grsx_and_clears_dirty_state() {
    let directory = temp_dir("native-save");
    let path = directory.join("working.grsx");

    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    app.tabs.push(Tab::sequence(test_document("Working")));
    app.active = 0;

    assert!(app.has_unsaved());

    app.write_session(path.clone())
        .expect("native session save");

    assert!(path.exists());
    assert!(!app.has_unsaved());

    let loaded = session::load_session(&path).expect("reload saved session");
    assert_eq!(loaded.documents.len(), 1);
    assert_eq!(loaded.documents[0].data.sequence.name, "Working");

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn opening_a_session_does_not_discard_dirty_documents() {
    let directory = temp_dir("open-session");
    let path = directory.join("incoming.grsx");

    let mut source = GenoTools::for_tests();
    source.tabs.clear();
    source.tabs.push(Tab::sequence(test_document("Incoming")));
    source.active = 0;
    source
        .write_session(path.clone())
        .expect("incoming session fixture");

    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    app.tabs.push(Tab::sequence(test_document("Working")));
    app.active = 0;

    assert!(app.has_unsaved());

    app.open_session(path.clone());

    assert_eq!(app.tabs.len(), 1);
    let Some(Tab::Sequence(document)) = app.tabs.first() else {
        panic!("the working document must remain open");
    };
    assert_eq!(document.data.sequence.name, "Working");
    assert_eq!(app.pending_open_session.as_deref(), Some(path.as_path()));

    app.pending_open_session = None;
    app.open_session_now(path.clone());

    assert_eq!(app.tabs.len(), 1);
    let Some(Tab::Sequence(document)) = app.tabs.first() else {
        panic!("the incoming session must be loaded");
    };
    assert_eq!(document.data.sequence.name, "Incoming");

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn opening_a_session_drops_a_pending_export() {
    let directory = temp_dir("open-session-export");
    let path = directory.join("incoming.grsx");

    let mut app = GenoTools::for_tests();
    app.tabs.truncate(1);
    app.tabs.push(Tab::sequence(test_document("Working")));
    app.write_session(path.clone()).expect("session fixture");
    app.pending_export = Some((1, directory.join("out.gb"), "w".into()));

    app.open_session_now(path);

    assert!(app.pending_export.is_none());

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn opening_session_save_choice_writes_working_session_then_opens_incoming() {
    let directory = temp_dir("open-session-save");
    let working = directory.join("working.grsx");
    let incoming = directory.join("incoming.grsx");

    let mut source = GenoTools::for_tests();
    source.tabs.clear();
    source.tabs.push(Tab::sequence(test_document("Incoming")));
    source.active = 0;
    source
        .write_session(incoming.clone())
        .expect("incoming session fixture");

    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    let mut document = test_document("Working");
    document.storage.save_path = Some(working.clone());
    app.tabs.push(Tab::sequence(document));
    app.active = 0;

    app.open_session(incoming.clone());
    app.resolve_pending_open_session(Choice::SaveSession);

    assert!(working.exists());
    assert_eq!(app.tabs.len(), 1);
    let Some(Tab::Sequence(document)) = app.tabs.first() else {
        panic!("the incoming session must be loaded");
    };
    assert_eq!(document.data.sequence.name, "Incoming");

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn opening_session_discard_choice_loads_incoming_without_saving() {
    let directory = temp_dir("open-session-discard");
    let working = directory.join("working.grsx");
    let incoming = directory.join("incoming.grsx");

    let mut source = GenoTools::for_tests();
    source.tabs.clear();
    source.tabs.push(Tab::sequence(test_document("Incoming")));
    source.active = 0;
    source
        .write_session(incoming.clone())
        .expect("incoming session fixture");

    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    let mut document = test_document("Working");
    document.storage.save_path = Some(working.clone());
    app.tabs.push(Tab::sequence(document));
    app.active = 0;

    app.open_session(incoming.clone());
    app.resolve_pending_open_session(Choice::Discard);

    assert!(!working.exists());
    let Some(Tab::Sequence(document)) = app.tabs.first() else {
        panic!("the incoming session must be loaded");
    };
    assert_eq!(document.data.sequence.name, "Incoming");

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn opening_session_cancel_choice_keeps_working_document() {
    let directory = temp_dir("open-session-cancel");
    let incoming = directory.join("incoming.grsx");

    let mut source = GenoTools::for_tests();
    source.tabs.clear();
    source.tabs.push(Tab::sequence(test_document("Incoming")));
    source.active = 0;
    source
        .write_session(incoming.clone())
        .expect("incoming session fixture");

    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    app.tabs.push(Tab::sequence(test_document("Working")));
    app.active = 0;

    app.open_session(incoming);
    assert!(app.pending_open_session.is_some());

    app.resolve_pending_open_session(Choice::Cancel);

    assert!(app.pending_open_session.is_none());
    assert!(app.has_unsaved());
    let Some(Tab::Sequence(document)) = app.tabs.first() else {
        panic!("the working document must remain open");
    };
    assert_eq!(document.data.sequence.name, "Working");

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn save_all_writes_every_dirty_document_to_the_session() {
    let directory = temp_dir("save-all");
    let path = directory.join("session.grsx");

    let mut app = GenoTools::for_tests();
    app.tabs.clear();

    let mut first = test_document("First");
    first.storage.save_path = Some(path.clone());
    app.tabs.push(Tab::sequence(first));

    let mut second = test_document("Second");
    second.storage.save_path = Some(path.clone());
    app.tabs.push(Tab::sequence(second));

    app.active = 1;
    assert!(app.has_unsaved());

    app.save_all();

    assert!(path.exists());
    assert!(!app.has_unsaved());

    let loaded = session::load_session(&path).expect("reload saved session");
    assert_eq!(loaded.documents.len(), 2);
    assert_eq!(loaded.active_document, Some(1));
    assert_eq!(loaded.documents[0].data.sequence.name, "First");
    assert_eq!(loaded.documents[1].data.sequence.name, "Second");

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn autosave_failure_is_reported_without_setting_an_error() {
    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    app.tabs.push(Tab::sequence(test_document("Working")));
    app.active = 0;

    // Un guardado sin documentos falla de inmediato en el worker.
    let active_index = app.active_session_index();
    app.background_job = Some(BackgroundJob::start(JobRequest::Autosave(
        AutosaveJobData {
            ancestors: Vec::new(),
            path: PathBuf::from("unused-autosave.grsx"),
            documents: Vec::new(),
            active_index,
        },
    )));

    let deadline = std::time::Instant::now() + Duration::from_secs(10);
    while std::time::Instant::now() < deadline {
        poll_job(&mut app);
        if app
            .notice
            .as_deref()
            .is_some_and(|notice| notice.contains("Could not autosave"))
        {
            break;
        }
        std::thread::sleep(Duration::from_millis(5));
    }

    assert!(
        app.notice
            .as_deref()
            .is_some_and(|notice| notice.contains("Could not autosave"))
    );
    assert!(app.error.is_none());
}

#[test]
fn autosave_build_keeps_progress_while_documents_are_edited() {
    let mut app = GenoTools::for_tests();
    app.tabs.clear();

    let mut first = test_document("First");
    first.data.sequence.residues = "AAAA".to_owned();
    app.tabs.push(Tab::sequence(first));

    let mut second = test_document("Second");
    second.data.sequence.residues = "CCCC".to_owned();
    app.tabs.push(Tab::sequence(second));

    app.active = 0;

    let docs = app.session_documents();
    let mut build = AutosaveBuild::new(PathBuf::from("autosave.grsx"), &docs);

    assert!(build.capture_next(&docs));
    drop(docs);

    // El primer documento cambia después de haber sido capturado y el
    // segundo cambia antes de serlo. Ninguno de los dos debe reiniciar
    // el build ni descartar el snapshot ya obtenido.
    let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) else {
        panic!("first sequence document");
    };
    document.data.sequence.residues = "GGGG".to_owned();
    document.history.version = document.history.version.wrapping_add(1);

    let Some(Tab::Sequence(document)) = app.tabs.get_mut(1) else {
        panic!("second sequence document");
    };
    document.data.sequence.residues = "TTTT".to_owned();
    document.history.version = document.history.version.wrapping_add(1);

    let docs = app.session_documents();

    assert!(build.matches_session(&docs));
    assert!(!build.is_complete());
    assert!(build.capture_next(&docs));
    assert!(build.is_complete());

    assert_eq!(build.snapshots.len(), 2);
    assert_eq!(build.snapshots[0].data.sequence.residues, "AAAA");
    assert_eq!(build.snapshots[1].data.sequence.residues, "TTTT");
}

#[test]
fn sequence_info_cache_stays_put_until_a_document_changes() {
    let mut app = GenoTools::for_tests();
    app.tabs.clear();

    let mut document = test_document("Cached");
    document.data.sequence.residues = "ATGC".repeat(1024);
    app.tabs.push(Tab::sequence(document));
    app.active = 0;

    app.refresh_sequence_doc_infos();
    let first = Arc::clone(&app.sequence_doc_infos);
    assert_eq!(first.len(), 1);
    assert_eq!(first[0].1, "Cached");

    app.refresh_sequence_doc_infos();
    assert!(Arc::ptr_eq(&first, &app.sequence_doc_infos));

    let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) else {
        panic!("sequence document");
    };
    document.data.sequence.name = "Renamed".to_owned();
    document.history.version = document.history.version.wrapping_add(1);

    app.refresh_sequence_doc_infos();
    assert!(!Arc::ptr_eq(&first, &app.sequence_doc_infos));
    assert_eq!(app.sequence_doc_infos[0].1, "Renamed");
}

#[test]
fn native_save_uses_existing_grsx_path_without_exporting() {
    let directory = temp_dir("native-existing-path");
    let path = directory.join("working.grsx");

    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    let mut document = test_document("Working");
    document.storage.save_path = Some(path.clone());
    app.tabs.push(Tab::sequence(document));
    app.active = 0;

    app.save_native_active(false);

    assert!(path.exists());
    assert!(!app.has_unsaved());
    let Some(Tab::Sequence(document)) = app.tabs.first() else {
        panic!("saved document");
    };
    assert!(document.storage.export_path.is_none());

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn failed_session_save_keeps_documents_dirty_and_leaves_no_partial_file() {
    let directory = temp_dir("failed-save");
    let path = directory.join("existing.grsx");
    std::fs::create_dir(&path).expect("destination directory");

    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    app.tabs.push(Tab::sequence(test_document("Working")));
    app.active = 0;

    let result = app.write_session(path.clone());

    assert!(result.is_err());
    assert!(path.is_dir());
    assert!(app.has_unsaved());
    let Some(Tab::Sequence(document)) = app.tabs.first() else {
        panic!("working document must remain open");
    };
    assert!(document.storage.save_path.is_none());

    let prefix = format!(".{}.", path.file_name().unwrap().to_string_lossy());
    let leftovers: Vec<_> = std::fs::read_dir(&directory)
        .unwrap()
        .filter_map(Result::ok)
        .filter(|entry| entry.file_name().to_string_lossy().starts_with(&prefix))
        .collect();
    assert!(leftovers.is_empty(), "no debe quedar un archivo parcial");

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn genbank_export_warning_no_longer_mentions_tails() {
    let tab = Tab::sequence(test_document("Working"));
    let warning = |name: &str| GenoTools::export_warning(Some(&tab), Path::new(name)).unwrap();

    assert!(!warning("a.gb").contains("5′ tails"));
    assert!(warning("a.gb").contains("primer colors, and primers without an exact site"));
    assert!(warning("a.fa").contains("5′ tails"));
}

fn feature_document(name: &str) -> Document {
    let mut document = test_document(name);
    document.data.sequence.residues = "ATGCGTACGTTAGC".to_owned();
    document.data.sequence.features.push(crate::model::Feature {
        name: "feat".to_owned(),
        kind: "misc_feature".to_owned(),
        strand: crate::model::Strand::Forward,
        ranges: vec![2..9],
        qualifiers: vec![],
    });
    document
}

#[test]
fn open_accepts_embl_and_gff3() {
    let directory = temp_dir("open-embl-gff3");
    let sequence = feature_document("Feat").data.sequence;
    let embl = directory.join("a.embl");
    let gff3 = directory.join("b.gff3");
    std::fs::write(&embl, crate::export::to_embl(&sequence).unwrap()).unwrap();
    std::fs::write(&gff3, crate::export::to_gff3(&sequence)).unwrap();

    for path in [embl, gff3] {
        let mut app = GenoTools::for_tests();
        app.tabs.clear();
        app.open_sequence(path.clone());
        let Some(Tab::Sequence(document)) = app.tabs.first() else {
            panic!("{} must open", path.display());
        };
        assert!(
            !document.data.sequence.features.is_empty(),
            "{}",
            path.display()
        );
    }
    for extension in ["embl", "gff3", "gff", "ape"] {
        assert!(formats::openable_extensions().contains(&extension));
    }

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn export_warning_names_embl_and_gff3() {
    let tab = Tab::sequence(test_document("Working"));
    let warning = |name: &str| GenoTools::export_warning(Some(&tab), Path::new(name)).unwrap();

    assert!(warning("a.embl").contains("EMBL"));
    assert!(warning("a.embl").contains("comments and references"));
    assert!(warning("a.gff3").contains("GFF3"));
    assert!(warning("a.gff").contains("insertion-site annotations"));
}

#[test]
fn embl_export_writes_primer_bind_features() {
    let directory = temp_dir("embl-primers");
    let path = directory.join("p.embl");
    let mut document = feature_document("P");
    document.data.primers.push(crate::model::primer::Primer {
        name: "P1".to_owned(),
        sequence: "GCGTAC".to_owned(),
        tail_len: 0,
        color: None,
    });

    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    app.tabs.push(Tab::sequence(document));
    app.active = 0;

    assert!(matches!(
        app.perform_export(0, path.clone()),
        ExportOutcome::Exported
    ));
    assert!(
        std::fs::read_to_string(&path)
            .unwrap()
            .contains("primer_bind")
    );

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn export_writes_sequence_without_clearing_dirty_state() {
    let directory = temp_dir("export-not-save");
    let path = directory.join("working.fa");

    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    app.tabs.push(Tab::sequence(test_document("Working")));
    app.active = 0;

    let outcome = app.perform_export(0, path.clone());

    assert!(matches!(outcome, ExportOutcome::Exported));
    assert!(path.exists());
    assert!(app.has_unsaved());
    let Some(Tab::Sequence(document)) = app.tabs.first() else {
        panic!("exported document");
    };
    assert!(document.storage.save_path.is_none());

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn imported_sequence_opens_as_a_document() {
    let directory = temp_dir("import-sequence");
    let path = directory.join("incoming.fa");
    std::fs::write(&path, ">Imported\nACGT\n").unwrap();

    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    app.open_sequence(path);

    let Some(Tab::Sequence(document)) = app.tabs.first() else {
        panic!("imported sequence must open in a document");
    };
    assert_eq!(document.data.sequence.name, "Imported");

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

fn ab1_fixture() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/ab1/A_forward.ab1")
}

#[test]
fn ab1_files_open_as_clean_sequence_documents() {
    assert!(formats::openable_extensions().contains(&"ab1"));

    let mut app = GenoTools::for_tests();
    app.open_sequence(ab1_fixture());

    let Some(Tab::Sequence(document)) = app.tabs.last() else {
        panic!("an ABI file must open in a document");
    };
    assert_eq!(document.data.sequence.name, "A_forward");
    assert!(!document.data.sequence.residues.is_empty());
    assert!(!document.is_dirty());
}

#[derive(Debug)]
struct Dropped(PathBuf);

impl egui::DroppedFile for Dropped {
    fn path(&self) -> &Path {
        &self.0
    }

    fn bytes(&self) -> Result<Vec<u8>, String> {
        std::fs::read(&self.0).map_err(|error| error.to_string())
    }
}

#[test]
fn ab1_dropped_on_the_sequencing_dialog_is_added_to_it() {
    let mut app = GenoTools::for_tests();
    app.sequencing_dialog.open();
    let tabs = app.tabs.len();

    let ctx = egui::Context::default();
    ctx.begin_pass(egui::RawInput {
        dropped_files: vec![std::sync::Arc::new(Dropped(ab1_fixture()))],
        ..Default::default()
    });
    app.handle_dropped_files(&ctx);
    ctx.end_pass().textures_delta.clear();

    assert_eq!(app.sequencing_dialog.all_paths(), vec![ab1_fixture()]);
    assert_eq!(app.tabs.len(), tabs);
}

#[test]
fn opening_an_open_file_again_focuses_its_tab() {
    let directory = temp_dir("reopen-sequence");
    let path = directory.join("again.fa");
    std::fs::write(&path, ">Again\nACGT\n").unwrap();

    let mut app = GenoTools::default();
    app.tabs.clear();
    app.open_sequence(path.clone());
    app.tabs.push(Tab::NewSequence);
    app.active = 1;
    app.open_sequence(path);

    assert_eq!(app.tabs.len(), 2);
    assert_eq!(app.active, 0);

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn sequence_info_cache_keeps_unchanged_documents_untouched() {
    let mut app = GenoTools::for_tests();
    app.tabs.clear();

    let mut first = test_document("First");
    first.data.sequence.residues = "AAAA".to_owned();
    app.tabs.push(Tab::sequence(first));

    let mut second = test_document("Second");
    second.data.sequence.residues = "CCCC".to_owned();
    app.tabs.push(Tab::sequence(second));

    app.active = 0;
    app.refresh_sequence_doc_infos();
    let untouched = app.sequence_doc_infos[1].2.as_ptr();

    let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) else {
        panic!("first document");
    };
    document.data.sequence.residues = "GGGG".to_owned();
    document.history.version = document.history.version.wrapping_add(1);

    app.refresh_sequence_doc_infos();

    assert_eq!(app.sequence_doc_infos[0].2, "GGGG");
    assert_eq!(app.sequence_doc_infos[1].2, "CCCC");
    assert_eq!(app.sequence_doc_infos[1].2.as_ptr(), untouched);
}

fn cached_feature_alignment_fixture() -> (GenoTools, Feature, u64) {
    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    app.tabs.push(Tab::sequence(test_document("Cached")));
    app.active = 0;
    app.refresh_sequence_doc_infos();

    let feature = Feature {
        name: "cached".to_owned(),
        kind: "misc_feature".to_owned(),
        strand: crate::model::Strand::Forward,
        ranges: crate::model::single_range(0..4),
        qualifiers: Vec::new(),
    };

    let (doc, revision, docs_revision) = {
        let Some(Tab::Sequence(document)) = app.tabs.first() else {
            panic!("cached document");
        };
        (
            document.id,
            document.history.version,
            app.docs_revision_hash(),
        )
    };

    app.feature_alignment_cache.push(CachedFeatureAlignments {
        doc,
        revision,
        docs_revision,
        feature: feature.clone(),
        alignments: FeatureAlignments::default(),
    });

    (app, feature, docs_revision)
}

#[test]
fn feature_alignment_cache_reuses_results_without_starting_a_job() {
    let (mut app, feature, _) = cached_feature_alignment_fixture();

    let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) else {
        panic!("cached document");
    };
    document.view.feature_ui.open_properties(&feature);
    document
        .view
        .feature_ui
        .request_alignments_for_test(&feature);

    app.start_pending_feature_alignments(0);

    assert!(app.background_job.is_none());

    let Some(Tab::Sequence(document)) = app.tabs.first() else {
        panic!("cached document");
    };
    assert!(document.view.feature_ui.has_alignments_for_test());
}

#[test]
fn feature_alignment_cache_invalidates_after_document_edit() {
    let (mut app, feature, docs_before) = cached_feature_alignment_fixture();

    let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) else {
        panic!("cached document");
    };
    document.data.sequence.residues.push('A');
    document.history.version = document.history.version.wrapping_add(1);
    document.view.feature_ui.open_properties(&feature);
    document
        .view
        .feature_ui
        .request_alignments_for_test(&feature);

    app.refresh_sequence_doc_infos();
    assert_ne!(docs_before, app.docs_revision_hash());

    app.start_pending_feature_alignments(0);

    assert!(app.background_job.is_some());

    let Some(Tab::Sequence(document)) = app.tabs.first() else {
        panic!("cached document");
    };
    assert!(!document.view.feature_ui.has_alignments_for_test());
}

#[test]
fn cancelled_job_stops_the_spinner_of_a_background_document() {
    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    for name in ["Origin", "Other"] {
        let mut document = test_document(name);
        document.data.sequence.features.push(Feature {
            name: name.to_owned(),
            kind: "misc_feature".to_owned(),
            strand: crate::model::Strand::Forward,
            ranges: crate::model::single_range(0..4),
            qualifiers: Vec::new(),
        });
        app.tabs.push(Tab::sequence(document));
    }

    let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) else {
        panic!("origin document");
    };
    let feature = document.data.sequence.features[0].clone();
    document
        .view
        .feature_ui
        .open_properties_at(Some(0), &feature);
    document.view.feature_ui.begin_alignments(&feature);
    assert!(document.view.feature_ui.alignments_computing_for_test());

    app.active = 1;
    app.handle_job_result(JobResult::Cancelled);

    let Some(Tab::Sequence(document)) = app.tabs.first() else {
        panic!("origin document");
    };
    assert!(!document.view.feature_ui.alignments_computing_for_test());
}

#[test]
fn feature_alignment_cache_key_tracks_document_revisions() {
    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    app.tabs.push(Tab::sequence(test_document("First")));
    app.tabs.push(Tab::sequence(test_document("Second")));
    app.active = 0;
    app.refresh_sequence_doc_infos();

    let before = app.docs_revision_hash();

    let Some(Tab::Sequence(document)) = app.tabs.get_mut(1) else {
        panic!("second document");
    };
    document.data.sequence.residues.push('A');
    document.history.version = document.history.version.wrapping_add(1);
    app.refresh_sequence_doc_infos();

    assert_ne!(before, app.docs_revision_hash());
}

#[test]
fn project_files_are_sorted_and_hide_dotfiles() {
    let directory = temp_dir("project-files");
    std::fs::write(directory.join("zeta.fa"), ">z").unwrap();
    std::fs::write(directory.join("Alpha.fa"), ">a").unwrap();
    std::fs::write(directory.join(".hidden.fa"), ">h").unwrap();
    std::fs::create_dir(directory.join("subfolder")).unwrap();

    let files = read_project_files(&directory).expect("project files");
    let names: Vec<String> = files
        .iter()
        .map(|(path, _)| home::file_name(path))
        .collect();

    assert_eq!(
        names,
        vec![
            "subfolder".to_owned(),
            "Alpha.fa".to_owned(),
            "zeta.fa".to_owned()
        ]
    );

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn path_list_drops_entries_that_no_longer_exist() {
    let directory = temp_dir("path-list");
    let existing = directory.join("exists.grsx");
    let missing = directory.join("missing.grsx");
    std::fs::write(&existing, "x").unwrap();
    let text = format!("{}\n{}\n", existing.display(), missing.display());

    let paths = parse_path_list(&text);
    assert_eq!(paths, vec![existing]);

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn missing_project_folder_is_reported() {
    let directory = temp_dir("missing-project");
    std::fs::remove_dir_all(&directory).expect("remove temporary directory");

    assert!(read_project_files(&directory).is_err());
}

#[test]
#[ignore = "benchmark manual"]
fn benchmark_sequence_info_cache_1mb_and_10mb() {
    for size in [1_000_000_usize, 10_000_000] {
        let mut app = GenoTools::for_tests();
        app.tabs.clear();

        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.name = format!("Benchmark {size}");
        sequence.residues = "ACGT".repeat(size / 4);
        app.tabs.push(Tab::sequence(Document::new(sequence)));
        app.active = 0;

        let first_started = Instant::now();
        app.refresh_sequence_doc_infos();
        let first = first_started.elapsed();

        let idle_started = Instant::now();
        for _ in 0..100 {
            app.refresh_sequence_doc_infos();
        }
        let idle = idle_started.elapsed() / 100;

        println!(
            "cache {size} residuos: primera reconstrucción {first:?}, refresco sin cambios {idle:?}"
        );
    }
}

#[test]
#[ignore = "benchmark manual"]
fn benchmark_project_folder_5000_files() {
    let directory = temp_dir("bench-5000");
    for index in 0..5_000 {
        std::fs::write(
            directory.join(format!("sequence-{index:05}.fa")),
            ">x\nACGT\n",
        )
        .unwrap();
    }

    let started = Instant::now();
    let files = read_project_files(&directory).expect("project files");
    let elapsed = started.elapsed();

    assert_eq!(files.len(), 5_000);
    println!("lectura y orden de 5000 archivos: {elapsed:?}");

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn tests_never_write_to_the_user_configuration() {
    save_list("recent_files.txt", &[]);

    let path = std::env::temp_dir()
        .join(format!("genotools-test-{}", std::process::id()))
        .join("recent_files.txt");
    assert_eq!(config_path("recent_files.txt"), Some(path.clone()));
    assert!(path.exists());
}

/// Lo que hace `background_job_ui` con el trabajo, sin dibujar la tarjeta.
fn poll_job(app: &mut GenoTools) {
    if let Some(job) = app.background_job.take() {
        match job.try_recv() {
            Some(result) => app.handle_job_result(result),
            None => app.background_job = Some(job),
        }
    }
}

#[test]
fn finished_job_does_not_end_with_a_false_error() {
    let mut app = GenoTools::for_tests();
    app.background_job = Some(BackgroundJob::start(JobRequest::Pairwise(PairwiseJob {
        query: "ACGTACGT".to_owned(),
        target: "ACGTACGT".to_owned(),
        config: crate::analysis::alignment::AlignmentConfig::dna_global(),
        query_doc_name: "q".to_owned(),
        query_doc: None,
        query_offset: 0,
        target_name: "t".to_owned(),
    })));

    // Mismo orden que en cada frame: el trabajo y después el autoguardado.
    let ctx = egui::Context::default();
    for _ in 0..500 {
        std::thread::sleep(Duration::from_millis(20));
        poll_job(&mut app);
        app.autosave_if_needed(&ctx, false);
        if app.background_job.is_none() {
            break;
        }
    }

    assert!(
        app.tabs
            .iter()
            .any(|tab| matches!(tab, Tab::AlignmentResults(_)))
    );
    assert_eq!(app.error, None);
}

#[test]
fn save_all_writes_a_new_document_into_an_already_used_session() {
    let directory = temp_dir("save-all-shared-path");
    let path = directory.join("session.grsx");

    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    let mut first = test_document("First");
    first.storage.save_path = Some(path.clone());
    app.tabs.push(Tab::sequence(first));
    app.tabs.push(Tab::sequence(test_document("Second")));
    app.active = 0;

    super::session_actions::TEST_DIALOG.with(|dialog| *dialog.borrow_mut() = Some(path.clone()));
    app.save_all();

    let loaded = session::load_session(&path).expect("reload saved session");
    let names: Vec<_> = loaded
        .documents
        .iter()
        .map(|document| document.data.sequence.name.as_str())
        .collect();
    assert_eq!(names, ["First", "Second"]);
    assert!(!app.has_unsaved());

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

fn autosave_file(app: &GenoTools) -> PathBuf {
    let path = app.autosave_path().expect("test autosave path");
    std::fs::write(&path, "stale").expect("recovery fixture");
    path
}

#[test]
fn complete_save_removes_the_recovery_copy() {
    let directory = temp_dir("save-removes-recovery");
    let mut app = GenoTools::for_tests();
    app.tabs.push(Tab::sequence(test_document("Working")));
    let recovery = autosave_file(&app);

    app.write_session(directory.join("working.grsx"))
        .expect("native session save");
    assert!(!recovery.exists());

    // Guardar todo escribe por otro camino.
    let Some(Tab::Sequence(document)) = app.tabs.get_mut(1) else {
        panic!("working document");
    };
    document.data.sequence.residues.push('A');
    let recovery = autosave_file(&app);
    app.save_all();
    assert!(!recovery.exists());

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn quitting_keeps_the_recovery_copy_only_when_it_may_still_be_needed() {
    let ctx = egui::Context::default();

    let mut app = GenoTools::for_tests();
    let recovery = autosave_file(&app);
    app.quit(&ctx);
    assert!(!recovery.exists());

    // Una copia que el usuario dejó para más tarde no se toca.
    let mut app = GenoTools::for_tests();
    let recovery = autosave_file(&app);
    app.recovery_deferred = true;
    app.quit(&ctx);
    assert!(recovery.exists());

    std::fs::remove_file(recovery).expect("recovery cleanup");
}

#[test]
fn discarding_and_quitting_removes_the_recovery_copy() {
    let ctx = egui::Context::default();

    // La copia puede ser anterior al último guardado: no debe ofrecerse.
    for deferred in [false, true] {
        let mut app = GenoTools::for_tests();
        app.tabs.push(Tab::sequence(test_document("Unsaved")));
        app.recovery_deferred = deferred;
        let recovery = autosave_file(&app);
        assert!(app.has_unsaved());

        app.discard_and_quit(&ctx);
        // Un fotograma más antes de cerrarse no vuelve a autoguardar.
        app.autosave_if_needed(&ctx, true);

        assert_eq!(recovery.exists(), deferred);
        assert!(app.autosave_build.is_none());
        let _ = std::fs::remove_file(recovery);
    }
}

#[test]
fn late_autosave_does_not_leave_a_recovery_copy_behind() {
    let mut app = GenoTools::for_tests();
    let recovery = autosave_file(&app);

    app.handle_job_result(JobResult::Autosave {
        success: true,
        error: None,
    });

    assert!(!recovery.exists());
}

#[test]
fn recovered_documents_are_unsaved() {
    let directory = temp_dir("restore-recovery");
    let path = directory.join("recovery.grsx");
    let mut source = GenoTools::for_tests();
    source.tabs.push(Tab::sequence(test_document("Recovered")));
    source
        .write_session(path.clone())
        .expect("recovery fixture");

    let mut app = GenoTools::for_tests();
    app.restore_recovery(&path);

    assert_eq!(app.tabs.len(), 2);
    assert!(app.has_unsaved());

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn opened_consensus_is_protected_on_close() {
    let mut app = GenoTools::for_tests();
    app.open_sequence_in_viewer(OpenSequenceRequest {
        name: "A_forward + A_reverse (consensus)".to_owned(),
        sequence: "ACMGT".to_owned(),
    });

    assert!(app.has_unsaved());
    app.request_close(1);

    assert_eq!(app.pending_close, Some(1));
    assert_eq!(app.tabs.len(), 2);
    assert_eq!(app.tabs[1].title(), "A_forward + A_reverse (consensus) •");
}

#[test]
fn active_session_index_is_the_active_document() {
    let mut app = GenoTools::for_tests();
    app.tabs.push(Tab::sequence(test_document("A")));
    app.tabs.push(Tab::sequence(test_document("B")));
    app.active = 1;
    assert_eq!(app.active_session_index(), Some(0));
    app.active = 2;
    assert_eq!(app.active_session_index(), Some(1));
    app.active = 0;
    assert_eq!(app.active_session_index(), None);
}

/// [Inicio, A, B, Resultados de B]
fn app_with_alignment_of_b() -> (GenoTools, crate::analysis::alignment::Alignment) {
    let mut app = GenoTools::for_tests();
    app.tabs.push(Tab::sequence(test_document("A")));
    app.tabs.push(Tab::sequence(test_document("B")));
    let alignment = crate::analysis::alignment::align_pairwise(
        "ATGC",
        "ATGC",
        &crate::analysis::alignment::AlignmentConfig::dna_global(),
    );
    app.tabs.push(Tab::AlignmentResults(Box::new(
        crate::ui::alignment_results_page::AlignmentResultsState::new(
            alignment.clone(),
            "B".to_owned(),
            Some(document_id(&app, 2)),
            0,
            "TargetDoc".to_owned(),
        ),
    )));
    (app, alignment)
}

fn document_id(app: &GenoTools, index: usize) -> DocId {
    let Some(Tab::Sequence(document)) = app.tabs.get(index) else {
        panic!("document");
    };
    document.id
}

fn query_doc(app: &GenoTools) -> Option<DocId> {
    let Some(Tab::AlignmentResults(state)) = app.tabs.last() else {
        panic!("alignment results");
    };
    state.query_doc
}

#[test]
fn closing_tabs_keeps_alignment_results_on_their_query_document() {
    let (mut app, _) = app_with_alignment_of_b();

    let b = document_id(&app, 2);

    app.close_tab(1);
    assert_eq!(query_doc(&app), Some(b));
    let index = app.document_index(b).expect("B sigue abierto");
    assert_eq!(app.tabs[index].title(), "B •");

    app.close_tab(1);
    assert_eq!(query_doc(&app), None);
}

#[test]
fn alignment_feature_can_be_undone() {
    let (mut app, alignment) = app_with_alignment_of_b();

    app.save_alignment_feature(3, &alignment);

    let Some(Tab::Sequence(document)) = app.tabs.get_mut(2) else {
        panic!("query document");
    };
    assert_eq!(document.data.sequence.features.len(), 1);
    document.history.undo(&mut document.data);
    assert!(document.data.sequence.features.is_empty());
}

#[test]
fn alignment_feature_is_not_added_to_another_document() {
    let (mut app, alignment) = app_with_alignment_of_b();
    // Aunque las pestañas cambien de sitio, la feature sigue a B.
    app.tabs.swap(1, 2);

    app.save_alignment_feature(3, &alignment);

    let features = |index: usize| match &app.tabs[index] {
        Tab::Sequence(document) => document.data.sequence.features.len(),
        _ => panic!("document"),
    };
    assert_eq!((features(1), features(2)), (1, 0));
    assert!(app.error.is_none());
}

#[test]
fn alignment_feature_is_named_after_the_target_document() {
    let (mut app, alignment) = app_with_alignment_of_b();

    app.save_alignment_feature(3, &alignment);

    let Some(Tab::Sequence(document)) = app.tabs.get(2) else {
        panic!("query document");
    };
    let feature = &document.data.sequence.features[0];
    assert!(feature.name.ends_with("TargetDoc"), "{}", feature.name);
    assert!(
        feature
            .qualifiers
            .contains(&("target".to_owned(), "TargetDoc".to_owned()))
    );
}

fn frame_harness(app: GenoTools) -> egui_kittest::Harness<'static, GenoTools> {
    egui_kittest::Harness::builder()
        .with_size(egui::vec2(900.0, 600.0))
        .with_context_setup(crate::ui::fonts::setup)
        .with_accessibility_check(false)
        .build_eframe(move |_cc| app)
}

#[test]
fn pending_document_messages_reach_the_app() {
    let mut app = GenoTools::for_tests();
    app.tabs = vec![Tab::sequence(test_document("A"))];
    app.active = 0;
    let mut harness = frame_harness(app);

    for message in [Ok("aviso".to_owned()), Err("fallo".to_owned())] {
        let Some(Tab::Sequence(document)) = harness.state_mut().tabs.get_mut(0) else {
            panic!("sequence tab");
        };
        document.derived.pending_message = Some(message);
        harness.run_steps(3);

        let Some(Tab::Sequence(document)) = harness.state().tabs.first() else {
            panic!("sequence tab");
        };
        assert!(document.derived.pending_message.is_none());
    }

    assert_eq!(harness.state().notice.as_deref(), Some("aviso"));
    assert_eq!(harness.state().error.as_deref(), Some("fallo"));
}

#[test]
fn gel_save_result_is_consumed_into_the_notice() {
    let mut harness = frame_harness(GenoTools::for_tests());
    let id = crate::ui::digest_ui::png_save_id();
    let message: Option<Result<String, String>> = Some(Ok("Gel saved to /tmp/g.png".to_owned()));

    harness.ctx.data_mut(|data| data.insert_temp(id, message));
    harness.step();

    assert_eq!(
        harness.state().notice.as_deref(),
        Some("Gel saved to /tmp/g.png"),
    );
    assert!(
        harness
            .ctx
            .data(|data| data.get_temp::<Option<Result<String, String>>>(id))
            .is_none()
    );
}

#[test]
fn common_scan_refusals_follow_the_language() {
    use crate::ui::common_features::ScanScope;

    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    let mut protein = Sequence::new_empty(SeqKind::Protein);
    protein.residues = "MKV".to_owned();
    app.tabs.push(Tab::sequence(Document::from_data(
        crate::model::DocumentData::new(protein),
    )));

    use crate::i18n::Lang::{En, Es};
    for (lang, scope, expected) in [
        (En, ScanScope::Range(1..1), "The search range is empty."),
        (
            Es,
            ScanScope::Range(1..1),
            "El rango de búsqueda está vacío.",
        ),
        (
            Es,
            ScanScope::Document,
            "La biblioteca de features comunes es de nucleótidos.",
        ),
    ] {
        crate::i18n::set_lang(lang);
        let Some(Tab::Sequence(document)) = app.tabs.first_mut() else {
            panic!("sin documento");
        };
        document.view.feature_ui.common.request_scan(scope);
        app.start_pending_common_scan(0);

        let Some(Tab::Sequence(document)) = app.tabs.first() else {
            panic!("sin documento");
        };
        assert_eq!(
            document.view.feature_ui.common.message.as_deref(),
            Some(expected)
        );
    }
}

/// [Inicio, A, B, C]
fn app_with_three_documents() -> GenoTools {
    let mut app = GenoTools::for_tests();
    for name in ["A", "B", "C"] {
        app.tabs.push(Tab::sequence(test_document(name)));
    }
    app
}

#[test]
fn closing_a_tab_keeps_assembly_parts_on_their_documents() {
    let mut app = app_with_three_documents();
    let b = document_id(&app, 2);
    app.assembly.add_part(document_id(&app, 1));
    app.assembly.add_part(b);
    app.assembly.open = false;

    app.close_tab(1);

    let candidates: Vec<_> = app
        .tabs
        .iter()
        .filter_map(|value| match value {
            Tab::Sequence(document) => Some(crate::ui::assembly_page::Candidate {
                doc: document.id,
                sequence: &document.data.sequence,
                source: None,
                primers: &document.data.primers,
                reaction: document.data.reaction,
                revision: 0,
            }),
            _ => None,
        })
        .collect();
    assert_eq!(app.assembly.retain_parts(&candidates), [b]);
}

#[test]
fn common_scan_result_follows_its_document_after_a_tab_closes() {
    let mut app = app_with_three_documents();
    let result = JobResult::CommonScan {
        doc: document_id(&app, 2),
        revision: 0,
        start: 0,
        end: 4,
        matches: vec![crate::features::FeatureMatch {
            entry: crate::features::FeatureLibrary::shared().entries()[0].clone(),
            ranges: crate::model::single_range(0..4),
            strand: crate::model::Strand::Forward,
            identity: 100.0,
        }],
    };

    app.close_tab(1);
    app.handle_job_result(result);

    let matches = |index: usize| match &app.tabs[index] {
        Tab::Sequence(document) => document.derived.common_feature_matches.len(),
        _ => panic!("document"),
    };
    assert_eq!((matches(1), matches(2)), (1, 0));
}

fn test_primer(name: &str) -> crate::model::primer::Primer {
    crate::model::primer::Primer {
        name: name.to_owned(),
        sequence: "ATGCGT".to_owned(),
        tail_len: 0,
        color: None,
    }
}

/// Imita lo que hace `seqview::show` alrededor de un cambio de primers/topología.
fn meta_change(document: &mut Document, change: impl FnOnce(&mut crate::model::DocumentData)) {
    let primers = document.data.primers.clone();
    let topology = document.data.sequence.topology;
    change(&mut document.data);
    document
        .history
        .record_meta_change(&document.data, primers, topology);
}

#[test]
fn undo_after_add_primer_removes_it_and_clears_dirty() {
    let mut document = test_document("A");
    document.mark_saved();
    meta_change(&mut document, |d| d.primers.push(test_primer("P1")));
    assert!(document.is_dirty());

    document.undo();

    assert!(document.data.primers.is_empty());
    assert!(!document.is_dirty());
}

#[test]
fn topology_flip_is_undoable() {
    let mut document = test_document("A");
    assert_eq!(
        document.data.sequence.topology,
        crate::model::Topology::Linear
    );
    meta_change(&mut document, |d| {
        d.sequence.topology = crate::model::Topology::Circular
    });

    document.undo();
    assert_eq!(
        document.data.sequence.topology,
        crate::model::Topology::Linear
    );
    document.redo();
    assert_eq!(
        document.data.sequence.topology,
        crate::model::Topology::Circular
    );
}

#[test]
fn undo_does_not_record_itself_as_a_primer_change() {
    let mut document = test_document("A");
    meta_change(&mut document, |d| d.primers.push(test_primer("P1")));

    // Como en `show`: snapshot, undo, registro; no debe borrar el rehacer.
    let primers = document.data.primers.clone();
    let topology = document.data.sequence.topology;
    document.undo();
    assert!(!document.history.record_meta_change(
        &document.data,
        document.data.primers.clone(),
        topology
    ));
    drop(primers);

    document.redo();
    assert_eq!(document.data.primers.len(), 1);
}

#[test]
fn assembly_primer_addition_is_undoable() {
    let mut app = GenoTools::for_tests();
    app.tabs.push(Tab::sequence(test_document("A")));
    let doc = document_id(&app, 1);

    app.add_assembly_primer(crate::ui::assembly_page::AssemblyPrimerAddition {
        doc,
        primer: test_primer("P1"),
    });

    let Some(Tab::Sequence(document)) = app.tabs.get_mut(1) else {
        panic!("document");
    };
    assert_eq!(document.data.primers.len(), 1);
    document.undo();
    assert!(document.data.primers.is_empty());
}

fn open_doc(app: &mut GenoTools, name: &str, residues: &str) {
    let mut sequence = Sequence::new_empty(SeqKind::Dna);
    sequence.name = name.to_owned();
    sequence.residues = residues.to_owned();
    app.tabs.push(Tab::sequence(Document::new(sequence)));
}

fn part_ref(name: &str, residues: &str) -> crate::model::provenance::CloningPartRef {
    crate::model::provenance::CloningPartRef {
        name: name.to_owned(),
        topology: crate::model::Topology::Linear,
        length: residues.len(),
        source: None,
        fingerprint: crate::model::provenance::fingerprint(residues),
        enzymes: Vec::new(),
        fragment_start: 0,
        fragment_len: residues.len(),
        orientation: crate::analysis::overlap::Orientation::Forward,
    }
}

fn product(
    name: &str,
    residues: &str,
    provenance: crate::model::provenance::Provenance,
) -> Document {
    let mut sequence = Sequence::new_empty(SeqKind::Dna);
    sequence.name = name.to_owned();
    sequence.residues = residues.to_owned();
    let mut data = crate::model::DocumentData::new(sequence);
    data.provenance = Some(provenance);
    Document::from_data(data)
}

pub(crate) fn cloning(
    vector: (&str, &str),
    insert: (&str, &str),
    protocol: Option<&str>,
) -> crate::model::provenance::Provenance {
    crate::model::provenance::Provenance::Cloning(crate::model::provenance::CloningProvenance {
        created_at: "2026-01-01T00:00:00Z".to_owned(),
        application: "test".to_owned(),
        vector: part_ref(vector.0, vector.1),
        inserts: vec![part_ref(insert.0, insert.1)],
        junctions: Vec::new(),
        product_len: 0,
        topology: crate::model::Topology::Circular,
        dropped_features: Vec::new(),
        protocol: protocol.map(str::to_owned),
    })
}

pub(crate) fn pcr(template: (&str, &str)) -> crate::model::provenance::Provenance {
    use crate::model::provenance::{PcrParameters, PcrProvenance, PrimerRef, TemplateRef};

    let primer = |name: &str| PrimerRef {
        name: name.to_owned(),
        sequence: "ACGT".to_owned(),
        tail_len: 0,
        site_start: None,
        site_direction: None,
        mismatches: Vec::new(),
    };
    let mut sequence = Sequence::new_empty(SeqKind::Dna);
    sequence.name = template.0.to_owned();
    sequence.residues = template.1.to_owned();

    crate::model::provenance::Provenance::Pcr(PcrProvenance {
        created_at: "2026-01-01T00:00:00Z".to_owned(),
        application: "test".to_owned(),
        template: TemplateRef::new(&sequence, None),
        forward: primer("F"),
        reverse: primer("R"),
        product_len: 0,
        parameters: PcrParameters::from(&crate::analysis::pcr::PcrOptions::default()),
    })
}

#[test]
fn pcr_then_clone_then_golden_gate_builds_a_three_deep_tree() {
    let mut app = GenoTools::for_tests();
    let (tpl, vec, part) = ("AAAACCCCGGGG", "TTTTGGGGAAAA", "CCCCTTTTCCCC");
    open_doc(&mut app, "tpl", tpl);
    open_doc(&mut app, "vec", vec);

    let amplicon = "ACACACACAC";
    app.adopt_product(product("amp", amplicon, pcr(("tpl", tpl))), None);

    let cloned = "GGGGGGGGGGGG";
    app.adopt_product(
        product("cl", cloned, cloning(("vec", vec), ("amp", amplicon), None)),
        None,
    );

    open_doc(&mut app, "part", part);
    app.adopt_product(
        product(
            "gg",
            "TCTCTCTCTCTC",
            cloning(("cl", cloned), ("part", part), Some("golden_gate")),
        ),
        None,
    );

    let Some(Tab::Sequence(last)) = app.tabs.last() else {
        panic!("no document");
    };

    assert_eq!(
        app.lineage(&last.data),
        [(0, "Golden Gate"), (1, "Restriction cloning"), (2, "PCR")]
    );
}

#[test]
fn a_product_of_a_closed_parent_keeps_the_parent_without_a_uid() {
    let mut app = GenoTools::for_tests();

    app.adopt_product(product("amp", "ACACAC", pcr(("gone", "AAAACCCC"))), None);

    let Some(Tab::Sequence(document)) = app.tabs.last() else {
        panic!("no document");
    };

    assert_eq!(document.data.parents.len(), 1);
    assert_eq!(document.data.parents[0].uid, None);
    assert_eq!(document.data.parents[0].reference.name, "gone");
}

#[test]
fn adopting_a_product_still_names_and_activates_the_tab() {
    let mut app = GenoTools::for_tests();
    open_doc(&mut app, "amp", "AAAA");
    app.error = Some("old".to_owned());

    app.adopt_product(
        product("amp", "ACACAC", pcr(("t", "GGGG"))),
        Some("hello".to_owned()),
    );

    assert_eq!(app.active, app.tabs.len() - 1);
    assert!(app.error.is_none());
    assert_eq!(app.notice.as_deref(), Some("hello"));

    let Some(Tab::Sequence(document)) = app.tabs.last() else {
        panic!("no document");
    };

    assert_ne!(document.data.sequence.name, "amp");
    assert!(document.data.sequence.name.starts_with("amp ("));
}

#[test]
fn closing_an_ancestor_tab_keeps_it_in_the_tree() {
    let mut app = GenoTools::for_tests();
    let tpl = "AAAACCCCGGGG";
    open_doc(&mut app, "tpl", tpl);
    app.adopt_product(product("amp", "ACACACACAC", pcr(("tpl", tpl))), None);

    let tpl_uid = match &app.tabs[1] {
        Tab::Sequence(d) => d.data.uid.clone().unwrap(),
        _ => panic!("no document"),
    };

    app.close_tab(1);

    assert!(app.ancestors.contains_key(&tpl_uid));

    let closure = app.ancestor_closure();
    assert_eq!(closure.len(), 1);
    assert_eq!(closure[0].uid, tpl_uid);

    // Un documento sin descendientes no entra en el pool.
    app.close_tab(1);
    assert_eq!(app.ancestors.len(), 1);
}

#[test]
fn save_and_reload_keeps_the_lineage_end_to_end() {
    let mut app = GenoTools::for_tests();
    let tpl = "AAAACCCCGGGG";
    open_doc(&mut app, "tpl", tpl);
    app.adopt_product(product("amp", "ACACACACAC", pcr(("tpl", tpl))), None);
    app.close_tab(1);

    let path = std::env::temp_dir().join(format!("genotools-e2e-{}.grsx", std::process::id()));
    app.write_session(path.clone()).unwrap();

    let mut fresh = GenoTools::for_tests();
    fresh.open_session_now(path.clone());
    let _ = std::fs::remove_file(&path);

    let Some(Tab::Sequence(leaf)) = fresh.tabs.last() else {
        panic!("no document");
    };

    assert_eq!(fresh.ancestors.len(), 1);
    assert_eq!(
        leaf.data.parents[0].uid,
        fresh.ancestors.keys().next().cloned()
    );
}

/// Devuelve el índice de pestaña y el uid de la plantilla.
fn history_chain(app: &mut GenoTools) -> (usize, String) {
    open_doc(app, "tpl", "AAAACCCCGGGG");
    app.adopt_product(
        product("amp", "ACACACACAC", pcr(("tpl", "AAAACCCCGGGG"))),
        None,
    );
    let index = app
        .tabs
        .iter()
        .position(|t| matches!(t, Tab::Sequence(d) if d.data.sequence.name == "tpl"))
        .expect("tpl tab");
    let Tab::Sequence(tpl) = &app.tabs[index] else {
        unreachable!()
    };
    (index, tpl.data.uid.clone().unwrap())
}

#[test]
fn clicking_an_open_ancestor_switches_tabs() {
    let mut app = GenoTools::for_tests();
    let (tpl_index, tpl_uid) = history_chain(&mut app);
    let tabs = app.tabs.len();

    assert_eq!(app.active, tabs - 1);

    app.open_history_node(&tpl_uid);

    assert_eq!(app.tabs.len(), tabs);
    assert_eq!(app.active, tpl_index);
}

#[test]
fn clicking_a_stored_ancestor_opens_it() {
    let mut app = GenoTools::for_tests();
    let (tpl_index, tpl_uid) = history_chain(&mut app);

    // Cierra el padre: queda solo en el pool de ancestros.
    app.close_tab(tpl_index);
    assert!(app.ancestors.contains_key(&tpl_uid));
    let tabs = app.tabs.len();

    app.open_history_node(&tpl_uid);

    assert_eq!(app.tabs.len(), tabs + 1);
    let Some(Tab::Sequence(document)) = app.tabs.get(app.active) else {
        panic!("no document");
    };
    assert_eq!(document.data.uid.as_deref(), Some(tpl_uid.as_str()));
    assert!(document.data.parents.is_empty());

    // Segundo clic: ya está abierto, no se duplica.
    app.open_history_node(&tpl_uid);
    assert_eq!(app.tabs.len(), tabs + 1);
}

#[test]
fn trimming_to_depth_one_marks_the_boundary_and_drops_the_blobs() {
    let mut app = GenoTools::for_tests();
    let (tpl, vec, part) = ("AAAACCCCGGGG", "TTTTGGGGAAAA", "CCCCTTTTCCCC");
    open_doc(&mut app, "tpl", tpl);
    open_doc(&mut app, "vec", vec);
    app.adopt_product(product("amp", "ACACACACAC", pcr(("tpl", tpl))), None);
    app.adopt_product(
        product(
            "cl",
            "GGGGGGGGGGGG",
            cloning(("vec", vec), ("amp", "ACACACACAC"), None),
        ),
        None,
    );
    open_doc(&mut app, "part", part);
    app.adopt_product(
        product(
            "gg",
            "TCTCTCTCTCTC",
            cloning(("cl", "GGGGGGGGGGGG"), ("part", part), Some("golden_gate")),
        ),
        None,
    );
    let leaf = app.tabs.len() - 1;

    // Cierra todo salvo el producto final: los ancestros quedan en el pool.
    for index in (0..leaf).rev() {
        if matches!(app.tabs[index], Tab::Sequence(_)) {
            app.close_tab(index);
        }
    }
    app.active = app.tabs.len() - 1;
    let before = app.ancestors.len();
    assert!(before >= 2, "{before}");

    app.trim_history(1);

    let Some(Tab::Sequence(gg)) = app.tabs.get(app.active) else {
        panic!("no document");
    };
    assert!(gg.data.parents.iter().all(|p| p.trimmed));
    assert!(gg.is_dirty());
    assert!(app.ancestors.is_empty(), "{}", app.ancestors.len());
}
