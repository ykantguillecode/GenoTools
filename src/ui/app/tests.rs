use super::*;
use crate::ui::doc_tabs::DocTab;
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
fn opening_a_session_resets_the_read_compare_dialog() {
    let directory = temp_dir("open-session-compare");
    let path = directory.join("incoming.grsx");

    let mut app = GenoTools::for_tests();
    app.tabs.truncate(1);
    app.tabs.push(Tab::sequence(test_document("Working")));
    app.write_session(path.clone()).expect("session fixture");
    app.read_compare_dialog.open_for(3);

    app.open_session_now(path);

    assert!(!app.read_compare_dialog.open);
    assert_eq!(app.read_compare_dialog.source_tab, 0);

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

    wait_until("autosave failure notice", || {
        poll_job(&mut app);
        app.notice
            .as_deref()
            .is_some_and(|notice| notice.contains("Could not autosave"))
    });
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
fn opening_an_alignment_file_adds_an_msa_tab() {
    let directory = temp_dir("alignment-file");
    let path = directory.join("a.aln");
    std::fs::write(&path, ">a\nACGT-A\n>b\nACGTTA\n").unwrap();
    let bad = directory.join("bad.fa");
    std::fs::write(&bad, ">a\nACGT\n>b\nAC\n").unwrap();

    let mut app = GenoTools::default();
    app.tabs.clear();
    app.open_alignment_path(&bad);
    assert!(app.tabs.is_empty() && app.error.is_some());
    app.open_alignment_path(&path);
    assert!(matches!(app.tabs.last(), Some(Tab::MsaResults(_))));
    assert!(app.error.is_none() && app.notice.is_some());

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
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
fn tests_never_write_to_the_user_configuration() {
    save_list("recent_files.txt", &[]);

    let path = std::env::temp_dir()
        .join(format!("genotools-test-{}", std::process::id()))
        .join("recent_files.txt");
    assert_eq!(config_path("recent_files.txt"), Some(path.clone()));
    assert!(path.exists());
}

/// Repite `done` (con una pausa corta) hasta que devuelve true; si pasan 10 s, falla.
pub(crate) fn wait_until(what: &str, mut done: impl FnMut() -> bool) {
    let deadline = std::time::Instant::now() + Duration::from_secs(10);
    while !done() {
        assert!(std::time::Instant::now() < deadline, "{what}");
        std::thread::sleep(Duration::from_millis(10));
    }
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
    wait_until("el trabajo no terminó", || {
        poll_job(&mut app);
        app.autosave_if_needed(&ctx, false);
        app.background_job.is_none()
    });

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
fn tab_titles_follow_the_tabs_after_a_frame() {
    let mut app = GenoTools::for_tests();
    app.tabs = vec![
        Tab::Home,
        Tab::NewSequence,
        Tab::sequence(test_document("A")),
        Tab::sequence(test_document("B")),
    ];
    app.active = 2;
    let mut harness = frame_harness(app);

    harness.run_steps(3);

    let app = harness.state();
    let expected: Vec<String> = app.tabs.iter().map(Tab::title).collect();
    assert_eq!(app.tab_titles, expected);
}

#[test]
fn gel_save_result_is_consumed_into_the_notice() {
    let mut harness = frame_harness(GenoTools::for_tests());
    let id = crate::ui::png_export::png_save_id();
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
            Tab::Sequence(document) => Some(crate::ui::product_parts::Candidate {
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
    let meta = document.data.sequence.meta.clone();
    change(&mut document.data);
    document
        .history
        .record_meta_change(&document.data, primers, topology, meta);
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
        topology,
        document.data.sequence.meta.clone()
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

    app.add_assembly_primer(crate::ui::product_parts::AssemblyPrimerAddition {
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

#[test]
fn cloning_primers_are_undoable() {
    let mut app = GenoTools::for_tests();
    app.tabs.push(Tab::sequence(test_document("A")));
    let doc = document_id(&app, 1);
    for name in ["F", "R"] {
        app.add_assembly_primer(crate::ui::product_parts::AssemblyPrimerAddition {
            doc,
            primer: test_primer(name),
        });
    }
    let Some(Tab::Sequence(document)) = app.tabs.get_mut(1) else {
        panic!("document");
    };
    assert_eq!(document.data.primers.len(), 2);
    document.undo();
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

    let index = app.tabs.len() - 1;
    let Some(Tab::Sequence(document)) = app.tabs.get_mut(index) else {
        panic!("no document");
    };
    document.view.tab = crate::ui::doc_tabs::DocTab::History;

    let tree: Vec<(usize, String)> = app
        .history_nodes(index)
        .expect("history view is visible")
        .into_iter()
        .filter(|node| !node.label.is_empty())
        .map(|node| (node.depth, node.label))
        .collect();
    assert_eq!(
        tree,
        [
            (0, "Golden Gate".to_owned()),
            (1, "Restriction cloning".to_owned()),
            (2, "PCR".to_owned())
        ]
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

fn app_with_dna(residues: &str) -> GenoTools {
    let mut app = GenoTools::for_tests();
    app.tabs.clear();
    let mut document = test_document("dna");
    document.data.sequence.residues = residues.to_owned();
    app.tabs.push(Tab::sequence(document));
    app.active = 0;
    app
}

fn active_sequence(app: &GenoTools) -> &Sequence {
    let Some(Tab::Sequence(document)) = app.tabs.get(app.active) else {
        panic!("falta el documento");
    };
    &document.data.sequence
}

#[test]
fn protein_document_translates_the_selection() {
    let mut app = app_with_dna("CCCATGAAATAGGGG");
    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document
            .view
            .select_span(crate::model::Span { start: 3, len: 9 }, 15);
    }
    app.create_protein_document(false);
    assert_eq!(app.tabs.len(), 2);
    let protein = active_sequence(&app);
    assert_eq!(protein.residues, "MK");
    assert_eq!(protein.kind, SeqKind::Protein);
    assert_eq!(protein.topology, crate::model::Topology::Linear);
    assert!(protein.features.is_empty());
}

#[test]
fn protein_document_without_selection_uses_the_whole_sequence() {
    let mut app = app_with_dna("ATGAAATAA");
    app.create_protein_document(false);
    assert_eq!(active_sequence(&app).residues, "MK");
    let mut empty = app_with_dna("AT");
    empty.create_protein_document(false);
    assert_eq!(empty.tabs.len(), 1);
    assert!(empty.error.is_some());
}

#[test]
fn protein_document_is_refused_on_a_protein_document() {
    let mut app = app_with_dna("ATGAAATAA");
    app.create_protein_document(false);
    app.create_protein_document(false);
    assert_eq!(app.tabs.len(), 2);
}

#[test]
fn protein_document_from_the_reverse_strand_translates_the_complement() {
    // ATGAAATAA -> complemento inverso TTATTTCAT -> L F H
    let mut app = app_with_dna("ATGAAATAA");
    app.create_protein_document(true);
    assert_eq!(app.tabs.len(), 2);
    assert_eq!(active_sequence(&app).residues, "LFH");
}

#[test]
fn reverse_protein_document_gets_its_own_name() {
    let mut app = app_with_dna("ATGAAATAA");
    app.create_protein_document(true);
    assert!(
        active_sequence(&app).name.contains("reverse")
            || active_sequence(&app).name.contains("inversa")
    );
    assert_ne!(active_sequence(&app).name, "dna (protein)");
}

#[test]
fn reverse_make_protein_is_refused_on_a_protein_document() {
    let mut app = app_with_dna("ATGAAATAA");
    app.create_protein_document(false);
    app.create_protein_document(true);
    assert_eq!(app.tabs.len(), 2);
}

fn request_fold(app: &mut GenoTools, selection: Option<(usize, usize)>) {
    let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) else {
        panic!("sin documento");
    };
    document.view.anchor = selection.map(|(a, _)| a);
    document.view.head = selection.map_or(0, |(_, b)| b);
    document.view.structure.request = true;
    app.start_pending_fold(0);
}

fn structure_of(app: &GenoTools) -> &crate::ui::structure_page::StructureState {
    let Some(Tab::Sequence(document)) = app.tabs.first() else {
        panic!("sin documento");
    };
    &document.view.structure
}

fn finish_job(app: &mut GenoTools) {
    wait_until("el trabajo no terminó", || {
        poll_job(app);
        app.background_job.is_none()
    });
}

#[test]
fn fold_job_folds_the_selection_with_its_offset() {
    let mut app = app_with_dna("TTTTGGGGAAAACCCCTTTT");
    request_fold(&mut app, Some((4, 15)));
    assert!(structure_of(&app).running);
    finish_job(&mut app);

    let state = structure_of(&app);
    assert!(!state.running);
    let result = state.result.as_ref().expect("resultado");
    assert_eq!((result.offset, result.len), (4, 12));
    assert_eq!(result.structures[0].pairs[0], (0, 11));
}

#[test]
fn stale_fold_result_is_discarded_after_an_edit() {
    let mut app = app_with_dna("GGGGAAAACCCC");
    request_fold(&mut app, None);
    let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) else {
        panic!("sin documento");
    };
    document.history.version += 1;
    finish_job(&mut app);

    let state = structure_of(&app);
    assert!(state.result.is_none() && !state.running);
    assert!(state.message.is_some());
}

#[test]
fn fold_waits_while_another_job_runs() {
    let mut app = app_with_dna("GGGGAAAACCCC");
    app.background_job = Some(BackgroundJob::for_ui_test("otro trabajo"));
    request_fold(&mut app, None);
    assert!(!structure_of(&app).running);
    // La petición espera: se lanza en cuanto el otro trabajo termina.
    assert!(structure_of(&app).request);
    app.background_job = None;
    app.start_pending_fold(0);
    assert!(structure_of(&app).running && app.background_job.is_some());
}

#[test]
fn fold_job_reports_the_length_limit() {
    // El texto se compone en el hilo del trabajo (inglés en los tests).
    let mut app = app_with_dna(&"ACGT".repeat(800));
    request_fold(&mut app, None);
    finish_job(&mut app);
    let state = structure_of(&app);
    assert!(state.result.is_none() && !state.running);
    let message = state.message.as_deref().expect("mensaje");
    assert!(
        message.contains("3000 nt") && message.contains("3200"),
        "{message}"
    );
}

// ---- Fase 11 (T80): presupuesto de frame con secuencias grandes ----

fn synthetic_dna(n: usize) -> String {
    let mut seed = 0x1234_5678_9ABC_DEF0_u64;
    let mut out = String::with_capacity(n);
    while out.len() < n {
        seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = seed;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        for k in 0..32 {
            if out.len() == n {
                break;
            }
            out.push(b"ACGT"[((z >> (2 * k)) & 3) as usize] as char);
        }
    }
    out
}

fn large_doc(n: usize, features: usize) -> Document {
    let mut sequence = Sequence::new_empty(SeqKind::Dna);
    sequence.name = format!("Large {n}");
    sequence.residues = synthetic_dna(n);
    let step = (n / features.max(1)).max(1);
    sequence.features = (0..features)
        .map(|i| {
            let start = (i * step).min(n.saturating_sub(901));
            Feature {
                name: format!("f{i}"),
                kind: "CDS".to_owned(),
                strand: if i % 2 == 0 {
                    crate::model::Strand::Forward
                } else {
                    crate::model::Strand::Reverse
                },
                ranges: crate::model::single_range(start..start + 900),
                qualifiers: Vec::new(),
            }
        })
        .collect();
    let mut document = Document::from_data(crate::model::DocumentData::new(sequence));
    document.mark_saved();
    document
}

fn bench_harness(app: GenoTools) -> egui_kittest::Harness<'static, GenoTools> {
    egui_kittest::Harness::builder()
        .with_size(egui::vec2(900.0, 600.0))
        .with_theme(egui::Theme::Dark)
        .with_os(egui::os::OperatingSystem::Nix)
        .with_accessibility_check(false)
        .with_max_steps(64)
        .with_context_setup(|ctx| {
            crate::ui::fonts::setup(ctx);
            crate::ui::theme::setup_text_styles(ctx);
        })
        .build_eframe(move |_cc| app)
}

fn bench_doc<'a>(h: &'a mut egui_kittest::Harness<'static, GenoTools>) -> &'a mut Document {
    match &mut h.state_mut().tabs[0] {
        Tab::Sequence(document) => document,
        _ => unreachable!("la pestaña 0 es un documento"),
    }
}

fn frame_ms(h: &mut egui_kittest::Harness<'static, GenoTools>) -> f64 {
    let started = Instant::now();
    h.step();
    started.elapsed().as_secs_f64() * 1000.0
}

fn median_max(mut v: Vec<f64>) -> (f64, f64) {
    v.sort_by(|a, b| a.total_cmp(b));
    (v[v.len() / 2], v[v.len() - 1])
}

#[test]
#[ignore = "benchmark manual"]
fn large_sequence_frame_budget() {
    let sizes = std::env::var("LARGE_MBP").unwrap_or_else(|_| "1,20,50".to_owned());
    println!(
        "| Mbp | feats | from_data | 1er frame | Seq med/max | Mapa med/max | todo sel | 6 marcos | is_dirty | edicion+frame | rebuild | find 8nt |"
    );
    for mbp in sizes.split(',').map(|s| s.trim().parse::<usize>().unwrap()) {
        for features in [0_usize, 10_000] {
            let n = mbp * 1_000_000;
            let t = Instant::now();
            let mut document = large_doc(n, features);
            let from_data = t.elapsed().as_secs_f64() * 1000.0;
            document.view.tab = DocTab::Sequence;
            let mut app = GenoTools::for_tests();
            app.tabs = vec![Tab::sequence(document)];
            app.active = 0;
            let mut h = bench_harness(app);
            let first = frame_ms(&mut h);

            let mut seq_frames = Vec::new();
            for k in 0..30 {
                bench_doc(&mut h).view.scroll_to = Some(n / 30 * k + 12_345);
                seq_frames.push(frame_ms(&mut h));
            }
            let (seq_med, seq_max) = median_max(seq_frames);

            bench_doc(&mut h).view.tab = DocTab::Map;
            h.step();
            let map_frames: Vec<f64> = (0..30).map(|_| frame_ms(&mut h)).collect();
            let (map_med, map_max) = median_max(map_frames);
            bench_doc(&mut h).view.tab = DocTab::Sequence;
            h.step();

            bench_doc(&mut h).select_all();
            let all_sel = frame_ms(&mut h);
            bench_doc(&mut h).view.clear_selection();

            bench_doc(&mut h).view.frames = crate::ui::seqview::FrameMode::Six;
            h.step();
            let six = median_max((0..5).map(|_| frame_ms(&mut h)).collect()).0;
            bench_doc(&mut h).view.frames = crate::ui::seqview::FrameMode::Off;
            h.step();

            let t = Instant::now();
            let dirty = bench_doc(&mut h).is_dirty();
            let is_dirty = t.elapsed().as_secs_f64() * 1000.0;
            assert!(!dirty);

            let t = Instant::now();
            bench_doc(&mut h).apply_edit(crate::ui::edit_input::EditCmd::Replace {
                start: n / 2,
                end: n / 2,
                text: "A".to_owned(),
            });
            h.step();
            let edit = t.elapsed().as_secs_f64() * 1000.0;

            let t = Instant::now();
            bench_doc(&mut h).pending = Instant::now().checked_sub(Duration::from_secs(10));
            let ctx = h.ctx.clone();
            bench_doc(&mut h).flush_analysis(&ctx);
            let rebuild = t.elapsed().as_secs_f64() * 1000.0;

            let t = Instant::now();
            let hits = crate::analysis::search::find_sequence(
                &bench_doc(&mut h).data.sequence,
                "GATTACAG",
            );
            let find = t.elapsed().as_secs_f64() * 1000.0;

            println!(
                "| {mbp} | {features} | {from_data:.0} ms | {first:.0} ms | {seq_med:.1}/{seq_max:.1} ms | {map_med:.1}/{map_max:.1} ms | {all_sel:.1} ms | {six:.1} ms | {is_dirty:.1} ms | {edit:.0} ms | {rebuild:.0} ms | {find:.0} ms ({} hits) |",
                hits.len()
            );
            assert!(seq_med < 5000.0 && map_med < 5000.0);
        }
    }
}

fn two_primer_app(tab: DocTab) -> egui_kittest::Harness<'static, GenoTools> {
    let mut document = test_document("A");
    document.mark_saved();
    meta_change(&mut document, |d| d.primers.push(test_primer("P1")));
    meta_change(&mut document, |d| d.primers.push(test_primer("P2")));
    document.view.tab = tab;
    let mut app = GenoTools::for_tests();
    app.tabs = vec![Tab::sequence(document)];
    app.active = 0;
    // Sin autoguardado: su spinner impide que `run` se asiente en máquinas lentas.
    app.last_autosave = Some(Instant::now());
    let mut harness = frame_harness(app);
    harness.run();
    harness
}

fn primer_count(harness: &egui_kittest::Harness<'static, GenoTools>) -> usize {
    match &harness.state().tabs[0] {
        Tab::Sequence(document) => document.data.primers.len(),
        _ => unreachable!(),
    }
}

#[test]
fn undo_shortcut_works_outside_the_sequence_tab() {
    let mut harness = two_primer_app(DocTab::Map);
    harness.key_press_modifiers(egui::Modifiers::COMMAND, egui::Key::Z);
    harness.run();
    assert_eq!(primer_count(&harness), 1);
}

#[test]
fn sequence_tab_does_not_double_undo() {
    let mut harness = two_primer_app(DocTab::Sequence);
    harness.key_press_modifiers(egui::Modifiers::COMMAND, egui::Key::Z);
    harness.run();
    assert!(primer_count(&harness) >= 1, "se deshizo más de un paso");
}

#[test]
fn copy_shortcut_on_the_map_tab() {
    let mut harness = two_primer_app(DocTab::Map);
    let Tab::Sequence(document) = &mut harness.state_mut().tabs[0] else {
        unreachable!()
    };
    document.data.sequence.residues = "ACGTACGT".to_owned();
    document.view.select(0, 3);
    harness.step();
    // Un solo paso: `key_press` suelta la tecla en otro fotograma y borra la salida.
    harness.input_mut().events.extend([
        egui::Event::ModifiersChanged(egui::Modifiers::COMMAND),
        egui::Event::Key {
            key: egui::Key::C,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers: egui::Modifiers::COMMAND,
        },
    ]);
    harness.step();
    let copied =
        harness.output().platform_output.commands.iter().any(
            |command| matches!(command, egui::OutputCommand::CopyText(text) if text == "ACGT"),
        );
    assert!(copied);
}

#[test]
fn a_lane_pointing_at_a_missing_document_is_dropped_with_a_warning() {
    let directory = temp_dir("gel-lane-missing");
    let path = directory.join("lanes.grsx");

    let mut app = GenoTools::for_tests();
    app.tabs.truncate(1);
    let mut doc = test_document("Working");
    doc.data.uid = Some("here".to_owned());
    let mut other = test_document("Other");
    other.data.uid = Some("other".to_owned());
    doc.view.gel_documents = vec!["other".to_owned(), "gone".to_owned()];
    app.tabs.push(Tab::sequence(doc));
    app.tabs.push(Tab::sequence(other));
    app.write_session(path.clone()).expect("session fixture");

    app.open_session_now(path);

    let Some(Tab::Sequence(doc)) = app
        .tabs
        .iter()
        .find(|t| matches!(t, Tab::Sequence(d) if d.data.uid.as_deref() == Some("here")))
    else {
        panic!("the working document must be restored");
    };
    assert_eq!(doc.view.gel_documents, ["other"]);
    let notice = app.notice.clone().unwrap_or_default();
    assert!(
        notice.contains("gel lane") || notice.contains("carril"),
        "no warning: {notice:?}"
    );

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn each_lane_keeps_its_own_enzymes() {
    let doc = test_document("Lane");
    let a = crate::analysis::gel::external_lane(&doc.data.sequence, &[0], &[]);
    let b = crate::analysis::gel::external_lane(&doc.data.sequence, &[1], &[]);
    assert_ne!(a.label, b.label);
}

#[test]
fn open_consensus_leaves_the_reference_unchanged() {
    let mut app = GenoTools::for_tests();
    open_doc(&mut app, "ref", "AAAAAAAAAA");
    let reference = app.tabs.len() - 1;
    let sequence = {
        let Tab::Sequence(doc) = &app.tabs[reference] else {
            panic!("reference tab");
        };
        let mut consensus = doc.data.sequence.clone();
        consensus.residues = "AANNNAAAAA".to_owned();
        consensus.name = "ref (consensus)".to_owned();
        consensus
    };

    app.open_consensus_document(sequence);

    assert_eq!(app.tabs.len(), reference + 2);
    assert_eq!(app.active, reference + 1);
    assert!(app.notice.as_deref().is_some_and(|n| n.contains('3')));
    let Tab::Sequence(original) = &app.tabs[reference] else {
        panic!("reference tab");
    };
    assert_eq!(original.data.sequence.residues, "AAAAAAAAAA");
    assert!(!original.history.can_undo());
    let Tab::Sequence(opened) = &app.tabs[reference + 1] else {
        panic!("consensus tab");
    };
    assert_eq!(opened.data.sequence.residues, "AANNNAAAAA");
    assert_ne!(opened.id, original.id);
}

fn app_with_collections() -> GenoTools {
    let mut app = GenoTools::for_tests();
    let mut first = test_document("Alpha");
    first.view.collections = vec!["Cloning".to_owned(), "Shared".to_owned()];
    first.data.sequence.features.push(Feature {
        name: "lacZ".to_owned(),
        kind: "CDS".to_owned(),
        strand: crate::model::Strand::Forward,
        ranges: vec![0..6],
        qualifiers: Vec::new(),
    });
    let mut second = test_document("Beta");
    second.view.collections = vec!["Shared".to_owned()];
    app.tabs = vec![Tab::sequence(first), Tab::sequence(second)];
    app.active = 0;
    app
}

#[test]
fn collections_round_trip_through_the_session() {
    let directory = temp_dir("collections-round-trip");
    let path = directory.join("collections.grsx");
    let mut app = app_with_collections();
    app.write_session(path.clone()).expect("session fixture");

    app.open_session_now(path);

    assert_eq!(app.collection_names(), ["Cloning", "Shared"]);
    assert_eq!(
        app.collection_members("Shared")
            .into_iter()
            .map(|(_, name)| name)
            .collect::<Vec<_>>(),
        ["Alpha", "Beta"]
    );
}

#[test]
fn a_repeated_or_empty_collection_name_is_dropped() {
    let names: Vec<String> = ["  A ", "A", "", "   ", "B"]
        .into_iter()
        .map(str::to_owned)
        .collect();
    assert_eq!(crate::ui::seqview::clean_collections(&names), ["A", "B"]);
    let many: Vec<String> = (0..20).map(|i| format!("c{i}")).collect();
    assert_eq!(crate::ui::seqview::clean_collections(&many).len(), 8);
    let long = vec!["x".repeat(100)];
    assert_eq!(crate::ui::seqview::clean_collections(&long)[0].len(), 40);

    let mut document = test_document("Doc");
    document.apply_workspace(&crate::session::WorkspaceState {
        collections: vec!["Z".to_owned(), "Z".to_owned(), String::new()],
        ..Default::default()
    });
    assert_eq!(document.view.collections, ["Z"]);
}

#[test]
fn the_collection_filter_matches_a_feature_name() {
    let app = app_with_collections();
    assert!(app.collection_member_matches(0, "LACZ"));
    assert!(app.collection_member_matches(0, "alp"));
    assert!(!app.collection_member_matches(1, "lacz"));
    assert!(app.collection_member_matches(1, ""));
}

#[test]
fn adding_the_active_document_to_a_collection_marks_the_session_dirty() {
    let mut app = GenoTools::for_tests();
    let mut document = test_document("Doc");
    document.mark_saved();
    app.tabs = vec![Tab::sequence(document)];
    app.active = 0;
    assert!(!app.tabs[0].is_dirty());

    app.set_active_collection("Set", true);
    assert_eq!(app.collection_names(), ["Set"]);
    assert!(app.tabs[0].is_dirty());

    app.set_active_collection("Set", false);
    assert!(app.collection_names().is_empty());
    assert!(!app.tabs[0].is_dirty());
}
