//! Pruebas de integración del formato `.grsx`.

use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::analysis::assembly_primers;
use crate::analysis::overlap::{self, AssemblyFragment, AssemblyOptions};
use crate::analysis::pcr::{self, PcrOptions};
use crate::analysis::primer_design::DesignOptions;
use crate::analysis::tm::TmParams;
use crate::model::primer::Primer;
use crate::model::provenance::{
    OverlapExternalPrimerRef, OverlapExternalPrimers, OverlapProvenance, PcrParameters,
    PcrProvenance, PrimerRef, TemplateRef,
};
use crate::model::{DocumentData, Feature, Provenance, SeqKind, Sequence, Strand, Topology};
use crate::ui::pcr_page;
use crate::ui::seqview::{Document, save_documents};

use super::load_session;

use crate::session::container::SessionWriter;
use crate::session::grsx::StoredDocument;

fn temporary_directory() -> PathBuf {
    static NEXT_DIRECTORY: AtomicUsize = AtomicUsize::new(0);

    let id = NEXT_DIRECTORY.fetch_add(1, Ordering::Relaxed);
    let directory =
        std::env::temp_dir().join(format!("genotools-session-it-{}-{id}", std::process::id(),));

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
        ranges: crate::model::single_range(0..9),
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

fn pcr_provenance(document: &Document) -> Provenance {
    let sequence = &document.data.sequence;

    let forward = &document.data.primers[0];
    let reverse = &document.data.primers[1];

    Provenance::Pcr(PcrProvenance {
        created_at: "2026-01-01T00:00:00Z".to_owned(),
        application: "GenoTools-test".to_owned(),
        template: TemplateRef::new(sequence, None),
        forward: PrimerRef::new(forward, Some((0, Strand::Forward)), &[]),
        reverse: PrimerRef::new(reverse, Some((12, Strand::Reverse)), &[]),
        product_len: 20,
        parameters: PcrParameters {
            max_mismatches: 0,
            three_prime_window: 5,
            max_three_prime_mismatches: Some(0),
            require_exact_three_prime_end: true,
            min_product: 50,
            max_product: 5_000,
            circular_products: false,
        },
    })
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

    save_documents(&path, &[&first, &second, &third], Some(2)).unwrap();

    let loaded = load_session(&path).unwrap();

    assert_eq!(loaded.documents.len(), 3,);

    assert_eq!(loaded.active_document, Some(2),);

    for (index, original) in [&first, &second, &third].into_iter().enumerate() {
        let restored = &Document::from_stored(loaded.documents[index].clone());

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

    save_documents(&path, &[&original], Some(0)).unwrap();

    let loaded = load_session(&path).unwrap();

    let restored = &Document::from_stored(loaded.documents[0].clone());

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

    save_documents(&path, &[&original], Some(0)).unwrap();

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

    save_documents(&path, &[&first], Some(0)).unwrap();

    // Sobrescribimos con un manifiesto que
    // anuncia un documento inexistente.
    let mut writer = SessionWriter::new(std::fs::File::create(&path).unwrap()).unwrap();

    writer
        .add_text(
            super::MANIFEST_ENTRY,
            r#"{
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

#[test]
fn pcr_product_session_round_trip_preserves_sequence_provenance_and_report() {
    let directory = temporary_directory();

    let path = directory.join("pcr-product.grsx");

    let mut template = Sequence::new_empty(SeqKind::Dna);

    template.name = "PCR template".to_owned();
    template.description = "Plantilla de prueba".to_owned();
    template.topology = Topology::Linear;
    template.residues = "AAAACCCCGGGG".to_owned();

    template.features.push(Feature {
        name: "Amplicon feature".to_owned(),
        kind: "misc_feature".to_owned(),
        strand: Strand::Forward,
        ranges: crate::model::single_range(4..12),
        qualifiers: vec![("label".to_owned(), "Amplicon feature".to_owned())],
    });

    let mut data = DocumentData::new(template);

    data.primers.push(Primer {
        name: "Forward".to_owned(),
        sequence: "CCCC".to_owned(),
        tail_len: 0,
        color: None,
    });

    data.primers.push(Primer {
        name: "Reverse".to_owned(),
        sequence: "CCCC".to_owned(),
        tail_len: 0,
        color: None,
    });

    data.reaction = TmParams {
        oligo_nm: 250.0,
        mono_mm: 75.0,
        mg_mm: 2.0,
        dntp_mm: 0.8,
    };

    let options = PcrOptions {
        min_product: 1,
        ..PcrOptions::default()
    };

    let products = pcr::simulate(
        &data.sequence,
        &data.primers[0],
        &data.primers[1],
        &data.reaction,
        &options,
    )
    .expect("PCR simulation");

    let product = products
        .iter()
        .find(|product| product.accepted())
        .expect("accepted PCR product");

    let source = PathBuf::from("/tmp/pcr-template.gb");

    let provenance = PcrProvenance::from_product(
        &data.sequence,
        Some(source),
        &data.primers[0],
        &data.primers[1],
        product,
        &options,
    )
    .expect("PCR provenance");

    let product_document =
        pcr_page::product_document(&data, product, provenance.clone()).expect("product document");

    assert_eq!(
        product_document.data.sequence.name,
        "amplicon of PCR template"
    );
    assert_eq!(product_document.data.sequence.topology, Topology::Linear);
    assert_eq!(
        product_document.data.sequence.residues,
        product.sequence.as_deref().expect("product sequence"),
    );
    assert_eq!(product_document.data.reaction, data.reaction);
    assert_eq!(
        product_document.data.provenance,
        Some(Provenance::Pcr(provenance.clone())),
    );
    assert_eq!(product_document.data.sequence.features, product.features);
    assert!(product_document.is_dirty());

    save_documents(&path, &[&product_document], Some(0)).expect("session save");

    let loaded = load_session(&path).expect("session load");

    let restored = &Document::from_stored(loaded.documents[0].clone());

    assert_eq!(
        restored.data.provenance,
        Some(Provenance::Pcr(provenance.clone())),
    );
    assert_eq!(
        restored.data.sequence.residues,
        product.sequence.as_deref().expect("product sequence"),
    );
    assert_eq!(restored.data.reaction, data.reaction);
    assert_eq!(restored.data.sequence.topology, Topology::Linear);
    assert_eq!(restored.data.sequence.features, product.features);
    assert!(!restored.is_dirty());

    let report = crate::report::markdown(&restored.data);

    assert!(report.contains("## Provenance"));
    assert!(report.contains("- Method: PCR"));
    assert!(report.contains(&provenance.template.fingerprint));
    assert!(report.contains("/tmp/pcr-template.gb"));
    assert!(report.contains("- Product length: 8 bp"));

    let _ = std::fs::remove_file(&path);

    let _ = std::fs::remove_dir(directory);
}

#[test]
fn designed_junction_session_round_trip_preserves_product_and_internal_primer() {
    let directory = temporary_directory();

    let path = directory.join("designed-junction.grsx");

    let mut left = Sequence::new_empty(SeqKind::Dna);

    left.name = "Left".to_owned();
    left.residues = "AAAACCCCGGGG".to_owned();

    let mut right = Sequence::new_empty(SeqKind::Dna);

    right.name = "Right".to_owned();
    right.residues = "TTTTAAAA".to_owned();

    let fragments = [
        AssemblyFragment::forward(&left),
        AssemblyFragment::forward(&right),
    ];

    let assembly = overlap::assemble_designed(&fragments, 4).expect("designed assembly");

    let options = AssemblyOptions {
        min_overlap: 4,
        max_overlap: 4,
        ..Default::default()
    };

    let sources = [Some(PathBuf::from("/tmp/left.gb")), None];

    let provenance = OverlapProvenance::from_assembly(&fragments, &sources, &assembly, &options)
        .expect("designed provenance");

    assert_eq!(provenance.designed_junctions.len(), 1);
    assert_eq!(provenance.designed_junctions[0].left, 0);
    assert_eq!(provenance.designed_junctions[0].right, 1);
    assert_eq!(provenance.designed_junctions[0].overlap_len, 4);
    assert_eq!(provenance.designed_junctions[0].sequence, "GGGG");

    let data = overlap::product_document(
        &assembly,
        provenance.clone(),
        Vec::new(),
        "Designed assembly".into(),
    );

    let product = Document::from_data(data);

    let design_options = DesignOptions {
        min_len: 4,
        max_len: 4,
        preferred_len: 4,
        min_tm: -200.0,
        max_tm: 200.0,
        preferred_tm: 0.0,
        max_tm_difference: 200.0,
        min_gc: 0.0,
        max_gc: 100.0,
        min_product: 1,
        max_product: 10_000,
        flank: 10,
        max_results: 10,
    };

    let internal = assembly_primers::design_internal_primers(
        &fragments,
        &assembly,
        &TmParams::default(),
        &design_options,
    )
    .expect("designed internal primers");

    assert_eq!(internal.len(), 1);
    assert_eq!(internal[0].primer.name, "Right_F_j1");
    assert_eq!(internal[0].primer.tail(), "GGGG");

    let mut right_document = Document::from_data(DocumentData::new(right));

    right_document.data.primers.push(internal[0].primer.clone());

    assert!(right_document.is_dirty());

    save_documents(&path, &[&product, &right_document], Some(0)).expect("session save");

    let loaded = load_session(&path).expect("session load");

    let restored_product = &Document::from_stored(loaded.documents[0].clone());
    let restored_right = &Document::from_stored(loaded.documents[1].clone());

    assert_eq!(
        restored_product.data.sequence.residues,
        "AAAACCCCGGGGTTTTAAAA"
    );
    assert_eq!(
        restored_product.data.provenance,
        Some(Provenance::Overlap(provenance.clone())),
    );
    assert_eq!(
        restored_right.data.primers,
        vec![internal[0].primer.clone()]
    );
    assert_eq!(restored_right.data.primers[0].tail_len, 4);
    assert!(!restored_right.is_dirty());

    let report = crate::report::markdown(&restored_product.data);

    assert!(report.contains("- Designed junctions:"));
    assert!(report.contains("**Left → Right**"));
    assert!(report.contains("`GGGG` (4 bp)"));
    assert!(report.contains("- Product length: 20 bp"));

    let _ = std::fs::remove_file(&path);
    let _ = std::fs::remove_dir(directory);
}

#[test]
fn session_round_trips_a_cloning_product() {
    use crate::model::provenance::{CloningPartRef, CloningProvenance, JunctionRef};

    let directory = temporary_directory();

    let path = directory.join("cloning-product.grsx");

    let part = |name: &str| CloningPartRef {
        name: name.to_owned(),
        topology: Topology::Linear,
        length: 40,
        source: Some(PathBuf::from("/tmp/vec.gb")),
        fingerprint: "0123456789abcdef".to_owned(),
        enzymes: vec!["EcoRI".to_owned(), "BamHI".to_owned()],
        fragment_start: 6,
        fragment_len: 30,
        orientation: overlap::Orientation::Reverse,
    };

    let provenance = Provenance::Cloning(CloningProvenance {
        created_at: "2026-01-01T00:00:00Z".to_owned(),
        application: "0.1.0".to_owned(),
        vector: part("pVec"),
        inserts: vec![part("gene")],
        junctions: vec![JunctionRef {
            position: 9,
            end: "5' AATT".to_owned(),
            enzymes: "EcoRI/EcoRI".to_owned(),
        }],
        product_len: 12,
        topology: Topology::Circular,
        dropped_features: vec!["across-cut".to_owned()],
        protocol: None,
    });

    let mut sequence = Sequence::new_empty(SeqKind::Dna);

    sequence.name = "Product".to_owned();
    sequence.residues = "AAAACCCCGGGG".to_owned();
    sequence.topology = Topology::Circular;

    let mut data = DocumentData::new(sequence);

    data.provenance = Some(provenance.clone());

    let document = Document::from_data(data);

    save_documents(&path, &[&document], Some(0)).expect("session save");

    let loaded = load_session(&path).expect("session load");

    let restored = Document::from_stored(loaded.documents[0].clone());

    assert_eq!(restored.data.provenance, Some(provenance));
    assert_eq!(restored.data.sequence.topology, Topology::Circular);
    assert!(crate::report::markdown(&restored.data).contains("position 10: 5' AATT"));

    let _ = std::fs::remove_file(&path);

    let _ = std::fs::remove_dir(directory);
}

#[test]
fn session_round_trips_a_golden_gate_product() {
    use crate::model::provenance::{CloningPartRef, CloningProvenance, GOLDEN_GATE};

    let directory = temporary_directory();
    let path = directory.join("golden-gate-product.grsx");
    let part = |name: &str| CloningPartRef {
        name: name.to_owned(),
        topology: Topology::Linear,
        length: 40,
        source: None,
        fingerprint: "0123456789abcdef".to_owned(),
        enzymes: vec!["BsaI".to_owned()],
        fragment_start: 6,
        fragment_len: 30,
        orientation: overlap::Orientation::Forward,
    };
    let provenance = Provenance::Cloning(CloningProvenance {
        created_at: "2026-01-01T00:00:00Z".to_owned(),
        application: "0.1.0".to_owned(),
        vector: part("pVec"),
        inserts: vec![part("gene")],
        junctions: Vec::new(),
        product_len: 12,
        topology: Topology::Circular,
        dropped_features: Vec::new(),
        protocol: Some(GOLDEN_GATE.to_owned()),
    });
    let mut sequence = Sequence::new_empty(SeqKind::Dna);
    sequence.name = "Product".to_owned();
    sequence.residues = "AAAACCCCGGGG".to_owned();
    sequence.topology = Topology::Circular;
    let mut data = DocumentData::new(sequence);
    data.provenance = Some(provenance.clone());
    let document = Document::from_data(data);

    save_documents(&path, &[&document], Some(0)).expect("session save");
    let loaded = load_session(&path).expect("session load");
    let restored = Document::from_stored(loaded.documents[0].clone());

    assert_eq!(restored.data.provenance, Some(provenance));
    assert!(crate::report::markdown(&restored.data).contains("- Method: Golden Gate (Type IIS)"));

    let _ = std::fs::remove_file(&path);
    let _ = std::fs::remove_dir(directory);
}

#[test]
fn session_round_trips_a_gateway_product() {
    use crate::model::provenance::{CloningPartRef, CloningProvenance, GATEWAY_LR};

    let directory = temporary_directory();
    let path = directory.join("gateway-product.grsx");
    let part = |name: &str| CloningPartRef {
        name: name.to_owned(),
        topology: Topology::Linear,
        length: 40,
        source: None,
        fingerprint: "0123456789abcdef".to_owned(),
        enzymes: Vec::new(),
        fragment_start: 6,
        fragment_len: 30,
        orientation: overlap::Orientation::Forward,
    };
    let provenance = Provenance::Cloning(CloningProvenance {
        created_at: "2026-01-01T00:00:00Z".to_owned(),
        application: "0.1.0".to_owned(),
        vector: part("pVec"),
        inserts: vec![part("gene")],
        junctions: Vec::new(),
        product_len: 12,
        topology: Topology::Circular,
        dropped_features: Vec::new(),
        protocol: Some(GATEWAY_LR.to_owned()),
    });
    let mut sequence = Sequence::new_empty(SeqKind::Dna);
    sequence.name = "Product".to_owned();
    sequence.residues = "AAAACCCCGGGG".to_owned();
    sequence.topology = Topology::Circular;
    let mut data = DocumentData::new(sequence);
    data.provenance = Some(provenance.clone());
    let document = Document::from_data(data);

    save_documents(&path, &[&document], Some(0)).expect("session save");
    let loaded = load_session(&path).expect("session load");
    let restored = Document::from_stored(loaded.documents[0].clone());

    assert_eq!(restored.data.provenance, Some(provenance));
    assert!(crate::report::markdown(&restored.data).contains("- Method: Gateway LR recombination"));

    let _ = std::fs::remove_file(&path);
    let _ = std::fs::remove_dir(directory);
}

#[test]
fn overlap_product_session_round_trip_preserves_sequence_provenance_and_report() {
    let directory = temporary_directory();

    let path = directory.join("overlap-product.grsx");

    let mut left = Sequence::new_empty(SeqKind::Dna);

    left.name = "Left".to_owned();
    left.residues = "AAAACCCCGGGG".to_owned();

    left.features.push(Feature {
        name: "Left feature".to_owned(),
        kind: "misc_feature".to_owned(),
        strand: Strand::Forward,
        ranges: crate::model::single_range(0..4),
        qualifiers: Vec::new(),
    });

    let mut right = Sequence::new_empty(SeqKind::Dna);

    right.name = "Right".to_owned();
    right.residues = "GGGGTTTTAAAA".to_owned();

    right.features.push(Feature {
        name: "Right feature".to_owned(),
        kind: "misc_feature".to_owned(),
        strand: Strand::Forward,
        ranges: crate::model::single_range(8..12),
        qualifiers: Vec::new(),
    });

    let fragments = [
        AssemblyFragment::forward(&left),
        AssemblyFragment::forward(&right),
    ];

    let options = AssemblyOptions {
        min_overlap: 4,
        max_overlap: 12,
        ..Default::default()
    };

    let assembly = overlap::assemble(&fragments, &options).expect("overlap assembly");

    let sources = [Some(PathBuf::from("/tmp/left.gb")), None];

    let forward = Primer {
        name: "extF".to_owned(),
        sequence: "GGAAAACCCC".to_owned(),
        tail_len: 2,
        color: None,
    };

    let reverse = Primer {
        name: "extR".to_owned(),
        sequence: "AATTTTAAAA".to_owned(),
        tail_len: 2,
        color: None,
    };

    let external_sites =
        assembly_primers::validate_external_primers(&assembly.residues, &forward, &reverse)
            .expect("external primers");

    let mut provenance =
        OverlapProvenance::from_assembly(&fragments, &sources, &assembly, &options)
            .expect("overlap provenance");

    provenance.external_primers = Some(OverlapExternalPrimers {
        forward: OverlapExternalPrimerRef::new(
            &forward,
            "Left".to_owned(),
            Some(PathBuf::from("/tmp/left.gb")),
            external_sites.forward.start,
            external_sites.forward.direction,
        ),
        reverse: OverlapExternalPrimerRef::new(
            &reverse,
            "Right".to_owned(),
            None,
            external_sites.reverse.start,
            external_sites.reverse.direction,
        ),
    });

    let data = overlap::product_document(
        &assembly,
        provenance.clone(),
        vec![forward.clone(), reverse.clone()],
        "Assembly".into(),
    );

    let document = Document::from_data(data);

    assert!(document.is_dirty());
    assert_eq!(document.data.sequence.residues, "AAAACCCCGGGGTTTTAAAA");
    assert_eq!(document.data.sequence.features, assembly.features);
    assert_eq!(
        document.data.primers,
        vec![forward.clone(), reverse.clone()]
    );
    assert_eq!(
        document.data.provenance,
        Some(Provenance::Overlap(provenance.clone())),
    );

    save_documents(&path, &[&document], Some(0)).expect("session save");

    let loaded = load_session(&path).expect("session load");

    let restored = &Document::from_stored(loaded.documents[0].clone());

    assert_eq!(
        restored.data.provenance,
        Some(Provenance::Overlap(provenance.clone())),
    );
    assert_eq!(restored.data.sequence.residues, "AAAACCCCGGGGTTTTAAAA");
    assert_eq!(restored.data.sequence.features, assembly.features);
    assert_eq!(
        restored.data.primers,
        vec![forward.clone(), reverse.clone()]
    );
    assert!(!restored.is_dirty());

    let report = crate::report::markdown(&restored.data);

    assert!(report.contains("## Provenance"));
    assert!(report.contains("- Method: Overlap extension PCR"));
    assert!(report.contains("**Left**"));
    assert!(report.contains("**Right**"));
    assert!(report.contains(&provenance.fragments[0].fingerprint));
    assert!(report.contains("/tmp/left.gb"));
    assert!(report.contains("- Product length: 20 bp"));
    assert!(report.contains("- External primers:"));
    assert!(report.contains("**extF** `GGAAAACCCC`"));
    assert!(report.contains("**extR** `AATTTTAAAA`"));
    assert!(report.contains("site 1 +"));
    assert!(report.contains("site 13 −"));

    let _ = std::fs::remove_file(&path);

    let _ = std::fs::remove_dir(directory);
}

#[test]
fn circular_overlap_product_session_round_trip() {
    let directory = temporary_directory();
    let path = directory.join("circular-overlap.grsx");
    let (h1, h2, h3) = ("ACGGTCAT", "TTGCAGCC", "GATCCGTA");
    let make = |name: &str, residues: String| {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = name.to_owned();
        sequence.residues = residues;

        sequence
    };
    let ring = [
        make("A", format!("{h3}AACCGT{h1}")),
        make("B", format!("{h1}CCTTAG{h2}")),
        make("C", format!("{h2}GGATCA{h3}")),
    ];
    let fragments: Vec<_> = ring.iter().map(AssemblyFragment::forward).collect();
    let options = AssemblyOptions {
        min_overlap: 8,
        max_overlap: 8,
        circular: true,
        method: overlap::HomologyMethod::NebuilderHifi,
    };
    let assembly = overlap::assemble(&fragments, &options).expect("circular assembly");

    assert!(assembly.circular);

    let provenance =
        OverlapProvenance::from_assembly(&fragments, &[None, None, None], &assembly, &options)
            .expect("provenance");
    let data = overlap::product_document(&assembly, provenance.clone(), Vec::new(), "Ring".into());
    let document = Document::from_data(data);

    save_documents(&path, &[&document], Some(0)).expect("session save");

    let loaded = load_session(&path).expect("session load");
    let restored = Document::from_stored(loaded.documents[0].clone());

    assert_eq!(
        restored.data.sequence.topology,
        crate::model::Topology::Circular
    );
    assert_eq!(
        restored.data.provenance,
        Some(Provenance::Overlap(provenance)),
    );
    assert!(
        crate::report::markdown(&restored.data)
            .contains("- Method: NEBuilder HiFi · Product topology: circular")
    );

    let _ = std::fs::remove_file(&path);
    let _ = std::fs::remove_dir(directory);
}

#[test]
fn internal_assembly_primers_can_be_added_to_a_source_document_and_saved() {
    let directory = temporary_directory();

    let path = directory.join("internal-primer.grsx");

    let mut left = Sequence::new_empty(SeqKind::Dna);

    left.name = "Left".to_owned();
    left.residues = "AAAACCCCGGGG".to_owned();

    let mut right = Sequence::new_empty(SeqKind::Dna);

    right.name = "Right".to_owned();
    right.residues = "GGGGTTTTAAAA".to_owned();

    let fragments = [
        AssemblyFragment::forward(&left),
        AssemblyFragment::forward(&right),
    ];

    let options = AssemblyOptions {
        min_overlap: 4,
        max_overlap: 4,
        ..Default::default()
    };

    let assembly = overlap::assemble(&fragments, &options).expect("overlap assembly");

    let design_options = DesignOptions {
        min_len: 4,
        max_len: 4,
        preferred_len: 4,
        min_tm: -200.0,
        max_tm: 200.0,
        preferred_tm: 0.0,
        max_tm_difference: 200.0,
        min_gc: 0.0,
        max_gc: 100.0,
        min_product: 1,
        max_product: 10_000,
        flank: 10,
        max_results: 10,
    };

    let designed = assembly_primers::design_internal_primers(
        &fragments,
        &assembly,
        &TmParams::default(),
        &design_options,
    )
    .expect("internal primers");

    assert_eq!(designed.len(), 2);
    assert_eq!(designed[0].primer.name, "Left_R_j1");
    assert_eq!(designed[1].primer.name, "Right_F_j1");

    let mut source = Document::from_data(DocumentData::new(left));

    source.data.primers.push(designed[0].primer.clone());

    assert!(source.is_dirty());

    save_documents(&path, &[&source], Some(0)).expect("session save");

    let loaded = load_session(&path).expect("session load");
    let restored = &Document::from_stored(loaded.documents[0].clone());

    assert_eq!(restored.data.primers, vec![designed[0].primer.clone()]);
    assert_eq!(restored.data.primers[0].tail_len, 4);
    assert_eq!(restored.data.primers[0].tail(), "CCCC");
    assert!(!restored.is_dirty());

    let _ = std::fs::remove_file(&path);
    let _ = std::fs::remove_dir(directory);
}

#[test]
fn session_round_trip_preserves_provenance() {
    let directory = temporary_directory();

    let path = directory.join("provenance.grsx");

    let mut original = document("Amplicon");

    original.data.provenance = Some(pcr_provenance(&original));

    save_documents(&path, &[&original], Some(0)).unwrap();

    let loaded = load_session(&path).unwrap();

    assert_eq!(
        loaded.documents[0].data.provenance,
        original.data.provenance,
    );

    assert!(!Document::from_stored(loaded.documents[0].clone()).is_dirty(),);

    let _ = std::fs::remove_file(&path);

    let _ = std::fs::remove_dir(directory);
}

#[test]
fn documents_without_provenance_are_still_valid() {
    let json = r#"{
        "data": {
            "sequence": {
                "name": "Old",
                "description": "",
                "kind": "Dna",
                "topology": "Linear",
                "residues": "ACGT",
                "features": []
            },
            "primers": [],
            "reaction": {
                "oligo_nm": 50.0,
                "mono_mm": 50.0,
                "mg_mm": 1.5,
                "dntp_mm": 0.6
            }
        },
        "storage": {
            "source": null,
            "save_path": null,
            "export_path": null
        }
    }"#;

    let stored = StoredDocument::from_json(json).unwrap();

    let document = stored.to_document().unwrap();

    assert!(document.data.provenance.is_none(),);
    assert_eq!(document.data.sequence.name, "Old",);
}
