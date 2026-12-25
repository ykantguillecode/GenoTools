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
use crate::ui::seqview::{Document, StoredDocumentExt, save_documents};

use salas_session::container::SessionWriter;
use salas_session::grsx::StoredDocument;
use salas_session::load_session;

fn temporary_directory() -> PathBuf {
    static NEXT_DIRECTORY: AtomicUsize = AtomicUsize::new(0);

    let id = NEXT_DIRECTORY.fetch_add(1, Ordering::Relaxed);
    let directory =
        std::env::temp_dir().join(format!("salas-session-it-{}-{id}", std::process::id(),));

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
        application: "Salas-test".to_owned(),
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
fn metadata_round_trips_through_the_session() {
    let directory = temporary_directory();
    let path = directory.join("meta.grsx");
    let mut first = document("First");
    first.data.sequence.meta.accession = "X1".into();
    first.data.sequence.meta.host = "E. coli".into();

    save_documents(&path, &[&first], Some(0), &[]).unwrap();
    let loaded = load_session(&path).unwrap();

    let restored = Document::from_stored(loaded.documents[0].clone());
    assert_eq!(restored.data.sequence.meta, first.data.sequence.meta);
}

#[test]
fn session_round_trip_preserves_documents() {
    let directory = temporary_directory();

    let path = directory.join("round-trip.grsx");

    let first = document("First");

    let second = document("Second");

    let mut third = document("Third");

    third.storage.source = Some(PathBuf::from("/tmp/source.gb"));

    third.storage.save_path = Some(PathBuf::from("/tmp/project.grsx"));

    third.storage.export_path = Some(PathBuf::from("/tmp/export.gb"));

    save_documents(&path, &[&first, &second, &third], Some(2), &[]).unwrap();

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
        loaded.documents[2].storage.save_path,
        Some(PathBuf::from("/tmp/project.grsx")),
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

    save_documents(&path, &[&original], Some(0), &[]).unwrap();

    let loaded = load_session(&path).unwrap();

    let restored = &Document::from_stored(loaded.documents[0].clone());

    assert_eq!(restored.data.primers.len(), 3,);

    assert_eq!(restored.data.reaction.oligo_nm, 500.0,);

    assert!(!restored.is_dirty(),);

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

    save_documents(&path, &[&first], Some(0), &[]).unwrap();

    // Sobrescribimos con un manifiesto que
    // anuncia un documento inexistente.
    let mut writer = SessionWriter::new(std::fs::File::create(&path).unwrap()).unwrap();

    writer
        .add_text(
            salas_session::MANIFEST_ENTRY,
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

    save_documents(&path, &[&product_document], Some(0), &[]).expect("session save");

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

    save_documents(&path, &[&product, &right_document], Some(0), &[]).expect("session save");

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

    save_documents(&path, &[&document], Some(0), &[]).expect("session save");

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

    save_documents(&path, &[&document], Some(0), &[]).expect("session save");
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

    save_documents(&path, &[&document], Some(0), &[]).expect("session save");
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

    save_documents(&path, &[&document], Some(0), &[]).expect("session save");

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

    save_documents(&path, &[&document], Some(0), &[]).expect("session save");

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

    save_documents(&path, &[&source], Some(0), &[]).expect("session save");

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

    save_documents(&path, &[&original], Some(0), &[]).unwrap();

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

// ---------- Compatibilidad del contenedor (fase 5) ----------

/// Manifiesto v1 tal como lo definía la build anterior (sin `ancestors`, sin `deny_unknown_fields`).
#[derive(serde::Deserialize)]
#[allow(dead_code)]
struct OldManifest {
    format: String,
    version: u32,
    created_at: String,
    modified_at: String,
    application: String,
    documents: Vec<OldDocumentRef>,
    active_document: Option<usize>,
}

#[derive(serde::Deserialize)]
#[allow(dead_code)]
struct OldDocumentRef {
    id: String,
    entry: String,
}

#[derive(serde::Deserialize)]
#[allow(dead_code)]
struct OldDocumentData {
    sequence: Sequence,
    #[serde(default)]
    primers: Vec<Primer>,
    #[serde(default)]
    reaction: TmParams,
    #[serde(default)]
    provenance: Option<Provenance>,
}

#[derive(serde::Deserialize)]
#[allow(dead_code)]
struct OldStoredDocument {
    data: OldDocumentData,
    storage: salas_session::grsx::StoredStorage,
    #[serde(default)]
    workspace: Option<salas_session::WorkspaceState>,
}

fn read_entry(path: &std::path::Path, entry: &str) -> String {
    let container = salas_session::container::SessionContainer::open(path).unwrap();
    container.reader().unwrap().read_text(entry).unwrap()
}

const OLD_DOCUMENT_JSON: &str = r#"{
    "data":{"sequence":{"name":"Old","description":"","kind":"Dna","topology":"Linear",
        "residues":"ACGT","features":[]},
        "primers":[],
        "reaction":{"oligo_nm":50.0,"mono_mm":50.0,"mg_mm":1.5,"dntp_mm":0.6}},
    "storage":{"source":null,"save_path":null,"export_path":null}
}"#;

fn write_raw_session(path: &std::path::Path, extra: &[(&str, &str)], manifest: &str) {
    let mut writer = SessionWriter::new(std::fs::File::create(path).unwrap()).unwrap();
    writer
        .add_text(salas_session::MANIFEST_ENTRY, manifest)
        .unwrap();
    writer
        .add_text("documents/document-0000.json", OLD_DOCUMENT_JSON)
        .unwrap();
    for (entry, text) in extra {
        writer.add_text(entry, text).unwrap();
    }
    writer.finish().unwrap();
}

const OLD_MANIFEST_JSON: &str = r#"{
    "format":"genotools-session","version":1,
    "created_at":"2026-01-01T00:00:00Z","modified_at":"2026-01-01T00:00:00Z",
    "application":"GenoTools",
    "documents":[{"id":"document-0000","entry":"documents/document-0000.json"}],
    "active_document":0
}"#;

#[test]
fn old_shape_manifest_and_document_still_load() {
    let directory = temporary_directory();
    let path = directory.join("old.grsx");

    write_raw_session(&path, &[], OLD_MANIFEST_JSON);

    let loaded = load_session(&path).unwrap();

    assert_eq!(loaded.documents.len(), 1);
    assert!(loaded.ancestors.is_empty());
    assert!(loaded.documents[0].data.uid.is_none());
    assert!(loaded.documents[0].data.parents.is_empty());

    let _ = std::fs::remove_dir_all(directory);
}

#[test]
fn a_session_written_by_this_build_parses_with_the_old_shapes() {
    let directory = temporary_directory();
    let path = directory.join("new.grsx");

    let first = document("First");
    let ancestor = salas_session::AncestorBlob {
        uid: "uid-a".to_owned(),
        data: DocumentData::new(sequence("Ancestor")),
    };

    save_documents(&path, &[&first], Some(0), &[ancestor]).unwrap();

    let manifest: OldManifest = serde_json::from_str(&read_entry(&path, "manifest.json")).unwrap();
    assert_eq!(manifest.version, 1);
    assert_eq!(manifest.documents.len(), 1);

    let stored: OldStoredDocument =
        serde_json::from_str(&read_entry(&path, "documents/document-0000.json")).unwrap();
    assert_eq!(stored.data.sequence.name, "First");

    let _ = std::fs::remove_dir_all(directory);
}

#[test]
fn an_unknown_directory_in_the_container_is_ignored() {
    let directory = temporary_directory();
    let path = directory.join("extra.grsx");

    write_raw_session(
        &path,
        &[("future/thing-0000.json", "{}")],
        OLD_MANIFEST_JSON,
    );

    assert_eq!(load_session(&path).unwrap().documents.len(), 1);

    let _ = std::fs::remove_dir_all(directory);
}

#[test]
fn session_format_version_is_still_one() {
    assert_eq!(salas_session::SESSION_FORMAT_VERSION, 1);
}

#[test]
fn a_session_with_an_ancestor_blob_round_trips_it() {
    let directory = temporary_directory();
    let path = directory.join("ancestors.grsx");

    let first = document("First");
    let ancestor = salas_session::AncestorBlob {
        uid: "uid-a".to_owned(),
        data: DocumentData::new(sequence("Ancestor")),
    };

    save_documents(&path, &[&first], Some(0), &[ancestor]).unwrap();

    let loaded = load_session(&path).unwrap();

    assert_eq!(loaded.ancestors.len(), 1);
    assert_eq!(loaded.ancestors[0].uid, "uid-a");
    assert_eq!(loaded.ancestors[0].data.sequence.name, "Ancestor");

    let _ = std::fs::remove_dir_all(directory);
}

#[test]
fn a_corrupt_ancestor_entry_is_skipped() {
    let directory = temporary_directory();
    let path = directory.join("corrupt.grsx");

    let manifest = OLD_MANIFEST_JSON.replace(
        "\"active_document\":0",
        r#""active_document":0,
        "ancestors":[{"uid":"a","entry":"ancestors/ancestor-0000.json"},
                     {"uid":"b","entry":"ancestors/ancestor-0001.json"}]"#,
    );

    // El primero está corrupto y el segundo falta: la sesión abre igualmente.
    write_raw_session(
        &path,
        &[("ancestors/ancestor-0000.json", "{not json")],
        &manifest,
    );

    let loaded = load_session(&path).unwrap();

    assert_eq!(loaded.documents.len(), 1);
    assert!(loaded.ancestors.is_empty());

    let _ = std::fs::remove_dir_all(directory);
}

#[test]
fn a_manifest_with_a_traversing_or_duplicate_ancestor_is_rejected() {
    let mut manifest = salas_session::manifest::SessionManifest::new("t".into(), "t".into());
    manifest
        .documents
        .push(salas_session::manifest::DocumentRef {
            id: salas_session::manifest::SessionManifest::document_id(0),
            entry: salas_session::manifest::SessionManifest::document_entry(0),
        });
    let good = salas_session::manifest::AncestorRef {
        uid: "a".into(),
        entry: salas_session::manifest::SessionManifest::ancestor_entry(0),
    };
    manifest.ancestors.push(good.clone());
    assert!(manifest.validate().is_ok());

    manifest.ancestors[0].entry = "ancestors/../../etc/x.json".into();
    assert!(manifest.validate().is_err());

    manifest.ancestors = vec![
        good.clone(),
        salas_session::manifest::AncestorRef {
            uid: "a".into(),
            entry: salas_session::manifest::SessionManifest::ancestor_entry(1),
        },
    ];
    assert!(manifest.validate().is_err());

    manifest.ancestors = vec![salas_session::manifest::AncestorRef {
        uid: String::new(),
        ..good
    }];
    assert!(manifest.validate().is_err());
}

fn lineage_node(name: &str, uid: Option<&str>, parent: Option<&str>) -> DocumentData {
    let mut data = DocumentData::new(sequence(name));
    data.uid = uid.map(str::to_owned);

    if let Some(parent) = parent {
        data.parents.push(crate::model::provenance::ParentRef {
            uid: Some(parent.to_owned()),
            reference: TemplateRef::new(&sequence(parent), None),
            trimmed: false,
        });
    }

    data
}

fn blob(uid: &str, parent: Option<&str>) -> salas_session::AncestorBlob {
    salas_session::AncestorBlob {
        uid: uid.to_owned(),
        data: lineage_node(uid, Some(uid), parent),
    }
}

fn save_leaf(
    path: &std::path::Path,
    leaves: &[DocumentData],
    ancestors: &[salas_session::AncestorBlob],
) {
    let documents: Vec<Document> = leaves.iter().cloned().map(Document::from_data).collect();
    let refs: Vec<&Document> = documents.iter().collect();

    save_documents(path, &refs, Some(0), ancestors).unwrap();
}

#[test]
fn ancestors_are_embedded_once_per_uid() {
    let directory = temporary_directory();
    let path = directory.join("once.grsx");

    // Dos productos del mismo padre cerrado: un solo blob en el cierre.
    let mut app = crate::ui::app::Salas::for_tests();
    app.ancestors
        .insert("p".to_owned(), lineage_node("p", Some("p"), None));

    for name in ["a", "b"] {
        let mut leaf = Document::from_data(lineage_node(name, None, Some("p")));
        leaf.data.uid = Some(name.to_owned());
        app.tabs.push(crate::ui::app::Tab::sequence(leaf));
    }

    let closure = app.ancestor_closure();

    assert_eq!(closure.len(), 1);

    let leaves: Vec<DocumentData> = ["a", "b"]
        .iter()
        .map(|name| lineage_node(name, Some(name), Some("p")))
        .collect();

    save_leaf(&path, &leaves, &closure);

    let loaded = load_session(&path).unwrap();

    assert_eq!(loaded.ancestors.len(), 1);
    assert_eq!(loaded.ancestors[0].uid, "p");

    let _ = std::fs::remove_dir_all(directory);
}

#[test]
fn ancestor_without_a_uid_is_skipped_and_the_session_opens() {
    let directory = temporary_directory();
    let path = directory.join("nouid.grsx");

    let mut app = crate::ui::app::Salas::for_tests();
    let mut leaf = Document::from_data(lineage_node("leaf", Some("leaf"), None));
    leaf.data.parents.push(crate::model::provenance::ParentRef {
        uid: None,
        reference: TemplateRef::new(&sequence("gone"), None),
        trimmed: false,
    });
    app.tabs.push(crate::ui::app::Tab::sequence(leaf));

    let closure = app.ancestor_closure();

    assert!(closure.is_empty());

    save_leaf(&path, &[lineage_node("leaf", Some("leaf"), None)], &closure);

    let loaded = load_session(&path).unwrap();

    assert_eq!(loaded.documents.len(), 1);
    assert!(loaded.ancestors.is_empty());

    let _ = std::fs::remove_dir_all(directory);
}

#[test]
fn save_and_reload_preserves_the_tree() {
    let directory = temporary_directory();
    let path = directory.join("tree.grsx");

    // leaf -> mid -> root; solo `leaf` abierto, el resto va como ancestros.
    let leaf = lineage_node("leaf", Some("leaf"), Some("mid"));
    let ancestors = [blob("mid", Some("root")), blob("root", None)];

    save_leaf(&path, &[leaf], &ancestors);

    let loaded = load_session(&path).unwrap();
    let pool: std::collections::HashMap<_, _> = loaded
        .ancestors
        .iter()
        .map(|a| (a.uid.clone(), &a.data))
        .collect();

    let mut names = vec![loaded.documents[0].data.sequence.name.clone()];
    let mut next = loaded.documents[0]
        .data
        .parents
        .first()
        .and_then(|p| p.uid.clone());

    while let Some(uid) = next {
        let data = pool[&uid];
        names.push(data.sequence.name.clone());
        next = data.parents.first().and_then(|p| p.uid.clone());
    }

    assert_eq!(names, ["leaf", "mid", "root"]);

    let _ = std::fs::remove_dir_all(directory);
}

#[test]
fn trimming_to_depth_one_shrinks_the_grsx() {
    let directory = temporary_directory();
    let path = directory.join("trim.grsx");

    // tpl -> amp -> cl -> gg, con todos los ancestros cerrados.
    let mut app = crate::ui::app::Salas::for_tests();
    app.ancestors
        .insert("tpl".to_owned(), lineage_node("tpl", Some("tpl"), None));
    app.ancestors.insert(
        "amp".to_owned(),
        lineage_node("amp", Some("amp"), Some("tpl")),
    );
    app.ancestors
        .insert("cl".to_owned(), lineage_node("cl", Some("cl"), Some("amp")));
    app.tabs
        .push(crate::ui::app::Tab::sequence(Document::from_data(
            lineage_node("gg", Some("gg"), Some("cl")),
        )));
    app.active = app.tabs.len() - 1;

    let save = |app: &crate::ui::app::Salas| {
        let documents: Vec<&Document> = app
            .tabs
            .iter()
            .filter_map(|t| match t {
                crate::ui::app::Tab::Sequence(d) => Some(&**d),
                _ => None,
            })
            .collect();
        save_documents(
            &path,
            &documents,
            Some(0),
            &app.ancestor_closure_of(&documents),
        )
        .unwrap();
        std::fs::metadata(&path).unwrap().len()
    };

    let full = save(&app);

    app.trim_history(1);

    let trimmed = save(&app);

    assert!(trimmed < full, "{trimmed} >= {full}");

    let loaded = load_session(&path).unwrap();
    let leaf = &loaded.documents[0];
    let pool = std::collections::HashMap::new();
    let nodes = crate::ui::history_page::nodes(&leaf.data, &pool);

    assert_eq!(nodes.len(), 2);
    assert!(nodes[1].trimmed && !nodes[1].openable);

    let _ = std::fs::remove_dir_all(directory);
}

#[test]
fn workspace_keeps_the_chosen_enzyme_set() {
    let workspace = salas_session::WorkspaceState {
        enzyme_set: Some("mine".to_owned()),
        ..Default::default()
    };
    let json = serde_json::to_string(&workspace).unwrap();
    let back: salas_session::WorkspaceState = serde_json::from_str(&json).unwrap();
    assert_eq!(back.enzyme_set.as_deref(), Some("mine"));
    // Un espacio de trabajo anterior, sin el campo, sigue cargando.
    let old: salas_session::WorkspaceState = serde_json::from_str(r#"{"zoom":2.0}"#).unwrap();
    assert_eq!(old.enzyme_set, None);
}

#[test]
fn chosen_gel_documents_survive_a_session_round_trip() {
    let workspace = salas_session::WorkspaceState {
        gel_documents: vec!["uid-1".to_owned()],
        ..Default::default()
    };
    let json = serde_json::to_string(&workspace).unwrap();
    let back: salas_session::WorkspaceState = serde_json::from_str(&json).unwrap();
    assert_eq!(back.gel_documents, ["uid-1"]);
    // Sin elegidos el campo no se escribe y un espacio anterior sigue cargando.
    let empty = serde_json::to_string(&salas_session::WorkspaceState::default()).unwrap();
    assert!(!empty.contains("gel_documents"));
    let old: salas_session::WorkspaceState = serde_json::from_str(r#"{"zoom":2.0}"#).unwrap();
    assert!(old.gel_documents.is_empty());
}

#[test]
fn the_ancestry_layer_is_only_written_when_on() {
    let off = serde_json::to_string(&salas_session::WorkspaceState::default()).unwrap();
    assert!(!off.contains("ancestry"));
    let on = salas_session::WorkspaceState {
        ancestry: true,
        ..Default::default()
    };
    let back: salas_session::WorkspaceState =
        serde_json::from_str(&serde_json::to_string(&on).unwrap()).unwrap();
    assert!(back.ancestry);
}
