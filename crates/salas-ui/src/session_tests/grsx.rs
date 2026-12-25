//! Pruebas movidas de salas-session (necesitan `ui::seqview::Document`).

use crate::analysis::tm::TmParams;
use crate::model::{DocumentData, Feature, Sequence, Topology};
use salas_session::grsx::StoredDocument;

use crate::model::primer::Primer;
use crate::model::{SeqKind, Strand};
use crate::ui::seqview::{BaseColors, Document, FrameMode, StoredDocumentExt};
use salas_session::WorkspaceState;
fn sequence() -> Sequence {
    let mut sequence = Sequence::new_empty(SeqKind::Dna);

    sequence.name = "Session test".to_owned();

    sequence.description = "Documento de prueba".to_owned();

    sequence.topology = Topology::Circular;

    sequence.residues = "ATGAAACCCTAA".to_owned();

    sequence.features.push(Feature {
        name: "CDS".to_owned(),
        kind: "CDS".to_owned(),
        strand: Strand::Forward,
        ranges: crate::model::single_range(0..9),
        qualifiers: vec![("label".to_owned(), "CDS".to_owned())],
    });

    sequence
}

fn primer() -> Primer {
    Primer {
        name: "F".to_owned(),
        sequence: "GGGGAATTCATGAAA".to_owned(),
        tail_len: 9,
        color: Some([120, 190, 80]),
    }
}

fn document() -> Document {
    let mut data = DocumentData::new(sequence());

    data.primers.push(primer());

    data.reaction.oligo_nm = 250.0;

    Document::from_data(data)
}

fn stored() -> StoredDocument {
    StoredDocument::from_document(&document())
}

#[test]
fn document_round_trip() {
    let original = document();

    let stored = StoredDocument::from_document(&original);

    let json = stored.to_json().unwrap();

    let restored = StoredDocument::from_json(&json).unwrap();

    let reopened = restored.to_document().unwrap();

    assert_eq!(
        reopened.data.sequence.residues,
        original.data.sequence.residues,
    );

    assert_eq!(
        reopened.data.sequence.features,
        original.data.sequence.features,
    );

    assert_eq!(reopened.data.primers, original.data.primers,);

    assert_eq!(reopened.data.reaction, original.data.reaction,);

    assert!(!reopened.is_dirty(),);
}

#[test]
fn warnings_are_not_persisted() {
    let mut original = document();

    original
        .data
        .sequence
        .warnings
        .push("Aviso temporal".to_owned());

    let stored = StoredDocument::from_document(&original);

    let json = stored.to_json().unwrap();

    assert!(!json.contains("Aviso temporal"),);

    let restored = StoredDocument::from_json(&json).unwrap();

    let reopened = restored.to_document().unwrap();

    assert!(reopened.data.sequence.warnings.is_empty(),);
}

#[test]
fn invalid_feature_range_is_rejected() {
    let mut stored = stored();

    // Construido con `Range` para expresar el rango invertido sin
    // disparar el lint de rangos literales vacíos.
    stored.data.sequence.features[0].ranges = vec![std::ops::Range { start: 5, end: 3 }];

    assert!(stored.to_document().is_err(),);
}

#[test]
fn out_of_bounds_feature_is_rejected() {
    let mut stored = stored();

    stored.data.sequence.features[0].ranges = crate::model::single_range(0..100);

    assert!(stored.to_document().is_err(),);
}

#[test]
fn non_ascii_sequence_is_rejected() {
    let mut stored = stored();

    stored.data.sequence.residues = "ATG€".to_owned();

    assert!(stored.to_document().is_err(),);
}

#[test]
fn non_ascii_primer_sequence_is_rejected() {
    let mut stored = stored();

    stored.data.primers[0].sequence = "ATG€".to_owned();

    assert!(stored.to_document().is_err(),);
}

#[test]
fn invalid_reaction_values_are_normalized() {
    let mut stored = stored();

    stored.data.reaction = TmParams {
        oligo_nm: -1.0,
        mono_mm: f64::NAN,
        mg_mm: f64::INFINITY,
        dntp_mm: -2.0,
    };

    let reopened = stored.to_document().unwrap();

    let reaction = reopened.data.reaction;

    assert!(reaction.oligo_nm > 0.0,);

    assert!(reaction.mono_mm >= 0.0,);

    assert!(reaction.mg_mm >= 0.0,);

    assert!(reaction.dntp_mm >= 0.0,);

    assert!(reaction.oligo_nm.is_finite(),);

    assert!(reaction.mono_mm.is_finite(),);

    assert!(reaction.mg_mm.is_finite(),);

    assert!(reaction.dntp_mm.is_finite(),);
}

#[test]
fn valid_reaction_is_preserved() {
    let mut stored = stored();

    stored.data.reaction = TmParams {
        oligo_nm: 250.0,
        mono_mm: 75.0,
        mg_mm: 2.0,
        dntp_mm: 0.8,
    };

    let reopened = stored.to_document().unwrap();

    assert_eq!(reopened.data.reaction.oligo_nm, 250.0,);

    assert_eq!(reopened.data.reaction.mono_mm, 75.0,);

    assert_eq!(reopened.data.reaction.mg_mm, 2.0,);

    assert_eq!(reopened.data.reaction.dntp_mm, 0.8,);
}

#[test]
fn workspace_round_trip() {
    let mut original = document();

    original.view.zoom = 2.5;

    original.view.view_start = 12.0;

    original.view.selected = vec![0, 2];

    original.view.enzyme_query = "ECO".to_owned();

    original.view.show_all_enzymes = true;

    original.view.layers.orfs = true;

    original.view.orf_min_aa = 50;

    let stored = StoredDocument::from_document(&original);

    let json = stored.to_json().unwrap();

    let restored = StoredDocument::from_json(&json).unwrap();

    let reopened = restored.to_document().unwrap();

    assert_eq!(reopened.view.zoom, 2.5,);

    assert_eq!(reopened.view.view_start, 12.0,);

    assert_eq!(reopened.view.selected, vec![0, 2],);

    assert_eq!(reopened.view.enzyme_query, "ECO",);

    assert!(reopened.view.show_all_enzymes,);

    assert!(reopened.view.layers.orfs,);

    assert_eq!(reopened.view.orf_min_aa, 50,);
}

#[test]
fn workspace_round_trips_frames_and_base_colors() {
    let mut original = document();
    original.view.frames = FrameMode::Six;
    original.view.base_colors = BaseColors::Nucleotide;
    let json = StoredDocument::from_document(&original).to_json().unwrap();
    let reopened = StoredDocument::from_json(&json)
        .unwrap()
        .to_document()
        .unwrap();
    assert_eq!(reopened.view.frames, FrameMode::Six);
    assert_eq!(reopened.view.base_colors, BaseColors::Nucleotide);
}

#[test]
fn unknown_frame_index_falls_back_to_off() {
    let mut stored = stored();
    let ws = stored.workspace.as_mut().unwrap();
    ws.frames = 200;
    ws.base_colors = 200;
    let reopened = stored.to_document().unwrap();
    assert_eq!(reopened.view.frames, FrameMode::Off);
    assert_eq!(reopened.view.base_colors, BaseColors::Off);
}

#[test]
fn protein_colours_are_dropped_on_a_dna_document() {
    let mut stored = stored();
    stored.workspace.as_mut().unwrap().base_colors = BaseColors::Charge.to_index();
    let reopened = stored.to_document().unwrap();
    assert_eq!(reopened.view.base_colors, BaseColors::Off);
}

#[test]
fn default_workspace_format_is_pinned() {
    assert_eq!(
        serde_json::to_value(WorkspaceState::default()).unwrap(),
        serde_json::json!({
            "zoom": 0.0,
            "view_start": 0.0,
            "selected": [],
            "enzyme_query": "",
            "show_all_enzymes": false,
            "show_uncut": false,
            "annotations": false,
            "orfs": false,
            "restriction": false,
            "hide_unlikely": false,
            "orf_min_aa": 0,
            "code_idx": 0,
            "alt_starts": false,
            "show_truncated": false,
            "pcr_panel_open": false,
            "gel_panel_open": false,
            "common_features_panel_open": false,
            "common_features_on_map": false,
            "enzyme_set": null,
            "frames": 0,
            "base_colors": 0,
        }),
    );
}

#[test]
fn old_f32_view_start_still_loads() {
    let state: WorkspaceState =
        serde_json::from_str(r#"{"zoom": 2.0, "view_start": 12.5}"#).unwrap();
    assert_eq!(state.view_start, 12.5);
}
