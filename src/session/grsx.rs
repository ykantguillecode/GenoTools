//! Formato interno de una sesión `.grsx`.
//!
//! Define la representación serializada de cada documento
//! y su validación. La conversión desde y hacia `Document`
//! vive en `ui::seqview`.

use std::ops::Range;
use std::path::PathBuf;

use crate::analysis::tm::TmParams;
use crate::model::{DocumentData, Feature, Sequence, Topology};
use serde::{Deserialize, Serialize};

/// Documento individual dentro de una sesión.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StoredDocument {
    pub data: DocumentData,

    pub storage: StoredStorage,

    #[serde(default)]
    pub workspace: Option<WorkspaceState>,
}

/// Documento ancestro no abierto, guardado en `ancestors/` (un `DocumentData` por entrada).
#[derive(Debug, Clone)]
pub struct AncestorBlob {
    pub uid: String,
    pub data: DocumentData,
}

/// Metadatos de procedencia del documento.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct StoredStorage {
    #[serde(default)]
    pub source: Option<PathBuf>,

    #[serde(default)]
    pub save_path: Option<PathBuf>,

    #[serde(default)]
    pub export_path: Option<PathBuf>,
}

/// Estado de trabajo restaurable de un documento.
///
/// No forma parte de los datos científicos del documento:
/// solo conserva preferencias y vista para reabrir la sesión
/// aproximadamente donde se dejó.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct WorkspaceState {
    #[serde(default)]
    pub zoom: f32,

    #[serde(default)]
    pub view_start: f64,

    #[serde(default)]
    pub selected: Vec<usize>,

    #[serde(default)]
    pub enzyme_query: String,

    #[serde(default)]
    pub show_all_enzymes: bool,

    #[serde(default)]
    pub show_uncut: bool,

    /// Uids de los otros documentos con carril en el gel.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub gel_documents: Vec<String>,

    /// Colecciones a las que pertenece el documento (etiquetas con nombre).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub collections: Vec<String>,

    #[serde(default)]
    pub annotations: bool,

    #[serde(default)]
    pub orfs: bool,

    #[serde(default)]
    pub restriction: bool,

    #[serde(default)]
    pub hide_unlikely: bool,

    /// Capa de procedencia por base; solo se escribe si está activa.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub ancestry: bool,

    #[serde(default)]
    pub orf_min_aa: usize,

    #[serde(default)]
    pub code_idx: usize,

    #[serde(default)]
    pub alt_starts: bool,

    #[serde(default)]
    pub show_truncated: bool,

    /// Panel toggles for SnapGene-style layout
    #[serde(default)]
    pub pcr_panel_open: bool,

    #[serde(default)]
    pub gel_panel_open: bool,

    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub info_panel_open: bool,

    #[serde(default)]
    pub common_features_panel_open: bool,

    #[serde(default)]
    pub common_features_on_map: bool,

    /// Conjunto de enzimas elegido en la página Enzymes (id integrado o nombre de usuario).
    #[serde(default)]
    pub enzyme_set: Option<String>,

    /// Índice de `FrameMode`.
    #[serde(default)]
    pub frames: u8,

    /// Índice de `BaseColors`.
    #[serde(default)]
    pub base_colors: u8,
}

impl StoredDocument {
    pub fn to_json(&self) -> Result<String, serde_json::Error> {
        serde_json::to_string_pretty(self)
    }

    pub fn from_json(text: &str) -> Result<Self, serde_json::Error> {
        serde_json::from_str(text)
    }

    pub(crate) fn validated_data(&self) -> Result<DocumentData, String> {
        let mut data = self.data.clone();

        validate_sequence(&data.sequence)?;

        // Primer code slices by byte offset and would panic mid-character.
        if let Some(primer) = data.primers.iter().find(|p| !p.sequence.is_ascii()) {
            return Err(trf!(
                "The primer “{}” contains non-ASCII characters.",
                "El primer «{}» contiene caracteres no ASCII.",
                primer.name
            ));
        }

        data.sequence.warnings.clear();

        data.reaction = normalize_reaction(&data.reaction);

        Ok(data)
    }
}

fn validate_sequence(sequence: &Sequence) -> Result<(), String> {
    if !sequence.residues.is_ascii() {
        return Err(trf!(
            "The sequence “{}” contains non-ASCII characters.",
            "La secuencia «{}» contiene caracteres no ASCII.",
            sequence.name
        ));
    }

    let length = sequence.residues.len();

    for (index, feature) in sequence.features.iter().enumerate() {
        validate_feature(feature, index, length, sequence.topology)?;
    }

    Ok(())
}

fn validate_feature(
    feature: &Feature,
    index: usize,
    length: usize,
    topology: Topology,
) -> Result<(), String> {
    if feature.ranges.is_empty() {
        return Err(trf!(
            "Annotation {} (“{}”) has no intervals.",
            "La anotación {} («{}») no tiene intervalos.",
            index + 1,
            feature.name
        ));
    }

    for range in &feature.ranges {
        validate_range(range, index, length, topology)?;
    }

    Ok(())
}

fn validate_range(
    range: &Range<usize>,
    feature_index: usize,
    length: usize,
    topology: Topology,
) -> Result<(), String> {
    if range.start > range.end {
        return Err(trf!(
            "Annotation {} has a reversed interval: {}..{}.",
            "La anotación {} tiene un intervalo invertido: \
             {}..{}.",
            feature_index + 1,
            range.start,
            range.end
        ));
    }

    if range.end > length {
        return Err(trf!(
            "Annotation {} ends at {}, but the sequence has {} bases.",
            "La anotación {} termina en {}, \
             pero la secuencia tiene {} bases.",
            feature_index + 1,
            range.end,
            length
        ));
    }

    if topology == Topology::Linear && !range.is_empty() && range.start >= length {
        return Err(trf!(
            "Annotation {} starts at {}, outside a linear sequence of {} bases.",
            "La anotación {} empieza en {}, \
             fuera de una secuencia lineal de {} bases.",
            feature_index + 1,
            range.start,
            length
        ));
    }

    Ok(())
}

fn normalize_reaction(reaction: &TmParams) -> TmParams {
    let default = TmParams::default();

    let finite_or = |value: f64, fallback: f64| {
        if value.is_finite() && value >= 0.0 {
            value
        } else {
            fallback
        }
    };

    TmParams {
        oligo_nm: finite_or(reaction.oligo_nm, default.oligo_nm).max(f64::MIN_POSITIVE),

        mono_mm: finite_or(reaction.mono_mm, default.mono_mm),

        mg_mm: finite_or(reaction.mg_mm, default.mg_mm),

        dntp_mm: finite_or(reaction.dntp_mm, default.dntp_mm),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::model::primer::Primer;
    use crate::model::{SeqKind, Strand};
    use crate::ui::seqview::{BaseColors, Document, FrameMode};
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
}
