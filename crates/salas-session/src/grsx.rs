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

    pub fn validated_data(&self) -> Result<DocumentData, String> {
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
