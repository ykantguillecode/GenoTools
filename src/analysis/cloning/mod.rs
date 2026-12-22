pub mod anneal_oligos;
pub mod cloning_primers;
pub mod ends;
pub mod fidelity;
pub mod fragments;
pub mod gateway;
pub mod golden_gate;
pub mod ligate;
pub mod overhang_clone;
pub mod restriction_clone;

use std::path::PathBuf;

use crate::analysis::overlap::Orientation;
use crate::model::provenance::{CloningPartRef, CloningProvenance, fingerprint};
use crate::model::{DocumentData, Feature, Provenance, SeqKind, Sequence, Topology};

/// Referencia a una parte de la clonación; `source` es el archivo de origen (si lo hay).
pub(crate) fn part_ref(
    s: &Sequence,
    source: Option<PathBuf>,
    enzymes: Vec<String>,
    fragment: (usize, usize),
    orientation: Orientation,
) -> CloningPartRef {
    CloningPartRef {
        name: s.name.clone(),
        topology: s.topology,
        length: s.len(),
        source,
        fingerprint: fingerprint(&s.residues),
        enzymes,
        fragment_start: fragment.0,
        fragment_len: fragment.1,
        orientation,
    }
}

/// Documento del producto de una clonación con su procedencia.
pub(crate) fn product_document(
    description: String,
    topology: Topology,
    residues: &str,
    features: &[Feature],
    provenance: CloningProvenance,
    name: String,
) -> DocumentData {
    let sequence = Sequence {
        methylation: Default::default(),
        meta: Default::default(),
        name,
        description,
        kind: SeqKind::Dna,
        topology,
        residues: residues.to_owned(),
        features: features.to_vec(),
        warnings: Vec::new(),
    };
    let mut data = DocumentData::new(sequence);
    data.provenance = Some(Provenance::Cloning(provenance));
    data
}
