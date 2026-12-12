//! Datos propios de un documento.
//!
//! No contiene:
//! - Estado de ventanas o controles.
//! - Historial de deshacer.
//! - Rutas de guardado.
//! - Digestiones calculadas.
//! - Predicciones de ORFs.
//! - Sitios de unión calculados.
//! - Carriles o cachés.

use serde::{Deserialize, Serialize};

use crate::analysis::tm::TmParams;

use super::Sequence;
use super::primer::Primer;
use super::provenance::{ParentRef, Provenance};

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct DocumentData {
    pub sequence: Sequence,

    #[serde(default)]
    pub primers: Vec<Primer>,

    #[serde(default)]
    pub reaction: TmParams,

    /// Operación que originó el documento, si procede.
    ///
    /// Las sesiones anteriores sin este campo se cargan con `None`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub provenance: Option<Provenance>,

    /// Identidad estable del documento; se asigna en `Document::from_data`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub uid: Option<String>,

    /// Documentos de los que deriva.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub parents: Vec<ParentRef>,
}

impl DocumentData {
    pub fn new(sequence: Sequence) -> Self {
        Self {
            sequence,
            primers: Vec::new(),
            reaction: TmParams::default(),
            provenance: None,
            uid: None,
            parents: Vec::new(),
        }
    }

    /// Compara todos los datos propios del documento.
    ///
    /// `uid` y `parents` son identidad y linaje, no contenido.
    ///
    /// Excluye los avisos temporales de Sequence.
    /// No normaliza ni modifica las secuencias.
    pub fn same_content(&self, other: &Self) -> bool {
        self.sequence.same_content(&other.sequence)
            && self.primers == other.primers
            && self.reaction == other.reaction
            && self.provenance == other.provenance
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::model::{SeqKind, Topology};

    fn document() -> DocumentData {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = "Test".to_owned();

        sequence.residues = "AACGTT".to_owned();

        DocumentData::new(sequence)
    }

    fn primer() -> Primer {
        Primer {
            name: "P1".to_owned(),
            sequence: "AACG".to_owned(),
            tail_len: 0,
            color: None,
        }
    }

    #[test]
    fn uid_and_parents_are_not_content() {
        let first = document();
        let mut second = first.clone();

        second.uid = Some("abc".to_owned());
        second.parents.push(ParentRef {
            uid: None,
            reference: crate::model::provenance::TemplateRef::new(&first.sequence, None),
            trimmed: false,
        });

        assert!(first.same_content(&second));
        assert!(!serde_json::to_string(&first).unwrap().contains("uid"));
    }

    #[test]
    fn starts_without_primers() {
        let data = document();

        assert!(data.primers.is_empty());
    }

    #[test]
    fn cloning_preserves_document_content() {
        let mut data = document();

        data.primers.push(primer());

        assert!(data.same_content(&data.clone()));
    }

    #[test]
    fn adding_primer_changes_document_content() {
        let first = document();
        let mut second = first.clone();

        second.primers.push(primer());

        assert!(!first.same_content(&second));
    }

    #[test]
    fn changing_primer_color_changes_document_content() {
        let mut first = document();

        first.primers.push(primer());

        let mut second = first.clone();

        second.primers[0].color = Some([120, 180, 80]);

        assert!(!first.same_content(&second));
    }

    #[test]
    fn changing_reaction_changes_document_content() {
        let first = document();
        let mut second = first.clone();

        second.reaction.oligo_nm = 100.0;

        assert!(!first.same_content(&second));
    }

    #[test]
    fn changing_topology_changes_document_content() {
        let first = document();
        let mut second = first.clone();

        second.sequence.topology = Topology::Circular;

        assert!(!first.same_content(&second));
    }

    #[test]
    fn runtime_warning_does_not_change_document_content() {
        let first = document();
        let mut second = first.clone();

        second
            .sequence
            .warnings
            .push("Aviso de ejecución".to_owned());

        assert!(first.same_content(&second));
    }

    #[test]
    fn removing_a_change_restores_same_content() {
        let first = document();
        let mut second = first.clone();

        second.primers.push(primer());

        assert!(!first.same_content(&second));

        second.primers.clear();

        assert!(first.same_content(&second));
    }

    #[test]
    fn adding_provenance_changes_document_content() {
        let first = document();
        let mut second = first.clone();

        second.provenance = Some(Provenance::Unknown);

        assert!(!first.same_content(&second));

        second.provenance = None;

        assert!(first.same_content(&second));
    }

    #[test]
    fn identical_provenance_keeps_content_equal() {
        let mut first = document();
        let mut second = first.clone();

        first.provenance = Some(Provenance::Unknown);
        second.provenance = Some(Provenance::Unknown);

        assert!(first.same_content(&second));
    }
}
