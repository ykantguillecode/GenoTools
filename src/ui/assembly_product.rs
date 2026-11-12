//! Construcción del documento persistente de un producto de ensamblaje.
//!
//! El diálogo decide qué fragmentos se ensamblan; este módulo convierte un
//! ensamblaje aceptado en un documento normal, independiente de la interfaz.

use crate::analysis::overlap::Assembly;
use crate::model::primer::Primer;
use crate::model::provenance::OverlapProvenance;
use crate::model::{DocumentData, Provenance, SeqKind, Sequence, Topology};

/// Construye el documento lineal del producto.
pub(crate) fn product_document(
    assembly: &Assembly,
    provenance: OverlapProvenance,
    primers: Vec<Primer>,
    name: String,
) -> DocumentData {
    let fragment_count = provenance.fragments.len();

    let sequence = Sequence {
        name,

        description: format!("Ensamblaje por solapamiento de {fragment_count} fragmentos"),

        kind: SeqKind::Dna,

        topology: Topology::Linear,

        residues: assembly.residues.clone(),

        features: assembly.features.clone(),

        warnings: Vec::new(),
    };

    let mut data = DocumentData::new(sequence);

    data.primers = primers;
    data.provenance = Some(Provenance::Overlap(provenance));

    data
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use super::*;

    use crate::analysis::overlap::{self, AssemblyFragment, AssemblyOptions};
    use crate::analysis::tm::TmParams;
    use crate::model::{SeqKind, Sequence};

    fn dna(name: &str, residues: &str) -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = name.to_owned();
        sequence.residues = residues.to_owned();

        sequence
    }

    #[test]
    fn product_document_copies_the_assembly_and_provenance() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");

        let fragments = [
            AssemblyFragment::forward(&left),
            AssemblyFragment::forward(&right),
        ];

        let options = AssemblyOptions {
            min_overlap: 4,
            max_overlap: 12,
        };

        let assembly = overlap::assemble(&fragments, &options).expect("assembly");

        let sources = [Some(PathBuf::from("/tmp/left.gb")), None];

        let provenance =
            OverlapProvenance::from_assembly(&fragments, &sources, &assembly, &options)
                .expect("provenance");

        let data = product_document(
            &assembly,
            provenance.clone(),
            Vec::new(),
            "Assembly".to_owned(),
        );

        assert_eq!(data.sequence.name, "Assembly");
        assert_eq!(data.sequence.residues, "AAAACCCCGGGGTTTTAAAA");
        assert_eq!(data.sequence.topology, Topology::Linear);
        assert_eq!(data.sequence.features, assembly.features);
        assert_eq!(data.provenance, Some(Provenance::Overlap(provenance)));
        assert!(data.primers.is_empty());
        assert_eq!(data.reaction, TmParams::default());
        assert!(data.sequence.description.contains("2 fragmentos"));
    }
}
