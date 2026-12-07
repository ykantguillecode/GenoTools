use std::ops::Range;

use serde::{Deserialize, Serialize};

use super::SeqKind;

/// Construye un `Vec` con un único rango.
///
/// Evita `vec![inicio..fin]`, que Clippy interpreta como un vector de
/// enteros y no como un vector de rangos.
pub(crate) fn single_range(range: Range<usize>) -> Vec<Range<usize>> {
    std::iter::once(range).collect()
}

/// Whether a remapped feature is kept: one that covered bases must not
/// survive as bare insertion points.
pub(crate) fn keeps_feature(before: &[Range<usize>], after: &[Range<usize>]) -> bool {
    !after.is_empty()
        && (before.iter().all(Range::is_empty) || after.iter().any(|range| !range.is_empty()))
}

#[derive(Clone, Copy, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub enum Topology {
    Linear,
    Circular,
}

impl Topology {
    pub fn label(self) -> &'static str {
        match self {
            Self::Linear => "linear",
            Self::Circular => "circular",
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub enum Strand {
    Forward,
    Reverse,
}

impl Strand {
    pub fn symbol(self) -> &'static str {
        match self {
            Self::Forward => "+",
            Self::Reverse => "−",
        }
    }
}

/// Coordenadas base 0.
///
/// Cada intervalo es semiabierto: [start, end).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Feature {
    pub name: String,
    pub kind: String,
    pub strand: Strand,
    pub ranges: Vec<Range<usize>>,
    pub qualifiers: Vec<(String, String)>,
}

impl Feature {
    pub fn start(&self) -> usize {
        self.ranges
            .iter()
            .map(|range| range.start)
            .min()
            .unwrap_or(0)
    }

    pub fn end(&self) -> usize {
        self.ranges.iter().map(|range| range.end).max().unwrap_or(0)
    }

    pub fn qualifier(&self, key: &str) -> Option<&str> {
        self.qualifiers
            .iter()
            .find(|(candidate, _)| candidate == key)
            .map(|(_, value)| value.as_str())
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Sequence {
    pub name: String,
    pub description: String,
    pub kind: SeqKind,
    pub topology: Topology,

    /// Secuencia ASCII.
    ///
    /// Puede conservar mayúsculas y minúsculas.
    /// Los algoritmos deben aplicar su propia
    /// normalización cuando sea necesario.
    pub residues: String,

    /// Anotaciones de la secuencia.
    ///
    /// En la migración de Document separaremos de aquí
    /// las predicciones generadas durante la ejecución.
    pub features: Vec<Feature>,

    /// Diagnósticos de importación o ejecución.
    ///
    /// No forman parte del contenido persistente.
    #[serde(skip)]
    pub warnings: Vec<String>,
}

impl Sequence {
    pub fn new_empty(kind: SeqKind) -> Self {
        Self {
            name: format!("Nuevo archivo de {}", kind.label(),),
            description: String::new(),
            kind,
            topology: Topology::Linear,
            residues: String::new(),
            features: Vec::new(),
            warnings: Vec::new(),
        }
    }

    pub fn len(&self) -> usize {
        self.residues.len()
    }

    pub fn is_empty(&self) -> bool {
        self.residues.is_empty()
    }

    /// Compara el contenido que se conservará al guardar.
    ///
    /// Los avisos no hacen que dos secuencias con el
    /// mismo contenido sean documentos diferentes.
    pub fn same_content(&self, other: &Self) -> bool {
        self.name == other.name
            && self.description == other.description
            && self.kind == other.kind
            && self.topology == other.topology
            && self.residues == other.residues
            && self.features == other.features
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sequence() -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = "Example".to_owned();
        sequence.residues = "ACGTacgt".to_owned();

        sequence
    }

    #[test]
    fn same_content_ignores_runtime_warnings() {
        let first = sequence();
        let mut second = first.clone();

        second.warnings.push("Aviso temporal".to_owned());

        assert!(first.same_content(&second));

        // La comparación estructural completa sí
        // distingue los avisos.
        assert_ne!(first, second,);
    }

    #[test]
    fn same_content_detects_topology_changes() {
        let first = sequence();
        let mut second = first.clone();

        second.topology = Topology::Circular;

        assert!(!first.same_content(&second));
    }

    #[test]
    fn same_content_detects_annotation_changes() {
        let first = sequence();
        let mut second = first.clone();

        second.features.push(Feature {
            name: "Feature".to_owned(),
            kind: "misc_feature".to_owned(),
            strand: Strand::Forward,
            ranges: crate::model::single_range(0..4),
            qualifiers: Vec::new(),
        });

        assert!(!first.same_content(&second));
    }

    #[test]
    fn residue_case_is_preserved() {
        let sequence = sequence();

        assert_eq!(sequence.residues, "ACGTacgt",);
    }
}
