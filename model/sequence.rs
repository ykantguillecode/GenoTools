use super::SeqKind;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Topology {
    Linear,
    Circular,
}

impl Topology {
    pub fn label(self) -> &'static str {
        match self {
            Topology::Linear => "linear",
            Topology::Circular => "circular",
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Strand {
    Forward,
    Reverse,
}

/// Coordenadas base 0, intervalo semiabierto [start, end).
#[derive(Clone, Debug)]
pub struct Feature {
    pub name: String,
    pub kind: String,
    pub start: usize,
    pub end: usize,
    pub strand: Strand,
}

#[derive(Clone, Debug)]
pub struct Sequence {
    pub name: String,
    pub description: String,
    pub kind: SeqKind,
    pub topology: Topology,
    pub residues: String, // siempre ASCII en mayúsculas
    pub features: Vec<Feature>,
}

impl Sequence {
    pub fn new_empty(kind: SeqKind) -> Self {
        Self {
            name: format!("New {} file", kind.label()),
            description: String::new(),
            kind,
            topology: Topology::Linear,
            residues: String::new(),
            features: Vec::new(),
        }
    }

    pub fn len(&self) -> usize {
        self.residues.len()
    }

    pub fn is_empty(&self) -> bool {
        self.residues.is_empty()
    }
}