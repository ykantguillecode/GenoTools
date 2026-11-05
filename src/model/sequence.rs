use super::SeqKind;
use std::ops::Range;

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

impl Strand {
    pub fn symbol(self) -> &'static str {
        match self {
            Strand::Forward => "+",
            Strand::Reverse => "−",
        }
    }
}

/// Coordenadas base 0, intervalos semiabiertos [start, end).
#[derive(Clone, Debug)]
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
            .map(|r: &Range<usize>| r.start)
            .min()
            .unwrap_or(0)
    }

    pub fn end(&self) -> usize {
        self.ranges.iter().map(|r| r.end).max().unwrap_or(0)
    }

    pub fn qualifier(&self, key: &str) -> Option<&str> {
        self.qualifiers
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    }
}

#[derive(Clone, Debug)]
pub struct Sequence {
    pub name: String,
    pub description: String,
    pub kind: SeqKind,
    pub topology: Topology,
    pub residues: String, // siempre ASCII en mayúsculas
    pub features: Vec<Feature>,
    pub warnings: Vec<String>,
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
            warnings: Vec::new(),
        }
    }

    pub fn len(&self) -> usize {
        self.residues.len()
    }

    pub fn is_empty(&self) -> bool {
        self.residues.is_empty()
    }
}
