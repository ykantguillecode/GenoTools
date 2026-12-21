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

/// Intervalo semiabierto circular: `len >= 1` bases desde `start`; da la
/// vuelta por el origen si `start + len > n`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Span {
    pub start: usize,
    pub len: usize,
}

impl Span {
    pub fn wraps(self, n: usize) -> bool {
        self.start + self.len > n
    }

    pub fn ranges(self, n: usize) -> Vec<Range<usize>> {
        if n == 0 {
            return Vec::new();
        }
        let start = self.start.min(n);
        let end = (self.start + self.len).min(n);
        let mut out = single_range(start..end);
        if self.wraps(n) {
            out.push(0..(self.start + self.len - n).min(n));
        }
        out
    }

    pub fn linear(self, n: usize) -> Option<Range<usize>> {
        (!self.wraps(n)).then(|| self.start..self.start + self.len)
    }
}

/// Human-readable 1-based location. An empty range is an insertion site (`5^6`).
pub(crate) fn format_location(ranges: &[Range<usize>], len: usize, topology: Topology) -> String {
    ranges
        .iter()
        .map(|range| match (range.start, range.end) {
            (start, end) if start + 1 == end => end.to_string(),
            (start, end) if start < end => format!("{}..{end}", start + 1),
            (at, _) if topology == Topology::Circular && (at == 0 || at == len) => {
                format!("{len}^1")
            }
            (at, _) => format!("{at}^{}", at + 1),
        })
        .collect::<Vec<_>>()
        .join(", ")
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
            Self::Linear => tr!("linear", "lineal"),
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
    pub fn flip(self) -> Self {
        match self {
            Self::Forward => Self::Reverse,
            Self::Reverse => Self::Forward,
        }
    }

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
    /// Todos los rangos están ordenados y caben en una secuencia de `len` bases.
    pub fn ranges_fit(ranges: &[Range<usize>], len: usize) -> bool {
        ranges.iter().all(|r| r.start <= r.end && r.end <= len)
    }

    /// El mismo rasgo en la hebra complementaria de una secuencia de `n` bases:
    /// rangos espejados y en orden inverso (mantiene el orden de lectura), hebra invertida.
    pub fn mirrored(&self, n: usize) -> Feature {
        Feature {
            ranges: self
                .ranges
                .iter()
                .rev()
                .map(|r| n - r.end..n - r.start)
                .collect(),
            strand: self.strand.flip(),
            ..self.clone()
        }
    }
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

    /// Boundary the arrow head points at: max end (forward) or min start (reverse).
    /// For an origin-crossing feature only the pieces after (forward) / before (reverse)
    /// the wrap count, so the head lands at `b` / `a` and not at the origin.
    pub fn head(&self, len: usize) -> Option<usize> {
        // Split at the wrap: forward counts the pieces after it, reverse those before it.
        let cut = self
            .ranges
            .windows(2)
            .position(|w| w[0].end == len && w[1].start == 0 && !w[1].is_empty());
        let (before, after) = match cut {
            Some(i) => self.ranges.split_at(i + 1),
            None => (&self.ranges[..], &self.ranges[..]),
        };
        if self.strand == Strand::Forward {
            after.iter().map(|r| r.end).max()
        } else {
            before.iter().map(|r| r.start).min()
        }
    }

    /// True when two consecutive pieces join across the origin of a circular molecule.
    pub fn crosses_origin(&self, len: usize) -> bool {
        self.ranges
            .windows(2)
            .any(|w| w[0].end == len && w[1].start == 0 && !w[1].is_empty())
    }

    /// Inclusive span of the bases the feature covers. `None` for a pure
    /// insertion site (selecting "around" it would pick a neighbor base) or a
    /// feature crossing the origin (a linear selection cannot hold it).
    pub fn selectable_span(&self, len: usize) -> Option<(usize, usize)> {
        if self.crosses_origin(len) {
            return None;
        }
        let bases = || self.ranges.iter().filter(|range| !range.is_empty());
        let start = bases().map(|range| range.start).min()?;
        let end = bases().map(|range| range.end).max()?;
        Some((start, end - 1))
    }

    /// Selection span of a feature made of exactly two pieces `[a..len, 0..b]`
    /// across the origin; `None` for anything else.
    pub fn wrapping_span(&self, len: usize) -> Option<Span> {
        match self.ranges.as_slice() {
            [first, second] if self.crosses_origin(len) && first.start < len => Some(Span {
                start: first.start,
                len: (len - first.start) + second.end,
            }),
            _ => None,
        }
    }

    /// Span a click on this feature selects: its bounding span, or the wrap across the origin.
    pub fn selection_span(&self, len: usize) -> Option<Span> {
        self.selectable_span(len)
            .map(|(lo, hi)| Span {
                start: lo,
                len: hi - lo + 1,
            })
            .or_else(|| self.wrapping_span(len))
    }

    pub fn qualifier(&self, key: &str) -> Option<&str> {
        self.qualifiers
            .iter()
            .find(|(candidate, _)| candidate == key)
            .map(|(_, value)| value.as_str())
    }
}

/// Metadatos de registro editables en el panel Info.
///
/// `host` solo viaja en `.grsx`: GenBank no tiene un campo estándar para él.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Metadata {
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub accession: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub comment: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub author: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub host: String,
}

impl Metadata {
    pub fn is_empty(&self) -> bool {
        *self == Self::default()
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
    pub features: Vec<Feature>,

    /// Diagnósticos de importación o ejecución.
    ///
    /// No forman parte del contenido persistente.
    #[serde(skip)]
    pub warnings: Vec<String>,

    /// Metilación del huésped (propiedad de la molécula); `None` = no modelada.
    #[serde(default)]
    pub methylation: crate::analysis::methylation::Host,

    /// Accession, autor, huésped y comentario (panel Info).
    #[serde(default, skip_serializing_if = "Metadata::is_empty")]
    pub meta: Metadata,
}

impl Sequence {
    pub fn span_residues(&self, s: Span) -> Option<String> {
        let mut out = String::new();
        for r in s.ranges(self.len()) {
            out.push_str(self.residues.get(r)?);
        }
        Some(out)
    }

    pub fn new_empty(kind: SeqKind) -> Self {
        Self {
            name: trf!("New {} file", "Nuevo archivo de {}", kind.label()),
            description: String::new(),
            kind,
            topology: Topology::Linear,
            residues: String::new(),
            features: Vec::new(),
            warnings: Vec::new(),
            methylation: Default::default(),
            meta: Default::default(),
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
            && self.methylation == other.methylation
            && self.meta == other.meta
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn feat(strand: Strand, ranges: Vec<Range<usize>>) -> Feature {
        Feature {
            name: String::new(),
            kind: "misc".into(),
            strand,
            ranges,
            qualifiers: Vec::new(),
        }
    }

    #[test]
    fn head_of_origin_crossing_feature_follows_the_wrap() {
        let r = vec![90..100, 0..10];
        assert_eq!(feat(Strand::Forward, r.clone()).head(100), Some(10));
        assert_eq!(feat(Strand::Reverse, r).head(100), Some(90));
    }

    #[test]
    fn head_of_plain_join_is_unchanged() {
        let r = vec![5..10, 20..30];
        assert_eq!(feat(Strand::Forward, r.clone()).head(100), Some(30));
        assert_eq!(feat(Strand::Reverse, r).head(100), Some(5));
        assert_eq!(feat(Strand::Forward, vec![3..8]).head(100), Some(8));
        assert_eq!(feat(Strand::Reverse, vec![3..8]).head(100), Some(3));
        assert_eq!(feat(Strand::Forward, vec![]).head(100), None);
    }

    fn sequence() -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = "Example".to_owned();
        sequence.residues = "ACGTacgt".to_owned();

        sequence
    }

    #[test]
    fn locations_name_insertion_sites() {
        let linear = |range: Range<usize>| format_location(&[range], 10, Topology::Linear);
        assert_eq!(linear(0..10), "1..10");
        assert_eq!(linear(4..5), "5");
        assert_eq!(linear(5..5), "5^6");
        assert_eq!(linear(10..10), "10^11");
        for at in [0, 10] {
            let ranges = single_range(at..at);
            assert_eq!(format_location(&ranges, 10, Topology::Circular), "10^1");
        }
        assert_eq!(
            format_location(&[0..2, 5..5], 10, Topology::Linear),
            "1..2, 5^6"
        );
    }

    #[test]
    fn span_ranges_linear() {
        let s = Span { start: 2, len: 3 };
        assert!(!s.wraps(10));
        assert_eq!(s.ranges(10), [2..5]);
        assert_eq!(s.linear(10), Some(2..5));
    }

    #[test]
    fn span_ranges_wrap_origin() {
        let s = Span { start: 8, len: 4 };
        assert!(s.wraps(10));
        assert_eq!(s.ranges(10), [8..10, 0..2]);
        assert!(Span { start: 0, len: 1 }.ranges(0).is_empty());
    }

    #[test]
    fn span_linear_none_when_wrapping() {
        assert_eq!(Span { start: 8, len: 4 }.linear(10), None);
    }

    #[test]
    fn span_residues_copies_across_origin() {
        let mut seq = sequence();
        seq.residues = "ACGTACGTAC".to_owned();
        assert_eq!(
            seq.span_residues(Span { start: 8, len: 4 }).as_deref(),
            Some("ACAC")
        );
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
    fn selectable_span_is_none_across_the_origin() {
        let feature = |ranges| Feature {
            name: "f".to_owned(),
            kind: "gene".to_owned(),
            strand: Strand::Forward,
            ranges,
            qualifiers: Vec::new(),
        };
        assert_eq!(feature(vec![8..10, 0..2]).selectable_span(10), None);
        assert_eq!(feature(vec![2..5]).selectable_span(10), Some((2, 4)));
    }

    #[test]
    fn selection_span_covers_wrapping_features() {
        let feature = |ranges| Feature {
            name: "f".to_owned(),
            kind: "gene".to_owned(),
            strand: Strand::Forward,
            ranges,
            qualifiers: Vec::new(),
        };
        assert_eq!(
            feature(vec![8..10, 0..2]).selection_span(10),
            Some(Span { start: 8, len: 4 })
        );
        assert_eq!(
            feature(vec![2..5]).selection_span(10),
            Some(Span { start: 2, len: 3 })
        );
    }
}
