//! Ensamblaje de fragmentos lineales de ADN por solapamientos exactos.
//!
//! Este módulo es la base reutilizable de la overlap extension PCR:
//! recibe fragmentos ya ordenados y orientados, detecta el solapamiento
//! sufijo-prefijo entre cada pareja consecutiva y construye el producto
//! sin repetir el tramo compartido.
//!
//! Los solapamientos se comparan sin distinguir mayúsculas de minúsculas.
//! El producto conserva las bases del fragmento izquierdo en la zona de
//! solapamiento y añade solo la parte nueva del fragmento derecho.
//!
//! Además del ensamblaje por detección, `assemble_designed` permite crear
//! una unión a partir de las últimas bases del fragmento izquierdo. En ese
//! modo el fragmento derecho no necesita contener el solapamiento: se
//! añadirá con un primer forward, y el producto será la concatenación de
//! ambos fragmentos con una sola copia de la homología.
//!
//! Coordenadas base 0; los intervalos son semiabiertos `[start, end)`.

use crate::analysis::iupac::is_acgt;
use serde::{Deserialize, Serialize};

use crate::analysis::iupac::revcomp;
use crate::model::primer::Primer;
use crate::model::provenance::OverlapProvenance;
use crate::model::{DocumentData, Feature, Provenance, SeqKind, Sequence, Topology, keeps_feature};

/// Solapamiento mínimo que se busca por defecto.
pub const DEFAULT_MIN_OVERLAP: usize = 15;

/// Solapamiento máximo que se busca por defecto.
pub const DEFAULT_MAX_OVERLAP: usize = 60;

// ---------- Entrada ----------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Orientation {
    Forward,
    Reverse,
}

impl Orientation {
    pub fn label(self) -> &'static str {
        match self {
            Self::Forward => tr!("Forward", "Directo"),
            Self::Reverse => tr!("Reverse", "Inverso"),
        }
    }
}

/// Fragmento de entrada, en el orden y la orientación deseados.
#[derive(Clone, Copy, Debug)]
pub struct AssemblyFragment<'a> {
    pub sequence: &'a Sequence,

    pub orientation: Orientation,
}

impl<'a> AssemblyFragment<'a> {
    #[cfg(any(test, feature = "test-support"))]
    pub fn forward(sequence: &'a Sequence) -> Self {
        Self {
            sequence,
            orientation: Orientation::Forward,
        }
    }

    #[cfg(any(test, feature = "test-support"))]
    pub fn reverse(sequence: &'a Sequence) -> Self {
        Self {
            sequence,
            orientation: Orientation::Reverse,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AssemblyOptions {
    /// Longitud mínima del solapamiento aceptado.
    pub min_overlap: usize,

    /// Longitud máxima que se explora al buscar el solapamiento.
    pub max_overlap: usize,

    /// Cierra el producto en un círculo: el último fragmento solapa con el primero.
    pub circular: bool,

    pub method: HomologyMethod,
}

impl Default for AssemblyOptions {
    fn default() -> Self {
        Self {
            min_overlap: DEFAULT_MIN_OVERLAP,
            max_overlap: DEFAULT_MAX_OVERLAP,
            circular: false,
            method: HomologyMethod::default(),
        }
    }
}

/// Método de ensamblaje por homología. Solo aporta el rango de solapamiento
/// recomendado y el consejo de Tm; la química no se simula.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum HomologyMethod {
    #[default]
    Gibson,
    NebuilderHifi,
    InFusion,
}

impl HomologyMethod {
    pub const ALL: [HomologyMethod; 3] = [Self::Gibson, Self::NebuilderHifi, Self::InFusion];

    pub fn label(self) -> &'static str {
        match self {
            Self::Gibson => "Gibson",
            Self::NebuilderHifi => "NEBuilder HiFi",
            Self::InFusion => "In-Fusion",
        }
    }

    pub fn overlap_range(self) -> std::ops::RangeInclusive<usize> {
        match self {
            Self::Gibson => 20..=40,
            Self::NebuilderHifi => 15..=30,
            Self::InFusion => 15..=15,
        }
    }

    pub fn min_overlap(self) -> usize {
        *self.overlap_range().start()
    }

    pub fn advice(self) -> String {
        let range = self.overlap_range();
        let (min, max) = (*range.start(), *range.end());
        let label = self.label();
        trf!(
            "{label}: overlaps of {min}–{max} bp; aim for a Tm near 50 °C",
            "{label}: solapamientos de {min}–{max} pb; busca una Tm cercana a 50 °C"
        )
    }
}

// ---------- Errores ----------

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum AssemblyError {
    TooFewFragments,

    NotDna {
        index: usize,
    },

    NotLinear {
        index: usize,
    },

    EmptyFragment {
        index: usize,
    },

    NonAsciiFragment {
        index: usize,
    },

    InvalidOptions {
        message: String,
    },

    NoOverlap {
        left: usize,
        right: usize,
        min: usize,
    },

    /// El solapamiento cubre un fragmento entero y no aporta bases nuevas.
    FragmentConsumed {
        index: usize,
        overlap_len: usize,
    },

    InvalidDesignedOverlap {
        message: String,
    },

    /// Un producto circular necesita que el último fragmento solape con el primero.
    NoClosingOverlap {
        last: usize,
        min: usize,
    },

    /// El fragmento derecho ya contiene el solapamiento en su inicio.
    DesignedOverlapAlreadyPresent {
        left: usize,
        right: usize,
        overlap_len: usize,
    },
}

impl std::fmt::Display for AssemblyError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::TooFewFragments => {
                write!(
                    formatter,
                    "{}",
                    trf!(
                        "at least two fragments are needed to assemble",
                        "se necesitan al menos dos fragmentos para ensamblar"
                    )
                )
            }

            Self::NotDna { index } => {
                write!(
                    formatter,
                    "{}",
                    trf!(
                        "fragment {} is not DNA",
                        "el fragmento {} no es ADN",
                        index + 1
                    )
                )
            }

            Self::NotLinear { index } => write!(
                formatter,
                "{}",
                trf!(
                    "fragment {} is circular; overlap assembly requires linear fragments",
                    "el fragmento {} es circular; el ensamblaje por solapamiento requiere fragmentos lineales",
                    index + 1
                )
            ),

            Self::EmptyFragment { index } => {
                write!(
                    formatter,
                    "{}",
                    trf!(
                        "fragment {} is empty",
                        "el fragmento {} está vacío",
                        index + 1
                    )
                )
            }

            Self::NonAsciiFragment { index } => write!(
                formatter,
                "{}",
                trf!(
                    "fragment {} contains non-ASCII characters",
                    "el fragmento {} contiene caracteres no ASCII",
                    index + 1
                )
            ),

            Self::InvalidOptions { message } => {
                write!(
                    formatter,
                    "{}",
                    trf!(
                        "invalid assembly options: {message}",
                        "opciones de ensamblaje no válidas: {message}"
                    )
                )
            }

            Self::NoOverlap { left, right, min } => write!(
                formatter,
                "{}",
                trn!(
                    *min,
                    "no overlap of at least {min} base between fragments {} and {}",
                    "no overlap of at least {min} bases between fragments {} and {}",
                    "no hay un solapamiento de al menos {min} base entre los fragmentos {} y {}",
                    "no hay un solapamiento de al menos {min} bases entre los fragmentos {} y {}",
                    left + 1,
                    right + 1
                )
            ),

            Self::FragmentConsumed { index, overlap_len } => write!(
                formatter,
                "{}",
                trn!(
                    *overlap_len,
                    "the {overlap_len} base overlap consumes fragment {} entirely",
                    "the {overlap_len} base overlap consumes fragment {} entirely",
                    "el solapamiento de {overlap_len} base consume por completo el fragmento {}",
                    "el solapamiento de {overlap_len} bases consume por completo el fragmento {}",
                    index + 1
                )
            ),

            Self::NoClosingOverlap { last, min } => write!(
                formatter,
                "{}",
                trn!(
                    *min,
                    "no closing overlap of at least {min} base between fragment {} and fragment 1; a circular product needs one",
                    "no closing overlap of at least {min} bases between fragment {} and fragment 1; a circular product needs one",
                    "no hay un solapamiento de cierre de al menos {min} base entre el fragmento {} y el fragmento 1; un producto circular lo necesita",
                    "no hay un solapamiento de cierre de al menos {min} bases entre el fragmento {} y el fragmento 1; un producto circular lo necesita",
                    last + 1
                )
            ),

            Self::InvalidDesignedOverlap { message } => {
                write!(
                    formatter,
                    "{}",
                    trf!(
                        "invalid designed junction: {message}",
                        "unión diseñada no válida: {message}"
                    )
                )
            }

            Self::DesignedOverlapAlreadyPresent {
                left,
                right,
                overlap_len,
            } => write!(
                formatter,
                "{}",
                trn!(
                    *overlap_len,
                    "fragment {} already starts with the {overlap_len} base overlap taken from fragment {}; use automatic mode to consume it",
                    "fragment {} already starts with the {overlap_len} base overlap taken from fragment {}; use automatic mode to consume it",
                    "el fragmento {} ya empieza por el solapamiento de {overlap_len} base tomado del fragmento {}; usa el modo automático para consumirlo",
                    "el fragmento {} ya empieza por el solapamiento de {overlap_len} bases tomado del fragmento {}; usa el modo automático para consumirlo",
                    right + 1,
                    left + 1
                )
            ),
        }
    }
}

impl std::error::Error for AssemblyError {}

// ---------- Resultado ----------

/// Origen del solapamiento de una unión.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum JunctionKind {
    /// Se detectó un sufijo del izquierdo igual al prefijo del derecho.
    Detected,

    /// Se tomó del extremo del izquierdo y se añadirá al derecho mediante un primer.
    Designed,
}

impl JunctionKind {
    pub fn label(self) -> &'static str {
        match self {
            Self::Detected => tr!("Detected", "Detectada"),
            Self::Designed => tr!("Designed", "Diseñada"),
        }
    }
}

/// Unión entre dos fragmentos consecutivos.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Junction {
    pub left: usize,

    pub right: usize,

    pub overlap_len: usize,

    pub kind: JunctionKind,

    /// Inicio de la zona de solapamiento en el producto, base 0.
    pub product_start: usize,

    /// Final exclusivo de la zona de solapamiento en el producto.
    pub product_end: usize,
}

/// Posición de un fragmento dentro del producto.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FragmentPlacement {
    pub input: usize,

    pub orientation: Orientation,

    /// Inicio de la secuencia aportada por el fragmento. En una unión
    /// detectada incluye el solapamiento; en una diseñada el solapamiento
    /// queda en el extremo del fragmento izquierdo.
    pub start: usize,

    /// Final exclusivo del fragmento en el producto.
    pub end: usize,

    /// Solapamiento compartido con el fragmento anterior.
    pub overlap_with_previous: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Assembly {
    pub residues: String,

    pub features: Vec<Feature>,

    pub junctions: Vec<Junction>,

    pub placements: Vec<FragmentPlacement>,

    /// El producto es un círculo cerrado por el último solapamiento.
    pub circular: bool,
}

impl Assembly {
    pub fn len(&self) -> usize {
        self.residues.len()
    }

    pub fn is_empty(&self) -> bool {
        self.residues.is_empty()
    }
}

// ---------- Ensamblaje ----------

fn oriented_fragments(fragments: &[AssemblyFragment<'_>]) -> Result<Vec<String>, AssemblyError> {
    if fragments.len() < 2 {
        return Err(AssemblyError::TooFewFragments);
    }

    let mut oriented = Vec::with_capacity(fragments.len());

    for (index, fragment) in fragments.iter().enumerate() {
        let sequence = fragment.sequence;

        if sequence.kind != SeqKind::Dna {
            return Err(AssemblyError::NotDna { index });
        }

        if sequence.topology != Topology::Linear {
            return Err(AssemblyError::NotLinear { index });
        }

        if sequence.residues.is_empty() {
            return Err(AssemblyError::EmptyFragment { index });
        }

        if !sequence.residues.is_ascii() {
            return Err(AssemblyError::NonAsciiFragment { index });
        }

        oriented.push(match fragment.orientation {
            Orientation::Forward => sequence.residues.clone(),
            Orientation::Reverse => revcomp(&sequence.residues),
        });
    }

    Ok(oriented)
}

pub fn assemble(
    fragments: &[AssemblyFragment<'_>],
    options: &AssemblyOptions,
) -> Result<Assembly, AssemblyError> {
    validate_options(options)?;

    let oriented = oriented_fragments(fragments)?;

    let mut residues = oriented[0].clone();

    let mut features = mapped_features(fragments[0].sequence, fragments[0].orientation, 0);

    let mut junctions = Vec::with_capacity(fragments.len() - 1);

    let mut placements = vec![FragmentPlacement {
        input: 0,
        orientation: fragments[0].orientation,
        start: 0,
        end: residues.len(),
        overlap_with_previous: 0,
    }];

    for right_index in 1..fragments.len() {
        let left_index = right_index - 1;

        let left = &oriented[left_index];
        let right = &oriented[right_index];

        let overlap = longest_overlap(left, right, options).ok_or(AssemblyError::NoOverlap {
            left: left_index,
            right: right_index,
            min: options.min_overlap,
        })?;

        if overlap >= left.len() || overlap >= right.len() {
            let index = if overlap >= right.len() {
                right_index
            } else {
                left_index
            };

            return Err(AssemblyError::FragmentConsumed {
                index,
                overlap_len: overlap,
            });
        }

        let product_start = residues.len() - overlap;

        residues.push_str(&right[overlap..]);

        placements.push(FragmentPlacement {
            input: right_index,
            orientation: fragments[right_index].orientation,
            start: product_start,
            end: product_start + right.len(),
            overlap_with_previous: overlap,
        });

        junctions.push(Junction {
            left: left_index,
            right: right_index,
            overlap_len: overlap,
            kind: JunctionKind::Detected,
            product_start,
            product_end: product_start + overlap,
        });

        features.extend(mapped_features(
            fragments[right_index].sequence,
            fragments[right_index].orientation,
            product_start,
        ));
    }

    let mut circular = false;

    if options.circular {
        let last = fragments.len() - 1;

        let closing = longest_overlap(&oriented[last], &oriented[0], options).ok_or(
            AssemblyError::NoClosingOverlap {
                last,
                min: options.min_overlap,
            },
        )?;

        if closing >= oriented[0].len() || closing >= oriented[last].len() {
            return Err(AssemblyError::FragmentConsumed {
                index: if closing >= oriented[0].len() {
                    0
                } else {
                    last
                },
                overlap_len: closing,
            });
        }

        // El sufijo repetido del último fragmento es el prefijo del primero.
        let n = residues.len() - closing;

        residues.truncate(n);
        wrap_features(&mut features, n);

        placements[last].end = n;
        placements[0].overlap_with_previous = closing;

        junctions.push(Junction {
            left: last,
            right: 0,
            overlap_len: closing,
            kind: JunctionKind::Detected,
            product_start: 0,
            product_end: closing,
        });

        circular = true;
    }

    Ok(Assembly {
        residues,
        features,
        junctions,
        placements,
        circular,
    })
}

/// Recoloca las features tras recortar el producto a `n` bases: lo que
/// cae en la cola recortada pasa al origen y lo que la cruza se parte en dos rangos.
fn wrap_features(features: &mut Vec<Feature>, n: usize) {
    features.retain_mut(|feature| {
        let before = std::mem::take(&mut feature.ranges);
        let mut after = Vec::with_capacity(before.len());

        for range in &before {
            if range.start >= n {
                after.push(range.start - n..range.end - n);
            } else if range.end > n {
                after.push(range.start..n);
                after.push(0..range.end - n);
            } else {
                after.push(range.clone());
            }
        }

        let keep = keeps_feature(&before, &after);
        feature.ranges = after;
        keep
    });
}

fn validate_options(options: &AssemblyOptions) -> Result<(), AssemblyError> {
    if options.min_overlap == 0 {
        return Err(AssemblyError::InvalidOptions {
            message: tr!(
                "the minimum overlap must be at least 1 base",
                "el solapamiento mínimo debe ser al menos 1 base"
            )
            .to_owned(),
        });
    }

    if options.max_overlap < options.min_overlap {
        return Err(AssemblyError::InvalidOptions {
            message: tr!(
                "the maximum overlap cannot be smaller than the minimum",
                "el solapamiento máximo no puede ser menor que el mínimo"
            )
            .to_owned(),
        });
    }

    Ok(())
}

/// Ensambla fragmentos usando un solapamiento tomado del extremo 3′ del
/// fragmento izquierdo. El fragmento derecho no necesita contenerlo: se
/// añadirá mediante su primer forward. El producto es la concatenación de
/// los fragmentos completos y conserva una sola copia del solapamiento.
pub fn assemble_designed(
    fragments: &[AssemblyFragment<'_>],
    overlap_len: usize,
) -> Result<Assembly, AssemblyError> {
    let oriented = oriented_fragments(fragments)?;

    if overlap_len == 0 {
        return Err(AssemblyError::InvalidDesignedOverlap {
            message: tr!(
                "the overlap length must be at least 1 base",
                "la longitud del solapamiento debe ser al menos 1 base"
            )
            .to_owned(),
        });
    }

    let mut residues = oriented[0].clone();

    let mut features = mapped_features(fragments[0].sequence, fragments[0].orientation, 0);

    let mut junctions = Vec::with_capacity(fragments.len() - 1);

    let mut placements = vec![FragmentPlacement {
        input: 0,
        orientation: fragments[0].orientation,
        start: 0,
        end: residues.len(),
        overlap_with_previous: 0,
    }];

    for right_index in 1..fragments.len() {
        let left_index = right_index - 1;

        let left = &oriented[left_index];
        let right = &oriented[right_index];

        if overlap_len >= left.len() {
            return Err(AssemblyError::FragmentConsumed {
                index: left_index,
                overlap_len,
            });
        }

        let overlap = &left[left.len() - overlap_len..];

        if !is_acgt(&overlap.to_ascii_uppercase()) {
            return Err(AssemblyError::InvalidDesignedOverlap {
                message: trf!(
                    "the overlap taken from fragment {} contains bases other than A, C, G and T",
                    "el solapamiento tomado del fragmento {} contiene bases distintas de A, C, G y T",
                    left_index + 1,
                ),
            });
        }

        if right.len() >= overlap_len && right[..overlap_len].eq_ignore_ascii_case(overlap) {
            return Err(AssemblyError::DesignedOverlapAlreadyPresent {
                left: left_index,
                right: right_index,
                overlap_len,
            });
        }

        let product_start = residues.len();

        residues.push_str(right);

        features.extend(mapped_features(
            fragments[right_index].sequence,
            fragments[right_index].orientation,
            product_start,
        ));

        placements.push(FragmentPlacement {
            input: right_index,
            orientation: fragments[right_index].orientation,
            start: product_start,
            end: product_start + right.len(),
            overlap_with_previous: overlap_len,
        });

        junctions.push(Junction {
            left: left_index,
            right: right_index,
            overlap_len,
            kind: JunctionKind::Designed,
            product_start: product_start - overlap_len,
            product_end: product_start,
        });
    }

    Ok(Assembly {
        residues,
        features,
        junctions,
        placements,
        circular: false,
    })
}

/// Mayor sufijo del fragmento izquierdo que coincide con el prefijo del derecho.
fn longest_overlap(left: &str, right: &str, options: &AssemblyOptions) -> Option<usize> {
    let maximum = options.max_overlap.min(left.len()).min(right.len());

    if maximum < options.min_overlap {
        return None;
    }

    for overlap in (options.min_overlap..=maximum).rev() {
        let suffix = &left[left.len() - overlap..];
        let prefix = &right[..overlap];

        if suffix.eq_ignore_ascii_case(prefix) {
            return Some(overlap);
        }
    }

    None
}

fn mapped_features(sequence: &Sequence, orientation: Orientation, offset: usize) -> Vec<Feature> {
    let length = sequence.residues.len();

    sequence
        .features
        .iter()
        .filter_map(|feature| {
            let mut ranges = Vec::with_capacity(feature.ranges.len());

            for range in &feature.ranges {
                if range.start > range.end || range.end > length {
                    continue;
                }

                let (start, end) = match orientation {
                    Orientation::Forward => (range.start, range.end),
                    Orientation::Reverse => (length - range.end, length - range.start),
                };

                ranges.push((offset + start)..(offset + end));
            }

            if !keeps_feature(&feature.ranges, &ranges) {
                return None;
            }
            if matches!(orientation, Orientation::Reverse) {
                // Mantiene el orden de lectura, como `Feature::mirrored`.
                ranges.reverse();
            }

            Some(Feature {
                name: feature.name.clone(),
                kind: feature.kind.clone(),
                strand: match orientation {
                    Orientation::Forward => feature.strand,
                    Orientation::Reverse => feature.strand.flip(),
                },
                ranges,
                qualifiers: feature.qualifiers.clone(),
            })
        })
        .collect()
}

/// Construye el documento lineal del producto.
pub fn product_document(
    assembly: &Assembly,
    provenance: OverlapProvenance,
    primers: Vec<Primer>,
    name: String,
) -> DocumentData {
    let fragment_count = provenance.fragments.len();

    let sequence = Sequence {
        methylation: Default::default(),
        meta: Default::default(),
        name,

        description: if assembly.circular {
            trf!(
                "Circular overlap assembly of {fragment_count} fragments",
                "Ensamblaje circular por solapamiento de {fragment_count} fragmentos"
            )
        } else {
            trf!(
                "Overlap assembly of {fragment_count} fragments",
                "Ensamblaje por solapamiento de {fragment_count} fragmentos"
            )
        },

        kind: SeqKind::Dna,

        topology: if assembly.circular {
            Topology::Circular
        } else {
            Topology::Linear
        },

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
    use super::*;
    use crate::model::Strand;

    fn dna(name: &str, residues: &str) -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = name.to_owned();
        sequence.residues = residues.to_owned();

        sequence
    }

    fn feature(name: &str, start: usize, end: usize, strand: Strand) -> Feature {
        Feature {
            name: name.to_owned(),
            kind: "misc_feature".to_owned(),
            strand,
            ranges: crate::model::single_range(start..end),
            qualifiers: Vec::new(),
        }
    }

    #[test]
    fn homology_method_ranges_and_minimums() {
        let ranges: Vec<_> = HomologyMethod::ALL
            .iter()
            .map(|method| {
                (
                    *method.overlap_range().start(),
                    *method.overlap_range().end(),
                )
            })
            .collect();

        assert_eq!(ranges, [(20, 40), (15, 30), (15, 15)]);

        for method in HomologyMethod::ALL {
            assert_eq!(method.min_overlap(), *method.overlap_range().start());
            assert!(method.advice().contains(method.label()));
        }
    }

    #[test]
    fn default_options_are_linear_gibson() {
        let options = AssemblyOptions::default();

        assert!(!options.circular);
        assert_eq!(options.method, HomologyMethod::Gibson);
    }

    /// Base pseudoaleatoria determinista: bloques distintos sin solapes accidentales.
    fn block(seed: u64, len: usize) -> String {
        let mut state = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);

        (0..len)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(state >> 33) as usize % 4] as char
            })
            .collect()
    }

    fn circular_options() -> AssemblyOptions {
        AssemblyOptions {
            min_overlap: 20,
            max_overlap: 40,
            circular: true,
            ..Default::default()
        }
    }

    /// A = H3 X H1, B = H1 Y H2, C = H2 Z H3 (65 pb cada uno).
    fn ring() -> [Sequence; 3] {
        let (h1, h2, h3) = (block(1, 25), block(2, 25), block(3, 25));

        [
            dna("A", &format!("{h3}{}{h1}", block(11, 15))),
            dna("B", &format!("{h1}{}{h2}", block(12, 15))),
            dna("C", &format!("{h2}{}{h3}", block(13, 15))),
        ]
    }

    fn forward_all(sequences: &[Sequence]) -> Vec<AssemblyFragment<'_>> {
        sequences.iter().map(AssemblyFragment::forward).collect()
    }

    #[test]
    fn three_fragments_close_into_one_circular_product() {
        let ring = ring();
        let assembly = assemble(&forward_all(&ring), &circular_options()).expect("circular");

        assert!(assembly.circular);
        assert_eq!(assembly.len(), 120);
        assert_eq!(assembly.junctions.len(), 3);

        let closing = &assembly.junctions[2];

        assert_eq!(
            (closing.left, closing.right, closing.overlap_len),
            (2, 0, 25)
        );
        assert_eq!((closing.product_start, closing.product_end), (0, 25));
        assert_eq!(assembly.placements[0].overlap_with_previous, 25);
        assert_eq!(assembly.placements[2].end, 120);
    }

    #[test]
    fn circular_product_starts_with_the_first_fragment() {
        let ring = ring();
        let assembly = assemble(&forward_all(&ring), &circular_options()).expect("circular");

        assert!(assembly.residues.starts_with(&ring[0].residues));
        assert_eq!(assembly.placements[0].start, 0);
    }

    #[test]
    fn circular_is_refused_without_a_closing_overlap() {
        let mut ring = ring();
        let trimmed = ring[2].residues.len() - 25;

        ring[2].residues.truncate(trimmed);

        assert_eq!(
            assemble(&forward_all(&ring), &circular_options()),
            Err(AssemblyError::NoClosingOverlap { last: 2, min: 20 })
        );
    }

    #[test]
    fn closing_overlap_consuming_a_fragment_is_refused() {
        let h = block(5, 30);
        let a = dna("A", &h);
        let b = dna("B", &format!("{h}{}", block(6, 30)));
        let c = dna("C", &h);

        let result = assemble(
            &[
                AssemblyFragment::forward(&a),
                AssemblyFragment::forward(&b),
                AssemblyFragment::forward(&c),
            ],
            &circular_options(),
        );

        assert!(matches!(
            result,
            Err(AssemblyError::FragmentConsumed { .. })
        ));
    }

    #[test]
    fn feature_crossing_the_closing_junction_becomes_two_ranges() {
        let mut ring = ring();

        // C empieza en 80 y su cola H3 (40..65) se pliega sobre 0..25: 35..50 son
        // 5 bases del espaciador y 10 de H3.
        ring[2]
            .features
            .push(feature("Cross", 35, 50, Strand::Forward));
        let assembly = assemble(&forward_all(&ring), &circular_options()).expect("circular");
        let cross = assembly
            .features
            .iter()
            .find(|f| f.name == "Cross")
            .expect("kept");

        assert_eq!(cross.ranges, [115..120, 0..10]);
    }

    #[test]
    fn feature_inside_the_trimmed_tail_maps_onto_the_origin() {
        let mut ring = ring();

        ring[2]
            .features
            .push(feature("Tail", 45, 55, Strand::Forward));
        let assembly = assemble(&forward_all(&ring), &circular_options()).expect("circular");
        let tail = assembly
            .features
            .iter()
            .find(|f| f.name == "Tail")
            .expect("kept");

        // C empieza en 80 pero su cola de 25 pb (40..65) se plega sobre 0..25.
        assert_eq!(tail.ranges, [5..15]);
    }

    #[test]
    fn linear_assembly_is_unchanged_by_the_circular_option() {
        let mut ring = ring();

        ring[0].features.push(feature("F", 3, 9, Strand::Forward));

        let fragments = forward_all(&ring[..2]);
        let default = assemble(&fragments, &AssemblyOptions::default()).expect("default");
        let explicit = assemble(
            &fragments,
            &AssemblyOptions {
                circular: false,
                method: HomologyMethod::Gibson,
                ..Default::default()
            },
        )
        .expect("explicit");

        assert_eq!(default, explicit);
        assert!(!default.circular);
        assert_eq!(default.placements[0].overlap_with_previous, 0);
        assert_eq!(default.junctions.len(), 1);
    }

    #[test]
    fn product_document_is_circular_for_a_closed_assembly() {
        let ring = ring();
        let fragments = forward_all(&ring);
        let options = circular_options();
        let assembly = assemble(&fragments, &options).expect("circular");
        let provenance =
            OverlapProvenance::from_assembly(&fragments, &[None, None, None], &assembly, &options)
                .expect("provenance");
        let data = product_document(&assembly, provenance, Vec::new(), "Ring".to_owned());

        assert_eq!(data.sequence.topology, Topology::Circular);
        assert_eq!(data.sequence.residues.len(), 120);
    }

    #[test]
    fn assembles_two_fragments_without_duplicating_the_overlap() {
        let mut left = dna("Left", "AAAACCCCGGGGTTTT");

        left.features
            .push(feature("Left feature", 0, 4, Strand::Forward));

        let mut right = dna("Right", "GGGGTTTTAAAA");

        right
            .features
            .push(feature("Overlap feature", 0, 4, Strand::Forward));

        right
            .features
            .push(feature("Right feature", 8, 12, Strand::Forward));

        let options = AssemblyOptions {
            min_overlap: 6,
            max_overlap: 12,
            ..Default::default()
        };

        let assembly = assemble(
            &[
                AssemblyFragment::forward(&left),
                AssemblyFragment::forward(&right),
            ],
            &options,
        )
        .expect("assembly");

        assert_eq!(assembly.residues, "AAAACCCCGGGGTTTTAAAA");
        assert_eq!(assembly.len(), 20);

        assert_eq!(
            assembly.junctions,
            vec![Junction {
                left: 0,
                right: 1,
                overlap_len: 8,
                kind: JunctionKind::Detected,
                product_start: 8,
                product_end: 16,
            }],
        );

        assert_eq!(
            assembly.placements[1],
            FragmentPlacement {
                input: 1,
                orientation: Orientation::Forward,
                start: 8,
                end: 20,
                overlap_with_previous: 8,
            },
        );

        assert_eq!(assembly.features.len(), 3);
        assert_eq!(
            assembly.features[0].ranges,
            crate::model::single_range(0..4)
        );
        assert_eq!(
            assembly.features[1].ranges,
            crate::model::single_range(8..12)
        );
        assert_eq!(
            assembly.features[2].ranges,
            crate::model::single_range(16..20)
        );
    }

    #[test]
    fn designed_assembly_uses_the_left_overlap_once() {
        let mut left = dna("Left", "AAAACCCCGGGG");

        left.features
            .push(feature("Left feature", 0, 4, Strand::Forward));

        let mut right = dna("Right", "TTTTAAAA");

        right
            .features
            .push(feature("Right feature", 0, 4, Strand::Forward));

        let assembly = assemble_designed(
            &[
                AssemblyFragment::forward(&left),
                AssemblyFragment::forward(&right),
            ],
            4,
        )
        .expect("designed assembly");

        assert_eq!(assembly.residues, "AAAACCCCGGGGTTTTAAAA");
        assert_eq!(assembly.len(), 20);

        assert_eq!(
            assembly.junctions,
            vec![Junction {
                left: 0,
                right: 1,
                overlap_len: 4,
                kind: JunctionKind::Designed,
                product_start: 8,
                product_end: 12,
            }],
        );

        assert_eq!(
            assembly.placements[1],
            FragmentPlacement {
                input: 1,
                orientation: Orientation::Forward,
                start: 12,
                end: 20,
                overlap_with_previous: 4,
            },
        );

        assert_eq!(assembly.features.len(), 2);
        assert_eq!(
            assembly.features[0].ranges,
            crate::model::single_range(0..4)
        );
        assert_eq!(
            assembly.features[1].ranges,
            crate::model::single_range(12..16)
        );
    }

    #[test]
    fn designed_assembly_handles_reverse_orientation() {
        let left = dna("Left", "AAAACCCCGGGG");

        let mut right = dna("Right", "CCCCAAAA");

        right
            .features
            .push(feature("Reverse feature", 0, 4, Strand::Forward));

        let assembly = assemble_designed(
            &[
                AssemblyFragment::forward(&left),
                AssemblyFragment::reverse(&right),
            ],
            4,
        )
        .expect("designed assembly");

        assert_eq!(assembly.residues, "AAAACCCCGGGGTTTTGGGG");
        assert_eq!(assembly.placements[1].orientation, Orientation::Reverse);
        assert_eq!(
            assembly.features[0].ranges,
            crate::model::single_range(16..20)
        );
        assert_eq!(assembly.features[0].strand, Strand::Reverse);
    }

    #[test]
    fn designed_assembly_handles_three_fragments() {
        let first = dna("First", "AAAACCCCGGGG");
        let second = dna("Second", "TTTTAAAA");
        let third = dna("Third", "CCCCGGGG");

        let assembly = assemble_designed(
            &[
                AssemblyFragment::forward(&first),
                AssemblyFragment::forward(&second),
                AssemblyFragment::forward(&third),
            ],
            4,
        )
        .expect("designed assembly");

        assert_eq!(assembly.residues, "AAAACCCCGGGGTTTTAAAACCCCGGGG");
        assert_eq!(assembly.len(), 28);
        assert_eq!(
            assembly
                .junctions
                .iter()
                .map(|junction| (junction.kind, junction.product_start, junction.product_end,))
                .collect::<Vec<_>>(),
            vec![
                (JunctionKind::Designed, 8, 12),
                (JunctionKind::Designed, 16, 20),
            ],
        );
        assert_eq!(assembly.placements[1].start, 12);
        assert_eq!(assembly.placements[2].start, 20);
    }

    #[test]
    fn designed_assembly_rejects_an_overlap_already_present_on_the_right() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTT");

        assert_eq!(
            assemble_designed(
                &[
                    AssemblyFragment::forward(&left),
                    AssemblyFragment::forward(&right),
                ],
                4,
            ),
            Err(AssemblyError::DesignedOverlapAlreadyPresent {
                left: 0,
                right: 1,
                overlap_len: 4,
            }),
        );
    }

    #[test]
    fn designed_assembly_validates_the_overlap() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "TTTTAAAA");

        assert_eq!(
            assemble_designed(
                &[
                    AssemblyFragment::forward(&left),
                    AssemblyFragment::forward(&right),
                ],
                0,
            ),
            Err(AssemblyError::InvalidDesignedOverlap {
                message: tr!(
                    "the overlap length must be at least 1 base",
                    "la longitud del solapamiento debe ser al menos 1 base"
                )
                .to_owned(),
            }),
        );

        assert_eq!(
            assemble_designed(
                &[
                    AssemblyFragment::forward(&left),
                    AssemblyFragment::forward(&right),
                ],
                12,
            ),
            Err(AssemblyError::FragmentConsumed {
                index: 0,
                overlap_len: 12,
            }),
        );

        let invalid = dna("Invalid", "AAAACCCCGGGN");

        assert!(matches!(
            assemble_designed(
                &[
                    AssemblyFragment::forward(&invalid),
                    AssemblyFragment::forward(&right),
                ],
                4,
            ),
            Err(AssemblyError::InvalidDesignedOverlap { .. }),
        ));
    }

    #[test]
    fn assembles_three_fragments_in_order() {
        let first = dna("First", "AAAACCCCGGGG");
        let second = dna("Second", "GGGGTTTTAAAA");
        let third = dna("Third", "AAAACCCCTTTT");

        let options = AssemblyOptions {
            min_overlap: 4,
            max_overlap: 12,
            ..Default::default()
        };

        let assembly = assemble(
            &[
                AssemblyFragment::forward(&first),
                AssemblyFragment::forward(&second),
                AssemblyFragment::forward(&third),
            ],
            &options,
        )
        .expect("assembly");

        assert_eq!(assembly.residues, "AAAACCCCGGGGTTTTAAAACCCCTTTT");
        assert_eq!(assembly.len(), 28);

        assert_eq!(
            assembly
                .junctions
                .iter()
                .map(|junction| (junction.product_start, junction.overlap_len))
                .collect::<Vec<_>>(),
            vec![(8, 4), (16, 4)],
        );

        assert_eq!(assembly.placements[1].start, 8);
        assert_eq!(assembly.placements[1].end, 20);
        assert_eq!(assembly.placements[2].start, 16);
        assert_eq!(assembly.placements[2].end, 28);
    }

    #[test]
    fn reverse_orientation_and_features_are_mapped() {
        let left = dna("Left", "AAAACCCCGGGGTTTT");

        let mut right = dna("Right", "TTTTAAAACCCC");

        right
            .features
            .push(feature("Reverse feature", 0, 4, Strand::Forward));

        let options = AssemblyOptions {
            min_overlap: 6,
            max_overlap: 12,
            ..Default::default()
        };

        let assembly = assemble(
            &[
                AssemblyFragment::forward(&left),
                AssemblyFragment::reverse(&right),
            ],
            &options,
        )
        .expect("assembly");

        assert_eq!(assembly.residues, "AAAACCCCGGGGTTTTAAAA");
        assert_eq!(assembly.placements[1].orientation, Orientation::Reverse);
        assert_eq!(
            assembly.features[0].ranges,
            crate::model::single_range(16..20)
        );
        assert_eq!(assembly.features[0].strand, Strand::Reverse);
    }

    #[test]
    fn overlap_matching_is_case_insensitive() {
        let left = dna("Left", "AAAACCCC");
        let right = dna("Right", "ccccGGGG");

        let options = AssemblyOptions {
            min_overlap: 4,
            max_overlap: 8,
            ..Default::default()
        };

        let assembly = assemble(
            &[
                AssemblyFragment::forward(&left),
                AssemblyFragment::forward(&right),
            ],
            &options,
        )
        .expect("assembly");

        assert_eq!(assembly.residues, "AAAACCCCGGGG");
    }

    #[test]
    fn rejects_missing_or_too_short_overlap() {
        let left = dna("Left", "AAAACCCC");
        let right = dna("Right", "GGGGTTTT");

        let options = AssemblyOptions {
            min_overlap: 4,
            max_overlap: 8,
            ..Default::default()
        };

        assert_eq!(
            assemble(
                &[
                    AssemblyFragment::forward(&left),
                    AssemblyFragment::forward(&right),
                ],
                &options,
            ),
            Err(AssemblyError::NoOverlap {
                left: 0,
                right: 1,
                min: 4,
            }),
        );

        let short = dna("Short", "CCCCGGGG");

        assert_eq!(
            assemble(
                &[
                    AssemblyFragment::forward(&left),
                    AssemblyFragment::forward(&short),
                ],
                &AssemblyOptions {
                    min_overlap: 5,
                    max_overlap: 8,
                    ..Default::default()
                },
            ),
            Err(AssemblyError::NoOverlap {
                left: 0,
                right: 1,
                min: 5,
            }),
        );
    }

    #[test]
    fn rejects_a_fragment_consumed_by_the_overlap() {
        let left = dna("Left", "AAAACCCC");
        let right = dna("Right", "CCCC");

        let error = assemble(
            &[
                AssemblyFragment::forward(&left),
                AssemblyFragment::forward(&right),
            ],
            &AssemblyOptions {
                min_overlap: 4,
                max_overlap: 8,
                ..Default::default()
            },
        )
        .expect_err("consumed fragment");

        assert_eq!(
            error,
            AssemblyError::FragmentConsumed {
                index: 1,
                overlap_len: 4,
            },
        );
    }

    #[test]
    fn validates_inputs_and_options() {
        let left = dna("Left", "AAAACCCC");
        let right = dna("Right", "CCCCGGGG");

        assert_eq!(
            assemble(
                &[AssemblyFragment::forward(&left)],
                &AssemblyOptions::default()
            ),
            Err(AssemblyError::TooFewFragments),
        );

        assert_eq!(
            assemble(
                &[
                    AssemblyFragment::forward(&left),
                    AssemblyFragment::forward(&right),
                ],
                &AssemblyOptions {
                    min_overlap: 0,
                    max_overlap: 10,
                    ..Default::default()
                },
            ),
            Err(AssemblyError::InvalidOptions {
                message: tr!(
                    "the minimum overlap must be at least 1 base",
                    "el solapamiento mínimo debe ser al menos 1 base"
                )
                .to_owned(),
            }),
        );

        assert_eq!(
            assemble(
                &[
                    AssemblyFragment::forward(&left),
                    AssemblyFragment::forward(&right),
                ],
                &AssemblyOptions {
                    min_overlap: 10,
                    max_overlap: 5,
                    ..Default::default()
                },
            ),
            Err(AssemblyError::InvalidOptions {
                message: tr!(
                    "the maximum overlap cannot be smaller than the minimum",
                    "el solapamiento máximo no puede ser menor que el mínimo"
                )
                .to_owned(),
            }),
        );

        let empty = dna("Empty", "");
        assert_eq!(
            assemble(
                &[
                    AssemblyFragment::forward(&empty),
                    AssemblyFragment::forward(&right),
                ],
                &AssemblyOptions {
                    min_overlap: 1,
                    max_overlap: 8,
                    ..Default::default()
                },
            ),
            Err(AssemblyError::EmptyFragment { index: 0 }),
        );

        let mut rna = dna("RNA", "AAAACCCC");
        rna.kind = SeqKind::Rna;
        assert_eq!(
            assemble(
                &[
                    AssemblyFragment::forward(&rna),
                    AssemblyFragment::forward(&right),
                ],
                &AssemblyOptions {
                    min_overlap: 1,
                    max_overlap: 8,
                    ..Default::default()
                },
            ),
            Err(AssemblyError::NotDna { index: 0 }),
        );

        let mut circular = dna("Circular", "AAAACCCC");
        circular.topology = Topology::Circular;
        assert_eq!(
            assemble(
                &[
                    AssemblyFragment::forward(&circular),
                    AssemblyFragment::forward(&right),
                ],
                &AssemblyOptions {
                    min_overlap: 1,
                    max_overlap: 8,
                    ..Default::default()
                },
            ),
            Err(AssemblyError::NotLinear { index: 0 }),
        );

        let non_ascii = dna("Non-ASCII", "AAAAéCCC");
        assert_eq!(
            assemble(
                &[
                    AssemblyFragment::forward(&non_ascii),
                    AssemblyFragment::forward(&right),
                ],
                &AssemblyOptions {
                    min_overlap: 1,
                    max_overlap: 8,
                    ..Default::default()
                },
            ),
            Err(AssemblyError::NonAsciiFragment { index: 0 }),
        );
    }

    #[test]
    fn assembly_keeps_insertion_features() {
        let mut sequence = dna("s", "AAAACCCCGG");
        sequence
            .features
            .push(feature("ins", 3, 3, Strand::Forward));

        let mapped = mapped_features(&sequence, Orientation::Reverse, 5);

        assert_eq!(mapped[0].ranges, crate::model::single_range(12..12));
    }

    #[test]
    fn reverse_mapping_keeps_multirange_reading_order() {
        let mut sequence = dna("s", &"A".repeat(20));
        let mut multi = feature("multi", 0, 3, Strand::Forward);
        multi.ranges.push(10..13);
        sequence.features.push(multi);

        let mapped = mapped_features(&sequence, Orientation::Reverse, 0);

        assert_eq!(mapped[0].ranges, vec![7..10, 17..20]);
        assert_eq!(mapped[0].strand, Strand::Reverse);
    }

    #[test]
    fn assembly_drops_features_left_with_only_insertions() {
        let mut sequence = dna("s", "AAAACCCCGG");
        let mut lost = feature("lost", 3, 3, Strand::Forward);
        lost.ranges.push(8..20);
        sequence.features.push(lost);

        assert!(mapped_features(&sequence, Orientation::Forward, 0).is_empty());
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
            ..Default::default()
        };

        let assembly = assemble(&fragments, &options).expect("assembly");

        let sources = [Some(std::path::PathBuf::from("/tmp/left.gb")), None];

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
        assert_eq!(data.reaction, crate::analysis::tm::TmParams::default());
        assert!(data.sequence.description.contains("2 fragments"));
    }
}
