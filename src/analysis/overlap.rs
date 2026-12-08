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

use serde::{Deserialize, Serialize};

use crate::analysis::iupac::revcomp;
use crate::model::primer::Primer;
use crate::model::provenance::OverlapProvenance;
use crate::model::{
    DocumentData, Feature, Provenance, SeqKind, Sequence, Strand, Topology, keeps_feature,
};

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
    #[cfg(test)]
    pub fn forward(sequence: &'a Sequence) -> Self {
        Self {
            sequence,
            orientation: Orientation::Forward,
        }
    }

    #[cfg(test)]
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
}

impl Default for AssemblyOptions {
    fn default() -> Self {
        Self {
            min_overlap: DEFAULT_MIN_OVERLAP,
            max_overlap: DEFAULT_MAX_OVERLAP,
        }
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
}

impl Assembly {
    pub fn len(&self) -> usize {
        self.residues.len()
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

    Ok(Assembly {
        residues,
        features,
        junctions,
        placements,
    })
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

        if !overlap
            .bytes()
            .all(|base| matches!(base.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
        {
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

            Some(Feature {
                name: feature.name.clone(),
                kind: feature.kind.clone(),
                strand: match orientation {
                    Orientation::Forward => feature.strand,
                    Orientation::Reverse => flip_strand(feature.strand),
                },
                ranges,
                qualifiers: feature.qualifiers.clone(),
            })
        })
        .collect()
}

fn flip_strand(strand: Strand) -> Strand {
    match strand {
        Strand::Forward => Strand::Reverse,
        Strand::Reverse => Strand::Forward,
    }
}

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

        description: trf!(
            "Overlap assembly of {fragment_count} fragments",
            "Ensamblaje por solapamiento de {fragment_count} fragmentos"
        ),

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
    use super::*;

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
