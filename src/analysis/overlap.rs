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
//! Coordenadas base 0; los intervalos son semiabiertos `[start, end)`.

use serde::{Deserialize, Serialize};

use crate::analysis::iupac::revcomp;
use crate::model::{Feature, SeqKind, Sequence, Strand, Topology};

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
            Self::Forward => "Forward",
            Self::Reverse => "Reverse",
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
    pub fn forward(sequence: &'a Sequence) -> Self {
        Self {
            sequence,
            orientation: Orientation::Forward,
        }
    }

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
}

impl std::fmt::Display for AssemblyError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::TooFewFragments => {
                write!(
                    formatter,
                    "se necesitan al menos dos fragmentos para ensamblar"
                )
            }

            Self::NotDna { index } => {
                write!(formatter, "el fragmento {} no es ADN", index + 1)
            }

            Self::NotLinear { index } => write!(
                formatter,
                "el fragmento {} es circular; el ensamblaje por solapamiento requiere fragmentos lineales",
                index + 1,
            ),

            Self::EmptyFragment { index } => {
                write!(formatter, "el fragmento {} está vacío", index + 1)
            }

            Self::NonAsciiFragment { index } => write!(
                formatter,
                "el fragmento {} contiene caracteres no ASCII",
                index + 1,
            ),

            Self::InvalidOptions { message } => {
                write!(formatter, "opciones de ensamblaje no válidas: {message}")
            }

            Self::NoOverlap { left, right, min } => write!(
                formatter,
                "no hay un solapamiento de al menos {min} base(s) entre los fragmentos {} y {}",
                left + 1,
                right + 1,
            ),

            Self::FragmentConsumed { index, overlap_len } => write!(
                formatter,
                "el solapamiento de {overlap_len} base(s) consume por completo el fragmento {}",
                index + 1,
            ),
        }
    }
}

impl std::error::Error for AssemblyError {}

// ---------- Resultado ----------

/// Unión entre dos fragmentos consecutivos.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Junction {
    pub left: usize,

    pub right: usize,

    pub overlap_len: usize,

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

    /// Inicio del fragmento en el producto, incluyendo el solapamiento.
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

    pub fn is_empty(&self) -> bool {
        self.residues.is_empty()
    }
}

// ---------- Ensamblaje ----------

pub fn assemble(
    fragments: &[AssemblyFragment<'_>],
    options: &AssemblyOptions,
) -> Result<Assembly, AssemblyError> {
    validate_options(options)?;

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
            message: "el solapamiento mínimo debe ser al menos 1 base".to_owned(),
        });
    }

    if options.max_overlap < options.min_overlap {
        return Err(AssemblyError::InvalidOptions {
            message: "el solapamiento máximo no puede ser menor que el mínimo".to_owned(),
        });
    }

    Ok(())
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
                if range.start >= range.end || range.end > length {
                    continue;
                }

                let (start, end) = match orientation {
                    Orientation::Forward => (range.start, range.end),
                    Orientation::Reverse => (length - range.end, length - range.start),
                };

                ranges.push((offset + start)..(offset + end));
            }

            if ranges.is_empty() {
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
            ranges: vec![start..end],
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
        assert_eq!(assembly.features[0].ranges, vec![0..4]);
        assert_eq!(assembly.features[1].ranges, vec![8..12]);
        assert_eq!(assembly.features[2].ranges, vec![16..20]);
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
        assert_eq!(assembly.features[0].ranges, vec![16..20]);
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
                message: "el solapamiento mínimo debe ser al menos 1 base".to_owned(),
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
                message: "el solapamiento máximo no puede ser menor que el mínimo".to_owned(),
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
}
