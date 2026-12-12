//! Primers externos e internos para ensamblajes por solapamiento.
//!
//! Los primers externos se validan contra los extremos del producto final.
//! Los internos se diseñan como primers quiméricos: la región 3′ se une al
//! fragmento y la cola 5′ introduce el solapamiento con el fragmento vecino.

use crate::analysis::anneal::{self, BindingSite, MatchOptions};
use crate::analysis::iupac::revcomp;
use crate::analysis::overlap::{Assembly, AssemblyFragment, JunctionKind, Orientation};
use crate::analysis::primer_design::DesignOptions;
use crate::analysis::tm::{self, TmParams};
use crate::model::primer::Primer;
use crate::model::{SeqKind, Sequence, Strand, Topology};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExternalPrimerSites {
    pub forward: BindingSite,

    pub reverse: BindingSite,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ExternalPrimerError {
    EmptyProduct,

    PrimerTooShort {
        side: &'static str,
        binding_len: usize,
    },

    InvalidPrimer {
        side: &'static str,
    },

    ForwardNotAtStart,

    ReverseNotAtEnd,

    OverlappingSites,
}

impl std::fmt::Display for ExternalPrimerError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::EmptyProduct => write!(
                formatter,
                "{}",
                trf!("the product is empty", "el producto está vacío")
            ),

            Self::PrimerTooShort { side, binding_len } => write!(
                formatter,
                "{}",
                trn!(
                    *binding_len,
                    "the {side} primer has a binding region of {binding_len} base; at least 2 are required",
                    "the {side} primer has a binding region of {binding_len} bases; at least 2 are required",
                    "el primer {side} tiene una región de unión de {binding_len} base; se requieren al menos 2",
                    "el primer {side} tiene una región de unión de {binding_len} bases; se requieren al menos 2"
                )
            ),

            Self::InvalidPrimer { side } => write!(
                formatter,
                "{}",
                trf!(
                    "the {side} primer may only contain A, C, G and T in the binding region",
                    "el primer {side} solo puede contener A, C, G y T en la región de unión"
                )
            ),

            Self::ForwardNotAtStart => write!(
                formatter,
                "{}",
                trf!(
                    "the forward primer does not match the start of the product exactly",
                    "el primer directo no coincide exactamente con el inicio del producto"
                )
            ),

            Self::ReverseNotAtEnd => write!(
                formatter,
                "{}",
                trf!(
                    "the reverse primer does not match the end of the product exactly",
                    "el primer inverso no coincide exactamente con el final del producto"
                )
            ),

            Self::OverlappingSites => write!(
                formatter,
                "{}",
                trf!(
                    "the external primer sites overlap in the product",
                    "los sitios de los primers externos se solapan en el producto"
                )
            ),
        }
    }
}

impl std::error::Error for ExternalPrimerError {}

/// Comprueba que los primers flanquean el producto final.
///
/// La cola 5′ no forma parte de la comparación: se busca únicamente la
/// región de unión. El forward debe empezar en la base 0 y el reverse debe
/// terminar en la última base del producto.
pub fn validate_external_primers(
    product: &str,
    forward: &Primer,
    reverse: &Primer,
) -> Result<ExternalPrimerSites, ExternalPrimerError> {
    if product.is_empty() {
        return Err(ExternalPrimerError::EmptyProduct);
    }

    let forward_binding = forward.binding_region();
    let reverse_binding = reverse.binding_region();

    if forward_binding.len() < 2 {
        return Err(ExternalPrimerError::PrimerTooShort {
            side: "forward",
            binding_len: forward_binding.len(),
        });
    }

    if reverse_binding.len() < 2 {
        return Err(ExternalPrimerError::PrimerTooShort {
            side: "reverse",
            binding_len: reverse_binding.len(),
        });
    }

    if !valid_binding(forward_binding) {
        return Err(ExternalPrimerError::InvalidPrimer { side: "forward" });
    }

    if !valid_binding(reverse_binding) {
        return Err(ExternalPrimerError::InvalidPrimer { side: "reverse" });
    }

    let mut sequence = Sequence::new_empty(SeqKind::Dna);

    sequence.residues = product.to_owned();
    sequence.topology = Topology::Linear;

    let options = MatchOptions {
        max_mismatches: 0,
        three_prime_window: 0,
        max_three_prime_mismatches: Some(0),
    };

    let forward_site = anneal::find_matches(&sequence, forward_binding, &options)
        .into_iter()
        .find(|hit| hit.is_exact() && hit.site.direction == Strand::Forward && hit.site.start == 0)
        .map(|hit| hit.site)
        .ok_or(ExternalPrimerError::ForwardNotAtStart)?;

    let product_len = product.len();

    let reverse_site = anneal::find_matches(&sequence, reverse_binding, &options)
        .into_iter()
        .find(|hit| {
            hit.is_exact()
                && hit.site.direction == Strand::Reverse
                && hit.site.start + hit.site.len == product_len
        })
        .map(|hit| hit.site)
        .ok_or(ExternalPrimerError::ReverseNotAtEnd)?;

    if forward_site.start + forward_site.len > reverse_site.start {
        return Err(ExternalPrimerError::OverlappingSites);
    }

    Ok(ExternalPrimerSites {
        forward: forward_site,
        reverse: reverse_site,
    })
}

fn valid_binding(binding: &str) -> bool {
    binding
        .bytes()
        .all(|base| matches!(base.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InternalSide {
    Forward,

    Reverse,
}

impl InternalSide {
    pub fn label(self) -> &'static str {
        match self {
            Self::Forward => tr!("Forward", "Directo"),
            Self::Reverse => tr!("Reverse", "Inverso"),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct InternalPrimer {
    pub junction: usize,

    pub fragment_index: usize,

    pub side: InternalSide,

    pub primer: Primer,

    /// Inicio de la región de unión en el fragmento orientado, base 0.
    pub binding_start: usize,

    pub binding_len: usize,

    pub tm: f64,

    pub gc: f64,

    pub overlap: String,
}

/// Diseña el mejor candidato interno para cada lado de cada unión.
///
/// En una unión detectada, el forward empieza justo después del
/// solapamiento y el reverse termina justo antes; ambos llevan el
/// solapamiento como cola 5′. En una unión diseñada, el derecho no
/// contiene el solapamiento: solo se diseña su forward, que empieza en la
/// posición 0 y lleva el solapamiento como cola. El reverse del izquierdo
/// sería redundante porque su extremo ya contiene el solapamiento.
pub fn design_internal_primers(
    fragments: &[AssemblyFragment<'_>],
    assembly: &Assembly,
    reaction: &TmParams,
    options: &DesignOptions,
) -> Result<Vec<InternalPrimer>, String> {
    if fragments.len() < 2 {
        return Err(tr!(
            "At least two fragments are needed.",
            "Se necesitan al menos dos fragmentos."
        )
        .to_owned());
    }

    if assembly.junctions.len() + 1 != fragments.len() + usize::from(assembly.circular)
        || assembly.placements.len() != fragments.len()
    {
        return Err(tr!(
            "The assembly does not match the fragments.",
            "El ensamblaje no coincide con los fragmentos."
        )
        .to_owned());
    }

    validate_design_options(options)?;

    let mut primers = Vec::new();

    for (junction_index, junction) in assembly.junctions.iter().enumerate() {
        // shortcut: the closing junction gets no designed primers; upgrade if users ask for closing-junction primer design.
        if assembly.circular && junction.right == 0 {
            continue;
        }

        let left_index = junction.left;
        let right_index = junction.right;

        let left = oriented_residues(fragments.get(left_index).ok_or_else(|| {
            tr!(
                "The left fragment of a junction is missing.",
                "Falta el fragmento izquierdo de una unión."
            )
            .to_owned()
        })?);

        let right = oriented_residues(fragments.get(right_index).ok_or_else(|| {
            tr!(
                "The right fragment of a junction is missing.",
                "Falta el fragmento derecho de una unión."
            )
            .to_owned()
        })?);

        let overlap = assembly
            .residues
            .get(junction.product_start..junction.product_end)
            .ok_or_else(|| {
                tr!(
                    "The junction has no valid coordinates in the product.",
                    "La unión no tiene coordenadas válidas en el producto."
                )
                .to_owned()
            })?;

        if overlap.is_empty() {
            return Err(tr!(
                "A junction has an empty overlap.",
                "Una unión tiene un solapamiento vacío."
            )
            .to_owned());
        }

        let left_name = &fragments[left_index].sequence.name;
        let right_name = &fragments[right_index].sequence.name;

        let forward_binding = if junction.kind == JunctionKind::Designed {
            best_forward_binding(&right, 0, reaction, options).ok_or_else(|| {
                trf!(
                    "There is no valid internal forward primer for fragment {}.",
                    "No hay un primer directo interno válido para el fragmento {}.",
                    right_index + 1,
                )
            })?
        } else {
            let left_end = left.len().checked_sub(overlap.len()).ok_or_else(|| {
                tr!(
                    "The overlap consumes the left fragment.",
                    "El solapamiento consume el fragmento izquierdo."
                )
                .to_owned()
            })?;

            if left_end == 0 {
                return Err(tr!(
                    "The overlap consumes the left fragment.",
                    "El solapamiento consume el fragmento izquierdo."
                )
                .to_owned());
            }

            if right.len() <= overlap.len() {
                return Err(tr!(
                    "The overlap consumes the right fragment.",
                    "El solapamiento consume el fragmento derecho."
                )
                .to_owned());
            }

            let reverse_binding = best_reverse_binding(&left, left_end, reaction, options)
                .ok_or_else(|| {
                    trf!(
                        "There is no valid internal reverse primer for fragment {}.",
                        "No hay un primer inverso interno válido para el fragmento {}.",
                        left_index + 1,
                    )
                })?;

            primers.push(InternalPrimer {
                junction: junction_index,
                fragment_index: left_index,
                side: InternalSide::Reverse,
                primer: Primer {
                    name: format!("{left_name}_R_j{}", junction_index + 1),
                    sequence: format!("{}{}", revcomp(overlap), revcomp(&reverse_binding.binding),),
                    tail_len: overlap.len(),
                    color: None,
                },
                binding_start: reverse_binding.start,
                binding_len: reverse_binding.binding.len(),
                tm: reverse_binding.tm,
                gc: reverse_binding.gc,
                overlap: overlap.to_owned(),
            });

            best_forward_binding(&right, overlap.len(), reaction, options).ok_or_else(|| {
                trf!(
                    "There is no valid internal forward primer for fragment {}.",
                    "No hay un primer directo interno válido para el fragmento {}.",
                    right_index + 1,
                )
            })?
        };

        primers.push(InternalPrimer {
            junction: junction_index,
            fragment_index: right_index,
            side: InternalSide::Forward,
            primer: Primer {
                name: format!("{right_name}_F_j{}", junction_index + 1),
                sequence: format!("{}{}", overlap, forward_binding.binding),
                tail_len: overlap.len(),
                color: None,
            },
            binding_start: forward_binding.start,
            binding_len: forward_binding.binding.len(),
            tm: forward_binding.tm,
            gc: forward_binding.gc,
            overlap: overlap.to_owned(),
        });
    }

    Ok(primers)
}

struct BindingCandidate {
    binding: String,

    start: usize,

    tm: f64,

    gc: f64,

    penalty: f64,
}

fn best_forward_binding(
    sequence: &str,
    start: usize,
    reaction: &TmParams,
    options: &DesignOptions,
) -> Option<BindingCandidate> {
    let mut best = None;

    for len in options.min_len..=options.max_len {
        let end = start.checked_add(len)?;

        if end > sequence.len() {
            break;
        }

        let binding = &sequence[start..end];

        let Some(candidate) = binding_candidate(binding, start, reaction, options) else {
            continue;
        };

        replace_if_better(&mut best, candidate);
    }

    best
}

fn best_reverse_binding(
    sequence: &str,
    end: usize,
    reaction: &TmParams,
    options: &DesignOptions,
) -> Option<BindingCandidate> {
    let mut best = None;

    for len in options.min_len..=options.max_len {
        let Some(start) = end.checked_sub(len) else {
            break;
        };

        let binding = &sequence[start..end];

        let Some(candidate) = binding_candidate(binding, start, reaction, options) else {
            continue;
        };

        replace_if_better(&mut best, candidate);
    }

    best
}

fn binding_candidate(
    binding: &str,
    start: usize,
    reaction: &TmParams,
    options: &DesignOptions,
) -> Option<BindingCandidate> {
    if !valid_binding(binding) {
        return None;
    }

    let thermo = tm::thermo(binding, reaction)?;

    if thermo.tm < options.min_tm
        || thermo.tm > options.max_tm
        || thermo.gc < options.min_gc
        || thermo.gc > options.max_gc
    {
        return None;
    }

    let penalty = options.penalty(thermo.tm, binding.len());

    Some(BindingCandidate {
        binding: binding.to_owned(),
        start,
        tm: thermo.tm,
        gc: thermo.gc,
        penalty,
    })
}

fn replace_if_better(best: &mut Option<BindingCandidate>, candidate: BindingCandidate) {
    if best
        .as_ref()
        .is_none_or(|current| candidate.penalty < current.penalty)
    {
        *best = Some(candidate);
    }
}

fn oriented_residues(fragment: &AssemblyFragment<'_>) -> String {
    match fragment.orientation {
        Orientation::Forward => fragment.sequence.residues.clone(),
        Orientation::Reverse => revcomp(&fragment.sequence.residues),
    }
}

fn validate_design_options(options: &DesignOptions) -> Result<(), String> {
    if options.min_len < 2
        || options.min_len > options.max_len
        || options.max_len > 100
        || options.preferred_len < options.min_len
        || options.preferred_len > options.max_len
    {
        return Err(tr!(
            "Check the internal primer lengths.",
            "Revisa las longitudes de los primers internos."
        )
        .to_owned());
    }

    if options.min_tm > options.max_tm
        || options.preferred_tm < options.min_tm
        || options.preferred_tm > options.max_tm
        || ![options.min_tm, options.max_tm, options.preferred_tm]
            .iter()
            .all(|value| value.is_finite())
    {
        return Err(tr!(
            "Check the internal primer Tm limits.",
            "Revisa los límites de Tm de los primers internos."
        )
        .to_owned());
    }

    if options.min_gc < 0.0
        || options.max_gc > 100.0
        || options.min_gc > options.max_gc
        || ![options.min_gc, options.max_gc]
            .iter()
            .all(|value| value.is_finite())
    {
        return Err(tr!(
            "Check the internal primer GC limits.",
            "Revisa los límites de GC de los primers internos."
        )
        .to_owned());
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::analysis::overlap::{self, AssemblyOptions};

    fn dna(name: &str, residues: &str) -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = name.to_owned();
        sequence.residues = residues.to_owned();

        sequence
    }

    fn primer(name: &str, sequence: &str, tail_len: usize) -> Primer {
        Primer {
            name: name.to_owned(),
            sequence: sequence.to_owned(),
            tail_len,
            color: None,
        }
    }

    fn permissive_options() -> DesignOptions {
        DesignOptions {
            min_len: 4,
            max_len: 4,
            preferred_len: 4,
            min_tm: -200.0,
            max_tm: 200.0,
            preferred_tm: 0.0,
            max_tm_difference: 200.0,
            min_gc: 0.0,
            max_gc: 100.0,
            min_product: 1,
            max_product: 10_000,
            flank: 10,
            max_results: 10,
        }
    }

    #[test]
    fn validates_forward_and_reverse_at_product_ends() {
        let forward = primer("F", "AAAACCCC", 0);
        let reverse = primer("R", "TTTTAAAA", 0);

        let sites = validate_external_primers("AAAACCCCGGGGTTTTAAAA", &forward, &reverse)
            .expect("external primers");

        assert_eq!(sites.forward.start, 0);
        assert_eq!(sites.forward.direction, Strand::Forward);
        assert_eq!(sites.reverse.start, 12);
        assert_eq!(sites.reverse.direction, Strand::Reverse);
    }

    #[test]
    fn external_validation_ignores_five_prime_tails() {
        let forward = primer("F", "GGAAAACCCC", 2);
        let reverse = primer("R", "AATTTTAAAA", 2);

        assert!(validate_external_primers("AAAACCCCGGGGTTTTAAAA", &forward, &reverse).is_ok());
    }

    #[test]
    fn rejects_primers_outside_the_expected_ends() {
        let forward = primer("F", "AAACCCCG", 0);
        let reverse = primer("R", "TTTTAAAA", 0);

        assert_eq!(
            validate_external_primers("AAAACCCCGGGGTTTTAAAA", &forward, &reverse),
            Err(ExternalPrimerError::ForwardNotAtStart),
        );

        let forward = primer("F", "AAAACCCC", 0);
        let reverse = primer("R", "TTTAAAAA", 0);

        assert_eq!(
            validate_external_primers("AAAACCCCGGGGTTTTAAAA", &forward, &reverse),
            Err(ExternalPrimerError::ReverseNotAtEnd),
        );
    }

    #[test]
    fn internal_primers_carry_the_overlap_on_the_correct_side() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");

        let fragments = [
            AssemblyFragment::forward(&left),
            AssemblyFragment::forward(&right),
        ];

        let assembly = overlap::assemble(
            &fragments,
            &AssemblyOptions {
                min_overlap: 4,
                max_overlap: 4,
                ..Default::default()
            },
        )
        .expect("assembly");

        let primers = design_internal_primers(
            &fragments,
            &assembly,
            &TmParams::default(),
            &permissive_options(),
        )
        .expect("internal primers");

        let reverse = primers
            .iter()
            .find(|primer| primer.side == InternalSide::Reverse)
            .expect("reverse primer");
        let forward = primers
            .iter()
            .find(|primer| primer.side == InternalSide::Forward)
            .expect("forward primer");

        assert_eq!(reverse.overlap, "GGGG");
        assert_eq!(reverse.primer.tail(), "CCCC");
        assert_eq!(forward.overlap, "GGGG");
        assert_eq!(forward.primer.tail(), "GGGG");
        assert_eq!(forward.primer.sequence, "GGGGTTTT");
        assert_eq!(reverse.primer.sequence, "CCCCGGGG");
    }

    #[test]
    fn internal_primers_skip_the_closing_junction() {
        let (h1, h2, h3) = ("ACGGTCAT", "TGCCATGA", "GATCCTAG");
        let a = dna("A", &format!("{h3}CATGCGAT{h1}"));
        let b = dna("B", &format!("{h1}GGTAACCT{h2}"));
        let c = dna("C", &format!("{h2}TCAGGCTA{h3}"));

        let fragments = [
            AssemblyFragment::forward(&a),
            AssemblyFragment::forward(&b),
            AssemblyFragment::forward(&c),
        ];

        let assembly = overlap::assemble(
            &fragments,
            &AssemblyOptions {
                min_overlap: 8,
                max_overlap: 8,
                circular: true,
                ..Default::default()
            },
        )
        .expect("circular assembly");

        assert_eq!(assembly.junctions.len(), 3);

        let primers = design_internal_primers(
            &fragments,
            &assembly,
            &TmParams::default(),
            &permissive_options(),
        )
        .expect("internal primers");

        assert!(!primers.is_empty());
        assert!(primers.iter().all(|primer| primer.junction < 2));
    }

    #[test]
    fn designed_junction_only_needs_the_right_forward_primer() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "TTTTAAAA");

        let fragments = [
            AssemblyFragment::forward(&left),
            AssemblyFragment::forward(&right),
        ];

        let assembly = overlap::assemble_designed(&fragments, 4).expect("designed assembly");

        let primers = design_internal_primers(
            &fragments,
            &assembly,
            &TmParams::default(),
            &permissive_options(),
        )
        .expect("internal primers");

        assert_eq!(primers.len(), 1);

        let forward = &primers[0];

        assert_eq!(forward.side, InternalSide::Forward);
        assert_eq!(forward.fragment_index, 1);
        assert_eq!(forward.binding_start, 0);
        assert_eq!(forward.primer.tail(), "GGGG");
        assert_eq!(forward.primer.sequence, "GGGGTTTT");
        assert_eq!(forward.overlap, "GGGG");
    }

    #[test]
    fn designed_junction_allows_a_right_fragment_shorter_than_the_overlap() {
        let left = dna("Left", "AAAACCCCGGGGTT");
        let right = dna("Right", "TTTT");

        let fragments = [
            AssemblyFragment::forward(&left),
            AssemblyFragment::forward(&right),
        ];

        let assembly = overlap::assemble_designed(&fragments, 6).expect("designed assembly");

        let primers = design_internal_primers(
            &fragments,
            &assembly,
            &TmParams::default(),
            &permissive_options(),
        )
        .expect("internal primers");

        assert_eq!(primers.len(), 1);
        assert_eq!(primers[0].primer.sequence, "GGGGTTTTTT");
        assert_eq!(primers[0].binding_len, 4);
    }

    #[test]
    fn designed_junctions_take_the_overlap_from_each_left_fragment() {
        let first = dna("First", "AAAACCCCGGGG");
        let second = dna("Second", "TTTTAAAA");
        let third = dna("Third", "CCCCGGGG");

        let fragments = [
            AssemblyFragment::forward(&first),
            AssemblyFragment::forward(&second),
            AssemblyFragment::forward(&third),
        ];

        let assembly = overlap::assemble_designed(&fragments, 4).expect("designed assembly");

        let primers = design_internal_primers(
            &fragments,
            &assembly,
            &TmParams::default(),
            &permissive_options(),
        )
        .expect("internal primers");

        assert_eq!(primers.len(), 2);
        assert!(
            primers
                .iter()
                .all(|primer| primer.side == InternalSide::Forward)
        );
        assert_eq!(primers[0].primer.tail(), "GGGG");
        assert_eq!(primers[0].primer.sequence, "GGGGTTTT");
        assert_eq!(primers[1].primer.tail(), "AAAA");
        assert_eq!(primers[1].primer.sequence, "AAAACCCC");
    }

    #[test]
    fn designed_junction_handles_a_reverse_right_fragment() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "CCCCAAAA");

        let fragments = [
            AssemblyFragment::forward(&left),
            AssemblyFragment::reverse(&right),
        ];

        let assembly = overlap::assemble_designed(&fragments, 4).expect("designed assembly");

        let primers = design_internal_primers(
            &fragments,
            &assembly,
            &TmParams::default(),
            &permissive_options(),
        )
        .expect("internal primers");

        assert_eq!(primers.len(), 1);
        assert_eq!(primers[0].primer.sequence, "GGGGTTTT");
        assert_eq!(primers[0].binding_start, 0);
    }

    #[test]
    fn internal_design_handles_a_reverse_fragment() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "TTTTAAAACCCC");

        let fragments = [
            AssemblyFragment::forward(&left),
            AssemblyFragment::reverse(&right),
        ];

        let assembly = overlap::assemble(
            &fragments,
            &AssemblyOptions {
                min_overlap: 4,
                max_overlap: 4,
                ..Default::default()
            },
        )
        .expect("assembly");

        let primers = design_internal_primers(
            &fragments,
            &assembly,
            &TmParams::default(),
            &permissive_options(),
        )
        .expect("internal primers");

        let forward = primers
            .iter()
            .find(|primer| primer.side == InternalSide::Forward)
            .expect("forward primer");

        assert_eq!(forward.primer.tail(), "GGGG");
        assert_eq!(forward.primer.sequence, "GGGGTTTT");
    }

    #[test]
    fn internal_design_covers_each_junction_and_fragment_side() {
        let left = dna("Left", "AAAACCCCGGGG");
        let middle = dna("Middle", "GGGGTTTTAAAA");
        let right = dna("Right", "AAAACCCC");

        let fragments = [
            AssemblyFragment::forward(&left),
            AssemblyFragment::forward(&middle),
            AssemblyFragment::forward(&right),
        ];

        let assembly = overlap::assemble(
            &fragments,
            &AssemblyOptions {
                min_overlap: 4,
                max_overlap: 4,
                ..Default::default()
            },
        )
        .expect("assembly");

        let primers = design_internal_primers(
            &fragments,
            &assembly,
            &TmParams::default(),
            &permissive_options(),
        )
        .expect("internal primers");

        assert_eq!(primers.len(), 4);
        assert_eq!(
            primers
                .iter()
                .filter(|primer| primer.side == InternalSide::Reverse)
                .count(),
            2,
        );
        assert_eq!(
            primers
                .iter()
                .filter(|primer| primer.side == InternalSide::Forward)
                .count(),
            2,
        );
        assert_eq!(primers[0].junction, 0);
        assert_eq!(primers[2].junction, 1);
        assert_eq!(primers[2].fragment_index, 1);
        assert_eq!(primers[3].fragment_index, 2);
    }

    #[test]
    fn internal_design_handles_a_reverse_left_fragment() {
        let left = dna("Left", "CCCCGGGGTTTT");
        let right = dna("Right", "GGGGTTTTAAAA");

        let fragments = [
            AssemblyFragment::reverse(&left),
            AssemblyFragment::forward(&right),
        ];

        let assembly = overlap::assemble(
            &fragments,
            &AssemblyOptions {
                min_overlap: 4,
                max_overlap: 4,
                ..Default::default()
            },
        )
        .expect("assembly");

        let primers = design_internal_primers(
            &fragments,
            &assembly,
            &TmParams::default(),
            &permissive_options(),
        )
        .expect("internal primers");

        let reverse = primers
            .iter()
            .find(|primer| primer.side == InternalSide::Reverse)
            .expect("reverse primer");

        assert_eq!(reverse.primer.tail(), "CCCC");
        assert_eq!(reverse.primer.sequence, "CCCCGGGG");
    }

    #[test]
    fn internal_design_reports_missing_candidates() {
        let left = dna("Left", "AAAACCCCGGGG");
        let right = dna("Right", "GGGGTTTTAAAA");

        let fragments = [
            AssemblyFragment::forward(&left),
            AssemblyFragment::forward(&right),
        ];

        let assembly = overlap::assemble(
            &fragments,
            &AssemblyOptions {
                min_overlap: 4,
                max_overlap: 4,
                ..Default::default()
            },
        )
        .expect("assembly");

        let mut options = permissive_options();
        options.min_tm = 200.0;
        options.max_tm = 300.0;
        options.preferred_tm = 250.0;

        assert!(
            design_internal_primers(&fragments, &assembly, &TmParams::default(), &options).is_err()
        );
    }
}
