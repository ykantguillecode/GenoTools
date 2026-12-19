//! Diseño inicial de parejas de primers que flanquean un objetivo.
//!
//! Las coordenadas son base 0, con extremo final exclusivo.
//! Los productos de esta versión no cruzan el origen.
//!
//! El score es una heurística de ordenación, no una probabilidad
//! de éxito experimental.

use crate::analysis::iupac::is_acgt;
use std::ops::Range;

use serde::{Deserialize, Serialize};

use crate::analysis::iupac::revcomp;
use crate::analysis::tm::{self, TmParams};
use crate::model::{SeqKind, Sequence};

const MAX_PAIR_COMPARISONS: usize = 2_000_000;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct DesignOptions {
    pub min_len: usize,
    pub max_len: usize,
    pub preferred_len: usize,

    pub min_tm: f64,
    pub max_tm: f64,
    pub preferred_tm: f64,
    pub max_tm_difference: f64,

    pub min_gc: f64,
    pub max_gc: f64,

    pub min_product: usize,
    pub max_product: usize,

    /// Bases examinadas a cada lado de la región objetivo.
    pub flank: usize,

    /// Máximo de parejas devueltas.
    pub max_results: usize,
}

impl Default for DesignOptions {
    fn default() -> Self {
        Self {
            min_len: 18,
            max_len: 26,
            preferred_len: 22,

            min_tm: 55.0,
            max_tm: 65.0,
            preferred_tm: 60.0,
            max_tm_difference: 2.0,

            min_gc: 30.0,
            max_gc: 70.0,

            min_product: 100,
            max_product: 1000,

            flank: 100,
            max_results: 20,
        }
    }
}

impl DesignOptions {
    /// Comprueba que los límites de longitud, Tm, GC, producto y resultados sean coherentes.
    pub(crate) fn check(&self) -> Result<(), String> {
        if self.min_len < 2
            || self.min_len > self.max_len
            || self.max_len > 100
            || self.preferred_len < self.min_len
            || self.preferred_len > self.max_len
        {
            return Err(tr!(
                "Check the minimum, optimal and maximum lengths.",
                "Revisa las longitudes mínima, preferida y máxima."
            )
            .to_owned());
        }

        let temperatures = [
            self.min_tm,
            self.max_tm,
            self.preferred_tm,
            self.max_tm_difference,
        ];

        if temperatures.iter().any(|v| !v.is_finite())
            || self.min_tm > self.max_tm
            || self.preferred_tm < self.min_tm
            || self.preferred_tm > self.max_tm
            || self.max_tm_difference < 0.0
        {
            return Err(tr!("Check the Tm limits.", "Revisa los límites de Tm.").to_owned());
        }

        if !self.min_gc.is_finite()
            || !self.max_gc.is_finite()
            || self.min_gc < 0.0
            || self.max_gc > 100.0
            || self.min_gc > self.max_gc
        {
            return Err(tr!("Check the GC limits.", "Revisa los límites de GC.").to_owned());
        }

        if self.min_product == 0 || self.min_product > self.max_product {
            return Err(tr!(
                "Check the minimum and maximum product size.",
                "Revisa el tamaño mínimo y máximo del producto."
            )
            .to_owned());
        }

        if self.flank == 0 || self.max_results == 0 || self.max_results > 100 {
            return Err(tr!(
                "The flank must be positive and the number of results between 1 and 100.",
                "El flanco debe ser positivo y los resultados deben estar entre 1 y 100."
            )
            .to_owned());
        }

        Ok(())
    }

    pub(crate) fn penalty(&self, tm: f64, len: usize) -> f64 {
        (tm - self.preferred_tm).abs() + 0.1 * len.abs_diff(self.preferred_len) as f64
    }
}

#[derive(Clone, Debug)]
pub struct Candidate {
    /// Secuencia del oligo en orientación 5′→3′.
    pub sequence: String,

    /// Intervalo ocupado sobre la referencia.
    pub range: Range<usize>,

    pub tm: f64,
    pub gc: f64,

    /// Penalización individual usada al ordenar parejas.
    pub penalty: f64,
}

#[derive(Clone, Debug)]
pub struct PrimerPair {
    pub forward: Candidate,
    pub reverse: Candidate,

    /// Producto completo, incluyendo los dos primers.
    pub product: Range<usize>,

    pub tm_difference: f64,

    /// Menor es mejor dentro de esta heurística.
    pub score: f64,
}

impl PrimerPair {
    pub fn product_len(&self) -> usize {
        self.product.end - self.product.start
    }
}

#[derive(Clone, Debug)]
pub struct DesignReport {
    pub pairs: Vec<PrimerPair>,
    pub forward_candidates: usize,
    pub reverse_candidates: usize,
    pub evaluated_pairs: usize,
}

pub fn design_pairs(
    seq: &Sequence,
    target: Range<usize>,
    reaction: &TmParams,
    options: &DesignOptions,
) -> Result<DesignReport, String> {
    validate(seq, &target, reaction, options)?;

    let left_start = target.start.saturating_sub(options.flank);

    let right_end = target.end.saturating_add(options.flank).min(seq.len());

    let forward = candidates(seq, left_start..target.start, false, reaction, options);

    let reverse = candidates(seq, target.end..right_end, true, reaction, options);

    let comparisons = forward
        .len()
        .checked_mul(reverse.len())
        .ok_or_else(|| tr!("Too many candidates.", "Demasiados candidatos.").to_owned())?;

    if comparisons > MAX_PAIR_COMPARISONS {
        return Err(trf!(
            "The search would produce {} combinations. Reduce the flank or narrow the length, Tm or GC filters.",
            "La búsqueda produciría {} combinaciones. Reduce el flanco o estrecha los filtros de longitud, Tm o GC.",
            comparisons,
        ));
    }

    let mut pairs = Vec::new();

    let preferred_product = options.min_product as f64 / 2.0 + options.max_product as f64 / 2.0;

    for f in &forward {
        for r in &reverse {
            let product_len = r.range.end - f.range.start;

            if product_len < options.min_product || product_len > options.max_product {
                continue;
            }

            let tm_difference = (f.tm - r.tm).abs();

            if tm_difference > options.max_tm_difference {
                continue;
            }

            let score = f.penalty
                + r.penalty
                + 2.0 * tm_difference
                + 0.002 * (product_len as f64 - preferred_product).abs();

            pairs.push(PrimerPair {
                forward: f.clone(),
                reverse: r.clone(),
                product: f.range.start..r.range.end,
                tm_difference,
                score,
            });

            // Conserva los mejores resultados sin almacenar todas
            // las parejas aceptables.
            if pairs.len() >= options.max_results * 2 {
                sort_pairs(&mut pairs);
                pairs.truncate(options.max_results);
            }
        }
    }

    sort_pairs(&mut pairs);
    pairs.truncate(options.max_results);

    Ok(DesignReport {
        pairs,
        forward_candidates: forward.len(),
        reverse_candidates: reverse.len(),
        evaluated_pairs: comparisons,
    })
}

pub(crate) fn candidates(
    seq: &Sequence,
    region: Range<usize>,
    reverse: bool,
    reaction: &TmParams,
    options: &DesignOptions,
) -> Vec<Candidate> {
    let mut found = Vec::new();

    for start in region.start..region.end {
        for len in options.min_len..=options.max_len {
            if len > region.end - start {
                break;
            }
            found.extend(candidate_at(
                seq,
                start..start + len,
                reverse,
                reaction,
                options,
            ));
        }
    }

    found
}

/// Candidatos pegados al extremo de la secuencia: el inicio (directos) o el final (inversos).
/// Mismo resultado y orden que `candidates` filtrado por extremo, sin evaluar el resto.
pub(crate) fn candidates_anchored(
    seq: &Sequence,
    reverse: bool,
    reaction: &TmParams,
    options: &DesignOptions,
) -> Vec<Candidate> {
    let n = seq.len();
    let longest = options.max_len.min(n);
    // Directos: len creciente; inversos: start creciente, es decir len decreciente.
    let lens: Box<dyn Iterator<Item = usize>> = if reverse {
        Box::new((options.min_len..=longest).rev())
    } else {
        Box::new(options.min_len..=longest)
    };
    lens.filter_map(|len| {
        let range = if reverse { n - len..n } else { 0..len };
        candidate_at(seq, range, reverse, reaction, options)
    })
    .collect()
}

fn candidate_at(
    seq: &Sequence,
    range: Range<usize>,
    reverse: bool,
    reaction: &TmParams,
    options: &DesignOptions,
) -> Option<Candidate> {
    let fragment = &seq.residues[range.clone()];
    let sequence = if reverse {
        revcomp(&fragment.to_ascii_uppercase())
    } else {
        fragment.to_ascii_uppercase()
    };

    // Las regiones ambiguas no producen candidatos.
    if !is_acgt(&sequence) {
        return None;
    }

    let thermo = tm::thermo(&sequence, reaction)?;

    if !thermo.tm.is_finite()
        || !thermo.gc.is_finite()
        || thermo.tm < options.min_tm
        || thermo.tm > options.max_tm
        || thermo.gc < options.min_gc
        || thermo.gc > options.max_gc
    {
        return None;
    }

    let penalty = options.penalty(thermo.tm, range.len());

    Some(Candidate {
        sequence,
        range,
        tm: thermo.tm,
        gc: thermo.gc,
        penalty,
    })
}

fn sort_pairs(pairs: &mut [PrimerPair]) {
    pairs.sort_by(|a, b| {
        a.score
            .total_cmp(&b.score)
            .then_with(|| a.product.start.cmp(&b.product.start))
            .then_with(|| a.product.end.cmp(&b.product.end))
            .then_with(|| a.forward.range.end.cmp(&b.forward.range.end))
            .then_with(|| a.reverse.range.start.cmp(&b.reverse.range.start))
    });
}

fn validate(
    seq: &Sequence,
    target: &Range<usize>,
    reaction: &TmParams,
    options: &DesignOptions,
) -> Result<(), String> {
    if seq.kind != SeqKind::Dna {
        return Err(tr!(
            "Primer design is available for DNA.",
            "El diseño está disponible para ADN."
        )
        .to_owned());
    }

    if !seq.residues.is_ascii() {
        return Err(tr!(
            "The reference contains non-ASCII characters.",
            "La referencia contiene caracteres no ASCII."
        )
        .to_owned());
    }

    if target.start >= target.end || target.end > seq.len() {
        return Err(tr!(
            "Select a valid target region.",
            "Selecciona una región objetivo válida."
        )
        .to_owned());
    }

    options.check()?;

    let concentrations = [
        reaction.oligo_nm,
        reaction.mono_mm,
        reaction.mg_mm,
        reaction.dntp_mm,
    ];

    if concentrations.iter().any(|v| !v.is_finite())
        || reaction.oligo_nm <= 0.0
        || reaction.mono_mm < 0.0
        || reaction.mg_mm < 0.0
        || reaction.dntp_mm < 0.0
        || (reaction.mono_mm == 0.0 && reaction.mg_mm <= reaction.dntp_mm)
    {
        return Err(tr!(
            "Tm cannot be calculated with these reaction conditions.",
            "Las condiciones de reacción no permiten calcular la Tm."
        )
        .to_owned());
    }

    let available_left = target.start.min(options.flank);

    let available_right = (seq.len() - target.end).min(options.flank);

    if available_left < options.min_len || available_right < options.min_len {
        return Err(tr!("There are not enough bases on both sides of the target. Primers are placed outside the selection and this version does not cross the origin.", "No hay suficientes bases a ambos lados del objetivo. Los primers se colocan fuera de la selección y esta versión no cruza el origen.")
            .to_owned());
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn template() -> Sequence {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.residues = "ACGTTGCA".repeat(20);
        seq
    }

    fn permissive_options() -> DesignOptions {
        DesignOptions {
            min_len: 4,
            max_len: 6,
            preferred_len: 5,
            min_tm: -200.0,
            max_tm: 200.0,
            preferred_tm: 0.0,
            max_tm_difference: 200.0,
            min_gc: 0.0,
            max_gc: 100.0,
            min_product: 20,
            max_product: 50,
            flank: 15,
            max_results: 10,
        }
    }

    #[test]
    fn pairs_flank_target_and_preserve_orientation() {
        let seq = template();

        let report =
            design_pairs(&seq, 40..50, &TmParams::default(), &permissive_options()).unwrap();

        assert!(!report.pairs.is_empty());

        for pair in report.pairs {
            assert!(pair.forward.range.end <= 40);
            assert!(pair.reverse.range.start >= 50);

            assert_eq!(
                pair.forward.sequence,
                seq.residues[pair.forward.range.clone()],
            );

            assert_eq!(
                pair.reverse.sequence,
                revcomp(&seq.residues[pair.reverse.range.clone()]),
            );

            assert_eq!(
                pair.product_len(),
                pair.reverse.range.end - pair.forward.range.start,
            );
        }
    }

    #[test]
    fn results_are_sorted_and_limited() {
        let report = design_pairs(
            &template(),
            40..50,
            &TmParams::default(),
            &permissive_options(),
        )
        .unwrap();

        assert!(report.pairs.len() <= 10);

        assert!(
            report
                .pairs
                .windows(2)
                .all(|pair| { pair[0].score <= pair[1].score })
        );
    }

    #[test]
    fn target_at_reference_edge_is_rejected() {
        assert!(
            design_pairs(
                &template(),
                0..20,
                &TmParams::default(),
                &permissive_options(),
            )
            .is_err()
        );
    }

    #[test]
    fn invalid_ranges_are_rejected() {
        let mut options = permissive_options();
        options.min_len = 10;
        options.max_len = 5;

        assert!(design_pairs(&template(), 40..50, &TmParams::default(), &options,).is_err());
    }

    #[test]
    fn non_finite_reaction_is_rejected() {
        let reaction = TmParams {
            oligo_nm: f64::NAN,
            ..TmParams::default()
        };

        assert!(design_pairs(&template(), 40..50, &reaction, &permissive_options(),).is_err());
    }

    #[test]
    fn anchored_candidates_match_the_filtered_enumeration() {
        let mut state = 7;
        let seq = crate::analysis::fixtures::dna(
            "x",
            &crate::analysis::fixtures::random_dna(&mut state, 60),
            false,
        );
        let (reaction, options) = (TmParams::default(), DesignOptions::default());
        let n = seq.len();
        let window = options.max_len.min(n);
        for reverse in [false, true] {
            let region = if reverse { n - window..n } else { 0..window };
            let expected: Vec<_> = candidates(&seq, region, reverse, &reaction, &options)
                .into_iter()
                .filter(|c| {
                    if reverse {
                        c.range.end == n
                    } else {
                        c.range.start == 0
                    }
                })
                .collect();
            let got = candidates_anchored(&seq, reverse, &reaction, &options);
            assert!(!got.is_empty());
            assert_eq!(got.len(), expected.len());
            for (g, e) in got.iter().zip(&expected) {
                assert_eq!((&g.sequence, &g.range), (&e.sequence, &e.range));
                assert_eq!(g.penalty, e.penalty);
            }
        }
    }

    #[test]
    fn ambiguous_flanks_do_not_generate_candidates() {
        let mut seq = template();
        seq.residues.replace_range(25..40, &"N".repeat(15));

        let report =
            design_pairs(&seq, 40..50, &TmParams::default(), &permissive_options()).unwrap();

        assert_eq!(report.forward_candidates, 0);
        assert!(report.pairs.is_empty());
    }

    #[test]
    fn product_size_constraints_are_respected() {
        let mut options = permissive_options();
        options.min_product = 25;
        options.max_product = 30;

        let report = design_pairs(&template(), 40..50, &TmParams::default(), &options).unwrap();

        assert!(!report.pairs.is_empty());

        assert!(
            report
                .pairs
                .iter()
                .all(|pair| { (25..=30).contains(&pair.product_len()) })
        );
    }
}
