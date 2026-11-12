//! Búsqueda de sitios de unión de primers sobre ADN.
//!
//! Forward:
//! El primer coincide con la referencia y se extiende hacia
//! coordenadas crecientes. Se une a la hebra complementaria.
//!
//! Reverse:
//! El complemento inverso del primer coincide con la referencia
//! y se extiende hacia coordenadas decrecientes.
//!
//! La búsqueda aproximada admite sustituciones, no huecos.
//! La cola 5′ debe excluirse antes de llamar a estas funciones.

use crate::analysis::iupac::revcomp;
use crate::model::{SeqKind, Sequence, Strand, Topology};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BindingSite {
    /// Inicio del sitio sobre la referencia, base 0.
    pub start: usize,

    /// Longitud del sitio.
    pub len: usize,

    /// Dirección de extensión del primer.
    pub direction: Strand,
}

impl BindingSite {
    /// Última base del sitio sobre la referencia, base 0.
    ///
    /// Requiere un sitio no vacío y una plantilla no vacía.
    pub fn last_base(&self, template_len: usize) -> usize {
        (self.start + self.len - 1) % template_len
    }

    pub fn wraps_origin(&self, template_len: usize) -> bool {
        self.start + self.len > template_len
    }
}

/// Una diferencia dentro de la región de unión.
///
/// Los índices se refieren a la región de unión, no a la
/// secuencia completa del oligo con su cola.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Mismatch {
    /// Índice base 0 dentro del primer en orientación 5′→3′.
    pub primer_index: usize,

    /// Posición base 0 sobre la referencia.
    pub reference_pos: usize,

    /// Base del primer.
    pub primer_base: char,

    /// Base de la hebra de referencia en reference_pos.
    pub reference_base: char,

    /// Base del molde físicamente enfrentada al primer.
    ///
    /// Forward: complemento de reference_base.
    /// Reverse: reference_base.
    pub template_base: char,
}

/// Opciones de búsqueda por sustituciones.
///
/// Los valores por defecto son parámetros de exploración
/// del programa, no criterios de validación experimental.
#[derive(Clone, Copy, Debug)]
pub struct MatchOptions {
    /// Máximo de diferencias en toda la región de unión.
    pub max_mismatches: usize,

    /// Número de bases terminales que constituyen la zona 3′.
    ///
    /// Se limita automáticamente a la longitud del primer.
    /// Cero desactiva esta zona.
    pub three_prime_window: usize,

    /// Límite opcional de diferencias en la zona 3′.
    ///
    /// None permite cualquier cantidad dentro del límite total.
    pub max_three_prime_mismatches: Option<usize>,
}

impl Default for MatchOptions {
    fn default() -> Self {
        Self {
            max_mismatches: 2,
            three_prime_window: 5,
            max_three_prime_mismatches: None,
        }
    }
}

/// Sitio encontrado y diferencias respecto al primer.
#[derive(Clone, Debug)]
pub struct AnnealMatch {
    pub site: BindingSite,

    /// Ordenadas por primer_index, de 5′ a 3′.
    pub mismatches: Vec<Mismatch>,

    /// Diferencias dentro de la zona 3′ configurada.
    pub three_prime_mismatches: usize,
}

impl AnnealMatch {
    pub fn is_exact(&self) -> bool {
        self.mismatches.is_empty()
    }

    pub fn mismatch_count(&self) -> usize {
        self.mismatches.len()
    }
}

/// Encuentra todas las coincidencias exactas.
///
/// Conserva la API que utiliza actualmente la interfaz.
/// Incluye sitios solapantes y ambas direcciones de extensión.
pub fn find_exact(seq: &Sequence, primer: &str) -> Vec<BindingSite> {
    let options = MatchOptions {
        max_mismatches: 0,
        three_prime_window: 0,
        max_three_prime_mismatches: None,
    };

    find_matches(seq, primer, &options)
        .into_iter()
        .map(|hit| hit.site)
        .collect()
}

/// Encuentra coincidencias exactas y con sustituciones.
///
/// - Primer de al menos dos bases, solo A/C/G/T.
/// - Acepta mayúsculas y minúsculas.
/// - No admite primers más largos que la plantilla.
/// - No admite huecos ni indels.
/// - Las ventanas con bases ambiguas del molde se descartan.
/// - En secuencias circulares considera sitios que cruzan el origen.
/// - Un primer autocomplementario puede tener dos resultados
///   en la misma posición, uno por dirección.
///
/// Los resultados conservan el orden de referencia:
/// posición creciente y Forward antes de Reverse.
pub fn find_matches(seq: &Sequence, primer: &str, options: &MatchOptions) -> Vec<AnnealMatch> {
    if seq.kind != SeqKind::Dna || seq.is_empty() {
        return Vec::new();
    }

    let primer = primer.to_ascii_uppercase();
    let primer_bytes = primer.as_bytes();

    let n = seq.len();
    let m = primer_bytes.len();

    if m < 2 || m > n || !primer_bytes.iter().all(|&base| is_concrete_dna(base)) {
        return Vec::new();
    }

    let circular = seq.topology == Topology::Circular;

    let mut template = seq.residues.as_bytes().to_ascii_uppercase();

    if circular {
        template.extend_from_within(..m - 1);
    }

    let reverse = revcomp(&primer);

    let patterns = [
        (primer_bytes, Strand::Forward),
        (reverse.as_bytes(), Strand::Reverse),
    ];

    let limit = if circular { n } else { n - m + 1 };

    let three_prime_window = options.three_prime_window.min(m);

    let three_prime_start = m - three_prime_window;

    let mut hits = Vec::new();

    for start in 0..limit {
        let window = &template[start..start + m];

        // Una N u otra base ambigua no se cuenta como
        // sustitución conocida: el sitio se descarta.
        if !window.iter().all(|&base| is_concrete_dna(base)) {
            continue;
        }

        for &(pattern, direction) in &patterns {
            let mut mismatches = Vec::new();
            let mut three_prime_mismatches = 0;
            let mut rejected = false;

            for offset in 0..m {
                let reference_base = window[offset];

                if reference_base == pattern[offset] {
                    continue;
                }

                // Traducir la posición de referencia al
                // índice del primer en orientación 5′→3′.
                let primer_index = match direction {
                    Strand::Forward => offset,
                    Strand::Reverse => m - 1 - offset,
                };

                let in_three_prime = primer_index >= three_prime_start;

                if in_three_prime {
                    three_prime_mismatches += 1;
                }

                let reference_pos = (start + offset) % n;

                let template_base = match direction {
                    Strand::Forward => complement_base(reference_base),
                    Strand::Reverse => reference_base,
                };

                mismatches.push(Mismatch {
                    primer_index,
                    reference_pos,
                    primer_base: primer_bytes[primer_index] as char,
                    reference_base: reference_base as char,
                    template_base: template_base as char,
                });

                if mismatches.len() > options.max_mismatches {
                    rejected = true;
                    break;
                }

                if let Some(maximum) = options.max_three_prime_mismatches {
                    if three_prime_mismatches > maximum {
                        rejected = true;
                        break;
                    }
                }
            }

            if rejected {
                continue;
            }

            // En reverse se recorrió el primer de 3′ a 5′.
            // La API devuelve siempre las diferencias de 5′ a 3′.
            mismatches.sort_by_key(|mismatch| mismatch.primer_index);

            hits.push(AnnealMatch {
                site: BindingSite {
                    start,
                    len: m,
                    direction,
                },
                mismatches,
                three_prime_mismatches,
            });
        }
    }

    hits
}

fn is_concrete_dna(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

fn complement_base(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        _ => unreachable!("La plantilla debe haberse validado antes."),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn template(residues: &str, circular: bool) -> Sequence {
        let mut seq = Sequence::new_empty(SeqKind::Dna);

        seq.residues = residues.to_owned();

        seq.topology = if circular {
            Topology::Circular
        } else {
            Topology::Linear
        };

        seq
    }

    fn allowing(max_mismatches: usize) -> MatchOptions {
        MatchOptions {
            max_mismatches,
            three_prime_window: 5,
            max_three_prime_mismatches: None,
        }
    }

    #[test]
    fn finds_forward_and_reverse_sites() {
        let seq = template("AAAACGAATTCGTT", false);

        let sites = find_exact(&seq, "AACG");

        assert_eq!(sites.len(), 2);

        assert_eq!(sites[0].start, 2);
        assert_eq!(sites[0].direction, Strand::Forward,);

        assert_eq!(sites[1].start, 10);
        assert_eq!(sites[1].direction, Strand::Reverse,);
    }

    #[test]
    fn matches_lowercase_input() {
        let seq = template("aaaacgaattcgtt", false);

        let sites = find_exact(&seq, "aacg");

        assert_eq!(sites.len(), 2);
        assert_eq!(sites[0].start, 2);
        assert_eq!(sites[1].start, 10);
    }

    #[test]
    fn finds_site_crossing_circular_origin() {
        let seq = template("GAAAC", true);

        let sites = find_exact(&seq, "ACGA");

        assert_eq!(sites.len(), 1);
        assert_eq!(sites[0].start, 3);

        assert_eq!(sites[0].direction, Strand::Forward,);

        assert!(sites[0].wraps_origin(5));
        assert_eq!(sites[0].last_base(5), 1);

        let linear = template("GAAAC", false);

        assert!(find_exact(&linear, "ACGA").is_empty());
    }

    #[test]
    fn finds_overlapping_sites() {
        let seq = template("AAAAA", false);

        let sites = find_exact(&seq, "AAA");

        assert_eq!(sites.len(), 3);
        assert_eq!(sites[0].start, 0);
        assert_eq!(sites[1].start, 1);
        assert_eq!(sites[2].start, 2);
    }

    #[test]
    fn self_complementary_primer_has_both_directions() {
        let seq = template("ATGCAT", false);

        let sites = find_exact(&seq, "ATGCAT");

        assert_eq!(sites.len(), 2);

        assert_eq!(sites[0].direction, Strand::Forward,);

        assert_eq!(sites[1].direction, Strand::Reverse,);
    }

    #[test]
    fn invalid_or_too_long_primers_have_no_sites() {
        let seq = template("ACGT", true);

        for primer in ["", "A", "ACGN", "ACGTACGT"] {
            assert!(find_exact(&seq, primer).is_empty());

            assert!(find_matches(&seq, primer, &allowing(2),).is_empty());
        }
    }

    #[test]
    fn ambiguous_template_base_is_not_an_exact_match() {
        let seq = template("AANG", false);

        assert!(find_exact(&seq, "AACG").is_empty());
    }

    #[test]
    fn ambiguous_template_is_not_counted_as_a_mismatch() {
        let seq = template("AANG", false);

        assert!(find_matches(&seq, "AACG", &allowing(4),).is_empty());
    }

    #[test]
    fn detects_forward_mismatch_and_facing_template_base() {
        let seq = template("AACG", false);

        let hits = find_matches(&seq, "AATG", &allowing(1));

        assert_eq!(hits.len(), 1);

        let hit = &hits[0];

        assert_eq!(hit.site.direction, Strand::Forward,);

        assert_eq!(hit.site.start, 0);
        assert_eq!(hit.mismatch_count(), 1);
        assert!(!hit.is_exact());

        assert_eq!(
            hit.mismatches[0],
            Mismatch {
                primer_index: 2,
                reference_pos: 2,
                primer_base: 'T',
                reference_base: 'C',
                template_base: 'G',
            },
        );
    }

    #[test]
    fn detects_reverse_mismatch_in_primer_orientation() {
        let seq = template("CGTT", false);

        let hits = find_matches(&seq, "AATG", &allowing(1));

        assert_eq!(hits.len(), 1);

        let hit = &hits[0];

        assert_eq!(hit.site.direction, Strand::Reverse,);

        assert_eq!(
            hit.mismatches[0],
            Mismatch {
                primer_index: 2,
                reference_pos: 1,
                primer_base: 'T',
                reference_base: 'G',
                template_base: 'G',
            },
        );
    }

    #[test]
    fn rejects_sites_above_total_mismatch_limit() {
        let seq = template("AACG", false);

        assert!(find_matches(&seq, "TTTG", &allowing(2),).is_empty());
    }

    #[test]
    fn zero_mismatch_search_returns_only_exact_hits() {
        let seq = template("AAAACGAATTCGTT", false);

        let hits = find_matches(&seq, "AACG", &allowing(0));

        assert_eq!(hits.len(), 2);

        assert!(
            hits.iter()
                .all(|hit| { hit.is_exact() && hit.three_prime_mismatches == 0 })
        );
    }

    #[test]
    fn protects_terminal_three_prime_base_forward() {
        let seq = template("AACG", false);

        let options = MatchOptions {
            max_mismatches: 1,
            three_prime_window: 1,
            max_three_prime_mismatches: Some(0),
        };

        // AACG frente a AACT: diferencia en la base 3′.
        assert!(find_matches(&seq, "AACT", &options,).is_empty());
    }

    #[test]
    fn protects_terminal_three_prime_base_reverse() {
        let seq = template("CGTT", false);

        let options = MatchOptions {
            max_mismatches: 1,
            three_prime_window: 1,
            max_three_prime_mismatches: Some(0),
        };

        assert!(find_matches(&seq, "AACT", &options,).is_empty());
    }

    #[test]
    fn permits_five_prime_mismatch_with_protected_three_prime() {
        let seq = template("AACG", false);

        let options = MatchOptions {
            max_mismatches: 1,
            three_prime_window: 1,
            max_three_prime_mismatches: Some(0),
        };

        let hits = find_matches(&seq, "TACG", &options);

        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].three_prime_mismatches, 0);

        assert_eq!(hits[0].mismatches[0].primer_index, 0,);
    }

    #[test]
    fn counts_terminal_mismatch_without_filtering_it() {
        let seq = template("AACG", false);

        let options = MatchOptions {
            max_mismatches: 1,
            three_prime_window: 1,
            max_three_prime_mismatches: None,
        };

        let hits = find_matches(&seq, "AACT", &options);

        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].three_prime_mismatches, 1);
    }

    #[test]
    fn zero_three_prime_window_disables_terminal_zone() {
        let seq = template("AACG", false);

        let options = MatchOptions {
            max_mismatches: 1,
            three_prime_window: 0,
            max_three_prime_mismatches: Some(0),
        };

        let hits = find_matches(&seq, "AACT", &options);

        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].three_prime_mismatches, 0);
    }

    #[test]
    fn three_prime_window_is_clamped_to_primer_length() {
        let seq = template("AACG", false);

        let options = MatchOptions {
            max_mismatches: 1,
            three_prime_window: 100,
            max_three_prime_mismatches: None,
        };

        let hits = find_matches(&seq, "TACG", &options);

        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].three_prime_mismatches, 1);
    }

    #[test]
    fn detects_forward_mismatch_across_circular_origin() {
        let seq = template("GAAAC", true);

        let hits = find_matches(&seq, "ATGA", &allowing(1));

        let hit = hits
            .iter()
            .find(|hit| hit.site.start == 3 && hit.site.direction == Strand::Forward)
            .unwrap();

        assert!(hit.site.wraps_origin(seq.len()));

        assert_eq!(
            hit.mismatches,
            vec![Mismatch {
                primer_index: 1,
                reference_pos: 4,
                primer_base: 'T',
                reference_base: 'C',
                template_base: 'G',
            }],
        );
    }

    #[test]
    fn detects_reverse_mismatch_across_circular_origin() {
        let seq = template("GAAAC", true);

        let hits = find_matches(&seq, "TCAT", &allowing(1));

        let hit = hits
            .iter()
            .find(|hit| hit.site.start == 3 && hit.site.direction == Strand::Reverse)
            .unwrap();

        assert!(hit.site.wraps_origin(seq.len()));

        assert_eq!(
            hit.mismatches,
            vec![Mismatch {
                primer_index: 2,
                reference_pos: 4,
                primer_base: 'A',
                reference_base: 'C',
                template_base: 'C',
            }],
        );
    }

    #[test]
    fn reverse_mismatches_are_sorted_five_to_three() {
        let seq = template("CGTT", false);

        let hits = find_matches(&seq, "TACA", &allowing(2));

        let hit = hits
            .iter()
            .find(|hit| hit.site.direction == Strand::Reverse)
            .unwrap();

        let indices: Vec<_> = hit
            .mismatches
            .iter()
            .map(|mismatch| mismatch.primer_index)
            .collect();

        assert_eq!(indices, vec![0, 3]);
    }

    #[test]
    fn approximate_search_accepts_lowercase() {
        let seq = template("aacg", false);

        let hits = find_matches(&seq, "aatg", &allowing(1));

        assert_eq!(hits.len(), 1);

        assert_eq!(hits[0].mismatches[0].primer_base, 'T',);
    }

    #[test]
    fn protein_sequence_has_no_binding_sites() {
        let mut seq = template("AACG", false);

        seq.kind = SeqKind::Protein;

        assert!(find_matches(&seq, "AACG", &allowing(2),).is_empty());
    }

    #[test]
    fn empty_template_has_no_binding_sites() {
        let seq = template("", false);

        assert!(find_matches(&seq, "AACG", &allowing(2),).is_empty());
    }
}
