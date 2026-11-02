//! Búsqueda exacta de sitios de unión de primers sobre ADN.
//!
//! Forward: el primer coincide con la hebra de referencia y se extiende
//! hacia coordenadas crecientes; se une a la hebra complementaria.
//!
//! Reverse: el complemento inverso del primer coincide con la referencia
//! y se extiende hacia coordenadas decrecientes.

use crate::analysis::iupac::revcomp;
use crate::model::{SeqKind, Sequence, Strand, Topology};

#[derive(Clone)]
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
    pub fn last_base(&self, template_len: usize) -> usize {
        (self.start + self.len - 1) % template_len
    }

    pub fn wraps_origin(&self, template_len: usize) -> bool {
        self.start + self.len > template_len
    }
}

/// Encuentra todas las coincidencias exactas, incluidos sitios solapantes.
///
/// Acepta mayúsculas y minúsculas. El primer solo puede contener A/C/G/T.
/// Las bases ambiguas del molde no se consideran coincidencias exactas.
///
/// Por ahora, un primer no puede ser más largo que el molde.
/// Un primer autocomplementario puede generar dos sitios en la misma
/// posición: uno por cada dirección de extensión.
pub fn find_exact(seq: &Sequence, primer: &str) -> Vec<BindingSite> {
    if seq.kind != SeqKind::Dna || seq.is_empty() {
        return Vec::new();
    }

    let primer = primer.to_ascii_uppercase();
    let p = primer.as_bytes();
    let n = seq.len();
    let m = p.len();

    if m < 2
        || m > n
        || !p.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
    {
        return Vec::new();
    }

    let circular = seq.topology == Topology::Circular;
    let mut template = seq.residues.as_bytes().to_ascii_uppercase();

    if circular {
        template.extend_from_within(..m - 1);
    }

    let reverse = revcomp(&primer);
    let patterns = [
        (p, Strand::Forward),
        (reverse.as_bytes(), Strand::Reverse),
    ];

    let limit = if circular { n } else { n - m + 1 };
    let mut sites = Vec::new();

    for start in 0..limit {
        let window = &template[start..start + m];

        for &(pattern, direction) in &patterns {
            if window == pattern {
                sites.push(BindingSite {
                    start,
                    len: m,
                    direction,
                });
            }
        }
    }

    sites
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

        #[test]
    fn finds_forward_and_reverse_sites() {
        let seq = template("AAAACGAATTCGTT", false);
        let sites = find_exact(&seq, "AACG");

        assert_eq!(sites.len(), 2);
        assert_eq!(sites[0].start, 2);
        assert!(sites[0].direction == Strand::Forward);
        assert_eq!(sites[1].start, 10);
        assert!(sites[1].direction == Strand::Reverse);
    }

    #[test]
    fn matches_lowercase_input() {
        let seq = template("aaaacgaattcgtt", false);
        let sites = find_exact(&seq, "aacg");

        assert_eq!(sites.len(), 2);
        assert_eq!(sites[0].start, 2);
        assert!(sites[0].direction == Strand::Forward);
        assert_eq!(sites[1].start, 10);
        assert!(sites[1].direction == Strand::Reverse);
    }

    #[test]
    fn finds_site_crossing_circular_origin() {
        let circular = template("GAAAC", true);
        let sites = find_exact(&circular, "ACGA");

        assert_eq!(sites.len(), 1);
        assert_eq!(sites[0].start, 3);
        assert!(sites[0].direction == Strand::Forward);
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
        assert!(sites[0].direction == Strand::Forward);
        assert!(sites[1].direction == Strand::Reverse);
    }

    #[test]
    fn invalid_or_too_long_primers_have_no_sites() {
        let seq = template("ACGT", true);

        assert!(find_exact(&seq, "").is_empty());
        assert!(find_exact(&seq, "A").is_empty());
        assert!(find_exact(&seq, "ACGN").is_empty());
        assert!(find_exact(&seq, "ACGTACGT").is_empty());
    }

    #[test]
    fn ambiguous_template_base_is_not_an_exact_match() {
        let seq = template("AANG", false);
        assert!(find_exact(&seq, "AACG").is_empty());
    }
}