//! Constructores y generadores compartidos por los tests de `analysis`.

use std::ops::Range;

use crate::analysis::restriction::ENZYMES;
use crate::model::primer::Primer;
use crate::model::{Feature, SeqKind, Sequence, Strand, Topology};

pub(crate) fn dna(name: &str, residues: &str, circular: bool) -> Sequence {
    let mut s = Sequence::new_empty(SeqKind::Dna);
    s.name = name.to_owned();
    s.residues = residues.to_owned();
    s.topology = if circular {
        Topology::Circular
    } else {
        Topology::Linear
    };
    s
}

/// Rasgo `misc_feature` en la hebra directa con un solo rango.
pub(crate) fn feat(name: &str, range: Range<usize>) -> Feature {
    Feature {
        name: name.to_owned(),
        kind: "misc_feature".to_owned(),
        strand: Strand::Forward,
        ranges: vec![range],
        qualifiers: Vec::new(),
    }
}

pub(crate) fn primer(name: &str, sequence: &str, tail_len: usize) -> Primer {
    Primer {
        name: name.to_owned(),
        sequence: sequence.to_owned(),
        tail_len,
        color: None,
    }
}

/// Índice de la enzima en `ENZYMES`.
pub(crate) fn idx(name: &str) -> usize {
    ENZYMES.iter().position(|e| e.name == name).unwrap()
}

/// ADN pseudoaleatorio determinista (xorshift64 sobre `state`).
pub(crate) fn random_dna(state: &mut u64, len: usize) -> String {
    (0..len)
        .map(|_| {
            *state ^= *state << 13;
            *state ^= *state >> 7;
            *state ^= *state << 17;
            char::from(b"ACGT"[(*state % 4) as usize])
        })
        .collect()
}

/// Siguiente valor de SplitMix64.
pub(crate) fn splitmix64(seed: &mut u64) -> u64 {
    *seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *seed;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[cfg(test)]
#[allow(clippy::items_after_test_module)]
mod tests {
    use super::*;

    #[test]
    fn generators_are_deterministic() {
        assert_ne!(random_dna(&mut 7, 20), random_dna(&mut 8, 20));
        assert_eq!(splitmix64(&mut 0), 0xE220_A839_7B1D_CDAF);
        assert!(random_dna(&mut 1, 50).bytes().all(|b| b"ACGT".contains(&b)));
    }
}

/// JSON de una procedencia de clonación sin la marca de tiempo (para fijar lo que se escribe en `.grsx`).
pub(crate) fn provenance_json(p: &crate::model::provenance::CloningProvenance) -> String {
    let mut p = p.clone();
    p.created_at = "T".to_owned();
    p.application = "V".to_owned();
    serde_json::to_string(&p).unwrap()
}
