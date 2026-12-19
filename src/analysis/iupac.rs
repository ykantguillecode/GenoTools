//! Códigos IUPAC de nucleótidos: máscaras de bits, complemento y complemento inverso.

/// Máscara de bits A=1, C=2, G=4, T/U=8 (códigos IUPAC).
pub fn mask(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' | b'U' => 8,
        b'R' => 5,
        b'Y' => 10,
        b'S' => 6,
        b'W' => 9,
        b'K' => 12,
        b'M' => 3,
        b'B' => 14,
        b'D' => 13,
        b'H' => 11,
        b'V' => 7,
        b'N' => 15,
        _ => 0,
    }
}

/// `true` si la máscara de una base de la secuencia es un subconjunto no vacío de la del patrón.
pub fn mask_fits(base: u8, pattern: u8) -> bool {
    base != 0 && base & !pattern == 0
}

/// `true` si cada máscara de `window` encaja en la de `pattern` (ambas ya pasadas por `mask`;
/// compara hasta la longitud menor).
pub fn matches_pattern(window: &[u8], pattern: &[u8]) -> bool {
    pattern.iter().zip(window).all(|(&p, &b)| mask_fits(b, p))
}

/// Máscaras de `residues`; si es circular añade al final las `overlap` primeras (como mucho `n`)
/// para que una ventana pueda cruzar el origen sin módulo.
pub fn masks_wrapped(residues: &str, circular: bool, overlap: usize) -> Vec<u8> {
    let mut masks: Vec<u8> = residues.bytes().map(mask).collect();
    if circular {
        let extra = overlap.min(masks.len());
        masks.extend_from_within(..extra);
    }
    masks
}

/// Código IUPAC de una máscara (inversa de `mask`); `?` para 0 o fuera de 1..=15.
pub fn letter(mask: u8) -> char {
    b"?ACMGRSVTWYHKDBN"
        .get(mask as usize)
        .map_or('?', |&b| b as char)
}

/// `true` si el byte es A, C, G o T en mayúsculas (sin U ni minúsculas).
pub fn is_acgt_base(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

/// `true` si todas las bases son A, C, G o T en mayúsculas (la cadena vacía cumple).
pub fn is_acgt(sequence: &str) -> bool {
    sequence.bytes().all(is_acgt_base)
}

/// Base de ADN normalizada: mayúscula y U como T.
pub fn dna_base(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'U' => b'T',
        other => other,
    }
}

/// Quita los espacios en blanco y pasa a mayúsculas.
pub fn strip_whitespace_upper(sequence: &str) -> String {
    sequence
        .chars()
        .filter(|base| !base.is_whitespace())
        .map(|base| base.to_ascii_uppercase())
        .collect()
}

/// Complemento de una base IUPAC. Conserva mayúsculas/minúsculas;
/// con `rna` la A se complementa a U en lugar de T.
pub fn complement(base: char, rna: bool) -> char {
    let c = match base.to_ascii_uppercase() {
        'A' => {
            if rna {
                'U'
            } else {
                'T'
            }
        }
        'T' | 'U' => 'A',
        'C' => 'G',
        'G' => 'C',
        'R' => 'Y',
        'Y' => 'R',
        'K' => 'M',
        'M' => 'K',
        'B' => 'V',
        'V' => 'B',
        'D' => 'H',
        'H' => 'D',
        c => c,
    };
    if base.is_ascii_lowercase() {
        c.to_ascii_lowercase()
    } else {
        c
    }
}

/// Complemento inverso. Con `rna`, la A se complementa a U en lugar de T.
pub fn reverse_complement(s: &str, rna: bool) -> String {
    s.chars().rev().map(|c| complement(c, rna)).collect()
}

/// Complemento inverso en ADN.
pub fn revcomp(s: &str) -> String {
    reverse_complement(s, false)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn complement_keeps_case_and_handles_rna() {
        assert_eq!(complement('A', false), 'T');
        assert_eq!(complement('a', false), 't');
        assert_eq!(complement('A', true), 'U');
        assert_eq!(complement('U', false), 'A');
        assert_eq!(complement('N', false), 'N');
    }

    #[test]
    fn reverse_complement_rna_and_u_handling() {
        assert_eq!(reverse_complement("AUG", true), "CAU");
        assert_eq!(reverse_complement("aug", true), "cau");
    }

    #[test]
    fn dna_base_uppercases_and_maps_u() {
        assert_eq!(dna_base(b'a'), b'A');
        assert_eq!(dna_base(b'u'), b'T');
        assert_eq!(dna_base(b'U'), b'T');
        assert_eq!(dna_base(b'N'), b'N');
        assert_eq!(dna_base(b'-'), b'-');
    }

    #[test]
    fn iupac_pairs_are_symmetric() {
        for c in "RYKMBVDH".chars() {
            assert_eq!(complement(complement(c, false), false), c);
        }
    }

    #[test]
    fn revcomp_of_bsai_site() {
        assert_eq!(revcomp("GGTCTC"), "GAGACC");
        assert_eq!(revcomp("GGTACC"), "GGTACC");
    }

    #[test]
    fn masks_are_consistent() {
        assert_eq!(mask(b'a'), 1);
        assert_eq!(mask(b'N'), 15);
        assert_eq!(mask(b'-'), 0);
    }

    #[test]
    fn pattern_matching_is_subset_of_masks() {
        let m = |s: &str| -> Vec<u8> { s.bytes().map(mask).collect() };
        assert!(matches_pattern(&m("GGTCTC"), &m("GGTCTC")));
        assert!(matches_pattern(&m("GAATTC"), &m("GRATYC")));
        assert!(!matches_pattern(&m("GCATTC"), &m("GRATYC")));
        // un carácter que no es base (máscara 0) nunca encaja; una N de la secuencia solo encaja en N
        assert!(!matches_pattern(&m("G-"), &m("GN")));
        assert!(!matches_pattern(&m("GN"), &m("GA")));
        assert!(matches_pattern(&m("GN"), &m("GN")));
        assert_eq!(masks_wrapped("ACG", true, 2), vec![1, 2, 4, 1, 2]);
        assert_eq!(masks_wrapped("AC", true, 9), vec![1, 2, 1, 2]);
        assert_eq!(masks_wrapped("ACG", false, 2), vec![1, 2, 4]);
    }

    #[test]
    fn letter_inverts_mask_for_every_code() {
        for c in "ACGTRYSWKMBDHVN".chars() {
            assert_eq!(letter(mask(c as u8)), c);
        }
        assert_eq!(letter(0), '?');
        assert_eq!(letter(16), '?');
    }

    #[test]
    fn reverse_complement_handles_rna_and_case() {
        assert_eq!(reverse_complement("AUG", true), "CAU");
        assert_eq!(reverse_complement("aug", true), "cau");
        assert_eq!(reverse_complement("ATG", false), "CAT");
    }
}
