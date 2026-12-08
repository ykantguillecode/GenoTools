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

/// `true` si todas las bases son A, C, G o T en mayúsculas.
pub fn is_acgt(sequence: &str) -> bool {
    sequence
        .bytes()
        .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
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

/// Complemento inverso en ADN.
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
    fn reverse_complement_handles_rna_and_case() {
        assert_eq!(reverse_complement("AUG", true), "CAU");
        assert_eq!(reverse_complement("aug", true), "cau");
        assert_eq!(reverse_complement("ATG", false), "CAT");
    }
}
