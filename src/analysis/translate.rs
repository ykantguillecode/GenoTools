//! Traducción de ADN/ARN a proteína y marcas de marcos de lectura.

use crate::analysis::genetic_code::GeneticCode;
use crate::analysis::iupac::complement;

/// Código de base en el orden NCBI T, C, A, G (0..=3); `None` si no es ACGTU (sin distinguir mayúsculas).
pub fn base_code(x: u8) -> Option<u8> {
    match x.to_ascii_uppercase() {
        b'T' | b'U' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        _ => None,
    }
}

/// Índice de codón a partir de tres códigos de `base_code` (0..=3).
pub fn codon_from_codes(a: u8, b: u8, c: u8) -> usize {
    16 * a as usize + 4 * b as usize + c as usize
}

/// Índice NCBI `16*b1 + 4*b2 + b3` (orden T, C, A, G); `None` si alguna base no es ACGTU.
pub fn codon_index(a: u8, b: u8, c: u8) -> Option<usize> {
    Some(codon_from_codes(
        base_code(a)?,
        base_code(b)?,
        base_code(c)?,
    ))
}

/// Traduce tripletes tras saltar `skip` bases: `X` si el codón es ambiguo, `*` para stop; sin recortar.
pub fn translate_bases(bases: &str, code: &GeneticCode, skip: usize) -> String {
    let Some(rest) = bases.as_bytes().get(skip..) else {
        return String::new();
    };
    rest.as_chunks::<3>()
        .0
        .iter()
        .map(|c| codon_index(c[0], c[1], c[2]).map_or('X', |i| code.aa(i)))
        .collect()
}

/// Letras de un marco: `frame` 1..=3 directo, -1..=-3 reverso (leído 5'->3').
/// Devuelve (posición de la base central en coordenadas directas, aminoácido) de los codones
/// cuya base central cae en [from, to). Cruza el origen solo si `circular`.
// shortcut: en circulares el marco reinicia en el origen aunque la longitud no sea múltiplo de 3, mejorar si hace falta
pub fn frame_letters(
    residues: &str,
    circular: bool,
    code: &GeneticCode,
    frame: i8,
    from: usize,
    to: usize,
) -> Vec<(usize, char)> {
    let n = residues.len();
    let to = to.min(n);
    if n < 3 || !(1..=3).contains(&frame.unsigned_abs()) || from >= to {
        return Vec::new();
    }
    let bytes = residues.as_bytes();
    let reverse = frame < 0;
    // Base `i` (módulo n) de la lectura 5'->3' del marco, sin materializar la hebra.
    let at = |i: usize| {
        if reverse {
            complement(bytes[n - 1 - i % n] as char, false) as u8
        } else {
            bytes[i % n]
        }
    };
    // Ventana de la base central en coordenadas de lectura: [lo, hi).
    let (lo, hi) = if reverse {
        (n - to, n - from)
    } else {
        (from, to)
    };
    let first = frame.unsigned_abs() as usize - 1;
    let letter = |start: usize| {
        codon_index(at(start), at(start + 1), at(start + 2)).map_or('X', |i| code.aa(i))
    };
    let pos_of = |mid: usize| if reverse { n - 1 - mid } else { mid };

    let mut out = Vec::new();
    // El codón de inicio `s` tiene la base central `s + 1` (salvo el que cruza el origen).
    let wanted = lo.saturating_sub(1).max(first);
    let mut start = first + (wanted - first).div_ceil(3) * 3;
    let limit = if circular { n - 1 } else { n - 2 };
    while start < limit && start + 1 < hi {
        out.push((pos_of(start + 1), letter(start)));
        start += 3;
    }
    // Codón que cruza el origen: empieza en n-1 y su base central es la 0.
    if circular && lo == 0 && n > first && (n - 1 - first).is_multiple_of(3) {
        out.push((pos_of(0), letter(n - 1)));
    }
    if reverse {
        out.reverse();
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::genetic_code::CODES;

    const SEQ: &str = "ATGGCCTAAGGTTGACCCAAATTTGGGCAT"; // 30 bp
    fn std() -> &'static GeneticCode {
        &CODES[0]
    }
    fn letters(f: i8) -> String {
        frame_letters(SEQ, false, std(), f, 0, 30)
            .iter()
            .map(|x| x.1)
            .collect()
    }

    #[test]
    fn six_frames_of_a_30bp_sequence_match_hand_computed_strings() {
        // f1: ATG GCC TAA GGT TGA CCC AAA TTT GGG CAT
        assert_eq!(letters(1), "MA*G*PKFGH");
        // f2: TGG CCT AAG GTT GAC CCA AAT TTG GGC (ATx)
        assert_eq!(letters(2), "WPKVDPNLG");
        // f3: GGC CTA AGG TTG ACC CAA ATT TGG GCA
        assert_eq!(letters(3), "GLRLTQIWA");
        // rc = ATGCCCAAATTTGGGTCAACCTTAGGCCAT
        // r1: ATG CCC AAA TTT GGG TCA ACC TTA GGC CAT
        assert_eq!(
            translate_bases("ATGCCCAAATTTGGGTCAACCTTAGGCCAT", std(), 0),
            "MPKFGSTLGH"
        );
        assert_eq!(letters(-1), "HGLTSGFKPM");
    }

    #[test]
    fn reverse_frames_read_from_the_other_end() {
        // frame -1 is read 5'->3' on the reverse strand: M P K F G S T L G H, listed by forward position
        let l = frame_letters(SEQ, false, std(), -1, 0, 30);
        let read: String = l.iter().rev().map(|x| x.1).collect();
        assert_eq!(read, "MPKFGSTLGH");
        assert_eq!(l[0].1, 'H'); // lowest forward position holds the last residue read
    }

    #[test]
    fn frame_letters_land_on_the_middle_base() {
        let l = frame_letters(SEQ, false, std(), 1, 0, 30);
        assert_eq!(l[0], (1, 'M'));
        assert_eq!(l[1], (4, 'A'));
        let r = frame_letters(SEQ, false, std(), -1, 0, 30);
        assert_eq!(r.last().unwrap(), &(28, 'M')); // codon ATG pairs with forward 27..30
        assert_eq!(frame_letters(SEQ, false, std(), 1, 4, 5), vec![(4, 'A')]);
    }

    #[test]
    fn ambiguous_codons_become_x() {
        assert_eq!(translate_bases("ATGNCCTAA", std(), 0), "MX*");
        assert_eq!(translate_bases("AUGGCC", std(), 0), "MA");
        assert_eq!(translate_bases("AAATTT", std(), 4), "");
        assert_eq!(codon_index(b'T', b'T', b'T'), Some(0));
        assert_eq!(codon_index(b'G', b'G', b'G'), Some(63));
        assert_eq!(codon_index(b'A', b'R', b'G'), None);
    }

    #[test]
    fn circular_frames_wrap_the_origin() {
        // 10 bp circular: frame 1 starts 0,3,6,9; the last codon is "C"+"AT" over the origin
        let l = frame_letters("ATGGCCTAAC", true, std(), 1, 0, 10);
        assert_eq!(l.len(), 4);
        assert_eq!(l[3], (0, 'H')); // CAT, middle base wraps to position 0
    }

    #[test]
    fn circular_frames_two_and_three_draw_a_codon_over_the_origin_once() {
        let at_zero = |l: &[(usize, char)]| l.iter().filter(|x| x.0 == 0).count();
        // 11 bp, frame 2: starts 1,4,7,10; the last codon is G+AT over the origin, middle base 0
        let l = frame_letters("ATGGCCTAACG", true, std(), 2, 0, 11);
        assert_eq!(l, vec![(2, 'W'), (5, 'P'), (8, 'N'), (0, 'D')]);
        assert_eq!(at_zero(&l), 1);
        // 12 bp, frame 3: starts 2,5,8,11; the last codon is T+AT, middle base 0
        let l = frame_letters("ATGGCCTAACGT", true, std(), 3, 0, 12);
        assert_eq!(l, vec![(3, 'G'), (6, 'L'), (9, 'T'), (0, 'Y')]);
        assert_eq!(at_zero(&l), 1);
        // 10 bp, frame 3: the last codon is AC+A, middle base at the last position
        let l = frame_letters("ATGGCCTAAC", true, std(), 3, 0, 10);
        assert_eq!(l.last(), Some(&(9, 'T')));
        // a window that excludes the origin does not repeat the wrapped codon
        assert!(
            frame_letters("ATGGCCTAACG", true, std(), 2, 1, 11)
                .iter()
                .all(|x| x.0 != 0)
        );
        // reverse frames on a circle: one letter per codon, no duplicates
        let l = frame_letters("ATGGCCTAACG", true, std(), -2, 0, 11);
        let mut pos: Vec<usize> = l.iter().map(|x| x.0).collect();
        pos.sort_unstable();
        pos.dedup();
        assert_eq!(pos.len(), l.len());
    }

    #[test]
    fn linear_frames_stop_before_the_end() {
        let l = frame_letters("ATGGCCTAAC", false, std(), 1, 0, 10);
        assert_eq!(l.len(), 3);
        assert!(frame_letters("AT", false, std(), 1, 0, 2).is_empty());
    }

    /// Implementación anterior (recorre y copia toda la secuencia): oráculo de los tests.
    fn frame_letters_full_scan(
        residues: &str,
        circular: bool,
        code: &GeneticCode,
        frame: i8,
        from: usize,
        to: usize,
    ) -> Vec<(usize, char)> {
        let n = residues.len();
        if n < 3 || !(1..=3).contains(&frame.unsigned_abs()) {
            return Vec::new();
        }
        let reverse = frame < 0;
        let read: Vec<u8> = if reverse {
            residues
                .bytes()
                .rev()
                .map(|b| complement(b as char, false) as u8)
                .collect()
        } else {
            residues.bytes().collect()
        };
        let first = frame.unsigned_abs() as usize - 1;
        let mut out = Vec::new();
        let mut start = first;
        while if circular { start < n } else { start + 3 <= n } {
            let at = |k: usize| read[(start + k) % n];
            let mid = (start + 1) % n;
            let pos = if reverse { n - 1 - mid } else { mid };
            if (from..to).contains(&pos) {
                let aa = codon_index(at(0), at(1), at(2)).map_or('X', |i| code.aa(i));
                out.push((pos, aa));
            }
            start += 3;
        }
        if reverse {
            out.reverse();
        }
        out
    }

    #[test]
    fn windowed_frame_letters_match_the_full_scan() {
        let mut seed = 0x2545_F491_4F6C_DD1D_u64;
        let mut next = move || {
            seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = seed;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            (z ^ (z >> 31)) as usize
        };
        for n in 3..=200 {
            let seq: String = (0..n)
                .map(|_| ['A', 'C', 'G', 'T', 'N'][next() % 5])
                .collect();
            for circular in [false, true] {
                for frame in [1, 2, 3, -1, -2, -3] {
                    for k in 0..6 {
                        let (from, to) = match k {
                            0 => (0, n),
                            1 => (0, n + 5),
                            _ => {
                                let a = next() % n;
                                (a, a + next() % (n - a + 1))
                            }
                        };
                        assert_eq!(
                            frame_letters(&seq, circular, std(), frame, from, to),
                            frame_letters_full_scan(&seq, circular, std(), frame, from, to),
                            "n={n} circular={circular} frame={frame} window={from}..{to}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn origin_codon_is_drawn_once() {
        // 10 nt, marco 1: el codón que empieza en 9 cruza el origen y su base central es la 0.
        let seq = "ATGGCCTAAC";
        let whole = frame_letters(seq, true, std(), 1, 0, 10);
        assert_eq!(whole.iter().filter(|x| x.0 == 0).count(), 1);
        // Dos bloques contiguos no duplican ni pierden letras.
        for frame in [1, -1] {
            let mut split = frame_letters(seq, true, std(), frame, 0, 5);
            split.extend(frame_letters(seq, true, std(), frame, 5, 10));
            split.sort();
            let mut whole = frame_letters(seq, true, std(), frame, 0, 10);
            whole.sort();
            assert_eq!(split, whole);
        }
    }
}
