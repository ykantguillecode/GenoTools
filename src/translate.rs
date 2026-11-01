//! Transcripción y traducción. Sin dependencias de la interfaz.

use crate::genetic_code::GeneticCode;
use crate::model::{Feature, Sequence, Strand};
use std::ops::Range;

fn base_idx(b: u8) -> Option<usize> {
    match b.to_ascii_uppercase() {
        b'T' | b'U' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        _ => None,
    }
}

/// Aminoácido de un codón; 'X' si hay bases ambiguas (N, R, Y…).
pub fn codon_aa(code: &GeneticCode, c: &[u8]) -> char {
    match (base_idx(c[0]), base_idx(c[1]), base_idx(c[2])) {
        (Some(a), Some(b), Some(d)) => code.aa(16 * a + 4 * b + d),
        _ => 'X',
    }
}

pub fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'U' => b'A',
        b'a' => b't',
        b't' => b'a',
        b'c' => b'g',
        b'g' => b'c',
        b'u' => b'a',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        x => x,
    }
}

pub fn reverse_complement(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| complement(b)).collect()
}

/// ARNm de una hebra codificante: T→U.
pub fn transcribe_coding(dna: &[u8]) -> String {
    dna.iter()
        .map(|&b| match b {
            b'T' => 'U',
            b't' => 'u',
            x => x as char,
        })
        .collect()
}

/// ARN si la hebra codificante es la complementaria: complemento inverso y T→U.
pub fn transcribe_template(dna: &[u8]) -> String {
    transcribe_coding(&reverse_complement(dna))
}

/// Traduce desde `offset` (0, 1 o 2). Los nucleótidos sobrantes se ignoran.
pub fn translate(seq: &[u8], offset: usize, code: &GeneticCode, stop_at_first_stop: bool) -> String {
    let mut out = String::with_capacity(seq.len() / 3 + 1);
    for c in seq.get(offset..).unwrap_or(&[]).chunks_exact(3) {
        let a = codon_aa(code, c);
        out.push(a);
        if stop_at_first_stop && a == '*' {
            break;
        }
    }
    out
}

/// Los seis marcos: (+1, +2, +3, −1, −2, −3).
pub fn six_frames(seq: &[u8], code: &GeneticCode) -> [(Strand, usize, String); 6] {
    let rc = reverse_complement(seq);
    [
        (Strand::Forward, 0, translate(seq, 0, code, false)),
        (Strand::Forward, 1, translate(seq, 1, code, false)),
        (Strand::Forward, 2, translate(seq, 2, code, false)),
        (Strand::Reverse, 0, translate(&rc, 0, code, false)),
        (Strand::Reverse, 1, translate(&rc, 1, code, false)),
        (Strand::Reverse, 2, translate(&rc, 2, code, false)),
    ]
}

#[derive(Debug, PartialEq, Eq)]
pub enum ExtractError {
    Empty,
    OutOfBounds,
}

/// Secuencia de un feature en orden de lectura (rangos en el orden del `join`).
/// Si la hebra es `Reverse`, complemento inverso de la concatenación.
pub fn extract_feature(
    residues: &[u8],
    ranges: &[Range<usize>],
    strand: Strand,
) -> Result<Vec<u8>, ExtractError> {
    if ranges.is_empty() {
        return Err(ExtractError::Empty);
    }
    let mut out = Vec::new();
    for r in ranges {
        if r.start > r.end || r.end > residues.len() {
            return Err(ExtractError::OutOfBounds);
        }
        out.extend_from_slice(&residues[r.clone()]);
    }
    Ok(if strand == Strand::Reverse { reverse_complement(&out) } else { out })
}

pub struct CdsTranslation {
    pub protein: String,
    pub partial_codon: bool,
    pub starts_with_atg: bool,
    pub ends_with_stop: bool,
    pub internal_stop: bool,
}

/// Traduce un feature usando su qualifier `codon_start` (1, 2 o 3; por defecto 1).
pub fn translate_feature(
    seq: &Sequence,
    f: &Feature,
    code: &GeneticCode,
) -> Result<CdsTranslation, ExtractError> {
    let nt = extract_feature(seq.residues.as_bytes(), &f.ranges, f.strand)?;
    let codon_start: usize = f
        .qualifier("codon_start")
        .and_then(|v| v.trim().parse().ok())
        .unwrap_or(1);
    let offset = codon_start.clamp(1, 3) - 1;
    let protein = translate(&nt, offset, code, false);
    let body = protein.strip_suffix('*').unwrap_or(&protein);
    Ok(CdsTranslation {
        partial_codon: nt.len().saturating_sub(offset) % 3 != 0,
        starts_with_atg: nt
            .get(offset..offset + 3)
            .is_some_and(|c| c.eq_ignore_ascii_case(b"ATG")),
        ends_with_stop: protein.ends_with('*'),
        internal_stop: body.contains('*'),
        protein,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genetic_code::CODES;

    #[test]
    fn standard_translation() {
        assert_eq!(translate(b"ATGGCCTAA", 0, &CODES[0], false), "MA*");
        assert_eq!(translate(b"atgnnntga", 0, &CODES[0], true), "MX*");
    }

    #[test]
    fn mito_differs() {
        let vmt = CODES.iter().find(|c| c.id == 2).unwrap();
        assert_eq!(translate(b"TGA", 0, vmt, false), "W");
        assert_eq!(translate(b"ATA", 0, vmt, false), "M");
    }

    #[test]
    fn rna_and_revcomp() {
        assert_eq!(transcribe_coding(b"ATGT"), "AUGU");
        assert_eq!(reverse_complement(b"AAGC"), b"GCTT");
        assert_eq!(transcribe_template(b"AAGC"), "GCUU");
    }

    #[test]
    fn cds_across_origin() {
        let seq = b"GCCTAAGGGATG";
        let nt = extract_feature(seq, &[9..12, 0..6], Strand::Forward).unwrap();
        assert_eq!(nt, b"ATGGCCTAA");
        assert_eq!(translate(&nt, 0, &CODES[0], false), "MA*");
    }

    #[test]
    fn reverse_strand() {
        let nt = extract_feature(b"TTAGGCCAT", &[0..9], Strand::Reverse).unwrap();
        assert_eq!(translate(&nt, 0, &CODES[0], false), "MA*");
    }

    #[test]
    fn join_and_bounds() {
        assert_eq!(
            extract_feature(b"ATGCCCTAA", &[0..3, 6..9], Strand::Forward).unwrap(),
            b"ATGTAA"
        );
        assert_eq!(
            extract_feature(b"ATG", &[0..5], Strand::Forward),
            Err(ExtractError::OutOfBounds)
        );
    }
}