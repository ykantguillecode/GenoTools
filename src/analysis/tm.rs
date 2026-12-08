//! Temperatura de fusión por vecino más próximo.
//!
//! Parámetros unificados de SantaLucia (1998),
//! corrección de sal y conversión de Mg²⁺/dNTP
//! a sal monovalente equivalente.

use serde::{Deserialize, Serialize};

/// Constante de los gases en cal/(mol·K).
const R: f64 = 1.987;

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct TmParams {
    /// Concentración de oligo, nM.
    pub oligo_nm: f64,

    /// Sal monovalente, mM.
    pub mono_mm: f64,

    /// Mg²⁺, mM.
    pub mg_mm: f64,

    /// dNTP totales, mM.
    pub dntp_mm: f64,
}

impl Default for TmParams {
    fn default() -> Self {
        Self {
            oligo_nm: 50.0,
            mono_mm: 50.0,
            mg_mm: 1.5,
            dntp_mm: 0.6,
        }
    }
}

impl TmParams {
    fn na_equivalent_mm(&self) -> f64 {
        self.mono_mm + 120.0 * (self.mg_mm - self.dntp_mm).max(0.0).sqrt()
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Thermo {
    pub tm: f64,
    pub gc: f64,
    pub self_complementary: bool,
}

fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        _ => b'C',
    }
}

pub(crate) fn nn(first: u8, second: u8) -> (f64, f64) {
    match (first, second) {
        (b'A', b'A') | (b'T', b'T') => (-7.9, -22.2),

        (b'A', b'T') => (-7.2, -20.4),

        (b'T', b'A') => (-7.2, -21.3),

        (b'C', b'A') | (b'T', b'G') => (-8.5, -22.7),

        (b'G', b'T') | (b'A', b'C') => (-8.4, -22.4),

        (b'C', b'T') | (b'A', b'G') => (-7.8, -21.0),

        (b'G', b'A') | (b'T', b'C') => (-8.2, -22.2),

        (b'C', b'G') => (-10.6, -27.2),

        (b'G', b'C') => (-9.8, -24.4),

        (b'G', b'G') | (b'C', b'C') => (-8.0, -19.9),

        _ => (0.0, 0.0),
    }
}

/// Corrección de extremo (ΔH kcal/mol, ΔS cal/(mol·K)) según la base terminal.
pub(crate) fn terminal(base: u8) -> (f64, f64) {
    if matches!(base, b'G' | b'C') {
        (0.1, -2.8)
    } else {
        (2.3, 4.1)
    }
}

/// Termodinámica del dúplex oligo/complemento perfecto.
pub fn thermo(sequence: &str, params: &TmParams) -> Option<Thermo> {
    let bases: Vec<u8> = sequence
        .bytes()
        .map(|base| match base.to_ascii_uppercase() {
            b'U' => b'T',
            other => other,
        })
        .collect();

    if bases.len() < 2
        || !bases
            .iter()
            .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
    {
        return None;
    }

    let na_mm = params.na_equivalent_mm();

    if params.oligo_nm <= 0.0 || na_mm <= 0.0 {
        return None;
    }

    let (mut dh, mut ds) = (0.0, 0.0);

    for pair in bases.windows(2) {
        let (enthalpy, entropy) = nn(pair[0], pair[1]);

        dh += enthalpy;
        ds += entropy;
    }

    for end in [bases[0], bases[bases.len() - 1]] {
        let (end_dh, end_ds) = terminal(end);

        dh += end_dh;
        ds += end_ds;
    }

    let n = bases.len();

    let self_complementary = (0..n).all(|index| complement(bases[index]) == bases[n - 1 - index]);

    if self_complementary {
        ds += -1.4;
    }

    ds += 0.368 * (n as f64 - 1.0) * (na_mm / 1000.0).ln();

    let ct = params.oligo_nm * 1e-9;

    let divisor = if self_complementary { 1.0 } else { 4.0 };

    let tm = dh * 1000.0 / (ds + R * (ct / divisor).ln()) - 273.15;

    let gc = bases
        .iter()
        .filter(|base| matches!(base, b'G' | b'C'))
        .count() as f64
        * 100.0
        / n as f64;

    Some(Thermo {
        tm,
        gc,
        self_complementary,
    })
}

pub fn tm(sequence: &str, params: &TmParams) -> Option<f64> {
    thermo(sequence, params).map(|result| result.tm)
}

/// %GC de cada ventana de `window` bases desplazada de `step` en `step`; G, C y S cuentan.
/// shortcut: la última ventana termina en el final, sin dar la vuelta al origen; hacerlo si lo piden.
pub fn gc_profile(residues: &str, window: usize, step: usize) -> Vec<f32> {
    let bases = residues.as_bytes();
    if window == 0 || step == 0 || window > bases.len() {
        return Vec::new();
    }
    (0..=bases.len() - window)
        .step_by(step)
        .map(|start| {
            let gc = bases[start..start + window]
                .iter()
                .filter(|b| matches!(b.to_ascii_uppercase(), b'G' | b'C' | b'S'))
                .count();
            100.0 * gc as f32 / window as f32
        })
        .collect()
}

#[cfg(test)]
mod tests {

    #[test]
    fn gc_profile_windows() {
        assert_eq!(gc_profile("GGGGAAAA", 4, 4), [100.0, 0.0]);
        assert_eq!(gc_profile("GCAT", 2, 1), [100.0, 50.0, 0.0]);
        assert!(gc_profile("ACGT", 5, 1).is_empty());
        assert_eq!(gc_profile("ssaa", 2, 2), [100.0, 0.0]);
    }
    use super::*;

    fn close(first: f64, second: f64) -> bool {
        (first - second).abs() < 0.05
    }

    #[test]
    fn default_conditions() {
        let params = TmParams::default();

        assert!(close(tm("ATGGTGAGCAAGGGCGAGGA", &params,).unwrap(), 63.74,));

        assert!(close(tm("GTAAAACGACGGCCAGT", &params,).unwrap(), 54.70,));

        assert!(close(tm("CAGGAAACAGCTATGAC", &params,).unwrap(), 49.10,));
    }

    #[test]
    fn self_complementary_is_detected() {
        let params = TmParams::default();

        let result = thermo("AGCTAGCTAGCTAGCTAGCT", &params).unwrap();

        assert!(result.self_complementary);

        assert!(close(result.tm, 58.10));

        assert!(
            !thermo("ATGGTGAGCAAGGGCGAGGA", &params,)
                .unwrap()
                .self_complementary
        );
    }

    #[test]
    fn salt_conditions_shift_tm() {
        let no_mg = TmParams {
            mg_mm: 0.0,
            ..TmParams::default()
        };

        assert!(close(tm("ATGGTGAGCAAGGGCGAGGA", &no_mg,).unwrap(), 57.75,));

        let strong = TmParams {
            oligo_nm: 1000.0,
            mono_mm: 1000.0,
            mg_mm: 0.0,
            dntp_mm: 0.0,
        };

        assert!(close(tm("ATGGTGAGCAAGGGCGAGGA", &strong,).unwrap(), 77.97,));
    }

    #[test]
    fn more_dntp_than_mg_adds_no_divalent_effect() {
        let first = TmParams {
            mg_mm: 0.5,
            dntp_mm: 0.8,
            ..TmParams::default()
        };

        let second = TmParams {
            mg_mm: 0.0,
            dntp_mm: 0.0,
            ..TmParams::default()
        };

        let sequence = "ATGGTGAGCAAGGGCGAGGA";

        assert!(close(
            tm(sequence, &first).unwrap(),
            tm(sequence, &second).unwrap(),
        ));
    }

    #[test]
    fn longer_and_gc_richer_melt_higher() {
        let params = TmParams::default();

        assert!(
            tm("ATGGTGAGCAAGGGCGAGGA", &params,).unwrap()
                > tm("ATGGTGAGCAAGGGC", &params,).unwrap()
        );

        assert!(
            tm("GCGCGCGCGCGCGCGCGCGA", &params,).unwrap()
                > tm("ATATATATATATATATATAA", &params,).unwrap()
        );
    }

    #[test]
    fn invalid_input_gives_none() {
        let params = TmParams::default();

        assert!(tm("A", &params).is_none());

        assert!(tm("ATGNNC", &params).is_none());

        assert!(tm("", &params).is_none());

        let bad = TmParams {
            oligo_nm: 0.0,
            ..params
        };

        assert!(tm("ATGCATGC", &bad).is_none());
    }

    #[test]
    fn rna_u_is_read_as_t() {
        let params = TmParams::default();

        assert!(close(tm("AUGGUGAGCAAGGGCGAGGA", &params,).unwrap(), 63.74,));
    }

    #[test]
    fn reaction_conditions_are_comparable() {
        let first = TmParams::default();

        let mut second = first;

        assert_eq!(first, second,);

        second.oligo_nm = 100.0;

        assert_ne!(first, second,);
    }
}
