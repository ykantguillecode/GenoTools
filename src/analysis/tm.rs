//! Temperatura de fusión (Tm) de oligonucleótidos por vecino más próximo.
//!
//! Parámetros termodinámicos unificados de SantaLucia (1998), con corrección de sal
//! de SantaLucia y conversión de Mg²⁺/dNTP a sal monovalente equivalente (von Ahsen 2001),
//! como hace Primer3.

/// Constante de los gases en cal/(mol·K).
const R: f64 = 1.987;

/// Condiciones de la reacción. Los valores por defecto son los habituales de Primer3.
#[derive(Clone, Copy, Debug)]
pub struct TmParams {
    /// Concentración de oligo que se une, en nM.
    pub oligo_nm: f64,
    /// Sal monovalente (Na⁺, K⁺), en mM.
    pub mono_mm: f64,
    /// Mg²⁺, en mM.
    pub mg_mm: f64,
    /// dNTP totales, en mM (se llevan parte del Mg²⁺).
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
    /// Sal monovalente equivalente en mM.
    fn na_equivalent_mm(&self) -> f64 {
        self.mono_mm + 120.0 * (self.mg_mm - self.dntp_mm).max(0.0).sqrt()
    }
}

/// Resultado del cálculo.
#[derive(Clone, Copy, Debug)]
pub struct Thermo {
    /// Entalpía en kcal/mol (sin corrección de sal).
    pub dh: f64,
    /// Entropía en cal/(mol·K), ya corregida por sal.
    pub ds: f64,
    /// Temperatura de fusión en °C.
    pub tm: f64,
    /// Porcentaje de G+C.
    pub gc: f64,
    pub self_complementary: bool,
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        _ => b'C',
    }
}

/// (ΔH kcal/mol, ΔS cal/K·mol) de un par de vecinos de la hebra 5'→3'.
fn nn(a: u8, b: u8) -> (f64, f64) {
    match (a, b) {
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

/// Calcula la termodinámica del dúplex oligo/complemento perfecto.
/// Devuelve `None` si hay menos de 2 bases, bases ambiguas o parámetros no válidos.
pub fn thermo(seq: &str, p: &TmParams) -> Option<Thermo> {
    let s: Vec<u8> = seq
        .bytes()
        .map(|b| match b.to_ascii_uppercase() {
            b'U' => b'T',
            c => c,
        })
        .collect();
    if s.len() < 2 || !s.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
        return None;
    }
    let na_mm = p.na_equivalent_mm();
    if p.oligo_nm <= 0.0 || na_mm <= 0.0 {
        return None;
    }

    let (mut dh, mut ds) = (0.0, 0.0);
    for w in s.windows(2) {
        let (h, e) = nn(w[0], w[1]);
        dh += h;
        ds += e;
    }

    // Iniciación en cada extremo.
    for end in [s[0], s[s.len() - 1]] {
        if matches!(end, b'G' | b'C') {
            dh += 0.1;
            ds += -2.8;
        } else {
            dh += 2.3;
            ds += 4.1;
        }
    }

    let n = s.len();
    let self_complementary = (0..n).all(|i| complement(s[i]) == s[n - 1 - i]);
    if self_complementary {
        ds += -1.4;
    }

    // Corrección de sal sobre la entropía (SantaLucia 1998).
    ds += 0.368 * (n as f64 - 1.0) * (na_mm / 1000.0).ln();

    let ct = p.oligo_nm * 1e-9;
    let x = if self_complementary { 1.0 } else { 4.0 };
    let tm = dh * 1000.0 / (ds + R * (ct / x).ln()) - 273.15;

    let gc = s.iter().filter(|b| matches!(b, b'G' | b'C')).count() as f64 * 100.0 / n as f64;
    Some(Thermo {
        dh,
        ds,
        tm,
        gc,
        self_complementary,
    })
}

/// Tm en °C, o `None` si la secuencia no es válida.
pub fn tm(seq: &str, p: &TmParams) -> Option<f64> {
    thermo(seq, p).map(|t| t.tm)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() < 0.05
    }

    // Estos valores salen de una implementación independiente en Python con las mismas
    // fórmulas. Comprueban que el código no cambia; para validar el modelo, compara también
    // con Primer3 o con la calculadora de IDT (deben coincidir en 1–2 °C).
    #[test]
    fn default_conditions() {
        let p = TmParams::default();
        assert!(close(tm("ATGGTGAGCAAGGGCGAGGA", &p).unwrap(), 63.74));
        assert!(close(tm("GTAAAACGACGGCCAGT", &p).unwrap(), 54.70));
        assert!(close(tm("CAGGAAACAGCTATGAC", &p).unwrap(), 49.10));
    }

    #[test]
    fn self_complementary_is_detected() {
        let p = TmParams::default();
        let t = thermo("AGCTAGCTAGCTAGCTAGCT", &p).unwrap();
        assert!(t.self_complementary);
        assert!(close(t.tm, 58.10));
        assert!(
            !thermo("ATGGTGAGCAAGGGCGAGGA", &p)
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
        assert!(close(tm("ATGGTGAGCAAGGGCGAGGA", &no_mg).unwrap(), 57.75));

        let strong = TmParams {
            oligo_nm: 1000.0,
            mono_mm: 1000.0,
            mg_mm: 0.0,
            dntp_mm: 0.0,
        };
        assert!(close(tm("ATGGTGAGCAAGGGCGAGGA", &strong).unwrap(), 77.97));
    }

    #[test]
    fn more_dntp_than_mg_adds_no_divalent_effect() {
        let a = TmParams {
            mg_mm: 0.5,
            dntp_mm: 0.8,
            ..TmParams::default()
        };
        let b = TmParams {
            mg_mm: 0.0,
            dntp_mm: 0.0,
            ..TmParams::default()
        };
        let s = "ATGGTGAGCAAGGGCGAGGA";
        assert!(close(tm(s, &a).unwrap(), tm(s, &b).unwrap()));
    }

    #[test]
    fn longer_and_gc_richer_melt_higher() {
        let p = TmParams::default();
        assert!(tm("ATGGTGAGCAAGGGCGAGGA", &p).unwrap() > tm("ATGGTGAGCAAGGGC", &p).unwrap());
        assert!(tm("GCGCGCGCGCGCGCGCGCGA", &p).unwrap() > tm("ATATATATATATATATATAA", &p).unwrap());
    }

    #[test]
    fn invalid_input_gives_none() {
        let p = TmParams::default();
        assert!(tm("A", &p).is_none());
        assert!(tm("ATGNNC", &p).is_none());
        assert!(tm("", &p).is_none());
        let bad = TmParams { oligo_nm: 0.0, ..p };
        assert!(tm("ATGCATGC", &bad).is_none());
    }

    #[test]
    fn rna_u_is_read_as_t() {
        let p = TmParams::default();
        assert!(close(tm("AUGGUGAGCAAGGGCGAGGA", &p).unwrap(), 63.74));
    }
}
