//! Estructuras secundarias de oligos: autodímeros, dímeros cruzados y horquillas.
//!
//! ΔG°37 por vecino más próximo con la tabla de `tm.rs`. Es una estimación, no un veredicto:
//! sin bucles internos, bultos, extremos colgantes ni apilamiento coaxial.
// shortcut: ΔG at 1 M NaCl, no salt correction; revisit if users compare with IDT

use super::tm::{nn, terminal};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Structure {
    /// ΔG°37 en kcal/mol.
    pub dg: f64,
    pub three_prime: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Severity {
    Ok,
    Watch,
    Bad,
}

/// Umbrales de trabajo habituales (IDT/Premier): −6 kcal/mol interno, −3 kcal/mol en el 3′.
pub fn severity(s: &Structure) -> Severity {
    if s.dg <= -6.0 || (s.dg <= -3.0 && s.three_prime) {
        Severity::Bad
    } else if s.dg <= -3.0 {
        Severity::Watch
    } else {
        Severity::Ok
    }
}

fn clean(seq: &str) -> Option<Vec<u8>> {
    let bases: Vec<u8> = seq
        .bytes()
        .map(|b| match b.to_ascii_uppercase() {
            b'U' => b'T',
            other => other,
        })
        .collect();

    (bases.len() >= 4 && bases.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')))
        .then_some(bases)
}

fn pairs(x: u8, y: u8) -> bool {
    matches!(
        (x, y),
        (b'A', b'T') | (b'T', b'A') | (b'C', b'G') | (b'G', b'C')
    )
}

fn dg(dh: f64, ds: f64) -> f64 {
    dh - 310.15 * ds / 1000.0
}

/// ΔH y ΔS de los apilamientos de `stem` (5′→3′ de una hebra).
fn stacks(stem: &[u8]) -> (f64, f64) {
    stem.windows(2).fold((0.0, 0.0), |(dh, ds), w| {
        let (h, s) = nn(w[0], w[1]);
        (dh + h, ds + s)
    })
}

fn duplex(a: &[u8], b: &[u8]) -> Option<Structure> {
    let mut best: Option<Structure> = None;

    // a[i] se aparea con b[d - i] (antiparalelo).
    for d in 0..a.len() + b.len() - 1 {
        let lo = d.saturating_sub(b.len() - 1);
        let hi = d.min(a.len() - 1);
        let mut i = lo;

        while i <= hi {
            if !pairs(a[i], b[d - i]) {
                i += 1;
                continue;
            }

            let start = i;

            while i <= hi && pairs(a[i], b[d - i]) {
                i += 1;
            }

            let end = i - 1;

            if end == start {
                continue;
            }

            let (mut dh, mut ds) = stacks(&a[start..=end]);

            for base in [a[start], a[end]] {
                let (h, s) = terminal(base);
                dh += h;
                ds += s;
            }

            let candidate = Structure {
                dg: dg(dh, ds),
                three_prime: end == a.len() - 1 || d - start == b.len() - 1,
            };

            if best.is_none_or(|current| candidate.dg < current.dg) {
                best = Some(candidate);
            }
        }
    }

    best
}

pub fn self_dimer(primer: &str) -> Option<Structure> {
    let a = clean(primer)?;
    duplex(&a, &a)
}

pub fn cross_dimer(a: &str, b: &str) -> Option<Structure> {
    duplex(&clean(a)?, &clean(b)?)
}

/// ΔG del bucle por tamaño (SantaLucia y Hicks 2004, Primer3: ΔH = 0).
fn loop_dg(n: usize) -> f64 {
    match n {
        3 | 4 => 3.5,
        5 => 3.3,
        6 => 4.0,
        7 => 4.2,
        8 => 4.3,
        9 => 4.5,
        10 => 4.6,
        _ => 4.6 + 2.44 * 1.987e-3 * 310.15 * (n as f64 / 10.0).ln(),
    }
}

pub fn hairpin(primer: &str) -> Option<Structure> {
    let s = clean(primer)?;
    let mut best: Option<Structure> = None;

    for i in 0..s.len() {
        for j in i + 4..s.len() {
            if !pairs(s[i], s[j]) {
                continue;
            }

            // Extiende el tallo hacia fuera mientras haya complementariedad.
            let (mut lo, mut hi) = (i, j);

            while lo > 0 && hi + 1 < s.len() && pairs(s[lo - 1], s[hi + 1]) {
                lo -= 1;
                hi += 1;
            }

            if hi == j {
                continue; // un solo par: sin apilamiento
            }

            let (dh, ds) = stacks(&s[lo..=i]);

            let candidate = Structure {
                dg: dg(dh, ds) + loop_dg(j - i - 1),
                three_prime: hi == s.len() - 1,
            };

            if best.is_none_or(|current| candidate.dg < current.dg) {
                best = Some(candidate);
            }
        }
    }

    best
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check(s: Option<Structure>, dg: f64, three_prime: Option<bool>) {
        let s = s.expect("estructura");
        assert!((s.dg - dg).abs() < 0.05, "{} vs {dg}", s.dg);
        if let Some(t) = three_prime {
            assert_eq!(s.three_prime, t);
        }
    }

    #[test]
    fn dimers() {
        check(self_dimer("GAATTC"), -3.59, Some(true));
        check(self_dimer("ACGTACGT"), -8.68, Some(true));
        assert!(self_dimer("AAAAAAAAAA").is_none());
        check(cross_dimer("AAAAAAAAAA", "TTTTTTTTTT"), -7.08, Some(true));
        check(cross_dimer("AAAAACCCCC", "AAAAAGGGGG"), -5.38, Some(true));
        check(self_dimer("ATGGTGAGCAAGGGCGAGGA"), -0.30, Some(false));
        assert!(self_dimer("ACGNACGT").is_none());
        assert_eq!(self_dimer("gaattc"), self_dimer("GAATTC"));
    }

    #[test]
    fn hairpins() {
        check(hairpin("GCGCAAAAGCGC"), -3.13, Some(true));
        check(hairpin("GGGGAAAACCCC"), -1.98, None);
        check(hairpin("CCCCTTTTTTGGGG"), -1.48, None);
        check(hairpin("ACGTACGTAC"), 2.05, None);
        assert!(hairpin("AAAAAAAAAA").is_none());
    }

    #[test]
    fn severities() {
        let s = |dg, three_prime| severity(&Structure { dg, three_prime });
        assert_eq!(s(-6.5, false), Severity::Bad);
        assert_eq!(s(-3.5, true), Severity::Bad);
        assert_eq!(s(-3.5, false), Severity::Watch);
        assert_eq!(s(-1.0, false), Severity::Ok);
    }
}
