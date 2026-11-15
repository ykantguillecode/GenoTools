//! Quality score conversions and fidelity calculations.

/// Convert Phred quality score to error probability.
#[inline]
pub fn phred_to_error_prob(q: u8) -> f64 {
    10.0_f64.powf(-(q as f64) / 10.0)
}

/// Convert error probability to Phred quality score.
#[inline]
pub fn error_prob_to_phred(p: f64) -> f32 {
    (-10.0 * p.log10()) as f32
}

/// Fidelity (probability of correct base) from Phred quality.
#[inline]
#[allow(dead_code)]
pub fn fidelity_from_phred(q: u8) -> f64 {
    1.0 - phred_to_error_prob(q)
}

/// Mean fidelity from a slice of Phred qualities.
#[allow(dead_code)]
pub fn mean_fidelity(qualities: &[u8]) -> f64 {
    if qualities.is_empty() {
        return 1.0;
    }
    let sum_error: f64 = qualities.iter().map(|&q| phred_to_error_prob(q)).sum();
    1.0 - sum_error / qualities.len() as f64
}

/// Mean Phred quality from a slice of Phred qualities (via error probability).
#[allow(dead_code)]
pub fn mean_phred(qualities: &[u8]) -> f32 {
    if qualities.is_empty() {
        return 0.0;
    }
    let sum_error: f64 = qualities.iter().map(|&q| phred_to_error_prob(q)).sum();
    error_prob_to_phred(sum_error / qualities.len() as f64)
}

/// Fraction of bases with Q >= threshold.
#[allow(dead_code)]
pub fn q_fraction(qualities: &[u8], threshold: u8) -> f64 {
    if qualities.is_empty() {
        return 0.0;
    }
    let count = qualities.iter().filter(|&&q| q >= threshold).count();
    count as f64 / qualities.len() as f64
}

/// Estimated errors = sum of error probabilities.
#[allow(dead_code)]
pub fn estimated_errors(qualities: &[u8]) -> f64 {
    qualities.iter().map(|&q| phred_to_error_prob(q)).sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn phred_to_error_prob_known() {
        // Q=10 -> p=0.1
        assert!((phred_to_error_prob(10) - 0.1).abs() < 1e-10);
        // Q=20 -> p=0.01
        assert!((phred_to_error_prob(20) - 0.01).abs() < 1e-10);
        // Q=30 -> p=0.001
        assert!((phred_to_error_prob(30) - 0.001).abs() < 1e-10);
        // Q=40 -> p=0.0001
        assert!((phred_to_error_prob(40) - 0.0001).abs() < 1e-10);
    }

    #[test]
    fn mean_phred_vs_arithmetic() {
        // For two bases with Q=10 and Q=20:
        // arithmetic mean = 15
        // correct mean via error prob: p1=0.1, p2=0.01 -> mean p=0.055 -> Q=-10*log10(0.055) ≈ 12.6
        let qualities = [10, 20];
        let mean_q = mean_phred(&qualities);
        assert!(mean_q < 15.0); // should be lower than arithmetic mean
        assert!((mean_q - 12.6).abs() < 0.2);
    }

    #[test]
    fn q_fraction_known() {
        let qualities = [10, 20, 30, 40];
        assert!((q_fraction(&qualities, 20) - 0.75).abs() < 1e-10); // 3 of 4 >= 20
        assert!((q_fraction(&qualities, 30) - 0.5).abs() < 1e-10); // 2 of 4 >= 30
        assert!((q_fraction(&qualities, 50) - 0.0).abs() < 1e-10); // 0 of 4 >= 50
    }

    #[test]
    fn estimated_errors_known() {
        let qualities = [10, 20]; // p=0.1 + 0.01 = 0.11
        assert!((estimated_errors(&qualities) - 0.11).abs() < 1e-10);
    }

    #[test]
    fn fidelity_from_phred_known() {
        assert!((fidelity_from_phred(10) - 0.9).abs() < 1e-10);
        assert!((fidelity_from_phred(20) - 0.99).abs() < 1e-10);
        assert!((fidelity_from_phred(30) - 0.999).abs() < 1e-10);
    }

    #[test]
    fn empty_slice_handling() {
        assert_eq!(mean_fidelity(&[]), 1.0);
        assert_eq!(mean_phred(&[]), 0.0);
        assert_eq!(q_fraction(&[], 20), 0.0);
        assert_eq!(estimated_errors(&[]), 0.0);
    }
}
