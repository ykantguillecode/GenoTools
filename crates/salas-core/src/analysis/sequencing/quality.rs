//! Phred quality conversions used while accumulating sequencing metrics.

/// Convert a Phred quality score to its error probability.
#[inline]
pub fn phred_to_error_prob(score: u8) -> f64 {
    10.0_f64.powf(-(score as f64) / 10.0)
}

/// Convert an error probability to a Phred quality score.
#[inline]
pub fn error_prob_to_phred(probability: f64) -> f32 {
    (-10.0 * probability.log10()) as f32
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn known_phred_error_probabilities() {
        assert!((phred_to_error_prob(10) - 0.1).abs() < 1e-10);
        assert!((phred_to_error_prob(20) - 0.01).abs() < 1e-10);
        assert!((phred_to_error_prob(30) - 0.001).abs() < 1e-10);
        assert!((phred_to_error_prob(40) - 0.0001).abs() < 1e-10);
    }

    #[test]
    fn converts_back_to_phred() {
        assert!((error_prob_to_phred(0.1) - 10.0).abs() < 1e-6);
        assert!((error_prob_to_phred(0.01) - 20.0).abs() < 1e-6);
    }
}
