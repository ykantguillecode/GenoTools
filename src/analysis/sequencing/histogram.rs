//! Histogram data structures for sequencing metrics.

use std::fmt;

/// Generic histogram with fixed bins.
#[derive(Debug, Clone, Default)]
#[allow(dead_code)]
pub struct Histogram {
    pub bins: Vec<u64>,
    pub min: Option<f64>,
    pub max: Option<f64>,
    pub sum: f64,
    pub count: u64,
}

impl Histogram {
    /// Create a histogram with the given number of bins covering [0, max).
    #[allow(dead_code)]
    pub fn new(num_bins: usize, _max: f64) -> Self {
        Self {
            bins: vec![0; num_bins],
            min: None,
            max: None,
            sum: 0.0,
            count: 0,
        }
    }

    /// Add a value to the histogram.
    #[allow(dead_code)]
    pub fn add(&mut self, value: f64) {
        self.count += 1;
        self.sum += value;
        self.min = Some(self.min.map_or(value, |m| m.min(value)));
        self.max = Some(self.max.map_or(value, |m| m.max(value)));

        let max_val = self.max.unwrap_or(1.0).max(1.0);
        let bin_index = (((value / max_val) * self.bins.len() as f64).floor() as usize)
            .min(self.bins.len() - 1);
        self.bins[bin_index] += 1;
    }

    /// Add a value with explicit bin index (for pre-binned data).
    #[allow(dead_code)]
    pub fn add_to_bin(&mut self, bin_index: usize) {
        if bin_index < self.bins.len() {
            self.bins[bin_index] += 1;
        }
    }

    /// Total count.
    #[allow(dead_code)]
    pub fn total(&self) -> u64 {
        self.count
    }

    /// Mean value.
    #[allow(dead_code)]
    pub fn mean(&self) -> f64 {
        if self.count == 0 {
            0.0
        } else {
            self.sum / self.count as f64
        }
    }

    /// Median from histogram bins (approximate).
    #[allow(dead_code)]
    pub fn median(&self) -> f64 {
        if self.count == 0 {
            return 0.0;
        }
        let mid = self.count.div_ceil(2);
        let mut cum = 0;
        for (i, &bin) in self.bins.iter().enumerate() {
            cum += bin;
            if cum >= mid {
                // Linear interpolation within bin
                let bin_start = (i as f64 / self.bins.len() as f64) * self.max.unwrap_or(1.0);
                let bin_end = ((i + 1) as f64 / self.bins.len() as f64) * self.max.unwrap_or(1.0);
                return bin_start + (bin_end - bin_start) * 0.5;
            }
        }
        self.max.unwrap_or(0.0)
    }

    /// Percentile from histogram bins (approximate).
    #[allow(dead_code)]
    pub fn percentile(&self, p: f64) -> f64 {
        if self.count == 0 {
            return 0.0;
        }
        let target = (p * self.count as f64).ceil() as u64;
        let mut cum = 0;
        for (i, &bin) in self.bins.iter().enumerate() {
            cum += bin;
            if cum >= target {
                let bin_start = (i as f64 / self.bins.len() as f64) * self.max.unwrap_or(1.0);
                let bin_end = ((i + 1) as f64 / self.bins.len() as f64) * self.max.unwrap_or(1.0);
                return bin_start + (bin_end - bin_start) * 0.5;
            }
        }
        self.max.unwrap_or(0.0)
    }
}

/// Quality histogram: fixed 94 bins for Q 0..=93.
#[derive(Debug, Clone)]
pub struct QualityHistogram {
    pub bins: [u64; 94],
    pub total: u64,
}

impl Default for QualityHistogram {
    fn default() -> Self {
        Self {
            bins: [0; 94],
            total: 0,
        }
    }
}

impl QualityHistogram {
    #[allow(dead_code)]
    pub fn new() -> Self {
        Self::default()
    }

    #[allow(dead_code)]
    pub fn add(&mut self, q: u8) {
        if (q as usize) < self.bins.len() {
            self.bins[q as usize] += 1;
            self.total += 1;
        }
    }

    #[allow(dead_code)]
    pub fn q_fraction(&self, threshold: u8) -> f64 {
        if self.total == 0 {
            return 0.0;
        }
        let count: u64 = self.bins[threshold as usize..].iter().sum();
        count as f64 / self.total as f64
    }

    #[allow(dead_code)]
    pub fn mean_phred(&self) -> f32 {
        if self.total == 0 {
            return 0.0;
        }
        let sum_error: f64 = self
            .bins
            .iter()
            .enumerate()
            .map(|(q, &count)| count as f64 * super::quality::phred_to_error_prob(q as u8))
            .sum();
        super::quality::error_prob_to_phred(sum_error / self.total as f64)
    }
}

/// GC histogram: 101 bins for 0..=100%.
#[derive(Debug, Clone)]
pub struct GcHistogram {
    pub bins: [u64; 101],
    pub total: u64,
}

impl Default for GcHistogram {
    fn default() -> Self {
        Self {
            bins: [0; 101],
            total: 0,
        }
    }
}

impl GcHistogram {
    #[allow(dead_code)]
    pub fn new() -> Self {
        Self::default()
    }

    #[allow(dead_code)]
    pub fn add(&mut self, gc_percent: f64) {
        let bin = (gc_percent.round() as usize).min(100);
        self.bins[bin] += 1;
        self.total += 1;
    }
}

/// Length histogram: bins of 1bp up to 1000, then 10bp bins, plus overflow.
#[derive(Debug, Clone)]
pub struct LengthHistogram {
    pub bins_1bp: [u64; 1001], // 0..=1000
    pub bins_10bp: Vec<u64>,   // 1001+
    pub overflow: u64,         // beyond bins_10bp capacity
    pub total: u64,
    pub min: Option<usize>,
    pub max: Option<usize>,
    pub sum: u64,
}

impl Default for LengthHistogram {
    fn default() -> Self {
        Self {
            bins_1bp: [0; 1001],
            bins_10bp: vec![0; 10000],
            overflow: 0,
            total: 0,
            min: None,
            max: None,
            sum: 0,
        }
    }
}

impl LengthHistogram {
    pub fn new(max_bins_10bp: usize) -> Self {
        Self {
            bins_1bp: [0; 1001],
            bins_10bp: vec![0; max_bins_10bp],
            overflow: 0,
            total: 0,
            min: None,
            max: None,
            sum: 0,
        }
    }

    pub fn add(&mut self, length: usize) {
        self.total += 1;
        self.sum += length as u64;
        self.min = Some(self.min.map_or(length, |m| m.min(length)));
        self.max = Some(self.max.map_or(length, |m| m.max(length)));

        if length <= 1000 {
            self.bins_1bp[length] += 1;
        } else {
            let idx = (length - 1001) / 10;
            if idx < self.bins_10bp.len() {
                self.bins_10bp[idx] += 1;
            } else {
                self.overflow += 1;
            }
        }
    }

    #[allow(dead_code)]
    pub fn mean(&self) -> f64 {
        if self.total == 0 {
            0.0
        } else {
            self.sum as f64 / self.total as f64
        }
    }

    #[allow(dead_code)]
    pub fn median(&self) -> usize {
        if self.total == 0 {
            return 0;
        }
        let mid = self.total.div_ceil(2);
        let mut cum = 0;

        // Check 1bp bins
        for (i, &bin) in self.bins_1bp.iter().enumerate() {
            cum += bin;
            if cum >= mid {
                return i;
            }
        }

        // Check 10bp bins
        for (i, &bin) in self.bins_10bp.iter().enumerate() {
            cum += bin;
            if cum >= mid {
                return 1001 + i * 10 + 5; // midpoint of bin
            }
        }

        self.max.unwrap_or(0)
    }
}

impl fmt::Display for QualityHistogram {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for (q, &count) in self.bins.iter().enumerate() {
            if count > 0 {
                writeln!(f, "Q{:3}: {}", q, count)?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quality_histogram_basic() {
        let mut h = QualityHistogram::new();
        h.add(10);
        h.add(20);
        h.add(20);
        h.add(30);
        assert_eq!(h.total, 4);
        assert!((h.q_fraction(20) - 0.75).abs() < 1e-10);
    }

    #[test]
    fn gc_histogram_basic() {
        let mut h = GcHistogram::new();
        h.add(50.0);
        h.add(60.0);
        assert_eq!(h.total, 2);
    }

    #[test]
    fn length_histogram_basic() {
        let mut h = LengthHistogram::new(100);
        h.add(100);
        h.add(100);
        h.add(2000);
        assert_eq!(h.total, 3);
        assert!((h.mean() - 733.3333333333333).abs() < 1e-10);
        assert_eq!(h.min, Some(100));
        assert_eq!(h.max, Some(2000));
        assert_eq!(h.median(), 100);
    }

    #[test]
    fn length_histogram_median() {
        let mut h = LengthHistogram::new(100);
        for i in 1..=100 {
            h.add(i);
        }
        // median should be around 50
        assert!((h.median() as f64 - 50.0).abs() < 2.0);
    }
}
