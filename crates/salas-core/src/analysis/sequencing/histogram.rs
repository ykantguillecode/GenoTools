//! Histograms accumulated while reading sequencing files.

/// Number of one-base bins before read lengths switch to ten-base bins.
pub const LENGTH_1BP_BINS: usize = 1001;

/// Inclusive length range represented by a bin in a flattened length histogram.
pub fn length_bin_bounds(index: usize) -> (usize, usize) {
    if index < LENGTH_1BP_BINS {
        (index, index)
    } else {
        let start = LENGTH_1BP_BINS + (index - LENGTH_1BP_BINS) * 10;
        (start, start + 9)
    }
}

/// Human-readable label for a bin in a flattened length histogram.
pub fn length_bin_label(index: usize) -> String {
    let (start, end) = length_bin_bounds(index);
    if start == end {
        start.to_string()
    } else {
        format!("{start}-{end}")
    }
}

/// Quality histogram: fixed 94 bins for Phred scores 0..=93.
#[derive(Debug, Clone)]
pub struct QualityHistogram {
    pub bins: [u64; 94],
    pub total: u64,
}

impl Default for QualityHistogram {
    fn default() -> Self {
        Self::new()
    }
}

impl QualityHistogram {
    pub fn new() -> Self {
        Self {
            bins: [0; 94],
            total: 0,
        }
    }

    pub fn add(&mut self, score: u8) {
        if let Some(bin) = self.bins.get_mut(score as usize) {
            *bin += 1;
            self.total += 1;
        }
    }
}

/// GC histogram: 101 bins for 0..=100 %.
#[derive(Debug, Clone)]
pub struct GcHistogram {
    pub bins: [u64; 101],
    pub total: u64,
}

impl Default for GcHistogram {
    fn default() -> Self {
        Self::new()
    }
}

impl GcHistogram {
    pub fn new() -> Self {
        Self {
            bins: [0; 101],
            total: 0,
        }
    }

    pub fn add(&mut self, gc_percent: f64) {
        let bin = (gc_percent.round() as usize).min(100);
        self.bins[bin] += 1;
        self.total += 1;
    }
}

/// Read-length histogram: 1 bp bins up to 1000, then 10 bp bins, plus overflow.
#[derive(Debug, Clone)]
pub struct LengthHistogram {
    pub bins_1bp: [u64; LENGTH_1BP_BINS],
    pub bins_10bp: Vec<u64>,
    pub overflow: u64,
    pub total: u64,
}

impl LengthHistogram {
    pub fn new(max_bins_10bp: usize) -> Self {
        Self {
            bins_1bp: [0; LENGTH_1BP_BINS],
            bins_10bp: vec![0; max_bins_10bp],
            overflow: 0,
            total: 0,
        }
    }

    pub fn add(&mut self, length: usize) {
        self.total += 1;

        if length < LENGTH_1BP_BINS {
            self.bins_1bp[length] += 1;
            return;
        }

        let bin = (length - LENGTH_1BP_BINS) / 10;
        if let Some(count) = self.bins_10bp.get_mut(bin) {
            *count += 1;
        } else {
            self.overflow += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quality_scores_are_counted_by_bin() {
        let mut histogram = QualityHistogram::new();
        histogram.add(10);
        histogram.add(20);
        histogram.add(20);
        histogram.add(30);

        assert_eq!(histogram.total, 4);
        assert_eq!(histogram.bins[20], 2);
    }

    #[test]
    fn out_of_range_quality_is_ignored() {
        let mut histogram = QualityHistogram::new();
        histogram.add(94);
        assert_eq!(histogram.total, 0);
    }

    #[test]
    fn gc_percentages_are_rounded() {
        let mut histogram = GcHistogram::new();
        histogram.add(50.4);
        histogram.add(50.6);
        assert_eq!(histogram.bins[50], 1);
        assert_eq!(histogram.bins[51], 1);
    }

    #[test]
    fn lengths_are_counted_in_one_and_ten_base_bins() {
        let mut histogram = LengthHistogram::new(100);
        histogram.add(100);
        histogram.add(100);
        histogram.add(2000);

        assert_eq!(histogram.total, 3);
        assert_eq!(histogram.bins_1bp[100], 2);
        assert_eq!(histogram.bins_10bp[99], 1);
    }

    #[test]
    fn length_bin_bounds_match_the_histogram_layout() {
        assert_eq!(length_bin_bounds(0), (0, 0));
        assert_eq!(length_bin_bounds(1000), (1000, 1000));
        assert_eq!(length_bin_bounds(1001), (1001, 1010));
        assert_eq!(length_bin_bounds(1002), (1011, 1020));
        assert_eq!(length_bin_label(1001), "1001-1010");
    }

    #[test]
    fn long_lengths_count_overflow() {
        let mut histogram = LengthHistogram::new(1);
        histogram.add(2000);
        assert_eq!(histogram.bins_10bp[0], 0);
        assert_eq!(histogram.overflow, 1);
    }
}
