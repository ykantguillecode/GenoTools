//! Pairwise sequence alignment: Needleman-Wunsch (global) and Smith-Waterman (local).
//!
//! Affine gap penalties. No external dependencies.

/// Substitution matrix for scoring matches/mismatches.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SubstitutionMatrix {
    /// Score for matching residues.
    pub match_score: i32,
    /// Score for mismatched residues.
    pub mismatch_score: i32,
}

impl SubstitutionMatrix {
    /// NUC.4.4 matrix for DNA (match=5, mismatch=-4).
    pub const NUC_4_4: Self = Self {
        match_score: 5,
        mismatch_score: -4,
    };

    /// Simple DNA matrix (match=1, mismatch=-1).
    pub const DNA_SIMPLE: Self = Self {
        match_score: 1,
        mismatch_score: -1,
    };

    /// BLOSUM62 matrix for proteins (simplified - uses match/mismatch only).
    /// For full BLOSUM62, use a 24x24 matrix. This is a fallback.
    pub const BLOSUM62_SIMPLE: Self = Self {
        match_score: 4,
        mismatch_score: -3,
    };

    /// Auto-detect matrix based on sequence type.
    /// Use with caution - prefers DNA matrix.
    pub const AUTO: Self = Self::NUC_4_4;

    /// Score for aligning two residues.
    pub fn score(&self, a: u8, b: u8) -> i32 {
        if a == b {
            self.match_score
        } else {
            self.mismatch_score
        }
    }
}

/// Result of a pairwise alignment.
#[derive(Clone, Debug, PartialEq)]
pub struct Alignment {
    /// Original query sequence.
    pub query: String,
    /// Original target sequence.
    pub target: String,
    /// Aligned query (with gaps).
    pub query_aligned: String,
    /// Aligned target (with gaps).
    pub target_aligned: String,
    /// Midline: '|' for match, ':' for conservative, '.' for mismatch, ' ' for gap.
    pub midline: String,
    /// Alignment score.
    pub score: i32,
    /// Percent identity (0.0-100.0).
    pub identity: f32,
    /// Percent similarity (for proteins, conservative substitutions).
    pub similarity: f32,
    /// Query start (0-based, inclusive).
    pub query_start: usize,
    /// Query end (0-based, exclusive).
    pub query_end: usize,
    /// Target start (0-based, inclusive).
    pub target_start: usize,
    /// Target end (0-based, exclusive).
    pub target_end: usize,
}

impl Alignment {
    /// Length of the aligned region (including gaps).
    pub fn aligned_len(&self) -> usize {
        self.query_aligned.len()
    }

    /// Number of matching positions.
    pub fn matches(&self) -> usize {
        self.midline.chars().filter(|&c| c == '|').count()
    }

    /// Number of mismatching positions.
    pub fn mismatches(&self) -> usize {
        self.midline.chars().filter(|&c| c == '.').count()
    }

    /// Number of gap positions.
    pub fn gaps(&self) -> usize {
        self.midline.chars().filter(|&c| c == ' ').count()
    }
}

/// Alignment mode.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AlignmentMode {
    /// Global alignment (Needleman-Wunsch).
    Global,
    /// Local alignment (Smith-Waterman).
    Local,
}

/// Configuration for pairwise alignment.
#[derive(Clone, Copy, Debug)]
pub struct AlignmentConfig {
    /// Scoring matrix.
    pub matrix: SubstitutionMatrix,
    /// Gap opening penalty (positive value, applied as negative).
    pub gap_open: i32,
    /// Gap extension penalty (positive value, applied as negative).
    pub gap_extend: i32,
    /// Alignment mode.
    pub mode: AlignmentMode,
}

impl Default for AlignmentConfig {
    fn default() -> Self {
        Self {
            matrix: SubstitutionMatrix::NUC_4_4,
            gap_open: 10,
            gap_extend: 1,
            mode: AlignmentMode::Global,
        }
    }
}

impl AlignmentConfig {
    /// Create a config for DNA global alignment.
    pub fn dna_global() -> Self {
        Self::default()
    }

    /// Create a config for DNA local alignment.
    pub fn dna_local() -> Self {
        Self {
            mode: AlignmentMode::Local,
            ..Self::default()
        }
    }

    /// Create a config for protein global alignment (BLOSUM62-like).
    pub fn protein_global() -> Self {
        Self {
            matrix: SubstitutionMatrix::BLOSUM62_SIMPLE,
            gap_open: 11,
            gap_extend: 1,
            mode: AlignmentMode::Global,
        }
    }

    /// Create a config for protein local alignment.
    pub fn protein_local() -> Self {
        Self {
            matrix: SubstitutionMatrix::BLOSUM62_SIMPLE,
            gap_open: 11,
            gap_extend: 1,
            mode: AlignmentMode::Local,
        }
    }
}

/// Traceback state.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum TraceState {
    Match,  // M: match/mismatch
    GapX,   // Ix: gap in target (horizontal)
    GapY,   // Iy: gap in query (vertical)
    None,   // For local alignment stop
}

/// Perform pairwise sequence alignment.
///
/// Returns the best alignment according to the config.
pub fn align_pairwise(query: &str, target: &str, config: &AlignmentConfig) -> Alignment {
    let query_bytes = query.as_bytes();
    let target_bytes = target.as_bytes();
    let n = query_bytes.len();
    let m = target_bytes.len();

    if n == 0 || m == 0 {
        return Alignment {
            query: query.to_owned(),
            target: target.to_owned(),
            query_aligned: query.to_owned(),
            target_aligned: target.to_owned(),
            midline: String::new(),
            score: 0,
            identity: 0.0,
            similarity: 0.0,
            query_start: 0,
            query_end: 0,
            target_start: 0,
            target_end: 0,
        };
    }

    // Full DP matrices for traceback
    // M: match/mismatch, Ix: gap in target, Iy: gap in query
    let mut m_score = vec![vec![i32::MIN; m + 1]; n + 1];
    let mut ix_score = vec![vec![i32::MIN; m + 1]; n + 1];
    let mut iy_score = vec![vec![i32::MIN; m + 1]; n + 1];
    let mut trace = vec![vec![TraceState::None; m + 1]; n + 1];

    let gap_open = -config.gap_open;
    let gap_extend = -config.gap_extend;

    // Initialize
    match config.mode {
        AlignmentMode::Global => {
            m_score[0][0] = 0;
            // First row: gaps in query (Iy)
            for i in 1..=n {
                iy_score[i][0] = gap_open + gap_extend * (i as i32 - 1);
                m_score[i][0] = i32::MIN;
                ix_score[i][0] = i32::MIN;
                trace[i][0] = TraceState::GapY;
            }
            // First column: gaps in target (Ix)
            for j in 1..=m {
                ix_score[0][j] = gap_open + gap_extend * (j as i32 - 1);
                m_score[0][j] = i32::MIN;
                iy_score[0][j] = i32::MIN;
                trace[0][j] = TraceState::GapX;
            }
            trace[0][0] = TraceState::None;
        }
        AlignmentMode::Local => {
            // Local: initialize with 0
            for i in 0..=n {
                m_score[i][0] = 0;
                ix_score[i][0] = 0;
                iy_score[i][0] = 0;
                trace[i][0] = TraceState::None;
            }
            for j in 0..=m {
                m_score[0][j] = 0;
                ix_score[0][j] = 0;
                iy_score[0][j] = 0;
                trace[0][j] = TraceState::None;
            }
        }
    }

    // Fill DP matrices
    for i in 1..=n {
        let qi = query_bytes[i - 1];
        for j in 1..=m {
            let tj = target_bytes[j - 1];
            let sub_score = config.matrix.score(qi, tj);

            // M[i][j] = max(M, Ix, Iy)[i-1][j-1] + sub_score
            let best_prev = m_score[i - 1][j - 1]
                .max(ix_score[i - 1][j - 1])
                .max(iy_score[i - 1][j - 1]);
            let m_val = if best_prev == i32::MIN {
                i32::MIN
            } else {
                best_prev + sub_score
            };
            m_score[i][j] = m_val;

            // Ix[i][j] = max(M[i][j-1] + gap_open, Ix[i][j-1] + gap_extend)
            let from_m_x = if m_score[i][j - 1] == i32::MIN {
                i32::MIN
            } else {
                m_score[i][j - 1] + gap_open
            };
            let from_ix = if ix_score[i][j - 1] == i32::MIN {
                i32::MIN
            } else {
                ix_score[i][j - 1] + gap_extend
            };

            if from_m_x >= from_ix {
                ix_score[i][j] = from_m_x;
            } else {
                ix_score[i][j] = from_ix;
            }

            // Iy[i][j] = max(M[i-1][j] + gap_open, Iy[i-1][j] + gap_extend)
            let from_m_y = if m_score[i - 1][j] == i32::MIN {
                i32::MIN
            } else {
                m_score[i - 1][j] + gap_open
            };
            let from_iy = if iy_score[i - 1][j] == i32::MIN {
                i32::MIN
            } else {
                iy_score[i - 1][j] + gap_extend
            };

            if from_m_y >= from_iy {
                iy_score[i][j] = from_m_y;
            } else {
                iy_score[i][j] = from_iy;
            }

            // Determine traceback state for the best score at [i][j]
            // We pick the best of M, Ix, Iy
            let best = m_score[i][j].max(ix_score[i][j]).max(iy_score[i][j]);
            if best == i32::MIN {
                trace[i][j] = TraceState::None;
            } else if best == m_score[i][j] {
                trace[i][j] = TraceState::Match;
            } else if best == ix_score[i][j] {
                trace[i][j] = TraceState::GapX;
            } else {
                trace[i][j] = TraceState::GapY;
            }
        }
    }

    // Find traceback start
    let (mut i, mut j, mut state) = match config.mode {
        AlignmentMode::Global => {
            // End at best of M[n][m], Ix[n][m], Iy[n][m]
            let m_end = m_score[n][m];
            let ix_end = ix_score[n][m];
            let iy_end = iy_score[n][m];

            if m_end >= ix_end && m_end >= iy_end {
                (n, m, TraceState::Match)
            } else if ix_end >= iy_end {
                (n, m, TraceState::GapX)
            } else {
                (n, m, TraceState::GapY)
            }
        }
        AlignmentMode::Local => {
            // Find maximum score in all matrices
            let mut best_score = 0;
            let mut best_i = 0;
            let mut best_j = 0;
            let mut best_state = TraceState::None;

            for ii in 0..=n {
                for jj in 0..=m {
                    if m_score[ii][jj] > best_score {
                        best_score = m_score[ii][jj];
                        best_i = ii;
                        best_j = jj;
                        best_state = TraceState::Match;
                    }
                    if ix_score[ii][jj] > best_score {
                        best_score = ix_score[ii][jj];
                        best_i = ii;
                        best_j = jj;
                        best_state = TraceState::GapX;
                    }
                    if iy_score[ii][jj] > best_score {
                        best_score = iy_score[ii][jj];
                        best_i = ii;
                        best_j = jj;
                        best_state = TraceState::GapY;
                    }
                }
            }
            (best_i, best_j, best_state)
        }
    };

    // Traceback
    let mut query_aligned = Vec::new();
    let mut target_aligned = Vec::new();
    let mut midline = Vec::new();

    let mut query_start = i;
    let mut query_end = i;
    let mut target_start = j;
    let mut target_end = j;

    while i > 0 || j > 0 {
        match state {
            TraceState::Match => {
                if i == 0 || j == 0 {
                    break;
                }
                query_aligned.push(query_bytes[i - 1]);
                target_aligned.push(target_bytes[j - 1]);

                if query_bytes[i - 1] == target_bytes[j - 1] {
                    midline.push(b'|');
                } else {
                    midline.push(b'.');
                }

                query_start = i - 1;
                target_start = j - 1;
                query_end = i;
                target_end = j;

                // Determine previous state
                let best_prev = m_score[i - 1][j - 1]
                    .max(ix_score[i - 1][j - 1])
                    .max(iy_score[i - 1][j - 1]);
                if best_prev == i32::MIN {
                    break;
                }
                if best_prev == m_score[i - 1][j - 1] {
                    state = TraceState::Match;
                } else if best_prev == ix_score[i - 1][j - 1] {
                    state = TraceState::GapX;
                } else {
                    state = TraceState::GapY;
                }
                i -= 1;
                j -= 1;
            }
            TraceState::GapX => { // gap in target (horizontal)
                if i == 0 || j == 0 {
                    break;
                }
                query_aligned.push(query_bytes[i - 1]);
                target_aligned.push(b'-');
                midline.push(b' ');

                query_start = i - 1;
                query_end = i;

                // Determine previous state for Ix
                let from_m = if m_score[i][j - 1] == i32::MIN {
                    i32::MIN
                } else {
                    m_score[i][j - 1] + gap_open
                };
                let from_ix = if ix_score[i][j - 1] == i32::MIN {
                    i32::MIN
                } else {
                    ix_score[i][j - 1] + gap_extend
                };
                if from_m >= from_ix {
                    state = TraceState::Match;
                } else {
                    state = TraceState::GapX;
                }
                j -= 1;
            }
            TraceState::GapY => { // gap in query (vertical)
                if i == 0 || j == 0 {
                    break;
                }
                query_aligned.push(b'-');
                target_aligned.push(target_bytes[j - 1]);
                midline.push(b' ');

                target_start = j - 1;
                target_end = j;

                // Determine previous state for Iy
                let from_m = if m_score[i - 1][j] == i32::MIN {
                    i32::MIN
                } else {
                    m_score[i - 1][j] + gap_open
                };
                let from_iy = if iy_score[i - 1][j] == i32::MIN {
                    i32::MIN
                } else {
                    iy_score[i - 1][j] + gap_extend
                };
                if from_m >= from_iy {
                    state = TraceState::Match;
                } else {
                    state = TraceState::GapY;
                }
                i -= 1;
            }
            TraceState::None => break,
        }

        // For local alignment, stop at 0
        if config.mode == AlignmentMode::Local {
            if state == TraceState::Match && m_score[i][j] == 0 {
                break;
            }
            if state == TraceState::GapX && ix_score[i][j] == 0 {
                break;
            }
            if state == TraceState::GapY && iy_score[i][j] == 0 {
                break;
            }
        }
    }

    // Reverse to get correct order
    query_aligned.reverse();
    target_aligned.reverse();
    midline.reverse();

    let query_aligned_str = String::from_utf8(query_aligned).unwrap();
    let target_aligned_str = String::from_utf8(target_aligned).unwrap();
    let midline_str = String::from_utf8(midline).unwrap();

    let aligned_len = query_aligned_str.len();
    let matches = midline_str.chars().filter(|&c| c == '|').count();
    let identity = if aligned_len > 0 {
        matches as f32 * 100.0 / aligned_len as f32
    } else {
        0.0
    };

    // For similarity, count ':' as similar (simplified - treat as match for now)
    let similarity = identity; // Placeholder for protein conservative substitutions

    let final_score = match config.mode {
        AlignmentMode::Global => {
            m_score[n][m].max(ix_score[n][m]).max(iy_score[n][m])
        }
        AlignmentMode::Local => {
            // Best score found during traceback
            let mut best = 0;
            for ii in 0..=n {
                for jj in 0..=m {
                    best = best
                        .max(m_score[ii][jj])
                        .max(ix_score[ii][jj])
                        .max(iy_score[ii][jj]);
                }
            }
            best
        }
    };

    Alignment {
        query: query.to_owned(),
        target: target.to_owned(),
        query_aligned: query_aligned_str,
        target_aligned: target_aligned_str,
        midline: midline_str,
        score: final_score,
        identity,
        similarity,
        query_start,
        query_end,
        target_start,
        target_end,
    }
}

/// Convenience function for global DNA alignment.
pub fn align_global_dna(query: &str, target: &str) -> Alignment {
    align_pairwise(query, target, &AlignmentConfig::dna_global())
}

/// Convenience function for local DNA alignment.
pub fn align_local_dna(query: &str, target: &str) -> Alignment {
    align_pairwise(query, target, &AlignmentConfig::dna_local())
}

/// Convenience function for global protein alignment.
pub fn align_global_protein(query: &str, target: &str) -> Alignment {
    align_pairwise(query, target, &AlignmentConfig::protein_global())
}

/// Convenience function for local protein alignment.
pub fn align_local_protein(query: &str, target: &str) -> Alignment {
    align_pairwise(query, target, &AlignmentConfig::protein_local())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn global_identical_sequences() {
        let a = align_global_dna("ACGT", "ACGT");
        assert_eq!(a.score, 20); // 4 * 5
        assert_eq!(a.identity, 100.0);
        assert_eq!(a.query_aligned, "ACGT");
        assert_eq!(a.target_aligned, "ACGT");
        assert_eq!(a.midline, "||||");
    }

    #[test]
    fn global_with_mismatch() {
        let a = align_global_dna("ACGT", "ACGA");
        assert_eq!(a.score, 11); // 3*5 + (-4) = 11
        assert_eq!(a.identity, 75.0);
        assert_eq!(a.midline, "|||.");
    }

    #[test]
    fn global_with_gap() {
        let a = align_global_dna("ACGT", "ACGGT");
        // With gap penalties, should introduce a gap
        assert!(a.gaps() > 0);
    }

    #[test]
    fn local_finds_subsequence() {
        let query = "AAAACCCC";
        let target = "CCCC";
        let a = align_local_dna(query, target);
        assert_eq!(a.identity, 100.0);
        assert_eq!(a.query_aligned, "CCCC");
        assert_eq!(a.target_aligned, "CCCC");
    }

    #[test]
    fn local_partial_match() {
        let query = "ACGTACGT";
        let target = "CGT";
        let a = align_local_dna(query, target);
        assert_eq!(a.identity, 100.0);
        assert_eq!(a.target_aligned, "CGT");
    }

    #[test]
    fn empty_sequences() {
        let a = align_global_dna("", "ACGT");
        assert_eq!(a.score, 0);
        assert_eq!(a.identity, 0.0);

        let a = align_global_dna("ACGT", "");
        assert_eq!(a.score, 0);
        assert_eq!(a.identity, 0.0);
    }

    #[test]
    fn protein_global() {
        let a = align_global_protein("ACDE", "ACDE");
        assert_eq!(a.identity, 100.0);
        assert_eq!(a.score, 16); // 4 * 4
    }

    #[test]
    fn gap_penalties_work() {
        let config = AlignmentConfig {
            matrix: SubstitutionMatrix::DNA_SIMPLE,
            gap_open: 5,
            gap_extend: 1,
            mode: AlignmentMode::Global,
        };
        let a = align_pairwise("AAAA", "AA", &config);
        // With high gap_open, might prefer mismatches over gaps
        assert!(a.gaps() <= 2);
    }
}