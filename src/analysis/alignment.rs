//! Pairwise sequence alignment: Needleman-Wunsch (global) and Smith-Waterman (local).
//!
//! Affine gap penalties. No external dependencies.

use std::sync::atomic::AtomicBool;

/// Substitution matrix for scoring matches/mismatches.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SubstitutionMatrix {
    /// Score for matching residues (used for simple matrices).
    pub match_score: i32,
    /// Score for mismatched residues (used for simple matrices).
    pub mismatch_score: i32,
    /// Optional full 24x24 matrix for proteins (e.g., BLOSUM62).
    /// If present, `score_full` should be used instead of `score`.
    pub full: Option<&'static FullMatrix>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FullMatrix {
    pub scores: [[i32; 24]; 24],
    /// Maps amino acid byte to matrix index (0-23), 255 = invalid.
    pub aa_to_index: [u8; 256],
}

impl SubstitutionMatrix {
    /// NUC.4.4 matrix for DNA (match=5, mismatch=-4).
    pub const NUC_4_4: Self = Self {
        match_score: 5,
        mismatch_score: -4,
        full: None,
    };

    /// Simple DNA matrix (match=1, mismatch=-1).
    pub const DNA_SIMPLE: Self = Self {
        match_score: 1,
        mismatch_score: -1,
        full: None,
    };

    /// BLOSUM62 matrix for proteins (simplified - uses match/mismatch only).
    /// For full BLOSUM62 with conservative substitutions, use `BLOSUM62_FULL`.
    pub const BLOSUM62_SIMPLE: Self = Self {
        match_score: 4,
        mismatch_score: -3,
        full: None,
    };

    /// Full BLOSUM62 matrix for proteins with conservative substitutions.
    pub const BLOSUM62_FULL: Self = Self {
        match_score: 4,
        mismatch_score: -3,
        full: Some(&BLOSUM62),
    };

    /// Score for aligning two residues using simple match/mismatch.
    pub fn score(&self, a: u8, b: u8) -> i32 {
        if a == b {
            self.match_score
        } else {
            self.mismatch_score
        }
    }

    /// Score using full matrix if available, otherwise falls back to simple.
    pub fn score_full(&self, a: u8, b: u8) -> i32 {
        if let Some(full) = self.full {
            let ia = full.aa_to_index[a as usize];
            let ib = full.aa_to_index[b as usize];
            if ia != 255 && ib != 255 {
                return full.scores[ia as usize][ib as usize];
            }
        }
        self.score(a, b)
    }

    /// Check if two residues are a conservative substitution (positive BLOSUM62 score, not identical).
    pub fn is_conservative(&self, a: u8, b: u8) -> bool {
        if let Some(full) = self.full {
            let ia = full.aa_to_index[a as usize];
            let ib = full.aa_to_index[b as usize];
            if ia != 255 && ib != 255 && ia != ib {
                return full.scores[ia as usize][ib as usize] > 0;
            }
        }
        false
    }
}

/// BLOSUM62 full substitution matrix (24 amino acids + B, Z, X, *).
/// Order: A, R, N, D, C, Q, E, G, H, I, L, K, M, F, P, S, T, W, Y, V, B, Z, X, *
const BLOSUM62: FullMatrix = FullMatrix {
    scores: [
        // A    R    N    D    C    Q    E    G    H    I    L    K    M    F    P    S    T    W    Y    V    B    Z    X    *
        [
            4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0, -2, -1, 0, -4,
        ], // A
        [
            -1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3, -1, 0, -1, -4,
        ], // R
        [
            -2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3, 4, 0, -1, -4,
        ], // N
        [
            -2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3, 4, 1, -1, -4,
        ], // D
        [
            0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3,
            -1, -4,
        ], // C
        [
            -1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2, 0, 3, -1, -4,
        ], // Q
        [
            -1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1, -4,
        ], // E
        [
            0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3, -1, -2, -1,
            -4,
        ], // G
        [
            -2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3, 0, 0, -1, -4,
        ], // H
        [
            -1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3, -3, -3, -1,
            -4,
        ], // I
        [
            -1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1, -4, -3, -1,
            -4,
        ], // L
        [
            -1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2, 0, 1, -1, -4,
        ], // K
        [
            -1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1, -3, -1, -1,
            -4,
        ], // M
        [
            -2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1, -3, -3, -1,
            -4,
        ], // F
        [
            -1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2, -2, -1,
            -2, -4,
        ], // P
        [
            1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2, 0, 0, -1, -4,
        ], // S
        [
            0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0, -1, -1, -1,
            -4,
        ], // T
        [
            -3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3, -3, -2,
            -4, -4,
        ], // W
        [
            -2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1, -2, -2, -1,
            -4,
        ], // Y
        [
            0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4, -3, -2, -1,
            -4,
        ], // V
        [
            -2, -1, 4, 4, -3, 0, 1, -1, 0, -3, -4, 0, -3, -3, -2, 0, -1, -3, -2, -3, 4, 1, -1, -4,
        ], // B (D/N)
        [
            -1, 0, 0, 1, -3, 3, 4, -2, 0, -3, -3, 1, -1, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1, -4,
        ], // Z (E/Q)
        [
            0, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2, -1, -1, -2, -1, -1, -1, -1,
            -1, -4,
        ], // X (any)
        [
            -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4,
            -4, 1,
        ], // * (stop)
    ],
    aa_to_index: {
        let mut map = [255u8; 256];
        // Standard amino acids
        map[b'A' as usize] = 0;
        map[b'a' as usize] = 0;
        map[b'R' as usize] = 1;
        map[b'r' as usize] = 1;
        map[b'N' as usize] = 2;
        map[b'n' as usize] = 2;
        map[b'D' as usize] = 3;
        map[b'd' as usize] = 3;
        map[b'C' as usize] = 4;
        map[b'c' as usize] = 4;
        map[b'Q' as usize] = 5;
        map[b'q' as usize] = 5;
        map[b'E' as usize] = 6;
        map[b'e' as usize] = 6;
        map[b'G' as usize] = 7;
        map[b'g' as usize] = 7;
        map[b'H' as usize] = 8;
        map[b'h' as usize] = 8;
        map[b'I' as usize] = 9;
        map[b'i' as usize] = 9;
        map[b'L' as usize] = 10;
        map[b'l' as usize] = 10;
        map[b'K' as usize] = 11;
        map[b'k' as usize] = 11;
        map[b'M' as usize] = 12;
        map[b'm' as usize] = 12;
        map[b'F' as usize] = 13;
        map[b'f' as usize] = 13;
        map[b'P' as usize] = 14;
        map[b'p' as usize] = 14;
        map[b'S' as usize] = 15;
        map[b's' as usize] = 15;
        map[b'T' as usize] = 16;
        map[b't' as usize] = 16;
        map[b'W' as usize] = 17;
        map[b'w' as usize] = 17;
        map[b'Y' as usize] = 18;
        map[b'y' as usize] = 18;
        map[b'V' as usize] = 19;
        map[b'v' as usize] = 19;
        // Ambiguous
        map[b'B' as usize] = 20;
        map[b'b' as usize] = 20;
        map[b'Z' as usize] = 21;
        map[b'z' as usize] = 21;
        map[b'X' as usize] = 22;
        map[b'x' as usize] = 22;
        map[b'*' as usize] = 23;
        map
    },
};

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
    /// True when conservative substitutions make similarity differ from identity.
    ///
    /// DNA matrices have no conservative substitutions, so both percentages are
    /// the same and the UI must not present them as two different measures.
    pub fn has_distinct_similarity(&self) -> bool {
        self.similarity > self.identity + 0.05
    }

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
    /// Create a config for DNA global alignment (tests).
    #[cfg(test)]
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

    /// Create a config for protein global alignment (BLOSUM62-like, tests).
    #[cfg(test)]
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
    Match, // M: match/mismatch
    GapX,  // Ix: gap in target (horizontal)
    GapY,  // Iy: gap in query (vertical)
    None,  // For local alignment stop
}

/// Perform pairwise sequence alignment.
///
/// Returns the best alignment according to the config.
pub fn align_pairwise(query: &str, target: &str, config: &AlignmentConfig) -> Alignment {
    align_pairwise_impl(query, target, config, None).expect("sin cancelación, el trabajo termina")
}

/// Variante cancelable usada por los trabajos en segundo plano.
///
/// Comprueba el token mientras rellena la matriz y durante el traceback,
/// para que cancelar no espere al final de un DP grande.
pub(crate) fn align_pairwise_cancellable(
    query: &str,
    target: &str,
    config: &AlignmentConfig,
    cancel: &AtomicBool,
) -> Option<Alignment> {
    align_pairwise_impl(query, target, config, Some(cancel))
}

fn align_pairwise_impl(
    query: &str,
    target: &str,
    config: &AlignmentConfig,
    cancel: Option<&AtomicBool>,
) -> Option<Alignment> {
    let query_bytes = query.as_bytes();
    let target_bytes = target.as_bytes();
    let n = query_bytes.len();
    let m = target_bytes.len();

    if n == 0 || m == 0 {
        return Some(Alignment {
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
        });
    }

    check_cancel(cancel)?;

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
            // First row: target empty, so every query residue is a gap in target.
            for i in 1..=n {
                iy_score[i][0] = gap_open + gap_extend * (i as i32 - 1);
                m_score[i][0] = i32::MIN;
                ix_score[i][0] = i32::MIN;
                trace[i][0] = TraceState::GapX;
            }
            // First column: query empty, so every target residue is a gap in query.
            for j in 1..=m {
                ix_score[0][j] = gap_open + gap_extend * (j as i32 - 1);
                m_score[0][j] = i32::MIN;
                iy_score[0][j] = i32::MIN;
                trace[0][j] = TraceState::GapY;
            }
            trace[0][0] = TraceState::None;
        }
        AlignmentMode::Local => {
            // Local: M starts at 0; gap borders stay MIN so no gap opens for free.
            for i in 0..=n {
                m_score[i][0] = 0;
                trace[i][0] = TraceState::None;
            }
            for j in 0..=m {
                m_score[0][j] = 0;
                trace[0][j] = TraceState::None;
            }
        }
    }

    // Fill DP matrices
    for i in 1..=n {
        if i % 32 == 0 {
            check_cancel(cancel)?;
        }
        let qi = query_bytes[i - 1];
        for j in 1..=m {
            let tj = target_bytes[j - 1];
            let sub_score = config.matrix.score_full(qi, tj);

            // M[i][j] = max(M, Ix, Iy)[i-1][j-1] + sub_score
            let best_prev = m_score[i - 1][j - 1]
                .max(ix_score[i - 1][j - 1])
                .max(iy_score[i - 1][j - 1]);
            let mut m_val = if best_prev == i32::MIN {
                i32::MIN
            } else {
                best_prev + sub_score
            };
            if config.mode == AlignmentMode::Local {
                m_val = m_val.max(0);
            }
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
                trace[i][j] = TraceState::GapY;
            } else {
                trace[i][j] = TraceState::GapX;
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
                (n, m, TraceState::GapY)
            } else {
                (n, m, TraceState::GapX)
            }
        }
        AlignmentMode::Local => {
            // Find maximum score in all matrices
            let mut best_score = 0;
            let mut best_i = 0;
            let mut best_j = 0;
            let mut best_state = TraceState::None;

            for ii in 0..=n {
                if ii % 64 == 0 {
                    check_cancel(cancel)?;
                }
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
                        best_state = TraceState::GapY;
                    }
                    if iy_score[ii][jj] > best_score {
                        best_score = iy_score[ii][jj];
                        best_i = ii;
                        best_j = jj;
                        best_state = TraceState::GapX;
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

    let mut traceback_steps = 0usize;
    while i > 0 || j > 0 {
        traceback_steps += 1;
        if traceback_steps.is_multiple_of(2048) {
            check_cancel(cancel)?;
        }
        match state {
            TraceState::Match => {
                if i == 0 || j == 0 {
                    break;
                }
                let qi = query_bytes[i - 1];
                let tj = target_bytes[j - 1];
                query_aligned.push(qi);
                target_aligned.push(tj);

                if qi == tj {
                    midline.push(b'|');
                } else if config.matrix.is_conservative(qi, tj) {
                    midline.push(b':');
                } else {
                    midline.push(b'.');
                }

                query_start = i - 1;
                target_start = j - 1;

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
                    state = TraceState::GapY;
                } else {
                    state = TraceState::GapX;
                }
                i -= 1;
                j -= 1;
            }
            TraceState::GapX => {
                // gap in target: consume a query residue
                if i == 0 || (config.mode == AlignmentMode::Local && j == 0) {
                    break;
                }
                query_aligned.push(query_bytes[i - 1]);
                target_aligned.push(b'-');
                midline.push(b' ');

                query_start = i - 1;

                // iy is the gap-in-target matrix.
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
                    state = TraceState::GapX;
                }
                i -= 1;
            }
            TraceState::GapY => {
                // gap in query: consume a target residue
                if j == 0 || (config.mode == AlignmentMode::Local && i == 0) {
                    break;
                }
                query_aligned.push(b'-');
                target_aligned.push(target_bytes[j - 1]);
                midline.push(b' ');

                target_start = j - 1;

                // ix is the gap-in-query matrix.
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
                    state = TraceState::GapY;
                }
                j -= 1;
            }
            TraceState::None => break,
        }

        // For local alignment, stop at 0
        if config.mode == AlignmentMode::Local {
            if state == TraceState::Match && m_score[i][j] == 0 {
                break;
            }
            if state == TraceState::GapX && iy_score[i][j] == 0 {
                break;
            }
            if state == TraceState::GapY && ix_score[i][j] == 0 {
                break;
            }
        }
    }

    // Reverse to get correct order
    query_aligned.reverse();
    target_aligned.reverse();
    midline.reverse();

    if config.mode == AlignmentMode::Global {
        query_start = 0;
        query_end = n;
        target_start = 0;
        target_end = m;
    }

    let query_aligned_str = String::from_utf8(query_aligned).unwrap();
    let target_aligned_str = String::from_utf8(target_aligned).unwrap();
    let midline_str = String::from_utf8(midline).unwrap();

    let aligned_len = query_aligned_str.len();
    let matches = midline_str.chars().filter(|&c| c == '|').count();
    let conservative = midline_str.chars().filter(|&c| c == ':').count();
    let identity = if aligned_len > 0 {
        matches as f32 * 100.0 / aligned_len as f32
    } else {
        0.0
    };

    // Similarity = identity + conservative substitutions
    let similarity = if aligned_len > 0 {
        (matches + conservative) as f32 * 100.0 / aligned_len as f32
    } else {
        0.0
    };

    let final_score = match config.mode {
        AlignmentMode::Global => m_score[n][m].max(ix_score[n][m]).max(iy_score[n][m]),
        AlignmentMode::Local => {
            // Best score found during traceback
            let mut best = 0;
            for ii in 0..=n {
                if ii % 64 == 0 {
                    check_cancel(cancel)?;
                }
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

    Some(Alignment {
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
    })
}

fn check_cancel(cancel: Option<&AtomicBool>) -> Option<()> {
    match cancel {
        Some(cancel) if cancel.load(std::sync::atomic::Ordering::Relaxed) => None,
        _ => Some(()),
    }
}

/// Convenience function for global DNA alignment.
#[cfg(test)]
pub fn align_global_dna(query: &str, target: &str) -> Alignment {
    align_pairwise(query, target, &AlignmentConfig::dna_global())
}

/// Convenience function for local DNA alignment.
#[cfg(test)]
pub fn align_local_dna(query: &str, target: &str) -> Alignment {
    align_pairwise(query, target, &AlignmentConfig::dna_local())
}

/// Convenience function for global protein alignment.
#[cfg(test)]
pub fn align_global_protein(query: &str, target: &str) -> Alignment {
    align_pairwise(query, target, &AlignmentConfig::protein_global())
}

/// Find the best local match for `query` inside a larger `target`.
///
/// Large targets are searched through exact k-mer seeds first, and only the
/// candidate windows are aligned. Small inputs fall back to a direct local
/// alignment against the whole target.
pub fn find_best_local_match(
    query: &str,
    target: &str,
    config: &AlignmentConfig,
) -> Option<Alignment> {
    find_best_local_match_impl(query, target, config, None)
        .expect("sin cancelación, el trabajo termina")
}

/// Variante cancelable. `None` exterior significa cancelado; el interior
/// conserva el resultado normal de la búsqueda.
pub(crate) fn find_best_local_match_cancellable(
    query: &str,
    target: &str,
    config: &AlignmentConfig,
    cancel: &AtomicBool,
) -> Option<Option<Alignment>> {
    find_best_local_match_impl(query, target, config, Some(cancel))
}

fn find_best_local_match_impl(
    query: &str,
    target: &str,
    config: &AlignmentConfig,
    cancel: Option<&AtomicBool>,
) -> Option<Option<Alignment>> {
    let query = query.trim().to_ascii_uppercase();
    let target = target.trim().to_ascii_uppercase();

    if query.is_empty() || target.is_empty() {
        return Some(None);
    }

    let mut local_config = *config;
    local_config.mode = AlignmentMode::Local;

    let query_len = query.len();
    let target_len = target.len();
    let full_alignment_limit = 4_000_000usize;

    if query_len.saturating_mul(target_len) <= full_alignment_limit {
        let alignment = align_pairwise_optional(&query, &target, &local_config, cancel)?;
        return Some((alignment.score > 0).then_some(alignment));
    }

    let k = 11.min(query_len).min(target_len);
    if k < 4 {
        let alignment = align_pairwise_optional(&query, &target, &local_config, cancel)?;
        return Some((alignment.score > 0).then_some(alignment));
    }

    let mut seeds: std::collections::HashMap<&[u8], Vec<usize>> = std::collections::HashMap::new();
    let query_bytes = query.as_bytes();
    let target_bytes = target.as_bytes();

    for position in 0..=query_len - k {
        if position % 4096 == 0 {
            check_cancel(cancel)?;
        }
        seeds
            .entry(&query_bytes[position..position + k])
            .or_default()
            .push(position);
    }

    let margin = (query_len / 8).clamp(4, 32);
    let mut candidates = std::collections::HashSet::new();

    'seeds: for target_position in 0..=target_len - k {
        if target_position % 4096 == 0 {
            check_cancel(cancel)?;
        }

        let Some(query_positions) = seeds.get(&target_bytes[target_position..target_position + k])
        else {
            continue;
        };

        for &query_position in query_positions {
            let predicted_start = target_position as isize - query_position as isize;
            let start = (predicted_start - margin as isize).max(0) as usize;
            let end = (predicted_start + query_len as isize + margin as isize)
                .min(target_len as isize) as usize;

            if start < end {
                candidates.insert((start, end));
            }

            if candidates.len() >= 12 {
                break 'seeds;
            }
        }
    }

    let mut best: Option<(f32, i32, Alignment)> = None;

    for (start, end) in candidates {
        check_cancel(cancel)?;
        let mut alignment =
            align_pairwise_optional(&query, &target[start..end], &local_config, cancel)?;
        if alignment.score <= 0 {
            continue;
        }

        alignment.target_start += start;
        alignment.target_end += start;
        alignment.target = target.clone();

        let covered = alignment.query_end.saturating_sub(alignment.query_start);
        let coverage = covered as f32 / query_len as f32;
        let rank = alignment.identity * coverage;

        if best.as_ref().is_none_or(|(best_rank, best_score, _)| {
            rank > *best_rank || (rank == *best_rank && alignment.score > *best_score)
        }) {
            best = Some((rank, alignment.score, alignment));
        }
    }

    Some(best.map(|(_, _, alignment)| alignment))
}

fn align_pairwise_optional(
    query: &str,
    target: &str,
    config: &AlignmentConfig,
    cancel: Option<&AtomicBool>,
) -> Option<Alignment> {
    match cancel {
        Some(cancel) => align_pairwise_cancellable(query, target, config, cancel),
        None => Some(align_pairwise(query, target, config)),
    }
}

/// Find distinct local matches of `query` in `target`.
///
/// This is intended for short probes (for example, a feature) against a
/// document. Candidate windows come from exact k-mer seeds and overlapping
/// results are collapsed, keeping the best-scoring alignment.
pub fn find_local_matches(query: &str, target: &str, config: &AlignmentConfig) -> Vec<Alignment> {
    find_local_matches_impl(query, target, config, None)
        .expect("sin cancelación, el trabajo termina")
}

/// Variante cancelable de `find_local_matches`.
pub(crate) fn find_local_matches_cancellable(
    query: &str,
    target: &str,
    config: &AlignmentConfig,
    cancel: &AtomicBool,
) -> Option<Vec<Alignment>> {
    find_local_matches_impl(query, target, config, Some(cancel))
}

fn find_local_matches_impl(
    query: &str,
    target: &str,
    config: &AlignmentConfig,
    cancel: Option<&AtomicBool>,
) -> Option<Vec<Alignment>> {
    let query = query.trim().to_ascii_uppercase();
    let target = target.trim().to_ascii_uppercase();

    if query.is_empty() || target.is_empty() {
        return Some(Vec::new());
    }

    let mut local_config = *config;
    local_config.mode = AlignmentMode::Local;

    let query_len = query.len();
    let target_len = target.len();
    let k = 11.min(query_len).min(target_len);

    if k < 4 {
        let alignment = align_pairwise_optional(&query, &target, &local_config, cancel)?;
        return Some(
            (alignment.score > 0)
                .then_some(alignment)
                .into_iter()
                .collect(),
        );
    }

    let mut seeds: std::collections::HashMap<&[u8], Vec<usize>> = std::collections::HashMap::new();
    let query_bytes = query.as_bytes();
    let target_bytes = target.as_bytes();

    for position in 0..=query_len - k {
        if position % 4096 == 0 {
            check_cancel(cancel)?;
        }
        seeds
            .entry(&query_bytes[position..position + k])
            .or_default()
            .push(position);
    }

    let margin = (query_len / 8).clamp(4, 32);
    let mut candidates = std::collections::HashSet::new();

    'seeds: for target_position in 0..=target_len - k {
        if target_position % 4096 == 0 {
            check_cancel(cancel)?;
        }

        let Some(query_positions) = seeds.get(&target_bytes[target_position..target_position + k])
        else {
            continue;
        };

        for &query_position in query_positions {
            let predicted_start = target_position as isize - query_position as isize;
            let start = (predicted_start - margin as isize).max(0) as usize;
            let end = (predicted_start + query_len as isize + margin as isize)
                .min(target_len as isize) as usize;

            if start < end {
                candidates.insert((start, end));
            }

            if candidates.len() >= 32 {
                break 'seeds;
            }
        }
    }

    if candidates.is_empty() {
        if query_len.saturating_mul(target_len) <= 4_000_000 {
            let alignment = align_pairwise_optional(&query, &target, &local_config, cancel)?;
            return Some(
                (alignment.score > 0)
                    .then_some(alignment)
                    .into_iter()
                    .collect(),
            );
        }
        return Some(Vec::new());
    }

    let mut hits: Vec<Alignment> = Vec::new();

    for (start, end) in candidates {
        check_cancel(cancel)?;
        let mut alignment =
            align_pairwise_optional(&query, &target[start..end], &local_config, cancel)?;
        if alignment.score <= 0 {
            continue;
        }

        alignment.target_start += start;
        alignment.target_end += start;
        alignment.target = target.clone();

        if let Some(existing) = hits.iter_mut().find(|hit| {
            let overlap_start = hit.target_start.max(alignment.target_start);
            let overlap_end = hit.target_end.min(alignment.target_end);
            let overlap = overlap_end.saturating_sub(overlap_start);
            let shortest = (hit.target_end - hit.target_start)
                .min(alignment.target_end - alignment.target_start)
                .max(1);
            overlap * 2 >= shortest
        }) {
            let current_rank = local_match_rank(existing, query_len);
            let candidate_rank = local_match_rank(&alignment, query_len);
            if candidate_rank > current_rank {
                *existing = alignment;
            }
        } else {
            hits.push(alignment);
        }
    }

    hits.sort_by(|left, right| {
        local_match_rank(right, query_len)
            .partial_cmp(&local_match_rank(left, query_len))
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| left.target_start.cmp(&right.target_start))
    });
    hits.truncate(20);
    Some(hits)
}

fn local_match_rank(alignment: &Alignment, query_len: usize) -> f32 {
    let covered = alignment
        .query_end
        .saturating_sub(alignment.query_start)
        .min(query_len);
    alignment.identity * covered as f32 / query_len.max(1) as f32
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
        assert_eq!(a.query_aligned.len(), 5);
        assert_eq!(a.target_aligned, "ACGGT");
        assert_eq!(a.query_aligned.matches('-').count(), 1);
    }

    #[test]
    fn global_terminal_gap_in_query() {
        let a = align_global_dna("AAAA", "AA");

        assert_eq!(a.aligned_len(), 4);
        assert!(!a.query_aligned.contains('-'));
        assert_eq!(a.target_aligned.matches('-').count(), 2);
        assert_eq!(a.query_start, 0);
        assert_eq!(a.query_end, 4);
    }

    #[test]
    fn global_terminal_gap_in_target() {
        let a = align_global_dna("AA", "AAAA");

        assert_eq!(a.aligned_len(), 4);
        assert_eq!(a.query_aligned.matches('-').count(), 2);
        assert!(!a.target_aligned.contains('-'));
        assert_eq!(a.target_start, 0);
        assert_eq!(a.target_end, 4);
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
    fn best_local_match_finds_embedded_sequence() {
        let hit = find_best_local_match(
            "ACGTACGT",
            "TTTTACGTACGTGGGG",
            &AlignmentConfig::dna_local(),
        )
        .expect("local hit");

        assert_eq!(hit.target_start, 4);
        assert_eq!(hit.target_end, 12);
        assert_eq!(hit.identity, 100.0);
    }

    #[test]
    fn best_local_match_uses_seeded_search_for_large_targets() {
        let query = "ACGT".repeat(125);
        let target = format!("{}{query}{}", "TTTT".repeat(2500), "GGGG".repeat(2500));
        let hit = find_best_local_match(&query, &target, &AlignmentConfig::dna_local())
            .expect("seeded local hit");

        assert_eq!(hit.target_start, 10_000);
        assert_eq!(hit.query_start, 0);
        assert_eq!(hit.query_end, query.len());
        assert_eq!(hit.identity, 100.0);
    }

    #[test]
    fn best_local_match_rejects_empty_inputs() {
        assert!(find_best_local_match("", "ACGT", &AlignmentConfig::dna_local()).is_none());
        assert!(find_best_local_match("ACGT", "", &AlignmentConfig::dna_local()).is_none());
    }

    #[test]
    fn local_matches_finds_distinct_repeats() {
        let hits = find_local_matches(
            "ACGTACGT",
            "ACGTACGTTTTTACGTACGT",
            &AlignmentConfig::dna_local(),
        );

        assert_eq!(hits.len(), 2);
        assert_eq!(hits[0].target_start, 0);
        assert_eq!(hits[1].target_start, 12);
        assert!(hits.iter().all(|hit| hit.identity == 100.0));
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
    fn similarity_only_differs_with_conservative_matrix() {
        let dna = align_global_dna("ACGT", "ACGT");
        assert_eq!(dna.similarity, dna.identity);
        assert!(!dna.has_distinct_similarity());

        let config = AlignmentConfig {
            matrix: SubstitutionMatrix::BLOSUM62_FULL,
            gap_open: 10,
            gap_extend: 1,
            mode: AlignmentMode::Global,
        };
        let protein = align_pairwise("IL", "LL", &config);

        assert_eq!(protein.identity, 50.0);
        assert_eq!(protein.similarity, 100.0);
        assert!(protein.has_distinct_similarity());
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

    #[test]
    fn local_alignment_drops_bad_prefix() {
        let a = align_pairwise("TTACGT", "GGGACGT", &AlignmentConfig::dna_local());
        assert_eq!(a.query_aligned, "ACGT");
        assert_eq!(a.target_aligned, "ACGT");
        assert_eq!(a.identity, 100.0);
        assert_eq!((a.query_start, a.target_start), (2, 3));
    }
}
