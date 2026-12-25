//! Progressive multiple sequence alignment.
//!
//! A small UPGMA guide tree is built from pairwise identities, then profiles
//! are aligned progressively with the affine-gap scoring model used by the
//! pairwise engine.

use crate::analysis::iupac::strip_whitespace_upper;
use std::fmt;
use std::sync::atomic::{AtomicBool, Ordering};

use crate::analysis::alignment::{
    AlignmentConfig, AlignmentMode, MAX_DP_CELLS, SubstitutionMatrix, align_pairwise,
    align_pairwise_cancellable,
};
use crate::model::SeqKind;

/// One named input sequence for an MSA.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MsaInput {
    pub name: String,
    pub sequence: String,
    pub kind: SeqKind,
}

/// One aligned row in an MSA result.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MsaRow {
    pub name: String,
    pub sequence: String,
}

/// Guide tree produced by UPGMA.
#[derive(Clone, Debug, PartialEq)]
pub enum MsaTree {
    Leaf(usize),
    Internal {
        left: Box<MsaTree>,
        right: Box<MsaTree>,
        height: f32,
    },
}

impl MsaTree {
    /// Leaves in left-to-right order.
    #[cfg(any(test, feature = "test-support"))]
    pub fn leaves(&self) -> Vec<usize> {
        let mut leaves = Vec::new();
        self.collect_leaves(&mut leaves);
        leaves
    }

    #[cfg(any(test, feature = "test-support"))]
    fn collect_leaves(&self, leaves: &mut Vec<usize>) {
        match self {
            Self::Leaf(index) => leaves.push(*index),
            Self::Internal { left, right, .. } => {
                left.collect_leaves(leaves);
                right.collect_leaves(leaves);
            }
        }
    }

    /// Newick representation. Branch lengths are derived from UPGMA heights.
    pub fn to_newick(&self, names: &[String]) -> String {
        let mut output = String::new();
        let root_height = self.height();
        self.write_newick(names, root_height, &mut output);
        output.push(';');
        output
    }

    fn write_newick(&self, names: &[String], parent_height: f32, output: &mut String) {
        match self {
            Self::Leaf(index) => {
                let name = names.get(*index).map(String::as_str).unwrap_or("sequence");
                output.push_str(&newick_name(name));
                output.push(':');
                output.push_str(&format!("{:.4}", parent_height.max(0.0)));
            }
            Self::Internal {
                left,
                right,
                height,
            } => {
                output.push('(');
                left.write_newick(names, *height, output);
                output.push(',');
                right.write_newick(names, *height, output);
                output.push(')');
                output.push(':');
                output.push_str(&format!("{:.4}", (parent_height - *height).max(0.0)));
            }
        }
    }

    pub fn height(&self) -> f32 {
        match self {
            Self::Leaf(_) => 0.0,
            Self::Internal {
                left,
                right,
                height,
            } => height.max(left.height()).max(right.height()),
        }
    }
}

/// Complete multiple alignment and its guide tree.
#[derive(Clone, Debug)]
pub struct MsaResult {
    pub rows: Vec<MsaRow>,

    /// Majority-rule consensus. A column containing only gaps is `-`.
    pub consensus: String,

    /// Per-column fraction of non-gap rows supporting the consensus residue.
    pub conservation: Vec<f32>,

    pub tree: MsaTree,
}

impl MsaResult {
    pub fn aligned_len(&self) -> usize {
        self.rows.first().map_or(0, |row| row.sequence.len())
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum MsaError {
    TooFewSequences,
    EmptySequence(String),
    InvalidSequence(String),
    MixedKinds,
    UnequalLengths(String),
    TooLarge {
        cells: usize,
        limit: usize,
    },
    /// No se pudo construir el árbol guía.
    TreeFailed,
}

impl fmt::Display for MsaError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooFewSequences => write!(
                f,
                "{}",
                trf!(
                    "An MSA needs at least two sequences.",
                    "Un MSA necesita al menos dos secuencias."
                )
            ),
            Self::EmptySequence(name) => write!(
                f,
                "{}",
                trf!(
                    "The sequence “{name}” is empty.",
                    "La secuencia «{name}» está vacía."
                )
            ),
            Self::InvalidSequence(name) => {
                write!(
                    f,
                    "{}",
                    trf!(
                        "The sequence “{name}” contains invalid characters.",
                        "La secuencia «{name}» contiene caracteres no válidos."
                    )
                )
            }
            Self::UnequalLengths(name) => write!(
                f,
                "{}",
                trf!(
                    "The aligned row “{name}” has a different length from the first one.",
                    "La fila alineada «{name}» tiene distinta longitud que la primera."
                )
            ),
            Self::MixedKinds => write!(
                f,
                "{}",
                trf!(
                    "All sequences in a multiple alignment must be of the same type.",
                    "Todas las secuencias de un alineamiento múltiple deben ser del mismo tipo."
                )
            ),
            Self::TreeFailed => write!(
                f,
                "{}",
                trf!(
                    "The guide tree could not be built.",
                    "No se pudo construir el árbol guía."
                )
            ),
            Self::TooLarge { cells, limit } => write!(
                f,
                "{}",
                trf!(
                    "The MSA needs {cells} DP cells, above the limit of {limit}.",
                    "El MSA necesita {cells} celdas de DP, por encima del límite de {limit}."
                )
            ),
        }
    }
}

impl std::error::Error for MsaError {}

/// Build a progressive multiple alignment (tests).
#[cfg(any(test, feature = "test-support"))]
pub fn progressive(inputs: &[MsaInput], config: AlignmentConfig) -> Result<MsaResult, MsaError> {
    progressive_impl(inputs, config, None).expect("sin cancelación, el trabajo siempre termina")
}

/// Variante cancelable para el runner de segundo plano.
///
/// Devuelve `None` cuando el token de cancelación se activa. La
/// comprobación se hace entre alineamientos y en los bucles principales,
/// así que un MSA grande puede abandonarse sin esperar al final.
pub fn progressive_cancellable(
    inputs: &[MsaInput],
    config: AlignmentConfig,
    cancel: &AtomicBool,
) -> Option<Result<MsaResult, MsaError>> {
    progressive_impl(inputs, config, Some(cancel))
}

fn progressive_impl(
    inputs: &[MsaInput],
    config: AlignmentConfig,
    cancel: Option<&AtomicBool>,
) -> Option<Result<MsaResult, MsaError>> {
    if inputs.len() < 2 {
        return Some(Err(MsaError::TooFewSequences));
    }

    let first_kind = inputs[0].kind;
    if inputs.iter().any(|input| input.kind != first_kind) {
        return Some(Err(MsaError::MixedKinds));
    }

    let sequences = inputs
        .iter()
        .map(|input| {
            let sequence = strip_whitespace_upper(&input.sequence);

            if sequence.is_empty() {
                return Err(MsaError::EmptySequence(input.name.clone()));
            }

            if sequence
                .chars()
                .any(|ch| !ch.is_ascii_alphabetic() && ch != '*')
            {
                return Err(MsaError::InvalidSequence(input.name.clone()));
            }

            Ok(sequence)
        })
        .collect::<Result<Vec<_>, _>>();

    let sequences = match sequences {
        Ok(sequences) => sequences,
        Err(error) => return Some(Err(error)),
    };

    if let Err(error) = check_msa_cell_budget(&sequences) {
        return Some(Err(error));
    }

    check_cancel(cancel)?;

    let names: Vec<String> = inputs.iter().map(|input| input.name.clone()).collect();

    let tree = build_guide_tree(&sequences, &config, cancel)?;

    let leaves: Vec<Profile> = sequences
        .iter()
        .enumerate()
        .map(|(index, sequence)| Profile::leaf(index, names[index].clone(), sequence))
        .collect();

    check_cancel(cancel)?;

    let profile = match merge_tree(&tree, &leaves, &config, cancel)? {
        Ok(profile) => profile,
        Err(error) => return Some(Err(error)),
    };

    let (consensus, conservation) = consensus_and_conservation(&profile);

    let mut entries: Vec<(usize, String, Vec<u8>)> = profile
        .indices
        .into_iter()
        .zip(profile.names)
        .zip(profile.rows)
        .map(|((index, name), sequence)| (index, name, sequence))
        .collect();
    entries.sort_by_key(|(index, _, _)| *index);

    let rows = entries
        .into_iter()
        .map(|(_, name, sequence)| match String::from_utf8(sequence) {
            Ok(sequence) => Ok(MsaRow { name, sequence }),
            Err(_) => Err(MsaError::InvalidSequence(name)),
        })
        .collect::<Result<Vec<_>, _>>();
    let rows = match rows {
        Ok(rows) => rows,
        Err(error) => return Some(Err(error)),
    };

    Some(Ok(MsaResult {
        rows,
        consensus,
        conservation,
        tree,
    }))
}

/// Construye un resultado a partir de filas ya alineadas (importadas de un
/// archivo): valida, calcula consenso y conservación y un árbol guía UPGMA
/// sobre las secuencias sin huecos.
pub fn from_aligned(rows: Vec<MsaRow>, kind: SeqKind) -> Result<MsaResult, MsaError> {
    if rows.len() < 2 {
        return Err(MsaError::TooFewSequences);
    }
    let mut cleaned = Vec::with_capacity(rows.len());
    for row in &rows {
        let sequence: String = strip_whitespace_upper(&row.sequence).replace('.', "-");
        if sequence.chars().all(|c| c == '-') {
            return Err(MsaError::EmptySequence(row.name.clone()));
        }
        if sequence
            .chars()
            .any(|c| !c.is_ascii_alphabetic() && c != '-' && c != '*')
        {
            return Err(MsaError::InvalidSequence(row.name.clone()));
        }
        if cleaned
            .first()
            .is_some_and(|first: &String| first.len() != sequence.len())
        {
            return Err(MsaError::UnequalLengths(row.name.clone()));
        }
        cleaned.push(sequence);
    }
    let ungapped: Vec<String> = cleaned.iter().map(|s| s.replace('-', "")).collect();
    check_msa_cell_budget(&ungapped)?;
    let config = if kind == SeqKind::Protein {
        AlignmentConfig::protein_local()
    } else {
        AlignmentConfig::default()
    };
    let tree = build_guide_tree(&ungapped, &config, None).ok_or(MsaError::TreeFailed)?;
    let profile = Profile {
        names: rows.iter().map(|r| r.name.clone()).collect(),
        indices: (0..rows.len()).collect(),
        rows: cleaned.iter().map(|s| s.as_bytes().to_vec()).collect(),
    };
    let (consensus, conservation) = consensus_and_conservation(&profile);
    let rows = rows
        .into_iter()
        .zip(cleaned)
        .map(|(row, sequence)| MsaRow {
            name: row.name,
            sequence,
        })
        .collect();
    Ok(MsaResult {
        rows,
        consensus,
        conservation,
        tree,
    })
}

/// Comprueba el presupuesto de memoria del árbol guía, que alinea cada par de
/// secuencias. Los merges se comprueban en `merge_profiles`, cuando ya se
/// conoce el ancho real de cada perfil.
fn check_msa_cell_budget(sequences: &[String]) -> Result<(), MsaError> {
    let mut lengths: Vec<usize> = sequences.iter().map(String::len).collect();
    lengths.sort_unstable_by(|a, b| b.cmp(a));
    let cells = lengths
        .iter()
        .take(2)
        .fold(1usize, |cells, &length| cells.saturating_mul(length));

    if cells > MAX_DP_CELLS {
        Err(MsaError::TooLarge {
            cells,
            limit: MAX_DP_CELLS,
        })
    } else {
        Ok(())
    }
}

fn check_cancel(cancel: Option<&AtomicBool>) -> Option<()> {
    match cancel {
        Some(cancel) if cancel.load(Ordering::Relaxed) => None,
        _ => Some(()),
    }
}

fn build_guide_tree(
    sequences: &[String],
    config: &AlignmentConfig,
    cancel: Option<&AtomicBool>,
) -> Option<MsaTree> {
    let mut distances = vec![vec![0.0_f32; sequences.len()]; sequences.len()];
    let mut pairwise_config = *config;
    pairwise_config.mode = AlignmentMode::Global;

    for i in 0..sequences.len() {
        check_cancel(cancel)?;
        for j in (i + 1)..sequences.len() {
            let alignment = match cancel {
                Some(cancel) => align_pairwise_cancellable(
                    &sequences[i],
                    &sequences[j],
                    &pairwise_config,
                    cancel,
                )?,
                None => align_pairwise(&sequences[i], &sequences[j], &pairwise_config),
            };
            let distance = (1.0 - alignment.identity / 100.0).clamp(0.0, 1.0);
            distances[i][j] = distance;
            distances[j][i] = distance;
        }
    }

    let mut clusters: Vec<Cluster> = (0..sequences.len())
        .map(|index| Cluster {
            tree: MsaTree::Leaf(index),
            size: 1,
        })
        .collect();

    while clusters.len() > 1 {
        check_cancel(cancel)?;
        let mut left = 0;
        let mut right = 1;
        let mut closest = distances[left][right];

        for (i, row) in distances.iter().enumerate() {
            for (j, distance) in row.iter().enumerate().skip(i + 1) {
                if *distance < closest {
                    closest = *distance;
                    left = i;
                    right = j;
                }
            }
        }

        let merged_size = clusters[left].size + clusters[right].size;
        let child_height = clusters[left]
            .tree
            .height()
            .max(clusters[right].tree.height());
        let merged = Cluster {
            tree: MsaTree::Internal {
                left: Box::new(clusters[left].tree.clone()),
                right: Box::new(clusters[right].tree.clone()),
                height: (closest / 2.0).max(child_height),
            },
            size: merged_size,
        };

        let remaining: Vec<usize> = (0..clusters.len())
            .filter(|&index| index != left && index != right)
            .collect();

        let mut next_clusters: Vec<Cluster> = remaining
            .iter()
            .map(|&index| clusters[index].clone())
            .collect();
        next_clusters.push(merged);

        let new_count = next_clusters.len();
        let mut next_distances = vec![vec![0.0_f32; new_count]; new_count];

        for a in 0..remaining.len() {
            for b in 0..remaining.len() {
                next_distances[a][b] = distances[remaining[a]][remaining[b]];
            }
        }

        let merged_index = new_count - 1;
        for (a, &old_index) in remaining.iter().enumerate() {
            let distance = (distances[left][old_index] * clusters[left].size as f32
                + distances[right][old_index] * clusters[right].size as f32)
                / merged_size as f32;
            next_distances[a][merged_index] = distance;
            next_distances[merged_index][a] = distance;
        }

        clusters = next_clusters;
        distances = next_distances;
    }

    Some(
        clusters
            .pop()
            .map(|cluster| cluster.tree)
            .unwrap_or(MsaTree::Leaf(0)),
    )
}

#[derive(Clone)]
struct Cluster {
    tree: MsaTree,
    size: usize,
}

#[derive(Clone)]
struct Profile {
    names: Vec<String>,
    indices: Vec<usize>,
    rows: Vec<Vec<u8>>,
}

impl Profile {
    fn leaf(index: usize, name: String, sequence: &str) -> Self {
        Self {
            names: vec![name],
            indices: vec![index],
            rows: vec![sequence.as_bytes().to_vec()],
        }
    }

    fn columns(&self) -> usize {
        self.rows.first().map_or(0, Vec::len)
    }
}

fn merge_tree(
    tree: &MsaTree,
    leaves: &[Profile],
    config: &AlignmentConfig,
    cancel: Option<&AtomicBool>,
) -> Option<Result<Profile, MsaError>> {
    check_cancel(cancel)?;

    match tree {
        MsaTree::Leaf(index) => Some(Ok(leaves[*index].clone())),
        MsaTree::Internal { left, right, .. } => {
            let left = match merge_tree(left, leaves, config, cancel)? {
                Ok(profile) => profile,
                Err(error) => return Some(Err(error)),
            };
            let right = match merge_tree(right, leaves, config, cancel)? {
                Ok(profile) => profile,
                Err(error) => return Some(Err(error)),
            };
            merge_profiles(&left, &right, config, cancel)
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Step {
    Match,
    GapA,
    GapB,
    None,
}

fn merge_profiles(
    a: &Profile,
    b: &Profile,
    config: &AlignmentConfig,
    cancel: Option<&AtomicBool>,
) -> Option<Result<Profile, MsaError>> {
    let n = a.columns();
    let m = b.columns();

    if n == 0 {
        return Some(Ok(b.clone()));
    }
    if m == 0 {
        return Some(Ok(a.clone()));
    }

    let cells = n.saturating_mul(m);
    if cells > MAX_DP_CELLS {
        return Some(Err(MsaError::TooLarge {
            cells,
            limit: MAX_DP_CELLS,
        }));
    }

    let gap_open = -config.gap_open;
    let gap_extend = -config.gap_extend;

    let mut m_score = vec![vec![i32::MIN; m + 1]; n + 1];
    let mut x_score = vec![vec![i32::MIN; m + 1]; n + 1];
    let mut y_score = vec![vec![i32::MIN; m + 1]; n + 1];
    let mut previous_m = vec![vec![Step::None; m + 1]; n + 1];
    let mut previous_x = vec![vec![Step::None; m + 1]; n + 1];
    let mut previous_y = vec![vec![Step::None; m + 1]; n + 1];

    m_score[0][0] = 0;

    for i in 1..=n {
        x_score[i][0] = gap_open + gap_extend * (i as i32 - 1);
        previous_x[i][0] = if i == 1 { Step::Match } else { Step::GapA };
    }

    for j in 1..=m {
        y_score[0][j] = gap_open + gap_extend * (j as i32 - 1);
        previous_y[0][j] = if j == 1 { Step::Match } else { Step::GapB };
    }

    for i in 1..=n {
        if i % 32 == 0 {
            check_cancel(cancel)?;
        }
        for j in 1..=m {
            let column_score = column_score(a, i - 1, b, j - 1, &config.matrix);
            let (best_previous, best_state) = best_of(
                m_score[i - 1][j - 1],
                x_score[i - 1][j - 1],
                y_score[i - 1][j - 1],
            );
            m_score[i][j] = add_score(best_previous, column_score);
            previous_m[i][j] = best_state;

            let from_m = add_score(m_score[i - 1][j], gap_open);
            let from_x = add_score(x_score[i - 1][j], gap_extend);
            if from_m >= from_x {
                x_score[i][j] = from_m;
                previous_x[i][j] = Step::Match;
            } else {
                x_score[i][j] = from_x;
                previous_x[i][j] = Step::GapA;
            }

            let from_m = add_score(m_score[i][j - 1], gap_open);
            let from_y = add_score(y_score[i][j - 1], gap_extend);
            if from_m >= from_y {
                y_score[i][j] = from_m;
                previous_y[i][j] = Step::Match;
            } else {
                y_score[i][j] = from_y;
                previous_y[i][j] = Step::GapB;
            }
        }
    }

    let (_, mut state) = best_of(m_score[n][m], x_score[n][m], y_score[n][m]);
    let mut i = n;
    let mut j = m;
    let total_rows = a.rows.len() + b.rows.len();
    let mut rows = vec![Vec::new(); total_rows];

    while i > 0 || j > 0 {
        match state {
            Step::Match if i > 0 && j > 0 => {
                let old_i = i;
                let old_j = j;
                for (row, values) in a.rows.iter().enumerate() {
                    rows[row].push(values[i - 1]);
                }
                for (row, values) in b.rows.iter().enumerate() {
                    rows[a.rows.len() + row].push(values[j - 1]);
                }
                i -= 1;
                j -= 1;
                state = previous_m[old_i][old_j];
            }
            Step::GapA if i > 0 => {
                let old_i = i;
                for (row, values) in a.rows.iter().enumerate() {
                    rows[row].push(values[i - 1]);
                }
                for row in a.rows.len()..total_rows {
                    rows[row].push(b'-');
                }
                i -= 1;
                state = previous_x[old_i][j];
            }
            Step::GapB if j > 0 => {
                let old_j = j;
                for row in 0..a.rows.len() {
                    rows[row].push(b'-');
                }
                for (row, values) in b.rows.iter().enumerate() {
                    rows[a.rows.len() + row].push(values[j - 1]);
                }
                j -= 1;
                state = previous_y[i][old_j];
            }
            _ => break,
        }
    }

    for row in &mut rows {
        row.reverse();
    }

    let mut names = a.names.clone();
    names.extend(b.names.clone());
    let mut indices = a.indices.clone();
    indices.extend(b.indices.clone());

    Some(Ok(Profile {
        names,
        indices,
        rows,
    }))
}

fn column_score(
    a: &Profile,
    a_column: usize,
    b: &Profile,
    b_column: usize,
    matrix: &SubstitutionMatrix,
) -> i32 {
    let mut total = 0;
    let mut pairs = 0;

    for left in &a.rows {
        for right in &b.rows {
            let left_residue = left[a_column];
            let right_residue = right[b_column];
            if left_residue != b'-' && right_residue != b'-' {
                total += matrix.score_full(left_residue, right_residue);
                pairs += 1;
            }
        }
    }

    if pairs == 0 { 0 } else { total / pairs }
}

fn best_of(m: i32, x: i32, y: i32) -> (i32, Step) {
    if m >= x && m >= y {
        (m, Step::Match)
    } else if x >= y {
        (x, Step::GapA)
    } else {
        (y, Step::GapB)
    }
}

fn add_score(value: i32, penalty: i32) -> i32 {
    if value == i32::MIN {
        i32::MIN
    } else {
        value.saturating_add(penalty)
    }
}

fn consensus_and_conservation(profile: &Profile) -> (String, Vec<f32>) {
    let columns = profile.columns();
    let mut consensus = String::with_capacity(columns);
    let mut conservation = Vec::with_capacity(columns);

    for column in 0..columns {
        let mut counts = [0usize; 256];
        let mut non_gap = 0;

        for row in &profile.rows {
            let residue = row[column];
            if residue != b'-' {
                counts[residue as usize] += 1;
                non_gap += 1;
            }
        }

        if non_gap == 0 {
            consensus.push('-');
            conservation.push(0.0);
            continue;
        }

        let (best, count) = counts
            .iter()
            .enumerate()
            .max_by_key(|(_, count)| **count)
            .map(|(residue, count)| (residue as u8, *count))
            .unwrap_or((b'-', 0));

        consensus.push(best as char);
        conservation.push(count as f32 / non_gap as f32);
    }

    (consensus, conservation)
}

/// Identidad (%) por pares entre las filas del alineamiento, con eliminación por pares:
/// solo cuentan las columnas sin hueco en ninguna de las dos. `None` si no comparten ninguna.
pub fn identity_matrix(rows: &[MsaRow]) -> Vec<Vec<Option<f32>>> {
    let rows: Vec<&[u8]> = rows.iter().map(|row| row.sequence.as_bytes()).collect();
    let identity = |a: &[u8], b: &[u8]| {
        let (mut compared, mut same) = (0u32, 0u32);
        for (&x, &y) in a.iter().zip(b) {
            if x != b'-' && y != b'-' {
                compared += 1;
                same += u32::from(x.eq_ignore_ascii_case(&y));
            }
        }
        (compared > 0).then_some(100.0 * same as f32 / compared as f32)
    };
    (0..rows.len())
        .map(|i| {
            (0..rows.len())
                .map(|j| {
                    if i == j {
                        Some(100.0)
                    } else {
                        identity(rows[i], rows[j])
                    }
                })
                .collect()
        })
        .collect()
}

fn newick_name(name: &str) -> String {
    name.chars()
        .map(|ch| {
            if ch.is_ascii_alphanumeric() || ch == '_' || ch == '-' {
                ch
            } else {
                '_'
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {

    #[test]
    fn identity_uses_pairwise_deletion() {
        let row = |sequence: &str| MsaRow {
            name: String::new(),
            sequence: sequence.to_owned(),
        };
        let m = identity_matrix(&[row("ACGT-A"), row("ACGTTA"), row("AC-TTT")]);
        assert_eq!(m[0][1], Some(100.0));
        assert_eq!(m[0][2], Some(75.0));
        assert_eq!(m[1][2], Some(80.0));
        assert_eq!(m[2][0], m[0][2]);
        assert_eq!(m[1][1], Some(100.0));
        assert_eq!(identity_matrix(&[row("--AA"), row("CC--")])[0][1], None);
    }
    use super::*;

    #[test]
    fn an_imported_alignment_gets_a_consensus_and_a_tree() {
        let row = |n: &str, s: &str| MsaRow {
            name: n.to_owned(),
            sequence: s.to_owned(),
        };
        let result = from_aligned(
            vec![row("a", "ACGT-A"), row("b", "ACGTTA"), row("c", "ACCT-A")],
            SeqKind::Dna,
        )
        .unwrap();
        assert_eq!(result.consensus, "ACGTTA");
        assert_eq!(result.conservation.len(), 6);
        assert_eq!(result.tree.leaves().len(), 3);
        assert_eq!(result.rows[0].sequence, "ACGT-A");
        let ragged = from_aligned(vec![row("a", "AC"), row("b", "ACG")], SeqKind::Dna);
        assert_eq!(ragged.unwrap_err(), MsaError::UnequalLengths("b".into()));
        assert!(from_aligned(vec![row("a", "AC")], SeqKind::Dna).is_err());
    }

    fn input(name: &str, sequence: &str) -> MsaInput {
        MsaInput {
            name: name.to_owned(),
            sequence: sequence.to_owned(),
            kind: SeqKind::Dna,
        }
    }

    #[test]
    fn rejects_mixed_sequence_kinds() {
        let result = progressive(
            &[
                input("dna", "ACGT"),
                MsaInput {
                    name: "protein".to_owned(),
                    sequence: "ACDE".to_owned(),
                    kind: SeqKind::Protein,
                },
            ],
            AlignmentConfig::dna_global(),
        );

        assert!(matches!(result, Err(MsaError::MixedKinds)));
    }

    #[test]
    fn aligns_three_identical_sequences() {
        let result = progressive(
            &[input("a", "ACGT"), input("b", "ACGT"), input("c", "ACGT")],
            AlignmentConfig::dna_global(),
        )
        .expect("valid MSA");

        assert_eq!(result.rows.len(), 3);
        assert_eq!(
            result
                .rows
                .iter()
                .map(|row| row.name.as_str())
                .collect::<Vec<_>>(),
            vec!["a", "b", "c"]
        );
        assert_eq!(result.aligned_len(), 4);
        assert_eq!(result.consensus, "ACGT");
        assert!(result.rows.iter().all(|row| row.sequence == "ACGT"));
        assert!(result.conservation.iter().all(|value| *value == 1.0));
        assert_eq!(result.tree.leaves().len(), 3);
    }

    #[test]
    fn aligns_insertions_and_normalizes_lengths() {
        let result = progressive(
            &[input("a", "ACGT"), input("b", "ACGTT"), input("c", "ACGGT")],
            AlignmentConfig::dna_global(),
        )
        .expect("valid MSA");

        let length = result.aligned_len();
        assert!(length >= 4);
        assert!(result.rows.iter().all(|row| row.sequence.len() == length));
        assert_eq!(result.consensus.len(), length);
        assert_eq!(result.conservation.len(), length);
        assert!(result.consensus.chars().any(|residue| residue != '-'));
        assert!(
            result.rows.iter().any(|row| row.sequence.contains('-')),
            "an insertion should introduce at least one gap"
        );
        assert!(
            result
                .conservation
                .iter()
                .all(|value| (0.0..=1.0).contains(value))
        );
    }

    #[test]
    fn rejects_msa_that_would_exceed_the_dp_cell_budget() {
        let large = "A".repeat(7_000);

        assert!(matches!(
            progressive(
                &[input("a", &large), input("b", &large)],
                AlignmentConfig::dna_global()
            ),
            Err(MsaError::TooLarge { .. })
        ));
    }

    #[test]
    fn aligns_three_related_5kb_plasmids() {
        let mut seed: u32 = 7;
        let base: Vec<u8> = (0..5_000)
            .map(|_| {
                seed = seed.wrapping_mul(1_103_515_245).wrapping_add(12_345);
                b"ACGT"[(seed >> 16) as usize % 4]
            })
            .collect();
        let variant = |edit: usize| {
            let mut sequence = base.clone();
            sequence[edit] = if sequence[edit] == b'A' { b'C' } else { b'A' };
            String::from_utf8(sequence).expect("ASCII")
        };

        let result = progressive(
            &[
                input("a", &variant(10)),
                input("b", &variant(2_500)),
                input("c", &variant(4_990)),
            ],
            AlignmentConfig::dna_global(),
        );

        assert_eq!(result.expect("within the limit").rows.len(), 3);
    }

    #[test]
    fn merge_rejects_profiles_above_the_dp_cell_budget() {
        let wide = "A".repeat(7_000);
        let merged = merge_profiles(
            &Profile::leaf(0, "a".to_owned(), &wide),
            &Profile::leaf(1, "b".to_owned(), &wide),
            &AlignmentConfig::dna_global(),
            None,
        );

        assert!(matches!(merged, Some(Err(MsaError::TooLarge { .. }))));
    }

    #[test]
    fn rejects_fewer_than_two_sequences() {
        assert!(matches!(
            progressive(&[input("a", "ACGT")], AlignmentConfig::dna_global()),
            Err(MsaError::TooFewSequences)
        ));
    }

    #[test]
    fn newick_uses_sequence_names() {
        let result = progressive(
            &[input("alpha", "ACGT"), input("beta", "ACGT")],
            AlignmentConfig::dna_global(),
        )
        .expect("valid MSA");

        let names = vec!["alpha".to_owned(), "beta".to_owned()];
        let newick = result.tree.to_newick(&names);

        assert!(newick.contains("alpha"));
        assert!(newick.contains("beta"));
        assert!(newick.ends_with(';'));
    }

    #[test]
    fn cancellable_msa_stops_when_token_is_already_set() {
        let cancel = AtomicBool::new(true);

        assert!(
            progressive_cancellable(
                &[input("a", "ACGT"), input("b", "ACGT")],
                AlignmentConfig::dna_global(),
                &cancel,
            )
            .is_none()
        );
    }

    #[test]
    fn profile_merge_uses_the_full_blosum62() {
        let profile = |residue: &[u8]| Profile {
            names: Vec::new(),
            indices: vec![0],
            rows: vec![residue.to_vec()],
        };
        let matrix = SubstitutionMatrix::BLOSUM62_FULL;

        assert_eq!(
            column_score(&profile(b"I"), 0, &profile(b"V"), 0, &matrix),
            3
        );
    }
}
