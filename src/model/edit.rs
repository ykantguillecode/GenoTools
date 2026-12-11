use std::ops::Range;

#[cfg(test)]
use crate::analysis::iupac;

use super::{Feature, SeqKind, Sequence, keeps_feature};

const MAX_UNDO: usize = 200;

/// Deja únicamente caracteres válidos para el tipo
/// de secuencia, en mayúsculas.
pub fn sanitize(kind: SeqKind, text: &str) -> String {
    let valid = |base: char| match kind {
        SeqKind::Dna => "ACGTRYSWKMBDHVN".contains(base),

        SeqKind::Rna => "ACGURYSWKMBDHVN".contains(base),

        SeqKind::Protein => base.is_ascii_uppercase() || base == '*',
    };

    // Cabeceras FASTA (`>`) y comentarios (`;`) no son residuos.
    text.lines()
        .filter(|line| !line.trim_start().starts_with(['>', ';']))
        .flat_map(str::chars)
        .map(|base| base.to_ascii_uppercase())
        .filter(|&base| valid(base))
        .collect()
}

/// Complemento inverso respetando RNA.
#[cfg(test)]
pub fn reverse_complement(kind: SeqKind, sequence: &str) -> String {
    iupac::reverse_complement(sequence, kind == SeqKind::Rna)
}

/// Reajusta las anotaciones tras sustituir
/// [start, end) por added bases.
fn adjust_features(features: &mut Vec<Feature>, start: usize, end: usize, added: usize) {
    let delta = added as isize - (end - start) as isize;

    let shift = |position: usize| (position as isize + delta) as usize;

    features.retain_mut(|feature| {
        let ranges: Vec<_> = feature
            .ranges
            .iter()
            .filter_map(|range| {
                // An insertion site goes only if the replaced bases surround it.
                if range.start == range.end {
                    let position = if range.start >= end {
                        shift(range.start)
                    } else if range.start <= start {
                        range.start
                    } else {
                        return None;
                    };

                    return Some(position..position);
                }

                let new_start = if range.start >= end {
                    shift(range.start)
                } else if range.start <= start {
                    range.start
                } else {
                    start + added
                };

                let new_end = if range.end <= start {
                    range.end
                } else if range.end >= end {
                    shift(range.end)
                } else {
                    start
                };

                (new_end > new_start).then_some(new_start..new_end)
            })
            .collect();

        let keep = keeps_feature(&feature.ranges, &ranges);
        feature.ranges = ranges;
        keep
    });
}

fn replace_raw(seq: &mut Sequence, start: usize, end: usize, text: &str) -> String {
    let removed = seq.residues[start..end].to_owned();

    seq.residues.replace_range(start..end, text);

    adjust_features(&mut seq.features, start, end, text.len());

    removed
}

struct Edit {
    start: usize,
    removed: String,
    inserted: String,
    features_before: Vec<Feature>,
    /// Features after a feature-only edit; residue edits are replayed on redo.
    features_after: Option<Vec<Feature>>,

    state_before: u64,
    state_after: u64,
}

pub struct History {
    undo: Vec<Edit>,
    redo: Vec<Edit>,

    /// Revisión de ejecución.
    ///
    /// Cambia al editar, deshacer o rehacer.
    /// Puede utilizarse para invalidar análisis.
    pub version: u64,

    /// Identidad del estado de la rama actual.
    current_state: u64,

    /// Identidad del estado marcado como guardado.
    saved_state: u64,

    /// Las nuevas ramas reciben identidades nuevas.
    next_state: u64,
}

impl Default for History {
    fn default() -> Self {
        Self {
            undo: Vec::new(),
            redo: Vec::new(),

            version: 0,

            current_state: 0,
            saved_state: 0,
            next_state: 1,
        }
    }
}

impl History {
    pub fn can_undo(&self) -> bool {
        !self.undo.is_empty()
    }

    pub fn can_redo(&self) -> bool {
        !self.redo.is_empty()
    }

    /// Estado de cambios de la secuencia dentro
    /// de este historial.
    ///
    /// No incluye todavía cambios externos:
    /// primers, condiciones de PCR, nombre, etc.
    #[cfg(test)]
    pub fn is_dirty(&self) -> bool {
        self.current_state != self.saved_state
    }

    pub fn mark_saved(&mut self) {
        self.saved_state = self.current_state;
    }

    fn allocate_state(&mut self) -> u64 {
        let state = self.next_state;

        self.next_state = self
            .next_state
            .checked_add(1)
            .expect("Se agotaron las identidades del historial");

        state
    }

    fn bump_version(&mut self) {
        self.version = self.version.wrapping_add(1);
    }

    /// Reemplaza [start, end) por text.
    ///
    /// Devuelve false si el contenido no cambia.
    pub fn apply(&mut self, seq: &mut Sequence, start: usize, end: usize, text: &str) -> bool {
        let len = seq.len();

        let first = start.min(len);

        let second = end.min(len);

        let start = first.min(second);

        let end = first.max(second);

        if &seq.residues[start..end] == text {
            return false;
        }

        let features_before = seq.features.clone();

        let state_before = self.current_state;

        let state_after = self.allocate_state();

        let removed = replace_raw(seq, start, end, text);

        self.undo.push(Edit {
            start,
            removed,
            inserted: text.to_owned(),
            features_before,
            features_after: None,
            state_before,
            state_after,
        });

        if self.undo.len() > MAX_UNDO {
            self.undo.remove(0);
        }

        self.redo.clear();

        self.current_state = state_after;

        self.bump_version();

        true
    }

    /// Registra un cambio de anotaciones que no modifica la secuencia.
    pub fn record_feature_change(
        &mut self,
        features_before: Vec<Feature>,
        features_after: Vec<Feature>,
    ) -> bool {
        if features_before == features_after {
            return false;
        }

        let state_before = self.current_state;
        let state_after = self.allocate_state();

        self.undo.push(Edit {
            start: 0,
            removed: String::new(),
            inserted: String::new(),
            features_before,
            features_after: Some(features_after),
            state_before,
            state_after,
        });

        if self.undo.len() > MAX_UNDO {
            self.undo.remove(0);
        }

        self.redo.clear();
        self.current_state = state_after;
        self.bump_version();

        true
    }

    /// Deshace la última edición y devuelve
    /// el rango que conviene seleccionar.
    pub fn undo(&mut self, seq: &mut Sequence) -> Option<Range<usize>> {
        let edit = self.undo.pop()?;
        let feature_only = edit.removed.is_empty() && edit.inserted.is_empty();

        let end = edit.start + edit.inserted.len();

        if !feature_only {
            replace_raw(seq, edit.start, end, &edit.removed);
        }

        seq.features = edit.features_before.clone();

        let selection = if feature_only {
            first_feature_range(&seq.features)
        } else {
            edit.start..edit.start + edit.removed.len()
        };

        self.current_state = edit.state_before;

        self.redo.push(edit);

        self.bump_version();

        Some(selection)
    }

    /// Rehace la última edición deshecha.
    pub fn redo(&mut self, seq: &mut Sequence) -> Option<Range<usize>> {
        let edit = self.redo.pop()?;
        let feature_only = edit.removed.is_empty() && edit.inserted.is_empty();

        let end = edit.start + edit.removed.len();

        if !feature_only {
            replace_raw(seq, edit.start, end, &edit.inserted);
        }

        if let Some(features) = &edit.features_after {
            seq.features = features.clone();
        }

        let selection = if feature_only {
            first_feature_range(&seq.features)
        } else {
            let caret = edit.start + edit.inserted.len();
            caret..caret
        };

        self.current_state = edit.state_after;

        self.undo.push(edit);

        self.bump_version();

        Some(selection)
    }
}

fn first_feature_range(features: &[Feature]) -> Range<usize> {
    features
        .iter()
        .flat_map(|feature| feature.ranges.iter())
        .next()
        .cloned()
        .unwrap_or(0..0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sanitize_skips_fasta_headers() {
        assert_eq!(sanitize(SeqKind::Dna, ">sc1 desc\nACGT\n"), "ACGT");
    }

    use crate::model::Strand;

    fn seq() -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.residues = "AAAACCCCGGGG".to_owned();

        sequence.features.push(Feature {
            name: "c".into(),
            kind: "misc".into(),
            strand: Strand::Forward,
            ranges: crate::model::single_range(4..8),
            qualifiers: Vec::new(),
        });

        sequence
    }

    fn feature_range(sequence: &Sequence) -> Option<Range<usize>> {
        sequence
            .features
            .first()
            .map(|feature| feature.ranges[0].clone())
    }

    #[test]
    fn insert_before_and_at_boundaries() {
        for (position, expected) in [(0, 6..10), (4, 6..10), (8, 4..8)] {
            let mut sequence = seq();
            let mut history = History::default();

            history.apply(&mut sequence, position, position, "TT");

            assert_eq!(feature_range(&sequence), Some(expected),);
        }
    }

    #[test]
    fn insert_inside_grows() {
        let mut sequence = seq();

        History::default().apply(&mut sequence, 6, 6, "TT");

        assert_eq!(feature_range(&sequence), Some(4..10),);

        assert_eq!(sequence.residues, "AAAACCTTCCGGGG",);
    }

    #[test]
    fn delete_shifts_trims_and_removes() {
        let mut sequence = seq();

        History::default().apply(&mut sequence, 0, 4, "");

        assert_eq!(feature_range(&sequence), Some(0..4),);

        let mut sequence = seq();

        History::default().apply(&mut sequence, 6, 10, "");

        assert_eq!(feature_range(&sequence), Some(4..6),);

        let mut sequence = seq();

        History::default().apply(&mut sequence, 4, 8, "");

        assert!(sequence.features.is_empty());
    }

    #[test]
    fn undo_redo_restore_everything() {
        let mut sequence = seq();
        let original = sequence.clone();

        let mut history = History::default();

        history.apply(&mut sequence, 4, 8, "");

        assert!(history.is_dirty());

        history.undo(&mut sequence);

        assert_eq!(sequence, original,);

        assert!(!history.is_dirty());

        history.redo(&mut sequence);

        assert!(sequence.features.is_empty());

        history.undo(&mut sequence);

        assert_eq!(sequence, original,);
    }

    #[test]
    fn sanitize_filters_input() {
        assert_eq!(sanitize(SeqKind::Dna, "ac gt\n1u",), "ACGT",);

        assert_eq!(sanitize(SeqKind::Rna, "acgu t",), "ACGU",);

        assert_eq!(reverse_complement(SeqKind::Rna, "AUG",), "CAU",);
    }

    #[test]
    fn undo_to_saved_state_is_clean() {
        let mut sequence = seq();
        let mut history = History::default();

        history.apply(&mut sequence, 0, 0, "TT");

        history.mark_saved();

        history.apply(&mut sequence, 2, 2, "GG");

        assert!(history.is_dirty());

        history.undo(&mut sequence);

        assert!(!history.is_dirty());
    }

    #[test]
    fn redo_to_saved_state_is_clean() {
        let mut sequence = seq();
        let mut history = History::default();

        history.apply(&mut sequence, 0, 0, "TT");

        history.mark_saved();

        history.undo(&mut sequence);

        assert!(history.is_dirty());

        history.redo(&mut sequence);

        assert!(!history.is_dirty());
    }

    #[test]
    fn new_branch_does_not_reuse_saved_state() {
        let mut sequence = seq();
        let mut history = History::default();

        history.apply(&mut sequence, 0, 0, "TT");

        history.mark_saved();

        history.undo(&mut sequence);

        history.apply(&mut sequence, 0, 0, "GG");

        assert!(history.is_dirty());

        assert!(!history.can_redo());
    }

    #[test]
    fn replacing_identical_text_does_not_create_edit() {
        let mut sequence = seq();
        let mut history = History::default();

        assert!(!history.apply(&mut sequence, 0, 4, "AAAA",));

        assert!(!history.can_undo());

        assert!(!history.is_dirty());

        assert_eq!(history.version, 0,);
    }

    #[test]
    fn analysis_version_changes_during_undo_and_redo() {
        let mut sequence = seq();
        let mut history = History::default();

        history.apply(&mut sequence, 0, 0, "TT");

        assert_eq!(history.version, 1,);

        history.undo(&mut sequence);

        assert_eq!(history.version, 2,);

        history.redo(&mut sequence);

        assert_eq!(history.version, 3,);
    }

    #[test]
    fn feature_changes_are_undoable_and_redoable() {
        let mut sequence = seq();
        let before = sequence.features.clone();
        sequence.features[0].ranges = crate::model::single_range(8..12);
        let after = sequence.features.clone();
        let mut history = History::default();

        assert!(history.record_feature_change(before, after));
        assert_eq!(history.undo(&mut sequence), Some(4..8));
        assert_eq!(feature_range(&sequence), Some(4..8));

        assert_eq!(history.redo(&mut sequence), Some(8..12));
        assert_eq!(feature_range(&sequence), Some(8..12));
    }

    #[test]
    fn insertion_features_survive_edits_around_them() {
        // (start, end, text, position of the insertion at 6 afterwards)
        for (start, end, text, expected) in [
            (0, 0, "T", Some(7)),
            (9, 9, "T", Some(6)),
            (6, 6, "T", Some(7)),
            (0, 2, "", Some(4)),
            (4, 6, "", Some(4)),
            (6, 8, "", Some(6)),
            (4, 8, "", None),
            (5, 7, "TT", None),
        ] {
            let mut sequence = seq();
            sequence.features[0].ranges = crate::model::single_range(6..6);
            let original = sequence.clone();
            let mut history = History::default();

            history.apply(&mut sequence, start, end, text);

            let expected = expected.map(|position| position..position);
            assert_eq!(
                feature_range(&sequence),
                expected,
                "{start}..{end} {text:?}"
            );

            history.undo(&mut sequence);
            assert_eq!(sequence, original);

            history.redo(&mut sequence);
            assert_eq!(feature_range(&sequence), expected);
        }
    }

    #[test]
    fn deleting_every_base_of_a_feature_drops_it_despite_insertions() {
        let mut sequence = seq();
        sequence.features[0].ranges = vec![4..6, 9..9];
        let original = sequence.clone();
        let mut history = History::default();

        history.apply(&mut sequence, 3, 7, "");

        assert!(sequence.features.is_empty());
        history.undo(&mut sequence);
        assert_eq!(sequence, original);
    }

    #[test]
    fn insertions_replay_features_and_deletions_restore_them() {
        // Insertion at a feature's start, at its end and at a zero-length site.
        for (range, position) in [(4..8, 4), (4..8, 8), (6..6, 6)] {
            let mut sequence = seq();
            sequence.features[0].ranges = crate::model::single_range(range);
            let original = sequence.clone();
            let mut history = History::default();

            history.apply(&mut sequence, position, position, "TT");
            let edited = sequence.clone();
            assert!(history.undo.last().unwrap().features_after.is_none());

            history.undo(&mut sequence);
            assert_eq!(sequence, original);
            history.redo(&mut sequence);
            assert_eq!(sequence, edited);
        }

        let mut sequence = seq();
        let original = sequence.clone();
        let mut history = History::default();

        history.apply(&mut sequence, 3, 9, "");
        assert!(sequence.features.is_empty());
        history.undo(&mut sequence);
        assert_eq!(sequence, original);
        history.redo(&mut sequence);
        assert!(sequence.features.is_empty());
    }
}
