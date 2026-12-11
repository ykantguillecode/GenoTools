use std::ops::Range;

use crate::analysis::iupac;

use super::primer::Primer;
use super::{DocumentData, Feature, SeqKind, Sequence, Span, Strand, Topology, keeps_feature};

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

/// Residuos y features tras sustituir por `text` una selección circular que cruza el origen.
///
/// El texto queda en el índice 0 del resultado.
// shortcut: whole-document undo entry (~2n), upgrade to grouped edits if genomes make undo memory hurt
pub fn replaced_across_origin(seq: &Sequence, span: Span, text: &str) -> (String, Vec<Feature>) {
    let n = seq.len();
    let end = span.start + span.len - n;
    let mut copy = seq.clone();
    replace_raw(&mut copy, span.start, n, "");
    replace_raw(&mut copy, 0, end, text);
    (copy.residues, copy.features)
}

struct Edit {
    start: usize,
    removed: String,
    inserted: String,
    features_before: Vec<Feature>,
    /// Features after a feature-only edit; residue edits are replayed on redo.
    features_after: Option<Vec<Feature>>,
    /// Sustitución de toda la secuencia (rotar, complemento inverso).
    whole: bool,
    /// Primers [antes, después] cuando la edición los cambia.
    primers: Option<[Vec<Primer>; 2]>,
    /// Topología [antes, después] cuando la edición la cambia.
    topology: Option<[Topology; 2]>,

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
            whole: false,
            primers: None,
            topology: None,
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
            whole: false,
            primers: None,
            topology: None,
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

    fn push_edit(&mut self, mut edit: Edit) {
        edit.state_before = self.current_state;
        edit.state_after = self.allocate_state();
        self.current_state = edit.state_after;

        self.undo.push(edit);

        if self.undo.len() > MAX_UNDO {
            self.undo.remove(0);
        }

        self.redo.clear();
        self.bump_version();
    }

    /// Sustituye residuos y anotaciones como una sola edición.
    ///
    /// No pasa por `apply`: un complemento inverso palindrómico o una rotación
    /// periódica dejan el texto igual y solo mueven las anotaciones.
    pub fn replace_all(
        &mut self,
        seq: &mut Sequence,
        residues: String,
        features: Vec<Feature>,
    ) -> bool {
        if seq.residues == residues && seq.features == features {
            return false;
        }

        let features_before = seq.features.clone();
        let removed = replace_raw(seq, 0, seq.residues.len(), &residues);
        seq.features = features.clone();

        self.push_edit(Edit {
            start: 0,
            removed,
            inserted: residues,
            features_before,
            features_after: Some(features),
            whole: true,
            primers: None,
            topology: None,
            state_before: 0,
            state_after: 0,
        });

        true
    }

    /// Registra un cambio de primers o topología ya aplicado a `data`.
    pub fn record_meta_change(
        &mut self,
        data: &DocumentData,
        primers_before: Vec<Primer>,
        topology_before: Topology,
    ) -> bool {
        let primers =
            (primers_before != data.primers).then(|| [primers_before, data.primers.clone()]);
        let topology = (topology_before != data.sequence.topology)
            .then_some([topology_before, data.sequence.topology]);

        if primers.is_none() && topology.is_none() {
            return false;
        }

        self.push_edit(Edit {
            start: 0,
            removed: String::new(),
            inserted: String::new(),
            features_before: data.sequence.features.clone(),
            features_after: None,
            whole: false,
            primers,
            topology,
            state_before: 0,
            state_after: 0,
        });

        true
    }

    /// Deshace la última edición.
    ///
    /// `None` externo: nada que deshacer. `None` interno: conservar la
    /// selección y solo reanalizar.
    pub fn undo(&mut self, data: &mut DocumentData) -> Option<Option<Range<usize>>> {
        let edit = self.undo.pop()?;
        let seq = &mut data.sequence;
        let feature_only = edit.removed.is_empty() && edit.inserted.is_empty();

        let end = edit.start + edit.inserted.len();

        if !feature_only {
            replace_raw(seq, edit.start, end, &edit.removed);
        }

        seq.features = edit.features_before.clone();

        if let Some([before, _]) = &edit.primers {
            data.primers = before.clone();
        }

        if let Some([before, _]) = edit.topology {
            data.sequence.topology = before;
        }

        let selection = if edit.whole || edit.primers.is_some() || edit.topology.is_some() {
            None
        } else if feature_only {
            Some(first_feature_range(&data.sequence.features))
        } else {
            Some(edit.start..edit.start + edit.removed.len())
        };

        self.current_state = edit.state_before;

        self.redo.push(edit);

        self.bump_version();

        Some(selection)
    }

    /// Rehace la última edición deshecha; mismo contrato que `undo`.
    pub fn redo(&mut self, data: &mut DocumentData) -> Option<Option<Range<usize>>> {
        let edit = self.redo.pop()?;
        let seq = &mut data.sequence;
        let feature_only = edit.removed.is_empty() && edit.inserted.is_empty();

        let end = edit.start + edit.removed.len();

        if !feature_only {
            replace_raw(seq, edit.start, end, &edit.inserted);
        }

        if let Some(features) = &edit.features_after {
            seq.features = features.clone();
        }

        if let Some([_, after]) = &edit.primers {
            data.primers = after.clone();
        }

        if let Some([_, after]) = edit.topology {
            data.sequence.topology = after;
        }

        let selection = if edit.whole || edit.primers.is_some() || edit.topology.is_some() {
            None
        } else if feature_only {
            Some(first_feature_range(&data.sequence.features))
        } else {
            let caret = edit.start + edit.inserted.len();
            Some(caret..caret)
        };

        self.current_state = edit.state_after;

        self.undo.push(edit);

        self.bump_version();

        Some(selection)
    }
}

/// Gira el origen: la base `k` pasa a ser la primera.
pub fn rotated(seq: &Sequence, k: usize) -> (String, Vec<Feature>) {
    let n = seq.residues.len();

    if n == 0 || k % n == 0 {
        return (seq.residues.clone(), seq.features.clone());
    }

    let k = k % n;
    let residues = format!("{}{}", &seq.residues[k..], &seq.residues[..k]);
    let shift = |p: usize| (p + n - k) % n;

    let features = seq
        .features
        .iter()
        .map(|feature| {
            let mut out: Vec<Range<usize>> = Vec::new();

            for (i, range) in feature.ranges.iter().enumerate() {
                let (a, b) = (range.start, range.end);
                let mut pieces = Vec::new();

                if a == b {
                    pieces.push(shift(a)..shift(a));
                } else if a < k && b > k {
                    pieces.push(shift(a)..n);
                    pieces.push(0..b - k);
                } else {
                    // Entera a un lado de k; b == k acaba en n, no en 0.
                    let new_a = shift(a);
                    pieces.push(new_a..new_a + (b - a));
                }

                // Los trozos que tocaban el origen viejo y vuelven a tocarse se funden.
                let crossed_old_origin = i > 0 && feature.ranges[i - 1].end == n && a == 0 && b > a;

                if crossed_old_origin && out.last().is_some_and(|last| last.end == pieces[0].start)
                {
                    let first = pieces.remove(0);
                    out.last_mut().unwrap().end = first.end;
                }

                out.extend(pieces);
            }

            Feature {
                ranges: out,
                ..feature.clone()
            }
        })
        .collect();

    (residues, features)
}

/// Complemento inverso de la secuencia y de sus anotaciones.
pub fn reverse_complemented(seq: &Sequence) -> (String, Vec<Feature>) {
    let n = seq.residues.len();
    let residues = reverse_complement(seq.kind, &seq.residues);

    let features = seq
        .features
        .iter()
        .map(|feature| Feature {
            // Invertir el orden mantiene [a..n, 0..b] cruzando el origen.
            ranges: feature
                .ranges
                .iter()
                .rev()
                .map(|range| n - range.end..n - range.start)
                .collect(),
            strand: match feature.strand {
                Strand::Forward => Strand::Reverse,
                Strand::Reverse => Strand::Forward,
            },
            ..feature.clone()
        })
        .collect();

    (residues, features)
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

    fn undo(history: &mut History, sequence: &mut Sequence) -> Option<Range<usize>> {
        let mut data = DocumentData::new(std::mem::replace(
            sequence,
            Sequence::new_empty(SeqKind::Dna),
        ));
        let result = history.undo(&mut data);
        *sequence = data.sequence;
        result.flatten()
    }

    fn redo(history: &mut History, sequence: &mut Sequence) -> Option<Range<usize>> {
        let mut data = DocumentData::new(std::mem::replace(
            sequence,
            Sequence::new_empty(SeqKind::Dna),
        ));
        let result = history.redo(&mut data);
        *sequence = data.sequence;
        result.flatten()
    }

    fn feature_range(sequence: &Sequence) -> Option<Range<usize>> {
        sequence
            .features
            .first()
            .map(|feature| feature.ranges[0].clone())
    }

    fn wrap_features(ranges: Vec<Range<usize>>) -> Sequence {
        let mut sequence = seq();
        sequence.features[0].ranges = ranges;
        sequence
    }

    #[test]
    fn delete_across_origin_keeps_middle() {
        let (residues, _) = replaced_across_origin(&seq(), Span { start: 10, len: 4 }, "");
        assert_eq!(residues, "AACCCCGG");
    }

    #[test]
    fn replace_across_origin_inserts_at_origin() {
        let (residues, _) = replaced_across_origin(&seq(), Span { start: 10, len: 4 }, "tt");
        assert_eq!(residues, "ttAACCCCGG");
    }

    #[test]
    fn feature_containing_wrap_selection_wraps_new_origin() {
        let sequence = wrap_features(vec![9..12, 0..3]);
        let (_, features) = replaced_across_origin(&sequence, Span { start: 10, len: 4 }, "");
        assert_eq!(features[0].ranges, vec![7..8, 0..1]);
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

        undo(&mut history, &mut sequence);

        assert_eq!(sequence, original,);

        assert!(!history.is_dirty());

        redo(&mut history, &mut sequence);

        assert!(sequence.features.is_empty());

        undo(&mut history, &mut sequence);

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

        undo(&mut history, &mut sequence);

        assert!(!history.is_dirty());
    }

    #[test]
    fn redo_to_saved_state_is_clean() {
        let mut sequence = seq();
        let mut history = History::default();

        history.apply(&mut sequence, 0, 0, "TT");

        history.mark_saved();

        undo(&mut history, &mut sequence);

        assert!(history.is_dirty());

        redo(&mut history, &mut sequence);

        assert!(!history.is_dirty());
    }

    #[test]
    fn new_branch_does_not_reuse_saved_state() {
        let mut sequence = seq();
        let mut history = History::default();

        history.apply(&mut sequence, 0, 0, "TT");

        history.mark_saved();

        undo(&mut history, &mut sequence);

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

        undo(&mut history, &mut sequence);

        assert_eq!(history.version, 2,);

        redo(&mut history, &mut sequence);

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
        assert_eq!(undo(&mut history, &mut sequence), Some(4..8));
        assert_eq!(feature_range(&sequence), Some(4..8));

        assert_eq!(redo(&mut history, &mut sequence), Some(8..12));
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

            undo(&mut history, &mut sequence);
            assert_eq!(sequence, original);

            redo(&mut history, &mut sequence);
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
        undo(&mut history, &mut sequence);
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

            undo(&mut history, &mut sequence);
            assert_eq!(sequence, original);
            redo(&mut history, &mut sequence);
            assert_eq!(sequence, edited);
        }

        let mut sequence = seq();
        let original = sequence.clone();
        let mut history = History::default();

        history.apply(&mut sequence, 3, 9, "");
        assert!(sequence.features.is_empty());
        undo(&mut history, &mut sequence);
        assert_eq!(sequence, original);
        redo(&mut history, &mut sequence);
        assert!(sequence.features.is_empty());
    }

    fn feat(ranges: Vec<Range<usize>>, strand: Strand) -> Feature {
        Feature {
            name: "f".into(),
            kind: "misc".into(),
            strand,
            ranges,
            qualifiers: Vec::new(),
        }
    }

    fn circ(residues: &str, features: Vec<Feature>) -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = residues.to_owned();
        sequence.features = features;
        sequence
    }

    #[test]
    fn whole_replace_undo_redo_round_trips() {
        let mut data = DocumentData::new(seq());
        let original = data.sequence.clone();
        let (residues, features) = reverse_complemented(&original);
        let mut history = History::default();

        assert!(history.replace_all(&mut data.sequence, residues, features));
        let edited = data.sequence.clone();
        assert_ne!(edited, original);
        assert!(history.is_dirty());

        assert_eq!(history.undo(&mut data), Some(None));
        assert_eq!(data.sequence, original);
        assert!(!history.is_dirty());

        assert_eq!(history.redo(&mut data), Some(None));
        assert_eq!(data.sequence, edited);
    }

    #[test]
    fn whole_replace_with_identical_residues_but_new_features_is_recorded() {
        let mut data = DocumentData::new(circ("ACGT", vec![feat(vec![0..2], Strand::Forward)]));
        let original = data.sequence.clone();
        let mut history = History::default();

        let moved = vec![feat(vec![2..4], Strand::Forward)];
        assert!(history.replace_all(&mut data.sequence, "ACGT".into(), moved.clone()));
        assert_eq!(data.sequence.features, moved);

        assert!(!history.replace_all(&mut data.sequence, "ACGT".into(), moved));

        history.undo(&mut data);
        assert_eq!(data.sequence, original);
    }

    #[test]
    fn primer_change_is_undoable_and_redoable() {
        let mut data = DocumentData::new(seq());
        let mut history = History::default();
        let primer = Primer {
            name: "p".into(),
            sequence: "ACGT".into(),
            tail_len: 0,
            color: None,
        };

        data.primers.push(primer.clone());
        assert!(history.record_meta_change(&data, Vec::new(), data.sequence.topology));
        assert!(history.is_dirty());

        assert_eq!(history.undo(&mut data), Some(None));
        assert!(data.primers.is_empty());

        assert_eq!(history.redo(&mut data), Some(None));
        assert_eq!(data.primers, vec![primer]);
    }

    #[test]
    fn topology_change_is_undoable() {
        let mut data = DocumentData::new(seq());
        let mut history = History::default();

        data.sequence.topology = Topology::Circular;
        assert!(history.record_meta_change(&data, Vec::new(), Topology::Linear));

        history.undo(&mut data);
        assert_eq!(data.sequence.topology, Topology::Linear);
        history.redo(&mut data);
        assert_eq!(data.sequence.topology, Topology::Circular);
    }

    #[test]
    fn unchanged_meta_is_not_recorded() {
        let data = DocumentData::new(seq());
        let mut history = History::default();

        assert!(!history.record_meta_change(&data, Vec::new(), data.sequence.topology));
        assert!(!history.can_undo());
        assert_eq!(history.version, 0);
    }

    #[test]
    fn meta_undo_returns_no_selection() {
        // The sequence has a feature: a feature-only branch would select it.
        let mut data = DocumentData::new(seq());
        let mut history = History::default();

        data.sequence.topology = Topology::Circular;
        history.record_meta_change(&data, Vec::new(), Topology::Linear);

        assert_eq!(history.undo(&mut data), Some(None));
        assert_eq!(history.redo(&mut data), Some(None));
        assert_eq!(history.undo(&mut data), Some(None));
        assert_eq!(history.undo(&mut data), None);
    }

    #[test]
    fn rotate_splits_straddling_feature() {
        let sequence = circ("ACGTACGTAC", vec![feat(vec![3..7], Strand::Forward)]);
        let (residues, features) = rotated(&sequence, 5);

        assert_eq!(residues, "CGTACACGTA");
        assert_eq!(features[0].ranges, vec![8..10, 0..2]);
        assert!(features[0].crosses_origin(10));
    }

    #[test]
    fn rotate_back_restores_original() {
        let sequence = circ(
            "ACGTACGTAC",
            vec![
                feat(vec![3..7], Strand::Forward),
                feat(vec![8..10, 0..2], Strand::Reverse),
                feat(vec![1..1], Strand::Forward),
            ],
        );

        for k in 1..10 {
            let (residues, features) = rotated(&sequence, k);
            let mut mid = circ(&residues, features);
            mid.kind = sequence.kind;
            let (residues, features) = rotated(&mid, 10 - k);
            assert_eq!(residues, sequence.residues, "k={k}");
            assert_eq!(features, sequence.features, "k={k}");
        }
    }

    #[test]
    fn rotate_merges_feature_that_crossed_old_origin() {
        let sequence = circ("ACGTACGTAC", vec![feat(vec![8..10, 0..2], Strand::Forward)]);

        // Origin moves to 8: the feature becomes contiguous 0..4.
        let (_, features) = rotated(&sequence, 8);
        assert_eq!(features[0].ranges, vec![0..4]);

        // Origin moves to 1: the first piece joins, base 0 straddles and stays split.
        let (_, features) = rotated(&sequence, 1);
        assert_eq!(features[0].ranges, vec![7..10, 0..1]);
    }

    #[test]
    fn rotate_maps_insertion_sites() {
        let sequence = circ("ACGTACGTAC", vec![feat(vec![2..2], Strand::Forward)]);

        assert_eq!(rotated(&sequence, 5).1[0].ranges, vec![7..7]);
        assert_eq!(rotated(&sequence, 2).1[0].ranges, vec![0..0]);
        assert_eq!(rotated(&sequence, 3).1[0].ranges, vec![9..9]);
    }

    #[test]
    fn reverse_complement_flips_ranges_and_strand() {
        let sequence = circ("AACCGGTTAC", vec![feat(vec![1..4], Strand::Forward)]);
        let (residues, features) = reverse_complemented(&sequence);

        assert_eq!(residues, "GTAACCGGTT");
        assert_eq!(features[0].ranges, vec![6..9]);
        assert_eq!(features[0].strand, Strand::Reverse);
    }

    #[test]
    fn reverse_complement_keeps_origin_crossing_feature_crossing() {
        let sequence = circ("ACGTACGTAC", vec![feat(vec![8..10, 0..2], Strand::Forward)]);
        let (_, features) = reverse_complemented(&sequence);

        assert_eq!(features[0].ranges, vec![8..10, 0..2]);
        assert!(features[0].crosses_origin(10));
    }

    #[test]
    fn reverse_complement_twice_is_identity() {
        let sequence = circ(
            "AACCGGTTAC",
            vec![
                feat(vec![1..4], Strand::Forward),
                feat(vec![8..10, 0..3], Strand::Reverse),
                feat(vec![5..5], Strand::Forward),
            ],
        );
        let (residues, features) = reverse_complemented(&sequence);
        let (residues, features) = reverse_complemented(&circ(&residues, features));

        assert_eq!(residues, sequence.residues);
        assert_eq!(features, sequence.features);
    }
}
