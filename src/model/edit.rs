use super::{Feature, SeqKind, Sequence};
use crate::analysis::iupac;
use std::ops::Range;

const MAX_UNDO: usize = 200;

/// Deja solo caracteres válidos para el tipo de secuencia, en mayúsculas.
pub fn sanitize(kind: SeqKind, text: &str) -> String {
    let ok = |c: char| match kind {
        SeqKind::Dna => "ACGTRYSWKMBDHVN".contains(c),
        SeqKind::Rna => "ACGURYSWKMBDHVN".contains(c),
        SeqKind::Protein => c.is_ascii_uppercase() || c == '*',
    };
    text.chars()
        .map(|c| c.to_ascii_uppercase())
        .filter(|&c| ok(c))
        .collect()
}

/// Complemento inverso respetando RNA (U en lugar de T).
/// Complemento inverso respetando RNA (U en lugar de T).
pub fn reverse_complement(kind: SeqKind, s: &str) -> String {
    iupac::reverse_complement(s, kind == SeqKind::Rna)
}

/// Reajusta los features tras sustituir [start, end) por `added` bases nuevas.
/// - Lo que queda antes de `start` no cambia; lo que queda después de `end` se desplaza.
/// - Insertar justo en el límite de un feature no lo amplía; insertar dentro sí.
/// - Los tramos que quedan vacíos se eliminan; si un feature se queda sin tramos, desaparece.
fn adjust_features(features: &mut Vec<Feature>, start: usize, end: usize, added: usize) {
    let delta = added as isize - (end - start) as isize;
    let shift = |p: usize| (p as isize + delta) as usize;

    features.retain_mut(|f| {
        f.ranges = f
            .ranges
            .iter()
            .filter_map(|r| {
                let s = if r.start >= end {
                    shift(r.start)
                } else if r.start <= start {
                    r.start
                } else {
                    start + added // empezaba dentro de lo reemplazado
                };
                let e = if r.end <= start {
                    r.end
                } else if r.end >= end {
                    shift(r.end)
                } else {
                    start // acababa dentro de lo reemplazado
                };
                (e > s).then_some(s..e)
            })
            .collect();
        !f.ranges.is_empty()
    });
}

/// Sustituye residues[start..end] por `text` y reajusta los features.
/// Devuelve el texto eliminado. `residues` es ASCII, así que los índices en bytes son seguros.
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
    /// Features justo antes de la edición (se rellena de nuevo en cada rehacer).
    features_before: Vec<Feature>,
}

#[derive(Default)]
pub struct History {
    undo: Vec<Edit>,
    redo: Vec<Edit>,
    /// Aumenta con cada cambio: sirve para saber cuándo recalcular digestión y ORFs.
    pub version: u64,
    saved_version: u64,
}

impl History {
    pub fn can_undo(&self) -> bool {
        !self.undo.is_empty()
    }

    pub fn can_redo(&self) -> bool {
        !self.redo.is_empty()
    }

    pub fn is_dirty(&self) -> bool {
        self.version != self.saved_version
    }

    pub fn mark_saved(&mut self) {
        self.saved_version = self.version;
    }

    /// Reemplaza [start, end) por `text` (insertar: start == end; borrar: text vacío).
    /// Devuelve false si no hay nada que hacer.
    pub fn apply(&mut self, seq: &mut Sequence, start: usize, end: usize, text: &str) -> bool {
        let len = seq.len();
        let (a, b) = (start.min(len), end.min(len));
        let (start, end) = (a.min(b), a.max(b));
        let text = text.to_owned();
        if start == end && text.is_empty() {
            return false;
        }

        let features_before = seq.features.clone();
        let removed = replace_raw(seq, start, end, &text);
        self.undo.push(Edit {
            start,
            removed,
            inserted: text,
            features_before,
        });
        if self.undo.len() > MAX_UNDO {
            self.undo.remove(0);
        }
        self.redo.clear();
        self.version += 1;
        true
    }

    /// Deshace la última edición. Devuelve el rango que conviene seleccionar.
    pub fn undo(&mut self, seq: &mut Sequence) -> Option<Range<usize>> {
        let mut e = self.undo.pop()?;
        let end = e.start + e.inserted.len();
        replace_raw(seq, e.start, end, &e.removed);
        seq.features = std::mem::take(&mut e.features_before);
        let sel = e.start..e.start + e.removed.len();
        self.redo.push(e);
        self.version += 1;
        Some(sel)
    }

    /// Rehace la última edición deshecha. Devuelve el cursor resultante.
    pub fn redo(&mut self, seq: &mut Sequence) -> Option<Range<usize>> {
        let mut e = self.redo.pop()?;
        e.features_before = seq.features.clone();
        let end = e.start + e.removed.len();
        replace_raw(seq, e.start, end, &e.inserted);
        let caret = e.start + e.inserted.len();
        self.undo.push(e);
        self.version += 1;
        Some(caret..caret)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Strand;

    fn seq() -> Sequence {
        let mut s = Sequence::new_empty(SeqKind::Dna);
        s.residues = "AAAACCCCGGGG".to_owned();
        s.features.push(Feature {
            name: "c".into(),
            kind: "misc".into(),
            strand: Strand::Forward,
            ranges: vec![4..8],
            qualifiers: Vec::new(),
        });
        s
    }

    fn range(s: &Sequence) -> Option<Range<usize>> {
        s.features.first().map(|f| f.ranges[0].clone())
    }

    #[test]
    fn insert_before_and_at_boundaries() {
        let mut s = seq();
        let mut h = History::default();
        h.apply(&mut s, 0, 0, "TT");
        assert_eq!(range(&s), Some(6..10));

        let mut s = seq();
        h.apply(&mut s, 4, 4, "TT"); // justo al inicio: desplaza
        assert_eq!(range(&s), Some(6..10));

        let mut s = seq();
        h.apply(&mut s, 8, 8, "TT"); // justo al final: no amplía
        assert_eq!(range(&s), Some(4..8));
    }

    #[test]
    fn insert_inside_grows() {
        let mut s = seq();
        History::default().apply(&mut s, 6, 6, "TT");
        assert_eq!(range(&s), Some(4..10));
        assert_eq!(s.residues, "AAAACCTTCCGGGG");
    }

    #[test]
    fn delete_shifts_trims_and_removes() {
        let mut s = seq();
        History::default().apply(&mut s, 0, 4, "");
        assert_eq!(range(&s), Some(0..4));

        let mut s = seq();
        History::default().apply(&mut s, 6, 10, ""); // recorta
        assert_eq!(range(&s), Some(4..6));

        let mut s = seq();
        History::default().apply(&mut s, 4, 8, ""); // lo elimina
        assert!(s.features.is_empty());
    }

    #[test]
    fn undo_redo_restore_everything() {
        let mut s = seq();
        let original = s.clone();
        let mut h = History::default();
        h.apply(&mut s, 4, 8, ""); // elimina el feature
        assert!(h.is_dirty());

        h.undo(&mut s);
        assert_eq!(s.residues, original.residues);
        assert_eq!(range(&s), Some(4..8));

        h.redo(&mut s);
        assert!(s.features.is_empty());
        h.undo(&mut s);
        assert_eq!(range(&s), Some(4..8));
    }

    #[test]
    fn sanitize_filters_input() {
        assert_eq!(sanitize(SeqKind::Dna, "ac gt\n1u"), "ACGT");
        assert_eq!(sanitize(SeqKind::Rna, "acgu t"), "ACGU");
        assert_eq!(reverse_complement(SeqKind::Rna, "AUG"), "CAU");
    }
}
