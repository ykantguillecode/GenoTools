//! Teclado del editor de secuencia: traduce eventos de egui en edición o movimiento del cursor.

use eframe::egui;

use crate::model::{Sequence, Span, Topology};
use crate::ui::seqview::SeqViewState;
use crate::ui::shortcuts;

pub enum EditCmd {
    Replace {
        start: usize,
        end: usize,
        text: String,
    },
    /// Sustituye una selección circular que cruza el origen.
    ReplaceSpan {
        span: Span,
        text: String,
    },
    Undo,
    Redo,
}

#[derive(Default)]
struct Keys {
    undo: bool,
    redo: bool,
    cut: bool,
    back: bool,
    del: bool,
    left: bool,
    right: bool,
    home: bool,
    end: bool,
    shift: bool,
    text: String,
}

/// Mueve el cursor directamente y devuelve, como mucho, una edición por fotograma.
pub fn read(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState) -> Option<EditCmd> {
    if shortcuts::keyboard_taken(ui.ctx()) {
        return None;
    }
    let len = seq.len();

    let k = ui.input(|i| {
        let cmd = i.modifiers.command;
        let mut k = Keys {
            undo: cmd && !i.modifiers.shift && i.key_pressed(egui::Key::Z),
            redo: [shortcuts::REDO, shortcuts::REDO_ALT].iter().any(|redo| {
                i.modifiers.matches_logically(redo.modifiers) && i.key_pressed(redo.logical_key)
            }),
            ..Keys::default()
        };
        for e in &i.events {
            match e {
                egui::Event::Text(t) | egui::Event::Paste(t) => k.text.push_str(t),
                egui::Event::Cut => k.cut = true,
                _ => {}
            }
        }
        k.back = i.key_pressed(egui::Key::Backspace);
        k.del = i.key_pressed(egui::Key::Delete);
        k.left = i.key_pressed(egui::Key::ArrowLeft);
        k.right = i.key_pressed(egui::Key::ArrowRight);
        k.home = i.key_pressed(egui::Key::Home);
        k.end = i.key_pressed(egui::Key::End);
        k.shift = i.modifiers.shift;
        k
    });

    if k.undo {
        return Some(EditCmd::Undo);
    }
    if k.redo {
        return Some(EditCmd::Redo);
    }

    let span = view.selection(len);
    if let Some(span) = span.filter(|span| span.wraps(len)) {
        // Solo los circulares editan una selección que cruza el origen.
        if seq.topology != Topology::Circular || span.len > len {
            return None;
        }
        let replace = |text: String| Some(EditCmd::ReplaceSpan { span, text });
        if k.cut {
            ui.ctx()
                .copy_text(seq.span_residues(span).unwrap_or_default());
            return replace(String::new());
        }
        if !k.text.is_empty() {
            return replace(k.text);
        }
        if k.back || k.del {
            return replace(String::new());
        }
        if k.left || k.right || k.home || k.end {
            let new = if k.home {
                0
            } else if k.end {
                len
            } else if k.left {
                span.start
            } else {
                (span.start + span.len) % len
            };
            view.clear_selection();
            view.caret = Some(new);
            view.scroll_to = Some(new);
        }
        return None;
    }
    let sel = span.map(|span| (span.start, span.start + span.len - 1));
    // Zona sobre la que actuar: la selección o, si no hay, el cursor.
    let target: Option<(usize, usize)> = match sel {
        Some((lo, hi)) => Some((lo, (hi + 1).min(len))),
        None => match view.caret {
            Some(c) => Some((c.min(len), c.min(len))),
            None if len == 0 => Some((0, 0)),
            None => None,
        },
    };

    if k.cut
        && let Some((a, b)) = target
        && a < b
    {
        ui.ctx().copy_text(seq.residues[a..b].to_owned());
        return Some(EditCmd::Replace {
            start: a,
            end: b,
            text: String::new(),
        });
    }
    if !k.text.is_empty()
        && let Some((a, b)) = target
    {
        return Some(EditCmd::Replace {
            start: a,
            end: b,
            text: k.text,
        });
    }
    if k.back || k.del {
        if sel.is_some() {
            if let Some((a, b)) = target {
                return Some(EditCmd::Replace {
                    start: a,
                    end: b,
                    text: String::new(),
                });
            }
        } else if let Some(c) = view.caret {
            let c = c.min(len);
            if k.back && c > 0 {
                return Some(EditCmd::Replace {
                    start: c - 1,
                    end: c,
                    text: String::new(),
                });
            }
            if k.del && c < len {
                return Some(EditCmd::Replace {
                    start: c,
                    end: c + 1,
                    text: String::new(),
                });
            }
        }
    }

    // Mayús+flecha amplía la selección por el camino del arrastre (`select`/`drag_head_to`).
    if k.shift && (k.left != k.right) && !k.home && !k.end && len > 0 {
        let circular = seq.topology == Topology::Circular;
        let step = |at: usize| match (k.right, circular) {
            (true, true) => (at + 1) % len,
            (true, false) => (at + 1).min(len - 1),
            (false, true) => (at + len - 1) % len,
            (false, false) => at.saturating_sub(1),
        };
        if sel.is_some() {
            view.drag_head_to(step(view.head), len, circular);
        } else if let Some(c) = view.caret {
            let c = c.min(len);
            // El cursor es un límite entre bases: la primera base es la contigua en esa dirección.
            let base = if k.right {
                c.min(len - 1)
            } else {
                c.saturating_sub(1).min(len - 1)
            };
            view.select(base, base);
            view.caret = None;
        }
        return None;
    }

    if k.left || k.right || k.home || k.end {
        let new = if k.home {
            0
        } else if k.end {
            len
        } else if k.left {
            match sel {
                Some((lo, _)) => lo,
                None => view.caret.unwrap_or(0).saturating_sub(1),
            }
        } else {
            match sel {
                Some((_, hi)) => (hi + 1).min(len),
                None => (view.caret.unwrap_or(0) + 1).min(len),
            }
        };
        view.clear_selection();
        view.caret = Some(new);
        view.scroll_to = Some(new);
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::SeqKind;
    use egui_kittest::Harness;

    #[test]
    fn shift_turns_undo_into_redo() {
        let sequence = Sequence::new_empty(SeqKind::Dna);
        let mut harness = Harness::new_ui_state(
            |ui, last: &mut Option<EditCmd>| {
                if let Some(command) = read(ui, &sequence, &mut SeqViewState::new(&sequence)) {
                    *last = Some(command);
                }
            },
            None,
        );

        harness.key_press_modifiers(
            egui::Modifiers::COMMAND | egui::Modifiers::SHIFT,
            egui::Key::Z,
        );
        harness.run();
        assert!(matches!(harness.state(), Some(EditCmd::Redo)));

        harness.key_press_modifiers(egui::Modifiers::COMMAND, egui::Key::Z);
        harness.run();
        assert!(matches!(harness.state(), Some(EditCmd::Undo)));
    }

    #[test]
    fn delete_on_wrapping_selection_emits_span_edit() {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "ACGTACGTAC".to_owned();
        sequence.topology = Topology::Circular;
        let mut view = SeqViewState::new(&sequence);
        view.select_span(Span { start: 8, len: 4 }, 10);
        let mut harness = Harness::new_ui_state(
            |ui, (view, last): &mut (SeqViewState, Option<EditCmd>)| {
                if let Some(command) = read(ui, &sequence, view) {
                    *last = Some(command);
                }
            },
            (view, None),
        );
        harness.key_press(egui::Key::Delete);
        harness.run();
        assert!(matches!(
            &harness.state().1,
            Some(EditCmd::ReplaceSpan { span, text }) if *span == (Span { start: 8, len: 4 }) && text.is_empty()
        ));
    }
}
