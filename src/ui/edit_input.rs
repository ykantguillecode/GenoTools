//! Teclado del editor de secuencia: traduce eventos de egui en edición o movimiento del cursor.

use eframe::egui;

use crate::model::Sequence;
use crate::ui::seqview::SeqViewState;

pub enum EditCmd {
    Replace {
        start: usize,
        end: usize,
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
    text: String,
}

/// Mueve el cursor directamente y devuelve, como mucho, una edición por fotograma.
pub fn read(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState) -> Option<EditCmd> {
    if ui.ctx().egui_wants_keyboard_input() {
        return None;
    }
    let len = seq.len();

    let k = ui.input(|i| {
        let cmd = i.modifiers.command;
        let mut k = Keys::default();
        k.undo = cmd && !i.modifiers.shift && i.key_pressed(egui::Key::Z);
        k.redo = cmd
            && (i.key_pressed(egui::Key::Y) || (i.modifiers.shift && i.key_pressed(egui::Key::Z)));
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
        k
    });

    if k.undo {
        return Some(EditCmd::Undo);
    }
    if k.redo {
        return Some(EditCmd::Redo);
    }

    let sel = view.selection();
    // Zona sobre la que actuar: la selección o, si no hay, el cursor.
    let target: Option<(usize, usize)> = match sel {
        Some((lo, hi)) => Some((lo, (hi + 1).min(len))),
        None => match view.caret {
            Some(c) => Some((c.min(len), c.min(len))),
            None if len == 0 => Some((0, 0)),
            None => None,
        },
    };

    if k.cut {
        if let Some((a, b)) = target {
            if a < b {
                ui.ctx().copy_text(seq.residues[a..b].to_owned());
                return Some(EditCmd::Replace {
                    start: a,
                    end: b,
                    text: String::new(),
                });
            }
        }
    }
    if !k.text.is_empty() {
        if let Some((a, b)) = target {
            return Some(EditCmd::Replace {
                start: a,
                end: b,
                text: k.text,
            });
        }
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
        view.anchor = None;
        view.caret = Some(new);
        view.scroll_to = Some(new);
    }
    None
}
