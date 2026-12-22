//! Atajos de teclado compartidos por menús y manejadores globales.
//!
//! Las etiquetas se generan con `Context::format_shortcut` para que macOS
//! muestre Cmd en lugar de Ctrl.

use eframe::egui::{Context, Key, KeyboardShortcut, Modifiers};

pub const NEW: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::N);
pub const OPEN: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::O);
pub const SAVE: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::S);
pub const SAVE_AS: KeyboardShortcut =
    KeyboardShortcut::new(Modifiers::COMMAND.plus(Modifiers::SHIFT), Key::S);
/// Alias heredado de "Guardar sesión".
pub const SAVE_SESSION: KeyboardShortcut =
    KeyboardShortcut::new(Modifiers::COMMAND.plus(Modifiers::ALT), Key::S);
/// Alias heredado de "Guardar sesión como".
pub const SAVE_SESSION_AS: KeyboardShortcut = KeyboardShortcut::new(
    Modifiers::COMMAND
        .plus(Modifiers::ALT)
        .plus(Modifiers::SHIFT),
    Key::S,
);
pub const PRINT: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::P);
pub const FIND: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::F);
pub const CLOSE_TAB: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::W);
pub const QUIT: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::Q);
pub const EXPORT: KeyboardShortcut =
    KeyboardShortcut::new(Modifiers::COMMAND.plus(Modifiers::SHIFT), Key::E);
pub const UNDO: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::Z);
pub const REDO: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::Y);
/// Alias de "Rehacer".
pub const REDO_ALT: KeyboardShortcut =
    KeyboardShortcut::new(Modifiers::COMMAND.plus(Modifiers::SHIFT), Key::Z);
pub const CUT: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::X);
pub const PASTE: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::V);
pub const COPY: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::C);
pub const SELECT_ALL: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::A);

pub const VIEW_MAP: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::Num1);
pub const VIEW_SEQUENCE: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::Num2);
pub const VIEW_FEATURES: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::Num3);
pub const VIEW_ENZYMES: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::Num4);
pub const VIEW_PRIMERS: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::Num5);
pub const VIEW_STRUCTURE: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::Num6);

pub const SETTINGS: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::Comma);

/// Hay un diálogo modal delante: el teclado es suyo.
pub fn modal_open(ctx: &Context) -> bool {
    // Dato del frame anterior: así también cubre el frame en que se cierra.
    ctx.memory(|memory| memory.top_modal_layer().is_some())
}

/// El teclado es de un campo de texto o de un modal, no del documento.
pub fn keyboard_taken(ctx: &Context) -> bool {
    ctx.egui_wants_keyboard_input() || modal_open(ctx)
}

/// Consume un atajo una sola vez por frame.
pub fn consume(ctx: &Context, shortcut: KeyboardShortcut) -> bool {
    ctx.input_mut(|input| input.consume_shortcut(&shortcut))
}
