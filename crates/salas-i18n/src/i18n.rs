//! Idioma de la interfaz. Cada texto declara inglés y es-ES en el punto de uso.

#[cfg(any(test, feature = "test-support"))]
use std::cell::Cell;
#[cfg(not(any(test, feature = "test-support")))]
use std::sync::atomic::{AtomicU8, Ordering};

#[derive(Clone, Copy, PartialEq, Eq, Debug, Default, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Lang {
    #[default]
    En,
    /// es-ES
    Es,
}

impl Lang {
    pub const ALL: [Lang; 2] = [Lang::En, Lang::Es];

    pub fn native_name(self) -> &'static str {
        match self {
            Lang::En => "English",
            Lang::Es => "Español (España)",
        }
    }
}

// App: global, legible desde los hilos de trabajo. Tests: por hilo.
#[cfg(not(any(test, feature = "test-support")))]
static CURRENT: AtomicU8 = AtomicU8::new(0);
#[cfg(any(test, feature = "test-support"))]
thread_local! {
    static CURRENT: Cell<Lang> = const { Cell::new(Lang::En) };
}

#[cfg(not(any(test, feature = "test-support")))]
pub fn lang() -> Lang {
    match CURRENT.load(Ordering::Relaxed) {
        0 => Lang::En,
        _ => Lang::Es,
    }
}

#[cfg(not(any(test, feature = "test-support")))]
pub fn set_lang(lang: Lang) {
    CURRENT.store(lang as u8, Ordering::Relaxed);
}

#[cfg(any(test, feature = "test-support"))]
pub fn lang() -> Lang {
    CURRENT.get()
}

#[cfg(any(test, feature = "test-support"))]
pub fn set_lang(lang: Lang) {
    CURRENT.set(lang);
}

/// `tr!("English", "Español")` -> `&'static str`.
#[macro_export]
macro_rules! tr {
    ($en:tt, $es:tt) => {
        match $crate::i18n::lang() {
            $crate::i18n::Lang::En => $en,
            $crate::i18n::Lang::Es => $es,
        }
    };
}

/// `tr!` con argumentos de `format!` -> `String`.
#[macro_export]
macro_rules! trf {
    ($en:tt, $es:tt $(, $($a:tt)+)?) => {
        match $crate::i18n::lang() {
            $crate::i18n::Lang::En => format!($en $(, $($a)+)?),
            $crate::i18n::Lang::Es => format!($es $(, $($a)+)?),
        }
    };
}

/// `trf!` con singular y plural según `$n`.
#[macro_export]
macro_rules! trn {
    ($n:expr, $en1:tt, $en_n:tt, $es1:tt, $es_n:tt $(, $($a:tt)+)?) => {{
        let one = ($n) == 1;
        match ($crate::i18n::lang(), one) {
            ($crate::i18n::Lang::En, true) => format!($en1 $(, $($a)+)?),
            ($crate::i18n::Lang::En, false) => format!($en_n $(, $($a)+)?),
            ($crate::i18n::Lang::Es, true) => format!($es1 $(, $($a)+)?),
            ($crate::i18n::Lang::Es, false) => format!($es_n $(, $($a)+)?),
        }
    }};
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_language_is_english_and_tr_switches() {
        assert_eq!(lang(), Lang::En);
        assert_eq!(tr!("Undo", "Deshacer"), "Undo");

        set_lang(Lang::Es);
        assert_eq!(tr!("Undo", "Deshacer"), "Deshacer");
    }

    #[test]
    fn trf_resolves_inline_captures() {
        let path = "a.gb";
        assert_eq!(trf!("Saved {path}", "Guardado {path}"), "Saved a.gb");

        set_lang(Lang::Es);
        assert_eq!(trf!("Saved {path}", "Guardado {path}"), "Guardado a.gb");
    }

    #[test]
    fn trn_picks_singular_and_plural() {
        let files = |count: usize| {
            trn!(
                count,
                "{count} file",
                "{count} files",
                "{count} archivo",
                "{count} archivos"
            )
        };
        assert_eq!((files(1), files(2)), ("1 file".into(), "2 files".into()));

        set_lang(Lang::Es);
        assert_eq!(
            (files(1), files(2)),
            ("1 archivo".into(), "2 archivos".into())
        );
    }
}
