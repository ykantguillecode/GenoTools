//! Ajustes del usuario (`settings.json`): modelo, carga, guardado y tema.

use std::io::ErrorKind;
use std::ops::RangeInclusive;
use std::path::Path;

use eframe::egui;
use serde::{Deserialize, Serialize};
use serde_json::{Map, Value};

use crate::analysis::genetic_code::CODES;
use crate::analysis::primer_design::DesignOptions;
use crate::analysis::tm::TmParams;
use crate::i18n::{self, Lang};
use crate::model::Topology;
use crate::ui::app::config_path;
use crate::ui::display_panel::ORF_PRESETS;
use crate::ui::seqview::EnzymeFilter;
use crate::ui::theme;

const FILE_NAME: &str = "settings.json";
pub const PRIMER_LEN: RangeInclusive<usize> = 10..=60;
pub const PRIMER_TM: RangeInclusive<f64> = 40.0..=80.0;
pub const TM_DIFFERENCE: RangeInclusive<f64> = 0.5..=10.0;
pub const GC_PERCENT: RangeInclusive<f64> = 0.0..=100.0;
pub const PRODUCT_LEN: RangeInclusive<usize> = 20..=20_000;
pub(crate) const AUTOSAVE_MINUTES: [u32; 4] = [1, 2, 5, 10];
pub(crate) const RECENT_LIMITS: [usize; 3] = [5, 10, 20];

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ThemeChoice {
    #[default]
    System,
    Light,
    Dark,
}

/// Conjunto de enzimas con nombre, definido por el usuario.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct EnzymeSet {
    pub name: String,
    pub enzymes: Vec<String>,
}

pub(crate) const MAX_ENZYME_SETS: usize = 32;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Settings {
    pub language: Lang,
    pub theme: ThemeChoice,
    pub autosave_minutes: u32,
    pub recent_limit: usize,
    pub new_topology: Topology,
    pub show_features: bool,
    pub show_enzymes: bool,
    pub show_orfs: bool,
    pub enzyme_filter: EnzymeFilter,
    pub orf_min_aa: usize,
    /// Tabla NCBI usada cuando el archivo no indica ninguna.
    pub genetic_code: u8,
    pub primer_design: DesignOptions,
    pub reaction: TmParams,
    pub enzyme_sets: Vec<EnzymeSet>,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            language: Lang::En,
            theme: ThemeChoice::System,
            autosave_minutes: 2,
            recent_limit: 10,
            new_topology: Topology::Linear,
            show_features: true,
            show_enzymes: true,
            // `Document` ya mostraba los ORFs en secuencias cortas.
            show_orfs: true,
            enzyme_filter: EnzymeFilter::Unique6,
            orf_min_aa: 100,
            genetic_code: 1,
            primer_design: DesignOptions::default(),
            reaction: TmParams::default(),
            enzyme_sets: Vec::new(),
        }
    }
}

impl Settings {
    /// Devuelve a los valores permitidos lo que un archivo editado traiga fuera.
    pub fn sanitized(mut self) -> Self {
        let default = Self::default();

        if !AUTOSAVE_MINUTES.contains(&self.autosave_minutes) {
            self.autosave_minutes = default.autosave_minutes;
        }
        if !RECENT_LIMITS.contains(&self.recent_limit) {
            self.recent_limit = default.recent_limit;
        }
        if !ORF_PRESETS.contains(&self.orf_min_aa) {
            self.orf_min_aa = default.orf_min_aa;
        }
        if !CODES.iter().any(|code| code.id == self.genetic_code) {
            self.genetic_code = default.genetic_code;
        }

        let primer = &mut self.primer_design;
        let base = default.primer_design;

        if !(*PRIMER_LEN.start() <= primer.min_len
            && primer.min_len <= primer.preferred_len
            && primer.preferred_len <= primer.max_len
            && primer.max_len <= *PRIMER_LEN.end())
        {
            (primer.min_len, primer.preferred_len, primer.max_len) =
                (base.min_len, base.preferred_len, base.max_len);
        }
        if !(*PRIMER_TM.start() <= primer.min_tm
            && primer.min_tm <= primer.preferred_tm
            && primer.preferred_tm <= primer.max_tm
            && primer.max_tm <= *PRIMER_TM.end())
        {
            (primer.min_tm, primer.preferred_tm, primer.max_tm) =
                (base.min_tm, base.preferred_tm, base.max_tm);
        }
        if !TM_DIFFERENCE.contains(&primer.max_tm_difference) {
            primer.max_tm_difference = base.max_tm_difference;
        }
        if !(*GC_PERCENT.start() <= primer.min_gc
            && primer.min_gc < primer.max_gc
            && primer.max_gc <= *GC_PERCENT.end())
        {
            (primer.min_gc, primer.max_gc) = (base.min_gc, base.max_gc);
        }
        if !(*PRODUCT_LEN.start() <= primer.min_product
            && primer.min_product < primer.max_product
            && primer.max_product <= *PRODUCT_LEN.end())
        {
            (primer.min_product, primer.max_product) = (base.min_product, base.max_product);
        }
        if primer.max_results == 0 {
            primer.max_results = base.max_results;
        }

        let reaction = self.reaction;
        if ![
            reaction.oligo_nm,
            reaction.mono_mm,
            reaction.mg_mm,
            reaction.dntp_mm,
        ]
        .iter()
        .all(|value| *value > 0.0)
        {
            self.reaction = default.reaction;
        }

        let mut seen = std::collections::HashSet::new();
        self.enzyme_sets
            .retain(|set| !set.name.trim().is_empty() && seen.insert(set.name.clone()));
        self.enzyme_sets.truncate(MAX_ENZYME_SETS);
        for set in &mut self.enzyme_sets {
            set.enzymes.retain(|name| {
                crate::analysis::restriction::ENZYMES
                    .iter()
                    .any(|e| e.name == name)
            });
        }

        self
    }
}

fn file_name() -> String {
    #[cfg(not(test))]
    return FILE_NAME.to_owned();
    // Un archivo por hilo: los tests en paralelo no se pisan al guardar.
    #[cfg(test)]
    return format!("{:?}-{FILE_NAME}", std::thread::current().id());
}

/// Ajustes guardados y, si no se pudieron leer, el aviso para el usuario.
pub fn load() -> (Settings, Option<String>) {
    config_path(&file_name()).map_or_else(Default::default, |path| load_from(&path))
}

/// Copies each field of `file` over `merged` and keeps it only if the result
/// still reads as `Settings`; `rejected` gets the names of the others.
fn merge_valid(merged: &mut Value, at: &str, file: Map<String, Value>, rejected: &mut Vec<String>) {
    for (key, value) in file {
        let pointer = format!("{at}/{key}");
        // Claves desconocidas (otra versión): se ignoran sin aviso.
        let Some(slot) = merged.pointer_mut(&pointer) else {
            continue;
        };
        match value {
            Value::Object(fields) if slot.is_object() => {
                merge_valid(merged, &pointer, fields, rejected);
            }
            value => {
                let previous = std::mem::replace(slot, value);
                if Settings::deserialize(&*merged).is_err() {
                    if let Some(slot) = merged.pointer_mut(&pointer) {
                        *slot = previous;
                    }
                    rejected.push(pointer[1..].replace('/', "."));
                }
            }
        }
    }
}

fn parse(text: &str) -> Result<(Settings, Vec<String>), serde_json::Error> {
    let file: Map<String, Value> = serde_json::from_str(text)?;
    let mut merged = serde_json::to_value(Settings::default())?;
    let mut rejected = Vec::new();
    merge_valid(&mut merged, "", file, &mut rejected);
    Ok((Settings::deserialize(&merged)?, rejected))
}

fn load_from(path: &Path) -> (Settings, Option<String>) {
    let error = match std::fs::read_to_string(path) {
        Ok(text) => match parse(&text) {
            Ok((settings, rejected)) => {
                let warning = (!rejected.is_empty()).then(|| {
                    trf!(
                        "Some settings could not be read and use their defaults. Saving settings will replace the file.\n{}: {}",
                        "No se pudieron leer algunos ajustes y usan su valor predeterminado. Al guardar los ajustes se sustituirá el archivo.\n{}: {}",
                        path.display(),
                        rejected.join(", ")
                    )
                });
                return (settings.sanitized(), warning);
            }
            Err(error) => error.to_string(),
        },
        Err(error) if error.kind() == ErrorKind::NotFound => return Default::default(),
        Err(error) => error.to_string(),
    };

    let warning = trf!(
        "Settings could not be read; defaults are in use. Saving settings will replace the file.\n{}: {error}",
        "No se pudieron leer los ajustes; se usan los predeterminados. Al guardar los ajustes se sustituirá el archivo.\n{}: {error}",
        path.display()
    );
    (Settings::default(), Some(warning))
}

pub fn save(settings: &Settings) -> Result<(), String> {
    let path = config_path(&file_name()).ok_or_else(|| {
        tr!(
            "The configuration folder is not available.",
            "La carpeta de configuración no está disponible."
        )
        .to_owned()
    })?;
    save_to(&path, settings)
}

/// Escritura atómica: un fallo deja intacto el archivo anterior.
fn save_to(path: &Path, settings: &Settings) -> Result<(), String> {
    let temporary = path.with_extension("json.tmp");

    serde_json::to_string_pretty(settings)
        .map_err(|error| error.to_string())
        .and_then(|text| std::fs::write(&temporary, text).map_err(|error| error.to_string()))
        .and_then(|()| std::fs::rename(&temporary, path).map_err(|error| error.to_string()))
        .map_err(|error| {
            trf!(
                "Could not save settings to {}: {error}",
                "No se pudieron guardar los ajustes en {}: {error}",
                path.display()
            )
        })
}

// Por hilo en tests, igual que el idioma.
#[cfg(not(test))]
static CURRENT: std::sync::LazyLock<std::sync::RwLock<Settings>> =
    std::sync::LazyLock::new(Default::default);
#[cfg(test)]
thread_local! {
    static CURRENT: std::cell::RefCell<Settings> = Default::default();
}

pub fn current() -> Settings {
    #[cfg(not(test))]
    return CURRENT
        .read()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .clone();
    #[cfg(test)]
    return CURRENT.with_borrow(Clone::clone);
}

pub fn set_current(settings: Settings) {
    i18n::set_lang(settings.language);
    #[cfg(not(test))]
    {
        *CURRENT
            .write()
            .unwrap_or_else(std::sync::PoisonError::into_inner) = settings;
    }
    #[cfg(test)]
    CURRENT.set(settings);
}

/// Activa unos ajustes aceptados por el usuario.
pub fn apply(ctx: &egui::Context, old: &Settings, new: Settings) {
    let theme = new.theme;
    set_current(new);
    if theme != old.theme {
        apply_theme(ctx, theme);
    }
    ctx.request_repaint();
}

/// Aplica el tema elegido. Llamar después de `set_current`.
pub fn apply_theme(ctx: &egui::Context, choice: ThemeChoice) {
    match choice {
        ThemeChoice::Light => ctx.set_theme(egui::ThemePreference::Light),
        ThemeChoice::Dark => ctx.set_theme(egui::ThemePreference::Dark),
        ThemeChoice::System => theme::follow_system_theme(ctx),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn test_path(name: &str) -> PathBuf {
        config_path(&format!("settings-{name}.json")).expect("test config dir")
    }

    #[test]
    fn missing_file_gives_defaults_without_warning() {
        assert_eq!(
            load_from(&test_path("missing")),
            (Settings::default(), None)
        );
    }

    #[test]
    fn corrupt_file_gives_defaults_and_warning_and_is_kept() {
        let path = test_path("corrupt");
        std::fs::write(&path, "{ not json").unwrap();

        let (settings, warning) = load_from(&path);

        assert_eq!(settings, Settings::default());
        assert!(warning.unwrap().contains("settings-corrupt.json"));
        assert_eq!(std::fs::read_to_string(&path).unwrap(), "{ not json");
    }

    #[test]
    fn old_file_keeps_its_values_and_fills_the_rest() {
        let path = test_path("old");
        std::fs::write(&path, r#"{"language":"es","unknown":1}"#).unwrap();

        let expected = Settings {
            language: Lang::Es,
            ..Settings::default()
        };
        assert_eq!(load_from(&path), (expected, None));
    }

    #[test]
    fn a_wrong_typed_field_falls_back_alone() {
        let path = test_path("typed");
        std::fs::write(
            &path,
            r#"{"theme":"blue","language":"es",
                "primer_design":{"min_len":"long","min_tm":50.0}}"#,
        )
        .unwrap();

        let (settings, warning) = load_from(&path);

        let mut expected = Settings {
            language: Lang::Es,
            ..Settings::default()
        };
        expected.primer_design.min_tm = 50.0;
        assert_eq!(settings, expected);
        let warning = warning.unwrap();
        assert!(warning.contains("theme") && warning.contains("primer_design.min_len"));
    }

    #[test]
    fn out_of_range_values_are_snapped() {
        let path = test_path("range");
        std::fs::write(
            &path,
            r#"{"autosave_minutes":0,"recent_limit":999,"orf_min_aa":7,"genetic_code":200,
                "primer_design":{"min_len":30,"max_len":20,"min_tm":50.0},
                "reaction":{"oligo_nm":-1.0,"mono_mm":50.0,"mg_mm":1.5,"dntp_mm":0.6}}"#,
        )
        .unwrap();

        let mut expected = Settings::default();
        // El grupo válido (Tm) se conserva; solo se repone el inválido.
        expected.primer_design.min_tm = 50.0;
        assert_eq!(load_from(&path), (expected, None));
    }

    #[test]
    fn save_then_load_round_trips() {
        let path = test_path("roundtrip");
        let settings = Settings {
            language: Lang::Es,
            theme: ThemeChoice::Dark,
            autosave_minutes: 10,
            new_topology: Topology::Circular,
            enzyme_filter: EnzymeFilter::UniqueDual,
            ..Settings::default()
        };

        save_to(&path, &settings).unwrap();

        assert_eq!(load_from(&path), (settings, None));
        assert!(!path.with_extension("json.tmp").exists());
    }

    #[test]
    fn enzyme_sets_round_trip_through_the_file() {
        let path = test_path("enzyme-sets");
        let settings = Settings {
            enzyme_sets: vec![EnzymeSet {
                name: "mine".to_owned(),
                enzymes: vec!["EcoRI".to_owned(), "ClaI".to_owned()],
            }],
            ..Settings::default()
        };
        save_to(&path, &settings).unwrap();
        assert_eq!(load_from(&path), (settings, None));
        // Un archivo anterior, sin el campo, sigue cargando.
        std::fs::write(&path, r#"{"show_orfs": false}"#).unwrap();
        let (old, warning) = load_from(&path);
        assert!(old.enzyme_sets.is_empty() && !old.show_orfs && warning.is_none());
    }

    #[test]
    fn sanitized_drops_unknown_enzyme_names_and_unnamed_sets() {
        let set = |name: &str, enzymes: &[&str]| EnzymeSet {
            name: name.to_owned(),
            enzymes: enzymes.iter().map(|e| (*e).to_owned()).collect(),
        };
        let settings = Settings {
            enzyme_sets: vec![
                set("a", &["EcoRI", "NoSuchEnzyme"]),
                set("  ", &["EcoRI"]),
                set("a", &["ClaI"]),
                set("b", &[]),
            ],
            ..Settings::default()
        }
        .sanitized();
        assert_eq!(
            settings.enzyme_sets,
            vec![set("a", &["EcoRI"]), set("b", &[])]
        );
        let many = Settings {
            enzyme_sets: (0..40).map(|i| set(&format!("s{i}"), &[])).collect(),
            ..Settings::default()
        }
        .sanitized();
        assert_eq!(many.enzyme_sets.len(), MAX_ENZYME_SETS);
    }
}
