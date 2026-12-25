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
use crate::config::config_path;
use crate::i18n::{self, Lang};
use crate::model::Topology;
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

/// Tabla de uso de codones importada por el usuario: 64 pesos en orden de índice NCBI.
// shortcut: tablas en settings.json, pasar a codon_usage/ si el archivo supera ~100 KB
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct CodonTable {
    pub name: String,
    pub weights: Vec<f32>,
}

pub(crate) const MAX_CODON_TABLES: usize = 8;

/// Tipo de feature definido por el usuario, con su color.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct FeatureKind {
    pub name: String,
    pub color: [u8; 3],
}

/// Escalera de gel del usuario: ninguna se envía de fábrica.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct GelLadder {
    pub name: String,
    /// Tamaños en pb, de mayor a menor.
    pub bands: Vec<usize>,
}

pub(crate) const MAX_LADDERS: usize = 8;

/// Datos de una enzima que aporta el usuario (proveedores, buffer...). Nada de fábrica.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct EnzymeMeta {
    pub name: String,
    #[serde(default)]
    pub suppliers: Vec<String>,
    #[serde(default)]
    pub buffer: String,
    #[serde(default)]
    pub temperature: String,
    #[serde(default)]
    pub star: bool,
    /// Subconjunto de `METHYLASES`.
    #[serde(default)]
    pub blocked: Vec<String>,
}

pub(crate) const MAX_ENZYME_META: usize = 256;
pub(crate) const METHYLASES: [&str; 3] = ["dam", "dcm", "cpg"];

/// Mínimos de ORF (aa) que ofrecen los selectores.
pub(crate) const ORF_PRESETS: [usize; 7] = [30, 50, 75, 100, 150, 200, 300];

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EnzymeFilter {
    Off,
    Unique6,
    Unique,
    UniqueDual,
    All,
}

impl EnzymeFilter {
    pub(crate) const MODES: [Self; 5] = [
        Self::Off,
        Self::Unique6,
        Self::Unique,
        Self::UniqueDual,
        Self::All,
    ];

    pub(crate) fn label(self) -> &'static str {
        match self {
            Self::Off => tr!("None", "Ninguno"),
            Self::Unique6 => tr!("Single cutters, 6+ bp", "Corte único de 6+ pb"),
            Self::Unique => tr!("Single cutters", "Corte único"),
            Self::UniqueDual => tr!("Single and double cutters", "Corte único y doble"),
            Self::All => tr!("All cutters", "Todos los cortes"),
        }
    }

    pub(crate) fn accepts(self, count: usize, specific_len: usize) -> bool {
        match self {
            Self::Off => false,
            Self::Unique6 => count == 1 && specific_len >= 6,
            Self::Unique => count == 1,
            Self::UniqueDual => count == 1 || count == 2,
            Self::All => count >= 1,
        }
    }
}

pub(crate) const MAX_FEATURE_KINDS: usize = 32;
pub(crate) use crate::export::MAX_KIND_LEN;

/// Nombre de tipo ya recortado: no vacío, sin espacios y que cabe en la columna.
pub(crate) fn valid_kind_name(name: &str) -> bool {
    !name.is_empty()
        && name.chars().count() <= MAX_KIND_LEN
        && !name.chars().any(char::is_whitespace)
}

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
    pub codon_tables: Vec<CodonTable>,
    pub feature_kinds: Vec<FeatureKind>,
    #[serde(default)]
    pub ladders: Vec<GelLadder>,
    #[serde(default)]
    pub enzyme_meta: Vec<EnzymeMeta>,
    /// Transiciones de la interfaz (`motion`); desactivadas, todo cambia al instante.
    pub animations: bool,
    /// Escala de la interfaz, dentro de `UI_SCALE`.
    pub ui_scale: f32,
    /// Filas más bajas en listas y en el árbol del explorador.
    pub compact_rows: bool,
    /// Tooltips de los botones con icono.
    pub show_tooltips: bool,
}

pub const UI_SCALE: RangeInclusive<f32> = 0.8..=1.5;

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
            codon_tables: Vec::new(),
            feature_kinds: Vec::new(),
            ladders: Vec::new(),
            enzyme_meta: Vec::new(),
            animations: true,
            ui_scale: 1.0,
            compact_rows: false,
            show_tooltips: true,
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
        // `contains` rechaza NaN.
        if !UI_SCALE.contains(&self.ui_scale) {
            self.ui_scale = default.ui_scale;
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

        let mut seen = std::collections::HashSet::new();
        self.codon_tables.retain(|t| {
            !t.name.trim().is_empty()
                && t.weights.len() == crate::analysis::codon_usage::TABLE_LEN
                && t.weights.iter().all(|w| w.is_finite() && *w >= 0.0)
                && t.weights.iter().sum::<f32>() > 0.0
                && seen.insert(t.name.clone())
        });
        self.codon_tables.truncate(MAX_CODON_TABLES);

        let mut seen = std::collections::HashSet::new();
        for kind in &mut self.feature_kinds {
            kind.name = kind.name.trim().to_owned();
        }
        self.feature_kinds
            .retain(|k| valid_kind_name(&k.name) && seen.insert(k.name.clone()));
        self.feature_kinds.truncate(MAX_FEATURE_KINDS);

        let mut seen = std::collections::HashSet::new();
        for l in &mut self.ladders {
            l.name = l.name.trim().to_owned();
            l.bands.retain(|&b| b > 0);
            l.bands.sort_unstable_by(|a, b| b.cmp(a));
            l.bands.dedup();
        }
        self.ladders.retain(|l| {
            !l.name.is_empty() && (2..=40).contains(&l.bands.len()) && seen.insert(l.name.clone())
        });
        self.ladders.truncate(MAX_LADDERS);

        let mut seen = std::collections::HashSet::new();
        for m in &mut self.enzyme_meta {
            m.name = m.name.trim().to_owned();
            m.buffer = m.buffer.trim().to_owned();
            m.temperature = m.temperature.trim().to_owned();
            let mut sup = std::collections::HashSet::new();
            m.suppliers = m.suppliers.iter().map(|s| s.trim().to_owned()).collect();
            m.suppliers
                .retain(|s| !s.is_empty() && sup.insert(s.clone()));
            let mut blk = std::collections::HashSet::new();
            m.blocked
                .retain(|b| METHYLASES.contains(&b.as_str()) && blk.insert(b.clone()));
        }
        self.enzyme_meta.retain(|m| {
            crate::analysis::restriction::ENZYMES
                .iter()
                .any(|e| e.name == m.name)
                && seen.insert(m.name.clone())
        });
        self.enzyme_meta.truncate(MAX_ENZYME_META);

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
    serde_json::to_string_pretty(settings)
        .map_err(|error| error.to_string())
        .and_then(|text| {
            crate::export::write_atomically(path, text.as_bytes())
                .map_err(|error| error.to_string())
        })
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

/// Lee los ajustes actuales sin clonarlos.
fn with_current<R>(read: impl FnOnce(&Settings) -> R) -> R {
    #[cfg(not(test))]
    return read(
        &CURRENT
            .read()
            .unwrap_or_else(std::sync::PoisonError::into_inner),
    );
    #[cfg(test)]
    return CURRENT.with_borrow(read);
}

pub fn animations() -> bool {
    with_current(|s| s.animations)
}

pub fn show_tooltips() -> bool {
    with_current(|s| s.show_tooltips)
}

pub fn compact_rows() -> bool {
    with_current(|s| s.compact_rows)
}

pub fn current() -> Settings {
    with_current(Clone::clone)
}

/// Color propio de un tipo de feature, sin clonar los ajustes.
pub fn custom_kind_color(kind: &str) -> Option<[u8; 3]> {
    with_current(|s| {
        s.feature_kinds
            .iter()
            .find(|k| k.name == kind)
            .map(|k| k.color)
    })
}

/// Nombres de los tipos propios, para los desplegables.
pub fn custom_kind_names() -> Vec<String> {
    with_current(|s| s.feature_kinds.iter().map(|k| k.name.clone()).collect())
}

/// Escaleras del usuario, sin clonar los ajustes.
pub(crate) fn with_ladders<R>(read: impl FnOnce(&[GelLadder]) -> R) -> R {
    with_current(|s| read(&s.ladders))
}

/// Datos del usuario para una enzima; `None` si no escribió ninguno.
pub fn enzyme_meta(name: &str) -> Option<EnzymeMeta> {
    with_current(|s| s.enzyme_meta.iter().find(|m| m.name == name).cloned())
}

pub fn set_current(settings: Settings) {
    i18n::set_lang(settings.language);
    crate::analysis::methylation::set_user_marks(
        settings
            .enzyme_meta
            .iter()
            .filter_map(|m| {
                let bits = m
                    .blocked
                    .iter()
                    .filter_map(|b| {
                        crate::analysis::methylation::Methylase::ALL
                            .into_iter()
                            .find(|x| x.label().eq_ignore_ascii_case(b))
                    })
                    .fold(0u8, |a, x| a | x.bit());
                (bits != 0).then(|| (m.name.clone(), bits))
            })
            .collect(),
    );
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
    let (scale, animations) = (new.ui_scale, new.animations);
    set_current(new);
    if theme != old.theme {
        apply_theme(ctx, theme);
    }
    if scale != old.ui_scale {
        apply_scale(ctx, scale);
    }
    if animations != old.animations {
        apply_animations(ctx, animations);
    }
    ctx.request_repaint();
}

/// Fija el zoom de egui al valor del ajuste. Se llama solo al arrancar y al cambiar
/// el ajuste, nunca por frame: así Ctrl+± (zoom propio de egui) sigue funcionando
/// hasta el siguiente cambio del ajuste, que lo sobrescribe.
pub fn apply_scale(ctx: &egui::Context, scale: f32) {
    ctx.set_zoom_factor(scale);
}

/// `animation_time` de egui: 0 sin animaciones, el valor por defecto con ellas.
pub fn apply_animations(ctx: &egui::Context, on: bool) {
    let time = if on {
        egui::Style::default().animation_time
    } else {
        0.0
    };
    ctx.all_styles_mut(|s| s.animation_time = time);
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
    fn default_settings_json_is_pinned() {
        assert_eq!(
            serde_json::to_string(&Settings::default()).unwrap(),
            r#"{"language":"en","theme":"system","autosave_minutes":2,"recent_limit":10,"new_topology":"Linear","show_features":true,"show_enzymes":true,"show_orfs":true,"enzyme_filter":"unique6","orf_min_aa":100,"genetic_code":1,"primer_design":{"min_len":18,"max_len":26,"preferred_len":22,"min_tm":55.0,"max_tm":65.0,"preferred_tm":60.0,"max_tm_difference":2.0,"min_gc":30.0,"max_gc":70.0,"min_product":100,"max_product":1000,"flank":100,"max_results":20},"reaction":{"oligo_nm":50.0,"mono_mm":50.0,"mg_mm":1.5,"dntp_mm":0.6},"enzyme_sets":[],"codon_tables":[],"feature_kinds":[],"ladders":[],"enzyme_meta":[],"animations":true,"ui_scale":1.0,"compact_rows":false,"show_tooltips":true}"#
        );
        let names: Vec<String> = EnzymeFilter::MODES
            .iter()
            .map(|m| serde_json::to_string(m).unwrap())
            .collect();
        assert_eq!(
            names,
            [
                r#""off""#,
                r#""unique6""#,
                r#""unique""#,
                r#""unique_dual""#,
                r#""all""#
            ]
        );
        assert_eq!(ORF_PRESETS, [30, 50, 75, 100, 150, 200, 300]);
    }

    #[test]
    fn settings_json_without_new_fields_loads() {
        let old = r#"{"language":"es","theme":"dark","autosave_minutes":5,"recent_limit":10,"new_topology":"Linear","show_features":true,"show_enzymes":true,"show_orfs":true,"enzyme_filter":"unique6","orf_min_aa":100,"genetic_code":1,"enzyme_sets":[],"codon_tables":[],"feature_kinds":[],"ladders":[],"enzyme_meta":[]}"#;
        let (s, rejected) = parse(old).unwrap();
        assert!(rejected.is_empty());
        assert!(s.animations && s.show_tooltips && !s.compact_rows);
        assert_eq!(s.ui_scale, 1.0);
        assert_eq!(s.autosave_minutes, 5);
    }

    #[test]
    fn ui_scale_out_of_range_is_reset() {
        for bad in [0.1, 9.0, f32::NAN] {
            let s = Settings {
                ui_scale: bad,
                ..Settings::default()
            };
            assert_eq!(s.sanitized().ui_scale, 1.0);
        }
        let ok = Settings {
            ui_scale: 1.25,
            ..Settings::default()
        };
        assert_eq!(ok.sanitized().ui_scale, 1.25);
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

    fn ct(name: &str, weights: Vec<f32>) -> CodonTable {
        CodonTable {
            name: name.to_owned(),
            weights,
        }
    }

    #[test]
    fn codon_tables_round_trip_through_the_file() {
        let path = test_path("codon-tables");
        let settings = Settings {
            codon_tables: vec![ct("human", (0..64).map(|i| i as f32 + 0.5).collect())],
            ..Settings::default()
        };
        save_to(&path, &settings).unwrap();
        assert_eq!(load_from(&path), (settings, None));
        std::fs::write(&path, r#"{"show_orfs": false}"#).unwrap();
        assert!(load_from(&path).0.codon_tables.is_empty());
    }

    #[test]
    fn malformed_codon_tables_are_dropped() {
        let good = vec![1.0; 64];
        let mut nan = good.clone();
        nan[3] = f32::NAN;
        let mut neg = good.clone();
        neg[3] = -1.0;
        let settings = Settings {
            codon_tables: vec![
                ct("ok", good.clone()),
                ct("short", vec![1.0; 63]),
                ct("nan", nan),
                ct("neg", neg),
                ct("zero", vec![0.0; 64]),
                ct("ok", good.clone()),
                ct(" ", good.clone()),
            ],
            ..Settings::default()
        }
        .sanitized();
        assert_eq!(settings.codon_tables, vec![ct("ok", good)]);
    }

    #[test]
    fn codon_tables_are_capped() {
        let many = Settings {
            codon_tables: (0..12)
                .map(|i| ct(&format!("t{i}"), vec![1.0; 64]))
                .collect(),
            ..Settings::default()
        }
        .sanitized();
        assert_eq!(many.codon_tables.len(), MAX_CODON_TABLES);
    }

    fn fk(name: &str, color: [u8; 3]) -> FeatureKind {
        FeatureKind {
            name: name.to_owned(),
            color,
        }
    }

    #[test]
    fn feature_kinds_round_trip_through_the_file() {
        let path = test_path("feature-kinds");
        let settings = Settings {
            feature_kinds: vec![fk("my_part", [10, 20, 200])],
            ..Settings::default()
        };
        save_to(&path, &settings).unwrap();
        assert_eq!(load_from(&path), (settings, None));
        std::fs::write(&path, r#"{"show_orfs": false}"#).unwrap();
        assert!(load_from(&path).0.feature_kinds.is_empty());
    }

    #[test]
    fn malformed_feature_kinds_are_dropped() {
        let c = [1, 2, 3];
        let settings = Settings {
            feature_kinds: vec![
                fk(" ok ", c),
                fk("", c),
                fk("has space", c),
                fk("ok", c),
                fk("1234567890123456", c),
                fk("123456789012345", c),
            ],
            ..Settings::default()
        }
        .sanitized();
        assert_eq!(
            settings.feature_kinds,
            vec![fk("ok", c), fk("123456789012345", c)]
        );
        let many = Settings {
            feature_kinds: (0..40).map(|i| fk(&format!("k{i}"), c)).collect(),
            ..Settings::default()
        }
        .sanitized();
        assert_eq!(many.feature_kinds.len(), MAX_FEATURE_KINDS);
    }

    #[test]
    fn an_unnamed_or_short_user_ladder_is_dropped() {
        let l = |name: &str, bands: &[usize]| GelLadder {
            name: name.to_owned(),
            bands: bands.to_vec(),
        };
        let settings = Settings {
            ladders: vec![
                l("ok", &[100, 200]),
                l(" ", &[100, 200]),
                l("short", &[100]),
                l("short2", &[100, 100]),
                l("ok", &[300, 400]),
                l("big", &(1..=41).collect::<Vec<_>>()),
            ],
            ..Settings::default()
        }
        .sanitized();
        assert_eq!(settings.ladders, vec![l("ok", &[200, 100])]);
    }

    #[test]
    fn enzyme_metadata_is_empty_by_default() {
        assert!(Settings::default().enzyme_meta.is_empty());
        assert!(Settings::default().ladders.is_empty());
        assert!(enzyme_meta("EcoRI").is_none());
    }

    #[test]
    fn enzyme_meta_for_an_unknown_enzyme_is_dropped() {
        let m = |name: &str| EnzymeMeta {
            name: name.to_owned(),
            ..Default::default()
        };
        let s = Settings {
            enzyme_meta: vec![m("EcoRI"), m("NoSuchEnzyme"), m(" EcoRI ")],
            ..Settings::default()
        }
        .sanitized();
        assert_eq!(s.enzyme_meta, vec![m("EcoRI")]);
    }

    #[test]
    fn enzyme_meta_keeps_only_known_methylases() {
        let s = Settings {
            enzyme_meta: vec![EnzymeMeta {
                name: "EcoRI".to_owned(),
                suppliers: vec![" A ".to_owned(), "".to_owned(), "A".to_owned()],
                blocked: ["dam", "xyz", "cpg", "dam"].map(str::to_owned).to_vec(),
                ..Default::default()
            }],
            ..Settings::default()
        }
        .sanitized();
        assert_eq!(s.enzyme_meta[0].blocked, ["dam", "cpg"]);
        assert_eq!(s.enzyme_meta[0].suppliers, ["A"]);
    }
}
