//! Ventana de ajustes: edita un borrador; la aplicación lo guarda al aceptar.

use std::ops::RangeInclusive;

use eframe::egui::{self, RichText, Ui, emath::Numeric};

use crate::analysis::genetic_code::CODES;
use crate::i18n::Lang;
use crate::model::Topology;
use crate::ui::layout::{self, SETTINGS_SIDEBAR_W};
use crate::ui::overlay;
use crate::ui::settings::{
    AUTOSAVE_MINUTES, GC_PERCENT, PRIMER_LEN, PRIMER_TM, PRODUCT_LEN, RECENT_LIMITS, Settings,
    TM_DIFFERENCE, ThemeChoice,
};
use crate::ui::settings::{EnzymeFilter, ORF_PRESETS};
use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame::{self, WindowFrame};

/// Alto de la cabecera, los márgenes y el pie del diálogo.
const CHROME_H: f32 = 112.0;

#[derive(Clone, Copy, Default, PartialEq, Eq)]
pub(crate) enum Section {
    #[default]
    General,
    Files,
    NewSequences,
    Primers,
    Features,
    Gel,
    Enzymes,
}

impl Section {
    pub(crate) const ALL: [Self; 7] = [
        Self::General,
        Self::Files,
        Self::NewSequences,
        Self::Primers,
        Self::Features,
        Self::Gel,
        Self::Enzymes,
    ];

    pub(crate) fn label(self) -> &'static str {
        match self {
            Self::General => tr!("General", "General"),
            Self::Files => tr!("Files", "Archivos"),
            Self::NewSequences => tr!("New sequences", "Secuencias nuevas"),
            Self::Primers => tr!("Primers & PCR", "Primers y PCR"),
            Self::Features => tr!("Feature types", "Tipos de feature"),
            Self::Gel => tr!("Gel ladders", "Marcadores de gel"),
            Self::Enzymes => tr!("Enzyme data", "Datos de enzimas"),
        }
    }

    fn help(self) -> &'static str {
        match self {
            Self::General => tr!("Language and appearance.", "Idioma y apariencia."),
            Self::Files => tr!(
                "Recovery copies and recent lists.",
                "Copias de recuperación y listas de recientes."
            ),
            Self::Features => tr!(
                "Your own feature types and their colours. A type that already exists changes its colour everywhere.",
                "Tus propios tipos de feature y sus colores. Un tipo que ya existe cambia su color en todas partes."
            ),
            Self::Gel => tr!(
                "Your own gel ladders (2 to 40 band sizes in bp, separated by commas). GenoTools ships no ladder beyond the built-in ones: copy the sizes from your supplier's data sheet.",
                "Tus propios marcadores de gel (de 2 a 40 tamaños de banda en pb, separados por comas). GenoTools no incluye más marcadores que los integrados: copia los tamaños de la hoja de datos de tu proveedor."
            ),
            Self::Enzymes => tr!(
                "Suppliers, buffer, temperature, star activity and methylation sensitivity for the enzymes you use. Empty by default: GenoTools ships none of this data, so it is only what you type.",
                "Proveedores, buffer, temperatura, actividad estrella y sensibilidad a metilación de las enzimas que uses. Vacío de fábrica: GenoTools no incluye estos datos, solo lo que tú escribas."
            ),
            Self::NewSequences | Self::Primers => tr!(
                "Used for sequences you create or open from now on. Open sequences keep their own settings (Display menu).",
                "Se usa en las secuencias que crees o abras a partir de ahora. Las abiertas conservan sus ajustes (menú Visualización)."
            ),
        }
    }
}

pub(crate) struct SettingsDraft {
    pub settings: Settings,
    pub section: Section,
    /// Fallo al guardar; se muestra en el pie.
    pub error: Option<String>,
}

impl SettingsDraft {
    pub(crate) fn new(settings: Settings) -> Self {
        Self {
            settings,
            section: Section::default(),
            error: None,
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Outcome {
    Open,
    Cancel,
    Accept,
}

pub(crate) fn show(ctx: &egui::Context, draft: &mut SettingsDraft) -> Outcome {
    // Antes de dibujar: Enter dentro de un campo suelta el foco en este mismo frame.
    // Con un control enfocado o un desplegable abierto, Enter es de ese control.
    let enter = window_frame::enter_is_free(ctx);

    let response = WindowFrame::show_modal(
        ctx,
        egui::Id::unique("settings"),
        tr!("Settings", "Ajustes"),
        overlay::dialog_width(ctx, 680.0),
        |ui| body(ui, draft),
    );

    if response.close_requested || response.inner == Outcome::Cancel {
        return Outcome::Cancel;
    }

    if enter && invalid_ranges(&draft.settings).iter().all(Option::is_none) {
        return Outcome::Accept;
    }

    response.inner
}

fn body(ui: &mut Ui, draft: &mut SettingsDraft) -> Outcome {
    let height = (overlay::dialog_height(ui.ctx(), 460.0) - CHROME_H).max(160.0);

    ui.horizontal_top(|ui| {
        ui.set_height(height);

        ui.vertical(|ui| {
            ui.set_width(SETTINGS_SIDEBAR_W);
            for section in Section::ALL {
                let selected = draft.section == section;
                if layout::activated(&layout::list_row(ui, None, section.label(), None, selected)) {
                    draft.section = section;
                }
            }
        });

        ui.separator();

        ui.vertical(|ui| {
            egui::ScrollArea::vertical()
                .id_salt("settings_body")
                .max_height(height)
                .auto_shrink([false, false])
                .show(ui, |ui| {
                    section_body(ui, draft.section, &mut draft.settings)
                });
        });
    });

    ui.separator();

    if let Some(error) = &draft.error {
        let p = palette(ui);
        ui.colored_label(p.danger, error);
    }

    let invalid = invalid_ranges(&draft.settings).iter().any(Option::is_some);
    let reason = invalid.then(|| {
        tr!(
            "Fix the ranges marked in Primers & PCR.",
            "Corrige los intervalos marcados en Primers y PCR."
        )
    });

    ui.horizontal(|ui| {
        if layout::text_action(ui, tr!("Restore defaults", "Restaurar predeterminados")) {
            draft.settings = Settings::default();
            draft.error = None;
        }

        let (accept, secondary) = layout::action_bar(
            ui,
            tr!("OK", "Aceptar"),
            reason,
            &[tr!("Cancel", "Cancelar")],
        );

        if secondary[0] {
            Outcome::Cancel
        } else if accept {
            Outcome::Accept
        } else {
            Outcome::Open
        }
    })
    .inner
}

fn section_body(ui: &mut Ui, section: Section, settings: &mut Settings) {
    let p = palette(ui);
    layout::section_header(ui, section.label());
    ui.label(RichText::new(section.help()).color(p.fg_muted));
    ui.add_space(spacing::SP_MD);

    // Narrow window: the range fields stack instead of widening the dialog.
    layout::form_grid(ui, |ui| match section {
        Section::General => general(ui, settings),
        Section::Files => files(ui, settings),
        Section::NewSequences => new_sequences(ui, settings),
        Section::Primers => primers(ui, settings),
        Section::Features => features(ui, settings),
        Section::Gel => gel_ladders(ui, settings),
        Section::Enzymes => enzyme_data(ui, settings),
    });
}

fn general(ui: &mut Ui, settings: &mut Settings) {
    combo(
        ui,
        tr!("Language", "Idioma"),
        "language",
        &mut settings.language,
        Lang::ALL,
        |lang| lang.native_name().to_owned(),
    );

    ui.label(tr!("Theme", "Tema"));
    ui.horizontal(|ui| {
        for (choice, label) in [
            (ThemeChoice::System, tr!("System", "Sistema")),
            (ThemeChoice::Light, tr!("Light", "Claro")),
            (ThemeChoice::Dark, tr!("Dark", "Oscuro")),
        ] {
            ui.selectable_value(&mut settings.theme, choice, label);
        }
    });
    ui.end_row();
}

fn files(ui: &mut Ui, settings: &mut Settings) {
    combo(
        ui,
        tr!(
            "Save a recovery copy every",
            "Guardar una copia de recuperación cada"
        ),
        "autosave",
        &mut settings.autosave_minutes,
        AUTOSAVE_MINUTES,
        |minutes| {
            trn!(
                minutes,
                "{minutes} minute",
                "{minutes} minutes",
                "{minutes} minuto",
                "{minutes} minutos"
            )
        },
    );
    combo(
        ui,
        tr!("Recent items to keep", "Elementos recientes"),
        "recent",
        &mut settings.recent_limit,
        RECENT_LIMITS,
        |limit| limit.to_string(),
    );
}

fn new_sequences(ui: &mut Ui, settings: &mut Settings) {
    ui.label(tr!("Topology (DNA and RNA)", "Topología (ADN y ARN)"));
    ui.horizontal(|ui| {
        for (topology, label) in [
            (Topology::Linear, tr!("Linear", "Lineal")),
            (Topology::Circular, tr!("Circular", "Circular")),
        ] {
            ui.selectable_value(&mut settings.new_topology, topology, label);
        }
    });
    ui.end_row();

    ui.label(tr!("Show", "Mostrar"));
    ui.vertical(|ui| {
        ui.checkbox(&mut settings.show_features, tr!("Features", "Features"));
        ui.checkbox(
            &mut settings.show_enzymes,
            tr!("Restriction sites", "Sitios de restricción"),
        );
        ui.checkbox(&mut settings.show_orfs, "ORFs");
    });
    ui.end_row();

    combo(
        ui,
        tr!("Enzymes shown", "Enzimas visibles"),
        "enzymes",
        &mut settings.enzyme_filter,
        EnzymeFilter::MODES,
        |filter| filter.label().to_owned(),
    );
    combo(
        ui,
        tr!("Minimum ORF length", "Longitud mínima de ORF"),
        "orf_min",
        &mut settings.orf_min_aa,
        ORF_PRESETS,
        |minimum| format!("{minimum} aa"),
    );
    combo(
        ui,
        tr!(
            "Genetic code (when the file has none)",
            "Código genético (si el archivo no lo indica)"
        ),
        "genetic_code",
        &mut settings.genetic_code,
        CODES.iter().map(|code| code.id),
        |id| {
            CODES
                .iter()
                .find(|code| code.id == id)
                .map_or_else(|| id.to_string(), |code| code.label().to_owned())
        },
    );
}

fn features(ui: &mut Ui, settings: &mut Settings) {
    let mut remove = None;
    for (i, kind) in settings.feature_kinds.iter_mut().enumerate() {
        ui.horizontal(|ui| {
            ui.color_edit_button_srgb(&mut kind.color);
            ui.label(&kind.name);
        });
        if ui.button(tr!("Remove", "Quitar")).clicked() {
            remove = Some(i);
        }
        ui.end_row();
    }
    if let Some(i) = remove {
        settings.feature_kinds.remove(i);
    }

    let id = ui.scope_id().with("new_feature_kind");
    let (mut name, mut color) = ui
        .data_mut(|d| d.get_temp::<(String, [u8; 3])>(id))
        .unwrap_or_else(|| (String::new(), [120, 160, 220]));
    let trimmed = name.trim();
    let valid = crate::ui::settings::valid_kind_name(trimmed)
        && !settings.feature_kinds.iter().any(|k| k.name == trimmed)
        && settings.feature_kinds.len() < crate::ui::settings::MAX_FEATURE_KINDS;
    let mut added = false;
    ui.horizontal(|ui| {
        ui.color_edit_button_srgb(&mut color);
        ui.add(
            egui::TextEdit::singleline(&mut name)
                .hint_text(tr!("New type (no spaces)", "Tipo nuevo (sin espacios)"))
                .desired_width(140.0),
        );
    });
    if ui
        .add_enabled(valid, egui::Button::new(tr!("Add", "Añadir")))
        .clicked()
    {
        settings
            .feature_kinds
            .push(crate::ui::settings::FeatureKind {
                name: name.trim().to_owned(),
                color,
            });
        added = true;
    }
    ui.end_row();
    ui.data_mut(|d| {
        if added {
            d.remove::<(String, [u8; 3])>(id);
        } else {
            d.insert_temp(id, (name, color));
        }
    });
}

/// Campo de texto cuyo borrador sobrevive entre fotogramas; devuelve el texto si cambió.
fn text_cell(
    ui: &mut Ui,
    id: egui::Id,
    initial: impl FnOnce() -> String,
    width: f32,
) -> Option<String> {
    let mut text = ui
        .data_mut(|d| d.get_temp::<String>(id))
        .unwrap_or_else(initial);
    let changed = ui
        .add(egui::TextEdit::singleline(&mut text).desired_width(width))
        .changed();
    ui.data_mut(|d| d.insert_temp(id, text.clone()));
    changed.then_some(text)
}

fn parse_bands(text: &str) -> Vec<usize> {
    text.split(',')
        .filter_map(|t| t.trim().parse().ok())
        .collect()
}

fn join<T: ToString>(items: &[T]) -> String {
    items
        .iter()
        .map(T::to_string)
        .collect::<Vec<_>>()
        .join(", ")
}

fn gel_ladders(ui: &mut Ui, settings: &mut Settings) {
    use crate::ui::settings::{GelLadder, MAX_LADDERS};
    let scope = ui.scope_id();
    let mut remove = None;
    for (i, ladder) in settings.ladders.iter_mut().enumerate() {
        ui.horizontal_wrapped(|ui| {
            ui.add(
                egui::TextEdit::singleline(&mut ladder.name)
                    .hint_text(tr!("Name", "Nombre"))
                    .desired_width(120.0),
            );
            let id = scope.with(("ladder_bands", i));
            if let Some(text) = text_cell(ui, id, || join(&ladder.bands), 240.0) {
                ladder.bands = parse_bands(&text);
            }
        });
        if ui.button(tr!("Remove", "Quitar")).clicked() {
            remove = Some(i);
        }
        ui.end_row();
    }
    if let Some(i) = remove {
        settings.ladders.remove(i);
        ui.data_mut(|d| {
            (0..MAX_LADDERS).for_each(|k| d.remove::<String>(scope.with(("ladder_bands", k))))
        });
    }

    let id = scope.with("new_ladder");
    let (mut name, mut sizes) = ui
        .data_mut(|d| d.get_temp::<(String, String)>(id))
        .unwrap_or_default();
    let bands = parse_bands(&sizes);
    let valid = !name.trim().is_empty()
        && bands.len() >= 2
        && settings.ladders.len() < MAX_LADDERS
        && !settings.ladders.iter().any(|l| l.name == name.trim());
    ui.horizontal_wrapped(|ui| {
        ui.add(
            egui::TextEdit::singleline(&mut name)
                .hint_text(tr!("New ladder", "Marcador nuevo"))
                .desired_width(120.0),
        );
        ui.add(
            egui::TextEdit::singleline(&mut sizes)
                .hint_text(tr!("e.g. 3000, 1500, 500", "p. ej. 3000, 1500, 500"))
                .desired_width(240.0),
        );
    });
    let added = ui
        .add_enabled(valid, egui::Button::new(tr!("Add", "Añadir")))
        .clicked();
    if added {
        settings.ladders.push(GelLadder {
            name: name.trim().to_owned(),
            bands,
        });
    }
    ui.end_row();
    ui.data_mut(|d| {
        if added {
            d.remove::<(String, String)>(id);
        } else {
            d.insert_temp(id, (name, sizes));
        }
    });
}

fn enzyme_data(ui: &mut Ui, settings: &mut Settings) {
    use crate::ui::settings::{EnzymeMeta, MAX_ENZYME_META, METHYLASES};
    let scope = ui.scope_id();
    let mut remove = None;
    for (i, meta) in settings.enzyme_meta.iter_mut().enumerate() {
        ui.vertical(|ui| {
            ui.strong(&meta.name);
            ui.horizontal_wrapped(|ui| {
                ui.label(tr!("Suppliers:", "Proveedores:"));
                let id = scope.with(("suppliers", meta.name.clone()));
                if let Some(text) = text_cell(ui, id, || meta.suppliers.join(", "), 180.0) {
                    meta.suppliers = text.split(',').map(|t| t.trim().to_owned()).collect();
                }
                ui.label(tr!("Buffer:", "Buffer:"));
                ui.add(egui::TextEdit::singleline(&mut meta.buffer).desired_width(100.0));
                ui.label(tr!("Temperature:", "Temperatura:"));
                ui.add(egui::TextEdit::singleline(&mut meta.temperature).desired_width(60.0));
                ui.checkbox(&mut meta.star, tr!("Star activity", "Actividad estrella"));
            });
            ui.horizontal_wrapped(|ui| {
                ui.label(tr!("Blocked by:", "Bloqueada por:"));
                for m in METHYLASES {
                    let mut on = meta.blocked.iter().any(|b| b == m);
                    if ui.checkbox(&mut on, m).changed() {
                        meta.blocked.retain(|b| b != m);
                        if on {
                            meta.blocked.push(m.to_owned());
                        }
                    }
                }
            });
        });
        if ui.button(tr!("Remove", "Quitar")).clicked() {
            remove = Some(i);
        }
        ui.end_row();
    }
    if let Some(i) = remove {
        let gone = settings.enzyme_meta.remove(i);
        ui.data_mut(|d| d.remove::<String>(scope.with(("suppliers", gone.name))));
    }

    let id = scope.with("new_enzyme_meta");
    let mut name: String = ui.data_mut(|d| d.get_temp(id)).unwrap_or_default();
    let known = crate::analysis::restriction::ENZYMES
        .iter()
        .any(|e| e.name == name.trim());
    let valid = known
        && settings.enzyme_meta.len() < MAX_ENZYME_META
        && !settings.enzyme_meta.iter().any(|m| m.name == name.trim());
    ui.add(
        egui::TextEdit::singleline(&mut name)
            .hint_text(tr!(
                "Enzyme name (e.g. EcoRI)",
                "Nombre de enzima (p. ej. EcoRI)"
            ))
            .desired_width(180.0),
    );
    let added = ui
        .add_enabled(valid, egui::Button::new(tr!("Add", "Añadir")))
        .clicked();
    if added {
        settings.enzyme_meta.push(EnzymeMeta {
            name: name.trim().to_owned(),
            ..EnzymeMeta::default()
        });
    }
    ui.end_row();
    ui.data_mut(|d| {
        if added {
            d.remove::<String>(id);
        } else {
            d.insert_temp(id, name);
        }
    });
}

fn primers(ui: &mut Ui, settings: &mut Settings) {
    let [length, tm, gc, product] = invalid_ranges(settings);
    let primer = &mut settings.primer_design;
    let min = tr!("min", "mín.");
    let optimal = tr!("optimal", "óptimo");
    let max = tr!("max", "máx.");

    ui.label(tr!("Primer length (nt)", "Longitud (nt)"));
    range_row(ui, |ui| {
        drag(ui, min, &mut primer.min_len, PRIMER_LEN, 0.2);
        drag(ui, optimal, &mut primer.preferred_len, PRIMER_LEN, 0.2);
        drag(ui, max, &mut primer.max_len, PRIMER_LEN, 0.2);
    });
    ui.end_row();
    range_error(ui, length);

    ui.label(tr!("Primer Tm (°C)", "Tm del primer (°C)"));
    range_row(ui, |ui| {
        drag(ui, min, &mut primer.min_tm, PRIMER_TM, 0.5);
        drag(ui, optimal, &mut primer.preferred_tm, PRIMER_TM, 0.5);
        drag(ui, max, &mut primer.max_tm, PRIMER_TM, 0.5);
    });
    ui.end_row();
    range_error(ui, tm);

    let label = ui.label(tr!("Max Tm difference (°C)", "Diferencia máx. de Tm (°C)"));
    ui.add(
        egui::DragValue::new(&mut primer.max_tm_difference)
            .range(TM_DIFFERENCE)
            .speed(0.5),
    )
    .labelled_by(label.id);
    ui.end_row();

    ui.label(tr!("GC content (%)", "Contenido GC (%)"));
    range_row(ui, |ui| {
        drag(ui, min, &mut primer.min_gc, GC_PERCENT, 0.5);
        drag(ui, max, &mut primer.max_gc, GC_PERCENT, 0.5);
    });
    ui.end_row();
    range_error(ui, gc);

    ui.label(tr!("Product size (bp)", "Tamaño del producto (pb)"));
    range_row(ui, |ui| {
        drag(ui, min, &mut primer.min_product, PRODUCT_LEN, 5.0);
        drag(ui, max, &mut primer.max_product, PRODUCT_LEN, 5.0);
    });
    ui.end_row();
    range_error(ui, product);

    let reaction = &mut settings.reaction;
    for (label, value) in [
        (
            tr!("Reaction: oligo (nM)", "Reacción: oligo (nM)"),
            &mut reaction.oligo_nm,
        ),
        ("Na⁺ (mM)", &mut reaction.mono_mm),
        ("Mg²⁺ (mM)", &mut reaction.mg_mm),
        ("dNTP (mM)", &mut reaction.dntp_mm),
    ] {
        let label = ui.label(label);
        ui.add(
            egui::DragValue::new(value)
                .range(0.001..=100_000.0)
                .speed(0.1),
        )
        .labelled_by(label.id);
        ui.end_row();
    }
}

/// From the viewport: the available width follows the content and would oscillate.
fn is_narrow(ui: &Ui) -> bool {
    ui.ctx().content_rect().width() < 720.0
}

/// In a narrow window the range fields stack instead of widening the dialog.
fn range_row(ui: &mut Ui, add_contents: impl FnOnce(&mut Ui)) {
    if is_narrow(ui) {
        ui.vertical(add_contents);
    } else {
        ui.horizontal(add_contents);
    }
}

/// Un mensaje por grupo (longitud, Tm, GC, producto) cuyo intervalo no es válido.
fn invalid_ranges(settings: &Settings) -> [Option<&'static str>; 4] {
    let primer = &settings.primer_design;
    let ordered = tr!(
        "Use min ≤ optimal ≤ max.",
        "Debe cumplirse mín. ≤ óptimo ≤ máx."
    );
    let apart = tr!(
        "Min must be below max.",
        "El mín. debe ser menor que el máx."
    );

    [
        (!(primer.min_len <= primer.preferred_len && primer.preferred_len <= primer.max_len))
            .then_some(ordered),
        (!(primer.min_tm <= primer.preferred_tm && primer.preferred_tm <= primer.max_tm))
            .then_some(ordered),
        (primer.min_gc >= primer.max_gc).then_some(apart),
        (primer.min_product >= primer.max_product).then_some(apart),
    ]
}

fn range_error(ui: &mut Ui, message: Option<&str>) {
    if let Some(message) = message {
        let p = palette(ui);
        ui.label("");
        ui.colored_label(p.danger, message);
        ui.end_row();
    }
}

fn drag<T: Numeric>(
    ui: &mut Ui,
    caption: &str,
    value: &mut T,
    range: RangeInclusive<T>,
    speed: f64,
) {
    // One row per caption and value, also when `range_row` stacks them.
    let pair = |ui: &mut Ui| {
        let label = ui.label(caption);
        ui.add(egui::DragValue::new(value).range(range).speed(speed))
            .labelled_by(label.id);
    };
    if is_narrow(ui) {
        ui.horizontal(pair);
    } else {
        pair(ui);
    }
}

fn combo<T: Copy + PartialEq>(
    ui: &mut Ui,
    label: &str,
    id: &str,
    value: &mut T,
    options: impl IntoIterator<Item = T>,
    text: impl Fn(T) -> String,
) {
    // Long labels wrap when the window is narrow.
    let label = if is_narrow(ui) {
        ui.vertical(|ui| {
            ui.set_max_width(180.0);
            ui.add(egui::Label::new(label).wrap())
        })
        .inner
    } else {
        ui.label(label)
    };
    egui::ComboBox::from_id_salt(id)
        .selected_text(text(*value))
        .width(if is_narrow(ui) { 140.0 } else { 180.0 })
        .truncate()
        .show_ui(ui, |ui| {
            for option in options {
                ui.selectable_value(value, option, text(option));
            }
        })
        .response
        .labelled_by(label.id);
    ui.end_row();
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui_kittest::kittest::Queryable;

    #[test]
    fn settings_window_adds_and_removes_a_feature_kind() {
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(600.0, 400.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, settings: &mut Settings| layout::form_grid(ui, |ui| features(ui, settings)),
                Settings::default(),
            );
        harness.run();
        harness.get_by_label("Add");
        crate::i18n::set_lang(Lang::Es);
        harness.run();
        harness.get_by_label("Añadir");
        crate::i18n::set_lang(Lang::En);
        harness.run();

        let field = harness.get_by_role(egui::accesskit::Role::TextInput);
        field.click();
        harness.run();
        harness
            .get_by_role(egui::accesskit::Role::TextInput)
            .type_text("my_part");
        harness.run();
        harness.run();
        harness.get_by_label("Add").click();
        harness.run();
        assert_eq!(harness.state().feature_kinds.len(), 1);
        assert_eq!(harness.state().feature_kinds[0].name, "my_part");

        harness.get_by_label("Remove").click();
        harness.run();
        assert!(harness.state().feature_kinds.is_empty());
    }
}
