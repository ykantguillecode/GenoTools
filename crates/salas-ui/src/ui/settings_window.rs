//! Ventana de ajustes: edita un borrador; la aplicación lo guarda al aceptar.

use std::ops::RangeInclusive;

use eframe::egui::{self, ImageSource, RichText, Ui, emath::Numeric};

use crate::analysis::genetic_code::CODES;
use crate::i18n::Lang;
use crate::model::Topology;
use crate::ui::icons;
use crate::ui::layout::{self, SETTINGS_SIDEBAR_W, svg_action};
use crate::ui::motion;
use crate::ui::overlay;
use crate::ui::settings::{
    AUTOSAVE_MINUTES, GC_PERCENT, PRIMER_LEN, PRIMER_TM, PRODUCT_LEN, RECENT_LIMITS, Settings,
    TM_DIFFERENCE, ThemeChoice, UI_SCALE,
};
use crate::ui::settings::{EnzymeFilter, ORF_PRESETS};
use crate::ui::theme::{Palette, palette, spacing};
use crate::ui::window_frame::{self, WindowFrame};

/// Alto de la cabecera, los márgenes y el pie del diálogo.
const CHROME_H: f32 = 112.0;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum Section {
    #[default]
    General,
    Appearance,
    Files,
    NewSequences,
    Primers,
    Features,
    Gel,
    Enzymes,
}

impl Section {
    pub(crate) const ALL: [Self; 8] = [
        Self::General,
        Self::Appearance,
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
            Self::Appearance => tr!("Appearance", "Apariencia"),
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
            Self::General => tr!("Language and colour theme.", "Idioma y tema de color."),
            Self::Appearance => tr!(
                "Interface scale, motion and density.",
                "Escala, movimiento y densidad de la interfaz."
            ),
            Self::Files => tr!(
                "Recovery copies and recent lists.",
                "Copias de recuperación y listas de recientes."
            ),
            Self::Features => tr!(
                "Your own feature types and their colours. A type that already exists changes its colour everywhere.",
                "Tus propios tipos de feature y sus colores. Un tipo que ya existe cambia su color en todas partes."
            ),
            Self::Gel => tr!(
                "Your own gel ladders (2 to 40 band sizes in bp, separated by commas). Salas ships no ladder beyond the built-in ones: copy the sizes from your supplier's data sheet.",
                "Tus propios marcadores de gel (de 2 a 40 tamaños de banda en pb, separados por comas). Salas no incluye más marcadores que los integrados: copia los tamaños de la hoja de datos de tu proveedor."
            ),
            Self::Enzymes => tr!(
                "Suppliers, buffer, temperature, star activity and methylation sensitivity for the enzymes you use. Empty by default: Salas ships none of this data, so it is only what you type.",
                "Proveedores, buffer, temperatura, actividad estrella y sensibilidad a metilación de las enzimas que uses. Vacío de fábrica: Salas no incluye estos datos, solo lo que tú escribas."
            ),
            Self::NewSequences | Self::Primers => tr!(
                "Used for sequences you create or open from now on. Open sequences keep their own settings (Display menu).",
                "Se usa en las secuencias que crees o abras a partir de ahora. Las abiertas conservan sus ajustes (menú Visualización)."
            ),
        }
    }
}

impl Section {
    pub(crate) fn icon(self) -> ImageSource<'static> {
        match self {
            Self::General => icons::settings(),
            Self::Appearance => icons::appearance(),
            Self::Files => icons::file(),
            Self::NewSequences => icons::new(),
            Self::Primers => icons::primer(),
            Self::Features => icons::features(),
            Self::Gel => icons::align(),
            Self::Enzymes => icons::enzymes(),
        }
    }

    /// Palabras (en el idioma activo) por las que el buscador encuentra la sección.
    pub(crate) fn keywords(self) -> Vec<&'static str> {
        match self {
            Self::General => vec![
                tr!("language", "idioma"),
                tr!("theme", "tema"),
                tr!("dark", "oscuro"),
                tr!("light", "claro"),
            ],
            Self::Appearance => vec![
                tr!("scale", "escala"),
                tr!("zoom", "zoom"),
                tr!("animations", "animaciones"),
                tr!("compact", "compacto"),
                tr!("tooltips", "tooltips"),
                tr!("density", "densidad"),
            ],
            Self::Files => vec![
                tr!("autosave", "autoguardado"),
                tr!("recovery", "recuperación"),
                tr!("recent", "recientes"),
            ],
            Self::NewSequences => vec![
                tr!("topology", "topología"),
                tr!("circular", "circular"),
                tr!("orf", "orf"),
                tr!("genetic code", "código genético"),
                tr!("restriction", "restricción"),
            ],
            Self::Primers => vec![
                tr!("tm", "tm"),
                tr!("melting", "fusión"),
                tr!("pcr", "pcr"),
                tr!("gc", "gc"),
                tr!("length", "longitud"),
                tr!("salt", "sales"),
            ],
            Self::Features => vec![
                tr!("colour", "color"),
                tr!("color", "colour"),
                tr!("annotation", "anotación"),
            ],
            Self::Gel => vec![
                tr!("ladder", "marcador"),
                tr!("electrophoresis", "electroforesis"),
                tr!("bands", "bandas"),
            ],
            Self::Enzymes => vec![
                tr!("supplier", "proveedor"),
                tr!("buffer", "buffer"),
                tr!("methylation", "metilación"),
                tr!("star activity", "actividad estrella"),
            ],
        }
    }

    /// Vacío encuentra todas; si no, busca en la etiqueta y en las palabras clave.
    pub(crate) fn matches(self, query: &str) -> bool {
        let query = query.trim().to_lowercase();
        query.is_empty()
            || self.label().to_lowercase().contains(&query)
            || self.keywords().iter().any(|k| k.contains(&query))
    }
}

/// Deja en `section` solo lo suyo con los valores de fábrica; el resto no se toca.
pub(crate) fn reset_section(settings: &mut Settings, section: Section) {
    let d = Settings::default();
    match section {
        Section::General => {
            settings.language = d.language;
            settings.theme = d.theme;
        }
        Section::Appearance => {
            settings.animations = d.animations;
            settings.ui_scale = d.ui_scale;
            settings.compact_rows = d.compact_rows;
            settings.show_tooltips = d.show_tooltips;
        }
        Section::Files => {
            settings.autosave_minutes = d.autosave_minutes;
            settings.recent_limit = d.recent_limit;
        }
        Section::NewSequences => {
            settings.new_topology = d.new_topology;
            settings.show_features = d.show_features;
            settings.show_enzymes = d.show_enzymes;
            settings.show_orfs = d.show_orfs;
            settings.enzyme_filter = d.enzyme_filter;
            settings.orf_min_aa = d.orf_min_aa;
            settings.genetic_code = d.genetic_code;
        }
        Section::Primers => {
            settings.primer_design = d.primer_design;
            settings.reaction = d.reaction;
        }
        Section::Features => settings.feature_kinds = d.feature_kinds,
        Section::Gel => settings.ladders = d.ladders,
        Section::Enzymes => settings.enzyme_meta = d.enzyme_meta,
    }
}

pub(crate) struct SettingsDraft {
    pub settings: Settings,
    pub section: Section,
    /// Texto del buscador de ajustes.
    pub search: String,
    /// Sección cuyo «Restablecer» espera el segundo clic de confirmación.
    pub confirm_reset: Option<Section>,
    /// Fallo al guardar; se muestra en el pie.
    pub error: Option<String>,
}

impl SettingsDraft {
    pub(crate) fn new(settings: Settings) -> Self {
        Self {
            settings,
            section: Section::default(),
            search: String::new(),
            confirm_reset: None,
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
            sidebar(ui, draft);
        });

        ui.separator();

        ui.vertical(|ui| {
            egui::ScrollArea::vertical()
                .id_salt("settings_body")
                .max_height(height)
                .auto_shrink([false, false])
                .show(ui, |ui| section_page(ui, draft));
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

/// Secciones que el buscador deja ver, en su orden habitual.
pub(crate) fn visible_sections(query: &str) -> Vec<Section> {
    Section::ALL
        .into_iter()
        .filter(|section| section.matches(query))
        .collect()
}

fn sidebar(ui: &mut Ui, draft: &mut SettingsDraft) {
    let p = palette(ui);
    egui::Frame::new()
        .fill(p.surface)
        .stroke(egui::Stroke::new(1.0, p.border))
        .corner_radius(4)
        .inner_margin(egui::Margin::symmetric(
            spacing::SP_SM as i8,
            spacing::SP_XS as i8,
        ))
        .show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.add(
                    egui::Image::new(icons::filter())
                        .tint(p.fg_subtle)
                        .fit_to_exact_size(egui::vec2(12.0, 12.0)),
                );
                ui.add(
                    egui::TextEdit::singleline(&mut draft.search)
                        .hint_text(tr!("Search settings", "Buscar ajustes"))
                        .frame(egui::Frame::NONE)
                        .desired_width(f32::INFINITY),
                );
            });
        });
    ui.add_space(spacing::SP_SM);

    let visible = visible_sections(&draft.search);
    if visible.is_empty() {
        ui.label(
            RichText::new(tr!("No matching settings.", "Ningún ajuste coincide."))
                .size(12.0)
                .color(p.fg_subtle),
        );
        return;
    }
    // Filtrar con la sección activa fuera de la lista lleva a la primera que queda.
    if !visible.contains(&draft.section) {
        draft.section = visible[0];
    }
    for section in visible {
        if nav_item(ui, section, draft.section == section).clicked() {
            draft.section = section;
        }
    }
}

/// Entrada de la navegación: icono y nombre, con fondo e indicador lateral animados.
fn nav_item(ui: &mut Ui, section: Section, selected: bool) -> egui::Response {
    let p = palette(ui);
    let (rect, resp) =
        ui.allocate_exact_size(egui::vec2(ui.available_width(), 30.0), egui::Sense::click());
    resp.widget_info(|| {
        egui::WidgetInfo::selected(egui::Role::ListItem, true, selected, section.label())
    });

    let active = motion::toggle_t(ui.ctx(), resp.id.with("active"), selected);
    let hover = motion::hover_t(ui, &resp);
    let hover_bg = motion::lerp_color(egui::Color32::TRANSPARENT, p.surface_hover, hover);
    let bg = motion::lerp_color(hover_bg, p.selection, active);
    ui.painter().rect_filled(rect, 4.0, bg);
    if resp.has_focus() {
        ui.painter().rect_stroke(
            rect.shrink(1.0),
            4.0,
            egui::Stroke::new(2.0, p.link),
            egui::StrokeKind::Inside,
        );
    }

    // Barra lateral que crece desde el centro al activarse.
    let bar_h = (rect.height() - 12.0) * active;
    if bar_h > 0.5 {
        let bar = egui::Rect::from_center_size(
            egui::pos2(rect.left() + 2.0, rect.center().y),
            egui::vec2(3.0, bar_h),
        );
        ui.painter().rect_filled(bar, 2.0, p.accent);
    }

    let tint = motion::lerp_color(p.fg_muted, p.fg, active);
    let icon = egui::Rect::from_center_size(
        egui::pos2(rect.left() + spacing::SP_MD + 7.0, rect.center().y),
        egui::vec2(14.0, 14.0),
    );
    egui::Image::new(section.icon())
        .tint(tint)
        .fit_to_exact_size(icon.size())
        .paint_at(ui, icon);

    let x = icon.right() + spacing::SP_SM;
    let text = layout::ellipsis_galley(
        ui,
        section.label(),
        egui::FontId::proportional(13.5),
        motion::lerp_color(p.fg_muted, p.fg, active.max(hover)),
        rect.right() - spacing::SP_SM - x,
    );
    let pos = egui::pos2(x, rect.center().y - text.size().y / 2.0);
    ui.painter().galley(pos, text, p.fg);
    resp
}

/// Cabecera de la sección con «Restablecer», y sus tarjetas.
fn section_page(ui: &mut Ui, draft: &mut SettingsDraft) {
    let p = palette(ui);
    let section = draft.section;
    if draft.confirm_reset.is_some_and(|s| s != section) {
        draft.confirm_reset = None;
    }

    ui.horizontal(|ui| {
        ui.label(
            RichText::new(section.label())
                .family(crate::ui::fonts::bold())
                .size(17.0)
                .color(p.fg),
        );
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            reset_control(ui, draft, section);
        });
    });
    ui.label(RichText::new(section.help()).color(p.fg_muted));
    ui.add_space(spacing::SP_MD);

    let settings = &mut draft.settings;
    match section {
        Section::General => card(
            ui,
            tr!("Language and theme", "Idioma y tema"),
            tr!(
                "How the interface speaks and looks.",
                "Cómo habla y se ve la interfaz."
            ),
            |ui| layout::form_grid(ui, |ui| general(ui, settings)),
        ),
        Section::Appearance => {
            card(
                ui,
                tr!("Interface", "Interfaz"),
                tr!("Applied when you press OK.", "Se aplica al pulsar Aceptar."),
                |ui| layout::form_grid(ui, |ui| appearance(ui, settings)),
            );
            card(
                ui,
                tr!("Preview", "Vista previa"),
                tr!(
                    "Rows and tooltips with the settings above.",
                    "Filas y tooltips con los ajustes de arriba."
                ),
                |ui| appearance_preview(ui, settings),
            );
        }
        Section::Files => card(
            ui,
            tr!("Recovery and recent files", "Recuperación y recientes"),
            tr!(
                "How often to save a copy and how many items to remember.",
                "Cada cuánto guardar una copia y cuántos elementos recordar."
            ),
            |ui| layout::form_grid(ui, |ui| files(ui, settings)),
        ),
        Section::NewSequences => card(
            ui,
            tr!("Defaults", "Valores por defecto"),
            tr!(
                "Topology, visible layers and analysis defaults.",
                "Topología, capas visibles y análisis por defecto."
            ),
            |ui| layout::form_grid(ui, |ui| new_sequences(ui, settings)),
        ),
        Section::Primers => {
            let invalid = invalid_ranges(settings);
            card(
                ui,
                tr!("Primer design", "Diseño de primers"),
                tr!(
                    "Length, Tm, GC and product-size ranges.",
                    "Intervalos de longitud, Tm, GC y tamaño del producto."
                ),
                |ui| layout::form_grid(ui, |ui| primers(ui, settings, invalid)),
            );
            card(
                ui,
                tr!("Reaction", "Reacción"),
                tr!(
                    "Concentrations used to compute Tm.",
                    "Concentraciones con las que se calcula la Tm."
                ),
                |ui| layout::form_grid(ui, |ui| reaction(ui, settings)),
            );
        }
        Section::Features => card(
            ui,
            tr!("Custom types", "Tipos propios"),
            tr!(
                "A name and a colour for each type.",
                "Un nombre y un color por tipo."
            ),
            |ui| layout::form_grid(ui, |ui| features(ui, settings)),
        ),
        Section::Gel => card(
            ui,
            tr!("Custom ladders", "Marcadores propios"),
            tr!(
                "A name and the band sizes in bp.",
                "Un nombre y los tamaños de banda en pb."
            ),
            |ui| layout::form_grid(ui, |ui| gel_ladders(ui, settings)),
        ),
        Section::Enzymes => card(
            ui,
            tr!("Enzyme metadata", "Metadatos de enzimas"),
            tr!(
                "Per-enzyme supplier, buffer and sensitivity.",
                "Proveedor, buffer y sensibilidad de cada enzima."
            ),
            |ui| layout::form_grid(ui, |ui| enzyme_data(ui, settings)),
        ),
    }
}

/// «Restablecer esta sección»; el primer clic pide confirmación en el mismo sitio.
fn reset_control(ui: &mut Ui, draft: &mut SettingsDraft, section: Section) {
    let p = palette(ui);
    if draft.confirm_reset == Some(section) {
        // En RTL el primero queda más a la derecha.
        if layout::tip(
            layout::svg_button(
                ui,
                icons::close(),
                tr!("Cancel reset", "Cancelar restablecer"),
                layout::ACTION_BUTTON,
                true,
                false,
            ),
            tr!("Cancel reset", "Cancelar restablecer"),
        )
        .clicked()
        {
            draft.confirm_reset = None;
        }
        let confirm = egui::Button::image_and_text(
            egui::Image::new(icons::check())
                .tint(p.danger)
                .fit_to_exact_size(egui::vec2(13.0, 13.0)),
            RichText::new(tr!("Confirm reset", "Confirmar")).color(p.danger),
        )
        .fill(p.surface)
        .stroke(egui::Stroke::new(1.0, p.danger))
        .corner_radius(4);
        if ui.add(confirm).clicked() {
            reset_section(&mut draft.settings, section);
            draft.confirm_reset = None;
            draft.error = None;
        }
    } else {
        let button = egui::Button::image_and_text(
            egui::Image::new(icons::refresh())
                .tint(p.fg_muted)
                .fit_to_exact_size(egui::vec2(13.0, 13.0)),
            RichText::new(tr!("Reset section", "Restablecer sección")).color(p.fg_muted),
        )
        .fill(egui::Color32::TRANSPARENT)
        .stroke(egui::Stroke::NONE)
        .corner_radius(4);
        if ui.add(button).clicked() {
            draft.confirm_reset = Some(section);
        }
    }
}

/// Tarjeta con título y descripción; el ancho llena la columna de contenido.
fn card(ui: &mut Ui, title: &str, description: &str, body: impl FnOnce(&mut Ui)) {
    let p: Palette = palette(ui);
    egui::Frame::new()
        .fill(p.surface)
        .stroke(egui::Stroke::new(1.0, p.border))
        .corner_radius(6)
        .inner_margin(egui::Margin::same(spacing::SP_MD as i8))
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            ui.label(
                RichText::new(title)
                    .family(crate::ui::fonts::bold())
                    .size(13.5)
                    .color(p.fg),
            );
            ui.label(RichText::new(description).size(12.0).color(p.fg_muted));
            ui.add_space(spacing::SP_SM);
            body(ui);
        });
    ui.add_space(spacing::SP_MD);
}

fn appearance(ui: &mut Ui, settings: &mut Settings) {
    let label = ui.label(tr!("Interface scale", "Escala de la interfaz"));
    let mut percent = settings.ui_scale * 100.0;
    let changed = ui
        .scope(|ui| {
            ui.spacing_mut().slider_width = 160.0;
            // El carril usa el relleno inactivo, igual que la tarjeta: sin esto no se ve.
            ui.visuals_mut().widgets.inactive.bg_fill = palette(ui).border_strong;
            let slider = egui::Slider::new(
                &mut percent,
                (UI_SCALE.start() * 100.0)..=(UI_SCALE.end() * 100.0),
            )
            .step_by(5.0)
            .fixed_decimals(0)
            .suffix(" %");
            ui.add(slider).labelled_by(label.id).changed()
        })
        .inner;
    if changed {
        settings.ui_scale = (percent / 100.0).clamp(*UI_SCALE.start(), *UI_SCALE.end());
    }
    ui.end_row();

    ui.label(tr!("Behaviour", "Comportamiento"));
    ui.vertical(|ui| {
        ui.checkbox(&mut settings.animations, tr!("Animations", "Animaciones"));
        ui.checkbox(
            &mut settings.compact_rows,
            tr!("Compact rows", "Filas compactas"),
        );
        ui.checkbox(
            &mut settings.show_tooltips,
            tr!("Show tooltips", "Mostrar tooltips"),
        );
    });
    ui.end_row();
}

/// Dos filas de lista y botones de icono que siguen al borrador, no a los ajustes vivos.
fn appearance_preview(ui: &mut Ui, settings: &Settings) {
    let p = palette(ui);
    let height = layout::row_height(settings.compact_rows);
    layout::list_row_sized(ui, None, "pUC19.gb", Some("2686 bp"), true, height);
    layout::list_row_sized(ui, None, "pET-28a.gb", Some("5369 bp"), false, height);
    ui.add_space(spacing::SP_SM);
    ui.horizontal(|ui| {
        for (icon, label) in [
            (icons::refresh(), tr!("Refresh", "Actualizar")),
            (icons::search(), tr!("Find", "Buscar")),
        ] {
            let response = layout::svg_button(ui, icon, label, layout::ACTION_BUTTON, true, false);
            if settings.show_tooltips {
                response.on_hover_text(label);
            }
        }
        let note = if settings.show_tooltips {
            tr!(
                "Hover a button to see its tooltip.",
                "Pasa el ratón por un botón para ver su tooltip."
            )
        } else {
            tr!("Tooltips are hidden.", "Los tooltips están ocultos.")
        };
        ui.label(RichText::new(note).size(12.0).color(p.fg_subtle));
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
        if svg_action(ui, icons::trash(), tr!("Remove", "Quitar")).clicked() {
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
        if svg_action(ui, icons::trash(), tr!("Remove", "Quitar")).clicked() {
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
        if svg_action(ui, icons::trash(), tr!("Remove", "Quitar")).clicked() {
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

fn primers(ui: &mut Ui, settings: &mut Settings, invalid: [Option<&'static str>; 4]) {
    let [length, tm, gc, product] = invalid;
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
}

fn reaction(ui: &mut Ui, settings: &mut Settings) {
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

    #[test]
    fn settings_search_filters_sections() {
        assert_eq!(visible_sections("").len(), Section::ALL.len());
        assert_eq!(visible_sections("  "), visible_sections(""));
        assert_eq!(visible_sections("ladder"), [Section::Gel]);
        assert_eq!(visible_sections("THEME"), [Section::General]);
        // La etiqueta también cuenta.
        assert_eq!(visible_sections("primers"), [Section::Primers]);
        assert!(visible_sections("zzzz-nothing").is_empty());

        crate::i18n::set_lang(Lang::Es);
        assert_eq!(visible_sections("marcador"), [Section::Gel]);
        assert!(visible_sections("ladder").is_empty());
        crate::i18n::set_lang(Lang::En);
    }

    #[test]
    fn reset_section_only_touches_its_own_fields() {
        let mut changed = Settings {
            theme: ThemeChoice::Dark,
            animations: false,
            ui_scale: 1.3,
            compact_rows: true,
            show_tooltips: false,
            recent_limit: 5,
            ..Settings::default()
        };
        changed.primer_design.min_len = 20;
        reset_section(&mut changed, Section::Appearance);

        let expected = Settings {
            theme: ThemeChoice::Dark,
            recent_limit: 5,
            primer_design: changed.primer_design.clone(),
            ..Settings::default()
        };
        assert_eq!(changed, expected);
        assert_eq!(changed.primer_design.min_len, 20);

        reset_section(&mut changed, Section::Files);
        assert_eq!(changed.recent_limit, Settings::default().recent_limit);
        assert_eq!(changed.theme, ThemeChoice::Dark);
    }

    #[test]
    fn appearance_controls_update_the_draft() {
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(600.0, 500.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, settings: &mut Settings| {
                    layout::form_grid(ui, |ui| appearance(ui, settings));
                    appearance_preview(ui, settings);
                },
                Settings::default(),
            );
        harness.run();
        harness.get_by_label("Compact rows").click();
        harness.get_by_label("Animations").click();
        harness.get_by_label("Show tooltips").click();
        harness.run();
        let s = harness.state();
        assert!(s.compact_rows && !s.animations && !s.show_tooltips);
        harness.get_by_label("Tooltips are hidden.");

        let slider = harness.get_by_role(egui::accesskit::Role::Slider);
        slider.focus();
        harness.key_press(egui::Key::ArrowRight);
        harness.run();
        assert!(
            harness.state().ui_scale > 1.0,
            "{}",
            harness.state().ui_scale
        );
    }
}
