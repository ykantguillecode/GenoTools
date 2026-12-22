/// Central theme system: palette + Visuals for dark/light.
///
/// Usage in views:
/// ```ignore
/// use crate::ui::theme::{palette, Theme, spacing};
/// let p = palette(ui);
/// ui.add_space(spacing::SP_MD);
/// ui.painter().rect_filled(rect, 4.0, p.surface);
/// ```
///
/// At startup (main.rs):
/// ```ignore
/// use crate::ui::theme::{visuals_for_theme, Theme, setup_text_styles};
/// cc.egui_ctx.set_visuals_of(Theme::Dark, visuals_for_theme(Theme::Dark));
/// cc.egui_ctx.set_visuals_of(Theme::Light, visuals_for_theme(Theme::Light));
/// cc.egui_ctx.set_theme(eframe::egui::ThemePreference::System);
/// watch_system_theme(cc.egui_ctx.clone());
/// setup_text_styles(&cc.egui_ctx);
/// ```
use eframe::egui::{self, Color32, CornerRadius, FontFamily, FontId, Stroke, TextStyle, Visuals};

#[cfg(target_os = "linux")]
use crate::ui::settings::{self, ThemeChoice};

/// Equivalent to `Color32::from_rgba_unmultiplied`, which is not `const`
/// in the egui version used by this project.
const fn rgba_unmultiplied(r: u8, g: u8, b: u8, a: u8) -> Color32 {
    Color32::from_rgba_premultiplied(
        (r as u32 * a as u32 / 255) as u8,
        (g as u32 * a as u32 / 255) as u8,
        (b as u32 * a as u32 / 255) as u8,
        a,
    )
}

/// Spacing tokens — use these instead of raw numbers.
/// Proximity: space INSIDE a group < space AROUND it.
pub mod spacing {
    pub const SP_XS: f32 = 4.0; // Inside tight groups (icon + label)
    pub const SP_SM: f32 = 8.0; // Between related controls
    pub const SP_MD: f32 = 12.0; // Between groups in a section
    pub const SP_LG: f32 = 16.0; // Between sections
    pub const SP_XL: f32 = 24.0; // Major sections, panel padding
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Theme {
    Dark,
    Light,
}

/// Semantic color palette.
#[derive(Clone, Copy, Debug)]
pub struct Palette {
    // Base surfaces
    pub bg: Color32,      // Window/panel background
    pub surface: Color32, // Card/frame background
    pub surface_hover: Color32,
    pub surface_active: Color32,

    // Text
    pub fg: Color32,        // Primary text
    pub fg_muted: Color32,  // Secondary/metadata text
    pub fg_subtle: Color32, // Placeholders, disabled

    // Brand / Accent
    pub accent: Color32,    // Primary action/focus rings (also a background)
    pub on_accent: Color32, // Text on accent background
    pub link: Color32,      // Accent text/links on the current surface

    // Semantic states
    pub danger: Color32,  // Errors, destructive actions
    pub success: Color32, // Accepted, confirmed
    pub warning: Color32, // Warnings, pending

    // Borders / dividers
    pub border: Color32,        // Default border
    pub border_strong: Color32, // Focused/selected border
    pub divider: Color32,       // Subtle separators

    // Selection / highlights
    pub selection: Color32, // Text selection, row highlight

    // Overlays (modals, tooltips, dropdowns)
    pub overlay_shadow: Color32,

    // Code / monospace
    pub code_bg: Color32,
}

impl Palette {
    /// Dark theme palette (~VS Code / Notion dark).
    pub const DARK: Palette = Palette {
        bg: Color32::from_rgb(0x1e, 0x1e, 0x1e),
        surface: Color32::from_rgb(0x25, 0x25, 0x26),
        surface_hover: Color32::from_rgb(0x3a, 0x3a, 0x3c),
        surface_active: Color32::from_rgb(0x4a, 0x4a, 0x4d),

        fg: Color32::from_rgb(0xcc, 0xcc, 0xcc),
        fg_muted: Color32::from_rgb(0x9a, 0x9a, 0x9a),
        fg_subtle: Color32::from_rgb(0x8c, 0x8c, 0x8c),

        accent: Color32::from_rgb(0x00, 0x7a, 0xcc),
        on_accent: Color32::from_rgb(0xff, 0xff, 0xff),
        link: Color32::from_rgb(0x4d, 0xa3, 0xe0),

        danger: Color32::from_rgb(0xf5, 0x6b, 0x6b),
        success: Color32::from_rgb(0x4e, 0xc9, 0x94),
        warning: Color32::from_rgb(0xdb, 0xab, 0x09),

        border: Color32::from_rgb(0x3c, 0x3c, 0x3c),
        border_strong: Color32::from_rgb(0x70, 0x70, 0x70),
        divider: Color32::from_rgb(0x2d, 0x2d, 0x2d),

        selection: rgba_unmultiplied(0x00, 0x7a, 0xcc, 0x40),

        overlay_shadow: Color32::from_rgba_premultiplied(0x00, 0x00, 0x00, 0x60),

        code_bg: Color32::from_rgb(0x18, 0x18, 0x18),
    };

    /// Light theme palette (~VS Code / Notion light).
    pub const LIGHT: Palette = Palette {
        bg: Color32::from_rgb(0xf7, 0xf6, 0xf3),
        surface: Color32::from_rgb(0xff, 0xff, 0xff),
        surface_hover: Color32::from_rgb(0xde, 0xdc, 0xd8),
        surface_active: Color32::from_rgb(0xc9, 0xc7, 0xc3),

        fg: Color32::from_rgb(0x1a, 0x1a, 0x1a),
        fg_muted: Color32::from_rgb(0x5a, 0x5a, 0x5a),
        fg_subtle: Color32::from_rgb(0x70, 0x70, 0x70),

        accent: Color32::from_rgb(0x00, 0x66, 0xaa),
        on_accent: Color32::from_rgb(0xff, 0xff, 0xff),
        link: Color32::from_rgb(0x00, 0x66, 0xaa),

        danger: Color32::from_rgb(0xc9, 0x30, 0x30),
        success: Color32::from_rgb(0x2f, 0x7f, 0x57),
        warning: Color32::from_rgb(0x8a, 0x65, 0x00),

        border: Color32::from_rgb(0xd0, 0xce, 0xca),
        border_strong: Color32::from_rgb(0x8a, 0x8a, 0x8a),
        divider: Color32::from_rgb(0xe8, 0xe6, 0xe2),

        selection: rgba_unmultiplied(0x00, 0x66, 0xaa, 0x33),

        overlay_shadow: Color32::from_rgba_premultiplied(0x00, 0x00, 0x00, 0x60),

        code_bg: Color32::from_rgb(0xf0, 0xee, 0xeb),
    };

    pub fn for_theme(theme: Theme) -> Palette {
        match theme {
            Theme::Dark => Palette::DARK,
            Theme::Light => Palette::LIGHT,
        }
    }
}

/// Return the palette for the currently active theme.
pub fn palette(ui: &egui::Ui) -> Palette {
    match ui.style().visuals.dark_mode {
        true => Palette::DARK,
        false => Palette::LIGHT,
    }
}

/// Theme to use when the windowing backend does not report the OS theme.
///
/// On Linux, winit reports no system theme. Without an explicit fallback,
/// egui uses `Theme::Dark`, so the app is dark even on light desktops.
/// Prefer the XDG portal's color scheme; when the desktop has no explicit
/// preference (or the portal is unavailable), default to light.
pub fn system_theme_fallback() -> egui::Theme {
    #[cfg(target_os = "linux")]
    {
        match dark_light::detect() {
            Ok(dark_light::Mode::Dark) => egui::Theme::Dark,
            Ok(dark_light::Mode::Light) | Ok(dark_light::Mode::Unspecified) | Err(_) => {
                egui::Theme::Light
            }
        }
    }

    #[cfg(not(target_os = "linux"))]
    {
        egui::Theme::Dark
    }
}

/// Keep the live UI in sync with the OS appearance.
///
/// On Linux, winit does not report system theme changes. The XDG desktop
/// portal exposes the current color scheme and emits a signal when it
/// changes, so listen to it instead of waiting for a restart.
#[cfg(target_os = "linux")]
pub fn watch_system_theme(ctx: egui::Context) {
    let _ = std::thread::Builder::new()
        .name("genotools-theme-watcher".to_owned())
        .spawn(move || {
            // Close the small race between startup detection and subscription.
            if let Ok(mode) = dark_light::detect() {
                apply_system_mode(&ctx, mode);
            }

            let Ok(watcher) = dark_light::subscribe() else {
                return;
            };

            for mode in watcher.iter() {
                apply_system_mode(&ctx, mode);
            }
        });
}

#[cfg(not(target_os = "linux"))]
pub fn watch_system_theme(_ctx: egui::Context) {}

/// Follow the OS appearance from now on.
pub fn follow_system_theme(ctx: &egui::Context) {
    let fallback = system_theme_fallback();
    ctx.options_mut(|options| options.fallback_theme = fallback);
    ctx.set_theme(egui::ThemePreference::System);

    #[cfg(target_os = "linux")]
    if let Ok(mode) = dark_light::detect() {
        apply_system_mode(ctx, mode);
    }
}

#[cfg(target_os = "linux")]
fn mode_preference(mode: dark_light::Mode) -> Option<egui::ThemePreference> {
    match mode {
        dark_light::Mode::Dark => Some(egui::ThemePreference::Dark),
        dark_light::Mode::Light => Some(egui::ThemePreference::Light),
        // No explicit preference: keep the current theme.
        dark_light::Mode::Unspecified => None,
    }
}

#[cfg(target_os = "linux")]
fn apply_system_mode(ctx: &egui::Context, mode: dark_light::Mode) {
    // A theme chosen in Settings wins over the OS watcher.
    if settings::current().theme != ThemeChoice::System {
        return;
    }

    if let Some(preference) = mode_preference(mode) {
        ctx.set_theme(preference);
        ctx.request_repaint();
    }
}

#[cfg(all(test, target_os = "linux"))]
mod tests {
    #[test]
    fn apply_rounding_sets_radii_on_both_themes() {
        let ctx = egui::Context::default();
        super::apply_rounding(&ctx);
        for theme in [egui::Theme::Dark, egui::Theme::Light] {
            ctx.set_theme(theme);
            let style = ctx.global_style();
            assert_eq!(style.visuals.window_corner_radius, CornerRadius::same(8));
            assert_eq!(style.visuals.menu_corner_radius, CornerRadius::same(6));
            assert_eq!(
                style.visuals.widgets.inactive.corner_radius,
                CornerRadius::same(5)
            );
        }
    }

    use super::*;

    #[test]
    fn system_theme_changes_apply_to_live_context() {
        let ctx = egui::Context::default();

        apply_system_mode(&ctx, dark_light::Mode::Dark);
        assert_eq!(ctx.theme(), egui::Theme::Dark);

        apply_system_mode(&ctx, dark_light::Mode::Light);
        assert_eq!(ctx.theme(), egui::Theme::Light);

        apply_system_mode(&ctx, dark_light::Mode::Unspecified);
        assert_eq!(ctx.theme(), egui::Theme::Light);
    }

    #[test]
    fn chosen_theme_ignores_system_changes() {
        let ctx = egui::Context::default();
        settings::set_current(settings::Settings {
            theme: ThemeChoice::Light,
            ..Default::default()
        });
        settings::apply_theme(&ctx, ThemeChoice::Light);

        apply_system_mode(&ctx, dark_light::Mode::Dark);

        assert_eq!(ctx.theme(), egui::Theme::Light);
        assert_eq!(mode_preference(dark_light::Mode::Unspecified), None);
    }
}

/// Estilo redondeado de la app real; los tests no lo llaman y conservan `visuals_for_theme`.
pub fn apply_rounding(ctx: &egui::Context) {
    ctx.all_styles_mut(|style| {
        let v = &mut style.visuals;
        v.window_corner_radius = CornerRadius::same(8);
        v.menu_corner_radius = CornerRadius::same(6);
        for w in [
            &mut v.widgets.noninteractive,
            &mut v.widgets.inactive,
            &mut v.widgets.hovered,
            &mut v.widgets.active,
            &mut v.widgets.open,
        ] {
            w.corner_radius = CornerRadius::same(5);
        }
        v.window_shadow.blur = 24;
        v.window_shadow.offset = [0, 6];
        v.popup_shadow.blur = 12;
        v.popup_shadow.offset = [0, 4];
    });
}

/// Complete Visuals for a theme.
/// Uses 4px radius, 1px stroke, flat widgets with subtle hover.
pub fn visuals_for_theme(theme: Theme) -> Visuals {
    let p = Palette::for_theme(theme);
    let dark = matches!(theme, Theme::Dark);

    let mut visuals = Visuals {
        dark_mode: dark,
        window_corner_radius: CornerRadius::same(4),
        window_shadow: egui::epaint::Shadow {
            offset: [0, 8],
            blur: 16,
            spread: 0,
            color: p.overlay_shadow,
        },
        window_fill: p.bg,
        window_stroke: Stroke::new(1.0, p.border_strong),
        panel_fill: p.surface,
        extreme_bg_color: p.code_bg,
        faint_bg_color: p.bg,
        popup_shadow: egui::epaint::Shadow {
            offset: [0, 8],
            blur: 16,
            spread: 0,
            color: p.overlay_shadow,
        },
        ..Visuals::default()
    };

    // Widget states: flat at rest, subtle hover, accent for primary
    let base_radius = CornerRadius::same(4);
    let base_stroke = Stroke::new(1.0, p.border);

    visuals.widgets.noninteractive = egui::style::WidgetVisuals {
        bg_fill: p.surface,
        weak_bg_fill: p.surface,
        bg_stroke: base_stroke,
        fg_stroke: Stroke::new(1.0, p.fg),
        corner_radius: base_radius,
        expansion: 0.0,
    };

    visuals.widgets.inactive = egui::style::WidgetVisuals {
        bg_fill: p.surface,
        weak_bg_fill: p.surface,
        bg_stroke: base_stroke,
        fg_stroke: Stroke::new(1.0, p.fg),
        corner_radius: base_radius,
        expansion: 0.0,
    };

    visuals.widgets.hovered = egui::style::WidgetVisuals {
        bg_fill: p.surface_hover,
        weak_bg_fill: p.surface_hover,
        bg_stroke: Stroke::new(1.0, p.border_strong),
        fg_stroke: Stroke::new(1.0, p.fg),
        corner_radius: base_radius,
        expansion: 1.0,
    };

    visuals.widgets.active = egui::style::WidgetVisuals {
        bg_fill: p.surface_active,
        weak_bg_fill: p.surface_active,
        bg_stroke: Stroke::new(1.0, p.accent),
        fg_stroke: Stroke::new(1.0, p.fg),
        corner_radius: base_radius,
        expansion: 2.0,
    };

    visuals.widgets.open = egui::style::WidgetVisuals {
        bg_fill: p.surface_active,
        weak_bg_fill: p.surface_active,
        bg_stroke: Stroke::new(1.0, p.accent),
        fg_stroke: Stroke::new(1.0, p.fg),
        corner_radius: base_radius,
        expansion: 2.0,
    };

    // Selection
    visuals.selection.bg_fill = p.selection;
    visuals.selection.stroke = Stroke::new(1.0, p.link);

    // Hyperlinks
    visuals.hyperlink_color = p.link;

    // Code / monospace background
    visuals.code_bg_color = p.code_bg;

    // Warning color (used by egui for some built-in warnings)
    visuals.warn_fg_color = p.warning;

    // Error color
    visuals.error_fg_color = p.danger;

    visuals
}

/// Helper: subtle/text button (for toolbar, inline actions).
pub fn text_button(ui: &mut egui::Ui, text: &str) -> egui::Response {
    let p = palette(ui);
    ui.add(
        egui::Button::new(egui::RichText::new(text).color(p.fg_muted))
            .fill(Color32::TRANSPARENT)
            .corner_radius(4)
            .stroke(Stroke::NONE),
    )
}

/// Helper: primary action button (filled accent, on_accent text).
pub fn primary_button(ui: &mut egui::Ui, text: &str) -> egui::Response {
    let p = palette(ui);
    ui.add(
        egui::Button::new(egui::RichText::new(text).color(p.on_accent).strong())
            .fill(p.accent)
            .corner_radius(4)
            .stroke(Stroke::NONE),
    )
}

/// Configure TextStyles for the app (call once at startup).
pub fn setup_text_styles(ctx: &egui::Context) {
    for theme in [egui::Theme::Dark, egui::Theme::Light] {
        let mut style = (*ctx.style_of(theme)).clone();

        // Base size ~14px
        style.text_styles = [
            (
                TextStyle::Heading,
                FontId::new(22.0, crate::ui::fonts::bold()),
            ),
            (TextStyle::Body, FontId::new(14.0, FontFamily::Proportional)),
            (
                TextStyle::Monospace,
                FontId::new(13.0, FontFamily::Monospace),
            ),
            (
                TextStyle::Button,
                FontId::new(14.0, crate::ui::fonts::bold()),
            ),
            (
                TextStyle::Small,
                FontId::new(11.0, FontFamily::Proportional),
            ),
        ]
        .into();

        ctx.set_style_of(theme, style);
    }
}
