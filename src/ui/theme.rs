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
/// setup_text_styles(&cc.egui_ctx);
/// ```
use eframe::egui::{self, Color32, CornerRadius, FontFamily, FontId, Stroke, TextStyle, Visuals};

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
    pub const SP_2XL: f32 = 32.0; // Page-level spacing, modals
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Theme {
    Dark,
    Light,
}

impl Theme {
    pub fn all() -> [Theme; 2] {
        [Theme::Dark, Theme::Light]
    }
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
    pub accent: Color32, // Primary action, links, focus rings
    pub accent_hover: Color32,
    pub accent_active: Color32,
    pub on_accent: Color32, // Text on accent background

    // Semantic states
    pub danger: Color32, // Errors, destructive actions
    pub danger_hover: Color32,
    pub danger_bg: Color32, // Error message background
    pub success: Color32,   // Accepted, confirmed
    pub success_bg: Color32,
    pub warning: Color32, // Warnings, pending
    pub warning_bg: Color32,

    // Borders / dividers
    pub border: Color32,        // Default border
    pub border_strong: Color32, // Focused/selected border
    pub divider: Color32,       // Subtle separators

    // Selection / highlights
    pub selection: Color32, // Text selection, row highlight
    pub selection_inactive: Color32,

    // Overlays (modals, tooltips, dropdowns)
    pub overlay_bg: Color32,
    pub overlay_shadow: Color32,

    // Code / monospace
    pub code_bg: Color32,
}

impl Palette {
    /// Dark theme palette (~VS Code / Notion dark).
    pub const DARK: Palette = Palette {
        bg: Color32::from_rgb(0x1e, 0x1e, 0x1e),
        surface: Color32::from_rgb(0x25, 0x25, 0x26),
        surface_hover: Color32::from_rgb(0x2d, 0x2d, 0x2e),
        surface_active: Color32::from_rgb(0x38, 0x38, 0x3a),

        fg: Color32::from_rgb(0xcc, 0xcc, 0xcc),
        fg_muted: Color32::from_rgb(0x9a, 0x9a, 0x9a),
        fg_subtle: Color32::from_rgb(0x6a, 0x6a, 0x6a),

        accent: Color32::from_rgb(0x00, 0x7a, 0xcc),
        accent_hover: Color32::from_rgb(0x00, 0x8f, 0xee),
        accent_active: Color32::from_rgb(0x00, 0x66, 0xaa),
        on_accent: Color32::from_rgb(0xff, 0xff, 0xff),

        danger: Color32::from_rgb(0xf1, 0x4c, 0x4c),
        danger_hover: Color32::from_rgb(0xf5, 0x6b, 0x6b),
        danger_bg: Color32::from_rgba_premultiplied(0xf1, 0x4c, 0x4c, 0x26),
        success: Color32::from_rgb(0x4e, 0xc9, 0x94),
        success_bg: Color32::from_rgba_premultiplied(0x4e, 0xc9, 0x94, 0x26),
        warning: Color32::from_rgb(0xdb, 0xab, 0x09),
        warning_bg: Color32::from_rgba_premultiplied(0xdb, 0xab, 0x09, 0x26),

        border: Color32::from_rgb(0x3c, 0x3c, 0x3c),
        border_strong: Color32::from_rgb(0x5a, 0x5a, 0x5a),
        divider: Color32::from_rgb(0x2d, 0x2d, 0x2d),

        selection: rgba_unmultiplied(0x00, 0x7a, 0xcc, 0x40),
        selection_inactive: rgba_unmultiplied(0x6a, 0x6a, 0x6a, 0x40),

        overlay_bg: Color32::from_rgb(0x1e, 0x1e, 0x1e),
        overlay_shadow: Color32::from_rgba_premultiplied(0x00, 0x00, 0x00, 0x80),

        code_bg: Color32::from_rgb(0x18, 0x18, 0x18),
    };

    /// Light theme palette (~VS Code / Notion light).
    pub const LIGHT: Palette = Palette {
        bg: Color32::from_rgb(0xf7, 0xf6, 0xf3),
        surface: Color32::from_rgb(0xff, 0xff, 0xff),
        surface_hover: Color32::from_rgb(0xee, 0xed, 0xea),
        surface_active: Color32::from_rgb(0xe0, 0xdf, 0xdb),

        fg: Color32::from_rgb(0x1a, 0x1a, 0x1a),
        fg_muted: Color32::from_rgb(0x5a, 0x5a, 0x5a),
        fg_subtle: Color32::from_rgb(0x8a, 0x8a, 0x8a),

        accent: Color32::from_rgb(0x00, 0x66, 0xaa),
        accent_hover: Color32::from_rgb(0x00, 0x7a, 0xcc),
        accent_active: Color32::from_rgb(0x00, 0x55, 0x88),
        on_accent: Color32::from_rgb(0xff, 0xff, 0xff),

        danger: Color32::from_rgb(0xd1, 0x3a, 0x3a),
        danger_hover: Color32::from_rgb(0xe0, 0x55, 0x55),
        danger_bg: Color32::from_rgba_premultiplied(0xd1, 0x3a, 0x3a, 0x1a),
        success: Color32::from_rgb(0x3a, 0x9e, 0x6c),
        success_bg: Color32::from_rgba_premultiplied(0x3a, 0x9e, 0x6c, 0x1a),
        warning: Color32::from_rgb(0xb8, 0x8b, 0x00),
        warning_bg: Color32::from_rgba_premultiplied(0xb8, 0x8b, 0x00, 0x1a),

        border: Color32::from_rgb(0xd0, 0xce, 0xca),
        border_strong: Color32::from_rgb(0xaa, 0xa8, 0xa4),
        divider: Color32::from_rgb(0xe8, 0xe6, 0xe2),

        selection: rgba_unmultiplied(0x00, 0x66, 0xaa, 0x33),
        selection_inactive: rgba_unmultiplied(0xaa, 0xa8, 0xa4, 0x33),

        overlay_bg: Color32::from_rgb(0xff, 0xff, 0xff),
        overlay_shadow: Color32::from_rgba_premultiplied(0x00, 0x00, 0x00, 0x40),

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

/// Return the palette for a specific theme (useful for custom painting).
pub fn palette_for(theme: Theme) -> Palette {
    Palette::for_theme(theme)
}

/// Complete Visuals for a theme.
/// Uses 4px radius, 1px stroke, flat widgets with subtle hover.
pub fn visuals_for_theme(theme: Theme) -> Visuals {
    let p = Palette::for_theme(theme);
    let dark = matches!(theme, Theme::Dark);

    let mut visuals = Visuals {
        dark_mode: dark,
        override_text_color: Some(p.fg),
        window_corner_radius: CornerRadius::same(4),
        window_shadow: egui::epaint::Shadow {
            offset: [0, 8],
            blur: 16,
            spread: 0,
            color: p.overlay_shadow,
        },
        window_fill: p.bg,
        window_stroke: Stroke::new(1.0, p.border),
        panel_fill: p.surface,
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
    visuals.selection.stroke = Stroke::new(1.0, p.accent);

    // Hyperlinks
    visuals.hyperlink_color = p.accent;

    // Code / monospace background
    visuals.code_bg_color = p.code_bg;

    // Warning color (used by egui for some built-in warnings)
    visuals.warn_fg_color = p.warning;

    // Error color
    visuals.error_fg_color = p.danger;

    visuals
}

/// Helper: create a primary button with theme colors.
/// Call as `theme::primary_button(ui, "Label")`.
pub fn primary_button(ui: &mut egui::Ui, text: &str) -> egui::Response {
    let p = palette(ui);
    ui.add(
        egui::Button::new(egui::RichText::new(text).color(p.on_accent))
            .fill(p.accent)
            .corner_radius(4)
            .stroke(Stroke::NONE),
    )
}

/// Helper: secondary (flat) button.
pub fn secondary_button(ui: &mut egui::Ui, text: &str) -> egui::Response {
    let p = palette(ui);
    ui.add(
        egui::Button::new(egui::RichText::new(text).color(p.fg))
            .fill(p.surface)
            .corner_radius(4)
            .stroke(Stroke::new(1.0, p.border)),
    )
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

/// Configure TextStyles for the app (call once at startup).
pub fn setup_text_styles(ctx: &egui::Context) {
    for theme in [egui::Theme::Dark, egui::Theme::Light] {
        let mut style = (*ctx.style_of(theme)).clone();

        // Base size ~14px
        style.text_styles = [
            (
                TextStyle::Heading,
                FontId::new(22.0, FontFamily::Proportional),
            ),
            (TextStyle::Body, FontId::new(14.0, FontFamily::Proportional)),
            (
                TextStyle::Monospace,
                FontId::new(13.0, FontFamily::Monospace),
            ),
            (
                TextStyle::Button,
                FontId::new(14.0, FontFamily::Proportional),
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
