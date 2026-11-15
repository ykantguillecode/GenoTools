//! Pruebas de contraste de los tokens de color.
//!
//! Se mantienen aparte para poder ejecutar `cargo test` sin cargar la UI.

#[cfg(test)]
mod tests {
    use eframe::egui::Color32;

    use super::super::theme::{Palette, Theme, visuals_for_theme};

    fn luminance(color: Color32) -> f32 {
        let channel = |value: u8| {
            let value = f32::from(value) / 255.0;
            if value <= 0.04045 {
                value / 12.92
            } else {
                ((value + 0.055) / 1.055).powf(2.4)
            }
        };

        0.2126 * channel(color.r()) + 0.7152 * channel(color.g()) + 0.0722 * channel(color.b())
    }

    fn contrast(foreground: Color32, background: Color32) -> f32 {
        let (light, dark) = if luminance(foreground) > luminance(background) {
            (foreground, background)
        } else {
            (background, foreground)
        };

        (luminance(light) + 0.05) / (luminance(dark) + 0.05)
    }

    #[test]
    fn text_tokens_meet_wcag_aa_on_both_surfaces() {
        for palette in [Palette::DARK, Palette::LIGHT] {
            for background in [palette.bg, palette.surface] {
                for (name, foreground) in [
                    ("fg", palette.fg),
                    ("fg_muted", palette.fg_muted),
                    ("fg_subtle", palette.fg_subtle),
                    ("link", palette.link),
                    ("warning", palette.warning),
                    ("success", palette.success),
                    ("danger", palette.danger),
                ] {
                    let ratio = contrast(foreground, background);

                    assert!(
                        ratio >= 4.5,
                        "{name} no alcanza 4.5:1 sobre {background:?}: {ratio:.2}:1"
                    );
                }
            }

            let ratio = contrast(palette.on_accent, palette.accent);

            assert!(
                ratio >= 4.5,
                "on_accent no alcanza 4.5:1 sobre accent: {ratio:.2}:1"
            );

            for background in [palette.bg, palette.surface] {
                let selected = background.blend(palette.selection);
                let ratio = contrast(palette.fg, selected);

                assert!(
                    ratio >= 4.5,
                    "fg no alcanza 4.5:1 sobre la selección: {ratio:.2}:1"
                );
            }
        }
    }

    #[test]
    fn interaction_states_are_distinct_from_the_surface() {
        for palette in [Palette::DARK, Palette::LIGHT] {
            for (name, fill) in [
                ("surface_hover", palette.surface_hover),
                ("surface_active", palette.surface_active),
            ] {
                let ratio = contrast(fill, palette.surface);

                assert!(
                    ratio >= 1.25,
                    "{name} no se distingue de surface: {ratio:.2}:1"
                );
            }
        }
    }

    #[test]
    fn text_edit_background_meets_text_contrast() {
        for theme in [Theme::Dark, Theme::Light] {
            let palette = Palette::for_theme(theme);
            let visuals = visuals_for_theme(theme);
            let ratio = contrast(palette.fg, visuals.extreme_bg_color);

            assert!(
                ratio >= 4.5,
                "fg no alcanza 4.5:1 sobre el fondo de edición: {ratio:.2}:1"
            );
        }
    }

    #[test]
    fn window_border_meets_non_text_contrast() {
        for theme in [Theme::Dark, Theme::Light] {
            let palette = Palette::for_theme(theme);
            let visuals = visuals_for_theme(theme);
            let ratio = contrast(visuals.window_stroke.color, palette.bg);

            assert_eq!(visuals.window_stroke.color, palette.border_strong);
            assert!(
                ratio >= 3.0,
                "el borde de ventana no alcanza 3:1 sobre bg: {ratio:.2}:1"
            );
        }
    }

    #[test]
    fn focus_and_state_components_meet_wcag_non_text_contrast() {
        for palette in [Palette::DARK, Palette::LIGHT] {
            for background in [palette.bg, palette.surface] {
                for (name, foreground) in [
                    ("accent", palette.accent),
                    ("danger", palette.danger),
                    ("success", palette.success),
                    ("warning", palette.warning),
                ] {
                    let ratio = contrast(foreground, background);

                    assert!(
                        ratio >= 3.0,
                        "{name} no alcanza 3:1 como componente sobre {background:?}: {ratio:.2}:1"
                    );
                }
            }
        }
    }
}
