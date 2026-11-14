use eframe::egui::{self, FontData, FontDefinitions, FontFamily};
use std::sync::Arc;

pub fn setup(ctx: &egui::Context) {
    let mut fonts = FontDefinitions::default();

    fonts.font_data.insert(
        "Inter".to_owned(),
        Arc::new(FontData::from_static(include_bytes!(
            "../../assets/fonts/Inter-Regular.ttf"
        ))),
    );
    fonts.font_data.insert(
        "Inter-Bold".to_owned(),
        Arc::new(FontData::from_static(include_bytes!(
            "../../assets/fonts/Inter-Bold.ttf"
        ))),
    );
    fonts.font_data.insert(
        "Inter-Italic".to_owned(),
        Arc::new(FontData::from_static(include_bytes!(
            "../../assets/fonts/Inter-Italic.ttf"
        ))),
    );
    fonts.font_data.insert(
        "Inter-BoldItalic".to_owned(),
        Arc::new(FontData::from_static(include_bytes!(
            "../../assets/fonts/Inter-BoldItalic.ttf"
        ))),
    );

    // Clear and set only Inter as the proportional font family.
    if let Some(family) = fonts.families.get_mut(&FontFamily::Proportional) {
        family.clear();
        family.extend([
            "Inter".to_owned(),
            "Inter-Bold".to_owned(),
            "Inter-Italic".to_owned(),
            "Inter-BoldItalic".to_owned(),
        ]);
    }

    // Named families make the loaded weights selectable. egui does not
    // choose a weight from RichText::strong(), so emphasis uses these
    // families explicitly.
    fonts
        .families
        .insert(bold(), vec!["Inter-Bold".to_owned(), "Inter".to_owned()]);
    fonts.families.insert(
        italic(),
        vec!["Inter-Italic".to_owned(), "Inter".to_owned()],
    );
    fonts.families.insert(
        bold_italic(),
        vec![
            "Inter-BoldItalic".to_owned(),
            "Inter-Italic".to_owned(),
            "Inter-Bold".to_owned(),
            "Inter".to_owned(),
        ],
    );

    // Keep system monospace (uses default egui monospace font)
    ctx.set_fonts(fonts);
}

/// Bold Inter family for headings, buttons and emphasized labels.
pub fn bold() -> FontFamily {
    FontFamily::Name("Inter Bold".into())
}

/// Italic Inter family, with the regular weight as fallback.
pub fn italic() -> FontFamily {
    FontFamily::Name("Inter Italic".into())
}

/// Bold italic Inter family.
pub fn bold_italic() -> FontFamily {
    FontFamily::Name("Inter Bold Italic".into())
}
