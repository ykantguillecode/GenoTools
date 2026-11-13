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

    // Clear and set only Inter as the proportional font family
    if let Some(family) = fonts.families.get_mut(&FontFamily::Proportional) {
        family.clear();
        family.extend([
            "Inter".to_owned(),
            "Inter-Bold".to_owned(),
            "Inter-Italic".to_owned(),
            "Inter-BoldItalic".to_owned(),
        ]);
    }

    // Keep system monospace (uses default egui monospace font)
    ctx.set_fonts(fonts);
}
