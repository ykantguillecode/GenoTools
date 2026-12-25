#![cfg_attr(all(windows, not(debug_assertions)), windows_subsystem = "windows")]

fn app_icon() -> eframe::egui::IconData {
    let img = image::load_from_memory(include_bytes!("../../../assets/logo/salas-256.png"))
        .expect("el logo embebido es un PNG válido")
        .into_rgba8();
    let (width, height) = img.dimensions();
    eframe::egui::IconData {
        rgba: img.into_raw(),
        width,
        height,
    }
}

fn main() -> eframe::Result {
    salas_ui::run(app_icon())
}

#[cfg(test)]
mod tests {
    #[test]
    fn app_icon_is_256_rgba() {
        let icon = super::app_icon();
        assert_eq!((icon.width, icon.height), (256, 256));
        assert_eq!(icon.rgba.len(), 256 * 256 * 4);
    }
}
