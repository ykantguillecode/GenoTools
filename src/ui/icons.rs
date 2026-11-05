use eframe::egui::{self, ImageSource};

pub fn new() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/new.svg")
}
pub fn open() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/open.svg")
}
pub fn import() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/import.svg")
}
pub fn dna() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/dna.svg")
}
pub fn rna() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/rna.svg")
}
pub fn protein() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/protein.svg")
}
