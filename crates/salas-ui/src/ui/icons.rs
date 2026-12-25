use eframe::egui::{self, ImageSource};

pub fn new() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/new.svg")
}
pub fn open() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/open.svg")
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
pub fn save() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/save.svg")
}
pub fn undo() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/undo.svg")
}
pub fn redo() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/redo.svg")
}
pub fn search() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/search.svg")
}
pub fn settings() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/settings.svg")
}
pub fn enzymes() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/enzymes.svg")
}
pub fn pcr() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/pcr.svg")
}
pub fn primer() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/primer.svg")
}
pub fn align() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/align.svg")
}
pub fn assembly() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/assembly.svg")
}
pub fn sequencing() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/sequencing.svg")
}
pub fn grip() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/grip.svg")
}
pub fn close() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/close.svg")
}
pub fn more() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/more.svg")
}
pub fn features() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/features.svg")
}
pub fn orf() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/orf.svg")
}
pub fn zoom_in() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/zoom_in.svg")
}
pub fn zoom_out() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/zoom_out.svg")
}
pub fn zoom_reset() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/zoom_reset.svg")
}

pub fn refresh() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/refresh.svg")
}
pub fn arrow_up() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/arrow_up.svg")
}
pub fn folder() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/folder.svg")
}
pub fn folder_open() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/folder_open.svg")
}
pub fn file() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/file.svg")
}
pub fn chevron_right() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/chevron_right.svg")
}
pub fn chevron_down() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/chevron_down.svg")
}
pub fn plus() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/plus.svg")
}
pub fn trash() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/trash.svg")
}
pub fn filter() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/filter.svg")
}
pub fn copy() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/copy.svg")
}
pub fn arrow_down() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/arrow_down.svg")
}
pub fn appearance() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/appearance.svg")
}
pub fn check() -> ImageSource<'static> {
    egui::include_image!("../../assets/icons/check.svg")
}

/// Logo a color de la aplicación (no se tiñe con el tema).
pub fn logo() -> ImageSource<'static> {
    egui::include_image!("../../../../assets/logo/salas.svg")
}

#[cfg(test)]
mod tests {
    #[test]
    fn new_icons_parse() {
        for n in "refresh arrow_up folder folder_open file chevron_right chevron_down plus trash filter copy arrow_down appearance check".split(' ') {
            let path = format!("{}/assets/icons/{n}.svg", env!("CARGO_MANIFEST_DIR"));
            let svg = std::fs::read_to_string(&path).unwrap();
            usvg::Tree::from_str(&svg, &usvg::Options::default()).unwrap_or_else(|e| panic!("{n}: {e}"));
        }
    }
}
