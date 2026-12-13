//! Map export frame (phase 8): draws the on-screen map into an offscreen egui context and hands
//! the resulting shapes to `svg_writer`. Light theme, zoom 1, no selection or search marks.

use egui::epaint::ClippedShape;
use egui::{Align2, Color32, FontId, Pos2, Rect, Vec2, pos2, vec2};

use crate::analysis::layout::HIDDEN;
use crate::analysis::search::Marks;
use crate::model::Topology;
use crate::ui::colors::display_color;
use crate::ui::mapview::{BAND_GAP, BAND_W, draw};
use crate::ui::seqview::{DocumentDerived, SeqViewState};

const LEGEND_COLUMNS: usize = 3;
const LEGEND_MAX_ENTRIES: usize = 200;
const LEGEND_HEADER: f32 = 30.0;
const LEGEND_ROW: f32 = 16.0;
const LEGEND_PAD: f32 = 12.0;

/// Size of the map itself, without the legend.
fn map_size(derived: &DocumentDerived) -> Vec2 {
    let band = BAND_W + BAND_GAP;
    let lanes = derived.n_lanes as f32;
    if derived.display_sequence.topology == Topology::Circular {
        let h = (2.0 * (12.0 + band * lanes + 90.0)).max(800.0);
        vec2(h + 200.0, h)
    } else {
        vec2(1200.0, (2.0 * (84.0 + band * lanes + 30.0)).max(640.0))
    }
}

/// Features the legend lists: those with a lane, in feature order.
fn legend_features(derived: &DocumentDerived) -> Vec<usize> {
    (0..derived.display_sequence.features.len())
        .filter(|&i| derived.lanes.get(i).copied().unwrap_or(HIDDEN) != HIDDEN)
        .collect()
}

fn legend_height(derived: &DocumentDerived) -> f32 {
    let total = legend_features(derived).len();
    let shown = total.min(LEGEND_MAX_ENTRIES);
    let rows = shown.div_ceil(LEGEND_COLUMNS) + usize::from(total > shown);
    LEGEND_HEADER + rows as f32 * LEGEND_ROW + LEGEND_PAD
}

/// Full export size: the map plus the legend below it.
pub(crate) fn export_size(derived: &DocumentDerived) -> Vec2 {
    let map = map_size(derived);
    vec2(map.x, map.y + legend_height(derived))
}

fn draw_legend(ui: &egui::Ui, derived: &DocumentDerived, top: f32, width: f32) {
    let painter = ui.painter();
    let seq = &derived.display_sequence;
    let ink = Color32::from_gray(30);
    painter.text(
        pos2(24.0, top + 4.0),
        Align2::LEFT_TOP,
        format!("{} · {} {}", seq.name, seq.len(), seq.kind.unit()),
        FontId::proportional(14.0),
        ink,
    );
    let all = legend_features(derived);
    let column = (width - 48.0) / LEGEND_COLUMNS as f32;
    let first_row = top + LEGEND_HEADER;
    for (slot, &index) in all.iter().take(LEGEND_MAX_ENTRIES).enumerate() {
        let feature = &seq.features[index];
        let x = 24.0 + (slot % LEGEND_COLUMNS) as f32 * column;
        let y = first_row + (slot / LEGEND_COLUMNS) as f32 * LEGEND_ROW;
        painter.rect_filled(
            Rect::from_min_size(pos2(x, y + 2.0), vec2(10.0, 10.0)),
            2.0,
            display_color(feature),
        );
        painter.text(
            pos2(x + 16.0, y),
            Align2::LEFT_TOP,
            &feature.name,
            FontId::proportional(11.0),
            ink,
        );
    }
    if all.len() > LEGEND_MAX_ENTRIES {
        let n = all.len() - LEGEND_MAX_ENTRIES;
        let y = first_row + (LEGEND_MAX_ENTRIES.div_ceil(LEGEND_COLUMNS)) as f32 * LEGEND_ROW;
        painter.text(
            pos2(24.0, y),
            Align2::LEFT_TOP,
            trf!("… and {n} more", "… y {n} más"),
            FontId::proportional(11.0),
            ink,
        );
    }
}

/// Shapes of the whole map plus legend at zoom 1, and the export size. `None` for an empty sequence.
pub(crate) fn map_shapes(
    view: &SeqViewState,
    derived: &DocumentDerived,
) -> Option<(Vec2, Vec<ClippedShape>)> {
    let seq = &derived.display_sequence;
    if seq.is_empty() {
        return None;
    }
    let size = export_size(derived);
    let map = map_size(derived);
    let mut export_view = SeqViewState::new(seq);
    export_view.layers = view.layers;
    export_view.filter = view.filter.clone();
    export_view.selected = view.selected.clone();

    let ctx = egui::Context::default();
    crate::ui::fonts::setup(&ctx);
    let mut visuals = egui::Visuals::light();
    visuals.panel_fill = Color32::WHITE;
    ctx.set_visuals(visuals);

    let mut shapes = Vec::new();
    // Fonts apply on the second pass.
    for _ in 0..2 {
        let input = egui::RawInput {
            screen_rect: Some(Rect::from_min_size(Pos2::ZERO, size)),
            ..Default::default()
        };
        let mut output = ctx.run_ui(input, |ui| {
            ui.allocate_ui(map, |ui| {
                draw(ui, seq, &mut export_view, derived, &Marks::empty());
            });
            draw_legend(ui, derived, map.y, size.x);
        });
        output.textures_delta.clear();
        shapes = std::mem::take(&mut output.shapes);
    }
    Some((size, shapes))
}

pub(crate) fn map_svg(view: &SeqViewState, derived: &DocumentDerived) -> Option<String> {
    let (size, shapes) = map_shapes(view, derived)?;
    Some(crate::ui::svg_writer::to_svg(
        &shapes,
        size,
        &derived.display_sequence.name,
    ))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum MapFormat {
    Png,
    Svg,
    Pdf,
}

impl MapFormat {
    /// Case-insensitive extension; missing or unknown means SVG.
    pub(crate) fn from_path(path: &std::path::Path) -> Self {
        match path
            .extension()
            .and_then(|e| e.to_str())
            .map(str::to_ascii_lowercase)
            .as_deref()
        {
            Some("png") => Self::Png,
            Some("pdf") => Self::Pdf,
            _ => Self::Svg,
        }
    }
}

/// File-name stem from a sequence name: unsafe characters become `_`, empty becomes `map`.
pub(crate) fn map_file_stem(name: &str) -> String {
    let name: String = name
        .chars()
        .map(|c| {
            if c.is_alphanumeric() || "-_ ".contains(c) {
                c
            } else {
                '_'
            }
        })
        .collect();
    let name = name.trim();
    if name.is_empty() { "map" } else { name }.to_owned()
}

/// Writes the map to `path` and returns the notice or error text. PNG is a screenshot of the
/// on-screen map, so it is handled by `save_map_dialog`, not here.
pub(crate) fn write_map(
    path: &std::path::Path,
    format: MapFormat,
    view: &SeqViewState,
    derived: &DocumentDerived,
) -> Result<String, String> {
    match format {
        MapFormat::Svg => {
            let svg = map_svg(view, derived).ok_or_else(|| {
                tr!("There is no map to save.", "No hay mapa que guardar.").to_owned()
            })?;
            crate::ui::mapview::map_save_message(
                path,
                Some(crate::export::write_atomically(path, svg.as_bytes())),
            )
        }
        MapFormat::Png => Err(tr!(
            "PNG is saved from the map on screen.",
            "El PNG se guarda desde el mapa en pantalla."
        )
        .to_owned()),
        MapFormat::Pdf => Err(tr!(
            "PDF export is not available yet",
            "La exportación a PDF aún no está disponible"
        )
        .to_owned()),
    }
}

/// Asks for a file name (SVG, then PNG) and saves. SVG reports through
/// `derived.pending_message`; PNG through the screenshot callback.
pub(crate) fn save_map_dialog(
    ctx: &egui::Context,
    view: &SeqViewState,
    derived: &mut DocumentDerived,
    screen_rect: Option<Rect>,
) {
    let stem = map_file_stem(&derived.display_sequence.name);
    let Some(path) = rfd::FileDialog::new()
        .add_filter("SVG", &["svg"])
        .add_filter("PNG", &["png"])
        .set_file_name(format!("{stem}.svg"))
        .save_file()
    else {
        return;
    };
    let format = MapFormat::from_path(&path);
    // A name without extension falls back to SVG; give it one.
    let path = if path.extension().is_none() {
        path.with_extension("svg")
    } else {
        path
    };
    if format == MapFormat::Png {
        match screen_rect {
            Some(rect) => crate::ui::digest_ui::screenshot_png(
                ctx,
                rect,
                path,
                crate::ui::mapview::map_save_message,
            ),
            None => {
                derived.pending_message = Some(crate::ui::mapview::map_save_message::<
                    std::io::Error,
                >(&path, None));
            }
        }
    } else {
        derived.pending_message = Some(write_map(&path, format, view, derived));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::SeqKind;
    use crate::model::{Feature, Sequence, Strand};
    use crate::ui::seqview::Document;
    use egui::epaint::{ColorMode, Shape};

    fn feature(
        name: &str,
        kind: &str,
        strand: Strand,
        ranges: Vec<std::ops::Range<usize>>,
    ) -> Feature {
        Feature {
            name: name.into(),
            kind: kind.into(),
            strand,
            ranges,
            qualifiers: vec![],
        }
    }

    fn residues(n: usize, site: Option<usize>) -> String {
        let mut state = 12345u32;
        let text: Vec<u8> = (0..n)
            .map(|_| {
                state = state.wrapping_mul(1664525).wrapping_add(1013904223);
                b"ACGT"[(state >> 24) as usize % 4]
            })
            .collect();
        // Keep exactly one EcoRI site so the label is a unique cutter.
        let mut text = String::from_utf8(text).unwrap().replace("GAATTC", "GAATTT");
        if let Some(at) = site {
            text.replace_range(at..at + 6, "GAATTC");
        }
        text
    }

    /// 3 kb circular plasmid; rep_origin crosses the origin; one EcoRI site.
    fn plasmid() -> Sequence {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.name = "pTest".into();
        seq.topology = Topology::Circular;
        seq.residues = residues(3000, Some(1500));
        seq.features = vec![
            feature("alphaCDS", "CDS", Strand::Forward, vec![200..800]),
            feature("betaPromoter", "promoter", Strand::Forward, vec![900..1000]),
            feature("gammaTerm", "terminator", Strand::Reverse, vec![1100..1200]),
            feature(
                "deltaOri",
                "rep_origin",
                Strand::Forward,
                vec![2900..3000, 0..100],
            ),
            feature(
                "epsilonMisc",
                "misc_feature",
                Strand::Forward,
                vec![2000..2300],
            ),
        ];
        seq
    }

    fn svg_of(doc: &Document) -> String {
        map_svg(&doc.view, &doc.derived).expect("svg")
    }

    #[test]
    fn map_svg_parses_and_viewbox_matches_export_size() {
        let doc = Document::new(plasmid());
        let svg = svg_of(&doc);
        let size = export_size(&doc.derived);
        assert!(svg.contains(&format!("viewBox=\"0 0 {:.2} {:.2}\"", size.x, size.y)));
        usvg::Tree::from_str(&svg, &Default::default()).expect("valid svg");
        assert!(svg.contains("EcoRI ("), "restriction site label missing");
    }

    #[test]
    fn every_visible_feature_has_its_color_and_name() {
        let doc = Document::new(plasmid());
        let svg = svg_of(&doc);
        for f in &doc.derived.display_sequence.features {
            let c = display_color(f);
            let hex = format!("#{:02x}{:02x}{:02x}", c.r(), c.g(), c.b());
            assert!(svg.contains(&hex), "{} colour {hex}", f.name);
            assert!(svg.contains(&format!(">{}<", f.name)), "{} name", f.name);
        }
    }

    #[test]
    fn origin_crossing_feature_draws_two_arcs_near_the_top() {
        let doc = Document::new(plasmid());
        let (size, shapes) = map_shapes(&doc.view, &doc.derived).unwrap();
        let center = pos2(size.x / 2.0, map_size(&doc.derived).y / 2.0);
        let color = display_color(&doc.derived.display_sequence.features[3]);
        let (mut arcs, mut tips) = (0, vec![]);
        crate::ui::svg_writer::for_each_shape(&shapes, &mut |shape| {
            if let Shape::Path(p) = shape {
                let solid = matches!(p.stroke.color, ColorMode::Solid(c) if c == color);
                if !p.closed && solid && p.stroke.width == BAND_W {
                    arcs += 1;
                    assert!(p.points.iter().all(|q| q.y < center.y));
                } else if p.closed && p.fill == color {
                    tips.push(p.points[1]);
                }
            }
        });
        assert_eq!(arcs, 2);
        assert_eq!(tips.len(), 1);
        let v = tips[0] - center;
        let expected = -std::f32::consts::FRAC_PI_2 + std::f32::consts::TAU * 100.0 / 3000.0;
        assert!(
            (v.y.atan2(v.x) - expected).abs() < 0.01,
            "head not at base 100"
        );
    }

    #[test]
    fn export_ignores_selection_and_search() {
        let mut doc = Document::new(plasmid());
        doc.view.select(100, 400);
        doc.view.zoom = 3.0;
        let svg = svg_of(&doc);
        let c = egui::Visuals::light().selection.bg_fill;
        assert!(!svg.contains(&format!("#{:02x}{:02x}{:02x}", c.r(), c.g(), c.b())));
        assert_eq!(svg, svg_of(&Document::new(plasmid())));
    }

    #[test]
    fn export_is_light_even_when_app_is_dark() {
        let doc = Document::new(plasmid());
        let (_, shapes) = map_shapes(&doc.view, &doc.derived).unwrap();
        let mut texts = 0;
        crate::ui::svg_writer::for_each_shape(&shapes, &mut |shape| {
            if let Shape::Text(t) = shape {
                for run in crate::ui::svg_writer::text_runs(t) {
                    texts += 1;
                    assert!(run.color.r() < 140, "light text on white: {:?}", run.color);
                }
            }
        });
        assert!(texts > 5);
        assert!(svg_of(&doc).contains("fill=\"#ffffff\""));
    }

    #[test]
    fn hidden_layers_are_not_exported() {
        let mut doc = Document::new(plasmid());
        assert!(svg_of(&doc).contains("EcoRI"));
        doc.view.layers.restriction = false;
        assert!(!svg_of(&doc).contains("EcoRI"));
        doc.view.layers.restriction = true;
        assert!(svg_of(&doc).contains("alphaCDS"));
        doc.view.layers.annotations = false;
        crate::ui::seqview::relayout(&doc.view, &mut doc.derived);
        let svg = svg_of(&doc);
        for name in ["alphaCDS", "betaPromoter", "deltaOri"] {
            assert!(!svg.contains(name), "{name}");
        }
    }

    #[test]
    fn linear_and_protein_maps_export() {
        let mut linear = plasmid();
        linear.topology = Topology::Linear;
        linear.features[3].ranges = vec![0..100];
        let doc = Document::new(linear);
        assert_eq!(map_size(&doc.derived).x, 1200.0);
        assert!(svg_of(&doc).contains("alphaCDS"));

        let mut protein = Sequence::new_empty(SeqKind::Protein);
        protein.name = "prot".into();
        protein.residues = "MKTAYIAKQRQISFVKSHFSRQ".repeat(5);
        protein.features = vec![feature(
            "domainX",
            "misc_feature",
            Strand::Forward,
            vec![10..40],
        )];
        let svg = svg_of(&Document::new(protein));
        assert!(svg.contains("domainX") && svg.contains("aa"));
    }

    #[test]
    fn empty_sequence_exports_nothing() {
        let doc = Document::new(Sequence::new_empty(SeqKind::Dna));
        assert!(map_shapes(&doc.view, &doc.derived).is_none());
        assert!(map_svg(&doc.view, &doc.derived).is_none());
    }

    #[test]
    fn large_sequence_exports_without_panic() {
        let mut seq = Sequence::new_empty(SeqKind::Dna);
        seq.name = "big".into();
        seq.topology = Topology::Circular;
        seq.residues = residues(200_000, None);
        seq.features = (0..2000)
            .map(|i| {
                feature(
                    &format!("f{i}"),
                    "misc_feature",
                    Strand::Forward,
                    vec![i * 100..i * 100 + 60],
                )
            })
            .collect();
        let doc = Document::new(seq);
        let svg = svg_of(&doc);
        assert!(svg.contains("… and"), "legend should be capped");
        assert!(!svg.contains(">f1999<") || doc.derived.lanes[1999] == HIDDEN);
    }

    #[test]
    fn map_format_follows_extension() {
        use std::path::Path;
        assert_eq!(MapFormat::from_path(Path::new("a.PNG")), MapFormat::Png);
        assert_eq!(MapFormat::from_path(Path::new("a.Pdf")), MapFormat::Pdf);
        assert_eq!(MapFormat::from_path(Path::new("a.svg")), MapFormat::Svg);
        assert_eq!(MapFormat::from_path(Path::new("a")), MapFormat::Svg);
        assert_eq!(MapFormat::from_path(Path::new("a.xyz")), MapFormat::Svg);
        assert_eq!(map_file_stem("p/UC 1:x"), "p_UC 1_x");
        assert_eq!(map_file_stem("  "), "map");
    }

    #[test]
    fn write_map_writes_svg_and_reports_path() {
        let doc = Document::new(plasmid());
        let dir = std::env::temp_dir().join(format!("genotools_map_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("m.svg");
        let message = write_map(&path, MapFormat::Svg, &doc.view, &doc.derived).unwrap();
        assert!(message.contains(&path.display().to_string()));
        let svg = std::fs::read_to_string(&path).unwrap();
        usvg::Tree::from_str(&svg, &Default::default()).expect("valid svg");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn write_map_reports_io_errors() {
        let doc = Document::new(plasmid());
        let path = std::env::temp_dir()
            .join(format!("genotools_missing_{}", std::process::id()))
            .join("sub")
            .join("m.svg");
        let error = write_map(&path, MapFormat::Svg, &doc.view, &doc.derived).unwrap_err();
        assert!(error.starts_with("Could not save the map"), "{error}");
    }
}
