//! Pure converter from epaint shapes to SVG text (map export, phase 8).
//!
//! shortcut: clip rects are ignored (the export frame draws everything inside its own rect),
//! and Mesh/Bezier/Ellipse/Band/Callback shapes are skipped; extend when a drawing needs them.

use egui::epaint::{ClippedShape, ColorMode, Shape, TextShape};
use egui::{Color32, FontFamily, Pos2, Vec2};
use std::fmt::Write;

/// One row of text, positioned by its first glyph's baseline (unrotated; rotate about `pivot`).
#[derive(Clone, Debug)]
pub(crate) struct TextRun {
    pub text: String,
    pub x: f32,
    pub y: f32,
    pub width: f32,
    pub size: f32,
    pub mono: bool,
    pub color: Color32,
    pub angle: f32,
    pub pivot: Pos2,
}

pub(crate) fn text_runs(shape: &TextShape) -> Vec<TextRun> {
    let galley = &shape.galley;
    let mut runs = Vec::new();
    for placed in &galley.rows {
        let glyphs = &placed.row.glyphs;
        let (Some(first), Some(last)) = (glyphs.first(), glyphs.last()) else {
            continue;
        };
        let text: String = glyphs.iter().map(|g| g.chr).collect();
        if text.is_empty() {
            continue;
        }
        // shortcut: Glyph.section_index is private, so a row takes the first section's format
        // (the map only lays out single-format text); read it per glyph if rich text is exported.
        let format = galley.job.sections.first().map(|s| &s.format);
        let size = format.map_or(12.0, |f| f.font_id.size);
        let mono = format.is_some_and(|f| f.font_id.family == FontFamily::Monospace);
        let mut color = match (shape.override_text_color, format) {
            (Some(c), _) => c,
            (None, Some(f)) if f.color != Color32::PLACEHOLDER => f.color,
            _ => shape.fallback_color,
        };
        if shape.opacity_factor < 1.0 {
            color = color.gamma_multiply(shape.opacity_factor);
        }
        runs.push(TextRun {
            text,
            x: shape.pos.x + placed.pos.x + first.pos.x,
            y: shape.pos.y + placed.pos.y + first.pos.y,
            width: (last.pos.x + last.advance_width - first.pos.x).max(0.0),
            size,
            mono,
            color,
            angle: shape.angle,
            pivot: shape.pos,
        });
    }
    runs
}

pub(crate) fn for_each_shape(shapes: &[ClippedShape], f: &mut impl FnMut(&Shape)) {
    fn walk(shape: &Shape, f: &mut impl FnMut(&Shape)) {
        match shape {
            Shape::Vec(inner) => inner.iter().for_each(|s| walk(s, f)),
            other => f(other),
        }
    }
    shapes.iter().for_each(|s| walk(&s.shape, f));
}

pub(crate) fn xml_escape(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for c in text.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            c if (c as u32) < 0x20 && !matches!(c, '\t' | '\n' | '\r') => {}
            c => out.push(c),
        }
    }
    out
}

/// Finite floats only: NaN and infinities are written as 0.
pub(crate) fn n(v: f32) -> String {
    format!("{:.2}", if v.is_finite() { v } else { 0.0 })
}

/// ` {name}="#rrggbb"` plus ` {name}-opacity` when translucent; `none` when invisible.
pub(crate) fn paint(name: &str, color: Color32) -> String {
    let [r, g, b, a] = color.to_srgba_unmultiplied();
    if a == 0 {
        return format!(" {name}=\"none\"");
    }
    let mut s = format!(" {name}=\"#{r:02x}{g:02x}{b:02x}\"");
    if a < 255 {
        let _ = write!(s, " {name}-opacity=\"{:.3}\"", f32::from(a) / 255.0);
    }
    s
}

fn stroke_attrs(width: f32, color: Color32) -> String {
    if width > 0.0 && color.a() > 0 {
        format!("{} stroke-width=\"{}\"", paint("stroke", color), n(width))
    } else {
        String::new()
    }
}

fn points(pts: &[Pos2]) -> String {
    pts.iter()
        .map(|p| format!("{},{}", n(p.x), n(p.y)))
        .collect::<Vec<_>>()
        .join(" ")
}

pub(crate) fn to_svg(shapes: &[ClippedShape], size: Vec2, title: &str) -> String {
    let (w, h) = (n(size.x), n(size.y));
    let mut out = String::new();
    let _ = writeln!(out, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>");
    let _ = writeln!(
        out,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\">"
    );
    let _ = writeln!(out, "<title>{}</title>", xml_escape(title));
    let _ = writeln!(
        out,
        "<rect x=\"0\" y=\"0\" width=\"{w}\" height=\"{h}\" fill=\"#ffffff\"/>"
    );
    for_each_shape(shapes, &mut |shape| match shape {
        Shape::Path(p) if p.points.len() >= 2 => {
            let stroke = match p.stroke.color {
                ColorMode::Solid(c) => stroke_attrs(p.stroke.width, c),
                ColorMode::UV(_) => String::new(),
            };
            if p.closed {
                let _ = writeln!(
                    out,
                    "<polygon points=\"{}\"{}{}/>",
                    points(&p.points),
                    paint("fill", p.fill),
                    stroke
                );
            } else {
                let _ = writeln!(
                    out,
                    "<polyline points=\"{}\" fill=\"none\"{}/>",
                    points(&p.points),
                    stroke
                );
            }
        }
        Shape::LineSegment {
            points: [a, b],
            stroke,
        } => {
            let _ = writeln!(
                out,
                "<line x1=\"{}\" y1=\"{}\" x2=\"{}\" y2=\"{}\"{}/>",
                n(a.x),
                n(a.y),
                n(b.x),
                n(b.y),
                stroke_attrs(stroke.width, stroke.color)
            );
        }
        Shape::Circle(c) => {
            let _ = writeln!(
                out,
                "<circle cx=\"{}\" cy=\"{}\" r=\"{}\"{}{}/>",
                n(c.center.x),
                n(c.center.y),
                n(c.radius),
                paint("fill", c.fill),
                stroke_attrs(c.stroke.width, c.stroke.color)
            );
        }
        Shape::Rect(r) => {
            let _ = writeln!(
                out,
                "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" rx=\"{}\"{}{}/>",
                n(r.rect.min.x),
                n(r.rect.min.y),
                n(r.rect.width()),
                n(r.rect.height()),
                r.corner_radius.nw,
                paint("fill", r.fill),
                stroke_attrs(r.stroke.width, r.stroke.color)
            );
        }
        Shape::Text(t) => {
            for run in text_runs(t) {
                let family = if run.mono { "monospace" } else { "sans-serif" };
                let rotate = if run.angle != 0.0 && run.angle.is_finite() {
                    format!(
                        " transform=\"rotate({} {} {})\"",
                        n(run.angle.to_degrees()),
                        n(run.pivot.x),
                        n(run.pivot.y)
                    )
                } else {
                    String::new()
                };
                let _ = writeln!(
                    out,
                    "<text x=\"{}\" y=\"{}\" font-size=\"{}\" font-family=\"{family}\" textLength=\"{}\" xml:space=\"preserve\"{}{}>{}</text>",
                    n(run.x),
                    n(run.y),
                    n(run.size),
                    n(run.width),
                    paint("fill", run.color),
                    rotate,
                    xml_escape(&run.text)
                );
            }
        }
        // shortcut: Mesh/Bezier/Ellipse/Band/Callback/Noop are not drawn by the map; skipped silently.
        _ => {}
    });
    out.push_str("</svg>\n");
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::epaint::{CircleShape, PathShape, PathStroke, RectShape};
    use egui::{CornerRadius, Rect, Stroke, StrokeKind, pos2, vec2};

    fn clip(shape: Shape) -> ClippedShape {
        ClippedShape::new(Rect::EVERYTHING, shape)
    }

    /// Text shapes laid out with the app fonts (needs two passes: fonts apply on the next one).
    fn text_shapes(text: &str, angle: f32) -> Vec<ClippedShape> {
        let ctx = egui::Context::default();
        crate::ui::fonts::setup(&ctx);
        let mut shapes = Vec::new();
        for _ in 0..2 {
            shapes.clear();
            let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
                let galley = ui.painter().layout_no_wrap(
                    text.to_owned(),
                    egui::FontId::proportional(12.0),
                    Color32::from_rgb(1, 2, 3),
                );
                let mut t = TextShape::new(pos2(50.0, 40.0), galley, Color32::BLACK);
                t.angle = angle;
                shapes.push(clip(Shape::Text(t)));
            });
            out.textures_delta.clear();
        }
        shapes
    }

    fn sample() -> Vec<ClippedShape> {
        vec![
            clip(Shape::Path(PathShape::line(
                vec![pos2(0.0, 0.0), pos2(10.0, 5.5), pos2(20.0, 0.0)],
                Stroke::new(2.0, Color32::from_rgb(255, 0, 0)),
            ))),
            clip(Shape::Path(PathShape::convex_polygon(
                vec![pos2(0.0, 0.0), pos2(4.0, 0.0), pos2(2.0, 3.0)],
                Color32::from_rgb(0, 128, 255),
                PathStroke::NONE,
            ))),
            clip(Shape::line_segment(
                [pos2(1.0, 2.0), pos2(3.0, 4.0)],
                Stroke::new(1.0, Color32::BLACK),
            )),
            clip(Shape::circle_filled(
                pos2(5.0, 5.0),
                3.0,
                Color32::from_rgb(0, 255, 0),
            )),
            clip(Shape::Rect(RectShape::new(
                Rect::from_min_size(pos2(1.0, 1.0), vec2(8.0, 6.0)),
                CornerRadius::same(2),
                Color32::WHITE,
                Stroke::new(1.0, Color32::BLACK),
                StrokeKind::Inside,
            ))),
        ]
    }

    #[test]
    fn path_line_circle_rect_map_to_svg_elements() {
        let svg = to_svg(&sample(), vec2(100.0, 50.0), "t");
        assert!(svg.contains("viewBox=\"0 0 100.00 50.00\""));
        assert!(svg.contains("<polyline points=\"0.00,0.00 10.00,5.50 20.00,0.00\" fill=\"none\" stroke=\"#ff0000\" stroke-width=\"2.00\"/>"));
        assert!(svg.contains("<polygon points="));
        assert!(svg.contains("<line x1=\"1.00\" y1=\"2.00\" x2=\"3.00\" y2=\"4.00\""));
        assert!(svg.contains("<circle cx=\"5.00\" cy=\"5.00\" r=\"3.00\" fill=\"#00ff00\"/>"));
        assert!(
            svg.contains("<rect x=\"1.00\" y=\"1.00\" width=\"8.00\" height=\"6.00\" rx=\"2\"")
        );
    }

    #[test]
    fn colors_are_hex_with_opacity() {
        let half = Color32::from_rgba_unmultiplied(16, 32, 48, 128);
        let svg = to_svg(
            &[clip(Shape::circle_filled(pos2(1.0, 1.0), 1.0, half))],
            vec2(5.0, 5.0),
            "",
        );
        assert!(
            svg.contains("fill=\"#102030\" fill-opacity=\"0.502\""),
            "{svg}"
        );
        let solid = to_svg(&sample(), vec2(5.0, 5.0), "");
        assert!(!solid.contains("fill-opacity"));
        assert!(paint("fill", Color32::TRANSPARENT).contains("none"));
    }

    #[test]
    fn rotated_text_keeps_string_baseline_and_rotate() {
        let shapes = text_shapes("Hello", std::f32::consts::FRAC_PI_2);
        let mut runs = Vec::new();
        for_each_shape(&shapes, &mut |s| {
            if let Shape::Text(t) = s {
                runs.extend(text_runs(t));
            }
        });
        assert_eq!(runs.len(), 1);
        let run = &runs[0];
        assert_eq!(run.text, "Hello");
        assert_eq!(run.size, 12.0);
        assert!(run.width > 10.0 && run.y > 40.0 && run.x >= 50.0, "{run:?}");
        assert_eq!(run.color, Color32::from_rgb(1, 2, 3));
        let svg = to_svg(&shapes, vec2(100.0, 100.0), "");
        assert!(svg.contains(">Hello</text>"));
        assert!(svg.contains("rotate(90.00 50.00 40.00)"), "{svg}");
        assert!(svg.contains("fill=\"#010203\""));
    }

    #[test]
    fn names_with_markup_are_escaped() {
        let raw = "A&B <x> \"q\" 'p'\u{1}";
        let esc = xml_escape(raw);
        assert_eq!(esc, "A&amp;B &lt;x&gt; &quot;q&quot; &apos;p&apos;");
        let svg = to_svg(&text_shapes(raw, 0.0), vec2(100.0, 100.0), raw);
        assert!(svg.contains(&format!("<title>{esc}</title>")));
        assert!(svg.contains(&format!(">{esc}</text>")));
        assert!(!svg.contains("<x>"));
    }

    #[test]
    fn output_parses_with_usvg() {
        let mut shapes = sample();
        shapes.extend(text_shapes("A&B <x> \"q\" 'p'", 0.3));
        let svg = to_svg(&shapes, vec2(100.0, 50.0), "A&B <x>");
        let tree = usvg::Tree::from_str(&svg, &usvg::Options::default()).expect("valid svg");
        assert_eq!(tree.size().width(), 100.0);
        assert_eq!(tree.size().height(), 50.0);
    }

    #[test]
    fn output_is_deterministic() {
        let mut shapes = sample();
        shapes.extend(text_shapes("Same", 0.0));
        let a = to_svg(&shapes, vec2(100.0, 50.0), "t");
        assert_eq!(a, to_svg(&shapes, vec2(100.0, 50.0), "t"));
        assert!(
            !a.contains("NaN") && to_svg(&[], vec2(f32::NAN, 1.0), "").contains("width=\"0.00\"")
        );
    }

    #[test]
    fn unsupported_shapes_are_skipped() {
        let shapes = vec![
            clip(Shape::Noop),
            clip(Shape::mesh(egui::epaint::Mesh::default())),
            clip(Shape::Vec(vec![Shape::circle_filled(
                pos2(1.0, 1.0),
                1.0,
                Color32::RED,
            )])),
            clip(Shape::Circle(CircleShape::filled(
                pos2(f32::NAN, 0.0),
                1.0,
                Color32::RED,
            ))),
        ];
        let svg = to_svg(&shapes, vec2(10.0, 10.0), "");
        assert_eq!(svg.matches("<circle").count(), 2);
        assert!(!svg.contains("<path") && !svg.contains("<image"));
    }
}
