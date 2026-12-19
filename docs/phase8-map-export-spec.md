# Phase 8 spec: map export to SVG (+ PDF last, cuttable)

Architect's plan (Opus). Tasks T54-T58 (+ T59 go/no-go). Each ends with `nice cargo test -j2 --
--test-threads=2` green except the 9 known wgpu snapshot failures. Builds `-j2`; `rustfmt --edition 2024
<file>` only on touched files. All visible text via `tr!`/`trf!`. Do not regenerate snapshots.

## Decisions, backed by the code

**Approach B: convert egui's own shapes. Not A (display list), not C (separate layout).** This overrides the
roadmap's `MapLayout` split. Evidence in `src/ui/mapview.rs`:
- Drawing is direct painter calls with no display list. `show_linear` and `show_circular` mix about 60
  painter calls with input handling (zoom, pan, pointer, tooltips); label hit-rects come out of the same loops.
- Option A does not remove the egui dependency: layout decisions (label fit, `widest_label`, enzyme row
  packing, circular label spread) call `painter.layout_no_wrap` to measure text. It would also touch
  `draw_insertion` / `draw_codon_letters` shared with `sequence_viewer.rs`, and "snapshot-clean" cannot be
  checked here (9 wgpu snapshots already fail).
- Option C would duplicate ~900 lines that would drift apart.
- Option B reuses what the map already emits: `Path` (open stroked arcs/polylines, closed filled
  arrowheads), `LineSegment`, `Circle`, `Rect`, `Text` (with `angle`), `Vec` (epaint 0.37 types).
- Text survives as real text: each `Glyph.pos` is a baseline position; the string comes from the row glyph
  chars, the size from `job.sections[g.section_index].format.font_id.size`, rotation from `TextShape.angle`
  about `TextShape.pos`.
- How B runs: a fresh `egui::Context` with `fonts::setup`, light visuals and `RawInput { screen_rect:
  Some(Rect::from_min_size(ZERO, size)) }`. Call `run_ui` twice (`set_fonts` takes effect on the next
  pass) and keep the second `FullOutput.shapes`.

**Fidelity vs screen:** geometry, lane layout, label placement and colours match the screen, drawn at export
size and always in the light theme (`palette(ui)` keys on `visuals.dark_mode`; set `panel_fill = WHITE` so
linear-map label backgrounds come out white). NOT exported: selection, search marks, drag preview, hover
tooltips, zoom track, common-feature matches. Text is `<text>` with `font-family="sans-serif"` (or
`monospace`), no embedded font; `textLength` pinned to Inter's measured width so layout holds in any font.
Circular feature bodies are 14-px stroked polylines (0.03 rad steps) as on screen, not true SVG arcs. No
per-feature `<g>` (shapes carry no feature identity).

**Scope:** the whole map at zoom 1, ignoring current pan/zoom: circular map for circular molecules, linear
map for linear molecules and proteins. Includes ticks, features with in-band labels, insertion marks,
restriction sites (filter + picked enzymes through `site_visible`), title and length. Hidden layers respected
by construction (`derived.lanes` holds `HIDDEN`; `view.layers` and `filter` are copied). Primers appear only
as `primer_bind` features (mapview does not draw `data.primers`; say so). A legend is always appended below:
header `"{name} · {n} {unit}"`, then 3 columns of colour swatch + name for every feature with `lane !=
HIDDEN`, capped at 200 rows then `trf!("… and {n} more","… y {n} más")`. No options dialog: layers are what
the Display panel shows, theme always light, legend always on. PNG export keeps the screenshot path.
Deferred: sequence/alignment/gel/trace figures, EMF, CMYK, embedded fonts.

**PDF last (T59), SUPERSEDED by `docs/phase8-pdf-spec.md` (svg2pdf from the same SVG; the text below is the discarded plan).** A second converter over the same shapes (~250 lines, no new dependency):
base-14 Helvetica/Courier with WinAnsiEncoding (non-Latin-1 chars become `?`), alpha flattened onto white.
Modest value (browsers/Inkscape print SVG to PDF well). Ship only if T54-T58 land cleanly; otherwise defer and
document "open the SVG and print to PDF". Helvetica AFM widths must be copied from the published Adobe Core14
AFM, never written from memory (and check its licence terms before bundling numbers; widths are facts).

**XML validation in tests:** dev-dependency `usvg = "=0.45.1"` (planner says it is already in `Cargo.lock`
via `egui_extras/svg`; VERIFY that `cargo tree` shows it and that adding it as a dev-dependency does not
compile anything new or change Cargo.lock beyond one line; if it does, fall back to a small in-test XML
well-formedness checker instead). `usvg::Tree::from_str(&svg, &Default::default())`.

**Bug found (fix in T54):** a wrapping feature is stored `[a..n, 0..b]` (`Feature::crosses_origin`). The
arrowhead tests use `range.end == feature.end()` (= n) and `range.start == feature.start()` (= 0), so a
forward origin-spanning feature gets its head at the origin, not at `b`, and a reverse one at 0, not at `a`.
Same bug at `mapview.rs` ~659, 669, 1293, 1295 and `sequence_viewer.rs` ~307, 309.

## Types and signatures
- `model/sequence.rs`, `impl Feature`: `pub fn head(&self, len: usize) -> Option<usize>` — boundary the arrow
  head points at: max end (forward) or min start (reverse); for an origin-crossing feature only the pieces
  after (forward) / before (reverse) the wrap count; None when ranges are empty. Callers compare
  `Some(range.end) == feature.head(n)` (forward) and `Some(range.start) == ...` (reverse).
- `ui/mapview.rs`: extract `pub(crate) fn draw(ui, seq, view, derived, marks)` (the circular-or-linear choice
  near l.95-99); `show` calls it.
- New `ui/svg_writer.rs` (pure converter): `pub(crate) struct TextRun { text, x, y /*baseline*/, width, size,
  mono, color: Color32, angle, pivot: Pos2 }`; `text_runs(&TextShape) -> Vec<TextRun>` (one per non-empty
  row; colour = override_text_color, else section colour, else fallback if PLACEHOLDER; times
  opacity_factor); `for_each_shape(&[ClippedShape], &mut impl FnMut(&Shape))` (recurses into `Shape::Vec`);
  `to_svg(shapes, size: Vec2, title: &str) -> String`: `<?xml version="1.0" encoding="UTF-8"?>`, `<svg
  xmlns=... width height viewBox="0 0 W H">`, `<title>`, white `<rect>` background, shapes in original order,
  `</svg>`; floats `{:.2}`; colours `#rrggbb` + `fill-opacity`/`stroke-opacity` when alpha < 255; open path ->
  `<polyline fill="none">`, closed -> `<polygon>`, `LineSegment` -> `<line>`, `Circle` -> `<circle>`, `Rect`
  -> `<rect rx>`; text -> `<text x y font-size font-family textLength [transform="rotate(deg px py)"]>`;
  Mesh/Bezier/Ellipse/Band/Callback skipped with a `shortcut:` comment. `fn xml_escape(&str) -> String`
  escapes `& < > " '` and drops control chars below 0x20 except tab/newline/CR.
- New `ui/map_export.rs`: `MapFormat { Png, Svg, Pdf }` with `from_path` (case-insensitive extension; missing
  or unknown = Svg); `export_size(derived) -> Vec2` (bands `BAND_W + BAND_GAP = 17`; circular: `H = max(800,
  2*(12 + 17*n_lanes + 90))`, `W = H + 200`; linear: `W = 1200`, `H = max(640, 2*(84 + 17*n_lanes + 30))`;
  legend height added); `map_shapes(view, derived) -> Option<(Vec2, Vec<ClippedShape>)>` (None if
  `derived.display_sequence` is empty; always use `display_sequence`; export view from
  `SeqViewState::new(seq)` copying `layers`, `filter`, `selected`; zoom 1, no selection; `Marks::empty()`);
  `map_svg`, `map_pdf`; `write_map(path, format, view, derived) -> Result<String, String>` through
  `export::write_atomically`, messages from `mapview::map_save_message` made generic over `E: Display` like
  `gel_save_message`.
- `display_panel::DisplayChanges` gets `pub save_map: bool`; the strip button becomes `tr!("Save map as…",
  "Guardar mapa como…")` (blocked only when the sequence is empty). `seqview.rs` (~l.1363) calls
  `map_export::save_map_dialog(...)`; the rfd dialog offers SVG (then PDF in T59) then PNG; default name
  `{stem}.svg`; stem sanitiser moves to `fn map_file_stem(name: &str) -> String`. PNG goes to the existing
  `digest_ui::save_png` and message path; SVG/PDF put their result in `derived.pending_message`.

## Tasks
- **T54 arrowhead fix.** `Feature::head` + the 6 call sites. Tests:
  `model::sequence::tests::head_of_origin_crossing_feature_follows_the_wrap` (forward `[90..100, 0..10]`,
  n=100 -> 10; reverse -> 90), `head_of_plain_join_is_unchanged`. No snapshot may move (report, do not
  regenerate).
- **T55 svg_writer.rs + usvg dev-dependency.** Tests: `path_line_circle_rect_map_to_svg_elements`,
  `colors_are_hex_with_opacity`, `rotated_text_keeps_string_baseline_and_rotate`,
  `names_with_markup_are_escaped` (`A&B <x> "q" 'p'`), `output_parses_with_usvg`, `output_is_deterministic`,
  `unsupported_shapes_are_skipped`.
- **T56 export frame.** `mapview::draw`, `map_export::{export_size, map_shapes, map_svg}`, the legend.
  Fixture: 3 kb circular plasmid with 5 features (CDS, promoter, terminator, rep_origin, misc_feature), one
  crossing the origin, plus an EcoRI site. Tests: `map_svg_parses_and_viewbox_matches_export_size`,
  `every_visible_feature_has_its_color_and_name`, `origin_crossing_feature_draws_two_arcs_near_the_top`,
  `export_ignores_selection_and_search`, `export_is_light_even_when_app_is_dark`,
  `hidden_layers_are_not_exported`, `linear_and_protein_maps_export`, `empty_sequence_exports_nothing`,
  `large_sequence_exports_without_panic` (200 kb, 2,000 features; legend capped).
- **T57 UI wiring.** Tests: `map_format_follows_extension`, `write_map_writes_svg_and_reports_path`,
  `write_map_reports_io_errors`, `map_save_messages_follow_the_language` (update existing), UI test
  `side_strip_shows_save_map_button` (Harness on the Map tab, EN then ES; no snapshot). Delete the PNG-only
  label.
- **T58 docs.** Phase 8 done in reduced form in `docs/snapgene-parity-plan.md` (B vs `MapLayout`, arrowhead
  bug, PDF decision) and the CLAUDE.md "Siguiente" line.
- **T59 (SUPERSEDED by `docs/phase8-pdf-spec.md`; not built as written) (go/no-go) `ui/pdf_writer.rs`.** `to_pdf(shapes, size, title) -> Vec<u8>`: Catalog, Pages, one Page
  `MediaBox [0 0 W*0.75 H*0.75]`, uncompressed content stream, F1 Helvetica / F2 Courier (WinAnsi), Info
  `/Title`, no dates; content starts `0.75 0 0 -0.75 0 H*0.75 cm`; paths `m l h S|f`, `w`, `RG`/`rg` (alpha
  blended onto white); circles as 4 Béziers (k=0.5523); rects `re`; text `BT /F1 s Tf cosθ sinθ sinθ -cosθ
  x y Tm Tz (..) Tj ET`, `Tz = 100·width/afm_width`; chars outside `0x20..=0x7E` and `0xA0..=0xFF` become
  `?`; escape `( ) \`; exact xref offsets. Tests: `pdf_has_header_eof_and_page_box`,
  `pdf_xref_offsets_point_at_objects`, `pdf_text_is_escaped_and_latin1`, `pdf_is_deterministic`,
  `map_pdf_contains_feature_names`.

## Risks
- The offscreen context is a separate `Context` (no conflict with the running frame); building fonts costs a
  few tens of ms per export, fine on a click.
- Without `textLength`/`Tz`, centred and right-aligned labels would drift ~5%.
- Many enzyme labels: `spread()` overlaps labels at very high counts exactly as on screen (`MAX_LABELS`=120).
- Inkscape sees one flat list of shapes, no per-feature groups.
- Very large maps: the legend cap and `AUTO_DIGEST_LIMIT` bound the SVG; run the 200 kb test in debug.
- Not verified by the planner: whether `sequence_viewer` has `len` in scope at l.~307; whether
  `Document::new` runs the digest synchronously (tests may need `rebuild`).

## Manual verification
1. Export pUC19 or another real plasmid to SVG. 2. `xmllint --noout map.svg`. 3. Open in Firefox and Inkscape:
labels on their bands, enzyme leader lines aligned, an origin-crossing feature has its head at the right end,
accents display. 4. Dark theme: the export is still light. 5. Hide restriction sites and re-export: no enzyme
names. 6. Export a linear sequence and a protein. 7. PDF: open in Evince and Firefox; page about 26x21 cm for
a 1000x800 map.
