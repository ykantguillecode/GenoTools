# Fase 8, parte 2: exportar el mapa a PDF (sustituye al T59 antiguo)

Plan de Opus. Tareas P1-P4, de una en una con Sonnet. Cada tarea termina con `nice cargo check --tests -j2` y
`nice cargo test -j2 -- --test-threads=2` en verde, salvo los 9 snapshots wgpu conocidos. `rustfmt --edition 2024 <archivo>`
solo en los archivos tocados. Todo texto visible con `tr!`/`trf!`. No regenerar snapshots. El dueño autorizó **una**
dependencia nueva.

## Decisión: svg2pdf 0.13.0

Se convierte el SVG que ya escribe `map_export::map_svg`: un solo origen de verdad, sin segundo dibujante.

| Opción | Licencia | Convierte nuestro SVG | Veredicto |
|---|---|---|---|
| **svg2pdf 0.13.0** | MIT OR Apache-2.0 | sí, vía `usvg ^0.45` (reutiliza el `=0.45.1` bloqueado) | **elegida** (~14 crates pequeños) |
| pdf-writer solo | MIT OR Apache-2.0 | no: segundo dibujante (~300 líneas) y fuente TrueType a mano | descartada: dos dibujantes que divergen |
| lopdf 0.47 | MIT | no | descartada |
| printpdf 0.13.x | MIT AND BSD-3-Clause | solo vía svg2pdf | descartada: pesada |
| krilla 0.8 | MIT OR Apache-2.0 | necesita krilla-svg, usvg no encaja | descartada |
| writer propio Helvetica base-14 (T59 antiguo) | — | no | descartada: AFM sin fuente primaria; no-Latin-1 sale `?` |

Ventajas: el PDF muestra lo mismo que el SVG (incluido `textLength` y texto rotado); el texto sale con la misma Inter que en
pantalla, subconjunto CIDFontType2 con ToUnicode (seleccionable y buscable, con acentos); salida determinista (`to_pdf` solo
escribe `/Producer (svg2pdf)`, sin fechas ni `/ID`).

### Línea exacta de Cargo.toml (P1)

```toml
svg2pdf = { version = "0.13.0", default-features = false, features = ["text"] }
```

- `text` es obligatorio: sin él usvg descarta todo `<text>` y el PDF sale sin etiquetas. `image` y `filters` no hacen falta.
- Dejar `usvg = { version = "=0.45.1", default-features = false }` en `[dev-dependencies]`. El código usa
  `svg2pdf::usvg` y `svg2pdf::usvg::fontdb` (reexportados): una sola copia.
- Efecto lateral: `usvg/text` y `resvg/text` también se activan para egui_extras. Su usvg usa un fontdb vacío: los iconos SVG
  no cambian.

### Crates nuevos esperados en Cargo.lock (puerta de P1)

svg2pdf, pdf-writer 0.12, ryu, fontdb 0.23, fontconfig-parser, tinyvec, tinyvec_macros, rustybuzz 0.20, unicode-bidi,
unicode-bidi-mirroring, unicode-ccc, unicode-vo, core_maths, subsetter. Ya bloqueados: ttf-parser 0.25.1, siphasher,
once_cell, miniz_oxide 0.8, roxmltree 0.20, memmap2, bitflags 2, itoa, memchr, rustc-hash 2, unicode-script,
unicode-properties, bytemuck, smallvec, libm, log, slotmap, tiny-skia-path 0.11.

**Trampa de subsetter.** svg2pdf pide `subsetter ^0.2` con features por defecto. Desde 0.2.6 `variable-fonts` arrastra
`write-fonts 0.48`, `skrifa 0.42` y `read-fonts`, que duplican lo ya bloqueado y pesan al compilar con `-j2`. Ni Inter-Regular
ni Hack son variables. Si `cargo tree -i write-fonts` muestra algo: `cargo update -p subsetter --precise 0.2.2` y comentario
encima de la dependencia: `# shortcut: subsetter fijado a 0.2.2 (sin variable-fonts/write-fonts); volver a fijar tras cargo update.`
Si no compila con 0.2.2, dejar 0.2.6 y anotar el coste.

## Fuentes (el mayor riesgo)

El SVG usa `font-family="sans-serif"` o `"monospace"` (`svg_writer.rs` ~199). usvg las resuelve con `fontdb`; si no hay fuente,
**salta el texto sin error**.

- Cargar solo fuentes propias: Inter Regular (convertir el `include_bytes!` de `ui/fonts.rs` en
  `pub(crate) const INTER_REGULAR: &[u8]` y usarlo en `setup` y en el PDF, para no llevar dos copias) y Hack (la monoespaciada
  de egui: `egui::FontDefinitions::default().font_data["Hack"]`, bytes con `(*data.font).as_ref().to_vec()`).
- `db.set_sans_serif_family(name)` y `db.set_monospace_family(name)` con el nombre que reporta la cara cargada
  (`db.face(id).families[0].0`); no escribir "Inter" a mano.
- **Prohibido** `load_system_fonts()`: rompe el determinismo.
- Solo peso regular (`TextRun` no tiene negrita).
- Licencias: Inter (OFL 1.1) y Hack (MIT + Bitstream Vera) permiten incrustar subconjuntos.
- Construir primero el `Database` y luego `Options { fontdb: Arc::new(db), ..Default::default() }`.

## Tipos y firmas (`src/ui/map_export.rs`)

```rust
use svg2pdf::usvg;
fn pdf_options() -> usvg::Options<'static>;                    // solo Inter (sans-serif) y Hack (monospace)
fn pdf_tree(svg: &str) -> Result<usvg::Tree, String>;          // visible para tests
pub(crate) fn svg_to_pdf(svg: &str) -> Result<Vec<u8>, String>; // página = tamaño del SVG a 96 dpi (1 px = 0,75 pt)
pub(crate) fn map_pdf(view: &SeqViewState, derived: &DocumentDerived) -> Option<Result<Vec<u8>, String>>;
```

- `svg_to_pdf`: `svg2pdf::to_pdf(&tree, svg2pdf::ConversionOptions::default(), svg2pdf::PageOptions { dpi: 96.0 })`.
  dpi 96 porque con el 72 por defecto un mapa de 1000x800 saldría de 35 cm. Error con
  `trf!("Could not create the PDF: {e}", "No se pudo crear el PDF: {e}")`.
- `write_map`: sustituir el brazo `MapFormat::Pdf => Err("PDF export is not available yet")` por
  `map_pdf(..).ok_or(<sin mapa>)?` → `?` → `map_save_message(path, Some(write_atomically(path, &pdf)))`, igual que el brazo SVG.
- `MapFormat::from_path` ya reconoce `.pdf` (sin distinguir mayúsculas).

### Diálogo de guardado

El filtro del diálogo rfd es el selector de formato (sin widget egui nuevo):

```rust
const MAP_FILTERS: [(&str, &[&str]); 3] = [("SVG", &["svg"]), ("PDF", &["pdf"]), ("PNG", &["png"])];
```

`save_map_dialog` recorre `MAP_FILTERS` con `.add_filter`. El nombre por defecto sigue siendo `{stem}.svg`; un nombre sin
extensión sigue siendo `.svg`; PNG conserva su camino de captura. Los nombres de formato no se traducen.

## Tareas

- **P1 dependencia (puerta).** Añadir la línea; `nice cargo check -j2`; `git diff --stat Cargo.lock`; comparar con la lista
  esperada; si `cargo tree -i write-fonts` encuentra algo, fijar subsetter a 0.2.2 con el comentario. Informar de los crates
  realmente añadidos y del tiempo de compilación. **No escribir código.**
- **P2 fuentes y conversión.** `fonts::INTER_REGULAR`, `pdf_options`, `pdf_tree`, `svg_to_pdf`, `map_pdf`. Tests en
  `map_export::tests` con el fixture `plasmid()` / `svg_of`:
  - `pdf_starts_with_header_and_ends_with_eof`: empieza por `%PDF-` y `%%EOF` cerca del final.
  - `pdf_page_size_is_export_size_at_96_dpi`: `/MediaBox [` con 4 números = `export_size * 0.75` ±0,5.
  - `pdf_text_uses_bundled_fonts`: contiene `/FontFile2`, `/ToUnicode` y `Inter`.
  - `map_pdf_contains_feature_names`: con `pdf_tree`, cada nombre visible aparece en algún `Text::chunks()` y todo `Text` tiene
    `layouted()` no vacío (prueba que las fuentes se resolvieron). Los nombres no aparecen como bytes planos en el PDF.
  - `monospace_text_resolves_to_hack`: `<text font-family="monospace">ACGT</text>` tiene `layouted()` no vacío y su PDF
    contiene `Hack`.
  - `pdf_is_deterministic`: dos `map_pdf` dan los mismos bytes.
  - `invalid_svg_reports_error`: `svg_to_pdf("<svg")` es `Err` con el mensaje `tr!`.
- **P3 cableado.** Brazo Pdf de `write_map` + `MAP_FILTERS`. Tests: `map_format_follows_extension` (añadir `.pdf`, `.PDF` →
  Pdf, `noext` → Svg), `write_map_writes_pdf_and_reports_path`, `write_map_pdf_of_empty_sequence_reports_no_map`,
  `save_dialog_filters_offer_svg_pdf_png` (orden SVG, PDF, PNG; `from_path("x.<ext>")` da el formato correspondiente). Quitar
  el mensaje "PDF export is not available yet" y su traducción.
- **P4 docs.** Marcar el T59 antiguo de `docs/phase8-map-export-spec.md` como sustituido por este archivo;
  `docs/snapgene-parity-plan.md` fase 8: "SVG y PDF hechos (PDF con svg2pdf desde el mismo SVG)"; CLAUDE.md: quitar
  "PDF de la fase 8 aplazado".

## Riesgos

- usvg salta texto sin error si una familia no se resuelve: lo cubren `map_pdf_contains_feature_names` y
  `monospace_text_resolves_to_hack`.
- Caracteres ausentes en Inter/Hack (CJK) no se dibujan; sin fallback porque las fuentes del sistema están prohibidas.
  Comentario `shortcut: sin fuentes de respaldo, caracteres fuera de Inter/Hack no se dibujan; añadir una fuente si hace falta`
  en `pdf_options`.
- Parsear las fuentes cuesta unos ms por exportación: no se cachea.
- `cargo update` puede deshacer el pin de subsetter: avisa el comentario de Cargo.toml.

## Comprobación manual

1. Exportar pUC19 a PDF eligiendo el filtro PDF y también escribiendo `.pdf`.
2. Abrir en Evince y Firefox: página de ~26x21 cm para un mapa 1000x800, etiquetas sobre sus bandas, nombre con acento
   seleccionable y buscable.
3. Exportar dos veces: mismo tamaño y mismo contenido. `cmp` NO sale idéntico, porque svg2pdf escribe un HashMap de ExtGState en orden variable; el test `pdf_is_deterministic` compara por contenido, no por bytes.
4. Con el tema oscuro de la app, el PDF sale claro.
