# Fase 19: desplazamiento virtual de la vista Secuencia (sin techo f32)

Plan de Opus (2026-12-22). Viable sin reescritura: ~60 líneas de producción, casi todas en `src/ui/sequence_page.rs`. Nada compilado al diseñarlo.

## Decisión clave
El mapeo lineal solo NO sirve: con `k = altura real / tope` cada píxel de rueda se multiplicaría por k (a 100 Mb, k≈30: una muesca de 50 px saltaría ~1500 px). Se separan dos cosas:
- **Fuente de verdad:** `view.scroll_top: f64` en píxeles reales. La rueda y los saltos la modifican 1:1 en f64.
- **ScrollArea:** queda solo como barra. Su contenido mide `SCROLL_CAP`; se le fuerza el offset en cada fotograma y solo se lee de vuelta si el usuario arrastra la barra.

Tope: `SCROLL_CAP: f64 = 4_194_304.0` (2²² px; paso f32 ≤ 0,25 px; con 2²³ sería 0,5 px, visible en HiDPI). Condición `total > SCROLL_CAP` estricto: en el borde exacto sigue el camino actual.

Nada cambia para secuencias pequeñas: todo el dibujo usa `(origin, top)`. Modo normal `origin = rect.min`, `top = 0.0`; modo virtual `origin = (rect.min.x, area.min.y)`, `top = scroll_top` redondeado a píxel. Fórmula única `origin.y + (metrics.block_top(b) - top) as f32`; con `top == 0.0` es idéntica bit a bit a la actual (NO usar `(origin.y as f64 + block_top) as f32`, que redondea distinto).

## Sitios afectados (`sequence_page.rs` salvo indicación)
| Sitio | En modo virtual |
|---|---|
| ~375 `total_height` | `total: f64`; alto asignado `total.min(SCROLL_CAP) as f32` |
| ~394 `ScrollArea` | `.vertical_scroll_offset(bar)` y `.scroll_source(ScrollSource::SCROLL_BAR)` |
| ~407-425 `scroll_to` / `scroll_center` | se consume ANTES de la ScrollArea con `reveal(...)`, sin animación; el bloque actual queda para el modo normal |
| ~432, 435, 449, 508 `feature_under`, `hit`, `boundary` | reciben `origin` y `top` |
| ~470-485 rect del cromatograma en hover | `origin.y + (0.0 - top) as f32 + …` (dos sitios) |
| ~534-536 `block_at(viewport…)` | `block_at(top)` y `block_at(top + h)` |
| ~550 `top` del bloque | la fórmula única; renombrar el local a `block_y` |
| rects de primers, features, menús, tooltips | sin cambios (coordenadas de pantalla relativas al bloque) |
| minimapa (~90, ~127) | sin cambios (escribe `scroll_to`+`scroll_center`) |
| quien escribe `scroll_to` (`seqview.rs`, `edit_input.rs`, `feature_menu.rs`, `features_page.rs`, `primers_page.rs`, `read_comparison_page.rs`, `app/jobs.rs`) | sin cambios: pasan una base, no píxeles |
| teclado | sin cambios (usa `scroll_to`; no hay AvPág/RePág) |
| arrastre de selección | usa `hit`; hoy no hay auto-scroll al arrastrar y no se añade |

`block_top` y `block_at` no cambian.

## Tareas
**T1 (S): funciones puras y `top` en el hit-test.** En `sequence_viewer.rs`:
```rust
pub(crate) const SCROLL_CAP: f64 = 4_194_304.0;
pub(crate) fn bar_offset(top: f64, total: f64, h: f64) -> f32   // top/(total-h)*(SCROLL_CAP-h)
pub(crate) fn bar_to_top(offset: f32, total: f64, h: f64) -> f64 // inversa
pub(crate) fn reveal(top: f64, h: f64, y: f64, block_h: f64, center: bool) -> f64 // mínimo para ver [y, y+block_h); centrado si center; bloque más alto que la ventana: muestra su inicio
pub fn hit(&self, origin: Pos2, top: f64, pos: Pos2) -> (usize, Option<usize>)
pub fn boundary(&self, origin: Pos2, top: f64, pos: Pos2) -> usize
```
`relative_y = pos.y as f64 - origin.y as f64 + top`. `feature_under` recibe también `top`. Las llamadas actuales y los tests pasan `0.0` (`sequence_page.rs` 37, 432, 435, 449, 508 y 936; `sequence_viewer.rs` 1093). Tests: `bar_mapping_round_trips_at_100_mb_and_1_gb` (extremos exactos y centro con error ≤ 0,5·k), `bar_mapping_is_identity_at_the_cap`, `reveal_moves_the_minimum_and_centres_on_request`, `hit_is_exact_at_1_gb_with_a_scrolled_top` (con `big_metrics(1_000_000_000)`).

**T2 (M): modo virtual en `show`.** Campo `pub(crate) scroll_top: f64` en `SeqViewState` (inicial 0.0, no va al `.grsx`).
```rust
let total = metrics.block_top(metrics.n_blocks());
let area = ui.available_rect_before_wrap();
let h = area.height() as f64;
let is_virtual = total > SCROLL_CAP;
if is_virtual {
    if let Some(position) = view.scroll_to.take() { /* reveal(...) con mem::take(scroll_center) */ }
    if ui.is_enabled() && ui.rect_contains_pointer(area) {
        view.scroll_top -= ui.input_mut(|i| std::mem::take(&mut i.smooth_scroll_delta.y)) as f64;
    }
    view.scroll_top = view.scroll_top.clamp(0.0, total - h);
}
let bar = bar_offset(view.scroll_top, total, h);
let out = scroll_area.show_viewport(...);
if is_virtual {
    let moved = out.state.clamped_offset().y;
    if (moved - bar).abs() > 0.5 { view.scroll_top = bar_to_top(moved, total, h); ui.ctx().request_repaint(); }
}
```
En modo normal guardar `view.scroll_top = viewport.min.y as f64` en cada fotograma (así, al cruzar el tope no se vuelve al inicio). `top` redondeado a píxel físico; `scroll_top` se guarda sin redondear. Alto menor de 64 px: `h = area.height().max(64.0)`. Tests kittest sin snapshot (con ~200 px de ventana caben 10 bases por fila y ~1 Mb ya supera 2²² px; cada test afirma primero que está en modo virtual): `virtual_scroll_reaches_the_last_base`, `virtual_wheel_moves_one_to_one` (MouseWheel de 120 puntos → `scroll_top` cambia 120 ± 1; puntero encima y varios fotogramas por el suavizado), `virtual_bar_drag_jumps_proportionally`, `virtual_click_places_the_caret_in_view`, `small_sequences_keep_the_plain_scroll`.

**T3 (S): quitar límite y aviso.** En `seqview.rs` borrar `SCROLL_COORD_LIMIT`, `coord_warning_needed`, el bloque del aviso con su `shortcut:` y `the_scroll_warning_triggers_only_above_the_limit`; mantener `a_small_sequence_opens_without_a_warning`. No poner un límite nuevo (a 1 Gb el paso de f64 es ~2·10⁻⁶ px; el límite real pasa a ser memoria y tiempo; solo está medido hasta 50 Mb). Documentar en `CLAUDE.md` (fases 16 y 18), `docs/snapgene-parity-review.md` y nota en B3 de `docs/phase18-fold-coord-plan.md`.

**T4 (verificación):** tests completos (lista de fallos de `ui_tests` igual: los 9 conocidos), Clippy (CI usa 1.100), `LARGE_MBP=100 nice cargo test --release -j2 large_sequence -- --ignored --nocapture` vigilando RAM (si no cabe, 50 y decirlo), y prueba manual con ≥ 5 Mb.

## Riesgos y cambios visibles
- Genomas de más de ~3,3 Mb (E. coli incluida) entran en modo virtual: los saltos pierden la animación y se pierde el rebote elástico en los bordes.
- A 100 Mb un píxel de barra son ~125 kb; el ajuste fino se hace con rueda, búsqueda o ir a posición.
- Pulsar el tirador sin moverlo puede dar un salto de pocos píxeles por redondeo f32.
- Cambiar capas o ancho conserva los píxeles, no la base visible (hoy ocurre lo mismo).
- Pantalla táctil: el arrastre del contenido queda desactivado en modo virtual (sin probar).
- No se sabe si dos documentos comparten el estado de la ScrollArea (mismo id de egui): probar a mano el cambio entre una pestaña grande y una pequeña.
- Descartado: barra propia, paginar por tramos, auto-scroll al seleccionar.
