# Spec de la fase 11 (reducida y medible): secuencias grandes

Plan de Opus (2026-12-18). Tareas T80-T86. Mismas reglas que en la fase 10. `.grsx` sin cambios (todo es estado derivado).

## Objetivo numérico
- **Objetivo:** una secuencia sintética de **20 Mbp** (ADN lineal, 0 features y luego 10 000 features) abre, se desplaza y se selecciona. En `--release`, sin wgpu:
  - mediana de frame ≤ 16 ms y máximo ≤ 50 ms en la vista Sequence y en el mapa;
  - abrir (de `Document::from_data` al primer frame) ≤ 2 s;
  - una edición de 1 base, contando el frame siguiente, ≤ 100 ms.
- **50 Mbp:** se mide y se documenta; no hay compromiso.
- **Techo f32.** `total_height = metrics.block_top(n_blocks)` (`sequence_page.rs` l.386) ronda ~0.6-0.8 px por base. Por encima de 2^24 px (16 777 216) los f32 dejan de ser enteros exactos:
  - a 50 Mbp (~3·10⁷ px) habrá desfases de 2-4 px entre texto, selección y hit-test;
  - de ahí que el objetivo honesto sea 20 Mbp;
  - T80 calcula el valor real con las métricas de verdad.

## Decisiones (qué se hace y qué se recorta)
- **Se hace:**
  - `frame_letters` por ventana (hoy recorre y copia toda la secuencia por bloque y por marco, `translate.rs` l.32-71, `shortcut:` en `sequence_viewer.rs` l.276);
  - barra de estado sin `span_residues` por frame (`status_bar.rs` l.24-28; con todo seleccionado copia N bytes en cada frame);
  - `is_dirty` con caché (`layout.rs` l.72 compara todo el contenido en cada frame);
  - `rebuild_display` sin reasignar (usar `Arc::make_mut` + `clone_from`);
  - capa de ORF bloqueada por encima de `AUTO_DIGEST_LIMIT` también en tiempo de ejecución (hoy solo se apaga en `from_data`, l.308, y `refresh_orfs` l.1340 clona y escanea todo si el usuario la reactiva);
  - mensaje con nombre en la pestaña Enzimas por encima del límite.
- **Se recorta, con motivo:**
  - **Digest por ventana:** los filtros por número de cortes ("unique cutters") dejarían de ser verdad en una ventana. Se mantiene "sin digest por encima de 1 Mbp", con un mensaje claro.
  - **ORF por ventana:** el mismo motivo (numeración y puntuación globales).
  - **Índice de intervalos de features:** los bucles por frame son O(F) con F ~10⁴ en un genoma bacteriano. Solo entra si T80 mide más de 4 ms en `draw_features` o `feature_under` con 10 000 features.
  - **`display_sequence` como vista:** se sustituye por la copia barata de T84. El rediseño completo toca todas las vistas.
  - Almacenamiento mapeado en memoria y digest multihilo.
- **No se toca:** la búsqueda (`find_sequence` O(n·m) en el hilo de UI). Se mide en T80 y se documenta.

## Tipos y firmas

### `src/analysis/translate.rs`
`frame_letters` mantiene firma y salida exacta. Cambia por dentro:
- no construye `read`; complementa al vuelo;
- itera solo los codones cuya base central cae en `[from, to)`;
- en circular añade el codón que cruza el origen (base central 0 o 1) si cae en la ventana.

### `src/ui/status_bar.rs`
`fn gc_count(sequence: &Sequence, span: Span) -> usize`, que recorre `span.ranges(n)` sobre `residues.as_bytes()`. `span_residues` solo se llama si `length <= TM_MAX_LEN` o si es proteína (kDa y pI).

### `src/ui/seqview.rs`
- `DocumentStorage` gana `dirty_cache: Cell<Option<(u64, bool)>>` con clave `derived.content_revision`.
- `is_dirty` = campos baratos (`Sequence::same_meta` + primers, reaction, provenance) **y** la comparación cacheada de residues+features. `mark_saved` y cualquier asignación a `saved_content` vacían la caché.
- `rebuild_display`:
  ```rust
  let display = Arc::make_mut(&mut self.display_sequence);
  if display.residues != sequence.residues { display.residues.clone_from(&sequence.residues) }
  /* resto de campos y features */
  ```
- `refresh_orfs` (l.1340): `if sequence.len() > AUTO_DIGEST_LIMIT { predicted_orfs.clear(); }` antes de clonar.

### `src/model/sequence.rs`
`pub fn same_meta(&self, other) -> bool` (todos los campos salvo residues y features); `same_content` pasa a ser `same_meta && residues && features`.

### `src/ui/display_panel.rs`
Checkbox de ORF deshabilitado si `len > AUTO_DIGEST_LIMIT`, con texto al pasar el ratón que nombra el límite.

### `src/ui/digest_ui.rs`
`enzymes_page` (l.174): si `sequence.len() > AUTO_DIGEST_LIMIT`, `trf!("Restriction analysis is off above {} bp.", "El análisis de restricción está desactivado por encima de {} pb.", AUTO_DIGEST_LIMIT)`.

## Tareas

- **T80 Medición (antes de tocar nada).** `#[test] #[ignore] fn large_sequence_frame_budget()` en `src/ui/app/tests.rs`:
  - Harness como `snapshot_harness_zoomed` (`ui_tests.rs` l.41) pero **sin `.wgpu()`**;
  - secuencia sintética con el SplitMix64 de `codon_usage.rs` a 1, 20 y 50 Mbp, con 0 y 10 000 features.
  - Imprimir: `from_data` + primer frame; mediana y máximo de 30 frames desplazando con `view.scroll_to`; frame con todo seleccionado; frame con 6 marcos; `is_dirty()` aislado; `rebuild()` a 1 Mbp (digest); edición de 1 base + frame; `find_sequence` de 8 nt; `metrics.block_top(n_blocks)` a 900 px de ancho.
  - Asserts sueltos (< 5 s) para que no sea inestable.
  - Comando: `nice cargo test --release -j2 large_sequence -- --ignored --nocapture`. Pegar la tabla en el estado de la fase 11 del plan.
  - Si `rebuild()` a 1 Mbp supera 150 ms, bajar `AUTO_DIGEST_LIMIT` (l.39) en T85 y anotarlo.
- **T81 `frame_letters` por ventana.** Tests:
  - `windowed_frame_letters_match_the_full_scan` (oráculo = la implementación actual, copiada al módulo de tests; secuencias de 3..200 nt, ambas topologías, los 6 marcos, ventanas aleatorias deterministas);
  - `origin_codon_is_drawn_once`;
  - los tests de la fase 9 siguen en verde.
  - Retirar el `shortcut:` de `sequence_viewer.rs` l.276.
- **T82 Barra de estado sin copia.** Tests: `gc_count_matches_the_copied_span` (incluido un span que cruza el origen), `selection_text_still_reports_tm_for_primers`. El test EN/ES existente (`status_bar.rs` l.170) sigue en verde.
- **T83 `is_dirty` cacheado.** Antes, buscar con grep toda mutación de `sequence.residues` o `sequence.features` en `src/ui` y `src/model` y confirmar que cada camino llama a `schedule_analysis`/`rebuild_display` (y por tanto incrementa `content_revision`); si alguno no lo hace, que lo incremente. Tests:
  - `is_dirty_follows_an_edit_and_its_undo`;
  - `is_dirty_sees_name_and_primer_changes_without_a_rebuild`;
  - `is_dirty_cache_is_reset_by_mark_saved`;
  - los tests de `seqview.rs` l.1798-1825 siguen en verde.
- **T84 `rebuild_display` sin reasignar.** Tests: `display_residues_keep_their_buffer_when_unchanged` (`residues.as_ptr()` estable tras un cambio solo de features), `display_follows_an_edit`. El test `ui_frame_does_not_rescan_project_or_rebuild_sequence_cache` sigue en verde.
- **T85 ORF y digest por encima del límite.** Tests:
  - `orfs_are_not_scanned_above_the_auto_limit` (reactivar la capa en un documento de 1 Mbp + 1 deja `predicted_orfs` vacío);
  - `display_panel_disables_orfs_above_the_limit` (Harness EN/ES);
  - `enzymes_page_names_the_size_limit` (Harness EN/ES).
  - El snapshot `display_panel_compact` usa un documento pequeño y no debe moverse.
- **T86 Volver a medir y documentar.** Repetir T80 y actualizar la fase 11 del plan: estado "reducida", tabla antes/después, techo f32, qué se recortó y la pregunta 4 de "Open questions" respondida con los datos. CLAUDE.md: "Siguiente".

## Riesgos
- Si en T83 queda algún camino que muta el contenido sin incrementar `content_revision`, `is_dirty` deja de avisar de cambios sin guardar (**pérdida de datos**). Ese grep es obligatorio y el test de deshacer también.
- `Arc::make_mut` clona si hay otro `Arc` vivo (por ejemplo `display` en `show`, l.1493). Es correcto pero no ahorra nada. El test de puntero debe ejecutarse fuera del frame.
- El techo f32 no se arregla en esta fase. A 50 Mbp se documenta, no se promete.
- Los tiempos de la Harness sin GPU no incluyen la teselación en GPU: son una cota inferior.

## No verificado por el planificador
- Tiempos reales.
- Que `view.scroll_to` sirva para simular el desplazamiento en la Harness.
- Que `mapview.rs` l.469-533 solo recorra las bases visibles (lo parece: `first..last` desde `visible_start`).
- El coste del autoguardado (`Autosave` clona todos los documentos) a 50 Mbp.
- El tiempo de parseo FASTA de 50 MB.

## Verificación manual
1. Abrir un FASTA de 20 Mbp: desplazamiento fluido, selección por arrastre y Ctrl+A sin congelarse.
2. 6 marcos activados a 20 Mbp: sin tirones.
3. Teclear 10 bases a mitad de secuencia: cada pulsación < 100 ms perceptibles.
4. Reactivar ORF y abrir Enzimas: mensajes con el límite.
5. 50 Mbp: observar al final de la secuencia si el texto y la selección se descuadran, y anotarlo.
6. Guardar y cerrar: el aviso de cambios sin guardar funciona tras editar y tras deshacer.

## Medidas antes

T80, `--release`, Harness sin wgpu (900x600, tema oscuro), sin tocar código de producción. Comando: `LARGE_MBP=1,20 nice cargo test --release -j2 large_sequence -- --ignored --nocapture` (y `LARGE_MBP=50` aparte). Los 50 Mbp caben en memoria y tardan 22 s en total. Los tiempos son cota inferior (sin teselación en GPU). "Seq" = 30 frames con `view.scroll_to`; "Mapa" = 30 frames en la pestaña Map; "todo sel" = 1 frame tras `select_all`; "6 marcos" = mediana de 5 frames con `FrameMode::Six`; "edición+frame" = `apply_edit` de 1 base + 1 frame; "rebuild" = `flush_analysis` con el retardo vencido tras la edición (a 1 Mbp ejecuta el digest; por encima del límite no).

| Mbp | feats | from_data | 1er frame | Seq med/max | Mapa med/max | todo sel | 6 marcos | is_dirty | edición+frame | rebuild | find 8 nt |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 0 | 379 ms | 1 ms | 1.0/1.6 ms | 0.9/1.2 ms | 2.7 ms | 16.1 ms | 0.0 ms | 2 ms | 13 ms | 6 ms |
| 1 | 10 000 | 386 ms | 1 ms | 1.3/1.8 ms | 3.5/4.3 ms | 8.2 ms | 15.9 ms | 0.1 ms | 15 ms | 34 ms | 7 ms |
| 20 | 0 | 105 ms | 3 ms | 3.1/3.6 ms | 1.5/1.6 ms | 29.4 ms | 633.9 ms | 1.4 ms | 24 ms | 3 ms | 138 ms |
| 20 | 10 000 | 98 ms | 3 ms | 3.6/4.1 ms | 4.7/5.6 ms | 31.0 ms | 459.2 ms | 1.6 ms | 43 ms | 35 ms | 128 ms |
| 50 | 0 | 245 ms | 7 ms | 7.0/8.0 ms | 3.4/3.7 ms | 60.5 ms | 1627 ms | 3.6 ms | 102 ms | 34 ms | 353 ms |
| 50 | 10 000 | 271 ms | 7 ms | 7.8/9.3 ms | 7.3/8.3 ms | 67.6 ms | 1631 ms | 3.9 ms | 121 ms | 61 ms | 354 ms |

Lectura:
- El cuello de botella medido son los 6 marcos (T81: 460-634 ms a 20 Mbp) y la barra de estado con todo seleccionado (T82: 29-31 ms a 20 Mbp). `is_dirty` (1.4-3.9 ms) y el resto quedan dentro del presupuesto.
- `draw_features`/`feature_under` con 10 000 features: Seq +0.5 ms, Mapa +3 ms; por debajo de 4 ms, así que el índice de intervalos no entra.
- `rebuild` a 1 Mbp: 13-34 ms (< 150 ms), `AUTO_DIGEST_LIMIT` se queda en 1 Mbp.
- `find_sequence` de 8 nt: 138 ms a 20 Mbp, 353 ms a 50 Mbp (en el hilo de UI; se documenta, no se toca).
- `metrics.block_top(n_blocks)` (techo f32): no medido, las `Metrics` se construyen dentro de `sequence_page::show` y no son accesibles desde el test sin tocar producción. Estimado analíticamente en T86 (ver abajo).

## Medidas después

T80 repetido tras T81, T82 y T85 (T83 y T84 descartadas: ver más abajo). Mismo comando y mismas condiciones (`LARGE_MBP=1,20` y `LARGE_MBP=50`, release, sin wgpu). "6 marcos" a 1 Mbp pasa de 16 a 1 ms porque solo se traducen los bloques visibles.

| Mbp | feats | from_data | 1er frame | Seq med/max | Mapa med/max | todo sel | 6 marcos | is_dirty | edición+frame | rebuild | find 8 nt |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 0 | 406 ms | 1 ms | 0.9/1.5 ms | 0.8/0.9 ms | 2.3 ms | 0.9 ms | 0.0 ms | 2 ms | 0 ms | 7 ms |
| 1 | 10 000 | 421 ms | 1 ms | 1.3/1.8 ms | 3.3/4.1 ms | 8.0 ms | 1.1 ms | 0.1 ms | 15 ms | 15 ms | 7 ms |
| 20 | 0 | 103 ms | 3 ms | 3.1/3.5 ms | 1.5/1.6 ms | 10.5 ms | 2.8 ms | 1.2 ms | 26 ms | 3 ms | 141 ms |
| 20 | 10 000 | 101 ms | 3 ms | 3.6/4.9 ms | 4.8/5.3 ms | 18.5 ms | 3.4 ms | 1.4 ms | 48 ms | 43 ms | 130 ms |
| 50 | 0 | 266 ms | 7 ms | 7.0/7.6 ms | 3.4/3.5 ms | 26.6 ms | 6.8 ms | 3.1 ms | 106 ms | 33 ms | 358 ms |
| 50 | 10 000 | 287 ms | 7 ms | 7.6/8.2 ms | 7.4/9.4 ms | 33.6 ms | 7.6 ms | 3.4 ms | 137 ms | 55 ms | 359 ms |

- 6 marcos a 20 Mbp: 459-634 ms -> 2.8-3.4 ms (T81). A 50 Mbp: 1.63 s -> 7 ms.
- Todo seleccionado a 20 Mbp: 29-31 ms -> 10-19 ms (T82). A 50 Mbp: 60-68 ms -> 27-34 ms.
- `is_dirty` y edición+frame no cambian (no se tocaron): T83 y T84 descartadas.
- T85: por encima de `AUTO_DIGEST_LIMIT` (1 Mbp) la capa de ORF no escanea aunque se reactive, el checkbox queda desactivado con el límite en el texto, y la página Enzimas nombra el límite.

### Techo f32 (estimado, no medido)
`Metrics` vive dentro de `sequence_page::show`, así que no se midió. Cálculo: `block_top = block * block_h`, en f32. Un f32 representa enteros exactos hasta 2^24 = 16.7 M px (por encima, paso de 2 px; desde 33.5 M, 4 px). Con 900 px de ancho, unos 100 bases por línea y `block_h` de unos 80 px (regla + 2 filas + carriles; valores supuestos, no leídos en ejecución), 50 Mbp son 500 000 bloques = 40 M px: ya con saltos de 4 px. Techo para precisión de 1 px: `2^24 * bpl / block_h` = ~21 Mbp; con 6 marcos (`block_h` ~190 px) ~9 Mbp; con ventana más estrecha, menos. La Harness no lo detecta porque no comprueba el dibujo. No se arregla en esta fase.
