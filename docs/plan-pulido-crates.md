# Plan: bugs del mapa, crates, UI pulida, biblioteca de features

Autor del plan: Opus (advisor). Ejecuta Sonnet, una tarea cada vez, secuencial. Tras cada tarea:
`nice cargo check --tests -j2` y `nice cargo test -j2 -- --test-threads=2` (solo los 9 fallos wgpu conocidos).
`rustfmt --edition 2024 <archivo>` solo en los editados. Commits solo si el usuario los pide.

## Decisiones tomadas (Opus como advisor)

1. Se hace el split a crates (lo pidió el usuario). Ganancia honesta: ~2-3x en incrementales de core, 10-25 % en UI; RAM igual.
2. 4 crates + bin: `salas-i18n`, `salas-core`, `salas-session`, `salas-ui`, bin `salas` en `crates/salas-app`.
3. Features subpíxel en el mapa lineal: banda de densidad agregada por columna.
4. Biblioteca de features: solo secuencias verificables (extraídas de `secuencias_probar` o con cita). Nada inventado.
5. Escala de UI persistente (`ui_scale` en Settings, aditivo).
6. Assets por crate (cero edits en `include_str!`); `assets/logo` y `tests/fixtures` se quedan en la raíz.

## Orden: Fase 1 mapa -> Fase 2 crates -> Fase 3 UI -> Fase 4 biblioteca. Fase 5 secuenciación: ver revisión aparte.

## Fase 1: bugs del mapa (`src/ui/mapview.rs`)

Causa de las agujas: l.657 `x1 = x_of(end).max(x0+2.0)` y l.661 `tip = ((y1-y0)/2).min(x1-x0)`: un feature subpíxel produce una cabeza de 2 px x 14 px.

- T1.1 `fn arrow_tip(body_px: f32, band_h: f32) -> f32` (0 si `body_px < band_h*0.5`, si no `(band_h/2).min(body_px/2)`). Usar en lineal (l.661) y circular (l.1312, en radianes). Con `tip == 0` dibujar rectángulo. Tests: `arrow_tip_is_zero_for_subpixel_features`, `arrow_tip_never_exceeds_half_the_body`, `arrow_tip_is_full_for_wide_features`.
- T1.2 `const DENSE_PX: f32 = 1.5`; `struct LaneDensity { left, cols: Vec<Option<(Color32,u16)>> }` con `new/add/paint`. Features con ancho bruto < DENSE_PX no se dibujan solos: se acumulan por columna y se pintan como banda 1 px de ancho, altura reducida (y0+3..y1-3). El clamp `.max(x0+2.0)` solo en el camino no denso. Tests: `lane_density_merges_adjacent_subpixel_features`, `lane_density_keeps_the_widest_colour`.
- T1.3 `fn arc_text(painter, center, radius, start, end, text, font, color) -> bool` glifo a glifo sobre el arco (avances de un `layout_no_wrap` del texto completo; un galley por glifo). Mitad inferior: orden inverso. Solo si arco > 0.25 rad; si no, `rotated_text`. Tope de etiquetas curvadas. Helper puro `glyph_angles(advances, radius, start)`. Tests: `arc_text_advances_by_arc_length`, `glyph_angles_reverse_on_the_bottom_half`, kittest `circular_label_is_curved` (sin snapshot; `fonts::setup`).
- T1.4 rustfmt + suite. Prueba con genomas grandes: los ficheros de `secuencias_probar` están fuera del repo; tests con secuencia sintética en memoria; comprobación manual/script puntual con E. coli.

## Fase 2: workspace

| crate | contenido | depende de |
|---|---|---|
| salas-i18n | i18n.rs, config.rs, time.rs | - |
| salas-core | model, analysis, formats, features, export.rs, report.rs | i18n |
| salas-session | session/ | core, i18n |
| salas-ui | ui/, services/ | session, core, i18n |
| salas (bin) | main.rs | ui |

Ciclos `model<->analysis` y `formats<->analysis` son reales: van juntos en core. Los demás ciclos son solo de tests: mover esos tests a salas-ui (`session/tests.rs`, `mod tests` de session/{save,load,grsx}.rs que usan ui; 2 tests de `analysis/sequencing/export.rs`). `MAX_KIND_LEN` pasa a `export.rs` con `pub use` desde `ui::settings`.
Macros `tr!/trf!/trn!`: `#[macro_export]` + `#[macro_use] extern crate salas_i18n;` en cada raíz. Probar esto en T2.1 antes de mover más.
Assets: `{enzymes,rna,cloning,features,crispr}` -> `crates/salas-core/assets/`; `{fonts,icons}` -> `crates/salas-ui/assets/`; `logo` queda en la raíz (ajustar `icons::logo()`). Snapshots (`tests/snapshots`): kittest los lee relativos al crate que ejecuta los tests, así que van con el crate de `ui::app::ui_tests` (en T2.0 a `crates/salas-app/tests/snapshots`; en T2.4 a `crates/salas-ui/tests/snapshots`). Fixtures quedan en la raíz: `concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/fixtures/...")`.
Versión: `[workspace.package] version` y `version.workspace = true`. Comentario en Cargo.toml raíz: `release.yml:77` lee la primera línea `^version = `; no reordenar.

- T2.0 Cargo.toml raíz workspace (`members = ["crates/*"]`, `[workspace.dependencies]`, `[workspace.lints.clippy]`); mover todo el bin tal cual a `crates/salas-app` (`[[bin]] name = "salas"`).
- T2.1 salas-i18n (+ macros exportadas, test `tr_macro_works_across_crates`).
- T2.2 salas-core (+ mover tests con dependencia ui, MAX_KIND_LEN, assets, env! de fixtures). `pub(crate)` -> `pub` guiado por `cargo check`.
- T2.3 salas-session.
- T2.4 salas-ui; en salas-app queda main.rs.
- T2.5 CI (`cargo test --workspace -- --skip app::ui_tests`; clippy `--workspace`), `.github/instructions/*.md` applyTo, packaging, CLAUDE.md (ruta de los 9 tests wgpu pasa a `app::ui_tests`, uso de `-p`).
Criterio por tarea: check sin warnings, tests con exactamente los 9 fallos wgpu, clippy limpio. Un commit por tarea si el usuario los pide.

## Fase 3: UI

- T3.1 `motion.rs`: `FAST=0.08`, `BASE=0.16`, `enabled(ctx)`, `hover_t`, `toggle_t`, `lerp_color`. Desactivado: 0/1 duro y `style.animation_time = 0.0`. En `Salas::for_tests` animaciones apagadas. Test `motion_is_instant_when_disabled`.
- T3.2 Settings aditivos `#[serde(default)]`: `animations` (true), `ui_scale` (0.8..=1.5, 1.0, `set_zoom_factor`), `compact_rows`, `show_tooltips`. Test `settings_json_without_new_fields_loads`.
- T3.3 Iconos SVG originales (24x24, trazo 1.5): refresh, arrow_up, folder, folder_open, file, chevron_right, chevron_down, plus, trash, filter, copy, print, check.
- T3.4 `svg_action(ui, icon, label)` en layout.rs; sustituir call sites en lotes de 3-4 ficheros con tests entre medias; mantener tooltip traducido y `widget_info`.
- T3.5 Árbol de carpetas: raíz `project_files` + `expanded: HashMap<PathBuf, Vec<(PathBuf,bool)>>` (carga perezosa), `HomeAction::ToggleFolder`, chevron animado, `file_look(path) -> (ImageSource, Color32)` con color de paleta solo en el icono. Comentario `shortcut:` por lectura síncrona. Tests `file_look_covers_known_extensions`, `folder_tree_expands_lazily`.
- T3.6 Ajustes: `Section::icon`, tarjetas, buscador, `reset_section`, sección Apariencia con vista previa. Tests `settings_search_filters_sections`, `reset_section_only_touches_its_own_fields`.

## Fase 4: biblioteca de features

Solo entradas verificables extrayendo la secuencia de ficheros de `secuencias_probar` (confirmar antes que existen) con `source` = accession. Candidatas: tetA, rop, lacZα, M13 fwd/rev, MCS pUC19, luc+, SV40 late polyA, HSV TK polyA, attP λ. Respetar `bundled_entries_are_sane` (secuencia única, tamaños máximos, ATG/múltiplo de 3/sin stop en resistencias y marcadores). Fuera por falta de fuente: GAL1/ADH1/CAG, tags modernos, fluorescentes nuevos, Gateway attL/R, Bxb1, 2A, proteasas, p15A/ColE1/R6K.

## Riesgos

pub(crate)->pub masivo; macros entre crates; rendimiento de `arc_text` (medir); ruta de tests wgpu cambia; `release.yml:77`; snapshots vs animaciones; lectura síncrona de carpetas.

## Línea base medida (2026-12-25, antes de cambios)

1612 pasan, 16 fallan, 11 ignorados. Los 16 son snapshots wgpu de `ui::app::ui_tests`: los 9 de CLAUDE.md más 7 `home_*` (home_compact_snapshot_light, home_hidpi_snapshot_dark, home_recent_two_columns_snapshot_light, home_snapshot_light, home_theme_size_scale_matrix, home_zoom150_menu_snapshot_light, home_zoom150_snapshot_light). Cualquier otro fallo es regresión.

## Fase 5: revisión del módulo de secuenciación (Opus, solo lectura, sin ejecutar)

Orden revisado: Fase 1 (mapa) -> **5A y 5B** -> Fase 2 (crates) -> Fase 3 (UI) -> 5C/5D/5E -> Fase 4. Razón: A y B son arreglos de cálculo que no deben mezclarse con el movimiento de ficheros.
Cambian resultados ya exportables (2, 6, 8): avisarlo en las notas de versión. Campos nuevos del informe solo con `#[serde(default)]`.

Lo que está bien (verificado leyendo): Phred y medias por error (no por Q), Q20/Q30 con `>=`, bins de longitud, N50, divisiones por cero, FASTQ con CRLF/BOM/multilínea, canales ABI (FWO_=GATC), circulares, Mott.

### 5A pequeños
1. `formats/fastq.rs:360` gzip multimiembro truncado: usar `flate2::read::MultiGzDecoder`. Test `reads_concatenated_gzip_members`.
3. `fastq.rs:302`, `accumulator.rs:542`: lectura de longitud 0 aborta todo. Contarla, excluirla de histogramas y avisar. Test `zero_length_reads_are_counted_not_fatal` (cambiar el de `EmptySequence`).
4. `formats/abi.rs:148`: bases en minúscula (p. ej. `sanger/no_smpl1.ab1`) dan GC 0 % y todo "Otro". Pasar a mayúsculas. Test + uno `#[ignore]` con la muestra.
5. `analysis/sequencing/contig.rs:340,273`: N se convierte en A. Emitir N si ninguna lectura no ambigua cubre la columna. Test `uncalled_column_stays_n`.
7. `report.rs:111-112` dice 30 % y `variants.rs:41` usa 0,50: generar el texto desde la constante. Test con "50%"/"50 %".
9. `ui/sequencing_dialog.rs`: l.268 emparejado `1/2` solo en el último token; l.172 `auto_pair` mismo directorio y sin borrar parejas manuales; l.341 ayuda vs `add_single_files`; l.154/477 deduplicar, ordenar con `pair_order`, avisar del tercero; l.97/109 extensión sin distinguir mayúsculas (`lowercase_extension`). Tests `add_pair_deduplicates_and_orders`, `uppercase_ab1_is_sanger`.
20. `ui/charts.rs:240` `position_chart`: media para la serie media, mínimo para la mínima. Test `mean_series_is_averaged`.
24. `ui/job.rs:635` conectar progreso en Amplicón/Sanger.

### 5B consensos
2. `accumulator.rs:710` consenso pareado sin comprobar solape: semiglobal, solape >= 30 pb e identidad >= 80 %, si no `Err` (-> `PairFailed`); `build_paired_consensus` (740) debe anteponer los prefijos. Tests `non_overlapping_pair_fails`, `short_overlap_recovers_template`.
6. `shotgun/variants.rs:186`, `shotgun/mod.rs:56`: zona solo con lecturas ambiguas sale como referencia. Campo `#[serde(default)] uncallable` y enmascarar. Test `ambiguous_only_region_is_masked`.
14. `accumulator.rs:723`: la "confianza" pareada (`vec![1.0]`) no es medida: quitarla y mostrar discrepancias F/R e identidad del solape.
15. `variants.rs:252`: `strand_depth` excluye deleciones; frecuencia puede superar 100 %. Tests `fixed_deletion_on_one_strand_is_flagged`, `indel_frequency_never_exceeds_one`.

### 5C por archivo
8. Amplicón mezcla todos los FASTQ en un consenso y promedia R1/R2: consenso y métricas por archivo (`file_consensuses` con `serde(default)`), selector "Todos / archivo", columna `file` en CSV, `dataset_name` "X y N más".
10. Nombres duplicados indistinguibles: añadir carpeta padre solo si hay colisión; ruta en tooltip.
11. `shotgun/reads.rs detect_tech` global: decidir por archivo o avisar.
23. `export.rs:181` Markdown omite consensos pareados, variantes y baja cobertura.

### 5D gráficas
18. `sequencing_results_page.rs:929,945,960` eje X sin bins vacíos: rango continuo, re-binning <= 100 barras, bin ">101 kb". Función pura `rebin`.
19. `charts.rs:670-763` composición de bases: porcentaje por ciclo, agrupar a <= 1 barra/px, eje 0-100 %.
21. Quitar "Fidelidad por ciclo" (redundante); separar Phred y % en gráficas de consenso; marcas X redondas con separador de miles.
22. Accesibilidad: `widget_info` en `draw_colored_bar_chart` (l.1330), tooltips, no depender solo de rojo/naranja/verde; colores A/C/G/T coherentes con el cromatograma.

### 5E
12. ABI sin calidades (`sanger/310.ab1`): detectar "todo Q0", avisar, mostrar "-". 13. Phred+64 leído como +33: aviso heurístico. 16. Rotular "Profundidad útil (Q>=20)". 17. Comparación Sanger con referencia: Mott, N/IUPAC no son sustitución, origen circular, lote no falla entero (`ui/job.rs:384`).
Menores: GC sin N en el denominador; Q del consenso alineado es media aritmética; `ambiguities` y `coverage` calculados y no mostrados.
Utilidad: percentiles de Q por ciclo, Q20/mediana/%N en tarjetas, N50 de lecturas nanopore.
