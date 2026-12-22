# Fase 16: lo que queda de la revisión de paridad (plan secuencial)

Verificado con grep y lectura de `src/` el 2026-12-22. Reglas de todas las tareas: texto visible con `tr!`/`trf!`/`trn!`; tests con `egui_kittest` (`context.run_ui` o `Harness` + `crate::ui::fonts::setup`) y **sin snapshots nuevos**; todo cambio del documento por `History`; `.grsx` solo aditivo con `#[serde(default)]` y **sin subir `SESSION_FORMAT_VERSION`**; **sin dependencias nuevas**; `nice cargo check --tests -j2`, `nice cargo test -j2 -- --test-threads=2 --skip ui::app::ui_tests` y `nice cargo clippy -j2 --all-targets -- -D warnings` tras cada tarea; `rustfmt --edition 2024` solo en lo tocado. Una tarea cada vez, de menor a mayor riesgo. Nada de datos científicos tecleados de memoria: todo lo que depende de fuentes externas queda vacío de fábrica y lo rellena el usuario.

## 1. (S) Techo de coordenadas f32: aviso honesto
`SeqViewState::{zoom, view_start}` son `f32` (`seqview.rs`), así que por encima de 2²⁴ = 16 777 216 bases las posiciones enteras no son representables. Pasar vista y mapa a `f64`/`usize` es XL y no entra aquí.
Archivos: `src/ui/seqview.rs`. Tipos: `pub(crate) const F32_COORD_LIMIT: usize = 16_777_216;`
Pasos: en `Document::from_data`, si `data.sequence.len() > F32_COORD_LIMIT`, dejar `derived.pending_message = Some(Ok(trf!(...)))` (una sola vez; es la ruta común de archivo, sesión y documento nuevo). Comentario `shortcut: solo aviso; la vista sigue en f32 y pierde precisión por encima de 2^24 bases, pasar a f64 si alguien abre cromosomas completos`.
Tests: `a_sequence_over_the_f32_limit_warns_on_open`, `a_small_sequence_opens_without_a_warning`.

## 2. (S) Escalera de gel definida por el usuario
Archivos: `src/ui/settings.rs`, `src/ui/settings_window.rs`, `src/analysis/gel.rs`, `src/ui/digest_ui.rs`, `src/ui/map_panels.rs`.
Tipos: `pub struct GelLadder { pub name: String, pub bands: Vec<usize> }`, `Settings::ladders: Vec<GelLadder>` (vacío por defecto, `#[serde(default)]`), `pub(crate) const MAX_LADDERS: usize = 8`; en `gel.rs`, variante `Ladder::User(u8)`.
Firmas: `pub(crate) fn ladder_label(l: Ladder) -> String` y `pub(crate) fn ladder_bands(l: Ladder) -> std::borrow::Cow<'static, [usize]>` en `digest_ui.rs` (así `gel.rs` no depende de los ajustes); `pub(crate) fn ladders() -> Vec<Ladder>` (los integrados + una `User(i)` por escalera guardada).
Pasos: `sanitized()` recorta nombres, exige nombre único no vacío, 2..=40 bandas, tamaños > 0, ordena de mayor a menor y deduplica, `truncate(MAX_LADDERS)`; editor en la ventana de ajustes (nombre + tamaños separados por comas) con la nota de que no se envía ninguna escalera nueva de fábrica; los usos de `label()`/`ALL` pasan por las funciones nuevas; `intensity` de una `User` es constante (0,55). `Ladder::User(i)` fuera de rango → `Ladder::default()`.
Tests: `user_ladder_bands_are_sorted_and_deduplicated`, `an_unnamed_or_short_user_ladder_is_dropped`, `the_gel_combo_lists_a_user_ladder`, `a_deleted_user_ladder_falls_back_to_the_default`.

## 3. (S) Metadatos de enzima editables por el usuario
Archivos: `src/ui/settings.rs`, `src/ui/settings_window.rs`, `src/ui/digest_ui.rs`.
Tipos: `pub struct EnzymeMeta { pub name: String, #[serde(default)] pub suppliers: Vec<String>, #[serde(default)] pub buffer: String, #[serde(default)] pub temperature: String, #[serde(default)] pub star: bool, #[serde(default)] pub blocked: Vec<String> }` (`blocked` ⊂ {`"dam"`,`"dcm"`,`"cpg"`}); `Settings::enzyme_meta: Vec<EnzymeMeta>` vacío de fábrica (`#[serde(default)]`), `MAX_ENZYME_META: usize = 256`.
Firma: `pub fn enzyme_meta(name: &str) -> Option<EnzymeMeta>` en `settings.rs`.
Pasos: `sanitized()` descarta entradas cuyo `name` no esté en `restriction::ENZYMES`, deduplica, recorta espacios y filtra `blocked`; editor por enzima en ajustes; mostrar proveedores, buffer, temperatura y actividad estrella en la información de enzima de la página Enzimas con una línea que diga que son datos del usuario (`Enzyme` en `restriction.rs` no se toca).
Tests: `enzyme_meta_for_an_unknown_enzyme_is_dropped`, `enzyme_meta_keeps_only_known_methylases`, `enzyme_metadata_is_empty_by_default`, `the_enzyme_row_shows_user_metadata`.

## 4. (S) Marca de metilación del usuario que bloquea de verdad
Archivos: `src/analysis/methylation.rs`, `src/ui/settings.rs`.
Firma: `pub fn set_user_marks(marks: Vec<(String, u8)>)` (bits de `Methylase::bit`), llamada desde `settings::set_current`/carga; `effect(enzyme, m)` consulta primero las marcas del usuario y, si no hay, la tabla incluida.
Pasos: un `RwLock<Vec<(String,u8)>>` estático en `methylation.rs` (sin dependencia de `ui`); una marca del usuario devuelve `Effect::Blocked`, que ya se aplica en `cloning/fragments.rs`, el gel y la digestión; `reason()` añade que la marca es del usuario. Comentario `shortcut: el bloqueo real solo viene de marcas del usuario; la tabla incluida sigue sin declarar ningún "blocked" (falta fuente con licencia)`.
Tests: `a_user_mark_blocks_the_enzyme_in_a_dam_host`, `without_marks_the_shipped_table_decides`, `clearing_the_marks_restores_the_shipped_effect`, `a_blocked_enzyme_is_refused_by_the_cloning_fragments`.

## 5. (S) Conjuntos de enzimas «por compañía» derivados del proveedor
Archivos: `src/ui/digest_ui.rs`.
Firmas: `const SUPPLIER_PREFIX: &str = "supplier:"`; rama nueva en `in_set(set, user, index, counts)` y en `set_label(id)`; `pub(crate) fn supplier_sets() -> Vec<String>` (proveedores únicos y ordenados de `settings::current().enzyme_meta`).
Pasos: el combo de conjuntos añade una entrada por proveedor con id `supplier:<nombre>`; `set_counts` funciona sin cambios porque usa `in_set`; sin metadatos no aparece ninguna entrada (y la UI lo dice).
Tests: `supplier_set_contains_only_its_enzymes`, `supplier_sets_come_from_the_metadata`, `no_metadata_means_no_supplier_sets`, `set_counts_works_for_a_supplier_set`; siguen pasando `builtin_set_ids_are_stable`, `menu_labels_are_unique`.

## 6. (S) Numeración sofisticada de traducciones
Archivos: `src/analysis/codons.rs`, `src/ui/feature_editor.rs`, `src/ui/feature_menu.rs`.
Firmas: `pub fn number_from(f: &Feature) -> i64` (cualificador `/number_from`, 1 si falta o no parsea); `pub fn numbered_lines(protein: &str, first: i64, per_line: usize) -> Vec<(i64, &str)>`; `pub fn exon_codon_bounds(f: &Feature, skip: usize) -> Vec<(usize, usize)>` (primer y último índice de codón de cada rango, en orden de lectura, también en hebra inversa, como `codon_marks`).
Pasos: añadir `"number_from"` a `CDS_QUALIFIERS`; en el bloque «Traducción» de las propiedades, pintar la proteína en bloques de 10 con su número a la izquierda empezando en `number_from` y, si la feature tiene `join`, una línea por exón (`trf!("exon {}: {}–{}", "exón {}: {}–{}", …)`). Comentario `shortcut: numeración por exón solo con rangos de una hebra; sin numeración por dominio ni por isoforma`.
Tests: `numbered_lines_start_at_the_custom_number`, `a_missing_number_from_starts_at_one`, `exon_bounds_split_a_join_at_codon_level`, `exon_bounds_follow_the_reverse_strand`, `the_properties_panel_numbers_the_translation`.

## 7. (M) Salto ribosómico
INSDC codifica el salto como un `join` con **solape** (−1) o **hueco** (+1) más `/ribosomal_slippage`, y `top_strand` concatena los rangos, así que la traducción existente ya salta sola. Falta anotarlo y mostrarlo.
Archivos: `src/analysis/codons.rs`, `src/ui/feature_editor.rs`, `src/ui/feature_menu.rs`, `src/ui/feature_draw.rs`.
Firmas: `pub fn slip_points(f: &Feature) -> Vec<(usize, i8)>` (entre rangos consecutivos: solape → desplazamiento negativo, hueco → positivo); `pub(crate) fn annotate_slippage(feature: &Feature, at: usize, shift: i8, n: usize) -> Option<Feature>` (reescribe `ranges`; hebra inversa con `mirrored`).
Pasos: `"ribosomal_slippage"` en `CDS_QUALIFIERS`; entrada «Anotar salto ribosómico…» en el menú contextual de la feature, con posición (por defecto cursor/selección) y desplazamiento −1/+1; aplicar por `commit_features` (un paso de deshacer); `feature_tip` y las propiedades muestran el punto y el desplazamiento.
Tests: `a_join_with_one_overlapping_base_translates_with_the_minus_one_shift`, `slip_points_report_overlap_and_gap`, `annotating_slippage_rewrites_the_ranges_and_is_undoable`, `slippage_on_the_reverse_strand_mirrors_the_position`, `annotating_slippage_outside_the_feature_is_refused`.
Límite: `shortcut: un punto de salto por feature, sin /transl_except ni parada reprogramada; la traducción guardada en /translation gana al cálculo`.

## 8. (M) Collections
**Diseño:** una colección es una **etiqueta con nombre dentro de cada documento abierto**, guardada en el bloque `workspace` del documento (en `documents/document-XXXX.json` dentro del `.grsx`). La lista de colecciones es derivada: existe mientras algún documento abierto lleve ese nombre. No cambia cómo viven los documentos, ni `save_session`/`load_session`, ni `SessionManifest`.
Archivos: `src/session/grsx.rs`, `src/ui/seqview.rs`, `src/ui/home.rs`, `src/ui/commands.rs`, `src/ui/app/documents.rs`, `src/ui/app/layout.rs`.
Tipos: en `WorkspaceState`, `#[serde(default, skip_serializing_if = "Vec::is_empty")] pub collections: Vec<String>`; en `SeqViewState`, `pub(crate) collections: Vec<String>`; en `HomeAction`, `AddToCollection(String)`, `RemoveFromCollection(String)`.
Firmas: `pub(crate) fn collection_names(&self) -> Vec<String>` y `pub(crate) fn collection_members(&self, name: &str) -> Vec<(usize, String)>` en `app/documents.rs`; `pub fn collections_section(ui, app, action)` en `home.rs`.
Pasos: rellenar en `workspace()` y acotar en `apply_workspace()` (recortar, deduplicar, ≤ 8 por documento, ≤ 40 caracteres, descartar vacíos); sección «Colecciones» arriba del panel de proyecto (visible sin carpeta abierta): lista de nombres, al desplegar una, sus documentos; filtro por nombre de documento **o** de feature; clic en un miembro → `HomeAction::SelectTab`; botones de añadir/quitar el documento activo; los cambios marcan la sesión como sucia.
Tests: `collections_round_trip_through_the_session`, `a_repeated_or_empty_collection_name_is_dropped`, `the_panel_lists_each_collection_once`, `the_collection_filter_matches_a_feature_name`, `adding_the_active_document_to_a_collection_marks_the_session_dirty`; actualizar `default_workspace_json_has_every_field` en la misma tarea.
Límite: `shortcut: una colección es una etiqueta de los documentos abiertos; no hay colecciones vacías ni miembros que sean solo ancestros, ni orden propio dentro de la colección`.

## 9. (M) Colores de historial: procedencia por base
`CloningProvenance` guarda `vector` + `inserts` como `CloningPartRef { fragment_start, fragment_len, orientation, name, fingerprint }` y `junctions: Vec<JunctionRef { position }>` en coordenadas del producto; `OverlapProvenance` guarda `fragments[i].length` y `overlap_with_previous`; `PcrProvenance` guarda `product_len` y `tail_len` de ambos primers. Con eso se deduce la procedencia por base sin registrar nada nuevo.
Archivos: nuevo `src/analysis/ancestry.rs`, `src/ui/seqview.rs` (`rebuild_display`, `Layers`), `src/ui/colors.rs`, `src/ui/display_panel.rs`, `src/session/grsx.rs`.
Tipos/firmas: `pub struct Segment { pub range: Range<usize>, pub source: String }`; `pub fn segments(data: &DocumentData) -> Vec<Segment>`:
- `Pcr`: plantilla en `[forward.tail_len .. product_len - reverse.tail_len)` y las colas como segmentos propios con el nombre del primer.
- `Cloning` (incluye Golden Gate, Gateway, TA/GC y TOPO): longitudes acumuladas en el orden vector → insertos, contrastadas con `product_len` y con `junctions[i].position`; si no cuadran, `Vec::new()` (nada inventado).
- `Overlap`: longitudes acumuladas menos `overlap_with_previous`; el solapamiento se asigna al fragmento izquierdo (declarado).
- `Unknown`/`None`: vacío.
Pasos: `Layers::ancestry: bool` + `#[serde(default)] pub ancestry: bool` en `WorkspaceState`; activa, `rebuild_display` añade los segmentos como features **solo de visualización** (`kind = "ancestry"`, cualificador `("ancestor", nombre)`), igual que `predicted_orfs`; rama en `colors::display_color` para `kind == "ancestry"` que elige color por hash del nombre; casilla «Procedencia» junto a las demás capas; la capa se apaga tras cualquier edición del documento (no quitar este guardia).
Tests: `cloning_segments_cover_the_whole_product`, `segments_are_empty_when_the_lengths_do_not_match_the_product`, `pcr_tails_are_not_part_of_the_template_segment`, `overlap_segments_assign_the_overlap_to_the_left_fragment`, `the_ancestry_layer_adds_display_only_features`, `the_ancestry_layer_does_not_touch_the_document`, `ancestry_colours_are_stable_per_ancestor_name`.
Límite: `shortcut: solo el padre directo (no se recorre el árbol de ancestros) y solo si las longitudes cuadran con product_len; una edición posterior desplaza los tramos y por eso la capa se apaga tras editar`.

## 10. (M) Alineadores externos opcionales
Archivos: nuevo `src/analysis/external_align.rs`, `src/ui/job.rs`, `src/ui/app/jobs.rs`, `src/ui/alignment_dialog.rs`.
Tipos/firmas: `pub struct Aligner { pub binary: &'static str, pub label: &'static str }`, `pub const ALIGNERS: [Aligner; 5]` (`mafft`, `muscle`, `clustalo`, `t_coffee`, `cap3`); `pub fn found_in_path(binary: &str) -> Option<PathBuf>` (recorre `PATH`, fichero con bit de ejecución en unix, `.exe` también en Windows; sin dependencias); `pub fn run(aligner: &Aligner, inputs: &[MsaInput], cancel: &AtomicBool) -> Result<Vec<(String, String)>, String>`: directorio temporal propio, `in.fasta`, `std::process::Command`, espera con `try_wait()` + `sleep(50 ms)` comprobando `cancel` (al cancelar, `child.kill()`), lee la salida, borra el directorio y devuelve las filas.
Pasos: parsear con `formats::alignment::parse` y construir el resultado con `msa::from_aligned(rows, kind)` (la ruta de `open_alignment_path`); `MsaJob` gana `engine: Option<&'static Aligner>` y `run_msa` deriva al camino externo; selector «Motor» en el diálogo: integrado más los programas encontrados; los que faltan, deshabilitados con `trf!("{} not found in PATH", "{} no está en el PATH", …)`.
Tests: `found_in_path_detects_a_program_in_a_temporary_path`, `a_missing_aligner_is_reported_as_missing`, `external_rows_become_an_msa_result` (con un FASTA alineado de fixture, sin ejecutar nada), `the_dialog_disables_a_missing_aligner`, `cancelling_an_external_run_kills_the_child` (`#[ignore]`).
Límites: `shortcut: cap3 solo se detecta, no se importa (su salida .ace no es un alineamiento legible por los lectores actuales y no hay fichero de muestra); muscle se intenta con la sintaxis v5 (-align/-output) y, si falla, con la v3 (-in/-out); un proceso cada vez y tiempo máximo de 10 min`.

## Bloqueado: qué dato exacto hay que aportar
- **Marcadores de PM**: hoja de datos o catálogo + URL por escalera. Hasta entonces, la tarea 2 deja que el usuario los teclee.
- **Metilación real (Dam/Dcm/CpG)**: una fuente con licencia compatible con GPL que diga «blocked» por enzima. La tarea 4 deja que el usuario marque.
- **Proveedores, buffers, temperatura y actividad estrella**: catálogo citable con permiso de redistribución. La tarea 3 deja el campo editable y vacío.
- **Tablas NNDB de ARN completo**: el set de parámetros publicado (Turner 2004 / NNDB) en fichero.
- **Los 18 importadores binarios**: un fichero de muestra real por formato.
- **Puntuaciones de fidelidad de Golden Gate y de eficiencia CRISPR**: la tabla publicada.
- **1 Gbp y el techo f32 de verdad**: XL (vista y mapa a `f64`); la tarea 1 solo avisa.
- **Accesibilidad completa de los lienzos**: M-L, decisión del dueño.
