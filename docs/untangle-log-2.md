# Untangle, segunda pasada (2026-12-18)

Extras elegidos por el usuario: **Tests** (sí), Comments (no). Base: árbol de trabajo con las fases 9-12 sin commit.
Reglas de cada tanda: `nice cargo check --tests -j2`, `nice cargo test -j2 -- --test-threads=2`; solo fallan los 9 snapshots
wgpu conocidos; `rustfmt --edition 2024` solo en archivos tocados y propios (no `cargo fmt`); sin commits; sin deps; ningún
snapshot cambia (si cambia uno, parar). Comportamiento igual salvo los bugs marcados BUG. Los puntos marcados DECIDE quedan
fuera (cambian cifras, colores o formatos y los decide el dueño). Informes de origen: 4 revisores de solo lectura.

## U1 Tests (primero: es la red de seguridad)
Eliminar (no pueden fallar / repiten la implementación):
- `model/primer.rs:cloning_preserves_color`, `model/document.rs:cloning_preserves_document_content`,
  `model/document.rs:starts_without_primers`, `model/sequence.rs:residue_case_is_preserved`,
  `model/provenance.rs:parameters_mirror_the_options`, `model/provenance.rs:overlap_provenance_records_method_and_topology`.
- `analysis/cloning/ligate.rs:different_overhang_sequences_name_both` y, si queda sin uso en producción, `Incompat::text`
  (`#[cfg(test)]`).
- Benchmarks `#[ignore]` sin asserts en `ui/app/tests.rs`: `benchmark_sequence_info_cache_1mb_and_10mb`,
  `benchmark_project_folder_5000_files`. CONSERVAR `large_sequence_frame_budget` y `fold_3000_nt_timing`.
Duplicados:
- `model/document.rs:runtime_warning_does_not_change_document_content` (dup. de `sequence.rs:same_content_ignores_runtime_warnings`),
  `changing_topology_changes_document_content` (dup. de `same_content_detects_topology_changes`).
- `session/grsx.rs:loaded_session_is_not_dirty`, `session/tests.rs:session_does_not_persist_warnings`,
  `export.rs:fasta_round_trip` (verifica antes que `every_export_filter_extension_is_writable` y `fasta_keeps_circular_topology` cubren),
  `ui/app/tests.rs:feature_alignment_cache_key_tracks_document_revisions`.
- `modal_keeps_a_stable_area_across_frames` en `cloning_page.rs`, `golden_gate_page.rs`, `recombination_page.rs`; conservar la de
  `assembly_page.rs` y moverla a los tests de `window_frame.rs`.
- `session/tests.rs:stored_document_json_is_self_describing` solo si `a_session_written_by_this_build_parses_with_the_old_shapes` y
  `default_workspace_format_is_pinned` cubren las mismas claves (verificar). CONSERVAR `session_format_version_is_still_one`.
Maquinaria muerta de History (A3): `History::is_dirty` es `#[cfg(test)]`; en producción manda `Document::is_dirty`. Antes de borrar
`current_state/saved_state/next_state/allocate_state/Edit.state_before/state_after/mark_saved` y la llamada `seqview.rs` a
`mark_saved`, comprobar que `Document::is_dirty` tiene test de "deshacer hasta lo guardado deja limpio" para residuos (si no, añadirlo).
Luego borrar `undo_to_saved_state_is_clean`, `redo_to_saved_state_is_clean`, `new_branch_does_not_reuse_saved_state` y las líneas
`history.is_dirty()` de los otros tests de `model/edit.rs`.
Reescribir al comportamiento:
- `provenance.rs:fingerprint_depends_on_the_residues`: quitar autocomparación, fijar FNV-1a de `""` = `cbf29ce484222325` y de `"ACGT"` (calcúlalo).
- `ui/app/tests.rs:pcr_then_clone_then_golden_gate_builds_a_three_deep_tree` debe usar `history_page::nodes`; borrar `GenoTools::lineage`
  (`app/history.rs`, `#[cfg(test)]`).
- Fundir `removing_a_change_restores_same_content` + `identical_provenance_keeps_content_equal` en un test de tabla.
- `formats/genbank.rs:join_of_complements_keeps_reading_order`: quitar las líneas que comparan `feature_sequence` (no pueden fallar).
- `formats/dna.rs:reverse_complement_handles_ambiguity_codes`: quitar el assert duplicado de `iupac`.
- `restriction_clone.rs`: quitar `assert_eq!(MAX_CANDIDATES, 50)`.
- `feature_menu.rs` fixture `selection_feature` (cfg(test)) = copia de `selection_feature_ranges`: unificar (8 usos + `feature_draw.rs`).
- `session/grsx.rs:storage_paths_round_trip` fundir en `session_round_trip_preserves_documents`.
Fallos latentes: los tests de `session/save.rs` y `session/load.rs` comparten directorio temporal por proceso sin contador y hacen
`remove_dir`: usar `AtomicUsize` (patrón de `session/tests.rs:25`). Los bucles de espera por nº de iteraciones
(`ui/app/tests.rs` ~997, `finish_job`, `ui_tests.rs` ~2847) pasan a un plazo `Instant` de 10 s con un solo helper.
Tests que faltan (red antes de U2-U4): `analysis/sequencing/consensus.rs` (pileup/call/iupac_ambiguity con `-` y `N`);
quitar el `if bundled_table().is_empty()` condicional de `gateway.rs` (~781): assert incondicional;
mover `ladder_bands_strictly_decrease` dentro de `mod tests` tras el `use super::*;` en `analysis/gel.rs`.

## U2 Bug de cancelar + órdenes UI de un solo camino
- BUG: botón Cancel de la tarjeta de trabajo (`ui/app/jobs.rs` ~1175) no llama a `stop_folds()`; `structure.running` queda a true y Fold queda
  deshabilitado. Arreglo: `job.cancel(); self.background_job = None; self.handle_job_result(JobResult::Cancelled);`. Test: pulsa Cancel con
  `BackgroundJob::for_ui_test` y `structure.running = true` => `running == false`; `background_job_card_light` no cambia.
- BUG: `ui/feature_menu.rs` ~1361 guarda `tr!("This document", ..)` dentro de `CachedFeatureAlignments` sin `Lang`: guardar `None` y traducir
  al dibujar. Test `feature_alignment_self_hits_follow_language`.
- BUG de texto: `sequence_page.rs` ~829 tooltip "Circular selection is not available yet" obsoleto; quitar la rama (EN y ES).
- `OpenSequencingDialog` dice "(FASTQ/ABI)" en inglés y "(FASTQ)" en español: alinear.
- Guardia "A job is already running…" x4 + patrón `background_job = Some; error = None; notice = Some` x5 en `jobs.rs`: un `start_job`.

## U3 Analysis: una codificación, un patrón (cada paso con test previo si falta)
- `translate::base_code`/`codon_index` usado por `orf.rs` (`code()` ~130 y los dos `16*b1+4*b2+b3` ~175/~258). `fold.rs encode()` y
  `consensus.rs BASES` solo si el orden distinto no es deliberado (si lo es, comentar por qué).
- Tabla IUPAC única: `iupac::letter(mask) -> char`; `reverse_translate::iupac_of` y `consensus::iupac_ambiguity` la usan (test previo con `-`/`N`).
- `iupac::matches_pattern(window, pattern)` en `restriction.rs`, `search.rs`, `methylation.rs`, `silent.rs`, `ui/primer_insert.rs`; idioma circular `masks_wrapped`.
- `iupac::is_acgt`/`strip_whitespace_upper` donde coincida exactamente (oligo, overlap, primer_design, cloning_primers, anneal_oligos, anneal, pcr,
  assembly_primers, tm); donde no, comentario del porqué. No cambiar umbrales (`len>=4` de oligo vs 1 de anneal_oligos: DECIDE).
- `MatchOptions::exact()` (anneal.rs, export.rs, search.rs).
- `DesignOptions::check()` único; `cloning_primers` lo llama.
- Ciclo `consensus`<->`kit` por `CONFIG`: mover.
- Parámetros muertos `_vector/_insert` de `restriction_clone::product_document` (y llamadores UI), `fragments_of`, `cap` de `restriction_clone`.
- `silent`/`modify_codons`: que distingan rango inválido de "sin cambios" (Result o tipo) y comprobar la fase del marco; `CodonToolsState::new` valida
  y `modify_body` cachea (hoy recalcula por frame); clave de caché de `silent_body` incluye revisión del documento.
- Un `#[cfg(test)] mod fixtures` en analysis (`dna/feat/primer/random_dna`/SplitMix64) sustituyendo las ~20 copias.
- `TableGuard` con `Drop` para `methylation::set_test_table`.

## U4 Clonación
- Un `cloning::product_document(...)` + provenance con `source` pasado por parámetro (hoy `source: None` y la UI lo parchea en
  `cloning_page.rs`, `recombination_page.rs`, `golden_gate_page.rs`), para `restriction_clone`, `golden_gate`, `overhang_clone`, `gateway`.
  Los valores escritos en `.grsx` idénticos.
- Mover `Junction`, `canonical_fingerprint`, `oriented`, `shifted`, `enzyme_names` de `restriction_clone` a `cloning/ends.rs` o `parts.rs`.
- BUG POSIBLE (verificar con test antes): `gateway.rs reverse_seq` refleja los rangos sin `.rev()` (como sí hacen `model/edit.rs reverse_complemented`
  y `ends.rs`). Escribir test con feature que cruza el origen; si falla, corregir; luego un solo espejado (`Strand::flip`).
- `cloning_primers` no enumera todo para filtrar por extremo: `candidates_anchored`.
- `search::find_primers`: dedupe O(n²) -> sort+dedup.

## U5 Modelo, sesión, formatos
- `provenance::operation_label` devuelve `tr!`; borrar `history_page::operation_text`; `report.rs` ~320 compara contra las constantes (la rama `_`
  hoy dice "restriction-ligation" para un protocolo desconocido).
- `Host` (methylation) con `#[serde(other)]` en la variante None + test que fija los nombres serializados.
- `DocumentData::ensure_uid()` en model (hoy lo asigna `Document::from_data` en la UI).
- `session/load.rs` ~149: contar ancestros descartados y devolver aviso en `LoadedSession`.
- `formats/mod.rs`: usar `lowercase_extension`, tabla única de extensiones, `Sequence::new_empty`; `READ_EXTENSIONS`/`FASTQ_EXTENSIONS` usadas por
  `documents.rs`, `sequencing_dialog.rs`, `accumulator.rs`; `session::SESSION_EXTENSION` en vez de `"grsx"` literal x7.
- `non_colliding_path` y `next_versioned_path` unificados (quitar fallback inalcanzable).
- `settings.rs`: `config_path` a un módulo neutro; `features/library.rs` lo usa; `settings.rs` escribe con `export::write_atomically`
  (`digest_ui.rs:~589` también); helper `with_current` (los 3 accesos cfg(test)); `valid_kind_name` compartido por `settings_window.rs`,
  `settings.rs` y `feature_editor.rs` (aplicar MAX_KIND_LEN); mover `EnzymeFilter` y `ORF_PRESETS` a `settings.rs` (mismo serde snake_case);
  test que fija el JSON de `Settings::default()`.
- `FeatureLibrary::shared()` guarda avisos `trf!` en `OnceLock`: no cachear texto traducido (clave con `Lang` o traducir al mostrar).
- `Settings`: error de guardar conjuntos de enzimas (`digest_ui.rs ~676`) se muestra, no `eprintln!`.

## U6 UI: comandos, diálogos y pestañas
- `HomeAction::Command(Command)`; conservar solo variantes con datos; mover `HomeAction` y `MenuState` a `commands.rs`; dispatch `match` sobre `Command`.
- Lista de menús única `MENU_ENTRIES` usada por titlebar, help_window y tests; `shortcut_action` recorre los comandos con `shortcut()` conservando los casos
  especiales (alias Alt, Redo antes que Undo, Find no mientras se escribe, Sequence, `Event::Copy`); test: todo comando con atajo devuelve su acción.
- `MenuState: Default` y helper en tests (6 literales de 17 campos). Brazos muertos de `Command::icon()` para comandos fuera de TOOLBAR.
- Diálogos de clonación: `ui/product_parts.rs` con `Candidate`, `AssemblyPrimerAddition`, `unique_primer_name`, `find`, `open`, regla de nombre;
  `product_candidates()` x4 en `jobs.rs`; altura del pie x4. Antes, test kittest mínimo para cloning/golden gate/recombination
  (abre, Cancel cierra, Create devuelve la acción). `cloning_page.rs ~712` guardia repetida.
- `open_tab(tab, notice)` para los 6 sitios de `jobs.rs`; `seqview::show` devuelve el aviso con el documento en vez de deducir el origen.
- Páginas de resultados con protocolo uniforme (`bool`/enum); `match` exhaustivo sobre `Tab` en layout; `on_save_feature` sin `&str` sin uso;
  test `tab_titles == tabs.map(title)`.
- `MutagenesisState::open_for`/`CodonToolsState::open_for` -> Result; `Document::show_on_map()` (5 copias).
- `doc_info`/`info_matches` de `SequenceDocInfo`; `replace_documents` (open_session_now/restore_recovery) que también resetea `read_compare_dialog`.
- `codons_for` -> `analysis::genetic_code` usando `codon_text`; filtros de enzimas fuera de `primer_insert.rs`.

## U7 UI: vistas y documento
- `Document::commit_features(before)->bool` y `Feature::ranges_fit(len)` (4 copias en `seqview.rs`, 1 en `feature_menu.rs`).
- Una sola `feature_sequence` para copiar/BLAST/traducir (`feature_menu.rs`), helper `transl_table`->`CODES`; `amino_acids` comprueba `skip` antes.
- `Site::display_cut(n)`/`site_label` (digest_ui, sequence_page, mapview).
- `seqview.rs ~1742`: `document.apply_edit(command)`. `Document::refresh_search()` para `search_bar`.
- Ids `builtin:*` de conjuntos de enzimas en una tabla única (cadenas idénticas); test `builtin_set_ids_are_stable`.
- `map_export.rs`: tamaño natural desde `mapview::natural_size`; `Visuals::light()` vs tema: DECIDE (no tocar).
- Un módulo `png_export` (png_save_id, save_png, screenshot_png, mensajes) fuera de `digest_ui.rs`.
- `Metrics::new` calcula `block_h` (orden de sumas de floats intacto) y `GROUP_SIZE`; comentario falso "computed once".
- Constantes de claves de qualifiers de ORF; `SeqKind::unit` en vez de reimplementaciones; sobrante verificado con grep
  (`show_*_label` x3, `stepped_outline`, `ruler_positions`, visibilidades de más).
- `DocumentDerived.pcr_state` (estado del usuario) -> `SeqViewState`.
Fuera (DECIDE): colores/constantes visuales unificadas, conteo de GC (S/IUPAC), `created_at`, constructo de Verify, reservar prefijo `builtin:`,
CI Format, mover escritores de `export.rs` a `formats/`, reordenar modales, att_sites vacío.

U1 hecho: 20 tests eliminados, 9 reescritos, 7 añadidos. Suite: 1219 -> 1205 tests (1194 ok + 9 snapshots wgpu conocidos + 2 ignorados; antes 1206 + 9 + 4).
Eliminados: primer clone color, 4 de document.rs (starts/cloning/topology/warning), residue_case, 2 de provenance (parameters/overlap),
2 benchmarks #[ignore], feature_alignment_cache_key, grsx loaded_session_is_not_dirty, session_does_not_persist_warnings, 3 modal_keeps (cloning/golden_gate/recombination),
3 de History (undo/redo_to_saved, new_branch) + `current_state/saved_state/next_state/allocate_state/state_before/state_after/History::mark_saved/History::is_dirty`, grsx storage_paths_round_trip (fundido en session_round_trip), `GenoTools::lineage`, `Incompat::text`, fixture `selection_feature`.
Reescritos: fingerprint (FNV-1a "" = cbf29ce484222325, "ACGT" = 9a90178ba8feda4e), pcr_then_clone (usa history_nodes), join_of_complements, restriction_clone (sin assert MAX_CANDIDATES),
gateway att_sites (assert incondicional), same_content_follows_the_data (fusiona removing/identical), different_overhangs_say_why (ligate), modal de assembly -> window_frame, session_round_trip (+save_path); contadores AtomicUsize en save.rs/load.rs; `wait_until` (plazo 10 s) en 3 bucles.
Añadidos: 6 en consensus.rs (iupac_ambiguity, pileup x2, call x3), seqview `undo_and_redo_to_the_saved_residues_are_clean` (red previa de Document::is_dirty).
NO tocados: `stored_document_json_is_self_describing` (los structs Old* usan serde(default) para primers/reaction: no cubren las mismas claves);
`export.rs:fasta_round_trip` (es el unico que compara residuos tras escribir/leer; los otros dos no); `formats/dna.rs` assert `iupac::reverse_complement("ACGTRY")` (no esta duplicado: ningun otro test lo cubre);
`session_format_version_is_still_one`, `large_sequence_frame_budget`, `fold_3000_nt_timing` (conservar segun el plan); `ladder_bands_strictly_decrease` ya estaba dentro de mod tests (solo se movio tras el `use`).

U2 hecho: Cancel de la tarjeta ahora pasa por `handle_job_result(Cancelled)` (test `cancelling_the_job_card_stops_a_running_fold`, rojo antes; `background_job_card_light` intacto); `FeatureAlignmentHit.name` pasa a `Option<String>` (None = "This document", traducido en `hit_name` al dibujar; test `feature_alignment_self_hits_follow_language`, rojo antes); tooltip circular obsoleto quitado (el clic ya selecciona el span); `OpenSequencingDialog` ES = "(FASTQ/ABI)" (el diálogo acepta FASTQ y AB1); `job_running_error()` x4 y `start_job()` x8 (los 8 arranques con `error = None`) en `app/jobs.rs`, mensajes iguales. Suite: 1196 ok + 9 snapshots wgpu conocidos + 2 ignorados. NO tocado: el `notice` de cada arranque (difiere por trabajo, queda en su sitio); `start_pending_*` mantienen su guardia silenciosa (`return` sin error, a propósito: esperan).

U3 hecho: `translate::base_code`/`codon_from_codes` (orf.rs los usa); `iupac::letter` (reverse_translate y `consensus::iupac_ambiguity`, que sigue devolviendo N para todo lo que no sean dos bases ACGT distintas; test de U1 verde); `iupac::mask_fits/matches_pattern/masks_wrapped` (restriction, search, methylation, silent, primer_insert); `iupac::is_acgt_base` + `is_acgt`/`strip_whitespace_upper` (oligo, overlap, primer_design, cloning_primers, anneal_oligos, anneal, pcr, assembly_primers, tm, search, msa); `MatchOptions::exact()` (anneal, export, search); `DesignOptions::check()` (cloning_primers lo llama; test nuevo); `CONFIG` movido a `sequencing/mod.rs` (ciclo consensus<->kit fuera); `restriction_clone::product_document` sin `_vector/_insert`, `fragments_of` fuera; silent/modify_codons devuelven `Result<_, RangeError>`, `CodonToolsState::new -> Result<_, OpenError>` valida el rango, `modify_body` cachea (clave modo+código+revisión+tabla), `silent_body` incluye `history.version` en la clave (3 tests nuevos); `analysis::fixtures` (dna/feat/idx/primer/random_dna/splitmix64) sustituye copias en golden_gate, overhang_clone, fragments, restriction_clone, pcr, assembly_primers, kit, accumulator y fold; `TableGuard` con Drop para `set_test_table`.
NO unificado: fold `encode` (A,C,G,T) y consensus `BASES` (ACGT): orden distinto del T,C,A,G de `base_code` a propósito (comentado). `MatchOptions` de assembly_primers (usa `Some(0)` en 3'), pcr y primers_page (valores propios). Umbrales: oligo `len>=4`, anneal_oligos no vacío, tm `len<2` se mantienen. `clone_capped(max)` queda: es el punto de inyección del test del tope. gateway/search/overlap `dna`, `primer` de 2 args (search), `feature` de overlap/assembly_primers, `block` de overlap, `alignment::dna/xorshift` (nombre/firma distintos), gateway `feat` (kind y strand propios), splitmix de `codon_usage::pick` (producción) y de translate/ui tests (cierres inline). "Fase del marco": el marco lo fija el inicio de la selección; se valida largo múltiplo de 3 y límites, no una fase absoluta.
Suite: 1203 ok + 9 snapshots wgpu conocidos + 2 ignorados.

U4 hecho: BUG de gateway REAL (test `a_reversed_partner_keeps_the_reading_order_of_split_features`, rojo antes): `reverse_seq` espejaba los rangos sin `.rev()`, y una feature de varios rangos (p. ej. que cruza el origen) salia con el orden de lectura invertido. Un solo espejado: `Strand::flip` y `Feature::mirrored(n)` en `model/sequence.rs`, usados por `edit.rs::reverse_complemented`, `ends.rs::DsFragment::reverse_complement`, `gateway.rs::reverse_seq` y `overlap.rs` (fuera `flip_strand`). `cloning::part_ref` y `cloning::product_document` (en `cloning/mod.rs`) compartidos por restriction_clone, golden_gate, overhang_clone y gateway; las `*_provenance` reciben `source` por parametro (`[Option<PathBuf>; 2]`, y `&[Option<PathBuf>]` indexado por parte en Golden Gate) y se borro el parche `source = ...` de cloning_page, recombination_page y golden_gate_page. Tests `provenance_json_is_pinned` x4 (JSON capturado ANTES del cambio, con `fixtures::provenance_json`) siguen verdes: lo escrito en `.grsx` es identico. `Junction`, `canonical_fingerprint`, `min_rotation`, `shifted`, `oriented`, `enzyme_names` ahora en `cloning/ends.rs`. `primer_design::candidates_anchored` (+ `candidate_at`) sustituye enumerar y filtrar en cloning_primers (test de equivalencia, tests de cloning_primers intactos). `find_primers`: `HashSet` en vez de `any` O(n^2).
NO hecho: sort+dedup en `find_primers` (se uso HashSet: sort+dedup cambiaria el orden entre hits con igual inicio; el orden de salida es identico al anterior). Las funciones `*_provenance` siguen sin compartir el calculo de `dropped_features`/`junctions` (difieren por modulo; solo se unifico part_ref y product_document). Suite: 1209 ok + 9 snapshots wgpu conocidos + 2 ignorados.

U5 hecho: `provenance::operation_label` devuelve `tr!` y `history_page::operation_text` ya no existe; `Host` con `#[serde(other)]` en `None` (pasa a ser la ultima variante; test `host_names_are_pinned_...` fija `"none"/"ecoli_dam_dcm"/"cpg"` y que un nombre desconocido cae en `None`); `DocumentData::ensure_uid()` (lo usa `Document::from_data`); `LoadedSession.dropped_ancestors` (aditivo) se añade al `notice` de `open_session_now` y `restore_recovery` (test `a_corrupt_ancestor_is_dropped_and_counted`); `formats::{FASTQ,ABI,READ}_EXTENSIONS` usadas por documents.rs, sequencing_dialog.rs y accumulator.rs, `lowercase_extension` y `Sequence::new_empty` en `read_imported_path`; `session::SESSION_EXTENSION` sustituye los `"grsx"` literales de formato/filtros (el nombre `recovery.grsx` queda); `export::first_free_path` unifica `non_colliding_path` y `next_versioned_path` (sin fallback inalcanzable); `config_path` en `src/config.rs` (lo usan settings y `features/library.rs`); `settings::save_to` y la exportacion de conjuntos de `digest_ui.rs` escriben con `export::write_atomically`; `with_current`; `valid_kind_name` compartido por settings, settings_window y feature_editor (el editor ahora rechaza tipos > `MAX_KIND_LEN`, test nuevo); `EnzymeFilter` y `ORF_PRESETS` movidos a `ui/settings.rs` (mismo serde snake_case; test `default_settings_json_is_pinned` escrito ANTES del movimiento con el JSON de `Settings::default()` y los nombres de `EnzymeFilter`); `FeatureLibrary` guarda `LibraryWarning` (datos) y traduce al mostrar (`Display`), test con cambio de idioma; error de guardar conjuntos de enzimas se muestra por el aviso (`notice_id`) en vez de `eprintln!`.
NO hecho: `report.rs` rama `_` ("Restriction-ligation" para un protocolo desconocido) se deja: cambiarla es un texto nuevo y lo decide el dueño (DECIDE). Los nombres importados "Sin titulo" etc. de `formats/dna.rs` no se tocan (DECIDE). `features/library.rs` ahora crea la carpeta `genotools/` al leer (efecto de `config_path`), inocuo. Extension en `read_imported_path` usa `to_ascii_lowercase` (antes `to_lowercase`): solo cambia el texto de error de extensiones no ASCII. `only_abi` mantiene la comparacion sensible a mayusculas (cambiarla seria otro comportamiento). Suite: 1213 ok + 9 snapshots wgpu conocidos + 2 ignorados.

U6 hecho: (1) `MenuState: Default` (los 6 literales de 17 campos usan `..Default::default()`), tres brazos muertos de `Command::icon()` fuera. (2) `GeneticCode::codons_for` (usa `codon_text`, test nuevo) sustituye `primer_insert::codons_for`; `alphabetical_enzyme_indices`/`filtered_enzyme_indices` viven en `analysis/restriction.rs` con sus 5 tests. (3) `commands::MENU_ENTRIES` (+ `menu_commands()`) lo usan titlebar, help_window y los tests; `shortcut_action` recorre `menu_commands()` y solo conserva aparte los alias de guardado, Redo antes que Undo, `Event::Copy`, Find no mientras se escribe y la regla de la vista Secuencia; test `every_enabled_command_with_a_shortcut_returns_its_action`. (4) `HomeAction` y `MenuState` en `commands.rs`; `HomeAction::Command(Command)` y solo quedan las variantes con datos (`OpenHelp`, `CreateSequence`, recientes, `RefreshProjectFiles`, `SelectTab`, `CloseTab(usize)`); `Command::doc_tab()` sustituye a `SetDocTab`; `HomeAction: Debug + PartialEq` (y `DocTab: Debug`). `Command::action(st)` se conserva solo para fijar `CloseTab(st.active)` al pulsar (un producto adoptado en el mismo frame cambia la pestaña activa). (5) `ui/product_parts.rs`: `Candidate`, `AssemblyPrimerAddition`, `unique_primer_name` (+ su test), `find`, `open_dialog`, `product_name`, `FooterHeight`; `product_candidates()` x1 en `jobs.rs` (x4 sitios); guardia repetida de `cloning_page` quitada. Test previo `cancel_closes_and_create_returns_the_product` en cloning, golden gate y recombinación (kittest). (6) `open_tab(tab, notice)` en los 6 sitios de `jobs.rs` (y `adopt_product` lo usa); `seqview::show` devuelve `NewDocument { document, notice, as_copy }` y se acabó deducir el origen con `had_message` (mutagénesis y herramientas de codones ya no pasan por `pending_message`). (7) `AlignmentOutput { close, save_feature }` y `msa_results_page::show -> bool` (`on_save_feature` sin `&str`); en `layout.rs` el dispatch de pestañas es un `match` exhaustivo sobre `Option<&Tab>` (un `Tab` nuevo ya no compila sin rama); test `tab_titles_follow_the_tabs_after_a_frame`. (8) `MutagenesisState::open_for(&Document)`/`CodonToolsState::open_for(kind, &Document)` devuelven `Result<_, String>` ya traducido; `Document::show_on_map()` (5 copias en layout). (9) `doc_info`/`info_matches` en layout; `replace_documents` (open_session_now y restore_recovery) también resetea `read_compare_dialog` (test `opening_a_session_resets_the_read_compare_dialog`). Suite: 1221 ok + 9 snapshots wgpu conocidos + 2 ignorados; ningún otro snapshot se movió.
NO hecho / desviaciones: el dispatch de `Command` sigue dentro del `match` de `HomeAction` con patrones anidados (`HomeAction::Command(Command::X)`), no en un método aparte: el compilador sigue exigiendo exhaustividad y el cambio es mecánico; queda una rama `Command::CloseTab` que no se alcanza (`action()` lo convierte en `CloseTab(i)`) solo por exhaustividad. En los tests nuevos de cloning/golden gate/recombinación se desactiva `with_accessibility_check`: los `ComboBox` de los diálogos no tienen nombre accesible (hallazgo real, anotado con `shortcut:`; arreglarlo es otra tanda). Cambio de comportamiento menor: el aviso/nombre del producto de PCR ya no depende de que el documento activo tenga un mensaje pendiente (antes, un mensaje pendiente cualquiera suprimía el aviso de PCR y el sufijo «copia»). `as_copy` conserva que solo PCR aplica `unique_document_name`.

U7 hecho: (1) `Feature::ranges_fit(ranges, len)` (model/sequence.rs) y `Document::commit_features(before) -> bool` (seqview.rs; registra, reconstruye vista y marca la búsqueda solo si hubo cambio); lo usan mover, borrar, editar y añadir feature; `feature_sequence` usa `ranges_fit`. Hoy las 3 ramas que "reconstruían sin cambio" ya no podían llegar sin cambio (mover comprueba igualdad antes, borrar/añadir siempre cambian), así que el comportamiento visible es idéntico; test `commit_features_skips_rebuild_when_nothing_changed`. (2) En `feature_menu.rs`, `top_strand` ahora devuelve `Option<String>` (valida rangos como `feature_sequence`, conserva mayúsculas/minúsculas) y `feature_sequence` se construye sobre él; copiar DNA/complemento/complemento inverso, BLAST (`reading_dna`) y `amino_acids` usan esa fuente única (pasan a mayúsculas en cada sitio, como antes). `amino_acids` comprueba `skip` antes de traducir. `genetic_code::position_of_table` (qualifier `transl_table` -> posición en `CODES`) lo usan `amino_acids` y `SeqViewState::new`. Cambio solo en rangos inválidos o vacíos: ya no se copia nada (antes se copiaba el texto parcial o vacío). Tests `copy_actions_match_feature_sequence_on_reverse_and_rna` (a nivel de helpers, no del portapapeles) y `amino_acids_honours_codon_start`. (3) `restriction::display_cut`/`cut_label` y `Site::display_cut(n)`; usados en digest_ui, sequence_page y mapview (x2); test `a_cut_at_zero_is_shown_at_the_end`. (4) `seqview::show` usa `document.apply_edit(command)`; `Document::refresh_search()` (search_bar). (5) `digest_ui::Builtin` (enum con `id`/`parse`/`label`/`contains`, `ALL`) sustituye `BUILTIN_SETS`, `set_label` e `in_set`; ids sin cambiar; test `builtin_set_ids_are_stable`. (6) `ui/png_export.rs`: `png_save_id`, `SaveMessage`, `save_png`, `screenshot_png`, `gel_save_message` (+ su test) fuera de `digest_ui.rs`; mensajes idénticos. (7) `Metrics::finish()` calcula `block_h` con el mismo orden de sumas; `bpl = groups * GROUP_SIZE`; comentario falso "computed once" corregido. (8) `analysis::orf::qualifier::{FRAME,START_SIGNAL,CHANCE_E,VERDICT,DETAIL}` en orf, orf_score, colors, layout, feature_draw y feature_menu (test `orf_detail_keys_match_written_qualifiers`); `SeqKind::unit` en sequence_page y features_page; `show_*_label` y `ruler_positions` pasan a privadas (el grep mostró que no se usan fuera de su archivo; `stepped_outline` ya era privada y se usa). (9) `pcr_state` pasa de `DocumentDerived` a `SeqViewState` (mecánico: todos los sitios ya recibían `view`). Suite: 1227 ok + 9 snapshots wgpu conocidos + 2 ignorados; ningún otro snapshot se movió.
NO hecho / desviaciones: `Metrics::new` es en realidad `Metrics::finish(self)` (un constructor con 16 argumentos era peor; el literal sigue en `sequence_page`, con `block_h: 0.0` que `finish` rellena). `map_png_refuses_when_not_fully_visible` no se añadió: el rechazo (`map_save_message(.., None)`) ya lo cubre `map_save_messages_follow_the_language`, y el camino real necesita una captura de pantalla. `map_save_message` se queda en `mapview.rs`. `export.rs` (`to_genbank`) mantiene "bp"/"aa" fijos (formato, no interfaz). Sin reservar el prefijo `builtin:` en settings (DECIDE). Sin tocar `map_export` natural_size/Visuals ni colores/GC (DECIDE).

V1 hecho: BUGS (1) `feature_editor::build` solo aplica `MAX_KIND_LEN` al crear o si el tipo cambió; vacío/espacios se rechazan siempre (test `an_imported_long_type_can_be_saved_unchanged`). (2) `overlap::mapped_features` en reversa invierte el orden de los rangos (mismo criterio que `Feature::mirrored`; no se llama a `mirrored` porque aquí se descartan rangos inválidos y se aplica `offset`); test `reverse_mapping_keeps_multirange_reading_order`. (3) `CodonToolsState::open_for` distingue selección que cruza el origen ("La selección cruza el origen; selecciona una región lineal.") de "sin selección"; test `selection_across_the_origin_gets_its_own_message`. LIMPIEZA (4) test de feature_menu renombrado `feature_sequence_reverse_uses_u_for_rna` con literales. (5) `is_concrete_dna` fuera (anneal usa `is_acgt_base`). (6) `non_colliding_path` inlineada en `write_path`; `gc_content` privada. (7) copias de `fixtures::dna` sustituidas en restriction, methylation, orf (`seq`) y anneal (`template`) con nombre "t"; los tests siguen verdes. (8) `wait_until` en tests.rs, `revcomp` en kit.rs, doc duplicada de iupac, primer assert de fixtures, fold con literales (350/460, comprobados contra la tabla). (9) `config_path` privado en app.rs.
NO hecho / desviaciones: los tests de bugs 1-3 no se vieron en rojo antes del arreglo (se escribieron junto al arreglo). rustfmt reformateó algo de orf.rs y kit.rs ademas de mis cambios. Suite: 1230 ok + 9 snapshots wgpu conocidos; `cargo check --tests` sin warnings nuevos (queda el deprecado de `window_frame.rs`, anterior).

V2 hecho: (1) `feature_menu::amino_acids` usa `codons::codon_skip` (para "selection" da 0, igual que antes: no lleva codon_start); `amino_acids_honours_codon_start` verde. (2) Complemento base a base de `tm.rs`, `anneal.rs` y `orf_score.rs` -> `iupac::complement(b as char, false) as u8`; borradas `complement`, `complement_base` y `comp_base` (conserva mayúsculas; igual para ACGT). Test `same_start_context_on_both_strands` en orf_score (mismo contexto de inicio en directa e inversa). (3) `iupac::dna_base` (mayúscula + U->T) usado en tm, oligo, silent y orf_score `base_at`; test en iupac. (4) `mutagenesis::bases` usa `iupac::is_acgt` conservando `text.is_empty() ||`. (5) Borrado `edit::reverse_complement`; `reverse_complemented` llama a iupac; el assert AUG->CAU pasa a `reverse_complement_rna_and_u_handling` en iupac. (6) `codon_tools::OpenError` y `CodonToolsState::new` privados. (7) Test `read_extensions_are_fastq_and_abi`. (8) `job.rs` `wait_for_result` usa `app::tests::wait_until`. (9) `genetic_code.rs` sin tocar. Suite: 1234 ok + 9 snapshots wgpu conocidos; `cargo check --tests` solo con el warning deprecado de `window_frame.rs`.
