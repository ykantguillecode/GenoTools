# Fase 14: lo que queda de la revisión de paridad (plan secuencial)

Verificado contra `src/` el 2026-12-22. Ya están hechos (no rehacer): atajos globales, Ctrl+1..6, menú Ayuda, isoesquizómeros, primers de clonación, "verificar contra construcción", nota del límite de búsqueda de proteína, salvedad dentro del Newick, nombres PHYLIP desambiguados, PNG del gel con aviso y estados vacíos de Features/Primers/Enzimas/Historial.

Reglas para todas las tareas: texto visible con `tr!`/`trf!`/`trn!`; tests con `egui_kittest` (`context.run_ui` o `Harness` + `crate::ui::fonts::setup`) y **sin snapshots nuevos**; todo cambio del documento por `History`; `.grsx` solo aditivo con `#[serde(default)]` y sin subir `SESSION_FORMAT_VERSION`; `nice cargo check --tests -j2` y `nice cargo test -j2 -- --test-threads=2 --skip ui::app::ui_tests` tras cada tarea; `rustfmt --edition 2024` solo en los archivos tocados; `nice cargo clippy -j2 --all-targets -- -D warnings` limpio. Una tarea cada vez, de menor a mayor riesgo.

## 1. (S) Literales sin `tr!` y botón "Behind"
Archivos: `src/ui/digest_ui.rs` (`label("PCR:")`), `src/ui/primers_page.rs` (`"Oligo"`, `"Na⁺/K⁺"`), `src/ui/window_frame.rs` (`ui.button("Behind")`, resto de depuración).
Pasos: envolver en `tr!` (`tr!("Oligo","Oligonucleótido")`, `tr!("Na⁺/K⁺","Na⁺/K⁺")`, `tr!("PCR:","PCR:")` si el término no cambia); borrar el botón "Behind" tras comprobar que nada lee su respuesta.
Tests: `primers_table_headers_follow_the_language` (con `i18n::set_lang` y vuelta a `Lang::En`), `window_frame_has_no_debug_button`.

## 2. (S) Guardar marcos de lectura y colores de base en el `.grsx`
Archivos: `src/session/grsx.rs`, `src/ui/seqview.rs` (`workspace()`, `apply_workspace()`).
Tipos: en `WorkspaceState`, `#[serde(default)] pub frames: u8` y `#[serde(default)] pub base_colors: u8` (índices). `FrameMode::{to_index,from_index}` y `BaseColors::{to_index,from_index}` (desconocido → `Off`).
Pasos: rellenar en `workspace()`, restaurar acotando en `apply_workspace()`; descartar `base_colors` si no está en `BaseColors::for_kind(kind)`.
Tests: `workspace_round_trips_frames_and_base_colors`, `unknown_frame_index_falls_back_to_off`, `protein_colours_are_dropped_on_a_dna_document`; actualizar `default_workspace_json_has_every_field` en la misma tarea.

## 3. (S) Recuento del conjunto de enzimas en la barra de estado
Archivos: `src/ui/digest_ui.rs` (`set_label`, `in_set`), `src/ui/status_bar.rs` (quitar el `shortcut:`).
Firma: `pub(crate) fn set_counts(set: Option<&str>, user: &[EnzymeSet], counts: &[usize]) -> (usize, usize)` (cortan, total). Reusa `in_set`.
Pasos: función + test; añadir `trf!("{} · {}/{}", …)` tras el nombre del conjunto, pasando el slice de counts.
Tests: `set_counts_counts_only_enzymes_in_the_set`, `set_counts_is_zero_without_sites`, `the_status_bar_shows_the_set_count`.

## 4. (S) Nombre y descripción del documento por `History`
Archivos: `src/model/edit.rs` (`Edit`, `record_meta_change`, `undo`, `redo`, `is_meta_only`), `src/ui/seqview.rs`, `src/ui/info_panel.rs`.
Tipos: campo `title: Option<[(String, String); 2]>` en `Edit` (no se serializa).
Pasos: capturar `(name, description)` antes de dibujar el panel igual que `meta_before`; comparar en `record_meta_change`; aplicar en undo/redo; fusionar pulsaciones seguidas para no dejar un paso por tecla.
Tests: `renaming_the_document_is_undoable`, `editing_the_description_is_undoable`, `consecutive_description_keystrokes_are_one_undo_step`, `a_no_op_rename_records_nothing`.

## 5. (S) Cortar y Pegar como comandos
Archivos: `src/ui/commands.rs`, `src/ui/shortcuts.rs`, `src/ui/icons.rs`, `src/ui/app/layout.rs`.
Tipos: `Command::{Cut, Paste}`, `shortcuts::{CUT, PASTE}`.
Pasos: `enabled` según selección/documento editable; consumir `Event::Cut`/`Event::Paste` en `shortcut_action` solo si `st.tab != Some(DocTab::Sequence)` (como ya se hace con Copy); despachar por el mismo camino de edición que `edit_input.rs` (vía `History`).
Tests: `cut_and_paste_are_in_the_edit_menu`, `paste_on_the_map_tab_inserts_once`, `cut_outside_the_sequence_tab_is_undoable`; siguen pasando `menu_labels_are_unique` y `menu_shortcuts_are_unique`.

## 6. (S) Make Protein desde la hebra inversa
Archivos: `src/ui/app/documents.rs` (`create_protein_document`), `src/ui/commands.rs`, `src/ui/app/layout.rs`.
Firma: `fn create_protein_document(&mut self, reverse: bool)`; `Command::MakeProteinDocumentReverse`, etiqueta `tr!("Make protein document (reverse strand)", "Crear documento de proteína (hebra inversa)")`.
Pasos: con `reverse`, complemento inverso con el helper existente de `model::sequence`; nombre con `trf!("{} (protein, reverse)", "{} (proteína, inversa)", …)`.
Tests: `protein_document_from_the_reverse_strand_translates_the_complement`, `reverse_protein_document_gets_its_own_name`, `reverse_make_protein_is_refused_on_a_protein_document`.

## 7. (M) Tabla de uso de codones desde los CDS del documento
Archivos: `src/analysis/codon_usage.rs`, `src/ui/codon_tools.rs`, `src/ui/settings.rs`.
Firma: `pub fn weights_from_cds(sequence: &Sequence, code: &GeneticCode) -> Result<(CodonWeights, usize), String>` (pesos y codones contados; error traducido si no hay CDS o hay menos de 100 codones).
Pasos: recorrer features CDS (join y cruce de origen), codones completos de la hebra correcta, contar y normalizar como `rscu`; botón `tr!("Build from this document's CDS…", "Calcular desde los CDS de este documento…")` que guarda una `CodonTable` en ajustes respetando `MAX_CODON_TABLES`.
Tests: `weights_from_cds_counts_only_complete_codons`, `weights_from_cds_uses_the_reverse_strand_of_a_complement_feature`, `weights_from_cds_rejects_a_document_without_cds`, `weights_from_cds_warns_about_too_few_codons`, `the_codon_tool_offers_building_a_table_from_the_document`.

## 8. (M) Round-trip de primers al importar GenBank/EMBL
Archivos: `src/formats/genbank.rs`, `src/formats/embl.rs`, `src/formats/mod.rs`, `src/export.rs` (`with_primer_features`), `src/model/primer.rs`.
Firma: `pub fn primers_from_features(sequence: &mut Sequence) -> Vec<Primer>`: convierte las `primer_bind` con `/note` que empieza por `"sequence: "` en `Primer` y las quita; las ajenas se dejan.
Pasos: llamarla al final de la importación de GenBank y EMBL; de-duplicar por (nombre, secuencia); no tocar `.dna` ni GFF3.
Tests: `exported_primers_come_back_as_primers`, `a_foreign_primer_bind_stays_a_feature`, `one_primer_with_two_sites_is_imported_once`, `primer_tail_survives_the_round_trip`.

## 9. (M) Clonación por restricción con más de un inserto
Archivos: `src/analysis/cloning/restriction_clone.rs`, `ligate.rs`, `src/ui/cloning_page.rs`.
Firma: `restriction_clone(vector: &Fragment, inserts: &[Fragment], options: &CloneOptions)`; el caso de un inserto es el mismo camino.
Pasos: ordenar por compatibilidad de extremos; error traducido si el orden no es único; límite de 4 con `shortcut: hasta 4 insertos, subirlo si alguien lo pide`; lista de insertos en la UI; actualizar el aviso de "no se cubre".
Tests: `two_inserts_ligate_in_the_only_possible_order`, `ambiguous_insert_order_is_an_error`, `a_single_insert_still_works`, `more_than_four_inserts_is_refused`, `the_cloning_page_lists_two_inserts`.

## 10. (M) Imprimir la vista Secuencia
Archivos: `src/ui/svg_writer.rs`, nuevo `src/ui/sequence_svg.rs`, `src/ui/map_export.rs`, `src/ui/commands.rs` (`Print`).
Firma: `pub fn sequence_svg(sequence: &Sequence, view: &SeqViewState, width_px: f32, chars_per_line: usize) -> String`.
Pasos: paginar por líneas con regla, dos hebras y nombres de feature; `Print` según la pestaña activa, reutilizando el PDF temporal; declarar el límite en el diálogo.
Tests: `sequence_svg_has_one_block_per_line`, `sequence_svg_marks_feature_names`, `printing_the_sequence_tab_builds_a_pdf`, `print_is_disabled_without_a_document`.

## 11. (M) Documento de gel guardable con varios carriles
Archivos: `src/analysis/gel.rs`, `src/ui/digest_ui.rs`, `src/session/grsx.rs`.
Tipos: `#[serde(default)] pub gel_lanes: Vec<StoredLane>` en `WorkspaceState`, `StoredLane { doc_uid: String, enzymes: Vec<String> }`.
Pasos: guardar por carril documento y enzimas, restaurar al abrir; carril cuyo documento falta → descartado con aviso.
Tests: `gel_lanes_round_trip_through_the_session`, `a_lane_pointing_at_a_missing_document_is_dropped_with_a_warning`, `each_lane_keeps_its_own_enzymes`.

## 12. (M) Accesibilidad mínima de los lienzos
Archivos: `src/ui/seqview.rs`, `src/ui/mapview.rs`, `src/ui/chromatogram_viewer.rs`.
Pasos: `widget_info` con nombre y resumen traducido (longitud, selección, feature), foco, flechas mueven el cursor y `Shift+flecha` amplía la selección con el camino existente. Comentario `shortcut: solo resumen y cursor, añadir navegación por features si hay usuarios de lector de pantalla`.
Tests: `the_map_canvas_exposes_a_label`, `the_sequence_canvas_takes_focus_and_moves_the_caret`, `shift_arrow_extends_the_selection_on_a_focused_canvas`.

## Bloqueado (no entra en la fase 14)
Marcadores de PM sin fuente, proveedores y conjuntos "por compañía", metilación que bloquee de verdad, los 18 importadores binarios, buffers/temperatura/actividad estrella, ARN completo, Collections, colores de historial, aligners externos, 1 Gbp y techo f32, numeración de traducciones y salto ribosómico. Cada uno espera un dato, una licencia o una decisión del dueño (ver tabla B de la revisión).
