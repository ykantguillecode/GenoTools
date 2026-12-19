# Spec de la fase 12: ítems pequeños

Plan de Opus (2026-12-18). Tareas T90-T97, un ítem por tarea, en este orden. Mismas reglas. `.grsx` sin cambios.

## Decisiones
- **Higiene de snapshots: solo documentación.**
  - No se regenera nada; `UPDATE_SNAPSHOTS=1` solo a petición del dueño.
  - Los `.new`/`.diff`/`.old` ya están en `.gitignore`.
  - `kittest.toml` (`threshold` / `max_failed_pixels` por SO) queda como opción para el dueño, no como arreglo.
  - `tests/snapshots/display_panel_compact_light_600x400.png` está modificado y sin commit desde la fase 9: lo decide el dueño.
- **CI:** primero Linux en verde, luego la matriz.
  - Las cinco ejecuciones recientes fallan en el paso Test. El log ya no está disponible, así que la causa está **sin verificar**.
  - Hipótesis: `.wgpu()` crea el dispositivo al construir la Harness (`egui_kittest-0.37.0/src/wgpu.rs` l.85-106, `create_render_state` inmediato), así que todo test de `ui::app::ui_tests` (todos usan `snapshot_harness`) necesita un adaptador, y en Ubuntu sin `mesa-vulkan-drivers` no lo hay.
  - Por eso los snapshots corren en un solo runner y el resto en los tres.
- **Anillar oligos:** `Sequence` no guarda voladizos. Se calculan con `cloning::ends::{DsFragment, End}` y se crea un documento de la unión con features de voladizo y un aviso.
- **Buscar primers:** el modo Primer solo aparece si el documento tiene primers, para no mover `search_compact_light` (uno de los 9).
- **Tipos de feature propios:**
  - en `Settings`, no en `.grsx`;
  - `feature_color` lee con un accesor prestado (`settings::current()` clona todo `Settings`, y llamarlo por feature y por frame sería caro);
  - hay snapshots `settings_general_light_900x600`, `settings_primers_*`: **no se añade sección a General ni a Primers**; se añade una sección nueva `Features` que ningún snapshot abre.
- **Colorear secuencias:**
  - estado de vista no persistido;
  - por defecto Off, conservando la galería única de hoy;
  - tests de funciones puras en vez de "un snapshot por esquema" (choca con "sin snapshots nuevos");
  - el combo va al **final** del panel de visualización.
- **Marcadores de gel: no se añade ninguno.** No pude verificar tamaños publicados: neb.com devolvió 403 y el segundo intento lo bloqueó el modo automático. Se documenta lo que hace falta. Los 6 marcadores actuales de `gel.rs` l.44-63 no citan fuente; queda anotado.

## Tareas

- **T90 Higiene de snapshots (docs).**
  - En la fase 12 del plan, sustituir "must be reviewed and regenerated" por el estado: los 9 nombres, la causa (dependen de la máquina y del adaptador wgpu), el comando de regeneración para el dueño (`UPDATE_SNAPSHOTS=1 nice cargo test -j2 ui::app::ui_tests -- --test-threads=2`), la opción `kittest.toml` y el PNG pendiente de la fase 9.
  - En CLAUDE.md, una línea remitiendo a esa sección. Sin código.
- **T91 CI.**
  1. Ver la causa: `gh run view --job 147765964839 --log | grep -nE "panicked|FAILED|adapter|test result"`. Si el log caducó, lanzar `gh workflow run` en una rama o leer el log de la primera ejecución nueva.
  2. `ci.yml`, job `test` con `strategy.matrix.os: [ubuntu-latest, windows-latest, macos-latest]`:
     - dependencias GTK solo con `if: runner.os == 'Linux'`;
     - en Windows, `git config --global core.autocrlf false` **antes** del checkout (si no, los fixtures de texto llegan con CRLF);
     - test con `cargo test --quiet -- --skip ui::app::ui_tests`;
     - Format y Clippy solo en Linux.
  3. Job `snapshots` en `ubuntu-latest` que instala `mesa-vulkan-drivers` y ejecuta `cargo test --quiet ui::app::ui_tests` con `continue-on-error: true` hasta que el dueño regenere.
  4. Arreglar lo que falle en Windows/macOS. Ningún `#[cfg]` de salto sin `shortcut:`. Hay rutas `/tmp/...` en tests (`digest_ui.rs` l.1203, `mapview.rs` l.1647, `report.rs` l.587) que conviene revisar.
  - Sin tests de Rust nuevos; la verificación es la ejecución en verde. Actualizar `actions/checkout@v4` solo si el aviso de Node 20 llega a fallar.
- **T92 Buscar primers.**
  - `analysis/search.rs`: `Mode::Primer` y `pub fn find_primers(seq: &Sequence, primers: &[Primer], query: &str) -> Vec<Hit>`. Un primer cuenta si su nombre contiene la consulta (sin distinguir mayúsculas) o si su `sequence` contiene la consulta en mayúsculas.
  - Sus sitios salen de `anneal::find_matches` exacto sobre `binding_region()`, en ambas direcciones, con `forward = direction == Forward`, ordenados por `start` y sin duplicados.
  - `refresh` gana `primers: &[Primer]`; su único llamador es `search_bar.rs` l.26.
  - El botón "Primer" en `search_bar.rs` l.63 solo aparece si `!document.data.primers.is_empty()`.
  - Tests: `primer_is_found_at_its_binding_site_by_name`, `primer_is_found_by_sequence_on_the_reverse_strand`, `primer_hits_wrap_the_origin`, `empty_query_finds_no_primer`, `primer_mode_appears_only_with_primers` (Harness).
- **T93 Anillar dos oligos.**
  - `analysis/cloning/anneal_oligos.rs`: `pub const MIN_OVERLAP: usize = 4;` y `pub fn anneal_oligos(top: &str, bottom: &str) -> Result<DsFragment, String>`. Ambos en 5'→3', solo ACGT.
  - Se prueban todos los desplazamientos de `revcomp(bottom)` frente a `top` con complementariedad exacta en el solape y se toma el solape más largo. Error si hay empate en el máximo, si el solape es menor que el mínimo o si hay bases no ACGT.
  - Unión de ambas hebras; `top`/`bottom` como rangos; `parent = "annealed"`.
  - Documento: ADN lineal con la unión, una `misc_feature` por cada voladizo (nombre de `End::label`) y aviso visible: `tr!("Documents store both strands: the single-stranded overhangs are marked as features.", "Los documentos guardan ambas hebras: los voladizos de hebra sencilla se marcan como features.")`.
  - `Command::AnnealOligos` en `ACTIONS_MENU`, siempre habilitado; `HomeAction::AnnealOligos`.
  - Diálogo modal `ui/anneal_dialog.rs` con dos campos de texto, un combo para elegir un primer del documento activo si lo hay, vista previa de las dos hebras alineadas y botón Crear. El estado vive en la app (puede no haber documento); seguir el patrón de `OpenAlignmentDialog` (**sin verificar**).
  - Tests:
    - `anneal_gives_two_five_prime_gatc_overhangs` (`GATCAAAGGG` + `GATCCCCTTT` → unión `GATCAAAGGGGATC`, 14 nt; `five_end == Five("GATC")`, `three_end == Five("GATC")`; **comprobado a mano**: revcomp(`GATCCCCTTT`) = `AAAGGGGATC`, solape `AAAGGG`);
    - `anneal_reports_three_prime_overhangs`;
    - `blunt_duplex_has_blunt_ends`;
    - `anneal_refuses_oligos_without_overlap`;
    - `anneal_refuses_tied_offsets` (construir el caso y comprobar el empate en el propio test);
    - `anneal_dialog_creates_a_linear_dna_document` (Harness EN/ES).
- **T94 Tipos de feature propios.**
  - `settings.rs`: `pub struct FeatureKind { pub name: String, pub color: [u8; 3] }`, `MAX_FEATURE_KINDS = 32`, `Settings.feature_kinds`.
  - En `sanitized()`: recortar espacios, no vacío, sin espacios internos, ≤ 15 caracteres (ancho de clave GenBank/EMBL; **comprobar** en `formats/genbank.rs` y en el escritor EMBL), sin repetidos, truncar a 32.
  - `pub fn custom_kind_color(kind: &str) -> Option<[u8; 3]>`: lee `CURRENT` sin clonar; en tests usa `with_borrow`, como `current()` en l.310.
  - `colors.rs::feature_color` (l.9) consulta primero `custom_kind_color` (así también recolorea tipos integrados).
  - `feature_editor.rs`: el combo (l.189) añade los nombres propios tras `COMMON_KINDS`; revisar la comprobación de l.434.
  - `settings_window.rs`: `Section::Features` con lista, añadir (nombre + `color_edit_button_srgb`) y quitar. Antes, comprobar con grep que ningún test cuenta `Section::ALL`.
  - Tests: `feature_kinds_round_trip_through_the_file`, `malformed_feature_kinds_are_dropped`, `custom_kind_colour_overrides_the_palette`, `custom_kind_exports_under_its_own_genbank_key`, `feature_editor_offers_custom_kinds`, `settings_window_adds_and_removes_a_feature_kind` (Harness EN/ES). Los tests no tocan la configuración real del usuario (archivo por hilo, ya existente).
- **T95 Colorear secuencias.**
  - `seqview.rs`: `enum BaseColors { Off, Nucleotide, Hydrophobicity, Charge }` con `label()` y `for_kind(SeqKind) -> &'static [BaseColors]`; `SeqViewState.base_colors` sin persistir.
  - Mover `mapview::base_color` (l.133) a `colors.rs` como `pub(crate) fn base_color(base: u8, p: &Palette) -> Color32`, que `mapview` reutiliza.
  - Funciones puras nuevas:
    - `hydropathy_color(aa: u8, p)`: signo del índice de Kyte-Doolittle (Kyte y Doolittle 1982, *J. Mol. Biol.* 157:105). Positivos: I, V, L, F, C, M, A. W queda en negativo (−0.9) y G en negativo (−0.4).
    - `charge_color(aa: u8, p)`: K y R positivos; D y E negativos; H neutro, con comentario sobre pH 7.
  - `sequence_viewer.rs::draw_strands` (l.240) gana `colors: Option<&dyn Fn(u8) -> Color32>`. Con `None` dibuja exactamente igual que hoy; con `Some` arma un `LayoutJob` con una sección por carácter, conservando los espacios de grupo de `grouped`.
  - `display_panel.rs`: combo "Base colours / Colores de bases" al final del panel, `changes.layout = true`.
  - Tests:
    - `nucleotide_colours_cover_acgtu`;
    - `hydropathy_follows_the_kyte_doolittle_sign` (los 20 aminoácidos);
    - `charge_marks_k_r_d_e_only`;
    - `schemes_offered_follow_the_kind`;
    - `display_panel_offers_base_colours` (Harness EN/ES).
  - `display_panel_compact_light_600x400` no debe moverse; si se mueve, parar y preguntar al dueño.
- **T96 Marcadores de gel: hecho para GeneRuler 1 kb Plus.**
  - Añadido `Ladder::GeneRuler1kbPlus` (15 bandas, referencias 5000/1500/500) con fuente Thermo Fisher MAN0013047 Rev. D.00, cat. SM1331/SM1332, consultado 2026-12-18; test `gene_ruler_1kb_plus_matches_thermo_manual`.
  - Test que protege los marcadores actuales: `ladder_bands_strictly_decrease`.
  - En la fase 12 del plan: para añadir un marcador, el dueño aporta la URL de la ficha o el PDF del fabricante con su número de catálogo; cada marcador se añade con un comentario `// fuente: <fabricante> <catálogo>, <URL>, consultado <fecha>`.
  - Los 6 marcadores previos siguen sin fuente citada.
- **T97 Docs.** Estado de la fase 12 en el plan y en la matriz de paridad (Anneal, Search primers, Custom feature types, Colour-code, Cross-platform, Gel: "sin cambios, sin fuente verificada"). CLAUDE.md al día.

## Riesgos
- El CI puede tener más causas que wgpu; T91 empieza leyendo el log y no presupone.
- Windows: CRLF en fixtures y rutas con `/` en tests; macOS: el selector de adaptador de kittest prefiere Metal y los snapshots no corren allí.
- Si el accesor de color propio se lee bajo `RwLock` por feature y por frame, es barato; si alguien lo cambia por `current()`, la vista se ralentiza.
- Anillar: un oligo autocomplementario puede producir empates; se rechaza con un mensaje, no se elige uno.
- Que una caché de dibujo guarde colores de features y no se refresque al cambiar un tipo propio está **sin verificar** (grep "Color32" en `map_export.rs` / caché del mapa).

## No verificado por el planificador
- Causa del rojo del CI.
- Si `mesa-vulkan-drivers` basta para el adaptador en `ubuntu-latest`.
- El patrón exacto de los diálogos a nivel de app.
- El límite de 15 caracteres de clave en el escritor GenBank del repo.
- Que ningún test cuente `Section::ALL`.
- Tamaños de cualquier marcador de gel.

## Verificación manual
1. CI en verde en los tres SO; el job de snapshots muestra los 9 conocidos.
2. Buscar un primer por nombre y por secuencia en un plásmido circular, incluido uno que cruce el origen.
3. Anillar dos oligos BamHI-compatibles y comprobar el documento, las features de voladizo y el aviso.
4. Añadir un tipo "my_part" en azul, crear una feature con él, reiniciar y comprobar que el color persiste y que el GenBank exporta `my_part`.
5. Colores de nucleótidos en ADN e hidropatía y carga en proteína; Off vuelve a lo de siempre.
6. Repetir 2-5 en español.
