# GenoTools

App de escritorio en Rust (edición 2024, egui/eframe 0.37) para análisis y clonación de secuencias. Licencia GPL: nada incompatible en `assets/`. No se añaden dependencias nuevas sin motivo.

## Cómo trabajar (obligatorio)

Cuando se pida implementar una función nueva o programar algo, coordina los modelos así:

- **Opus** (subagente `Plan`, `model: opus`): planifica, decide el diseño y actúa de advisor. Entrega tipos, firmas, tareas secuenciales y nombres de tests antes de escribir código. Si el plan es largo, guárdalo en `docs/` para que los agentes lo lean en vez de repetirlo en cada prompt.
- **Sonnet** (`general-purpose`, `model: sonnet`): escribe el código y los tests, una tarea cada vez.
- **Haiku** (`Explore`, `model: haiku`): búsquedas con grep, mapas de uso y tareas ligeras de solo lectura.

Las tareas de código van en secuencia, nunca en paralelo (memoria limitada y todas tocan `seqview.rs`). Tras cada tarea, vuelve a ejecutar los tests tú mismo antes de darla por buena. Los commits solo cuando el usuario los pida.

## Compilar y probar (poca RAM)

- Siempre `nice cargo check --tests -j2` y `nice cargo test -j2 -- --test-threads=2`. Nunca builds sin `-j2`.
- **No ejecutar `cargo fmt`** global (reformatea archivos ajenos): usa `rustfmt --edition 2024 <archivo>` solo en los archivos editados y revisa `git diff --stat`.
- Hay 9 tests de snapshot wgpu en `ui::app::ui_tests` que ya fallan en esta máquina (`common_features` compact dark/light y zoom150 light, `gc_panel` dark/light, `new_sequence` dark, `primers_tab` dark/light, `search_compact` light). Cualquier otro fallo es real. No regenerar snapshots sin que el usuario lo pida.

## Convenciones

- Todo texto visible: `tr!("English", "Español")`, `trf!` para interpolar, `trn!` para plurales. Un caché que guarde texto traducido debe incluir `crate::i18n::Lang` en su clave.
- Los tests de UI no usan snapshots nuevos: usa `egui_kittest` con `context.run_ui` o `Harness` y `crate::ui::fonts::setup` si se dibuja texto.
- Selecciones: `Span { start, len }` (semiabierto, puede cruzar el origen en circulares); `SeqViewState::selection(n)`. Cuidado con inclusivo vs semiabierto.
- Cambios al documento pasan por `History` (`replace_all`, `record_meta_change`, `apply`); no se construye un segundo remapeador de features.
- `.grsx`: solo cambios aditivos con `#[serde(default)]`; no subir `SESSION_FORMAT_VERSION` sin necesidad. `Provenance` ya tiene `#[serde(other)] Unknown`.
- Un atajo con límite conocido lleva el comentario `shortcut: <límite>, <cuándo mejorarlo>`.

## Documentos del plan

`docs/snapgene-parity-plan.md` (hoja de ruta) y `docs/phase{1,2,3,4,5,6,7,8,9,10,11,12}-*-spec.md`. Fases 0-12 hechas (9, 10 y 11 reducidas; ARN de la fase 10 con modelo reducido (multibucle de NNDB sin asimetría ni strain); multibucle de ADN sin verificar; marcadores de gel de la 12: solo GeneRuler 1 kb Plus tiene fuente citada, los 6 previos no). Pendiente: revisión de paridad con SnapGene.

Fase 13 hecha (huecos de paridad: Print, marcos de fusión, CRISPR, Swiss-Prot, alineamientos, contigs, panel Info, gel con otros documentos). Las pestañas de vista van arriba y en el orden de SnapGene (Map, Sequence, Enzymes, Features, Primers, History). Multibucle de ADN con la Tabla S2 del suplemento de SantaLucia y Hicks (tabla exacta de 0 a 6 bases libres y 3 a 7 hélices; fuera se extrapola linealmente, declarado).
