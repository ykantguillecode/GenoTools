P0 · Riesgos que hay que corregir antes de añadir features
P0.1 · “Save” no guarda: exporta
Evidencia

Ctrl+S llama a export_active(false) en src/ui/app.rs:1668.
HomeAction::Save hace lo mismo en src/ui/app.rs:1961-1963.
El menú muestra “Save” con Ctrl+S en src/ui/titlebar.rs:121-129.
La exportación solo actualiza export_path (src/ui/app.rs:1328), no save_path, y no marca el documento como guardado.
El propio diálogo de cambios pendientes reconoce que “el guardado completo todavía no está implementado” (src/ui/app.rs:840-852).
Impacto

El usuario cree que ha guardado el documento nativo, pero solo ha exportado FASTA/GenBank. Se pierden primers, condiciones de PCR, procedencia y estado de trabajo. Es la mayor incoherencia funcional del proyecto y contradice las instrucciones de .github/instructions/ui.instructions.md.

Cambio propuesto

Implementar un guardado nativo real de documento/sesión .grsx y conectarlo a Ctrl+S.
Separar explícitamente Guardar de Exportar secuencia….
Si el guardado nativo por documento no se va a implementar todavía, renombrar la acción a “Exportar secuencia…” y hacer que “Guardar sesión” sea la acción principal. No mantener una etiqueta “Save” que exporta.
Marcar mark_saved() únicamente después de una escritura completa y correcta.
Aceptación

Ctrl+S escribe un .grsx atómico; un fallo deja el documento sucio; exportar nunca llama a mark_saved() ni establece save_path; hay test de regresión para ambos caminos.

Esfuerzo: M.

P0.2 · Abrir una sesión descarta documentos sin preguntar
Evidencia

open_session sustituye todas las pestañas salvo Home:

rust
Copy
self.tabs.retain(|tab| matches!(tab, Tab::Home));
en src/ui/app.rs:376. La recuperación hace lo mismo en src/ui/app.rs:319.

Impacto

Si hay documentos con cambios sin guardar y el usuario abre una sesión reciente, se pierden sin diálogo de confirmación. Es una pérdida de trabajo silenciosa.

Cambio propuesto

Antes de reemplazar pestañas:

Detectar documentos is_dirty().
Mostrar un modal con Guardar sesión / Descartar y abrir / Cancelar.
Reutilizar el patrón de unsaved_dialog y quit_dialog.
Cancelar debe dejar el estado actual intacto.
Aceptación

Abrir una sesión con cambios pendientes nunca destruye trabajo; el test cubre las tres decisiones.

Esfuerzo: M.

P0.3 · “Import” no hace nada
Evidencia

El botón de toolbar envía HomeAction::Import (src/ui/home.rs:223).
El enlace de New Sequence también lo envía (src/ui/newseq.rs:56).
El handler es literalmente HomeAction::Import => {} en src/ui/app.rs:1955.
Impacto

Una acción primaria de la barra superior está muerta. El usuario pulsa y no ocurre nada, sin feedback.

Cambio propuesto

Conectar Import al mismo flujo que OpenFile o eliminar el botón hasta que exista un flujo diferenciado. Si “Import” significa importar sin crear documento nativo, definirlo y mostrar el resultado de forma explícita.

Aceptación

El botón abre un diálogo, importa y abre la pestaña activa, o desaparece de la UI.

Esfuerzo: S.

P0.4 · Copia de todas las secuencias en cada frame
Evidencia

En src/ui/app.rs:1721-1736 se construye seq_doc_infos incondicionalmente en cada frame, clonando nombre y residues de cada pestaña de secuencia:

rust
Copy
Some((i, doc.data.sequence.name.clone(), doc.data.sequence.residues.clone(), ...))
Luego se pasa a seqview::show en src/ui/app.rs:1745. Además se vuelve a construir al abrir el diálogo de alineamiento (src/ui/app.rs:986).

Impacto

Copiar 1 MB de residuos a 60 fps supone ~60 MB/s de tráfico de memoria; con 10 MB, ~600 MB/s, además de asignaciones y presión sobre el asignador. Afecta a cualquier documento grande, aunque el usuario no abra alineamientos.

Cambio propuesto

Introducir un SequenceInfo ligero con Arc<str> o un SeqDocInfoCache.
Cachear por document_revision/history.version y por conjunto de pestañas.
Construirlo solo cuando se necesite (menú de features o diálogo de alineamiento), no en cada frame.
Alternativamente, cambiar la API para pasar índices y resolver las secuencias dentro del módulo que las consume.
Aceptación

Un frame en reposo no asigna ni copia el total de residuos. Medir con documentos de 1 MB y 10 MB.

Esfuerzo: M.

P0.5 · read_dir y ordenación en cada frame
Evidencia

src/ui/home.rs:170-176:

rust
Copy
let mut files: Vec<PathBuf> = std::fs::read_dir(folder)
    ...
files.sort_by_key(...)
Esto ocurre siempre que hay una carpeta de proyecto abierta, en cada repaint.

Impacto

En carpetas locales grandes produce latencia; en carpetas de red o unidades lentas puede congelar la UI. Es I/O bloqueante dentro del frame, justo lo que evita la skill de egui.

Cambio propuesto

Cachear ProjectFiles en GeneRs.
Invalidar al cambiar de carpeta o al pulsar “Refresh”.
Opcionalmente comprobar mtime cada 1–2 s, nunca en cada frame.
Añadir estado vacío y error de lectura.
Aceptación

read_dir solo se ejecuta al abrir/cambiar/refrescar; test con 5.000 archivos y con carpeta inexistente.

Esfuerzo: S/M.

P0.6 · MSA y alineamiento bloquean la UI y pueden agotar memoria
Evidencia

El diálogo lanza el alineamiento pareado en src/ui/app.rs:1008 y msa::progressive en src/ui/app.rs:1048, en el hilo de UI.
align_pairwise reserva tres matrices i32 completas más la traza (src/analysis/alignment.rs:204-207).
msa::progressive hace alineamientos globales pareados para el árbol guía (src/analysis/msa.rs:219) y merge_profiles reserva seis matrices completas (src/analysis/msa.rs:360-365).
No hay límite de celdas, progreso ni cancelación.
Impacto

Un par de 10.000 × 10.000 posiciones son 100 millones de celdas; solo las tres matrices i32 + traza superan 1 GB antes de contar el Vec<Vec<_>>. La app puede congelarse o morir por OOM. El MSA es todavía peor: O(N²) alineamientos y matrices completas por merge.

Cambio propuesto

Mover alineamiento, MSA y escaneos a un worker con std::thread + mpsc, como BLAST.
Mostrar Spinner/ProgressBar, permitir cancelar y deshabilitar “Align” mientras corre.
Validar query_len * target_len antes de reservar y devolver un error claro con el límite.
A corto plazo, imponer un límite conservador y documentarlo.
A medio plazo, usar alineamiento con memoria lineal (Hirschberg) o banded para casos grandes.
Para MSA, limitar número de secuencias, longitud y celdas totales; no lanzar un MSA sin estimación previa.
Aceptación

La UI sigue respondiendo durante un alineamiento; un caso 10k×10k se rechaza antes de reservar o se ejecuta fuera del frame con progreso; no hay OOM en pruebas de estrés.

Esfuerzo: L (worker + límites); XL si se añade memoria lineal.

P0.7 · Texto de selección ilegible en tema claro
Evidencia

list_row pinta el texto seleccionado con p.on_accent (blanco) en src/ui/layout.rs:169 y 178.
El fondo seleccionado usa p.selection, que en claro es azul translúcido (src/ui/theme.rs:156).
El color compuesto resultante es aproximadamente (204, 224, 238).
Contraste blanco sobre ese fondo: 1.36:1.
Impacto

En tema claro, el nombre del archivo seleccionado en el panel de proyecto queda prácticamente invisible. Es un fallo WCAG crítico y afecta a una tarea básica: saber qué archivo está seleccionado.

Cambio propuesto

Usar p.fg o visuals.strong_text_color() sobre la selección translúcida.
O definir una selección opaca y validar on_accent contra ella.
Añadir un test de contraste para ambos temas.
Aceptación

Texto seleccionado ≥ 4.5:1 en claro y oscuro, comprobado con captura y cálculo.

Esfuerzo: S.

P1 · Problemas importantes de rendimiento, ergonomía y corrección
P1.1 · PCR del panel inferior se recalcula en cada frame
src/ui/mapview.rs:297 llama a pcr::simulate directamente dentro del panel. La página PCR sí tiene caché (PcrDerived, src/ui/pcr_page.rs:160). El panel inferior y la página PCR duplican controles, textos y lógica de presentación, con idiomas distintos.

Cambio: compartir PcrDerived entre ambas vistas y convertir el panel inferior en un resumen/atajo (“2 primers, 3 productos, abrir PCR”), no en una segunda implementación completa.

P1.2 · Escaneos de features y alineamientos de features bloquean la UI
compute_feature_alignments se ejecuta al abrir la pestaña de alineamientos y al pulsar Refresh (src/ui/feature_menu.rs:1020).
scan_common_features se ejecuta de forma síncrona (src/ui/seqview.rs:1214).
FeatureLibrary::scan recorre todas las entradas y ambas hebras.
Cambio: reutilizar el job runner de P0.6; cachear por (feature, revisiones de documentos); mostrar estado “calculando”, cancelar y no bloquear el frame.

P1.3 · Autosave bloqueante y con reintentos cada frame
autosave_if_needed (src/ui/app.rs:232) escribe la sesión completa en el hilo de UI (src/ui/app.rs:259). Si falla, last_autosave no se actualiza y el intento puede repetirse en cada frame. Además no programa un repaint, así que el autosave solo ocurre cuando otra interacción despierta la UI.

Cambio: snapshot barato + escritura en worker + rename atómico; actualizar el timestamp también en fallo con backoff; request_repaint_after para el temporizador; mostrar el error de forma no intrusiva.

P1.4 · Paneles anidados y layout que no cabe en la ventana mínima
Evidencia

tabs::show crea un Panel::top dentro del CentralPanel (src/ui/tabs.rs:8; llamado en src/ui/app.rs:1689).
La toolbar también crea un Panel::top dentro del central (src/ui/home.rs:212).
La barra de estado crea un Panel::bottom dentro del contenido (src/ui/status_bar.rs:10).
PCR, gel y features crean Panel::bottom/right dentro del mapa (src/ui/mapview.rs:83, 536; src/ui/common_features.rs:159).
La ventana mínima es 600×400 (src/main.rs:14-15), pero el panel de proyecto ocupa 220 px y la página New Sequence necesita 3×150 + gaps ≈ 470 px: quedan ~380 px y las tarjetas se salen.
La barra de búsqueda se posiciona a origin + (320, 10) (src/ui/search_bar.rs:47), sin clamp.
Cambio: mover tabs, toolbar y status a paneles raíz antes del CentralPanel; los paneles específicos del documento deben vivir dentro del área de contenido o como paneles raíz controlados por el documento activo. Añadir layout responsive para New Sequence y tabs con scroll. Subir la ventana mínima temporalmente a ~900×600 si no se hace el responsive.

P1.5 · Controles custom sin teclado ni nombre accesible
Afecta a:

Botones de toolbar pintados a mano (src/ui/home.rs:65).
Filas de archivos (src/ui/layout.rs:137).
Tarjetas DNA/RNA/protein (src/ui/newseq.rs:72).
Selector flotante de tabs (src/ui/doc_tabs.rs:95).
“Traffic lights” (src/ui/titlebar.rs:257).
Todos usan allocate_exact_size/ui.interact y pintan texto, pero no llaman a WidgetInfo, no manejan Enter/Espacio y no tienen foco visible. Para un usuario de teclado o lector de pantalla son invisibles o inoperables.

Cambio: usar egui::Button/selectable_label donde sea posible. Donde no, añadir response.widget_info(|| WidgetInfo::labeled(...)), Sense::click, foco, activación con Enter/Espacio y estilo de foco. Los iconos solos deben llevar texto accesible.

P1.6 · Tokens de color que no pasan contraste
Contrastes calculados:

Combinación	Ratio	Uso
Blanco sobre selección clara	1.36:1	list_row
fg_subtle sobre bg claro / oscuro	3.19 / 3.08	ayudas de 11 px
warning claro sobre surface	3.12:1	avisos
accent oscuro sobre surface	3.40:1	enlaces/texto pequeño
success claro sobre bg	3.09:1	estado correcto
override_text_color: Some(p.fg) en src/ui/theme.rs:194 además impide que los textos deshabilitados usen el color de widget correspondiente. Hay colores duros como Color32::LIGHT_RED y YELLOW en app.rs, feature_editor.rs, primer_editor.rs y primer_insert.rs.

Cambio: tokens con contraste validado; fg_subtle más oscuro en claro y más claro en oscuro; warning/accent ajustados; usar ui.visuals().error_fg_color/warn_fg_color; eliminar override_text_color y confiar en Visuals/WidgetVisuals.

P1.7 · Semántica científica de alineamientos
similarity es literalmente identity (src/analysis/alignment.rs:512), pero la UI muestra “Similarity” como si fuera una medida proteica distinta.
BLOSUM62_SIMPLE es una matriz match/mismatch 4/-3 (src/analysis/alignment.rs:29), no BLOSUM62. La etiqueta “BLOSUM62-like” ayuda, pero puede inducir a error.
El diálogo permite alinear DNA con proteína y elegir NUC.4.4 para proteínas (src/ui/alignment_dialog.rs), sin validar compatibilidad de tipos.
El MSA acepta secuencias de cualquier tipo y las mezcla (src/analysis/msa.rs:143-170).
Cambio: validar que query/target/MSA sean del mismo tipo; filtrar matrices incompatibles; implementar similitud real o renombrar/ocultar “Similarity”; documentar las limitaciones de la matriz en la UI. Si no se implementa BLOSUM62 real, no llamarlo BLOSUM62 sin una advertencia visible.

P1.8 · Acciones y pestañas muertas
El botón ⋮ del panel de proyecto no tiene handler (src/ui/home.rs:142).
Features y History aparecen en el selector y en el menú View, pero muestran “not yet implemented” (src/ui/seqview.rs:1174-1182).
El panel de proyecto anuncia “files and subfolders”, pero filtra p.is_file() y nunca muestra subcarpetas (src/ui/home.rs:174).
No hay navegación hacia arriba ni refresco.
Cambio: implementar o retirar. Para Features/History, o una vista real o deshabilitarlas con explicación; para el panel, añadir navegación de carpetas y Refresh, o corregir el texto.

P1.9 · Resultados de alineamiento no virtualizados
alignment_results_page.rs:182 y msa_results_page.rs:243 recorren todos los bloques del alineamiento en cada frame. Para alineamientos largos, se generan miles de labels y layouts. Además draw_colored_sequence crea múltiples RichText por segmento.

Cambio: ScrollArea::show_rows/TableBuilder para filas y bloques visibles; cachear LayoutJob/Galley por bloque; pintar con Painter en vez de crear un widget por segmento.

P1.10 · Calidad de build
clippy falla por:
src/analysis/genetic_code.rs:197: 0 * 16 + ... en un test.
src/session/grsx.rs:348: vec![5..3] en un test.
165 warnings, muchos single_range_in_vec_init en tests.
No hay CI en .github/workflows.
#![allow(dead_code)] en src/main.rs:1 oculta código no usado, incluido src/ui/alignment_page.rs, que ni siquiera está declarado en ui/mod.rs.
Cambio: corregir los dos errores, introducir un workflow fmt + test + clippy, y burn-down de warnings sin añadir allow globales. Eliminar o conectar el código legado.

P2 · Pulido y deuda estructural
Popup Display: no se cierra con Escape ni clic fuera (src/ui/display_panel.rs). Usar un popup con cierre explícito o manejar ambas acciones.
Búsqueda: Escape solo se procesa dentro de lost_focus() (src/ui/search_bar.rs), y la posición fija puede salirse de la pantalla. Anclar al campo/botón y limitar al rect disponible.
Toolbar duplicada: la barra superior repite New/Open/Session/Import del menú File y del panel de proyecto. En Home hay tres llamadas a la acción para abrir carpeta/archivo. Dejar una jerarquía clara.
Tabs de documento: tabs.rs usa un horizontal sin scroll; con muchas pestañas se salen. El selector flotante doc_tabs duplica el concepto de pestaña y no incluye Digest/Alignment de forma consistente.
Tipografía: fonts.rs carga Inter-Bold/Italic como fallback, pero egui no selecciona peso por RichText::strong; la negrita real no se está usando. Si se quiere jerarquía tipográfica, registrar una familia/uso explícito o aceptar que “strong” solo cambia color.
Toast: components::toast pinta el fondo después del contenido (src/ui/components.rs:219-266), por lo que taparía el texto. Ahora mismo no se usa, pero es una trampa para el próximo cambio.
Exportaciones de alineamientos: usan std::fs::write directo (alignment_results_page.rs, msa_results_page.rs), a diferencia de export.rs/report.rs, que son atómicos. Un fallo puede dejar un archivo parcial.
Rutas recientes: load_recent_sessions filtra existentes, pero recent_files y recent_projects no. Se muestran entradas muertas.
Tamaño de módulos: mapview.rs 2.288 líneas, app.rs 2.248, seqview.rs 1.675, assembly_page.rs 1.566. Separar por responsabilidad: mapa linear/circular, paneles PCR/gel, acciones de sesión, acciones de documento, estado derivado.
Documentación de límites: los límites de búsqueda (MAX_PAIR_COMPARISONS, full_alignment_limit, seeds) no se muestran al usuario. Deben aparecer en la UI o en la documentación.
Auditoría de UI con las skills de egui
Jerarquía y layout
Hay demasiadas acciones primarias compitiendo: toolbar, menú File, panel de proyecto y empty state. En Home, “Open Folder” aparece en el panel izquierdo y en el contenido central.
La estructura de paneles no sigue el modelo recomendado: los paneles raíz deben crearse antes del CentralPanel; aquí tabs, toolbar, status, PCR y gel se anidan dentro del contenido.
La ventana mínima de 600×400 no soporta el layout fijo de New Sequence ni la barra de búsqueda. Es el primer sitio donde se rompe la ergonomía.
El selector flotante de tabs es visualmente atractivo, pero no es discoverable ni accesible; compite con la barra de pestañas de documentos.
Teclado y foco
Los controles custom no tienen foco ni activación por Enter/Espacio.
Los “traffic lights” no tienen nombre accesible ni equivalente de teclado.
El popup Display no se cierra con Escape.
La búsqueda no cierra con Escape si el foco está fuera del campo.
Los atajos se leen con key_pressed en lugar de consume_shortcut, y las etiquetas están hardcodeadas como “Ctrl+S”, lo que no se adapta a macOS.
Color y contraste
El fallo de 1.36:1 en la fila seleccionada es el más grave.
fg_subtle se usa para texto de 11 px y no llega a 4.5:1 en ninguno de los dos temas.
warning claro no llega a 4.5:1; accent oscuro tampoco para texto normal.
Hay estados indicados solo por color en algunos sitios; deben llevar texto/icono.
override_text_color reduce la semántica de deshabilitado y de weak_text_color.
Texto y wording
La aplicación mezcla español e inglés: “New/Open/Session/Import/Recent projects” convive con “Condiciones de PCR”, “Alineamiento completado” y “No se pudo guardar”. Hay que unificar.
“Save” significa exportar; es el peor ejemplo de wording engañoso.
“Import” y “Open” no tienen una diferencia explicada.
“Features view not yet implemented” y “History view not yet implemented” son callejones sin salida visibles.
El panel de proyecto promete subcarpetas que no muestra.
Estados y feedback
Los cálculos largos no tienen spinner, progreso ni cancelación.
Los errores de autosave se tragan silenciosamente.
La exportación de alineamientos no informa de atomicidad ni de posibles pérdidas.
El Refresh de features no indica que esté recalculando.
Plan de mejora por fases
Fase 0 · Frenar daño y recuperar confianza — 1–2 días
Objetivo: que ninguna acción mienta ni destruya trabajo.

P0.1 Guardado nativo real o renombrado explícito a Export.
P0.2 Confirmación antes de abrir sesión con documentos sucios.
P0.3 Conectar o retirar Import.
P0.7 Corregir contraste de selección.
Corregir los 2 errores de clippy y añadir CI con fmt, test y clippy (sin -D warnings todavía).
Tests de regresión: Save vs Export, abrir sesión con cambios, Import, selección clara.
Salida: no hay pérdida silenciosa de trabajo; no hay acciones primarias muertas; el tema claro es legible.

Fase 1 · Quitar trabajo bloqueante del frame — 3–5 días
Objetivo: que la UI siga respondiendo con documentos y análisis grandes.

P0.4 Cache de información de secuencias; eliminar clones por frame.
P0.5 Cache de archivos de proyecto.
P0.6 Job runner para alineamiento/MSA; límites, spinner, cancelación.
P1.1 Compartir PcrDerived con el panel PCR del mapa.
P1.2 Mover escaneos de features/comunes al job runner.
P1.3 Autosave en worker con backoff y temporizador.
Benchmarks manuales con 1 MB/10 MB y carpeta de 5.000 archivos.
Salida: ninguna ruta normal hace I/O, simulación o alineamiento pesado dentro del frame; los cálculos largos tienen estado visible.

Fase 2 · Reordenar la UI y hacerla accesible — 3–5 días
Objetivo: que la app sea usable con teclado, en ventana pequeña y en ambos temas.

P1.4 Mover tabs/toolbar/status a paneles raíz; paneles PCR/gel/features dentro del contenido; layout responsive.
Subir temporalmente la ventana mínima a 900×600 si el responsive no cabe.
P1.5 Accesibilidad de toolbar, list_row, cards, doc_tabs y traffic lights.
P1.6 Tokens de contraste y eliminación de colores duros.
P1.8 Resolver Features/History, ⋮, subcarpetas y Refresh.
P1.9 Virtualizar resultados de alineamiento/MSA.
P2 Popup Display/Escape, búsqueda clamp, tabs con scroll.
Unificar idioma (recomiendo español, porque los mensajes de error ya están en español).
Salida: flujo completo con teclado, 600×400/900×600 y 150 % de zoom sin clipping; captura revisada en claro y oscuro.

Fase 3 · Corrección científica y mantenibilidad — 3–5 días
Objetivo: que los resultados no solo se vean bien, sino que signifiquen lo que la UI dice.

P1.7 Validación de tipos y matrices; similitud real o etiqueta honesta; límites documentados.
Separar mapview en mapa linear, circular, PCR y gel.
Separar app en acciones de sesión, documento y layout.
Eliminar alignment_page.rs legado, #![allow(dead_code)] y componentes sin uso.
Añadir snapshot tests con egui_kittest como dev-dependency, solo cuando se autorice.
Añadir tests de rendimiento/regresión para no volver a introducir clones o read_dir por frame.
Criterios de aceptación globales
cargo fmt --check limpio.
cargo test limpio, con regresiones nuevas para Save/Export, apertura de sesión y límites de alineamiento.
cargo clippy --all-targets -- -D warnings limpio al final de la Fase 0/1.
Prueba manual en claro y oscuro, 600×400 y 900×600, 100 % y 150 %.
Flujo solo teclado: abrir archivo, seleccionar, editar, buscar, guardar, exportar, cerrar.
Contraste ≥ 4.5:1 para texto normal y ≥ 3:1 para componentes.
Ningún read_dir, clon completo de secuencias, pcr::simulate o alineamiento pesado en el frame de UI.
Un fallo de guardado no marca documentos como guardados ni deja archivos parciales.
La UI muestra progreso/cancelación en MSA, alineamiento y escaneos.
Supuestos y límites de esta revisión
Asumo desktop nativo (no wasm), por lo que el job runner puede usar std::thread + mpsc.
Asumo que .grsx sigue siendo el formato nativo y que no se debe cambiar su compatibilidad.
No he hecho captura ni inspección visual renderizada; las conclusiones de layout son estáticas. Para validar la Fase 2 hace falta una captura o un test con egui_kittest.
No he medido FPS ni memoria real; los cálculos de 1.36:1, 3.19:1 y el orden de memoria de las matrices son aritméticos, no benchmarks.
Las skills de egui son de 0.36; el proyecto compila con 0.37, así que no he reportado APIs obsoletas como errores.
Si autorizas empezar, el primer bloque que abordaría es Fase 0: Save/Export, apertura de sesión, Import, contraste y CI. Es el que elimina los riesgos de pérdida de trabajo y las acciones que hoy mienten al usuario.