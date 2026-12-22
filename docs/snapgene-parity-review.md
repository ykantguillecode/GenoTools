# Revisión final de paridad con SnapGene (solo lectura, 2026-12-18)

Contrastado con `src/` mediante grep. Fases 9-12 están en el árbol de trabajo sin commitear (`git status`: `analysis/fold.rs`, `codon_usage.rs`, `ui/structure_page.rs`, `ui/codon_tools.rs` sin seguimiento); el último commit es `2689f59` (fase 8). Todo lo que marco "hecha" lo he visto en código, no en los specs.

## A) Tabla funcional (cada línea del `todo`)

| Línea del `todo` | Estado | Evidencia | Falta / tamaño |
|---|---|---|---|
| Restriction Cloning | parcial | `analysis/cloning/restriction_clone.rs`, `ligate.rs`, `ends.rs`, `ui/cloning_page.rs` | un solo inserto, sin fosfatasa/quinasa, digestiones parciales, autoligación (declarado en `cloning_page.rs:430`). M |
| Gateway Cloning | hecha | `analysis/cloning/gateway.rs` (38 K), `ui/recombination_page.rs` | attB1-4 solo (declarado) |
| Gibson Assembly | hecha | `analysis/overlap.rs:108` `HomologyMethod::Gibson`, producto circular (fase 2) | — |
| NEBuilder HiFi | hecha | mismo enum, `:126-138` | las 3 químicas difieren solo en longitud mínima de solapamiento y consejo de Tm; declarado en UI |
| In-Fusion | hecha | mismo enum | idem |
| TA & GC Cloning | hecha | `analysis/cloning/overhang_clone.rs` | — |
| TOPO Cloning | hecha | `overhang_clone.rs:16` `DIRECTIONAL_PREFIX = "CACC"`, aviso de fase en `:188` | sin variantes Cre/loxP (descartado) |
| Golden Gate | hecha | `analysis/cloning/golden_gate.rs` (25 K), `ui/golden_gate_page.rs` | sin puntuaciones de fidelidad publicadas (descartado por datos) |
| Design primers | hecha | `analysis/primer_design.rs`, dímeros/horquillas en `analysis/oligo.rs` | — |
| **Primers automáticos para procedimientos de clonación** | **ausente** | grep "design" en `cloning_page.rs`/`golden_gate_page.rs`/`recombination_page.rs` → nada; `cloning_page.rs:430` dice "no se cubre … diseño de primers". Solo hay colas manuales (`analysis/tails.rs`) y primers de overlap (`assembly_primers.rs`) | **M** |
| Anneal two oligos | hecha | `analysis/cloning/anneal_oligos.rs`, `ui/anneal_dialog.rs` | — |
| Simulate PCR / overlap PCR / mutagénesis dirigida | hecha | `analysis/pcr.rs`, `overlap.rs`, `ui/mutagenesis.rs` | — |
| Codon modification por uso de codones | hecha | `analysis/codon_usage.rs`, `ui/codon_tools.rs`, tablas en `settings.json` | no se envía ninguna tabla (decisión); calcular tabla desde los CDS del usuario: diferido. S |
| Silent mutagenesis de sitios | hecha | `analysis/silent.rs` | ventana de ≤3 codones, comprobación local |
| Conjuntos predefinidos (por compañía o cortador) | parcial | conjuntos integrados + de usuario en `ui/settings.rs`; `Enzyme` (`restriction.rs:121-129`) solo tiene `name/site/top/bottom/rc` | **no existe el campo proveedor** → no hay sets "por compañía". S-M |
| Crear conjuntos propios | hecha | `settings.rs`, import/export de texto | ventana "Gestionar conjuntos…" diferida |
| Información detallada de enzima | parcial | nombre, sitio, extremos, columna Metilación | sin proveedores, isoesquizómeros, buffers, temperatura, actividad estrella. S-M |
| Sensibilidad a metilación + prevención de errores | parcial con salvedad | `analysis/methylation.rs`, bloqueo aplicado en `cloning/fragments.rs:25-38`, gel y digest | `assets/enzymes/methylation.json` solo modela `s(ol)`→dañado e `i`→no afectado: **hoy ningún enzima queda realmente bloqueado en la app**; el bloqueo solo se prueba con tablas de fixture. Bloqueado por datos |
| Gestión de carpetas/proyecto dentro de la app | parcial | `OpenFolder` + `ToggleProjectPanel` (`commands.rs:54`) | sin árbol de proyecto ni operaciones por lotes; **descartado a propósito** (plan §"Deliberately not planned") |
| Importar formatos con anotaciones y notas | parcial | `formats/`: FASTA, GenBank, EMBL, GFF3, `.dna`, `.ab1`, FASTQ, `.ape` | ver siguiente bloque |
| Exportar a formatos estándar | hecha | `export.rs:27` `EXPORT_FILTERS` = GenBank, EMBL, GFF3, FASTA (+CSV de primers) | round-trip de primers/notas incompleto. S |
| 23 formatos de importación | mayoría descartada a propósito | presentes: GenBank/DDBJ, EMBL(ENA), ApE (como GenBank) | **Alignment formats: solo escritura** (`msa_results_page.rs` escribe FASTA/Clustal/PHYLIP, no los lee) → **S**; **Swiss-Prot ausente** → **S**; los 18 binarios restantes descartados sin ficheros de muestra (plan fase 7) |
| Simular y guardar geles | hecha | `analysis/gel.rs`, PNG en `digest_ui.rs` | — |
| Simular digestión / PCR en el gel | hecha | `gel.rs`, carriles de PCR | movilidad superenrollada rechazada a propósito |
| Colección amplia de marcadores de PM | parcial | 6 escaleras, sin fuente citada | bloqueado por datos (NEB devuelve 403) |
| Crear y editar features | hecha | `CreateFeature` (`commands.rs:68`), `feature_editor.rs`, borrado en `feature_menu.rs` | — |
| Anotación automática | hecha | `features/matcher.rs` + 53 entradas | biblioteca pequeña (S, continuo) |
| Tipos de feature propios | hecha | `settings.rs:345` `custom_kind_color`, `:363` `custom_kind_names`, `settings_window.rs` | — |
| Anotar features nuevas a mano | hecha | crear desde selección | — |
| Numeración sofisticada de traducciones | ausente | grep sin resultados | descartado a propósito (nicho) |
| Salto ribosómico | ausente | solo `RibosomeBindingSite` en `features/library.rs:16` | descartado a propósito |
| Ver y editar features traducidas | hecha | `analysis/translate.rs`, `codons.rs` | — |
| ORFs | hecha | `analysis/orf.rs`, `orf_score.rs` | apagado >1 Mbp (declarado) |
| Traducción de toda la secuencia | hecha | 1/3/6 marcos en `display_panel.rs`, `draw_frames` por ventana visible | no persistido en `.grsx` |
| **Comprobar marcos de lectura para fusiones génicas** | **ausente** | grep sin ruta de "fusion frame check" | **S-M** |
| Make Protein | hecha | `MakeProteinDocument` (`commands.rs:63`) | desde selección en hebra inversa: diferido |
| Reverse Translate | hecha | `analysis/reverse_translate.rs` (frecuente/aleatorio/degenerado) | — |
| Alinear lecturas con una referencia | hecha | `analysis/sequencing/reference.rs:82` `align_read`, `:105` cancelable, `ui/read_comparison_page.rs` | — |
| Verificar clonación o mutagénesis | parcial | existen comparación de lecturas y alineamiento, pero no hay "verificar contra esta construcción" en un clic | **S** |
| Alinear cDNA a un cromosoma | ausente | sin alineamiento con huecos de intrón | L, pregunta abierta al dueño |
| Pairwise y MSA de ADN y proteína | hecha | `analysis/alignment.rs`, `msa.rs`, matriz de identidad (`msa_results_page.rs:224`) | — |
| Clustal Omega / MAFFT / MUSCLE / T-Coffee | descartada a propósito | binarios externos | — |
| Contig assembly (CAP3) | parcial / **no verificado** | `sequencing/consensus.rs:321` alinea varias lecturas contra una plantilla semilla | no hay ensamblado de contigs *de novo* de ≥3 lecturas Sanger. M |
| Múltiples vistas de ADN/ARN/proteína | hecha | pestañas Mapa, Secuencia, Features, Enzimas, Primers, Estructura, Historial (`DocTab`) | — |
| Secuencias grandes (cromosomas) | parcial | medido fluido hasta 50 Mbp (fase 11) | digest/ORF apagados >1 Mbp; techo f32 ~20 Mbp es **estimación analítica, no medida**; 1 Gbp descartado (XL) |
| Editar ADN, ARN y proteína | hecha | `ui/edit_input.rs`, `model/edit.rs` | — |
| Colorear secuencias | hecha | `display_panel.rs:622` `BaseColors::{Hydrophobicity,Charge}` + nucleótido | no persistido |
| Visualizar %G+C | hecha | panel GC | — |
| Estructura secundaria ssDNA/ssRNA/oligo | parcial | `analysis/fold.rs` (Zuker MFE), `oligo.rs`, `ui/structure_page.rs` | **ARN rechazado** (falta set de parámetros publicado); tablas de bucle marcadas `UNVERIFIED`; ≤600 nt para alternativas |
| Undo completo | hecha | `model/edit.rs` + primers y topología en `History` | no cubre ajustes de visualización ni selección (correcto) |
| Historial gráfico del producto | hecha | `ui/history_page.rs` (5 tests), ancestros embebidos en `.grsx`, "Trim" | — |
| Colores de historial | ausente | grep sin resultados | S, pero necesita procedencia por base. Diferido |
| Collections | ausente | grep "collection" solo da claves de GenBank y `std::collections` | diferido por diseño (los documentos viven dentro de `.grsx`). M |
| Buscar ADN/ARN/proteína | hecha con límite | `analysis/search.rs` | en proteína: texto exacto, una hebra, sin IUPAC, **y la UI no lo dice**. S |
| Buscar enzimas, features o primers | hecha | `search.rs:9-15` `Mode::{Sequence,Enzyme,Feature,Primer}` | — |
| Multiplataforma Windows/macOS/Ubuntu | parcial / **no verificado** | matriz en `.github/workflows/ci.yml` (modificado, sin commitear) | nunca ejecutada en GitHub (fase 12 lo admite) |
| Modo visor sin activación | descartada a propósito | la app es libre | — |

## B) UI/UX

Lo que está bien y no hace falta tocar: coherencia de menús (tests `menu_labels_are_unique`, `menu_shortcuts_are_unique`, `toolbar_commands_have_icons_and_a_menu_entry` en `commands.rs:458-500`); tema claro/oscuro/sistema con tests de contraste (`ui/theme.rs`, `theme_contrast_tests.rs`); modales que se quedan el teclado (`shortcuts::modal_open`); drag-and-drop de archivos a la ventana (`app/documents.rs:499`, con test); cobertura de test por pantalla nueva (map_export 12, codon_tools 7, recombination 7, golden_gate 5, cloning 5, history 5, structure 2; la más floja es `anneal_dialog.rs` con 1).

Huecos, por orden de molestia:

1. **Los atajos de edición solo funcionan en la pestaña Secuencia.** `Ctrl+Z/Y`, `Ctrl+C` y `Ctrl+A` se leen en `edit_input.rs:40-70` y `sequence_page.rs:200-220`, pero `commands::shortcut_action` (`commands.rs:417`) solo despacha New/Open/Find/Export/Settings/CloseTab/Quit (+save). Grep: no hay `Event::Copy` ni `Key::Z` en `mapview.rs`, `features_page.rs`, `digest_ui.rs`, `primers_page.rs` ni `app/layout.rs`. En Mapa/Features/Enzimas/Primers/Estructura/Historial el menú Editar los muestra habilitados y con atajo, y la tecla no hace nada.
2. **Menú Ayuda vacío**: `titlebar.rs:245-248` solo pinta la versión. Sin "Atajos de teclado", sin "Acerca de", sin licencia.
3. **32 de los 45 comandos no tienen atajo** (`Command::shortcut`, `commands.rs:260-277`), incluidas las seis vistas; SnapGene usa Ctrl+1..n para cambiar de vista.
4. **Sin impresión ni PDF**: grep de `print`/`imprim` no encuentra ninguna ruta de impresión. SnapGene imprime mapa y secuencia. PDF del mapa diferido en la fase 8.
5. **Drag-and-drop limitado** a archivos soltados en la ventana: no se arrastran fragmentos ni documentos entre paneles (reordenación de pestañas: no verificada).
6. **Literales sin `tr!`**: `digest_ui.rs:740` `ui.label("PCR:")`, `primers_page.rs:597` `"Oligo"` y `:606` `"Na⁺/K⁺"`, y `window_frame.rs:320` `ui.button("Behind")` (parece resto de depuración). El resto de los `label("")`/`"—"`/`".."` son símbolos y están bien.
7. **Accesibilidad**: hay `widget_info` en los botones compartidos (`layout.rs:62` y `:97`, `newseq.rs:73`, `history_page.rs:186`) y un test de `accesskit_node().is_disabled()` (`display_panel.rs:702`), pero los lienzos (mapa, vista de secuencia, cromatograma, gel, diagrama de arcos) no exponen nada a AccessKit ni tienen navegación por teclado. Es el hueco grande y no cabe en una tarea S/M.
8. **Estados vacíos**: la secuencia vacía sí lo tiene (`sequence_page.rs:152-158`). No verificado para Features/Primers/Enzimas/Estructura/Historial.
9. **Mensajes engañosos ya documentados y no corregidos** (de `feature-gaps.md` §6; no revalidados hoy uno por uno): PNG del gel recortado en silencio (`digest_ui.rs:467`), PHYLIP corta nombres a 10 caracteres sin desambiguar, Newick del árbol guía UPGMA exportado sin la salvedad dentro del fichero.
10. **9 snapshots wgpu fallan en la máquina del dueño** y nunca se han regenerado, así que "sin cambios de snapshot" no sirve hoy como criterio de aceptación.

## C) Ocho mejoras implementables ahora (todas S o M, sin datos externos)

1. **(S) Atajos de edición globales.** Añadir `Undo, Redo, Copy, SelectAll` al bucle de `commands::shortcut_action`, guardados por `st.tab != Some(DocTab::Sequence)` para no duplicar con `edit_input`. Tareas: ampliar el array de `shortcut_action`; añadir el guard; nada más. Tests: `undo_shortcut_works_outside_the_sequence_tab`, `sequence_tab_does_not_double_undo`, `copy_shortcut_on_the_map_tab`.
2. **(S) Ctrl+1..6 para las seis vistas.** Seis constantes en `shortcuts.rs`, seis ramas en `Command::shortcut`, despachar en `shortcut_action` (el menú Ver ya pinta el atajo solo). Tests: `view_shortcuts_are_unique` (reutiliza `menu_shortcuts_are_unique`), `ctrl_1_selects_the_map_tab`, `view_shortcuts_need_a_document`.
3. **(S) Menú Ayuda real.** "Atajos de teclado…" abre una ventana generada recorriendo `FILE_MENU…TOOLS_MENU` con `Command::label` + `format_shortcut` (cero texto nuevo que traducir) y "Acerca de" con versión, licencia GPL y la cita de Roberts et al. que el plan pide para las enzimas. Tests: `help_window_lists_every_command_with_a_shortcut`, `help_window_closes_with_escape`.
4. **(S) Traducir los literales sueltos y quitar el botón "Behind".** `digest_ui.rs:740`, `primers_page.rs:597/606`, `window_frame.rs:320`. Test: `primers_table_headers_differ_between_languages` (compara la etiqueta en EN y ES con `i18n::set_lang`).
5. **(S) Isoesquizómeros calculados, no importados.** Derivarlos del propio catálogo (mismo sitio de reconocimiento y mismos cortes `top`/`bottom`) y mostrarlos en la información de enzima: cubre parte de "View detailed enzyme information" sin tocar REBASE. Tests: `isoschizomers_are_computed_from_the_table`, `an_enzyme_without_isoschizomers_shows_none`, `isoschizomers_are_symmetric`.
6. **(S) "Verificar contra esta construcción".** Un botón en `read_comparison_page.rs` que alinea la lectura contra el documento activo con `reference::align_read_cancellable` y emite el informe que ya existe (`diffs_to_csv`). Cierra la línea "Verify cloning or mutagenesis". Tests: `verify_against_active_document_reports_one_substitution`, `verify_is_disabled_without_a_nucleotide_document`, `verify_respects_the_budget_check`.
7. **(M) Diseño automático de primers para la clonación por restricción.** Reutiliza `primer_design.rs` + `tails.rs`: con el vector, el inserto y las enzimas ya elegidos en `cloning_page.rs`, propone la pareja con cola `espaciador + sitio`, avisa si el sitio ya aparece dentro del inserto y respeta la ventana de Tm existente. Es la única línea del `todo` completamente ausente dentro de un área ya construida. Tareas: función en `analysis/cloning/` que tome `(inserto, enzima_5, enzima_3)`; pestaña "Primers" en `cloning_page`; insertar los primers en el documento con el camino existente. Tests: `cloning_primers_carry_the_chosen_sites`, `cloning_primers_warn_when_the_site_is_internal`, `cloning_primers_respect_the_tm_window`, `cloning_primers_are_undoable`.
8. **(S) Decir en la UI los dos límites que hoy engañan.** Nota junto al modo de búsqueda de proteína (texto exacto, una hebra, sin IUPAC, `search.rs:133`) y una línea de comentario dentro del Newick exportado diciendo que es el árbol guía UPGMA y no una filogenia. Tests: `protein_search_shows_its_limit`, `newick_export_states_it_is_a_guide_tree`.

## Lo que se deja fuera y por qué

- **Marcadores de gel adicionales** — bloqueado por datos: ninguna hoja de datos verificada (NEB devuelve 403). Necesita que el dueño aporte URL/catálogo.
- **ARN en estructura secundaria y las tablas de bucle `UNVERIFIED`** — bloqueado por datos: falta un set de parámetros publicado (SantaLucia & Hicks 2004 para ADN, uno de ARN para ARN).
- **Proveedores y sensibilidad real a metilación (ningún enzima se bloquea hoy)** — bloqueado por licencia: REBASE sin confirmar; la tabla de Promega nunca dice "bloqueado".
- **Los 18 importadores binarios** (Clone Manager, Vector NTI, MacVector, …) — sin ficheros de muestra; adivinar un formato binario está prohibido por el propio plan.
- **Alineadores externos y CAP3** — binarios separados, fuera del alcance declarado.
- **PDF del mapa** — necesita las anchuras AFM de Helvetica de fuente primaria; hoy se imprime el SVG desde el navegador.
- **Impresión nativa** — eframe no la ofrece; sería una ruta propia de paginación (M-L).
- **1 Gbp y el techo f32 de coordenadas** — XL.
- **cDNA a cromosoma con intrones** — L, y el propio plan lo tiene como pregunta abierta.
- **Collections** — exige cambiar cómo viven los documentos (hoy dentro de `.grsx`), M y con decisión de diseño pendiente.
- **Colores de historial** — requiere procedencia por base, que no se registra.
- **Numeración de traducciones y salto ribosómico** — descartados a propósito por nicho.
- **Accesibilidad de los lienzos** (mapa, secuencia, cromatograma) — el hueco mayor de UX, pero M-L; no cabe en esta tanda.
- **CI de Windows/macOS** — ya configurado, pendiente de ejecutarse en GitHub; no verificable desde aquí.
- **Contig *de novo* de ≥3 lecturas Sanger** — M, heurística propia; menos valor que las ocho de arriba.

---
No comprobado: no ejecuté `cargo check`/`cargo test` ni abrí la app, así que "parcial/hecha" se apoya solo en lectura de código; no revalidé uno por uno los seis fallos de `feature-gaps.md` §6 ni revisé los estados vacíos de Features/Primers/Enzimas/Estructura/Historial. Riesgo que debes conocer: las fases 9-12 están sin commitear, así que esta revisión describe el árbol de trabajo, no `dev`; y la columna de metilación promete una protección que hoy no bloquea ningún enzima real.

---

# Actualización 2026-12-21: contraste con el listado oficial y con capturas de SnapGene

Fuentes leídas hoy: [snapgene.com/features](https://www.snapgene.com/features) (secciones "All Features") y [snapgene.com/llms.txt](https://snapgene.com/llms.txt). Capturas oficiales del CDN de SnapGene (`3_Automatically_View_Plasmid`, `5_agarose_gel`, `6_Automatically_create_graphical_history`) frente a los renders reales de la app en `tests/snapshots/` (`sequence_map_dark`, `sequence_text_light`). Esta comparación es visual y de listado: no se ha usado SnapGene ni se ha pulsado nada en la app.

Lo que cambió desde la revisión del 2026-12-18 y deja de ser un hueco: estructura secundaria de ARN (modelo reducido), PDF del mapa, marcador GeneRuler 1 kb Plus con fuente, tablas de bulge y bucle interno del ADN verificadas, "primers automáticos para la clonación por restricción", "verificar contra una construcción", isoesquizómeros, atajos globales, menú Ayuda.

## Huecos funcionales frente al listado oficial (lo que sigue sin existir)

| Función anunciada por SnapGene | Estado en la app | Tamaño / bloqueo |
|---|---|---|
| Check reading frames for gene fusions | ausente | S-M |
| Align cDNA to a chromosome | ausente | L, decisión del dueño |
| Collections / colores de historial | ausentes | M; colores exigen procedencia por base |
| Sensibilidad a metilación con prevención de errores | parcial: ningún enzima queda bloqueado de verdad | bloqueado por datos |
| Conjuntos de enzimas "por compañía" | parcial: no existe el campo proveedor | S-M, REBASE sin confirmar |
| Contig assembly de novo (CAP3) | parcial: consenso contra plantilla semilla | M |
| Clustal Omega, MAFFT, MUSCLE, T-Coffee | descartado: binarios externos | — |
| Importar los 23 formatos listados | 3 de 23 (GenBank/DDBJ, EMBL, ApE vía GenBank); Swiss-Prot y formatos de alineamiento (solo escritura) ausentes | S para esos dos; 18 binarios sin ficheros de muestra |
| Print | ausente | M-L |
| Numeración sofisticada de traducciones, salto ribosómico | ausentes, descartados por nicho | — |
| Gel con 9-10 carriles de construcciones distintas, cada uno con su combinación de enzimas, documento de gel guardable | la app simula el gel dentro de la digestión del documento; no hay documento de gel multicarril | M, no verificado a fondo |
| CRISPR guide design (guía en snapgene.com) | ausente | M |
| Marcadores de PM: "comprehensive collection" | 7; solo el GeneRuler 1 kb Plus cita fuente | bloqueado por datos |

## Diferencias de UI/UX vistas en las capturas

1. **Pestañas de vista.** SnapGene las pone arriba del área de trabajo (Map, Sequence, Enzymes, Features, Primers, History); la app las pone abajo (Mapa, Secuencia, Features, Enzimas, Primers) y el orden Enzimas/Features está invertido. Estructura e Historial aparecen solo cuando se usan.
2. **Panel Info a la derecha** (fecha de creación y modificación, "Confirmed experimentally", huésped de laboratorio, cepa, metilación Dam/Dcm/EcoKI, descripción, número de acceso, autor, comentarios): la app no tiene un panel equivalente. El huésped de metilación existe como ajuste (`Host`), pero no como metadato editable del documento. No he comprobado dónde se edita descripción y comentarios.
3. **Barra de herramientas.** SnapGene usa iconos con texto (Save, Undo, Redo, Cut, Copy, Paste, Print); la app usa solo iconos, más una barra de menús propia. No hay botón Print.
4. **Mapa circular.** Muy parecido en estructura. Diferencias: SnapGene pone las etiquetas de enzimas en negrita con líneas guía y las features en etiquetas con texto fuera del anillo; la app pinta el nombre de la feature sobre el arco. SnapGene muestra los primers de análisis en magenta con su rango; en la captura de la app (`sequence_map_dark`) no hay primers que comparar.
5. **Barra de estado.** SnapGene lleva el conjunto de enzimas activo ("Unique 6+ Cutters | Nonredundant 19/34") y la selección con tamaño y %GC; la app muestra tamaño y topología, sin el conjunto de enzimas.
6. **Historial.** SnapGene dibuja mini-mapas de cada ancestro con la operación en medio y un botón "Show History" por nodo; la app tiene `history_page.rs` con ancestros embebidos, pero no la he comparado visualmente (no hay snapshot de esa pestaña).
7. **Vista de secuencia.** Equivalente en contenido (regla, dos hebras, features, sitios de corte, minimapa). La app no muestra a la vez traducción y enzimas en la captura revisada; no he activado esas opciones.

## Qué haría falta para dar la paridad por comparada de verdad

SnapGene delante y la app abierta, comparando flujo a flujo (clonar, gel, historial, alineamiento). Esta actualización solo cubre listado y capturas estáticas.

---

# Estado tras la fase 13 (2026-12-21)

Hechos, con su límite (todo verificado con tests; nada probado a mano en la app):

| Hueco | Estado | Límite declarado |
|---|---|---|
| Print | hecho: `Archivo → Imprimir mapa…` (Ctrl+P) genera un PDF temporal y lo abre con el visor del sistema | solo el mapa; la vista Secuencia no tiene renderizador SVG |
| Comprobar marcos de lectura en fusiones | hecho: `Acciones → Comprobar marcos de lectura…` | features de un solo rango; stop solo en la parte de arriba; código genético estándar |
| Diseño de guías CRISPR | hecho: SpCas9 NGG, ambas hebras, GC%, sitios con el mismo seed en el documento, anotación con deshacer | sin puntuación de eficiencia (no hay tabla publicada verificada) |
| Importar Swiss-Prot | hecho: `.dat`, `.sp`, `.swiss` y `.txt` que empiece por `ID   ` | `AltName` y `Flags` se ignoran; posiciones inciertas se saltan con aviso |
| Leer alineamientos (FASTA alineado, Clustal, PHYLIP) | hecho: `Herramientas → Abrir archivo de alineamiento…` | PHYLIP en modo relajado (nombre separado por espacios) |
| Contigs de novo de ≥3 lecturas Sanger | hecho: `Herramientas → Ensamblar contigs de lecturas…`; 32 lecturas de 5000 pb en 0,45 s (release) | solape sin huecos: un indel real puede partir un contig; hasta 8 contigs |
| Panel Info (accession, autor, huésped, comentario, descripción) | hecho: `Ver → Panel de información`, cerrado por defecto, con GenBank round-trip y `.grsx` | la descripción y el nombre no pasan por `History`; el huésped solo viaja en `.grsx` |
| Conjunto de enzimas activo en la barra de estado | hecho, solo cuando hay un conjunto elegido | sin el recuento "19/34" |
| Gel con carriles de otros documentos abiertos | hecho: sección "Otros documentos" en el panel de gel | cada documento aporta un carril con las enzimas de su propia selección; no hay documento de gel guardable |

Pestañas de vista: ahora arriba y en el orden de SnapGene (hecho después). Sigue fuera: alineamiento de cDNA a cromosoma con intrones, Collections, colores de historial, proveedores y metilación real de enzimas, numeración de traducciones, salto ribosómico, aligners externos y los 18 formatos binarios sin ficheros de muestra.

Multibucle del ADN: ya no es provisional; usa la Tabla S2 del suplemento de SantaLucia y Hicks 2004 con sus 35 celdas exactas (0 a 6 bases libres, 3 a 7 hélices; el artículo la llama preliminar y su fila de 4 hélices es la más favorable, así que el MFE prefiere uniones de 4 vías compactas). Fuera de la tabla se extrapola linealmente (el artículo cita Jacobson-Stockmayer, que no cabe en el DP sin llevar u exacto). Coste: ADN de 600 nt con alternativas pasó de 5.7 s a 11.7 s, por lo que el límite de alternativas del ADN baja a 450 nt; un MFE de 3000 nt tarda 69 s (cancelable).

## Añadido después: alinear cDNA a genómico (2026-12-21)

`Acciones → Alinear cDNA a genómico…` alinea un cDNA (otro documento abierto) contra el documento activo con intrones: semillas de 12-meros, encadenado de exones, ajuste de uniones a GT..AG (CT..AC en la hebra inversa) y anotación de los exones con deshacer. Medido en release: genómico de 51 kb con 8 exones y cDNA de 2 kb en 5,6 ms.

Límites: sin huecos dentro de un exón (un indel lo parte en dos); intrones de hasta 100 kb y genómico de hasta 2 Mb, rechazado por encima de 200 kb en el diálogo; no corrige uniones no canónicas reales; sin puntuación estadística. Es para un gen, no para un cromosoma.

## Prueba manual con la app en uso

La comparación anterior es de listado y capturas estáticas. La prueba con la app abierta la hizo el usuario a mano (2026-12-22) y la dio por buena, sin fallos que corregir. Queda sin documentar qué casos recorrió, y esta máquina no pudo capturar la app real (la captura salía negra), así que no hay evidencia propia de esa prueba.


---

# Estado tras la fase 14 (2026-12-22)

Hecho y verificado con tests (1351 pasan; nada probado a mano en la app): ver `docs/phase14-review-leftovers-plan.md`. Cada punto con su límite declarado en el código (`shortcut:`).

Siguen sin hacerse, y por qué: marcadores de PM sin fuente (falta la hoja de datos), proveedores/buffers/temperatura y metilación que bloquee de verdad (falta una fuente con licencia, REBASE sin confirmar), los 18 importadores binarios (sin ficheros de muestra), ARN completo (hay que teclear las tablas de NNDB), Collections (decisión de diseño), colores de historial (exige procedencia por base), numeración de traducciones y salto ribosómico (descartados por nicho), aligners externos y CAP3 (binarios), 1 Gbp y el techo f32 (XL).

Además, por petición del dueño, la fase 15 añade el análisis de secuenciación shotgun (`docs/phase15-shotgun-plan.md`).

# Estado tras la fase 16 (2026-12-22)

Hecho (`docs/phase16-remaining-plan.md`, con tests; nada probado a mano en la app): Collections, colores de historial (procedencia por base del padre directo), numeración de traducciones, salto ribosómico, proveedores/buffer/temperatura/metilación editables por el usuario (vacíos de fábrica), conjuntos por compañía derivados de esos datos, escaleras de gel propias, aligners externos opcionales y aviso del techo f32.

Sin hacer, y qué dato falta: tablas NNDB de ARN completo (fichero con el set publicado), 18 importadores binarios (un fichero de muestra por formato), marcadores de PM con fuente (hoja de datos o catálogo), metilación y proveedores de fábrica (fuente con licencia compatible), fidelidad de Golden Gate y eficiencia CRISPR (tabla publicada), coordenadas f64 para cromosomas enteros (XL) y accesibilidad completa de los lienzos (M-L).

# Estado tras la fase 17 (2026-12-22)

Hecho con fuente primaria (`docs/phase17-primary-data-plan.md`): ARN con tablas NNDB Turner 2004 (mismatches terminales, horquillas especiales, bucles internos 1×1/2×1/2×2, dangles en exterior y multibucle, modelo d2); escaleras Thermo con cita (OneKbPlus corregido a 18 bandas); fidelidad de Golden Gate (Pryor 2020, CC BY); eficiencia CRISPR (Doench 2014 Rule Set 1); navegación por features del mapa con teclado y `widget_info` en gel, arcos y texto de consenso.

Sigue sin hacerse, con el motivo verificado: apilamiento coaxial, reparto óptimo de dangles, asimetría media y strain del multibucle de ARN (coste O(n³) o duplicar el tiempo del DP); escaleras NEB (HTTP 403), Bio-Rad (403) y λ/HindIII de 8 bandas (Promega no publica la lista); importadores binarios (falta un fichero de muestra por formato); metilación y proveedores de fábrica (falta fuente con licencia); coordenadas f64 para cromosomas enteros (XL).

# Estado tras la fase 18 (parcial)

Hecho: el plegamiento de ARN ya incluye d3, apilamiento coaxial (plano y con mismatch), asimetría media y strain del multibucle (estos dos tras el DP, no guían la búsqueda); alternativas en paralelo (ARN 400 nt con alternativas 1,2 s, antes 3,8 s; MFE de 3000 nt: ARN 25,3 s, ADN 47,3 s); ventana principal redondeada (solo en tiempo de ejecución). Sigue fuera: motivo GU especial, sales y otras temperaturas, pseudonudos y las coordenadas f64 (parte B de `docs/phase18-fold-coord-plan.md`).

# Cierre (2026-12-22)

Estado de la lista de paridad tras las fases 14 a 18 y la beta 1 (`v1.0.0-beta.1`). Por decisión del dueño («si no encuentras lo que falta en línea, guárdalo en un .md y dalo por finalizado»), los puntos siguientes se dan por **cerrados sin implementar**. Se buscaron en línea y no hay fuente utilizable; el detalle de cada intento está en `docs/phase18-online-search.md`:

- **Importadores binarios propietarios** (Clone Manager, Vector NTI, MacVector, Geneious, Lasergene, Sequencher, pDRAW32, CLC, Benchling): sin muestras ni especificación pública. Sí se implementaron `.gck` y `.xdna`/`.xprt`.
- **Escaleras NEB 1 kb / 100 bp, Bio-Rad EZ Load:** las hojas de NEB y Bio-Rad devuelven HTTP 403. Las escaleras siguen en el código con fuente secundaria declarada (`shortcut:`).
- **Sensibilidad a metilación (Dam/Dcm/CpG) y proveedores de fábrica:** ninguna fuente descargable; REBASE no aclara si sus datos pueden ir en un repositorio GPL. Siguen vacíos de fábrica y editables por el usuario.

Lo demás de la lista está hecho o descartado a propósito, con su límite declarado en el código (`shortcut:`).

## Accesibilidad y coordenadas (verificado el mismo día)

- **Lienzos con `widget_info`:** mapa (con navegación por features con teclado), vista Secuencia (cursor y selección con teclado), gel, diagrama de arcos, texto de consenso, gráficas, filas y regla del MSA, bloque de alineamiento, vista del par de primers y de la unión del primer. Se omitieron a propósito la lista de features (solo un cuadradito decorativo junto a un botón que ya nombra la feature) y los tiradores de redimensionado.
- **Límite declarado:** las gráficas y las filas del MSA son `Sense::hover`, así que no se enfocan con Tab; un lector de pantalla las encuentra por el árbol de accesibilidad. Solo el mapa y la vista Secuencia se manejan con teclado. Mejorar si alguien lo necesita.
- **f64:** hecho en el mapa y la vista Secuencia. El minimapa ya usaba `f64`; las gráficas y el SVG no lo necesitan (error de menos de un píxel). El límite de ~50 Mb del desplazamiento ya no existe: por encima de ~3,3 Mb (`SCROLL_CAP`) la vista Secuencia usa un modo virtual con posición f64 (fase 19); sin animación de salto ni rebote en ese modo, solo medido hasta 50 Mb y sin prueba manual en pantalla.

Los planes y especificaciones de fase que se citan en este documento (`docs/phase*-plan.md`, `docs/phase*-spec.md`, `docs/snapgene-parity-plan.md`) se eliminaron del árbol una vez ejecutados; se pueden recuperar del historial de git hasta el commit `71f58ac`.
