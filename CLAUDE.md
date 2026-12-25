# Salas

Antes se llamó GenoTools; el formato de sesión sigue siendo `genotools-session` y la configuración migra de `genotools` a `salas`.

App de escritorio en Rust (edición 2024, egui/eframe 0.37) para análisis y clonación de secuencias. Licencia GPL: nada incompatible en `assets/`. No se añaden dependencias nuevas sin motivo.

## Cómo trabajar (obligatorio)

Cuando se pida implementar una función nueva o programar algo, coordina los modelos así:

- **Opus** (subagente `Plan`, `model: opus`): planifica, decide el diseño y actúa de advisor. Entrega tipos, firmas, tareas secuenciales y nombres de tests antes de escribir código. Si el plan es largo, guárdalo en `docs/` para que los agentes lo lean en vez de repetirlo en cada prompt.
- **Sonnet** (`general-purpose`, `model: sonnet`): escribe el código y los tests, una tarea cada vez.
- **Haiku** (`Explore`, `model: haiku`): búsquedas con grep, mapas de uso y tareas ligeras de solo lectura.

Las tareas de código van en secuencia, nunca en paralelo (memoria limitada y todas tocan `seqview.rs`). Tras cada tarea, vuelve a ejecutar los tests tú mismo antes de darla por buena. Los commits solo cuando el usuario los pida.

## Compilar y probar (poca RAM)

- Siempre `nice cargo check --workspace --tests -j2` y `nice cargo test --workspace --no-fail-fast -j2 -- --test-threads=2`; para acotar, `-p <crate>`. Nunca builds sin `-j2`.
- **No ejecutar `cargo fmt`** global (reformatea archivos ajenos): usa `rustfmt --edition 2024 <archivo>` solo en los archivos editados y revisa `git diff --stat`.
- Hay 16 tests de snapshot wgpu en `ui::app::ui_tests` (crate salas-ui) que ya fallan en esta máquina: `common_features` compact dark/light y zoom150 light, `gc_panel` dark/light, `new_sequence` dark, `primers_tab` dark/light, `search_compact` light, `home_snapshot_light`, `home_compact_snapshot_light`, `home_zoom150_snapshot_light`, `home_zoom150_menu_snapshot_light`, `home_recent_two_columns_snapshot_light`, `home_hidpi_snapshot_dark` y `home_theme_size_scale_matrix`. Cualquier otro fallo es real. No regenerar snapshots sin que el usuario lo pida.

## Estructura por crates

Workspace en `crates/` (plan y motivos en `docs/plan-pulido-crates.md`). Grafo: `salas-app` -> `salas-ui` -> `salas-session` -> `salas-core` -> `salas-i18n`; solo hacia abajo.

| Crate | Contiene |
|---|---|
| `salas-i18n` | `Lang`, macros `tr!`/`trf!`/`trn!` (exportadas desde aquí), configuración y utilidades de tiempo |
| `salas-core` | modelo, formatos, análisis, export, informes y datos (`assets/` de enzimas, ARN, clonación, CRISPR, features) |
| `salas-session` | formato `.grsx` (contenedor, manifiesto, carga y guardado) |
| `salas-ui` | egui: `ui/`, `services/` (BLAST, etc.), fuentes e iconos (`assets/`), snapshots (`tests/snapshots`) |
| `salas-app` | binario `salas` (paquete `salas`; `cargo run -p salas`) |

- La feature `test-support` de `salas-i18n` y `salas-core` solo se activa desde `[dev-dependencies]`.
- Cada crate lleva sus `assets/`; `assets/logo` y los fixtures (`tests/fixtures`) siguen en la raíz.
- La versión vive en `[workspace.package]` del `Cargo.toml` raíz; `release.yml` y `packaging/` la leen con regex (primera línea `version = `).

## Convenciones

- Todo texto visible: `tr!("English", "Español")`, `trf!` para interpolar, `trn!` para plurales. Un caché que guarde texto traducido debe incluir `crate::i18n::Lang` en su clave.
- Los tests de UI no usan snapshots nuevos: usa `egui_kittest` con `context.run_ui` o `Harness` y `crate::ui::fonts::setup` si se dibuja texto.
- Selecciones: `Span { start, len }` (semiabierto, puede cruzar el origen en circulares); `SeqViewState::selection(n)`. Cuidado con inclusivo vs semiabierto.
- Cambios al documento pasan por `History` (`replace_all`, `record_meta_change`, `apply`); no se construye un segundo remapeador de features.
- `.grsx`: solo cambios aditivos con `#[serde(default)]`; no subir `SESSION_FORMAT_VERSION` sin necesidad. `Provenance` ya tiene `#[serde(other)] Unknown`.
- Un atajo con límite conocido lleva el comentario `shortcut: <límite>, <cuándo mejorarlo>`.

## Documentos del plan

Los planes y especificaciones de las fases 1 a 19 (`docs/snapgene-parity-plan.md`, `docs/phase*-spec.md`, `docs/phase*-plan.md` y los registros de trabajo) se eliminaron del árbol una vez ejecutados; siguen en el historial de git hasta el commit `71f58ac`. Quedan `docs/snapgene-parity-review.md` (revisión de paridad y cierre), `docs/phase10-rna-params.md` (origen de los datos de ARN) y `docs/phase18-online-search.md` (lo que no se encontró en línea). Fases 0-12 hechas (9, 10 y 11 reducidas; ARN de la fase 10 con modelo reducido, ampliado en la fase 17; multibucle de ADN sin verificar; marcadores de gel de la 12: solo GeneRuler 1 kb Plus tiene fuente citada, los 6 previos no). Pendiente: revisión de paridad con SnapGene.

Fase 13 hecha (huecos de paridad: Print, marcos de fusión, CRISPR, Swiss-Prot, alineamientos, contigs, panel Info, gel con otros documentos). Las pestañas de vista van arriba y en el orden de SnapGene (Map, Sequence, Enzymes, Features, Primers, History). Multibucle de ADN con la Tabla S2 del suplemento de SantaLucia y Hicks (tabla exacta de 0 a 6 bases libres y 3 a 7 hélices; fuera se extrapola linealmente, declarado).

Fase 14 hecha: literales traducidos, marcos y colores de base en `.grsx`, recuento del conjunto de enzimas, nombre/descripción por `History`, Cortar/Pegar, Make Protein desde la hebra inversa, tabla de codones desde los CDS, primers de vuelta al importar GenBank/EMBL, clonación con hasta 4 insertos, impresión de la vista Secuencia, descarte con aviso de carriles de gel y accesibilidad mínima de los lienzos. Siguen fuera, por datos, licencia o decisión: marcadores de gel sin fuente, proveedores y metilación real de enzimas, importadores binarios, ARN completo, Collections, colores de historial, numeración de traducciones, salto ribosómico y aligners externos.

Fase 16 hecha: aviso del techo f32 (>16,7 Mb, sustituido en la fase 18 por el límite de 50 Mb del desplazamiento), escaleras de gel, metadatos de enzima y marcas de metilación editables por el usuario (vacíos de fábrica: el bloqueo real solo viene de esas marcas), conjuntos por proveedor derivados de esos metadatos, numeración de traducciones (`/number_from`) y salto ribosómico (join con solape o hueco), Collections (etiquetas en el workspace de cada documento), capa de procedencia por base (solo padre directo y solo si cuadran las longitudes) y aligners externos opcionales detectados en PATH (mafft, muscle, clustalo, t_coffee; cap3 solo detectado; probados solo con scripts falsos, ningún programa real instalado). Sin hacer, por datos o decisión: tablas NNDB de ARN completo, importadores binarios sin ficheros de muestra, marcadores de gel sin hoja de datos, fidelidad de Golden Gate, eficiencia CRISPR, coordenadas f64 (XL).

Fase 17 hecha: citas de las escaleras Thermo corregidas y OneKbPlus a 18 bandas según MAN0000898 (T1); ARN con tablas NNDB completas (T2-T5: mismatches terminales, horquillas especiales, bucles internos 1×1/2×1/2×2/1×n/2×3 y dangles/mismatch en exterior y multibucle, modelo d2; completado en la fase 18), salvo motivo GU especial, sales/otras temperaturas y pseudonudos, y documentado en `docs/phase10-rna-params.md` y en el aviso de la UI (T6); `widget_info` en el gel, los arcos y el texto de consenso (T7). También (T8-T10): navegación por features del mapa con Alt+flechas/Enter/Esc (anunciada por `widget_info`); fidelidad de ligación de Golden Gate con las tablas de Pryor et al. 2020 (CC BY 4.0; fórmula agrupada por pares, 81,8 % para el conjunto MoClo vegetal; cada enzima usa su propia tabla (BsaI-HFv2, BsmBI-v2, Esp3I, BbsI-HF, SapI); las demás aproximan con la de BsaI/SapI y la UI lo avisa); y eficiencia de sgRNA con Doench 2014 Rule Set 1 (pesos de la Supp. Table 9, sin oráculo publicado contra el que comparar). Siguen fuera (el multibucle de ARN lo cerró la fase 18): marcadores NEB/Bio-Rad/λ-HindIII sin hoja accesible; importadores binarios sin muestras; metilación y proveedores de fábrica sin fuente con licencia; coordenadas f64.

Fase 15 hecha (shotgun): modo Shotgun en el diálogo de secuenciación (FASTQ simple o pareado), QC con filtrado, mapeo a un ADN abierto (cobertura, huecos, variantes, consenso) y ensamblado de Bruijn k=31 con N50 y contigs a documento. Límites: nanopore no se ensambla (se avisa) y solo muestra variantes > 50 %; un solo k; referencia hasta 6 Mb; k-meros hasta 14 M. Cifras medidas en release con `muestras/` (Ébola Illumina 10 000 lecturas: 1 contig de 18 725 pb en 0,1 s, 95 MB; E. coli simulada 5×: 24 s, 228 MB; nanopore DRR155250 y DRR270762); ninguna muestra real empareja shotgun con su referencia, y los tests `shotgun_sample_*` son `#[ignore]`.

Fase 18 hecha parcialmente: ARN completo en el multibucle (d3 exacto, apilamiento coaxial plano y con mismatch en el DP, asimetría media y strain sumados tras el DP a la MFE y a cada alternativa; con más de 400 nt solo corrigen el ΔG de la estructura, el DP no los busca; ΔG positivo repuntuado = cadena abierta). Óptimo NNDB del multibucle de 4 ramas: −5.9 (configuración 7), no −4.9. Alternativas en paralelo con `thread::scope`; medido en release (12 hilos): ARN 400 nt con alternativas 1,2 s (antes 3,8 s), ADN 450 nt 0,9 s, MFE solo de 3000 nt: ARN 25,3 s, ADN 47,3 s; `alt_len_limit` no cambia (ARN 400, ADN 450). Ventana principal con esquinas redondeadas (solo en tiempo de ejecución; los tests no la ven). Coordenadas f64 en el mapa y la vista Secuencia (B1-B3): sin techo por f32: el desplazamiento de la vista Secuencia pasa a modo virtual con posición f64 por encima de ~3,3 Mb (`SCROLL_CAP`; sin animación de salto ni rebote en ese modo; solo medido hasta 50 Mb, sin prueba manual en pantalla). Importadores binarios (fase 18): Gene Construction Kit `.gck` y Xdna `.xdna`/`.xprt` (DNA Strider, Serial Cloner), escritos desde la especificación de Goutte-Gattat (CC BY-SA 3.0); extraen secuencia, topología, nombre y features, no sitios, versiones ni salientes; probados con muestras reales de Biopython solo en tests `#[ignore]` (`real_gck_sample_opens`, `real_xdna_samples_open`); un GCK circular real sin verificar. Sin fuente accesible tras la búsqueda en línea: hojas de NEB y Bio-Rad, Clone Manager, Vector NTI, MacVector, Geneious, Lasergene, Sequencher, pDRAW32, CLC y Benchling, sensibilidad a Dam/Dcm/CpG y proveedores de REBASE (licencia sin aclarar).

Fase 19 hecha: desplazamiento virtual.
