# Plan de implementación — analizador de secuenciación FASTQ

**Estado:** plan para revisión. No se ha modificado código de la aplicación.

**Objetivo:** añadir a GenoTools un analizador de datos de secuenciación estilo SnapGene/FastQC: importación de FASTQ, métricas de calidad, curvas de fidelidad y gráficos de barras, ejecutado en segundo plano y con resultados navegables.

**Archivo:** `plan_secuenciacion.md`

---

## 1. Alcance

### 1.1 Primera entrega (MVP)

1. Importar uno o varios archivos `.fastq`, `.fq`, `.fastq.gz` o `.fq.gz`.
2. Parsear en streaming, sin cargar todas las lecturas en memoria.
3. Calcular un informe agregado:
   - lecturas, bases, longitud mínima/media/máxima;
   - contenido GC, porcentaje de `N` y bases no estándar;
   - Q20, Q30, Q medio y fidelidad media;
   - errores esperados acumulados;
   - métricas por posición/ciclo: calidad media, fidelidad, composición A/C/G/T/N;
   - histogramas de longitud, calidad y GC;
   - resumen por archivo.
4. Mostrar una pestaña de resultados con:
   - tarjetas de resumen;
   - curva de fidelidad por posición;
   - curva de calidad Phred media por posición;
   - barras apiladas de composición de bases por posición;
   - histograma de longitudes;
   - histograma de calidad;
   - histograma de GC;
   - tabla de archivos analizados.
5. Diálogo de importación con lista de archivos, eliminación individual, codificación de calidad y validación.
6. Trabajo en segundo plano con cancelación, progreso y sin bloquear el repintado.
7. Exportar un informe Markdown y, opcionalmente, las métricas por ciclo en CSV.
8. Pruebas unitarias, de integración, de job y snapshots de UI en tema claro y oscuro.

### 1.2 Fuera del MVP

Estas funciones no se implementan en la primera entrega, pero la arquitectura las deja preparadas:

- archivos Sanger `.ab1` y cromatogramas;
- alineamiento de lecturas contra una referencia;
- llamada de variantes y frecuencia alélica;
- ensamblaje de contigs;
- lectura de BAM/CRAM;
- recorte de adaptadores o trimming por calidad;
- análisis combinado de pares R1/R2;
- inspección individual de lecturas;
- persistencia de los resultados en sesiones `.grsx`.

### 1.3 Decisiones asumidas

- El formato inicial es FASTQ; SnapGene se usa como referencia visual y de flujo, no como especificación binaria.
- La codificación por defecto es **Phred+33**. Se ofrecerá Phred+64 como opción explícita, no auto-detectada.
- Se admite gzip desde el MVP porque es habitual en FASTQ reales. `flate2` ya aparece en `Cargo.lock` como dependencia transitiva de `zip`; se añadirá como dependencia directa.
- Varios archivos se analizan como un único dataset agregado y se conserva el resumen por archivo.
- Los resultados son datos derivados y efímeros: viven en la pestaña, no se serializan en la sesión.
- No se añadirá una librería de gráficos. El proyecto ya dibuja gel y otras visualizaciones con el painter de egui; se creará un módulo pequeño y reutilizable de gráficos para mantener el tema y evitar una dependencia nueva.

---

## 2. Definiciones de métricas

Estas definiciones deben quedar en el núcleo, no repartidas por la UI.

| Métrica | Definición |
|---|---|
| Phred `Q` | `Q = -10 · log10(p_error)` |
| Probabilidad de error | `p_error = 10^(-Q/10)` |
| Fidelidad de una base | `1 - p_error` |
| Fidelidad media por ciclo | `1 - media(p_error)` de las bases de ese ciclo |
| Q medio por ciclo | `-10 · log10(media(p_error))` |
| Fidelidad global | `1 - errores_esperados / bases_totales` |
| Errores esperados | `Σ 10^(-Q_i/10)` sobre todas las bases |
| Q20 / Q30 | proporción de bases con `Q >= 20` / `Q >= 30` |
| GC | `(G + C) / (A + C + G + T)`; `N` y otras bases se informan aparte |
| Longitud media | media aritmética de las longitudes de lectura |
| Mediana de longitud | calculada desde el histograma de longitudes |

Reglas importantes:

- La fidelidad por ciclo usa como denominador solo las lecturas que alcanzan ese ciclo. No se penaliza a una lectura corta por no tener bases posteriores.
- La media de calidad no es la media aritmética de los Q; se calcula a partir de la probabilidad media de error, que es la forma correcta de combinar calidades.
- El histograma de calidad es por base, no por lectura.
- La composición de bases se calcula por ciclo y se muestra como porcentaje; `N` y bases no estándar tienen su propia categoría.
- Los valores se acumulan con `u64` para conteos y `f64` para probabilidades; la UI recibe valores ya finalizados.

---

## 3. Arquitectura modular

### 3.1 Capas y dirección de dependencias

```text
formats::fastq              parser puro, sin UI ni análisis
        │
        ▼
analysis::sequencing        acumulación, métricas y modelo de informe
        │
        ▼
ui::sequencing_dialog       selección de archivos y opciones
ui::sequencing_results_page presentación del informe
ui::charts                  primitivas de línea/barras reutilizables
        │
        ▼
ui::job + ui::app           ejecución, progreso, pestañas y menús
```

Reglas:

- `formats` no depende de `analysis` ni de `ui`.
- `analysis::sequencing` no depende de `ui`; recibe lectores y un callback de progreso.
- `ui::charts` no conoce FASTQ; recibe series y bins genéricos.
- `ui::sequencing_results_page` no parsea ni calcula métricas; solo pinta un `SequencingReport`.
- `ui::job` orquesta y mueve datos entre hilos; no contiene fórmulas estadísticas.
- Los errores se convierten a mensajes de usuario en la capa UI, no en el parser.

### 3.2 Archivos nuevos

| Archivo | Responsabilidad |
|---|---|
| `src/formats/fastq.rs` | `FastqReader`, `FastqRecord`, errores de formato, codificación Phred y apertura gzip. |
| `src/analysis/sequencing/mod.rs` | API pública `analyze_paths` y orquestación de archivos. |
| `src/analysis/sequencing/quality.rs` | Conversiones Phred ↔ probabilidad y fidelidad. |
| `src/analysis/sequencing/accumulator.rs` | Acumuladores incrementales por lectura y por ciclo. |
| `src/analysis/sequencing/histogram.rs` | Histogramas de longitud, calidad y GC; bins y consultas. |
| `src/analysis/sequencing/report.rs` | Tipos del informe, resumen por archivo, métricas y warnings. |
| `src/analysis/sequencing/export.rs` | Serialización pura a Markdown/CSV; sin diálogos. |
| `src/ui/charts.rs` | Gráficos de línea, histogramas y barras apiladas con painter de egui. |
| `src/ui/sequencing_dialog.rs` | Estado y modal de selección de FASTQ. |
| `src/ui/sequencing_results_page.rs` | Pestaña de resultados y secciones visuales. |

### 3.3 Archivos existentes que se tocan

| Archivo | Cambio |
|---|---|
| `Cargo.toml` | Dependencia directa `flate2` para gzip. |
| `src/analysis/mod.rs` | `pub mod sequencing;` |
| `src/formats/mod.rs` | `pub mod fastq;` |
| `src/ui/mod.rs` | Nuevos módulos de UI. |
| `src/ui/app.rs` | Campo `sequencing_dialog`, variante `Tab::SequencingResults`, inicialización y título. |
| `src/ui/app/layout.rs` | Render de la pestaña, firma de títulos, acción de apertura, cierre. |
| `src/ui/app/jobs.rs` | Inicio del job, manejo del resultado y callback del diálogo. |
| `src/ui/job.rs` | `SequencingJob`, `JobResult::Sequencing` y progreso opcional. |
| `src/ui/commands.rs` | Comando de menú `AnalyzeSequencing` y mapeo a `HomeAction`. |
| `src/ui/home.rs` | Nueva variante de `HomeAction`. |
| `src/ui/app/ui_tests.rs` | Snapshots del diálogo y de la página. |
| `src/ui/app/tests.rs` | Pruebas del job, flujo de pestaña y errores. |
| `src/ui/titlebar.rs` | `MenuState.job_active` para deshabilitar el comando mientras hay un trabajo. |

No se toca `src/session/` en el MVP: los informes no se guardan en `.grsx`.

### 3.4 API pública propuesta

```rust
// formats::fastq
pub struct FastqRecord {
    pub id: String,
    pub description: String,
    pub sequence: String,
    pub qualities: Vec<u8>, // Q Phred ya convertidos, 0..=93
}

pub struct FastqReader<R: BufRead> { /* ... */ }

impl<R: BufRead> FastqReader<R> {
    pub fn new(reader: R, encoding: QualityEncoding) -> Self;
    pub fn read_into(&mut self, record: &mut FastqRecord) -> Result<bool, FastqError>;
}
```

```rust
// analysis::sequencing
pub fn analyze_paths(
    paths: &[PathBuf],
    options: &SequencingOptions,
    cancel: &AtomicBool,
    progress: &mut dyn FnMut(SequencingProgress),
) -> Result<SequencingReport, SequencingError>;
```

La UI nunca recibe un `FastqRecord` ni recorre archivos.

---

## 4. Parser FASTQ

### 4.1 Gramática y validación

Implementar un lector de registros FASTQ con soporte para:

- cabecera `@id descripción`;
- líneas de secuencia posiblemente envueltas;
- línea `+` con o sin repetición de la cabecera;
- líneas de calidad posiblemente envueltas;
- `CRLF`, línea final sin salto y BOM inicial;
- archivos con varios registros y archivos vacíos.

Validaciones:

- la cabecera debe empezar por `@`;
- secuencia no vacía;
- solo letras ASCII, `.` y `-`; se normaliza a mayúsculas;
- la línea `+` debe existir;
- la calidad debe tener exactamente la misma longitud que la secuencia;
- cada byte de calidad debe estar en el rango ASCII permitido por la codificación elegida;
- los errores incluyen archivo, número de registro y línea cuando sea posible.

### 4.2 Calidad

- `QualityEncoding::Phred33` convierte `ASCII - 33`.
- `QualityEncoding::Phred64` convierte `ASCII - 64`.
- El rango resultante se valida como `0..=93`.
- El parser entrega Q ya convertidos; el núcleo no vuelve a conocer la codificación.
- La UI muestra Phred+33 por defecto y Phred+64 como opción avanzada.

### 4.3 Gzip y archivos

- Añadir `flate2` como dependencia directa.
- Detectar gzip por los bytes mágicos `1f 8b`, no solo por la extensión.
- Abrir con `BufReader` de al menos 1 MiB.
- Reutilizar los buffers de `FastqRecord` para evitar una asignación por lectura.
- Validar la extensión en el diálogo, pero el parser no debe depender del nombre.
- Aceptar rutas múltiples y conservar el resumen por archivo.

### 4.4 Cancelación y progreso

- Comprobar `AtomicBool` cada N lecturas o cada bloque de bytes.
- Reportar:
  - archivos completados / total;
  - bytes procesados / bytes totales;
  - lecturas procesadas;
  - fase actual (`Leyendo`, `Calculando`, `Finalizando`).
- Un `CountingReader` envolverá al lector para medir bytes reales, incluido gzip.
- El parser no conoce la UI; el callback de progreso lo conecta el job.

### 4.5 Límites

- No hay límite de tamaño total del archivo: se procesa en streaming.
- `MAX_TRACKED_CYCLES = 10_000` para las métricas por ciclo. Las lecturas más largas se procesan para totales globales, pero sus ciclos extra no se grafican y generan un warning.
- `MAX_FILES = 16` en el diálogo para evitar lotes accidentales enormes.
- Se usa `u64` para lecturas, bases y conteos.

---

## 5. Núcleo de análisis

### 5.1 Acumulador

Un único `SequencingAccumulator` actualiza todos los agregados en una pasada:

- contadores globales;
- suma de errores esperados;
- conteos de Q20/Q30;
- conteo de bases por tipo;
- métricas por ciclo;
- histogramas;
- resumen por archivo;
- warnings.

No se guarda el conjunto de lecturas. La memoria depende del número de ciclos y de los bins, no del número de lecturas.

### 5.2 Modelo del informe

```rust
pub struct SequencingReport {
    pub dataset_name: String,
    pub files: Vec<FileSummary>,
    pub totals: SequencingTotals,
    pub cycles: Vec<CycleMetrics>,
    pub quality_histogram: Histogram,
    pub length_histogram: Histogram,
    pub gc_histogram: Histogram,
    pub warnings: Vec<SequencingWarning>,
}

pub struct SequencingTotals {
    pub reads: u64,
    pub bases: u64,
    pub min_length: usize,
    pub max_length: usize,
    pub mean_length: f64,
    pub gc_fraction: f64,
    pub n_fraction: f64,
    pub q20_fraction: f64,
    pub q30_fraction: f64,
    pub mean_q: f32,
    pub mean_fidelity: f64,
    pub estimated_errors: f64,
}

pub struct CycleMetrics {
    pub cycle: usize, // 1-based
    pub reads: u64,
    pub a: u64,
    pub c: u64,
    pub g: u64,
    pub t: u64,
    pub n: u64,
    pub other: u64,
    pub mean_q: f32,
    pub fidelity: f32,
}

pub struct FileSummary {
    pub path: PathBuf,
    pub reads: u64,
    pub bases: u64,
    pub mean_length: f64,
    pub gc_fraction: f64,
    pub q30_fraction: f64,
}
```

Los histogramas se construyen al finalizar, a partir de contadores fijos:

- calidad: bins de 1 unidad para Q `0..=93`;
- GC: bins de 1 punto porcentual para `0..=100`;
- longitud: bins de 1 pb hasta 1.000, bins de 10 pb por encima y un bin de overflow; el resumen exacto de mínimo/máximo/media se mantiene aparte.

### 5.3 Progreso y errores

- `SequencingError` distingue:
  - error de E/S;
  - FASTQ inválido con archivo/registro/línea;
  - archivo vacío o sin lecturas;
  - codificación de calidad no válida;
  - límite de ciclos excedido (warning, no error).
- Un archivo inválido aborta el análisis y devuelve un error con contexto; no se muestra un informe parcial silencioso.
- Si el usuario cancela, se devuelve `Cancelled` y no se abre pestaña.

### 5.4 Exportación

Funciones puras en `analysis/sequencing/export.rs`:

- `to_markdown(&SequencingReport) -> String` con resumen, tabla por archivo y warnings;
- `cycles_to_csv(&SequencingReport) -> String` con una fila por ciclo y columnas de métricas/composición.

La UI solo abre el diálogo de guardado y llama a `export::write_atomically`.

---

## 6. UI

### 6.1 Diálogo de importación

`SequencingDialogState`:

```rust
pub struct SequencingDialogState {
    pub open: bool,
    pub paths: Vec<PathBuf>,
    pub quality_encoding: QualityEncoding,
    pub error: Option<String>,
}
```

Contenido:

- título “Analizar secuenciación”;
- botón “Añadir FASTQ…” con `rfd::FileDialog::pick_files`;
- filtros `fastq`, `fq`, `gz`;
- lista de archivos seleccionados con tamaño, nombre y botón de eliminar;
- selector “Codificación de calidad: Phred+33 / Phred+64”;
- aviso de que se analizarán en segundo plano;
- acción primaria “Analizar” deshabilitada si no hay archivos o hay un job en curso;
- “Cancelar”.

El diálogo no analiza en el hilo de UI. Devuelve un `SequencingRequest` al app.

### 6.2 Página de resultados

Estructura:

1. Cabecera: “Análisis de secuenciación”, nombre del dataset y archivos, botón Cerrar.
2. Fila de tarjetas:
   - Lecturas
   - Bases
   - Longitud media
   - GC
   - Q30
   - Fidelidad media
3. Sección “Calidad por posición”:
   - gráfico de fidelidad (%) por ciclo;
   - gráfico de Q medio por ciclo con líneas de referencia Q20/Q30.
4. Sección “Composición de bases”:
   - barras apiladas A/C/G/T/N por ciclo.
5. Sección “Distribuciones”:
   - histograma de longitudes;
   - histograma de calidad con colores por umbral Q20/Q30;
   - histograma de GC.
6. Sección “Archivos”: tabla con archivo, lecturas, bases, longitud media, GC y Q30.
7. Warnings visibles, si existen.
8. Acciones “Exportar informe…” y “Exportar CSV…”.

La página usa scroll vertical y adapta las secciones a una o dos columnas según el ancho. No usa scroll horizontal para el informe completo. Las gráficas tienen una altura fija y conservan sus datos ya calculados.

### 6.3 Módulo de gráficos

`ui/charts.rs` ofrecerá solo lo necesario:

- `line_chart`: una o varias series, rango Y, etiquetas de ejes, líneas de referencia y tooltip;
- `bar_chart`: bins con etiqueta y valor;
- `stacked_bar_chart`: series por ciclo, leyenda y tooltip;
- utilidades de escala, ticks legibles y downsampling para no dibujar más puntos que píxeles.

Decisiones:

- No se añade `egui_plot`; se usa el painter de egui por coherencia con el gel y el resto de vistas.
- Los colores salen de `Palette`; en oscuro se usan variantes legibles.
- Los gráficos conservan un resumen textual accesible o una tabla mínima para que la información no dependa solo del color.
- La lógica de escalas y ticks se prueba sin UI.

### 6.4 Estado de la pestaña

`SequencingResultsState` contiene el `SequencingReport` ya calculado, el estado de exportación y el error de exportación. No contiene lecturas, buffers ni lógica de parser.

---

## 7. Integración en la aplicación

### 7.1 Comando y menú

- Añadir `Command::AnalyzeSequencing`.
- Etiqueta: “Analizar secuenciación (FASTQ)…”.
- Ubicación: menú **Análisis**, después de “Alinear secuencias…”.
- Sin atajo en el MVP.
- `enabled` solo si `MenuState.job_active == false`; para ello se añade `job_active` a `MenuState` y se rellena desde `background_job.is_some()`.
- Acción: `HomeAction::OpenSequencingDialog`.
- El frame llama a `self.sequencing_dialog(&ctx)` junto a `alignment_dialog` y `assembly_dialog`.

### 7.2 Flujo de usuario

```text
Análisis → Analizar secuenciación (FASTQ)…
        ↓
Diálogo: añadir archivos + codificación
        ↓
Job en segundo plano (streaming, progreso, cancelar)
        ↓
Tab::SequencingResults con el informe
```

### 7.3 Job

Añadir a `src/ui/job.rs`:

- `SequencingJob { paths, options, progress }`;
- `JobRequest::Sequencing`;
- `JobResult::Sequencing(Result<SequencingReport, String>)`;
- `JobProgress` opcional con bytes, lecturas y fase.

`BackgroundJob::start_with_progress` se usa solo para este job; los jobs existentes mantienen `start`. La tarjeta de trabajo muestra una barra de progreso cuando el `JobProgress` está disponible y conserva Cancelar/tiempo.

`handle_job_result`:

- éxito: crear `Tab::SequencingResults`, activar la pestaña, limpiar error y mostrar aviso;
- error: mostrar el error con el nombre de archivo/registro;
- cancelado: aviso y sin pestaña.

### 7.4 Pestaña

- `Tab::SequencingResults(SequencingResultsState)`.
- Título: `Secuenciación: {dataset_name}`.
- Firma de títulos: hash del nombre del dataset; no se recalculan todos los títulos por frame.
- `Tab::title` no accede a archivos ni al parser.
- Cerrar elimina la pestaña; no afecta a documentos ni a la sesión.

### 7.5 Persistencia

No se guarda el informe en `.grsx` en el MVP. El informe se puede exportar a Markdown/CSV. Si más adelante se quiere persistir, se añadirá una entrada de sesión específica, no se mezclará con `Sequence`.

---

## 8. Pruebas y verificación

### 8.1 Parser

- FASTQ de 4 líneas válido.
- Secuencia y calidad multilínea.
- CRLF, BOM y última línea sin salto.
- Varios registros.
- Cabecera con y sin descripción.
- `+` sin repetición de cabecera.
- Error de cabecera, `+` ausente, calidad de longitud incorrecta y calidad fuera de rango.
- Archivo vacío.
- Gzip real y gzip corrupto.
- Cancelación antes y durante la lectura.

### 8.2 Métricas

- Un conjunto pequeño de lecturas con Q conocidos y resultados exactos de:
  - Q20/Q30;
  - fidelidad y Q medio;
  - errores esperados;
  - GC/N;
  - métricas por ciclo y denominadores con longitudes distintas;
  - histogramas.
- Comparación entre un archivo y el agregado de dos archivos.
- Lectura más larga que `MAX_TRACKED_CYCLES` genera warning sin corromper los totales.
- Cálculo de la mediana de longitud desde el histograma.

### 8.3 UI y app

- Snapshot del diálogo vacío y con archivos, en claro y compacto.
- Snapshot de la página de resultados en claro y oscuro a 1280×720.
- Snapshot compacto de la página para comprobar el apilado de tarjetas.
- Test de que el comando abre el diálogo.
- Test del job con un FASTQ temporal: empieza, completa y abre pestaña.
- Test de error: archivo inválido muestra error y no abre pestaña.
- Test de cancelación: no abre pestaña.
- Test de cierre de pestaña.
- Test de que el informe y la UI no se persisten en sesión.

### 8.4 Verificación final

```bash
cargo fmt --all --check
cargo test --quiet
cargo clippy --all-targets -- -D warnings
git diff --check
```

Los snapshots se regenerarán solo para las vistas nuevas; no se actualizarán snapshots ajenos.

---

## 9. Fases de implementación

| Fase | Entrega | Criterio de salida |
|---|---|---|
| 1 | Parser FASTQ + gzip + errores + tests | Se leen archivos de prueba en streaming y los errores indican registro/línea. |
| 2 | Acumulador, métricas, histogramas e informe | Un FASTQ de prueba produce un informe verificable con métricas correctas. |
| 3 | `ui/charts` y pruebas de escala/downsampling | Se dibujan curvas e histogramas con datos sintéticos y ambos temas. |
| 4 | Diálogo + comando + job + pestaña | El flujo completo abre una pestaña con un informe desde la UI. |
| 5 | Página de resultados + exportación + snapshots | Informe legible, responsive y exportable; snapshots revisados. |
| 6 | Endurecimiento | Cancelación, errores, archivos grandes, gzip corrupto, clippy y suite completa. |

La implementación empezará por las fases 1–2, que son independientes de la UI y permiten validar el núcleo antes de dibujar nada.

---

## 10. Criterios de aceptación del MVP

- [ ] Se puede abrir el analizador desde **Análisis**.
- [ ] Se pueden seleccionar varios FASTQ y quitar entradas antes de analizar.
- [ ] El análisis no bloquea la UI y muestra progreso y cancelación.
- [ ] Un FASTQ inválido devuelve un error con archivo, registro y línea.
- [ ] Un archivo gzip se analiza sin descomprimirlo completo en disco.
- [ ] La pestaña muestra resumen, fidelidad, Q medio, composición, longitudes, calidad y GC.
- [ ] Las métricas por ciclo usan el denominador correcto para lecturas de distinta longitud.
- [ ] Q20/Q30, GC y fidelidad están definidos y probados con valores conocidos.
- [ ] El informe se puede exportar a Markdown y las métricas por ciclo a CSV.
- [ ] La vista funciona en claro/oscuro y en ventana compacta.
- [ ] No se guardan lecturas completas ni resultados derivados en la sesión.
- [ ] `cargo test`, `cargo clippy --all-targets -- -D warnings` y `cargo fmt --all --check` pasan.

---

## 11. Riesgos y mitigaciones

| Riesgo | Mitigación |
|---|---|
| FASTQ enormes o gzip muy comprimidos | Streaming, buffers reutilizados, contadores `u64` y cancelación periódica. |
| Lecturas muy largas (Nanopore) | Límite de ciclos monitorizados y warning; totales globales siguen siendo correctos. |
| Codificación Phred incorrecta | Selector explícito y errores de rango; no se auto-detecta silenciosamente. |
| Gráficas lentas con muchas columnas | Downsampling a píxeles y datos ya agregados; sin cálculos en el painter. |
| Un solo job global | El comando se deshabilita mientras hay un trabajo; se reutiliza la tarjeta de progreso existente. |
| Informe perdido al cerrar pestaña | Exportación Markdown/CSV; persistencia en sesión queda como extensión. |
| UI y análisis acoplados | Contrato `SequencingReport`; la UI no importa `FastqReader` ni acumuladores. |

---

## 12. Extensiones posteriores

1. **Inspección de lecturas**: muestra acotada de lecturas con ID, longitud, Q medio y curva de calidad individual; selección y filtros.
2. **Trimming y adaptadores**: detección de adaptadores, recorte por calidad y métricas antes/después.
3. **Paired-end**: R1/R2 emparejados, longitud del inserto y calidad combinada.
4. **Sanger/AB1**: parser `.ab1`, cromatograma, calidad por base y alineamiento contra referencia; reutiliza `ui/charts` y el contenedor de resultados.
5. **Alineamiento a referencia**: índice, cobertura, mismatches y variantes; probablemente en un módulo `analysis/variants` separado.
6. **Persistencia y comparación**: guardar informes derivados y comparar ejecuciones.
7. **Exportación HTML/PDF**: reutilizar el informe Markdown como fuente.

---

## 13. Orden recomendado para la primera sesión de implementación

1. Crear `formats/fastq.rs` y sus tests, sin tocar la UI.
2. Crear `analysis/sequencing/` con tipos de informe, calidad e histogramas.
3. Analizar un fixture y fijar los valores esperados en tests.
4. Solo entonces conectar el job y el diálogo.
5. Terminar con la página, los gráficos y los snapshots.

Este orden permite revisar la parte científica y de rendimiento antes de invertir en la presentación.
