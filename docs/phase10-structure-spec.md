# Spec de la fase 10: estructura secundaria de ssDNA / ssRNA

Plan de Opus (2026-12-18). Tareas T70-T77, en secuencia. Cada tarea termina con `nice cargo test -j2 -- --test-threads=2` en verde, salvo los 9 snapshots wgpu que ya fallan. Builds siempre con `-j2`. `rustfmt --edition 2024 <archivo>` solo en los archivos tocados. Todo texto visible con `tr!`/`trf!`. Ningún snapshot nuevo ni regenerado. Sin dependencias nuevas. `.grsx` sin cambios: el resultado es derivado y nunca se guarda.

## Decisiones

- **Un solo modelo de energía, el mismo que `analysis/oligo.rs::hairpin`.** Es la única forma de que el test de acuerdo tenga sentido:
  - apilamientos de `tm::nn` (SantaLucia 1998, unificados; solo ADN, solo pares Watson-Crick, sin G·U);
  - bucle de horquilla de `oligo::loop_dg` (l.125), que pasa a `pub(crate)` (SantaLucia y Hicks 2004 vía Primer3; Jacobson-Stockmayer por encima de 10 nt);
  - bucle mínimo de 3;
  - **sin** desapareamiento terminal, **sin** penalización AT terminal y **sin** extremos colgantes. Sin ningún término extra al cerrar la horquilla.
  - Si se añade cualquier término, `GGGGAAAACCCC` deja de dar −1.98.
- **Parámetros nuevos (bulges, bucles internos, multibucle) en `fold.rs`, con la fuente citada junto a cada tabla.**
  - Tablas de bulge y de bucle interno: SantaLucia y Hicks 2004, *Annu. Rev. Biophys. Biomol. Struct.* 33:415-440, tabla de iniciación de bucles a 1 M NaCl.
  - Valores candidatos (proceden de mi memoria; **VERIFICAR contra el artículo antes de fusionar**):
    - bulge n=1..10: 4.0, 2.9, 3.1, 3.2, 3.3, 3.5, 3.7, 3.9, 4.1, 4.3;
    - interno n=3..10: 3.2, 3.6, 4.0, 4.4, 4.6, 4.8, 4.9, 4.9.
    - Por encima de la tabla se extrapola con la fórmula de `loop_dg`.
    - Bucle interno 1×1 (n=2): no está en esa tabla (el artículo usa tablas de desapareamientos). Se usa el valor de n=3 con un `shortcut:`.
  - Bulge de 1: iniciación + apilamiento a través del bulge, `nn(s[i], s[k])`. Bulge >1 e interno: solo iniciación, sin asimetría ni desapareamientos terminales (`shortcut:`).
  - Multibucle lineal `a + b·ramas + c·desapareadas` con a=3.4, b=0.4, c=0.0 kcal/mol. Son **valores de trabajo sin fuente verificada** y así se etiquetan en el código y en la UI.
- **Temperatura sí, sal no.**
  - Apilamientos: ΔG(T) = ΔH − T·ΔS. Bucles: ΔH = 0, luego ΔG(T) = ΔG37·T/310.15. A 37 °C coincide exactamente con oligo.rs.
  - Sal fijada a 1 M Na⁺, como el `shortcut:` de oligo.rs l.5. La caja de sal del plan queda recortada.
- **Unidades:** `i32` en 0.01 kcal/mol, tabla calculada una vez por temperatura, almacenamiento triangular. A 3000 nt son 4.5 M celdas × 2 matrices × 4 B ≈ 36 MB.
- **Límites:**
  - `MAX_FOLD_LEN = 3000` (el de SnapGene). El rechazo nombra el límite, como el patrón `MAX_DP_CELLS` de `job.rs` l.308-320.
  - Bucle interno máximo 30.
  - Alternativas solo hasta `ALT_LEN_LIMIT = 1000` nt (se ajusta en T73 tras medir).
- **Alternativas, no subóptimos completos.** Método de exclusión de hélices:
  - se pliega la MFE, se parte en hélices (pares apilados consecutivos) y se repliega prohibiendo los pares de cada hélice;
  - se eliminan duplicados por conjunto de pares, se ordena por ΔG y se toman como máximo `MAX_STRUCTURES = 10` (MFE incluida) dentro de `DELTA_WINDOW = 5.0` kcal/mol;
  - la UI las llama "estructuras alternativas" y avisa de que no es un conjunto exhaustivo.
  - Coste: ≈ (1 + nº de hélices) pliegues; por eso existe `ALT_LEN_LIMIT`.
- **ARN:** modelo reducido (Turner 2004, NNDB; ver `docs/phase10-rna-spec.md` y `docs/phase10-rna-params.md`), solo a 37 °C (`FoldError::RnaOnlyAt37`). No se pliega ARN con parámetros de ADN.
- **ssDNA:** el modelo no tiene hebra sencilla (`SeqKind` es Dna/Rna/Protein y `Sequence` no tiene campos top/bottom). Un documento de ADN se pliega "como hebra sencilla" por comando: se pliega la selección si existe y si no la secuencia entera, siempre con el límite de 3000 nt.
- **Pestaña `Structure` condicionada**, como History: no entra en `DocTab::SELECTOR` siempre. Se muestra si `current == Structure` o si el documento tiene un resultado de plegado, así ningún snapshot de documento cambia la tira de pestañas. Se entra con el comando View → "Secondary structure".
- **Fuera de alcance:** pseudonudos, función de partición y probabilidades de par, híbridos ADN:ARN, pares G·U (solo en ADN; el ARN sí los admite), corrección de sal, paridad con ViennaRNA/mfold, diagrama poligonal, persistencia.

## Tipos y firmas

### `src/analysis/fold.rs` (nuevo)
```rust
pub const MAX_FOLD_LEN: usize = 3000;
pub const ALT_LEN_LIMIT: usize = 1000;
pub const MAX_STRUCTURES: usize = 10;
pub const DELTA_WINDOW: f64 = 5.0;          // kcal/mol
const MAX_INTERNAL: usize = 30;
const MIN_HAIRPIN: usize = 3;

pub struct Folded { pub dg: f64 /* kcal/mol */, pub pairs: Vec<(usize, usize)> /* i<j, base 0 en la entrada */ }
pub enum FoldError { TooLong { len: usize }, NotNucleotide, RnaUnsupported, Cancelled }
impl FoldError { pub fn message(&self) -> String /* tr!, cita MAX_FOLD_LEN */ }

/// Bases fuera de ACGT (tras U->T) no se aparean. Devuelve la MFE primero.
pub fn fold(bases: &str, kind: SeqKind, temp_c: f64, cancel: &AtomicBool,
            progress: &AtomicU32) -> Result<Vec<Folded>, FoldError>;
pub fn dot_bracket(len: usize, pairs: &[(usize, usize)]) -> String;
fn mfe(s: &[u8], p: &Params, forbid: &PairMask, cancel: &AtomicBool, progress: &AtomicU32) -> Option<Folded>; // None = cancelado
```
- `Params`: struct privado con `stack[4][4]`, `hairpin`, `bulge`, `internal`, `ml_a/b/c` en i32, construido por `Params::dna(temp_c)`.
- `PairMask`: bitset n×n de pares prohibidos (n=3000 → 1.1 MB).
- Recursiones Zuker estándar:
  - `V(i,j)`: horquilla, apilamiento, bulge o interno (≤30), multibucle;
  - `WM(i,j)`;
  - exterior `W(j) = min(W(j−1), min_i W(i−1)+V(i,j))` sin penalizaciones.
- `cancel` y `progress` se consultan una vez por fila `i`.

### `src/analysis/oligo.rs`
`fn loop_dg` → `pub(crate) fn loop_dg`. Nada más cambia.

### `src/ui/job.rs`
- `pub(crate) struct FoldJob { doc: DocId, revision: u64, bases: String, kind: SeqKind, temp_c: f64, offset: usize }`
- `JobRequest::Fold(FoldJob)`, etiqueta `trf!("Folding “{}”…","Plegando «{}»…")`.
- `JobResult::Fold { doc, revision, offset, result: Result<Vec<Folded>, String> }`.
- `run_fold` sigue el patrón de `run_pairwise` (l.308): el rechazo usa `FoldError::message`, y `Cancelled` se convierte en `JobResult::Cancelled`.

### `src/ui/structure_page.rs` (nuevo)
```rust
pub(crate) struct StructureState {
    pub temp_c: f64,            // 37.0
    pub request: bool,          // lo consume start_pending_fold
    pub running: bool,
    pub result: Option<StructureResult>,
    pub selected: usize,
    pub message: Option<String>,
}
pub(crate) struct StructureResult { pub revision: u64, pub offset: usize, pub len: usize, pub structures: Vec<Folded> }
pub(crate) fn show(ui: &mut egui::Ui, sequence: &Sequence, view: &mut SeqViewState, revision: u64);
fn arc_diagram(ui: &mut egui::Ui, len: usize, offset: usize, pairs: &[(usize, usize)]); // semicírculos con Shape::line
```
Contenido de la página, de arriba abajo:
1. DragValue de temperatura (10-90 °C) y botón "Fold / Plegar".
2. Etiqueta fija, visible y no en tooltip: `tr!("Estimate: nearest-neighbour model (SantaLucia 1998; SantaLucia & Hicks 2004), DNA only, 1 M Na⁺, no pseudoknots. Alternatives are not an exhaustive suboptimal set.", "Estimación: modelo de vecino más próximo (SantaLucia 1998; SantaLucia y Hicks 2004), solo ADN, Na⁺ 1 M, sin pseudonudos. Las alternativas no son un conjunto exhaustivo de subóptimos.")`
3. Lista con ΔG de cada estructura (radio).
4. Diagrama de arcos y dot-bracket con botón de copiar.
5. Si `result.revision != history.version`, aviso de "documento cambió" y botón para replegar.

### `src/ui/seqview.rs`
- `SeqViewState.structure: StructureState` (fuera de `workspace()`/`apply_workspace()`); se inicializa cerca de l.1132.
- En el `match view.tab` (l.1504): `DocTab::Structure => structure_page::show(...)`.
- Llamada `view_tabs(ui, &mut document.view.tab, with_history, with_structure)` (l.1441), con `with_structure = document.view.structure.result.is_some()`.

### `src/ui/doc_tabs.rs`
- `DocTab::Structure`, etiqueta `tr!("Structure","Estructura")`.
- `SELECTOR` pasa a 7 elementos.
- `view_tabs` gana `with_structure: bool` y oculta Structure igual que History (l.55).

### `src/ui/commands.rs`
- `ShowStructure` en `VIEW_MENU` tras `ShowPrimers`.
- `enabled`: `has_doc && nucleotide`.
- `selected`: `tab == Some(Structure)`.
- `action`: `HomeAction::SetDocTab(DocTab::Structure)`.

### `src/ui/app/jobs.rs`
- `start_pending_fold(tab_index)` copia `start_pending_common_scan` (l.601-665): salir si ya hay `background_job`; `take` de `view.structure.request`; selección o secuencia entera vía `span_residues`; `revision = history.version`.
- Se llama en `layout.rs` l.531 junto a los otros dos.
- `handle_job_result` (l.752): si la revisión difiere, solo se pone el mensaje; si coincide, se guarda el resultado. `running = false` en todos los casos, también en `Failed` y `Cancelled` para el documento afectado.

## Tareas (en secuencia, una sesión de Sonnet cada una)

- **T70 Parámetros.** `fold.rs` con `Params::dna(temp_c)`, citas en comentarios y `loop_dg` a `pub(crate)`. Tests:
  - `stack_matches_tm_nn_at_37c` (los 10 apilamientos = `dg(nn(..))` redondeado a 0.01);
  - `hairpin_table_is_oligo_loop_dg`;
  - `loops_scale_with_temperature_and_stacks_use_dh_ds`;
  - `bulge_and_internal_extrapolate_above_the_table`.
- **T71 MFE + traceback + dot-bracket.** Tests:
  - `gggg_aaaa_cccc_matches_oligo_hairpin` (|Δ| ≤ 0.1 frente a `oligo::hairpin`, −1.98; pares (0,11)..(3,8));
  - `cccc_tttttt_gggg_matches_oligo_hairpin` (−1.48);
  - `no_complementary_pair_folds_open_at_zero` (`AAAAAAAAAA`);
  - `positive_hairpin_is_left_open` (`ACGTACGTAC`: hairpin da +2.05 y fold debe dar 0 sin pares);
  - `fold_is_never_worse_than_the_oligo_hairpin` (200 secuencias deterministas de 12-24 nt con el SplitMix64 de `codon_usage.rs`; `mfe <= min(hairpin.dg, 0) + 0.01`);
  - `dot_bracket_round_trips_pairs`;
  - `ambiguous_bases_do_not_pair`.
  - Los tests unitarios no pasan de 100 nt: el crate se compila con opt-level 0.
- **T72 Límites y cancelación.** Tests: `fold_is_refused_above_3000_nt_with_a_named_limit`, `protein_is_refused`, `rna_is_refused_until_parameters_exist`, `cancel_returns_cancelled`.
- **T73 Alternativas por exclusión de hélices.** Tests:
  - `alternatives_are_distinct_and_sorted`;
  - `alternatives_stay_within_the_window_and_cap`;
  - `mfe_is_first`;
  - `no_alternatives_above_the_length_limit`;
  - `#[ignore] fold_3000_nt_timing` (`nice cargo test --release -j2 fold_3000 -- --ignored --nocapture`). Debe imprimir el tiempo de MFE y de las alternativas a 1000 nt. Si las alternativas a 1000 nt tardan más de 5 s, bajar `ALT_LEN_LIMIT` y anotarlo.
- **T74 Trabajo en segundo plano.** `FoldJob`, `run_fold`, `start_pending_fold`, manejo del resultado. Tests (en `ui/app/tests.rs`, sin wgpu):
  - `fold_job_folds_the_selection_with_its_offset`;
  - `stale_fold_result_is_discarded_after_an_edit`;
  - `fold_waits_while_another_job_runs`;
  - `fold_job_reports_the_length_limit`.
- **T75 Pestaña y comando.** `structure_page.rs`, `DocTab::Structure`, `ShowStructure`. Tests:
  - `structure_tab_is_hidden_until_used` (documento de ADN: la tira no cambia);
  - `structure_page_labels_the_estimate` (Harness EN/ES, sin snapshot);
  - `show_structure_needs_a_nucleotide_document`;
  - `menus_are_grouped_by_task_without_duplicate_actions` sigue en verde.
  - No puede moverse ningún snapshot; si alguno se mueve, parar e informar.
- **T76 ARN (hecha, modelo reducido).** Plan y tareas T76a-T76f en `docs/phase10-rna-spec.md`; parámetros de NNDB en `docs/phase10-rna-params.md`. `RnaUnsupported` retirado; `RnaOnlyAt37` añadido. Los parámetros a = 9.25 y c = -0.63 por hélice del multibucle de ARN están VERIFICADOS con la tabla de NNDB (2026-12-19); se omiten el término de asimetría media y el strain; los bucles internos 1x1 y 1x2 usan el valor genérico; sin mismatches terminales ni bucles especiales. Medición (release): ARN de 600 nt con alternativas, 13.4 s (ADN: 4.2 s); el límite pasa a ser por especie (`alt_len_limit`): 600 ADN, 400 ARN (estimado por escala cúbica, ≈4 s, sin medir).
- **T77 Docs.** Fase 10 hecha en `docs/snapgene-parity-plan.md` (forma reducida si T76 no se hizo) y fila de la matriz de paridad. En CLAUDE.md: specs `phase{1..10}` y "Siguiente".

## Riesgos
- Es la fase donde más fácil es una termodinámica materialmente errónea. Todo número va etiquetado como estimación con la fuente a la vista, y las tablas de bulge e interno de ADN están verificadas con SantaLucia & Hicks 2004 (Tabla 4; asimetría 0.3·|A−B|, Ec. 12); el multibucle de ADN sigue SIN verificar (el artículo: "Multiloops remain the least verified parameters in our model for DNA").
- El test de acuerdo solo vale mientras fold y hairpin compartan funciones. Si alguien añade términos terminales a uno, el invariante de T71 debe romperse.
- O(n³) en el multibucle: 3000 nt en debug es inviable, de ahí los tests cortos y la medición en `--release`.
- La pestaña condicionada no puede quedar en un estado inalcanzable: tras plegar debe verse y mantenerse mientras exista resultado.

## No verificado por el planificador
- Multibucle de ADN (valores provisionales; los de bulge e interno ya están verificados).
- Coste real de `fold` a 1000 y 3000 nt.
- Que `HomeAction::SetDocTab` acepte una pestaña oculta sin efectos laterales.
- Que no haya otros `match` exhaustivos sobre `DocTab` (grep encontró solo `seqview.rs` l.1504 y `label`).
- Condiciones de uso de la NNDB.

## Verificación manual
1. Documento de ADN, seleccionar 30 nt de un oligo con horquilla, View → Secondary structure, Plegar: el arco coincide con el tallo y el ΔG es el de la pestaña de primers.
2. Plasmido de 5 kb sin selección: rechazo con el límite de 3000 nt nombrado.
3. Cambiar la temperatura a 60 °C: el ΔG sube (menos estable).
4. Editar el documento con el resultado abierto: aviso de "documento cambió".
5. Documento de ARN: se pliega con las etiquetas de modelo reducido y de multibucle no verificado, y la temperatura queda desactivada (37 °C).
6. Cancelar un plegado de 3000 nt desde la tarjeta de trabajo.
7. Repetir 1-4 en español.
