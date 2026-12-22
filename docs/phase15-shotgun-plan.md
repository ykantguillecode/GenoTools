# Fase 15: secuenciación shotgun (plan secuencial)

Verificado contra `src/` el 2026-12-22. Lo marcado **[medido]** sale de un prototipo en Python sobre `muestras/`. Los tiempos y la RAM de la versión Rust están **medidos** en la tarea 8 (release, esta máquina).

## Qué hay ya
- `analyze_paired_paths` lee en streaming, hace el QC y calcula un consenso de **amplicón**. Con datos shotgun ese consenso no vale, y cada pareja FASTQ genera un `PairFailed`.
- No existe `CancellationToken`: los jobs usan `&AtomicBool`. `run_sequencing` recibe el progreso y lo ignora.
- El `.grsx` no guarda pestañas de secuenciación: esta fase **no cambia el formato**. Los contigs y consensos se guardan como documentos normales.
- Se reutiliza: `mott_trim`, `contig::{kmers, build_index}` (16-meros), `align_pairwise_cancellable` con `sequencing::CONFIG`, `adopt_product`, `select_reference_base` y `charts`.
- `muestras/` está en `.gitignore`: todo test que la use va con `#[ignore]`.

## Qué entra
1. Modo **Shotgun** en el diálogo actual, solo FASTQ o FASTQ.gz, simple o pareado.
2. QC existente más filtrado y recorte.
3. Mapeo a un documento de ADN abierto (lineal o circular): cobertura, huecos, variantes y consenso como documento.
4. Ensamblado de novo (de Bruijn, k = 31) para lecturas de error bajo: N50, contigs a documento y detección de contig circular.

## Qué queda fuera (cada punto con su comentario `shortcut:` en el código o el aviso indicado)
- mapper.rs: `shortcut: las parejas se mapean por separado, sin tamaño de inserto ni scaffolding; mejorar si se piden reordenamientos`
- mapper.rs: `shortcut: indels de hasta ~200 pb; los mayores se ven como hueco o lecturas recortadas; mejorar con lecturas partidas`
- mapper.rs: `shortcut: referencia de hasta 6 Mb (~300 MB); mejorar con pileup por ventanas`
- variants.rs: `shortcut: umbrales fijos, sin genotipo ni valor p; mejorar con un modelo de error si se buscan minoritarias`
- variants.rs: `shortcut: no se marcan duplicados de PCR ni se corrige el solape de la pareja`
- reads.rs: `shortcut: no se buscan adaptadores; el mapeo recorta los extremos, pero pueden entrar en el ensamblado`
- debruijn.rs: `shortcut: un solo k = 31; repeticiones de más de 30 pb parten el contig; mejorar con varios k`
- debruijn.rs: `shortcut: máximo 14 M de k-meros distintos (~430 MB); mejorar con conteo por particiones`
Tampoco entran BAM/SAM/VCF, metagenómica, RNA-seq, anotación de contigs ni ensamblado de nanopore ruidoso (se rechaza con un mensaje que recomienda Flye o Canu).

## Decisiones con datos
- **Mott solo en lecturas cortas.** Con límite 0,05 conserva el 98 % de las bases de Illumina R2, pero solo el 16 % de DRR155250 (nanopore) [medido]. En lecturas largas se filtra la lectura entera por Q media.
- **Ensamblado viable.** Con las 10 000 lecturas de Ébola (Mott, longitud ≥ 35, k = 31, umbral en el valle = 8, puntas y burbujas) sale 1 contig de 18 725 pb [medido]. Con umbral fijo 3 y limpieza más floja salían 14 contigs: el valle y la limpieza de puntas son obligatorios.
- **Mapeo coherente.** Al mapear esas lecturas sobre su contig: 9845 de 9945 mapeadas, profundidad mediana 49, 5 % de bases recortadas y 0 variantes incluso al 5 % [medido].
- **DRR270762 no sirve como caso positivo contra pBR322**: 854 de 985 lecturas anclan, pero todas en unas 56 pb [medido]. Es el caso negativo: "la referencia probablemente no corresponde".
- No hay genoma de Ébola en `muestras/`: el contig no está validado contra una referencia externa.

## Tipos (`report.rs`; todo con `Clone, Debug, Serialize, Deserialize`)
```rust
#[derive(Copy, Default, PartialEq, Eq)]
pub enum LibraryKind { #[default] Amplicon, Shotgun }
// SequencingOptions: #[serde(default)] pub library: LibraryKind, #[serde(default)] pub assemble: bool
// SequencingReport:  #[serde(default)] pub shotgun: Option<ShotgunReport>
// SequencingWarning: Shotgun { message: String }

#[derive(Copy, PartialEq, Eq)]
pub enum ReadTech { Short, Long }

pub struct FilterStats { pub reads_in: u64, pub reads_kept: u64, pub bases_in: u64, pub bases_kept: u64 }

pub struct ShotgunReport {
    pub tech: ReadTech,
    pub filter: FilterStats,
    pub mapping: Option<MappingReport>,
    pub assembly: Option<AssemblyReport>,
}

pub struct MappingReport {
    pub reference_name: String,
    pub reference_len: usize,
    pub circular: bool,
    pub mapped: u64,
    pub ambiguous: u64,          // incluidas en `mapped`
    pub mean_depth: f64,
    pub breadth: f64,            // fracción con profundidad >= 1
    pub callable: f64,           // fracción con profundidad >= MIN_DEPTH
    pub bin: usize,              // pb por punto del gráfico
    pub depth_mean: Vec<f32>,    // <= 2000 puntos
    pub depth_min: Vec<f32>,
    pub low: Vec<LowRegion>,     // completa: enmascara el consenso
    pub variants: Vec<Variant>,  // <= MAX_VARIANTS = 5000
    pub variants_truncated: bool,
}
pub struct LowRegion { pub start: usize, pub end: usize, pub empty: bool } // semiabierta, 0-based
pub struct Variant {
    pub pos: usize,              // 0-based; en inserción, base que sigue al punto
    pub reference: String,       // "" = inserción
    pub alt: String,             // "" = deleción
    pub depth: u32,
    pub forward: u32, pub reverse: u32,  // lecturas con alt por hebra
    pub frequency: f32,
    pub strand_bias: bool,
    pub homopolymer: bool,
}

pub struct AssemblyReport {
    pub k: usize, pub min_count: u32,
    pub contigs: Vec<AssembledContig>,   // orden: longitud desc., secuencia; <= 200
    pub contig_count: usize, pub total_len: usize, pub n50: usize,
}
pub struct AssembledContig { pub sequence: String, pub depth: f32, pub circular: bool }
```
Hay cuatro literales `SequencingReport { … }` a los que añadir `shotgun: None`: `accumulator.rs` y los tests de `export.rs`, `sequencing_results_page.rs` y `ui_tests.rs`.

## Reglas para todas las tareas
- Textos con `tr!`/`trf!`/`trn!`. Sin dependencias ni snapshots nuevos. Resultado determinista: nunca depender del orden de un `HashMap`.
- Tras cada tarea: `nice cargo check --tests -j2`, `nice cargo test -j2 -- --test-threads=2 --skip ui::app::ui_tests`, `nice cargo clippy -j2 --all-targets -- -D warnings` y `rustfmt --edition 2024` solo en lo tocado. Sin commits.
- Las tareas 2 y 6 crean módulos aún sin uso: llevan `#![cfg_attr(not(test), allow(dead_code))]`, que la tarea siguiente **borra**.
- En tests, secuencias de hasta 5 kb y pocas lecturas: el crate propio va sin optimizar en dev.
- Módulo nuevo: `src/analysis/sequencing/shotgun/{mod,reads,mapper,variants,debruijn}.rs`.

---

## 1. (S) Modo Shotgun de punta a punta, solo QC y filtrado
**Archivos:** `report.rs`, `accumulator.rs`, `export.rs`, `shotgun/{mod,reads}.rs`, `job.rs`, `sequencing_dialog.rs`, `sequencing_results_page.rs`.
```rust
// reads.rs
pub(super) const MIN_SHORT_LEN: usize = 35;
pub(super) const MIN_LONG_LEN: usize = 100;
pub(super) const MIN_LONG_Q: f64 = 7.0;
pub(super) fn detect_tech(t: &SequencingTotals) -> ReadTech; // Long si max_length > 1000 || mean_fidelity < 0.97
pub(super) fn usable(quality: &[u8], tech: ReadTech) -> Option<Range<usize>>;
pub(super) fn for_each_read(
    paths: &[PathBuf], encoding: QualityEncoding, tech: ReadTech, cancel: &AtomicBool,
    f: &mut dyn FnMut(&[u8], &[u8]) -> Result<(), String>,
) -> Result<FilterStats, String>;
// mod.rs
pub struct ShotgunReference { pub name: String, pub residues: String, pub circular: bool }
pub fn analyze_shotgun(pairs: &[SequencingFilePair], options: &SequencingOptions,
    reference: Option<&ShotgunReference>, cancel: &AtomicBool,
    progress: &mut dyn FnMut(u32)) -> Result<SequencingReport, String>; // progreso 0-100
```
**Pasos**
1. `mott_trim` y `analyze_paths` pasan a `pub(super)`. En `analyze_paths`, la muestra y el consenso de amplicón solo se calculan con `library == Amplicon`.
2. `analyze_shotgun` hace el QC, detecta la tecnología y da una segunda pasada con `for_each_read`. No pasa por `analyze_paired_paths`, así que no hay `PairFailed`. Un `.ab1` devuelve `Err`. La segunda pasada excluye los archivos con `FileSkipped`.
3. Corta: Mott 0,05 y ≥ 35 pb. Larga: sin recorte, ≥ 100 pb y Q media (promediando probabilidades de error) ≥ 7.
4. Diálogo: dos radios, "Amplicon or Sanger"/"Amplicón o Sanger" (por defecto) y "Shotgun (plasmid or genome)"/"Shotgun (plásmido o genoma)". Con Shotgun y algún ABI, el botón se desactiva con motivo.
5. `run_sequencing` elige la función según `library` y escribe el progreso en el `AtomicU32`.
6. Resultados: bloque "Shotgun" tras el Resumen, con tecnología detectada, lecturas y bases conservadas, y el criterio de filtrado en `ui.weak`. Añade el brazo de `SequencingWarning::Shotgun` en la página y en `export.rs`.

**Tests:** `short_reads_are_trimmed_and_long_reads_are_not`, `long_reads_are_filtered_by_mean_error`, `tech_is_detected_from_the_totals`, `shotgun_skips_the_amplicon_consensus_and_pair_warnings`, `shotgun_rejects_abi_files`, `shotgun_reads_gzip`, `old_report_json_loads_without_shotgun`, `dialog_disables_shotgun_with_abi_files`.

## 2. (M) Mapeador
**Archivos:** `shotgun/mapper.rs`; en `contig.rs`, `kmers`, `build_index`, `Index` y `SEED` pasan a `pub(super)`.
```rust
pub(super) const MAX_REFERENCE: usize = 6_000_000;
const MAX_WRAP: usize = 20_000;
const MAX_SEED_HITS: usize = 64;
const MIN_ANCHORS: usize = 3;
const MAX_GAP_CELLS: usize = 1_000_000;

pub(super) enum Op { Aligned(u32), Insertion(u32), Deletion(u32) }
pub(super) struct Placement {
    pub ref_start: usize,   // en 0..len
    pub read_start: usize,  // en la lectura ya orientada
    pub reverse: bool, pub ambiguous: bool, pub ops: Vec<Op>,
}
pub(super) struct RefIndex { bases: Vec<u8>, len: usize, seeds: Index }
impl RefIndex {
    pub fn new(residues: &str, circular: bool) -> Result<Self, String>;
    pub fn base(&self, pos: usize) -> u8;   // pos % len
    /// Exterior `None` = cancelado; interior `None` = no mapea.
    pub fn place(&self, forward: &[u8], reverse: &[u8], cancel: &AtomicBool) -> Option<Option<Placement>>;
}
```
**Algoritmo**
1. Pasa la referencia a mayúsculas. Si es circular, añade al final sus primeras `min(len, MAX_WRAP)` bases. Error si mide menos de 16 pb o más de 6 Mb.
2. En cada hebra busca los 16-meros de la lectura. **Comprueba que los bytes coinciden y son ACGT**, porque `base_code` codifica N como T. Ignora semillas con más de 64 copias.
3. Ordena por diagonal (`ref + largo_lectura − pos_lectura`). La mejor ventana de ancho `max(200, largo/10)` gana; en empate, hebra directa y luego posición menor.
4. `ambiguous` si otra ventana reúne ≥ 90 % de las anclas de la mejor. No cuenta como otra si dista un múltiplo de `len` en una circular.
5. Cadena creciente en lectura y referencia (LIS, O(n log n)). Funde anclas contiguas de la misma diagonal y descarta las que se solapen.
6. Entre anclas: si ambos tramos miden igual y difieren en ≤ 10 %, sin DP. Si un tramo está vacío, es un indel directo (**`align_pairwise` con entrada vacía no devuelve huecos**). En otro caso, `CONFIG` con `mode: Global`. Si supera `MAX_GAP_CELLS`, corta y conserva el bloque más largo.
7. Extremos: extensión sin huecos con +1/−4 hasta el máximo; el resto se recorta.
8. Acepta con ≥ 3 anclas y tramo alineado ≥ `max(30, 30 % de la lectura)`.

**Tests:** `exact_read_maps_on_both_strands`, `read_with_a_snv_and_an_indel_has_the_right_ops`, `read_crossing_the_origin_maps_on_a_circular_reference`, `the_same_read_is_clipped_on_a_linear_reference`, `repeat_reads_are_ambiguous`, `circular_wrap_is_not_a_repeat`, `noisy_long_read_maps` (2 kb, 8 % de error, semilla fija), `unrelated_read_does_not_map`, `n_in_read_or_reference_is_not_an_anchor`, `oversized_reference_is_rejected`, `place_stops_when_cancelled`.

## 3. (M) Cobertura y variantes
**Archivos:** `shotgun/variants.rs`, `shotgun/mod.rs`.
```rust
pub(super) const MIN_DEPTH: u32 = 10;
const MIN_ALT_READS: u32 = 4;
const MAX_INDEL_KEYS: usize = 2_000_000;

enum Indel { Deletion(u32), Insertion(Vec<u8>) }        // Ord + Hash
pub(super) struct Pileup {
    votes: Vec<[[u32; 4]; 2]>, deleted: Vec<u32>, ambiguous: Vec<u32>,
    indels: HashMap<(u32, Indel), [u32; 2]>,
}
impl Pileup {
    pub fn new(len: usize) -> Self;
    /// `read` y `quality` ya orientados.
    pub fn add(&mut self, index: &RefIndex, p: &Placement, read: &[u8], quality: &[u8], tech: ReadTech);
    pub fn finish(self, index: &RefIndex, tech: ReadTech) -> PileupSummary; // bins, low, variants, breadth…
}
```
**Reglas (declaradas en la UI)**

| | Corta | Larga |
|---|---|---|
| Q mínima de base para votar | 20 | 7 |
| Frecuencia mínima | 10 % | 50 % (medido en tarea 8) |

- Se llama variante con profundidad ≥ 10 y ≥ 4 lecturas con el alternativo. Con frecuencia > 50 % entra en el consenso; por debajo es "mezcla".
- Profundidad = votos + deleciones. Las lecturas ambiguas cuentan para cobertura y huecos, pero no votan variantes.
- `strand_bias`: ambas hebras con ≥ 5 de profundidad y el alternativo ausente en una. Se marca, no se oculta.
- `homopolymer`: indel de 1 pb en una racha de ≥ 4 bases iguales.
- Cada indel se desplaza al máximo a la izquierda antes de contarlo (tope: 1000 pasos). En circular, las posiciones van módulo `len`.
- Si `indels` pasa del tope, elimina las claves con recuento 1; si sigue por encima de la mitad, sube el corte. Lleva comentario `shortcut:`.
- `low`: tramos con profundidad total < 10; `empty` si es 0.
- Avisos `Shotgun` si mapea < 50 % ("la referencia puede no corresponder") o si se truncan las variantes.
- Progreso: QC 0-20, mapeo 20-95 según lecturas procesadas / `totals.reads`.

**Tests:** `pileup_finds_a_planted_snv`, `pileup_finds_planted_insertion_and_deletion_left_aligned`, `minor_variant_is_reported_but_not_in_the_consensus`, `low_quality_bases_do_not_vote`, `one_strand_variant_is_flagged`, `uncovered_region_is_an_empty_gap`, `repeat_is_covered_but_calls_no_variants`, `coverage_bins_keep_a_one_base_gap`, `indel_table_is_pruned`, `identical_reference_gives_no_variants`, `unrelated_reference_warns`, `cancelled_mapping_returns_an_error`.

## 4. (M) Referencia en el diálogo y mapeo en Resultados
**Archivos:** `sequencing_dialog.rs`, `job.rs`, `app/jobs.rs`, `app/layout.rs`, `sequencing_results_page.rs`, `charts.rs`.
```rust
pub fn show(ctx, state, docs: &[(DocId, String, String, SeqKind)]) -> Option<SequencingRequest>;
// SequencingRequest y SequencingDialogState: + reference: Option<DocId>
// SequencingJob: + reference: Option<(DocId, Sequence)>   (copia: evita desfases si se edita el documento)
JobResult::Sequencing { report: Box<Result<SequencingReport, String>>, reference: Option<(DocId, Sequence)> }
// charts.rs
pub fn position_chart(ui, series, positions_per_sample: usize, x_label, y_label, height) -> Rect;
```
**Pasos**
1. En modo Shotgun, combo "Reference"/"Referencia": "None"/"Ninguna" y los documentos de ADN abiertos. Si el elegido ya no está abierto, vuelve a "Ninguna".
2. `draw_lines` recibe la escala del eje X (hoy rotula el índice del dato y muestrea un punto por píxel, lo que ocultaría huecos estrechos: se dibujan media y mínimo por tramo).
3. Sección "Mapping to {ref}": tarjetas (mapeadas %, profundidad media, cobertura ≥ 1×, cobertura ≥ 10×), gráfico, tabla de huecos y tabla de variantes con `ScrollArea::show_rows`. Los umbrales van en `ui.weak`; las marcas de hebra y homopolímero son texto con tooltip, no solo color.
4. Un clic en una variante o hueco activa la referencia con `select_reference_base` (posiciones 1-based en pantalla).

**Tests:** `dialog_offers_open_dna_documents_as_reference`, `closed_reference_falls_back_to_none`, `position_chart_labels_use_base_positions`, `mapping_section_lists_variants_and_gaps`, `clicking_a_variant_requests_the_reference_position`, `report_without_mapping_has_no_mapping_section`.

## 5. (M) Consenso a documento y exportaciones
**Archivos:** `model/edit.rs`, `shotgun/mod.rs`, `export.rs`, `sequencing_results_page.rs`, `app/jobs.rs`.
```rust
// edit.rs, junto a replaced_across_origin; reutiliza replace_raw (no hay segundo remapeador)
/// `edits` en orden ascendente y sin solapes; se aplican de derecha a izquierda.
pub fn replaced_many(seq: &Sequence, edits: &[(Range<usize>, String)]) -> (String, Vec<Feature>);
// mod.rs
pub fn consensus_sequence(reference: &Sequence, mapping: &MappingReport) -> Sequence;
// export.rs
pub fn variants_to_csv(m: &MappingReport) -> String;
```
**Pasos**
1. Pone N en las regiones `low` (misma longitud, no mueve features) y luego aplica las variantes > 50 %. Si dos se solapan, gana la de mayor frecuencia y después la de menor posición.
2. "Open consensus as document": conserva topología y features, y abre con `adopt_product`. `description` indica el origen. El aviso dice cuántas bases son N. Es un documento nuevo: la referencia no se toca y su historial tampoco.
3. Botón desactivado con motivo si `variants_truncated`.
4. CSV (`position,ref,alt,depth,alt_forward,alt_reverse,frequency,strand_bias,homopolymer`, 1-based), consenso FASTA y sección en el Markdown con umbrales y límites.

**Tests:** `replaced_many_matches_successive_edits`, `consensus_masks_low_coverage_with_n`, `consensus_applies_only_majority_variants`, `consensus_keeps_features_and_topology`, `overlapping_variants_apply_once`, `variants_csv_is_one_based`, `markdown_has_the_mapping_section`, `open_consensus_leaves_the_reference_unchanged`.

## 6. (L) Ensamblador de Bruijn
**Archivo:** `shotgun/debruijn.rs`.
```rust
pub(super) const K: usize = 31;               // impar: ningún k-mero es su propio inverso
const MAX_KMERS: usize = 14_000_000;
const MIN_CONTIG: usize = 200;
pub(super) const MAX_ERROR: f64 = 0.02;

#[derive(Default)]
pub(super) struct KmerCounter { counts: HashMap<u64, u32> }  // canónicos, 2 bits por base
impl KmerCounter {
    pub fn add(&mut self, read: &[u8]) -> Result<(), String>; // N reinicia la ventana
    pub fn assemble(self, cancel: &AtomicBool) -> Option<Result<AssemblyReport, String>>;
}
fn valley(histogram: &[u64]) -> u32;
fn n50(sorted_desc: &[usize]) -> usize;
```
**Algoritmo**
1. Al llegar a `MAX_KMERS`, elimina los k-meros vistos una vez. Si quedan más de la mitad, error "genoma demasiado grande".
2. Umbral: `t = 2; while h[t+1] < h[t] { t += 1 }`, con tope al final del histograma. Después `max(t, mediana_ponderada/10)`, para plásmidos a miles de X (esta segunda parte no está prototipada).
3. Unitigs recorriendo los k-meros **ordenados**. Se extiende solo si hay un sucesor y este tiene un predecesor.
4. Hasta 10 rondas. Puntas: menos de 2k k-meros, un extremo libre, el otro unido, y un competidor con más cobertura. Burbujas: dos unitigs de hasta 2k con los mismos vecinos; se borra el de menor cobertura. Recalcula tras cada ronda.
5. Circular si el sucesor del último k-mero es el primero, en la misma orientación; se quitan las k−1 bases repetidas.
6. Orientación canónica (la menor entre secuencia e inverso). Descarta < 200 pb.
7. Comprueba `cancel` en cada ronda y cada 65 536 k-meros.

**Tests:** `error_free_reads_rebuild_the_sequence`, `both_strands_give_the_same_contig`, `circular_plasmid_closes_without_repeated_bases` (comparar módulo rotación y hebra), `sequencing_errors_do_not_split_the_contig`, `a_snp_bubble_keeps_the_deeper_branch`, `a_long_repeat_splits_the_contig`, `n_breaks_the_kmer_window`, `valley_finds_the_first_minimum`, `n50_of_known_lengths`, `result_does_not_depend_on_read_order`, `too_many_kmers_is_an_error`, `assembly_stops_when_cancelled`.

## 7. (M) Ensamblado en la interfaz
**Archivos:** `shotgun/mod.rs`, `sequencing_dialog.rs`, `sequencing_results_page.rs`, `export.rs`, `app/jobs.rs`.
1. Casilla "Assemble de novo (short, accurate reads)"/"Ensamblar de novo (lecturas cortas y precisas)", independiente de la referencia.
2. Si `1 − mean_fidelity > 0.02`, no se ensambla: aviso `Shotgun` con el error medido y la recomendación. El resto del informe sale igual. Lo mismo si el ensamblado devuelve `Err`.
3. Si también hay referencia, el pileup se libera antes de contar k-meros.
4. Resultados: contigs, longitud total, N50, k y umbral; tabla con longitud, profundidad, topología y "Open"/"Abrir" por contig; exportar todos a FASTA. `Topology::Circular` si procede; abre con `adopt_product`.
5. Texto fijo: "Contigs are not ordered or checked against a reference."/"Los contigs no están ordenados ni comprobados contra una referencia."

**Tests:** `noisy_reads_skip_the_assembly_with_a_warning`, `assembly_and_mapping_run_together`, `opening_a_circular_contig_makes_a_circular_document`, `contigs_fasta_has_every_listed_contig`, `assembly_section_shows_n50`.

## 8. (S) Medición y ajuste
**Archivo:** tests `#[ignore]` en `shotgun/mod.rs`. Imprimen el tiempo por fase y terminan sin fallo si falta `muestras/`.
```
nice cargo test --release -j2 --no-run
/usr/bin/time -v nice cargo test --release -j2 shotgun_sample -- --ignored --nocapture --test-threads=1
```
`Maximum resident set size` es la RAM pico.

| Test | Datos | Resultado medido (release) | Tiempo | RAM pico |
|---|---|---|---|---|
| `shotgun_sample_ebola` | R1+R2: ensamblar y mapear al contig | 1 contig de 18 725 pb; 9840/9945 mapeadas (98,9 %); profundidad 49,8; 0 variantes | ensamblado 94 ms, mapeo 136 ms | 95 MB |
| `shotgun_sample_wrong_reference` | DRR270762 contra pBR322 | 1/984 mapeada; cobertura ≥ 1× 1,0 %; sale el aviso de referencia | 28 ms | 95 MB |
| `shotgun_sample_nanopore` | DRR155250 contra consenso derivado de sus lecturas (ver abajo) | 1421/2330 mapeadas sobre 821 pb, profundidad 772; 0 variantes con umbral 50 % | consenso amplicón 11 s (se salta); búsqueda de semilla 10 s; mapeo 1,3 s | 94 MB |
| `shotgun_sample_ecoli` | 154 721 lecturas simuladas de 150 pb (5×, 0,5 % de error, semilla fija) de MG1655 | 100 % mapeadas; profundidad 5,00; cobertura ≥ 1× 98,4 %; 3 variantes | 24 s | 228 MB |

- DRR155250 **no** tiene consenso de amplicón (solo el 40 % de las lecturas comparte locus) y ninguna referencia de `muestras/` (fasta y genbank menores de 1 Mb) captura lecturas (0 a 7 de 2330). El test construye la referencia con la mejor de 12 lecturas de 600-900 pb, pulida dos veces con las variantes > 50 % de su propio mapeo. El error medio es del 8 %.
- Umbral largo: con el 10 % salían 165 llamadas, 53 con el 20 %, 19 con el 30 %, 5 con el 40 % y 0 con el 50 % (el ruido nanopore llega al ~47 %). **Se sube el umbral largo del 30 % al 50 %**: en lecturas largas solo se ven variantes fijadas (> 50 %, que entran en el consenso). Límite declarado con `shortcut:` en `variants.rs`: no se ven minoritarias en nanopore.
- Sin ensamblar en `ecoli` (5×); el ensamblado se midió solo con Ébola.
- Solo si el conteo de k-meros domina el tiempo, cambia SipHash por un hasher multiplicativo propio de ~10 líneas.

## Riesgos
- **Repeticiones:** el mapeo ambiguo elige la primera copia; la profundidad por copia no es fiable. Decirlo en el tooltip.
- **Frecuencia larga del 50 %:** validada solo con DRR155250 y una referencia derivada de sus lecturas; no ve minoritarias reales.
- **Plásmido con ADN del huésped:** el umbral relativo del ensamblado elimina lo que esté por debajo de ~10 % de la profundidad mediana.
- **Muestras:** ninguna muestra real empareja shotgun con su referencia. Conviene que el usuario aporte una de plásmido.
