# Spec T76: plegado de ARN (modelo reducido, Turner 2004 vía NNDB)

Plan de Opus (2026-12-18). Parámetros: `docs/phase10-rna-params.md` (verificados contra NNDB). Motor:
`src/analysis/fold.rs`. Tareas T76a-T76f en secuencia. Cada una termina con `nice cargo test -j2 -- --test-threads=2` en verde,
salvo los 9 snapshots wgpu conocidos. `rustfmt --edition 2024` solo en los archivos tocados. Ningún snapshot nuevo ni
regenerado. Sin dependencias. `.grsx` sin cambios.

## Decisiones

- **El mismo motor Zuker para las dos especies.** Solo cambia `Params`: `Params::dna(temp_c)` y `Params::rna()`. Cada término
  nuevo es un campo de `Params` que vale 0 (o `false`) en ADN, así la salida de ADN queda idéntica bit a bit y los tests de ADN
  no se tocan.
- **Apilamiento 6x6 por tipo de par.** Tipos `AU=0, CG=1, GC=2, UA=3, GU=4, UG=5` (par (a,b) = a en 5', b en 3'; T cuenta como
  U). Con este orden el índice de un par Watson-Crick coincide con `encode()` de su base 5'. `Params::dna` rellena `[0..4][0..4]`
  como hoy y deja las filas/columnas 4 y 5 a `INF`. `stack[p][q]`: par (i,j) de tipo p seguido de (i+1,j-1) de tipo q. Hoy el
  motor busca `stack[s[i]][s[k]]` (fold.rs ~240 y ~244) y `complementary()` (fold.rs ~195) exige a+b==3: hay que pasar a tipo de par.
- **Pares:** `pairs(p, a, b)` = Watson-Crick, o también G·U/U·G si `p.gu`. En ADN `gu = false`.
- **U/T:** `encode` ya convierte U y T en 3.
- **Término por tipo de bucle (en ADN todos valen 0):**

| Bucle | Término |
|---|---|
| Horquilla, n=3..=30 | tabla de iniciación; n>30: `G(9) + 1.75·R·T·ln(n/9)` (R=1.987e-3, T=310.15). Sin penalización AU/GU en el par de cierre (la ecuación de NNDB no la tiene y la absorbería el mismatch terminal, omitido) |
| Apilamiento | `stack[pt(i,j)][pt(k,l)]` |
| Bulge de 1 | `bulge[1]` + `stack[pt(i,j)][pt(k,l)]`, sin penalización AU/GU (NNDB) |
| Bulge > 1 | `bulge[n]` + `term_au` por cada par AU/GU de (i,j) y (k,l) |
| Interno n >= 4 | `internal[n]` + `asym·|n1-n2|` + `internal_au` (0.7) por cada par AU/GU que cierra; **sustituye** a 0.45, no se suman |
| Interno 1x1 y 1x2 | `shortcut:` NNDB usa tablas 1x1/1x2 que no se implementan; se usa la iniciación de n=4 (1.1) + asimetría + cierre 0.7; mejorar con esas tablas |
| Multibucle, par de cierre | `ml_a + ml_b + end(i,j)` |
| Multibucle, rama | `ml_b + end(i,j)` |
| Exterior, rama | `end(i,j)` |

  `end(i,j) = term_au` si el par es AU/UA/GU/UG, 0 en otro caso.
- **No hace falta extrapolar bulges ni bucles internos:** `MAX_INTERNAL = 30` y las tablas llegan a 30.
- **Asimetría sin tope de Ninio:** `shortcut:` NNDB no da el tope en lo leído; máximo 0.6·28 = 16.8.
- **Multibucle (a y c VERIFICADOS con la tabla de NNDB, 2026-12-19):** NNDB `a + b·[asimetría media] + c·[nº de hélices]`; la asimetría media no cabe en la
  recursión WM lineal y el término b (0.91) se descarta. `ml_a = 9.25`, `ml_b = -0.63` por hélice (la **c** de NNDB; el par de
  cierre cuenta como hélice), `ml_c = 0` por base desapareada. Se omiten b·asimetría media y el strain (+3.14, bucles de 3 ramas con <2 desapareados); `shortcut:` y aviso en la UI.
- **Temperatura: ARN solo a 37 °C.** El documento solo da ΔG37, sin ΔH; escalar con T/310.15 haría la hélice más estable al
  calentar (físicamente erróneo). `fold` rechaza ARN con `temp_c` distinto de 37 (tolerancia 1e-9) con
  `FoldError::RnaOnlyAt37 { temp_c }`; la UI desactiva el DragValue de temperatura en documentos de ARN.
  `shortcut: RNA ΔG37 only, no ΔH; add ΔH tables to fold at other temperatures`.
- **Se retira `FoldError::RnaUnsupported`.** Solo lo usan `fold.rs` y `structure_page.rs`.
- **Fuera del modelo reducido**, cada omisión con comentario `shortcut:`: mismatches terminales, extremos colgantes,
  tri/tetra/hexaloops especiales, horquilla C3 o de todo C, primer mismatch UU/GA/GG, cierre GU especial, tablas 1x1/1x2/2x2,
  mismatches de bucles internos, motivo GGUC, degeneración de bulges, asimetría del multibucle y sal.
- `alt_len_limit(kind)` (fold.rs): 600 para ADN, 400 para ARN (la medición de T76f dio 13.4 s a 600 nt de ARN; 400 es una estimación por escala cúbica, ≈4 s, sin medir).
- Citas en el comentario de los parámetros: NNDB (Turner 2004); Mittal, Turner & Mathews 2024 *J. Mol. Biol.* 168549; Turner &
  Mathews 2009 *NAR* 38:D280; Mathews et al. 2004 *PNAS* 101:7287; Xia et al. 1998 *Biochemistry* 37:14719. Nada de ViennaRNA.

## Tipos y firmas (`src/analysis/fold.rs`)

```rust
#[derive(Clone, Debug, PartialEq)] // quitar Eq: hay un f64; grep de usos
pub enum FoldError { TooLong { len: usize }, NotNucleotide, RnaOnlyAt37 { temp_c: f64 }, Cancelled }

struct Params {
    stack: [[i32; 6]; 6],            // tipos AU,CG,GC,UA,GU,UG = 0..6
    hairpin: Vec<i32>,
    bulge: [i32; MAX_INTERNAL + 1],
    internal: [i32; MAX_INTERNAL + 1],
    ml_a: i32, ml_b: i32, ml_c: i32,
    term_au: i32,      // por par AU/GU al final de una hélice (exterior, multibucle, bulge>1); 0 en ADN
    internal_au: i32,  // por par AU/GU que cierra un bucle interno; sustituye a term_au; 0 en ADN
    asym: i32,         // por |n1-n2| en bucles internos; 0 en ADN
    gu: bool,          // admite G·U; false en ADN
}
impl Params { fn dna(temp_c: f64) -> Self; fn rna() -> Self; }

// kcal/mol, 37 °C (docs/phase10-rna-params.md). Filas = par exterior, columnas = segundo par.
const RNA_STACK_37: [[f64; 6]; 6] = [
    // AU    CG    GC    UA    GU    UG
    [-0.9, -2.2, -2.1, -1.1, -0.6, -1.4], // AU
    [-2.1, -3.3, -2.4, -2.1, -1.4, -2.1], // CG
    [-2.4, -3.4, -3.3, -2.2, -1.5, -2.5], // GC
    [-1.3, -2.4, -2.1, -0.9, -1.0, -1.3], // UA
    [-1.3, -2.5, -2.1, -1.4, -0.5,  1.3], // GU
    [-1.0, -1.5, -1.4, -0.6,  0.3, -0.5], // UG
];
// RNA_HAIRPIN_37 (n=3..=30), RNA_BULGE_37 (n=1..=30), RNA_INTERNAL_37 (n=4..=30): columnas de docs/phase10-rna-params.md
const RNA_TERM_AU_37: f64 = 0.45;  const RNA_INTERNAL_AU_37: f64 = 0.7;  const RNA_ASYM_37: f64 = 0.6;
// Verificado: tabla de NNDB (a = 9.25, c = -0.63)
const RNA_ML_A_37: f64 = 9.25;  const RNA_ML_PER_HELIX_37: f64 = -0.63;

fn pair_type(a: u8, b: u8) -> usize;          // WC -> índice de a; GU -> 4; UG -> 5 (solo si ya pasa `pairs`)
fn pairs(p: &Params, a: u8, b: u8) -> bool;   // complementary(a,b) || p.gu && matches!((a,b),(2,3)|(3,2))
fn end(p: &Params, s: &[u8], i: usize, j: usize) -> i32;
fn interior(p: &Params, s: &[u8], i: usize, k: usize, l: usize, j: usize) -> i32;
```

Bases no ACGTU (código 4): `pairs` devuelve false antes de llegar a `pair_type`.

**Lockstep entre llenado y traceback.** El traceback rehace cada paso con `==` y su `expect` revienta si no cuadra. Cada término
nuevo se escribe en los dos lados con los mismos helpers: exterior `w[i] + v(i,j-1) + end(p,s,i,j-1)` (llenado ~329, find ~348);
cierre de multibucle `a + b + p.ml_a + p.ml_b + end(p,s,i,j)` (~302 y ~383); WM a V `best + p.ml_b + end(p,s,i,j)` (~313 y
~392); horquilla `p.hairpin[j-i-1]` sin términos (~282 y ~358); interior: los dos lados llaman a `interior()`. Las líneas son
aproximadas: leer el código.

En `fold_with`: rechazo de proteína, luego límite de longitud, luego `Params` según `kind`; en ARN primero la comprobación de 37 °C.

## UI (`src/ui/structure_page.rs`)

- Quitar el rechazo de `SeqKind::Rna` (~l.90) y `FoldError` del `use` si ya no hace falta.
- DragValue de temperatura: `ui.add_enabled(sequence.kind != SeqKind::Rna, ...)`.
- ADN: las dos etiquetas actuales quedan literalmente iguales.
- ARN, en lugar de esas dos etiquetas:
  - `tr!("Estimate: RNA reduced model (Turner 2004, NNDB), 37 °C only, no terminal mismatches, dangling ends or special loops, no pseudoknots. Alternatives are not an exhaustive suboptimal set.", "Estimación: ARN, modelo reducido (Turner 2004, NNDB), solo a 37 °C, sin mismatches terminales, extremos colgantes ni bucles especiales, sin pseudonudos. Las alternativas no son un conjunto exhaustivo de subóptimos.")`
  - en `p.warning`: `tr!("Multiloop parameters a and c come from the NNDB table, but the average-asymmetry term and the strain term are omitted. 1×1 and 1×2 internal loops use the generic loop value.", "Los parámetros a y c del multibucle vienen de la tabla de NNDB, pero se omiten el término de asimetría media y el strain. Los bucles internos 1×1 y 1×2 usan el valor genérico.")`
- `RnaOnlyAt37`: `trf!("RNA is folded at 37 °C only ({temp_c} °C requested): the RNA parameters have no enthalpies.", "El ARN solo se pliega a 37 °C (se pidieron {temp_c} °C): los parámetros de ARN no tienen entalpías.")`.

## Tareas (en secuencia)

- **T76a Fijar el ADN antes de tocar nada.** `dna_folds_are_pinned`: para `rich(seed, 80)` con seed 1..=4 y para
  `GGGGAAAACCCCTTTTGGGGAAAACCCC`, fijar `dg` y `dot_bracket` de todas las estructuras devueltas. Los valores salen de ejecutar
  el código **actual** una vez e imprimirlos; luego no se cambian.
- **T76b Tabla 6x6 y tipo de par, ADN sin cambios.** `stack: [[i32; 6]; 6]`, `pair_type`, `pairs`, campos `term_au`,
  `internal_au`, `asym`, `gu` a 0/false en `Params::dna`; `interior` y `can_pair` pasan por tipo de par; helpers del lockstep
  cableados con términos que en ADN valen 0. Tests: los de fold actuales sin editar + `dna_folds_are_pinned` +
  `dna_never_pairs_g_with_t` (`GGGGAAAATCCC` en ADN: ningún par (3,8)).
- **T76c `Params::rna()` y tablas.** Tests: `rna_stack_matches_nndb_table` (`[1][1]=-330`, `[2][1]=-340`, `[0][3]=-110`,
  `[3][0]=-130`, `[4][5]=130`, `[5][4]=30`, `[0][4]=-60`, `[2][5]=-250`); `rna_stack_table_is_strand_symmetric`
  (`stack[p][q] == stack[rev q][rev p]` en las 36 entradas, rev = [3,2,1,0,5,4]); `rna_loop_tables_match_nndb` (horquilla
  `[3]=540`, `[9]=640`, `[30]=770`, `[31]` = redondeo de `6.4 + 1.75·1.987e-3·310.15·ln(31/9)`, `[0..3]`=INF; bulge `[1]=380`,
  `[2]=280`, `[30]=610`; interno `[4]=110`, `[30]=370`); `rna_scalar_terms_are_the_documented_values` (term_au=45,
  internal_au=70, asym=60, gu=true); `rna_multiloop_uses_the_nndb_table_a_and_c` (925, -63, 0);
  `rna_interior_terms_add_up` (interno 1x3 cerrado por A·U fuera y G·C dentro: 110 + 60·2 + 70 = 300; bulge de 1 entre G·C y
  C·G: 380 + `stack[2][1]` = 40; bulge de 2 entre A·U y G·C: 280 + 45 = 325).
- **T76d Habilitar el ARN.** Retirar `RnaUnsupported`, añadir `RnaOnlyAt37`, actualizar comentarios de módulo y de `fn fold`.
  Tests: borrar `rna_is_refused_until_parameters_exist` y escribir `rna_folds_instead_of_being_refused` (`GGGGAAAACCCC` en ARN a
  37 °C devuelve `Ok`); `rna_gc_hairpin_matches_the_hand_sum` (`GGGGAAAACCCC` en ARN: −4.30 = 3·(−3.3) + 5.6, pares (0,11)..(3,8));
  `rna_terminal_au_penalty_at_the_exterior_end` (`AGGGAAAACCCU`: −2.65 = −2.1 − 3.3 − 3.3 + 5.6 + 0.45 con (0,11) incluido);
  `rna_allows_gu_pairs` (`GGGGAAAAUCCC` contiene (3,8), −2.50 = −3.3 − 3.3 − 1.5 + 5.6); `rna_and_dna_agree_on_a_gc_stem`
  (`GGGGAAAACCCC` y `GGGCGCAAAAGCGCCC` dan los mismos pares en ADN y ARN; el ARN de la segunda da −10.20 = −3.3 − 3.3 − 3.4 −
  2.4 − 3.4 + 5.6 y es menor que el ADN); `rna_t_and_u_are_the_same_base`; `rna_pairs_are_valid_and_nested` (50
  secuencias deterministas de 20-60 nt; cada par WC o GU, j−i>3, sin cruces); `rna_is_refused_away_from_37c` (60 °C →
  `RnaOnlyAt37`, el mensaje contiene "37"). **Si un ΔG esperado no cuadra, parar e informar, sin ajustar el valor ni la tabla.**
- **T76e UI.** Cambios de `structure_page.rs`. Partir `structure_page_warns_when_the_document_changed_and_names_the_rna_refusal`
  en `structure_page_warns_when_the_document_changed` y `structure_page_labels_the_rna_model` (EN y ES: ARN muestra "reduced
  model"/"modelo reducido" y "NNDB table"/"tabla de NNDB", no muestra "RNA folding is not available" ni "DNA only"/"solo
  ADN"; ADN muestra "DNA only" y no "reduced model"). `structure_page_labels_the_estimate` sigue verde.
- **T76f Medición y documentos.** Añadir a `#[ignore] fold_3000_nt_timing` una corrida de ARN a `alt_len_limit(Rna)`
  (`nice cargo test --release -j2 fold_3000 -- --ignored --nocapture`); si pasa de 5 s, anotarlo. Docs: fila T76 y verificación
  manual 5 de `phase10-structure-spec.md` (y "Fuera de alcance: pares G·U" pasa a "solo en ADN"); CLAUDE.md: quitar "ARN de la
  fase 10 bloqueado"; fila de la fase 10 de `snapgene-parity-plan.md`.

## No verificado

- Multibucle: a y c están verificados (tabla de NNDB); no implementados: el término de asimetría (0.91) y el strain (+3.14).
- Bucles internos 1x1 y 1x2 con la iniciación de n=4 (atajo propio).
- Horquilla de 3 sin penalización AU/GU en el par de cierre: NNDB no la pone en su ecuación; otros programas podrían.
- Coste con G·U (más pares candidatos): lo mide T76f.
- Los ΔG esperados de T76d salen de cuentas a mano del planificador, sin ejecutar.

## Verificación manual

1. Documento de ARN `GGGGAAAACCCC`, View → Secondary structure, Plegar: −4.30 kcal/mol, etiquetas de modelo reducido y de
   multibucle de NNDB (sin asimetría ni strain), temperatura desactivada.
2. El mismo documento como ADN: −1.98 y las etiquetas de siempre.
3. Repetir 1 en español.
