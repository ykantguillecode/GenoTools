# Fase 17: datos de fuente primaria (plan secuencial)

Investigado con `curl` el 2026-12-22. Todo lo listado se descargó y se abrió de verdad; los códigos HTTP son reales. Los ficheros de trabajo estaban en el scratchpad de la sesión (se borran): al implementar, volver a descargarlos con las URLs de abajo.

Reglas de todas las tareas: sin dependencias nuevas, sin snapshots nuevos (regenerar solo si lo pide el dueño), `tr!`/`trf!`/`trn!`, `.grsx` solo aditivo con `#[serde(default)]`, tests con `egui_kittest` sin snapshots, cada asset lleva en cabecera URL exacta, fecha de consulta, cita y estado de licencia. `nice cargo check --tests -j2`, `nice cargo test -j2 -- --test-threads=2 --skip ui::app::ui_tests`, `nice cargo clippy -j2 --all-targets -- -D warnings`. Fallan ya 18 tests de `ui::app::ui_tests` a propósito (snapshots obsoletos); cualquier otro fallo es real.

## A) NNDB Turner 2004 (HTTP 200)
Base: `https://rna.urmc.rochester.edu/NNDB/parameter_tables/turner_2004_rnastructure/`. Unidades kcal/mol a 37 °C. La web no declara licencia; pide citar a Mittal, Turner & Mathews 2024 *J. Mol. Biol.* 168549 y Turner & Mathews 2009 *Nucleic Acids Res.* 38:D280. Valores originales: Mathews et al. 2004 *PNAS* 101:7287 y Xia et al. 1998 *Biochemistry* 37:14719. Nada de ViennaRNA.

| Fichero | Formato |
|---|---|
| `turner_2004_watson_crick_stack_dg.txt` | 6 bloques 4×4 en orden AU,CG,GC,UA,GU,UG; filas X, columnas Y; `.` = ∞. Ya está en `fold.rs`. |
| `turner_2004_terminal_mismatch_dg.txt` | 6 bloques 4×4 (X = base 3′ del par, Y = su opuesta). |
| `turner_2004_dangle_dg.txt` | 32 bloques de una fila de 4: los 16 primeros son dangle 3′ (`AX`/`A`…), los 16 siguientes dangle 5′. Índice base superior × base inferior en orden A,C,G,U. Verificado: CG con C colgante 3′ = −0.8, GC con A 3′ = −1.1, GC con C 5′ = −0.3, AU con U 5′ = −0.2. |
| `turner_2004_int11_dg.txt` | 36 bloques 4×4; índice `par1*6 + par2`. |
| `turner_2004_int21_dg.txt` | 144 bloques 4×4; índice `(par1*4 + base_extra)*6 + par2`. |
| `turner_2004_int22_dg.txt` | 36 bloques 16×16; filas X1X2, columnas Y1Y2 en orden AA,AC,…,UU; bloque `par1*6 + par2`. |
| `turner_2004_loop_dg.txt` | n = 1..30, columnas interno, bulge, hairpin. Ya está en `fold.rs`. |
| `turner_2004_internal_loop_dg.txt` | texto: iniciación 4/5/6, asimetría 0.6, cierre AU/GU 0.7, mismatch 2×3 (`YR/AG −0.5`, `RY/GA −1.2`, `YR/GA −1.1`, `GG −0.8`, `UU −0.4`) y «otros» (`AG −0.8`, `GA −1.0`, `GG −1.2`, `UU −0.7`). |
| `turner_2004_triloop_dg.txt`, `tetraloop_dg.txt`, `hexaloop_dg.txt` | `secuencia<TAB>energía`, la secuencia incluye el par de cierre (`CUUCGG 3.7`). |
| `turner_2004_multi_branch.htm` | a = +9.25, b = +0.91 (asimetría media), c = −0.63 (por hélice), strain = +3.14. |
| `turner_2004_hairpin_mismatch.htm` | UU o GA primer mismatch −0.9; GG primer mismatch −0.8; cierre GU especial −2.2; bucle C3 +1.5; todo-C: A = +0.3, B = +1.6. |
| `turner_2004_bulge_loop.html` | iniciación n = 1..6 y bulge C especial −0.9. |
| `turner_2004_coax.html` | apilamiento coaxial (no se implementa). |

**Oráculos reales** (`https://rna.urmc.rochester.edu/NNDB/rna_2004/rna_2004_<motivo>.html`):
- Horquilla ej. 1: `CACAAAAAAAUGUG`, ΔG°37 = **−1.4** (stacks −2.11 −2.24 −2.11, extremo AU +0.45, mismatch terminal AU/AA −0.8, iniciación(6) +5.4).
- Horquilla ej. 2: `CACAGGAAGUGUG`, ΔG°37 = **−1.9** (… mismatch AU/GG −0.8, bono GG −0.8, iniciación(5) +5.7). Las 3 bases centrales no entran en el modelo.
- Multibucle de 4 ramas: la mejor sin apilamiento coaxial es **−2.9** (dangle 3′ U sobre UA −0.1, mismatch terminal CG/GA −1.4, dangle 3′ A sobre GC −1.1, dangle 5′ C sobre GC −0.3). La mejor global es **−5.9** (configuración 7, con apilamiento coaxial); la versión inicial de este plan decía −4.9, que es la configuración 3 (corregido en la fase 18).
- Los ejemplos de bucle interno y dangles son bimoleculares (+4.09 de iniciación): sirven para la función de energía, no para `fold()`.

## B) Escaleras de PM (`src/analysis/gel.rs`)
- `GeneRuler1kb`: `https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0013004_GeneRuler_1kb_DNALadder_250ug_UG.pdf` (Pub. MAN0013004 Rev. D.00, cat. SM0311/SM0312). Bandas 10000, 8000, 6000, 5000, 4000, 3500, 3000, 2500, 2000, 1500, 1000, 750, 500, 250; referencia 6000, 3000, 1000. **Coincide con el código**: solo falta la cita.
- `GeneRuler100Plus`: `https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0013008_GeneRuler_100bp_Plus_DNALadder_50ug_UG.pdf` (MAN0013008 Rev. D.00, SM0321/SM0322). Bandas 3000, 2000, 1500, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100; referencia 1000 y 500. **Coincide**: solo falta la cita.
- `OneKbPlus`: `https://assets.thermofisher.com/TFS-Assets/LSG/manuals/1Kb_Plus_DNA_ladder_man.pdf` (Invitrogen MAN0000898 Rev. A.0, cat. 10787018/10787026). **18** fragmentos: 15000, 10000, 8000, 7000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 850, 650, 500, 400, 300, 200, 100; referencia 1500. El código tiene 20 bandas de la formulación anterior a 2017: actualizar.
- `OneKb`, `HundredBp` (NEB N3232/N3231, HTTP 403), `LambdaHindIII` (Promega G1711 no publica la lista; la digestión in silico de NC_001416.1 da 7 fragmentos y no reproduce el marcador comercial): sin hoja primaria; quedan con `shortcut:`.

## C) CRISPR y Golden Gate
- **Doench 2014 Rule Set 1** (Doench et al. 2014 *Nat. Biotechnol.* 32:1262–1267, doi:10.1038/nbt.3026): Supplementary Table 9 «Feature weights from the final model», PDF `https://static-content.springer.com/esm/art%3A10.1038%2Fnbt.3026/MediaObjects/41587_2014_BFnbt3026_MOESM4_ESM.pdf` (200, 4.33 MB, 15 págs.). Extraer con `pdftotext`: intercepto 0.59763615, 71 features de posición (`G02`, `A03`, …; dinucleótidos `GT01`…; posiciones base 1 sobre el 30-mer) y `gc_low` = −0.2026259, `gc_high` = −0.1665878. Los xlsx suplementarios NO contienen los coeficientes.
- **Fidelidad de ligación**: Pryor et al. 2020 *PLoS ONE* 15(9):e0238592, **CC BY 4.0**. S1 Table (BsaI-HFv2, matriz 256×256 de recuentos): `https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0238592.s001&type=supplementary`; `…s005…` = S5 Table SapI 64×64. Convertir el xlsx a CSV a mano, fuera del build, y commitear el CSV con la cita. Se descarta `potapovneb/ligase-fidelity` (AGPL-3.0, solo 3 bases).

## D) Accesibilidad de lienzos (estado verificado)
Vista de secuencia: hecha. Mapa: `widget_info` y nada más. Gel (`digest_ui.rs`): etiqueta fija «Electrophoresis gel». Diagrama de arcos (`structure_page.rs`): `Sense::hover`, no enfocable. Cromatograma (`sequencing_results_page.rs`): `Sense::click_and_drag` y ningún `widget_info`.

---

## Tareas (menor a mayor riesgo)

### T1 (S) Citar y corregir las escaleras de gel
`src/analysis/gel.rs`: comentario de fuente sobre `GeneRuler1kb` y `GeneRuler100Plus` (publicación, catálogo, URL, consultado 2026-12-22); sustituir las 20 bandas de `OneKbPlus` por las 18 de MAN0000898, `intensity` con `bright(size == 1500)` y etiqueta «1 Kb Plus (Invitrogen)»; marcar `OneKb`, `HundredBp` y `LambdaHindIII` con `// shortcut: lista sin hoja primaria (NEB 403, Promega no publica las 8 bandas); sustituir si el dueño aporta la hoja.` `Ladder` se serializa por variante: no cambia el `.grsx`.
Tests: actualizar `ladders_are_sorted_and_complete` (18 en vez de 20); `invitrogen_1kb_plus_matches_man0000898`.

### T2 (M) Assets NNDB y su parser
Nuevos: `assets/rna/turner2004_{stack,terminal_mismatch,dangle,int11,int21,int22,internal_loop,triloop,tetraloop,hexaloop}.txt` (ficheros de NNDB tal cual, con 4 líneas `#` de cabecera: URL exacta, fecha, cita y «sin licencia declarada») y `src/analysis/fold_tables.rs`.
```rust
pub(crate) struct RnaTables {
    pub stack: [[i32; 6]; 6],
    pub tmm: [[[i32; 4]; 4]; 6],
    pub dangle3: [[i32; 4]; 6], pub dangle5: [[i32; 4]; 6],
    pub int11: [[[[i32; 4]; 4]; 6]; 6],
    pub int21: Box<[[[i32; 4]; 4]]>,   // (par1*4+extra)*6+par2
    pub int22: Box<[i32]>,             // 36*256
    pub special: Vec<(Box<str>, i32)>,
    pub il_asym: i32, pub il_au: i32, /* mismatches 2x3 y otros */
}
pub(crate) fn rna_tables() -> &'static RnaTables;   // OnceLock + include_str!
fn parse_blocks(text: &str, cols: usize, expect: usize) -> Vec<Vec<i32>>;
fn parse_dg(tok: &str) -> i32;   // "." -> INF, "+1.3"/"-0.9"/"2.8" -> centésimas
```
Sin dependencias: `split_whitespace`; las líneas `#` se ignoran. Tests: `parses_every_nndb_table_with_the_expected_block_count`, `stack_table_matches_the_hardcoded_one` (las 36 celdas = `RNA_STACK_37`, que luego se borra), `int21_block_index_is_pair1_extra_pair2`, `dot_means_infinity`.

### T3 (M) Mismatches terminales y horquillas especiales
`src/analysis/fold.rs`: `fn hairpin_dg(p: &Params, s: &[u8], i: usize, j: usize) -> i32` (iniciación + mismatch terminal si n ≥ 4 + bono UU/GA −0.9 o GG −0.8 + cierre GU especial −2.2 + C3 +1.5 + todo-C `0.3·n + 1.6`; tri/tetra/hexaloops sustituyen el término por el valor tabulado). `Params::rna()` lleva `Option<&'static RnaTables>`; ADN intacto.
Tests: `nndb_hairpin_example_1_matches_the_published_dg` (−1.4 ± 0.05), `nndb_hairpin_example_2_has_the_gg_first_mismatch_bonus` (−1.9), `uucg_tetraloop_uses_the_special_table`, `dna_folding_is_unchanged`.

### T4 (M) Bucles internos 1×1, 2×1, 2×2 y mismatches 1×n / 2×3
`fold.rs`, `interior`: `(1,1)` → `int11`; `(2,1)`/`(1,2)` → `int21` (orientación del fichero: el lado de 2 bases abajo; para `(1,2)` invertir par e intercambiar X/Y); `(2,2)` → `int22`; resto: fórmula actual más mismatches (`(1,n)` → 0; `(2,3)` → tabla R/Y; otros → «other»). Las tablas 1×1/2×1/2×2 ya incluyen el cierre AU/GU: no sumar `internal_end`. Borrar el `shortcut:` de `internal[2] = internal[4]`.
Tests: `nndb_internal_loop_2x2_example_matches`, `nndb_internal_loop_1x5_example_matches`, `int11_and_int22_do_not_add_the_au_closure_twice`. Riesgo: no se verificó el orden filas/columnas de `int22` contra un ejemplo; si sale raro, ahí está el fallo.

### T5 (M) Dangles y mismatches terminales en exterior y multibucle (modelo «d2»)
Cada rama paga siempre el término de sus dos vecinos: ambos presentes → mismatch terminal; uno → dangle 3′ o 5′; ninguno → nada. No se reparte la competencia por una base entre dos ramas ni se evalúa el apilamiento coaxial (dos `shortcut:` con esos límites). `fn branch_stack(p, s, i, j, left, right) -> i32`, sumado en WM, en el cierre del multibucle y en el exterior.
Tests: `nndb_multibranch_example_picks_configuration_one` (−2.9), `exterior_dangles_lower_the_dg_of_a_two_hairpin_rna`, `dna_is_unaffected_by_dangles`. Re-medir el coste (ARN 400 nt = 3.0 s antes; esperado ≤ +20 %); si sube, bajar `alt_len_limit(Rna)` y actualizar `MAX_FOLD_LEN`.

### T6 (S) Documentar el modelo nuevo y el texto de la UI
`docs/phase10-rna-params.md` («No incluido» pasa a: apilamiento coaxial, reparto óptimo de dangles, asimetría media del multibucle, strain, motivo GU especial, sales, ΔH), el aviso de estimación en `structure_page.rs` con `tr!`, y `CLAUDE.md`. Test: `the_model_note_lists_what_is_left_out`.

### T7 (S) `widget_info` en los lienzos que no lo tienen
Cromatograma: `WidgetInfo::labeled(Role::Canvas, true, trf!("Chromatogram: {} bases, position {}", "Cromatograma: {} bases, posición {}", …))`. Gel: nº de carriles, escalera y banda seleccionada. Arcos: `Sense::click()` para ser enfocable y la etiqueta con ΔG y rango. Tests: `the_chromatogram_canvas_is_announced`, `the_gel_canvas_names_its_lanes`, `the_arc_diagram_is_focusable`.

### T8 (M) Navegación por features en el mapa con teclado
`SeqViewState::focus_feature: Option<usize>` (`#[serde(default)]` si se persiste). Con el lienzo enfocado: `Alt+→`/`Alt+←` recorren las features ordenadas por inicio (con vuelta), `Enter` selecciona su span, `Esc` limpia; gatear con `shortcuts::keyboard_taken`; el `widget_info` añade `trf!("feature {} of {}: {}, {}–{}", …)`. Tests: `alt_arrow_walks_the_features_of_the_map`, `the_focused_feature_is_announced`, `enter_selects_the_focused_feature`, `alt_arrow_wraps_around`.

### T9 (M) Fidelidad de Golden Gate
Assets `assets/cloning/ligation_fidelity_bsai_hfv2.csv` y `…_sapi.csv` (convertidos de los xlsx de PLOS, cabecera con DOI, tabla y «CC BY 4.0»; si pesan, formato disperso `salidizo,salidizo,recuento`), `src/analysis/cloning/fidelity.rs`: `pub fn fidelity(overhangs: &[String], enzyme_len: usize) -> Option<OverhangFidelity>` (producto, por salidizo, de recuento(correcto) / suma de recuentos con todos los del conjunto y sus complementarios). UI en `golden_gate_page.rs` con el porcentaje y el peor par; quitar «No se cubre: puntuaciones de fidelidad».
Tests: `plant_moclo_set_scores_near_81_percent` (GGAG, TGAC, TCCC, TACT, CCAT, AATG, AGCC, TTCG, GCTT, GGTA, CGCT → ~81 % ± 3), `ggta_tact_is_flagged_as_the_worst_pair`, `three_base_set_uses_the_sapi_table`. Atribución CC BY en el asset y en «Acerca de».

### T10 (M, la más frágil) Eficiencia de sgRNA (Doench Rule Set 1)
`assets/crispr/doench2014_rule_set_1.txt` (feature + peso, cabecera con la cita y Supplementary Table 9) extraído con `pdftotext` del PDF de Springer; `src/analysis/crispr.rs`: `pub fn efficiency(context: &str) -> Option<Efficiency>` (30-mer: 4 nt 5′ + 20 guía + PAM + 3 nt; `score = sigmoid(intercepto + |10 − GC|·gc_peso + Σ pesos)`; `None` sin contexto de 30 nt). Las posiciones son base 1 y los dinucleótidos se nombran por su primera posición: un desfase de 1 da puntuaciones plausibles pero erróneas, por eso test de regresión. Quitar el `shortcut:` de `crispr.rs` y la cadena «sin puntuación» de `crispr_dialog.rs`.
Tests: `doench_weights_parse_to_seventy_four_rows`, `doench_score_of_the_published_example_matches` (30-mer con GC = 10 y ninguna feature → sigmoid(0.59763615) = 0.645), `guides_without_enough_context_have_no_score`, `the_score_replaces_the_no_score_notice`.

## Lo que deliberadamente NO se hace
- **Asimetría media del multibucle (+0.91):** exige un índice por asimetría acumulada, O(n³·k).
- **Strain del multibucle (+3.14):** duplicaría el tiempo del DP (en ADN pasó de 5.7 s a 11.7 s) y obligaría a bajar el límite de alternativas de ARN; queda con `shortcut:` que diga el coste medido; decide el dueño.
- **Apilamiento coaxial:** O(n³) extra y rompe el traceback; por eso el ejemplo de NNDB da −5.9 (óptimo; −4.9 era la configuración 3, corregido en la fase 18) y aquí −2.9. La fase 18 lo implementó.
- **Reparto óptimo de dangles (d3):** estados extra en WM.

## No alcanzable (verificado)
NEB (HTTP 403, incluidas `https://www.neb.com/en-us/products/n3231-100-bp-dna-ladder`, `https://international.neb.com/products/n3232-quick-load-purple-1-kb-dna-ladder`); Bio-Rad EZ Load (403); λ/HindIII de 8 bandas (Promega solo da el rango 125–23 130 pb); catálogos de Thermo (cáscara JavaScript sin tamaños); Potapov 2018 (ACS, 403); ΔH de ARN (fuera de alcance: el ARN solo se pliega a 37 °C).
