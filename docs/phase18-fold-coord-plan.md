# Fase 18: multibucle de ARN completo (coaxial, d3, asimetría, strain) y coordenadas sin techo f32

Plan de Opus (2026-12-22). Tareas secuenciales: A1 → A2 → A3 → A4 → A5 → A6 → B1 → B2 → B3. Si A4 se atasca, A1-A3 y A5 se publican sin coaxial. Reglas de siempre: `nice cargo ... -j2`, sin snapshots nuevos ni regenerados salvo orden, `rustfmt --edition 2024 --config skip_children=true <archivo>` en los editados, `tr!`, sin dependencias nuevas, sin commit.

**Errata:** el óptimo NNDB del multibucle de 4 ramas es **−5.9** (configuración 7: coaxial plano entre H1/H4 más coaxial con mismatch entre H2/H3), NO −4.9 (configuración 3). Total del bucle: 8.6 − 5.9 = 2.7. Corregirlo en `docs/phase10-rna-params.md` y `docs/phase17-primary-data-plan.md`. Páginas de NNDB: `https://rna.urmc.rochester.edu/NNDB/rna_2004/rna_2004_<motivo>.html` (las rutas sin `/rna_2004/` dan 404).

## Medidas previas (release)
ADN 3000 nt solo MFE 63,7 s; ADN 1000 nt 1,53 s; ADN 450 nt con alternativas 3,7 s; ARN 400 nt con alternativas 3,8 s. Las alternativas son una MFE completa por hélice, en serie; la máquina tiene 12 hilos.

# PLAN A: multibucle de ARN

## Diseño
| Término | Dónde | Coste |
|---|---|---|
| d3 (cada base se usa una vez) | DP exacto | O(1) por celda, sin estados |
| Coaxial plano y con mismatch entre ramas hermanas | DP exacto, tabla `X` | 3 bucles O(n) por celda, solo k con V < INF |
| Coaxial con el par de cierre | DP exacto, acumuladores por fila | O(1) por par en lectura, O(n³) al rellenar |
| b·asimetría y strain | repuntuado posterior | O(n) por estructura |

Descartado: copiar el modo d2 de ViennaRNA (no aporta coaxial; y no se copia código ajeno), solo repuntuar el coaxial (la MFE no lo buscaría), asimetría exacta en el DP (exige llevar los huecos de ambos lados), strain en el DP (es penalización: el mínimo la esquivaría).

Energías (funciones existentes):
- `mm(i,j)` = `branch_stack(i,j,true,true)` − 210, y además −40 si `i-1`/`j+1` forman par Watson-Crick o −20 si forman GU. `INF` si falta un vecino o es N.
- Plano entre hermanas (i,k) y (k+1,j): `stack[pt(k,i)][pt(k+1,j)]`.
- Plano con el cierre (i,j): primera rama (i+1,k): `stack[pt(i,j)][pt(i+1,k)]`; última (k,j-1): `stack[pt(i,j)][pt(k,j-1)]`.
- `end` (AU/GU) se paga siempre, también con coaxial.

Recurrencias (solo ARN; c = `ml_b`, base libre = 0):
```
M(i,j)    = V + end + mm(i,j)
stem(i,j) = min( V(i,j)+end,  V(i+1,j)+end+d5,  V(i,j-1)+end+d3,  V(i+1,j-1)+end+tmm )
X(i,j)    = min_k { V(i,k)+V(k+1,j)+ends+plano,
                    M(i+1,k)+V(k+2,j)+end,        // mismatch (i, k+1)
                    V(i,k)+end+M(k+2,j-1) }       // mismatch (k+1, j)
WM2(i,j)  = min( WM2(i+1,j), WM2(i,j-1), min_u WM(i,u-1)+WM(u,j), X+2c )
WM(i,j)   = min( stem+c, WM(i+1,j), WM(i,j-1), WM2(i,j) )
```
Cierre V(i,j) = `ml_a`+c+`end(i,j)` + mínimo de:
- Sin coaxial: `WM2(i+1,j-1)`; `WM2(i+2,j-1)`+d3; `WM2(i+1,j-2)`+d5; `WM2(i+2,j-2)`+tmm. El par se pasa invertido (j,i).
- Coaxial, con acumuladores de las filas a = i+1 e i+2:
```
FB[a][x][b] = min_{k, s[k]=x} V(a,k)+end+c+WM(k+1,b)
RB[a][x][b] = min_{k, s[k]=x} WM(a,k-1)+V(k,b)+c     // end se suma al leer
FM[a][b]    = min_k M(a,k)+c+WM(k+2,b)
RM[a][b]    = min_k WM(a,k-2)+M(k,b)+c
1) FB[i+1][x][j-1]+plano   2) RB[i+1][x][j-1]+plano
3) FB[i+2][·][j-2]+mm(j,i) 4) RB[i+2][·][j-2]+mm(j,i)
5) FM[i+2][j-1]            6) RM[i+1][j-2]
```
Exterior: `w[j] = min(w[j-1], w[i]+stem(i,j-1), w[i]+X(i,j-1))`, sin c.

Coste esperado (estimación): O(n³) con ~5 pasadas en vez de 2; 400 nt MFE +10-25 %; con alternativas en paralelo de 3,8 s a ~1 s; 3000 nt no debería superar los 64 s actuales. Memoria ARN: 5 `Tri` (~90 MB a 3000 nt). Sin prueba de que acierte más pares: no prometer un porcentaje.

## Tareas (todas en `src/analysis/fold.rs` salvo A6)

**A1. Rendimiento sin cambiar resultados.** Partición por empuje: al fijar `WM(i,u-1)`, sumar la fila `WM(u,·)` sobre `split_row[j]`; saturar a `INF` lo que pase de `INF/2`. Alternativas con `std::thread::scope` y `available_parallelism`, recogidas en el orden de las hélices; con 0-1 hélices, en serie. `fn push_min(dst: &mut [i32], src: &[i32], add: i32)`; `Tri::row(&self, i) -> &[i32]`. Tests: `push_min_keeps_inf_unreachable`, `parallel_alternatives_keep_order`; `dna_folds_are_pinned` y `rna_folds_are_pinned` pasan SIN tocarlos. El progreso solo lo publica la primera MFE.

**A2. Energías y oráculo.** `fn coax_flush(p, s, a, b) -> i32`; `fn coax_mm(p, s, i, j) -> i32`. Oráculo solo en tests: `fn best_stacking(p, s, helices, closed) -> i32` que enumera todas las configuraciones. Tests: `nndb_multibranch_example_picks_configuration_seven` (`UUAGAAAACGCAAAAGAGGUCCAAAAGA`, cierre (0,27), ramas (3,8), (10,15), (21,26): c1 = −290, c3 = −490, c5 = −390, c7 = −590, c8 = −580); `nndb_exterior_example_uses_flush_coax` (`UUAAAAAGAAAACCUGGAAAACG`, ramas (1,6), (7,12), (16,21): −370; sin coaxial −260); `nndb_coax_flush_example` (AU→CG = −220 con tabla de 1 decimal; la web da −2,24); `nndb_coax_mismatch_example` (AU con GG = −290); `coax_mm_wc_and_gu_bonus`. Verifica cada número contra las páginas de NNDB antes de fijarlo.

**A3. d3 y WM2 en el DP.** `stem`, `WM2`, los 4 cierres sin coaxial, el exterior y su traceback (`Task::Wm2`). Solo ARN; el ADN no cambia. Tests: `d3_never_counts_a_base_twice`; adaptar `exterior_dangles_lower_the_dg_of_a_two_hairpin_rna` (ahora min(d3, d5), no la suma). Regenerar `rna_folds_are_pinned` solo tras pasar el test de A4.

**A4. Coaxial en el DP (la delicada).** `X`, `M`, `struct CoaxRows { fb: [Vec<i32>;4], rb: [Vec<i32>;4], fm: Vec<i32>, rm: Vec<i32> }` (dos filas vivas), los 6 cierres, el exterior y `Task::Coax(i,j)`; el traceback rebusca k en O(n) con las mismas funciones. Test clave: `rna_mfe_energy_equals_brute_force_rescoring` (200 secuencias de 30 a 90 nt: ΔG del DP = suma de bucles con `best_stacking`, sin asimetría ni strain; exigir que aparezcan multibucles y los dos tipos de coaxial). `designed_rna_multiloops_match_the_oracle` (3, 4 y 5 ramas con huecos 0, 1, 2, con `PairMask` como en el test de ADN). Si no pasa, no regenerar los pines.

**A5. Asimetría y strain.** `fn multiloop_extra(p, n, pairs) -> i32`: 91·min(2, media de |hueco izq. − hueco der.|) + 314 si hay 3 hélices y menos de 2 bases libres. Se aplica a la MFE y a las alternativas ANTES de ordenar y de cortar por `DELTA_WINDOW`. Si la mejor queda por encima de 0, devolver la cadena abierta con ΔG 0. Tests: `average_asymmetry_matches_the_nndb_example` (media 3,0 limitada a 2; iniciación 8,55), `strain_only_for_three_way_with_under_two_unpaired`, `positive_rescored_fold_returns_open_chain`, `mfe_is_first`.

**A6. Medir y documentar.** Repetir `fold_3000_nt_timing` añadiendo ARN de 3000 nt. `alt_len_limit(Rna)`: mantener 400; bajar a 350 solo si pasa de 4,5 s. Actualizar `docs/phase10-rna-params.md`, `docs/phase17-primary-data-plan.md` (errata −5,9), `CLAUDE.md` y el aviso de `src/ui/structure_page.rs` (~líneas 89-90; sus tests buscan «coaxial»: cambiarlos). `shortcut:` que quedan: asimetría y strain tras el DP (con >400 nt solo corrigen el ΔG de una estructura); coaxial solo entre hélices adyacentes con 0 o 1 bases en medio (regla de NNDB); fuera el motivo GU especial, sales, ΔH, pseudonudos.

# PLAN B: coordenadas

## Qué falla de verdad
- Mapa lineal (`src/ui/mapview.rs`): ~35 líneas con `as f32`, ~25 son posiciones, casi todas `x_of(pos as f32 + shift)`. `view_start` es f32: por encima de 2²⁴ bases se pierden bases enteras. `x_of` ya resta el origen visible: basta restar en f64.
- Mapa circular: no hace falta; solo cambia la línea que asigna `view_start`.
- Vista Secuencia: el límite son los píxeles de alto (~13 Mb con 80 bases por fila y ~100 px por bloque), así que el aviso de 16,7 Mb puede llegar tarde. Arreglo: `block_top` en f64 y convertir tras sumar `rect.min.y`.
- Gráficas, minimapa y SVG: no se tocan (el minimapa ya usa f64).

## Tareas
**B1. Mapa.** `src/ui/mapview.rs`, `src/ui/seqview.rs`, `src/session/grsx.rs`. `view_start: f64` en `SeqViewState` y `WorkspaceState` (`zoom` sigue f32; el `.grsx` guarda un número, los antiguos se leen igual, sin subir versión). En `show_linear`: `n_f`, `span`, `visible_start`, `shifts` en f64; `let x_of = |p: f64| left + (width as f64 * (p - visible_start) / span) as f32;`; `base_at` en f64. Tocar `zoom_by`, el centrado de `seqview.rs` (~1146) y la barra de desplazamiento (~1008-1034). Extraer `fn map_x(left: f32, width: f32, start: f64, span: f64, pos: f64) -> f32`. Tests: `map_x_separates_adjacent_bases_at_250_mb`, `zoom_by_keeps_the_centre_above_f32_limit`, `old_f32_view_start_still_loads`.

**B2. Vista Secuencia.** `src/ui/sequence_viewer.rs`, `src/ui/sequence_page.rs`. `block_top(&self, usize) -> f64` y `block_at(&self, f64)`; `hit` y `boundary` restan en f64 (llamadas en `sequence_page.rs` ~375, 411, 534, 536, 550, 935). Tests: `rows_stay_evenly_spaced_at_100_mb`, `hit_round_trips_block_top_at_100_mb`. Si aparece un snapshot nuevo fallando, revertir B2 y dejar B1.

**B3. Aviso.** `src/ui/seqview.rs`: sustituir `F32_COORD_LIMIT` por `SCROLL_COORD_LIMIT = 50_000_000` con texto nuevo (el desplazamiento de la vista Secuencia va a saltos). `shortcut: el offset de ScrollArea de egui es f32: a unos 50 Mb avanza de 4 en 4 px; paginar por tramos si alguien trabaja con cromosomas`. Adaptar `a_sequence_over_the_f32_limit_warns_on_open` y `CLAUDE.md`. Sustituido por la fase 19 (`docs/phase19-virtual-scroll-plan.md`): el aviso y el límite se eliminaron.

Riesgo de snapshots bajo, no nulo (milésimas de píxel; vigilar `sequence_map_*`, `sequence_text_compact_*`, `sequence_es_light`, `map_panels_*`): la lista de fallos de `ui_tests` debe ser la misma antes y después.
