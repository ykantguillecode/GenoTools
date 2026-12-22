# Multibucle de ADN con la Tabla S2 exacta (plan de Opus; no se commitea)

Archivo: `src/analysis/fold.rs`. Tabla S2 (SantaLucia & Hicks 2004, suplemento), ΔG°37, se suma +2.6; filas h = hélices incluida la de cierre, columnas u = bases sin aparear 0..6:
h=3: 2.0 0.6 0.8 1.0 1.2 1.4 1.6 | h=4: -1.0 -0.4 0.0 0.4 0.8 1.2 1.6 | h=5: 2.0 1.0 1.2 1.4 1.6 1.8 2.0 | h=6: 2.0 1.2 1.4 1.6 1.8 2.0 2.2 | h=7: 2.0 1.4 1.6 1.8 2.0 2.2 2.4.

## 0. La tabla se descompone en cuatro casos (verificado celda a celda)
- h = 3, 5, 6, 7 con u ≥ 1: `2.4 + 0.2h + 0.2u` (el lineal actual ml_a=2.4, ml_b=0.2, ml_c=0.2).
- h = 4 con u ≥ 1: `-0.8 + 0.4u` + 2.6 = `1.8 + 0.4u`.
- u = 0: 2.0 + 2.6 = 4.6 para h ≠ 4; -1.0 + 2.6 = 1.6 para h = 4.
- El comentario actual de fold.rs "+1.4" sobre la columna 0 es erróneo: la columna 0 queda por encima del ajuste +1.6, +1.2, +1.0, +0.8 (h = 3, 5, 6, 7).
Energías en 0.01 kcal/mol a 37 °C: h≠4,u=0: 460; h≠4,u≥1: 240+20h+20u; h=4,u=0: 160; h=4,u≥1: min(180+40u, lineal) (cruce exacto en u = 7).
Extrapolación declarada con `// shortcut:`: u > 6 sigue lineal (+0.2/base; h=4 +0.4/base hasta u=7), sin Jacobson-Stockmayer porque un log en u obliga a llevar u exacto en el estado del DP; h > 7 sigue +0.2/hélice con u ≥ 1 y u = 0 queda plano en 2.0 (+2.6). Riesgo declarado junto a las constantes: la tabla es "preliminary" y su fila h = 4 es negativa con u = 0, así que el MFE favorecerá uniones de 4 vías compactas; se reproduce tal como está publicada.

## 1. Diseño (solo ADN; el ARN queda byte a byte igual, `ml_s2: None`)
Constantes nuevas junto a ML_A_37: `ML_TIGHT_37 = 2.0+2.6`, `ML_FOUR_TIGHT_37 = -1.0+2.6`, `ML_FOUR_37 = -0.8+2.6`, `ML_FOUR_FREE_37 = 0.4`. Las tres lineales se quedan.
`struct MlS2 { tight: i32, four_tight: i32, four: i32, four_free: i32 }` (Clone, Copy); `Params.ml_s2: Option<MlS2>` (`Some` en `Params::dna` con `units(CONST*scale)`, `None` en `Params::rna`).
Familia de ramas exactas: `struct Branches { free: i32, open_last: bool, x: Vec<Tri> }` con `new(n, free, slots, open_last)` y `fill(&mut self, v:&Tri, row:&[usize], i, j)`. x[k](a,b) = mínimo con exactamente k+1 ramas (pares de V) en [a,b]; si `open_last`, el último índice es "k+1 o más"; `free` = coste por base libre fuera de ramas, INF = ramas contiguas sin bases libres.
Recurrencias: `x0(i,j) = min(V(i,j), x0(i+1,j)+free, x0(i,j-1)+free)`; `xk(i,j) = min(xk(i+1,j)+free, min_m V(i,m)+rest)`, k≥1, con m sobre `row` (los m<j con V(i,m)<INF) y `rest = x[k-1](m+1,j)` (o min(x[k-1],x[k]) si open_last y k es el último). Un solo recorrido de m actualiza todos los k. Comprobar SIEMPRE `rest < INF` antes de sumar (V es negativo: INF+V parecería finito).
Dos instancias, solo ADN: `tight = Branches::new(n, INF, 4, true)` (1,2,3 ramas exactas y 4 o más) y `four = Branches::new(n, four_free, 3, false)`.
Matriz `split: Tri` (solo ADN) = `C(i,j) = min_u wm(i,u-1)+wm(u,j)`, que el bucle de bifurcación de WM ya calcula: guardarla antes de combinarla con los otros términos de `w`. WM no cambia en ninguna especie.
Cierre de V(i,j) en ADN, sustituyendo el cierre lineal actual solo cuando `ml_s2` es `Some`:
```
gap   = min_{u in i+2..j-1} wm(i+1,u-1)+wm(u+1,j-1) (ambas <INF) + c
loose = min(split(i+2,j-1)+c, split(i+1,j-2)+c, gap) + ml_a + ml_b + end(i,j)
tight_ = min(tight.x1(i+1,j-1), tight.x3(i+1,j-1)) + s2.tight     // 2 ramas interiores o 4 o más
four0  = tight.x2(i+1,j-1) + s2.four_tight                        // h = 4, u = 0
four_  = four.x2(i+1,j-1)  + s2.four                              // h = 4, 0.4 por base dentro
```
(`loose` cubre los casos con u≥1 porque la base libre está en i+1, en j-1 o en un hueco entre ramas; el mínimo de los cuatro da exactamente la tabla.) `tight` y `four` no suman `end()` por rama (en ADN vale 0; dejarlo comentado).

## 2. Traceback
Sacar `Task` al nivel del módulo: `enum Fam { Tight, Four }` y `enum Task { V(usize,usize), Wm(usize,usize), Split(usize,usize), Br(Fam,usize,usize,usize) }`. Para `Task::V` en ADN, tras horquilla e interior, probar en este orden con la misma aritmética del cálculo y quedarse con el primero que coincida con el objetivo: (1) tight x1 o x3 → `Br(Tight,1|3,i+1,j-1)`, (2) four0 → `Br(Tight,2,..)`, (3) four → `Br(Four,2,..)`, (4) split izquierdo `Split(i+2,j-1)`, (5) split derecho `Split(i+1,j-2)`, (6) gap: buscar u y apilar `Wm(i+1,u-1)` y `Wm(u+1,j-1)`. `Split(a,b)`: buscar u con wm(a,u)+wm(u+1,b)==split(a,b) y apilar `Wm, Wm`. `Br(f,k,a,b)`: k=0: si V(a,b) coincide → `V(a,b)`, si no x0(a+1,b)+free o x0(a,b-1)+free; k≥1: si free<INF y xk(a+1,b)+free coincide → `Br(f,k,a+1,b)`; si no, buscar m con V(a,m)<INF y V(a,m)+rest==objetivo, apilar `V(a,m)` y `Br(f,k-1|k,m+1,b)` según qué término de rest dio el mínimo. `Task::Wm` no cambia. Cada `expect` con su propio mensaje.

## 3. Coste (estimado 1.5-1.8× en ADN, ARN 1.0×; memoria: 8 `Tri` extra, +5.8 MB a 600 nt, ~+144 MB a 3000 nt)
Medir primero (T1) y después (T3). Si el DNA de 600 nt se vuelve ≥1.3× más lento, `alt_len_limit(DNA) = floor50(600·(t_antes/t_después)^(1/3))` (p. ej. 500 si 1.7×); el límite de ARN (400) debe seguir por debajo del de ADN (test `rna_alt_limit_is_lower_and_fold_respects_each`). Hecho para los comentarios: los 13.4 s son ARN de 600 nt en release; el ADN de 600 nt tardó 4.2 s (docs/phase10-structure-spec.md:154); el `shortcut:` de la línea ~18 debe separarse por especie. Si algún día la medición pasa de 3×: alternativa (mantener el DP lineal y aplicar la tabla solo al re-puntuar) con límites explícitos.

## 4. Tests (en `fold.rs::tests`)
Ayudantes solo de test: `fn ml_s2_energy(p:&Params,h:usize,u:usize)->i32` (forma cerrada de la sección 0), `fn eval_dg(p,s,pairs,ml:impl Fn(usize,usize)->i32)->i32` (energía de una estructura anidada bucle a bucle sin el DP: horquilla, `interior()`, multibucle `ml(h,u)` + end(); exterior: suma de end()), `const S2:[[f64;7];5]` con las cinco filas literales.
- `rna_folds_are_pinned`: 2-3 ARN aleatorios de 80 nt (`rich`) cuyo MFE contiene multibucle; fijar dG y dot-bracket de todas las alternativas, escrito sobre el código ACTUAL (T1).
- `dna_mfe_energy_equals_rescoring_of_its_structure`: ~30 ADN aleatorios de 60-120 nt con todas sus alternativas: `f.dg*100 == eval_dg(..)`; exigir al menos un multibucle h=4 y uno h≠4 en el conjunto. T1 con el lineal; T2 con `ml_s2_energy`.
- `multiloop_energy_is_table_s2_for_every_cell`: las 35 celdas, `ml_s2_energy(p,h,u) == ((S2[h-3][u]+2.6)*100).round()` (sustituye a `multiloop_energy_matches_table_s2_cells_with_unpaired_bases`).
- `four_helix_row_is_the_most_favorable`: u en 0..=5, h=4 estrictamente por debajo de h=3 y h=5; con u=6, h=4 iguala a h=3 (1.6).
- `multiloop_beyond_the_table_follows_the_declared_rule`: u de 7 a 12: +20 por base; h=4 coincide con el lineal desde u=7; h=8 = h=7+20 con u≥1 y 460 con u=0; monótono en u.
- `designed_multiloops_fold_with_the_table_energy`: (h,u) en (3,0),(3,3),(4,0),(4,2),(5,0),(5,1); tallo de cierre `GGGGGG…CCCCCC`, ramas `CGCGC TTTT GCGCG`, bases libres `A`; un `PairMask` que prohíba todo par que no sea de la estructura diseñada y llamar a `mfe` directo; exigir los pares diseñados y dG = stacks + horquillas (eval_dg sin multibucle) + S2 + 2.6.
- `dna_folds_are_pinned`: regenerar SOLO la entrada "1" (su MFE tiene un multibucle h=4 con u=6; −3.02 debería pasar a −3.22 si la estructura no cambia). Las demás no deben cambiar; si cambian, deben explicarse con un multibucle h=4 o sin bases libres, si no es un bug.
- ARN: `rna_multiloop_uses_the_nndb_table_a_and_c` y el resto sin tocar.

## 5. Tareas
T1 red de seguridad sin cambiar el modelo (eval_dg, rna_folds_are_pinned, dna_mfe_energy_equals_rescoring con el lineal `ml=|h,u| p.ml_a+p.ml_b*h+p.ml_c*u`, medir 600 nt ADN y 400 nt ARN con `nice cargo test --release -j2 fold_3000_nt_timing -- --ignored --nocapture --test-threads=1`). T2 la tabla dentro del DP (constantes, MlS2, Branches, split, cierre ADN, traceback, re-puntuador a ml_s2_energy, tests, regenerar entrada "1", corregir el "+1.4", los dos shortcut y el comentario de riesgo h=4). T3 coste y documentación (re-medir, ajustar `alt_len_limit` ADN si ≥1.3×, actualizar doc y shortcut por especie, CLAUDE.md línea 34: "(tabla exacta; u > 6 y h > 7 extrapolados linealmente, declarado)", rustfmt solo fold.rs, `git diff --stat`).
