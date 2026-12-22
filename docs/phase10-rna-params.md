# Parámetros de ARN (Turner 2004) leídos de NNDB, 2026-12-18

Fuente: Nearest Neighbor Database, https://rna.urmc.rochester.edu/NNDB/ (Turner 2004). La web no declara licencia ni
términos; solo pide citar a Mittal, Turner & Mathews (2024) *J. Mol. Biol.* 168549 y Turner & Mathews (2009)
*Nucleic Acids Res.* 38:D280-D282. Los parámetros proceden de Mathews et al. 2004, *PNAS* 101:7287-7292 y Xia et al. 1998,
*Biochemistry* 37:14719-14735. **No se copia ningún fichero de ViennaRNA**: su licencia propia prohíbe redistribuir "por una
tasa", lo que no es compatible con la GPL. Sus valores solo sirvieron para contrastar los de NNDB.

Unidades: kcal/mol, ΔG°37. Ficheros leídos (todos bajo `.../NNDB/parameter_tables/turner_2004_rnastructure/`):
`turner_2004_watson_crick_stack_dg.txt`, `turner_2004_loop_dg.txt`, `turner_2004_internal_loop_dg.txt`, y las páginas
`rna_2004/rna_2004_{watson_crick_helices,hairpin_loops,internal_loops,multibranch_loops,gu_pairs}.html`.

## Apilamiento (5'-XA-3' / 3'-YB-5')

El título del bloque `AX/UY` es 5'-AX-3' / 3'-UY-5': el primer par es A·U y el segundo es X·Y. Filas = X (base 5' del
segundo par), columnas = Y (su pareja). `.` = X·Y no puede formar par. Ejemplo: bloque CX/GY, fila C, columna G =
5'-CC-3'/3'-GG-5' ... no: fila C columna G es el par C·G, es decir 5'-CC-3'/3'-GG-5' = -3.3.

```
Bloque AX/UY            Bloque CX/GY            Bloque GX/CY
      A     C     G     U     A     C     G     U     A     C     G     U
A     .     .     .  -0.9     .     .     .  -2.1     .     .     .  -2.4
C     .     .  -2.2     .     .     .  -3.3     .     .     .  -3.4     .
G     .  -2.1     .  -0.6     .  -2.4     .  -1.4     .  -3.3     .  -1.5
U  -1.1     .  -1.4     .  -2.1     .  -2.1     .  -2.2     .  -2.5     .

Bloque GX/UY            Bloque UX/AY            Bloque UX/GY
A     .     .     .  -1.3     .     .     .  -1.3     .     .     .  -1.0
C     .     .  -2.5     .     .     .  -2.4     .     .     .  -1.5     .
G     .  -2.1     .  -0.5     .  -2.1     .  -1.0     .  -1.4     .  +0.3
U  -1.4     .  +1.3     .  -0.9     .  -1.3     .  -0.6     .  -0.5     .
```

Penalización de extremo AU/GU: +0.45 por cada par AU o GU al final de una hélice (ejemplo trabajado de NNDB; la página GU
dice que GU usa el mismo parámetro). Motivo especial GU: 5'GG/3'UU se asigna a -0.5 (medido +0.5); sigue sin aplicarse (ver la fase 17).

## Iniciación de bucles (`turner_2004_loop_dg.txt`, `.` = no aplica)

```
tam  interno  bulge  hairpin
1       .      3.8     .
2       .      2.8     .
3       .      3.2    5.4
4      1.1     3.6    5.6
5      2.0     4.0    5.7
6      2.0     4.4    5.4
7      2.1     4.6    6.0
8      2.3     4.7    5.5
9      2.4     4.8    6.4
10     2.5     4.9    6.5
11     2.6     5.0    6.6
12     2.7     5.1    6.7
13     2.8     5.2    6.8
14     2.9     5.3    6.9
15     2.9     5.4    6.9
16     3.0     5.4    7.0
17     3.1     5.5    7.1
18     3.1     5.5    7.1
19     3.2     5.6    7.2
20     3.3     5.7    7.2
21     3.3     5.7    7.3
22     3.4     5.8    7.3
23     3.4     5.8    7.4
24     3.5     5.8    7.4
25     3.5     5.9    7.5
26     3.5     5.9    7.5
27     3.6     6.0    7.5
28     3.6     6.0    7.6
29     3.7     6.0    7.6
30     3.7     6.1    7.7
```

Extrapolación (páginas de NNDB): hairpin n>9: `G(9) + 1.75·R·T·ln(n/9)`; interno n>6: `G(6) + 1.08·ln(n/6)`.

## Otros términos

- Asimetría de bucle interno: 0.6 kcal/mol por |n1-n2| (fichero `internal_loop_dg.txt`). El tope de Ninio no aparece en lo leído.
- Cierre AU/GU de bucle interno: 0.7 por cada par AU/GU que cierra (las tablas 1x1, 1x2 y 2x2 ya lo incluyen: no se
  aplica en ellas; esas tablas se añadieron en la fase 17).
- Bulge de 1 nt: el par que cierra mantiene el apilamiento y no lleva penalización terminal AU/GU (NNDB).
- Multibucle: `a + b·[asimetría media, máx. 2.0] + c·[nº de hélices]` con a = 9.25, b = 0.91, c = -0.63. **VERIFICADO
  (2026-12-19) con la tabla oficial** `turner_2004_multi_branch.htm`, ΔG°37: a = +9.25±0.91, b = +0.91±0.19 (por asimetría
  media), c = −0.63±0.24 (por hélice), strain = +3.14±0.44 (bucles de 3 ramas con <2 desapareados). Se implementan a y c;
  **se omiten** el término b·asimetría media (no cabe en la recursión lineal de WM) y el strain (`shortcut:` en código).

## No incluido (versión de la fase 10, superada)

La fase 10 era un modelo reducido sin mismatches terminales, dangles, bucles especiales ni tablas 1x1/1x2/2x2 de bucles
internos. La fase 17 (siguiente sección) añadió todo eso; lo que sigue fuera está en «Sigue fuera del modelo».

## Fase 17: modelo ampliado

### Origen de los datos
Ficheros en `assets/rna/`, copiados sin modificar de NNDB (`.../NNDB/parameter_tables/turner_2004_rnastructure/`,
descargados el 2026-12-22, kcal/mol a 37 °C). Cada cabecera lleva la URL, la cita (Mittal, Turner & Mathews 2024 *J. Mol.
Biol.* 168549; Turner & Mathews 2009 *Nucleic Acids Res.* 38:D280; valores originales de Mathews et al. 2004 *PNAS*
101:7287 y Xia et al. 1998 *Biochemistry* 37:14719) y la nota de que NNDB no declara licencia:
`turner2004_stack.txt`, `_terminal_mismatch.txt`, `_dangle.txt`, `_int11.txt`, `_int21.txt`, `_int22.txt`,
`_internal_loop.txt`, `_triloop.txt`, `_tetraloop.txt`, `_hexaloop.txt`. Los lee `src/analysis/fold_tables.rs`
(`.` = infinito). Sigue sin copiarse nada de ViennaRNA.

### Orientaciones y órdenes de bloque (comprobados fichero a fichero)
Orden de pares en los índices del código: AU, CG, GC, UA, GU, UG; bases A, C, G, U.
- `stack`, `terminal_mismatch`, `int22`: los bloques vienen en el orden AU, CG, GC, **GU, UA**, UG (GU antes que UA);
  se reordenan al orden común al cargar. En `int22` esto vale tanto para el par 1 como para el par 2.
- `int11`, `int21`: los bloques ya vienen en AU, CG, GC, UA, GU, UG.
- `stack`/`terminal_mismatch`: 6 bloques 4x4, el bloque es el par exterior, filas X, columnas Y.
- `dangle`: 32 bloques de una fila; los 16 primeros son dangle 3' y los 16 siguientes 5'; bloque = base superior * 4 +
  inferior.
- `int11`: 36 bloques 4x4 (par1 * 6 + par2). `int21`: 144 bloques, índice (par1 * 4 + base extra) * 6 + par2, filas = lado
  de 1 base, columnas = lado de 2. `int22`: 36 bloques 16x16, filas X1X2 (columna izquierda) y columnas Y1Y2 (derecha).
- `triloop`/`tetraloop`/`hexaloop`: `secuencia energía`, la secuencia incluye el par de cierre.

### Qué entra en el modelo
- Hairpins: mismatch terminal, bonos UU/GA y GG del primer mismatch, tri/tetra/hexaloops especiales, cierre G·U
  especial, penalización C3 y bucle de solo C.
- Bucles internos: tablas 1x1, 2x1 y 2x2; mismatches de 1xn, 2x3 y «otros» del fichero `internal_loop`; asimetría y
  cierre AU/GU solo donde las tablas no lo incluyen ya.
- Exterior y multibucle: modelo **d2**. Cada hélice paga el mismatch terminal si hay vecino 5' y 3', el dangle si solo
  hay uno y nada si no hay ninguno; una base `N` cuenta como vecino ausente. Se calcula mirando solo los vecinos
  inmediatos de cada rama, sin decidir un reparto global.
- Multibucle: a = 9.25 y c = -0.63 por hélice más los dangles/mismatches anteriores.

### Oráculos NNDB usados en los tests de `fold.rs`
- Horquilla 1 (-1.4; -1.35 con los stacks de 1 decimal) y horquilla 2 con bono GG (-1.9; -1.85).
- Horquilla de 6 bases todo C (2.1; 2.15) y cierre G·U especial (-4.8; -4.85).
- Bucle interno 2x2 (-1.10), 1x5 (5.1; la web redondea a +4.7) y 2x3 (1.3; la web +0.9 con los stacks).
- Multibucle de 4 ramas (`nndb_multibranch_example_picks_configuration_one`): -2.9 sin coaxial (configuración 1; la 2 da
  -1.9). Con coaxial, véase «Fase 18». (La versión inicial de este documento decía que NNDB daba -4.9: era la
  configuración 3, no el óptimo; corregido en la fase 18.)
- Dangles de NNDB (CX/G con A = -1.7, CG con A 5' = -0.2) y la comprobación de que ADN no cambia.

### Sigue fuera del modelo (tras la fase 17; superado en parte por la fase 18)
Apilamiento coaxial; reparto óptimo de dangles (d3: aquí la misma base puede contarse para dos ramas vecinas, d2);
término b·asimetría media del multibucle (+0.91); strain del multibucle (+3.14); motivo GU especial (5'GG/3'UU);
sales y otras temperaturas (no hay ΔH, solo ΔG a 37 °C); pseudonudos. El resultado sigue siendo una estimación y la UI lo
dice; cada omisión lleva un comentario `shortcut:` en `fold.rs`.

## Fase 18: multibucle completo

Hecho en `fold.rs` (`mfe_rna`; ADN sin cambios): **d3** exacto (cada base se usa una vez, por celda en el DP), **apilamiento
coaxial** plano y con mismatch entre ramas hermanas y con el par de cierre (solo hélices contiguas o con una base entre
ambas, regla de NNDB; plano = tabla de apilamiento, con mismatch = −2.1 más −0.4 si el «mismatch» podría ser WC o −0.2 si
GU), y, **tras el DP**, la **asimetría media** y el **strain**:
`multiloop_extra` = 0.91 · min(2.0, media) + 3.14 si el bucle tiene 3 hélices (la de cierre incluida) y menos de 2 bases
libres. Definición de NNDB: con las hélices del bucle en orden y los huecos de bases libres entre cada una y la siguiente
(cíclico), la asimetría de una hélice es |hueco anterior − hueco siguiente|; la media es la suma entre el número de hélices.
Se aplica a la MFE y a cada alternativa antes de ordenar y de cortar por la ventana de 5 kcal/mol; si la mejor queda por
encima de 0 se devuelve la cadena abierta con ΔG 0. Los pines de ARN se regeneraron (cada multibucle suma +1.82 o +1.21 de
asimetría).

Oráculos NNDB reales (tests): multibucle de 4 ramas `UUAGAAAACGCAAAAGAGGUCCAAAAGA`: ocho configuraciones −2.9, −1.9, −4.9,
−3.9, −3.9, −3.8, **−5.9** (configuración 7: coaxial plano H1/H4 más coaxial con mismatch H2/H3), −5.8; iniciación
9.25 + 0.91·2.0 − 0.63·4 = 8.55 («8.6»; huecos 2, 1, 5, 0, asimetría (2+1+4+5)/4 = 3.0 limitada a 2.0); total 2.7.
**Errata:** el óptimo es −5.9 (configuración 7), no −4.9 (configuración 3). Exterior `UUAAAAAGAAAACCUGGAAAACG`: la página
da −3.7 (−2.08 de coaxial plano −1.6 de dangle), el óptimo exhaustivo es −3.8 (con el dangle 3′ G de la hélice 3, −1.7).
El coaxial de las páginas usa 2 decimales en el apilamiento (−2.24), el código la tabla de 1 decimal (−2.2).

Sigue fuera: la asimetría y el strain no guían la búsqueda (con más de 400 nt, sin alternativas, solo corrigen el ΔG de la
estructura que ya eligió el DP), el motivo GU especial, sales y otras temperaturas, pseudonudos. Medido en release:
ARN 400 nt con alternativas 1.2 s (3.8 s en serie), ARN 3000 nt solo MFE 25.3 s.
