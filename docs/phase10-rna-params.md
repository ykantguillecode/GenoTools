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
dice que GU usa el mismo parámetro). Motivo especial GU: 5'GG/3'UU se asigna a -0.5 (medido +0.5); no se aplica (reducido).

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
  aplica en ellas, y aquí no se implementan esas tablas).
- Bulge de 1 nt: el par que cierra mantiene el apilamiento y no lleva penalización terminal AU/GU (NNDB).
- Multibucle: `a + b·[asimetría media, máx. 2.0] + c·[nº de hélices]` con a = 9.25, b = 0.91, c = -0.63. **VERIFICADO
  (2026-12-19) con la tabla oficial** `turner_2004_multi_branch.htm`, ΔG°37: a = +9.25±0.91, b = +0.91±0.19 (por asimetría
  media), c = −0.63±0.24 (por hélice), strain = +3.14±0.44 (bucles de 3 ramas con <2 desapareados). Se implementan a y c;
  **se omiten** el término b·asimetría media (no cabe en la recursión lineal de WM) y el strain (`shortcut:` en código).

## No incluido en el modelo reducido

Mismatches terminales, extremos colgantes (dangling), triloops/tetraloops/hexaloops especiales, tablas 1x1/1x2/2x2 de
bucles internos, mismatches de bucles internos 2x3 y otros, y el motivo GU especial. El resultado es una estimación y la UI
lo dice. Cada omisión lleva un comentario `shortcut:` en el código.
