# Instrucciones para `src/analysis`

## Responsabilidad

Este módulo contiene algoritmos y análisis derivados.

Todos los resultados deben poder recalcularse desde `DocumentData`.

## Archivos

- `anneal.rs`: annealing de primers.
- `codons.rs`: codones, traducción y utilidades relacionadas.
- `digest.rs`: digestión y fragmentos.
- `gel.rs`: escaleras, agarosa, carriles y bandas.
- `genetic_code.rs`: tablas del código genético.
- `iupac.rs`: complementos y símbolos IUPAC.
- `layout.rs`: disposición de carriles y anotaciones.
- `orf.rs`: búsqueda de ORFs.
- `orf_score.rs`: puntuación y composición de ORFs.
- `primer_design.rs`: diseño de primers.
- `restriction.rs`: enzimas, sitios y restricción.
- `search.rs`: búsqueda y marcas.
- `tails.rs`: colas de primers.
- `tm.rs`: temperatura de fusión y condiciones de PCR.

## Reglas

- Los análisis son derivados: no deben alterar `DocumentData`.
- No guardes resultados de análisis en `.grsx`.
- No utilices `display_sequence` como fuente para modificar la secuencia.
- Normaliza secuencias internamente cuando el algoritmo lo necesite.
- Conserva las mayúsculas y minúsculas originales de `Sequence.residues`.
- Usa coordenadas base 0 y rangos semiabiertos `[start, end)`.
- Devuelve errores explícitos; no uses `unwrap()` ni `expect()`.

## Pruebas

Cada algoritmo nuevo o modificado debe incluir pruebas unitarias.

Cubre al menos:

- Caso válido básico.
- Secuencia vacía.
- Secuencia circular frente a lineal cuando aplique.
- Hebras forward y reverse cuando aplique.
- Coordenadas límite.
- Entrada inválida.
- Idempotencia: repetir el análisis produce el mismo resultado.