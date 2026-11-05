# Instrucciones para `src/formats`

## Responsabilidad

Este módulo lee secuencias externas en FASTA y GenBank.

No guarda sesiones `.grsx` ni realiza exportaciones.

## Archivos

- `fasta.rs`: lectura de FASTA.
- `genbank.rs`: lectura de GenBank.
- `mod.rs`: tipos y utilidades comunes.

## Reglas

- Convierte los archivos externos a los tipos de `src/model`.
- Conserva la información que el formato pueda representar.
- No inventes anotaciones, primers ni condiciones de PCR.
- Devuelve errores claros cuando el formato sea inválido.
- No uses `unwrap()` en E/S o parseo.
- No trates la importación como un guardado completo.

## Errores que evitar

- No dependas de `src/ui` ni de `eframe`.
- No modifiques `DocumentData` como efecto secundario de una lectura.
- No asumas que un archivo FASTA contiene anotaciones o primers.