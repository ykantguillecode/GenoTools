# Instrucciones para `src/model`

## Responsabilidad

Este módulo define los datos persistentes del usuario.

No debe contener lógica de interfaz, E/S de archivos ni análisis derivados.

## Archivos

- `document.rs`: `DocumentData`, secuencia, primers y condiciones de PCR.
- `edit.rs`: historial y operaciones de edición.
- `primer.rs`: `Primer`, colas 5′ y colores.
- `sequence.rs`: `Sequence`, `Feature`, `Strand` y `Topology`.
- `mod.rs`: tipos comunes, incluido `SeqKind`.

## Reglas

- `DocumentData` es la única fuente de verdad del contenido científico.
- `DocumentData` contiene `sequence`, `primers` y `reaction`.
- `Sequence.residues` conserva mayúsculas y minúsculas.
- Los algoritmos pueden normalizar internamente, pero no deben modificar `residues` como efecto secundario.
- `Sequence.warnings` usa `#[serde(skip)]`; no es contenido persistente.
- Las coordenadas de `Feature` son base 0.
- Los rangos son semiabiertos: `[start, end)`.
- `Primer.sequence` contiene la secuencia completa 5′→3′, incluida la cola.
- `Primer.tail_len` indica cuántas bases iniciales son cola.
- La región de unión de un primer es `&primer.sequence[primer.tail_len..]`.
- No guardes cola y región de unión como campos separados.

## Cambios de esquema

- No añadas campos a `DocumentData` sin revisar `.grsx`, `same_content()` y la detección de cambios pendientes.
- Usa `#[serde(default)]` para campos nuevos opcionales.
- Mantén la compatibilidad con sesiones antiguas.
- Añade pruebas de ida y vuelta para cualquier cambio de serialización.

## Errores que evitar

- No introduzcas dependencias de `egui`, `eframe`, `zip` o `std::fs` en este módulo.
- No confundas una exportación FASTA/GenBank con un guardado completo.
- No uses `unwrap()` en código de producción.