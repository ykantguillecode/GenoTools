# Instrucciones para `src/session`

## Responsabilidad

Este módulo implementa el formato nativo `.grsx`.

Una sesión es un ZIP autocontenido:

```text
mi-sesion.grsx
├── manifest.json
└── documents/
    ├── document-0000.json
    ├── document-0001.json
    └── document-0002.json
```

## Archivos

- `container.rs`: contenedor ZIP, lectura genérica y escritura incremental.
- `grsx.rs`: representación serializada y validación de cada documento.
- `load.rs`: carga transaccional de sesiones.
- `manifest.rs`: manifiesto versionado y orden de documentos.
- `save.rs`: escritura atómica de sesiones.
- `tests.rs`: pruebas de integración del formato.

## Reglas

- Guarda `DocumentData`, metadatos de procedencia y estado de trabajo opcional.
- No guardes `DocumentDerived`, ORFs calculados, digestiones, carriles ni resultados de búsqueda.
- `Sequence.warnings` no debe serializarse.
- La escritura debe ser atómica: archivo temporal y después reemplazo del destino.
- La lectura debe validar toda la sesión antes de devolver documentos.
- Si una sesión es inválida, no devuelvas documentos parciales.
- `SessionReader` debe ser genérico sobre `Read + Seek`, no depender exclusivamente de `File`.
- Mantén compatibilidad con sesiones antiguas mediante `#[serde(default)]`.

## Errores que evitar

- No reexportes el mismo tipo dos veces desde `src/session/mod.rs`.
- No asumas la API de `zip`: `ZipArchive::by_name` devuelve `Result`; `ZipWriter::finish` devuelve el escritor subyacente.
- No uses `unwrap()` en E/S, ZIP o serialización.
- No confundas `super` dentro de `mod tests`: apunta al módulo padre inmediato.
- No uses `unwrap_err()` sobre `Result<LoadedSession, _>` en pruebas: requiere que `LoadedSession` implemente `Debug`.

## Pruebas obligatorias

- Ida y vuelta completa.
- Preservación de primers, colores y colas.
- Preservación de anotaciones y topología.
- Exclusión de advertencias temporales.
- Rechazo de coordenadas inválidas.
- Rechazo de rutas ZIP peligrosas.
- Normalización de condiciones de PCR inválidas.
- Escritura atómica.
- Apertura transaccional.