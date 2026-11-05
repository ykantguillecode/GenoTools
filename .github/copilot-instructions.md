# Instrucciones generales para GitHub Copilot

## Proyecto

**gene-rs** es una aplicación de escritorio en Rust para editar y analizar secuencias biológicas.

Usa Rust, `eframe`/`egui`, `serde`/`serde_json`, `zip`, `rfd` e `image`.

## Comandos obligatorios

Antes de dar por terminado cualquier cambio, ejecuta:

```bash
cargo fmt
cargo check
cargo test
```

Para ejecutar la aplicación:

```bash
cargo run
```

Para ejecutar las pruebas de sesiones:

```bash
cargo test session::
```

## Reglas esenciales

- `DocumentData` es la única fuente de verdad del contenido científico.
- Los análisis, digestiones, ORFs, carriles y `display_sequence` son datos derivados y reconstruibles.
- Nunca guardes datos derivados como contenido original.
- Las coordenadas de anotaciones son base 0 y los rangos son semiabiertos: `[start, end)`.
- `Primer.sequence` contiene la secuencia completa 5′→3′, incluida la cola.
- `Primer.tail_len` indica cuántas bases iniciales son cola.
- La exportación FASTA/GenBank no equivale a guardar una sesión `.grsx`.
- No uses `unwrap()` ni `expect()` en E/S, serialización, ZIP o apertura de archivos.
- Devuelve errores con contexto: ruta, entrada y causa.
- Mantén compatibilidad hacia atrás en `.grsx`; usa `#[serde(default)]` para campos opcionales nuevos.
- No amplíes el alcance sin necesidad.

## Instrucciones por módulo

Consulta el `copilot-instructions.md` del módulo antes de modificarlo:

- `src/analysis/copilot-instructions.md`
- `src/formats/copilot-instructions.md`
- `src/model/copilot-instructions.md`
- `src/services/copilot-instructions.md`
- `src/session/copilot-instructions.md`
- `src/ui/copilot-instructions.md`

## Prioridad actual

Fase 1: flujo de documentos, guardado y recuperación.

Prioriza:

1. Completar **Save All**.
2. Mejorar el tratamiento de errores de guardado.
3. Duplicar documento.
4. Abrir selección en nueva pestaña.
5. Crear documento a partir de una selección.
6. Mantener sesiones recientes.
7. Avisar al exportar cuando se pierdan datos.