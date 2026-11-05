# Instrucciones para `src/ui`

## Responsabilidad

Este módulo contiene la interfaz, el estado de trabajo y la coordinación de los datos derivados.

No debe duplicar la lógica científica de `src/analysis`.

## Archivos principales

- `app.rs`: ventana principal, pestañas, acciones y ciclo de la aplicación.
- `seqview.rs`: `Document`, estado de vista, derivados y reconstrucción de análisis.
- `mapview.rs`: mapa lineal y circular.
- `sequence_page.rs`: vista y edición de secuencia.
- `primers_page.rs`: gestión y visualización de primers.
- `digest_ui.rs`: enzimas, digestión y gel.
- `home.rs`: pantalla inicial, panel de proyecto y acciones globales.
- `titlebar.rs`: barra de título, menús y acciones de aplicación.
- `tabs.rs`: pestañas de documentos.
- `search_bar.rs`: búsqueda dentro del documento.
- `feature_menu.rs`: menú contextual de anotaciones.
- `window_frame.rs`: marco personalizado de ventana.

## `Document`

`Document` combina:

```rust
pub data: DocumentData
pub view: SeqViewState
pub(crate) derived: DocumentDerived
pub history: History
pub storage: DocumentStorage
```

- `data` es la fuente de verdad.
- `view` contiene el estado de trabajo.
- `derived` es reconstruible.
- `history` contiene el historial de ediciones.
- `storage` contiene rutas de procedencia, guardado y exportación.

## Reglas

- `DocumentDerived` debe poder reconstruirse desde `DocumentData`.
- `display_sequence` es una representación visual: anotaciones originales primero y predicciones después.
- Nunca uses `display_sequence` como fuente para guardar o modificar la secuencia.
- No guardes datos derivados en `.grsx`.
- Una exportación FASTA/GenBank no debe marcar el documento como guardado.
- Una exportación no debe establecer `DocumentStorage::save_path`.
- Una exportación debe actualizar `DocumentStorage::export_path`.
- `Document::mark_saved()` solo debe llamarse tras un guardado nativo completo correcto o al cargar una referencia guardada válida.

## Errores que evitar

- No implementes `Debug` automáticamente en tipos que contienen `Document`.
- No mezcles lógica de análisis con lógica de renderizado.
- No uses `unwrap()` en rutas de E/S o apertura de archivos.
- No añadas estado persistente a `SeqViewState` sin decidir si debe restaurarse en `.grsx`.