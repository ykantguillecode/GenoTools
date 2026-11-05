# Instrucciones para `src/services`

## Responsabilidad

Este módulo contiene servicios externos o auxiliares.

Actualmente incluye:

- `blast.rs`: integración o preparación para BLAST.
- `mod.rs`: tipos, errores y utilidades comunes.

No debe contener lógica de interfaz, serialización de sesiones ni algoritmos científicos centrales.

## Arquitectura

Los servicios son adaptadores entre `gene-rs` y recursos externos.

```text
src/ui o src/analysis
        │
        ▼
src/services
        │
        ▼
Recurso externo
```

Un servicio puede:

- Preparar una solicitud.
- Enviar una consulta.
- Validar y normalizar una respuesta.
- Devolver un resultado tipado.

Un servicio no debe:

- Modificar `DocumentData` directamente.
- Guardar o cargar sesiones `.grsx`.
- Renderizar interfaz.
- Almacenar estado global mutable.
- Convertir una respuesta externa en la fuente de verdad del documento.

## Reglas de diseño

- Mantén los servicios independientes de `src/ui`, `eframe` y `egui`.
- Usa tipos de `src/model` como entrada o salida cuando tenga sentido.
- Devuelve resultados estructurados, no cadenas sin procesar.
- Devuelve errores explícitos con contexto: URL, operación, código HTTP y causa.
- No uses `unwrap()` ni `expect()` en red, E/S, JSON o parseo.
- Valida toda respuesta externa antes de utilizarla.
- No introduzcas secretos, claves API, tokens ni URLs privadas en el código.
- Usa configuración, variables de entorno o un archivo de configuración del usuario para credenciales.
- No bloquees la interfaz con operaciones largas; usa tareas, canales o ejecución asíncrona cuando sea necesario.

## BLAST

`blast.rs` debe tratar BLAST como un servicio externo.

Una consulta debe separar claramente:

```text
Entrada del usuario
├── Secuencia
├── Base de datos
├── Parámetros de búsqueda
└── Límites de resultados

Solicitud al servicio
├── URL o comando
├── Cabeceras
├── Cuerpo o parámetros
└── Tiempo límite

Respuesta validada
├── Estado
├── Identificadores
├── Alineamientos
├── Puntuaciones
└── Metadatos
```

No conviertas automáticamente una respuesta BLAST en anotaciones de `DocumentData`.

Si se desea crear una anotación a partir de un resultado, debe ser una acción explícita del usuario y debe pasar por el flujo normal de edición del documento.

## Errores y límites

- Establece tiempos límite para solicitudes de red.
- Limita el tamaño de las respuestas aceptadas.
- Rechaza respuestas vacías, malformadas o con un esquema inesperado.
- Proporciona mensajes útiles al usuario sin exponer detalles internos ni credenciales.
- Registra errores con contexto suficiente para depurar, pero sin incluir secretos.

## Pruebas

Cubre al menos:

- Construcción correcta de la solicitud.
- Respuesta válida.
- Respuesta vacía.
- Respuesta malformada.
- Error de red o tiempo límite.
- Rechazo de resultados inválidos.
- No filtración de secretos en mensajes de error.

Para pruebas de red, usa un servidor local de prueba, un trait de transporte inyectable o fixtures de respuesta. No dependas de servicios externos reales en `cargo test`.