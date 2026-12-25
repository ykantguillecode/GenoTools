//! Gestión de sesiones `.grsx`.
//!
//! Una sesión es un archivo ZIP autocontenido.
//! Guarda los datos propiedad del usuario, no las
//! cachés de análisis ni los resultados derivados.

#[macro_use]
extern crate salas_i18n;

pub use salas_core::{analysis, export, features, formats, model, report};
pub use salas_i18n::{config, i18n, time};

pub mod container;
pub mod grsx;
pub mod load;
pub mod manifest;
mod save;

pub use load::{LoadedSession, load_session};

pub use grsx::{AncestorBlob, StoredDocument, WorkspaceState};
pub use save::{SessionSaveError, save_session};

/// Identificador actual del formato de sesión.
// el nombre del formato es histórico (proyecto GenoTools); no cambiarlo: rompería la lectura de .grsx existentes
pub const SESSION_FORMAT: &str = "genotools-session";

/// Identificador usado por versiones anteriores; se acepta al cargar para no
/// romper las sesiones `.grsx` existentes.
pub const LEGACY_SESSION_FORMAT: &str = "gene-rs-session";

/// Versión del formato de sesión.
pub const SESSION_FORMAT_VERSION: u32 = 1;

/// Extensión canónica de las sesiones.
pub const SESSION_EXTENSION: &str = "grsx";

/// Nombre del manifiesto dentro del contenedor.
pub const MANIFEST_ENTRY: &str = "manifest.json";

/// Directorio interno de documentos.
pub const DOCUMENTS_DIR: &str = "documents";

/// Prefijo de los documentos individuales.
pub const DOCUMENT_PREFIX: &str = "document-";

/// Directorio interno de ancestros (documentos cerrados del árbol de historial).
pub const ANCESTORS_DIR: &str = "ancestors";

/// Prefijo de los ancestros individuales.
pub const ANCESTOR_PREFIX: &str = "ancestor-";

/// Extensión de los documentos JSON.
pub const DOCUMENT_EXTENSION: &str = "json";
