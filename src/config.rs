//! Carpeta de configuración del usuario.

use std::path::PathBuf;

/// Ruta de `name` dentro de la carpeta de configuración (se crea si falta).
pub(crate) fn config_path(name: &str) -> Option<PathBuf> {
    #[cfg(not(test))]
    let directory = dirs::config_dir()?.join("genotools");
    // Los tests nunca leen ni escriben la configuración real del usuario.
    #[cfg(test)]
    let directory = std::env::temp_dir().join(format!("genotools-test-{}", std::process::id()));

    std::fs::create_dir_all(&directory).ok()?;

    Some(directory.join(name))
}
