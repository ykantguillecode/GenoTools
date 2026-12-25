//! Carpeta de configuración del usuario.

use std::path::{Path, PathBuf};

/// Ruta de `name` dentro de la carpeta de configuración (se crea si falta).
pub fn config_path(name: &str) -> Option<PathBuf> {
    #[cfg(not(any(test, feature = "test-support")))]
    let directory = {
        let base = dirs::config_dir()?;
        migrate_legacy_dir(&base.join("genotools"), &base.join("salas"));
        base.join("salas")
    };
    // Los tests nunca leen ni escriben la configuración real del usuario.
    #[cfg(any(test, feature = "test-support"))]
    let directory = std::env::temp_dir().join(format!("salas-test-{}", std::process::id()));

    std::fs::create_dir_all(&directory).ok()?;

    Some(directory.join(name))
}

/// Copia la carpeta del nombre anterior (GenoTools) a la nueva si esta aún no existe.
/// No borra la vieja ni pisa nada; si falla, se ignora (la app arranca con valores por defecto).
#[cfg_attr(any(test, feature = "test-support"), allow(dead_code))]
fn migrate_legacy_dir(old: &Path, new: &Path) {
    if new.exists() || !old.is_dir() {
        return;
    }
    let _ = copy_dir(old, new);
}

fn copy_dir(from: &Path, to: &Path) -> std::io::Result<()> {
    std::fs::create_dir_all(to)?;
    for entry in std::fs::read_dir(from)? {
        let entry = entry?;
        let target = to.join(entry.file_name());
        if entry.file_type()?.is_dir() {
            copy_dir(&entry.path(), &target)?;
        } else if !target.exists() {
            std::fs::copy(entry.path(), &target)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("salas-config-{}-{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn migrates_old_directory_once_and_keeps_it() {
        let base = tmp("migrate");
        let (old, new) = (base.join("genotools"), base.join("salas"));
        std::fs::create_dir_all(old.join("features")).unwrap();
        std::fs::write(old.join("settings.json"), "a").unwrap();
        std::fs::write(old.join("features/f.json"), "b").unwrap();
        migrate_legacy_dir(&old, &new);
        assert_eq!(
            std::fs::read_to_string(new.join("settings.json")).unwrap(),
            "a"
        );
        assert_eq!(
            std::fs::read_to_string(new.join("features/f.json")).unwrap(),
            "b"
        );
        assert!(old.join("settings.json").exists());
        // Segunda llamada: ya existe, no vuelve a copiar.
        std::fs::remove_file(new.join("settings.json")).unwrap();
        migrate_legacy_dir(&old, &new);
        assert!(!new.join("settings.json").exists());
    }

    #[test]
    fn does_not_touch_existing_new_directory() {
        let base = tmp("existing");
        let (old, new) = (base.join("genotools"), base.join("salas"));
        std::fs::create_dir_all(&old).unwrap();
        std::fs::create_dir_all(&new).unwrap();
        std::fs::write(old.join("settings.json"), "old").unwrap();
        std::fs::write(new.join("settings.json"), "new").unwrap();
        migrate_legacy_dir(&old, &new);
        assert_eq!(
            std::fs::read_to_string(new.join("settings.json")).unwrap(),
            "new"
        );
    }

    #[test]
    fn works_without_old_directory() {
        let base = tmp("none");
        migrate_legacy_dir(&base.join("genotools"), &base.join("salas"));
        assert!(!base.join("salas").exists());
    }
}
