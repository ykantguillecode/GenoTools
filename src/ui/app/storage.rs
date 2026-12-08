use super::*;

pub(super) const RECENT_FILES: &str = "recent_files.txt";
pub(super) const RECENT_PROJECTS: &str = "recent_projects.txt";
pub(super) const RECENT_SESSIONS: &str = "recent_sessions.txt";

pub(super) fn read_project_files(folder: &Path) -> Result<Vec<(PathBuf, bool)>, String> {
    let entries = std::fs::read_dir(folder).map_err(|error| {
        trf!(
            "Could not read {}: {error}",
            "No se pudo leer {}: {error}",
            folder.display()
        )
    })?;
    let mut files = Vec::new();

    for entry in entries {
        let entry = entry.map_err(|error| {
            trf!(
                "Could not read an entry of {}: {error}",
                "No se pudo leer una entrada de {}: {error}",
                folder.display()
            )
        })?;
        let path = entry.path();

        let is_dir = path.is_dir();
        if (is_dir || path.is_file()) && !home::file_name(&path).starts_with('.') {
            files.push((path, is_dir));
        }
    }

    files.sort_by_key(|(path, is_dir)| (!*is_dir, home::file_name(path).to_lowercase()));
    Ok(files)
}

pub(crate) fn config_path(name: &str) -> Option<PathBuf> {
    #[cfg(not(test))]
    let directory = dirs::config_dir()?.join("genotools");
    // Los tests nunca leen ni escriben la configuración real del usuario.
    #[cfg(test)]
    let directory = std::env::temp_dir().join(format!("genotools-test-{}", std::process::id()));

    std::fs::create_dir_all(&directory).ok()?;

    Some(directory.join(name))
}

pub(super) fn parse_path_list(text: &str) -> Vec<PathBuf> {
    text.lines()
        .map(PathBuf::from)
        .filter(|path| path.exists())
        .collect()
}

pub(super) fn load_list(name: &str) -> Vec<PathBuf> {
    config_path(name)
        .and_then(|path| std::fs::read_to_string(path).ok())
        .map(|text| parse_path_list(&text))
        .unwrap_or_default()
}

pub(super) fn load_recent_sessions() -> Vec<PathBuf> {
    let mut sessions = load_list(RECENT_SESSIONS);
    sessions.retain(|path| path.exists());
    sessions.truncate(settings::current().recent_limit);
    sessions
}

pub(super) fn next_versioned_path(path: &Path) -> PathBuf {
    if !path.exists() {
        return path.to_owned();
    }
    let parent = path.parent().unwrap_or_else(|| Path::new("."));
    let stem = path
        .file_stem()
        .and_then(|value| value.to_str())
        .unwrap_or("session");
    let extension = path
        .extension()
        .and_then(|value| value.to_str())
        .unwrap_or("grsx");
    for version in 2.. {
        let candidate = parent.join(format!("{stem}-v{version}.{extension}"));
        if !candidate.exists() {
            return candidate;
        }
    }
    parent.join(format!("{stem}-v{}.{}", usize::MAX, extension))
}

pub(super) fn save_list(name: &str, list: &[PathBuf]) {
    if let Some(path) = config_path(name) {
        let text: Vec<String> = list.iter().map(|path| path.display().to_string()).collect();

        let _ = std::fs::write(path, text.join("\n"));
    }
}

/// Pone `path` al principio de una lista de recientes y la guarda en `file`.
pub(super) fn remember(list: &mut Vec<PathBuf>, path: &Path, file: &str) {
    list.retain(|candidate| candidate != path);
    list.insert(0, path.to_owned());
    list.truncate(settings::current().recent_limit);
    save_list(file, list);
}

pub(super) fn recovery_path() -> Option<PathBuf> {
    config_path("recovery.grsx")
}

pub(super) fn with_session_extension(path: &mut PathBuf) {
    if path
        .extension()
        .and_then(|extension| extension.to_str())
        .map(|extension| extension.eq_ignore_ascii_case("grsx"))
        != Some(true)
    {
        path.set_extension("grsx");
    }
}
