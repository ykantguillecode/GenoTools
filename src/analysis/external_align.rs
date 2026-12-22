//! Alineadores externos opcionales (mafft, muscle, clustalo, t_coffee) que se
//! buscan en el `PATH`; no se instala ni se descarga nada.

use crate::analysis::msa::MsaInput;
use std::ffi::OsStr;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::time::{Duration, Instant};

pub struct Aligner {
    pub binary: &'static str,
    pub label: &'static str,
}

pub const ALIGNERS: [Aligner; 5] = [
    Aligner {
        binary: "mafft",
        label: "MAFFT",
    },
    Aligner {
        binary: "muscle",
        label: "MUSCLE",
    },
    Aligner {
        binary: "clustalo",
        label: "Clustal Omega",
    },
    Aligner {
        binary: "t_coffee",
        label: "T-Coffee",
    },
    Aligner {
        binary: "cap3",
        label: "CAP3",
    },
];

// shortcut: cap3 solo se detecta, no se importa (su salida .ace no es un alineamiento legible por los lectores actuales y no hay fichero de muestra); muscle se intenta con la sintaxis v5 (-align/-output) y, si falla, con la v3 (-in/-out); un proceso cada vez y tiempo máximo de 10 min
const TIMEOUT: Duration = Duration::from_secs(600);

impl Aligner {
    /// Si su salida se puede leer como alineamiento.
    pub fn importable(&self) -> bool {
        self.binary != "cap3"
    }
}

pub fn found_in_path(binary: &str) -> Option<PathBuf> {
    found_in_path_in(&std::env::var_os("PATH")?, binary)
}

/// Como `found_in_path` pero con el valor de `PATH` explícito (testeable sin
/// tocar el entorno global).
pub fn found_in_path_in(path_var: &OsStr, binary: &str) -> Option<PathBuf> {
    let names: &[String] = &[binary.to_owned(), format!("{binary}.exe")];
    std::env::split_paths(path_var)
        .flat_map(|dir| names.iter().map(move |name| dir.join(name)))
        .find(|candidate| is_executable(candidate))
}

fn is_executable(path: &Path) -> bool {
    let Ok(meta) = path.metadata() else {
        return false;
    };
    if !meta.is_file() {
        return false;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        meta.permissions().mode() & 0o111 != 0
    }
    #[cfg(not(unix))]
    {
        true
    }
}

struct TempDir(PathBuf);

impl TempDir {
    fn new() -> Result<Self, String> {
        static COUNTER: AtomicU64 = AtomicU64::new(0);
        let dir = std::env::temp_dir().join(format!(
            "genotools-align-{}-{}",
            std::process::id(),
            COUNTER.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&dir).map_err(|e| e.to_string())?;
        Ok(Self(dir))
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Ejecuta el alineador sobre `inputs` y devuelve `(nombre, secuencia con
/// huecos)` en el orden de entrada. Si `cancel` se activa, mata el proceso.
pub fn run(
    aligner: &Aligner,
    inputs: &[MsaInput],
    cancel: &AtomicBool,
) -> Result<Vec<(String, String)>, String> {
    run_in(
        &std::env::var_os("PATH").unwrap_or_default(),
        aligner,
        inputs,
        cancel,
    )
}

fn run_in(
    path_var: &OsStr,
    aligner: &Aligner,
    inputs: &[MsaInput],
    cancel: &AtomicBool,
) -> Result<Vec<(String, String)>, String> {
    if !aligner.importable() {
        return Err(trf!(
            "{} output cannot be imported.",
            "La salida de {} no se puede importar.",
            aligner.label
        ));
    }
    let program = found_in_path_in(path_var, aligner.binary).ok_or_else(|| {
        trf!(
            "{} not found in PATH",
            "{} no está en el PATH",
            aligner.label
        )
    })?;
    let dir = TempDir::new()?;
    // Nombres neutros: los programas recortan o alteran los nombres largos.
    let mut fasta = String::new();
    for (index, input) in inputs.iter().enumerate() {
        fasta.push_str(&format!(">s{index}\n{}\n", input.sequence));
    }
    std::fs::write(dir.0.join("in.fasta"), fasta).map_err(|e| e.to_string())?;

    let attempts: &[&[&str]] = match aligner.binary {
        "mafft" => &[&["--quiet", "--auto", "in.fasta"]],
        "muscle" => &[
            &["-align", "in.fasta", "-output", "out.fasta"],
            &["-in", "in.fasta", "-out", "out.fasta"],
        ],
        "clustalo" => &[&["-i", "in.fasta", "-o", "out.fasta", "--force"]],
        _ => &[&["-in", "in.fasta", "-output=fasta_aln", "-outfile=out.fasta"]],
    };
    let out = dir.0.join("out.fasta");
    let mut last_error = String::new();
    for args in attempts {
        let _ = std::fs::remove_file(&out);
        let mut command = Command::new(&program);
        command.args(*args).current_dir(&dir.0).stdin(Stdio::null());
        command.stderr(Stdio::null());
        if aligner.binary == "mafft" {
            let file = std::fs::File::create(&out).map_err(|e| e.to_string())?;
            command.stdout(Stdio::from(file));
        } else {
            command.stdout(Stdio::null());
        }
        match exec(&mut command, cancel) {
            Ok(()) => {
                last_error.clear();
                break;
            }
            Err(error) => {
                if cancel.load(Ordering::Relaxed) {
                    return Err(error);
                }
                last_error = error;
            }
        }
    }
    if !last_error.is_empty() {
        return Err(last_error);
    }

    let text = std::fs::read_to_string(&out).map_err(|e| e.to_string())?;
    let parsed = crate::formats::alignment::parse(&text).map_err(|e| e.to_string())?;
    let mut rows: Vec<Option<(String, String)>> = vec![None; inputs.len()];
    for (name, sequence) in parsed {
        let index = name
            .split_whitespace()
            .next()
            .and_then(|id| id.strip_prefix('s'))
            .and_then(|n| n.parse::<usize>().ok())
            .filter(|&n| n < inputs.len());
        match index {
            Some(index) => rows[index] = Some((inputs[index].name.clone(), sequence)),
            None => return Err(trf!("Unexpected row “{}”.", "Fila inesperada «{}».", name)),
        }
    }
    rows.into_iter().collect::<Option<Vec<_>>>().ok_or_else(|| {
        tr!(
            "The aligner dropped some sequences.",
            "El alineador omitió secuencias."
        )
        .to_owned()
    })
}

/// Lanza el proceso y espera con `try_wait`; cancelación y plazo matan al hijo.
fn exec(command: &mut Command, cancel: &AtomicBool) -> Result<(), String> {
    let mut child = command.spawn().map_err(|e| e.to_string())?;
    let started = Instant::now();
    loop {
        match child.try_wait().map_err(|e| e.to_string())? {
            Some(status) if status.success() => return Ok(()),
            Some(status) => {
                return Err(trf!(
                    "The aligner failed ({}).",
                    "El alineador falló ({}).",
                    status
                ));
            }
            None => {}
        }
        if cancel.load(Ordering::Relaxed) {
            let _ = child.kill();
            let _ = child.wait();
            return Err(tr!("Cancelled.", "Cancelado.").to_owned());
        }
        if started.elapsed() > TIMEOUT {
            let _ = child.kill();
            let _ = child.wait();
            return Err(tr!(
                "The aligner exceeded the 10-minute limit.",
                "El alineador superó el límite de 10 minutos."
            )
            .to_owned());
        }
        std::thread::sleep(Duration::from_millis(50));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::SeqKind;

    fn temp(name: &str) -> PathBuf {
        let dir =
            std::env::temp_dir().join(format!("genotools-ea-test-{}-{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[cfg(unix)]
    fn fake(dir: &Path, name: &str, body: &str) {
        use std::os::unix::fs::PermissionsExt;
        let path = dir.join(name);
        std::fs::write(&path, format!("#!/bin/sh\n{body}\n")).unwrap();
        std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o755)).unwrap();
    }

    fn inputs() -> Vec<MsaInput> {
        ["ACGT", "ACGA"]
            .iter()
            .enumerate()
            .map(|(i, s)| MsaInput {
                name: format!("seq {i}"),
                sequence: (*s).to_owned(),
                kind: SeqKind::Dna,
            })
            .collect()
    }

    #[cfg(unix)]
    #[test]
    fn found_in_path_detects_a_program_in_a_temporary_path() {
        let dir = temp("found");
        fake(&dir, "mafft", "true");
        std::fs::write(dir.join("muscle"), "not executable").unwrap();
        let path = std::env::join_paths([&dir]).unwrap();
        assert_eq!(found_in_path_in(&path, "mafft"), Some(dir.join("mafft")));
        assert_eq!(found_in_path_in(&path, "muscle"), None);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn a_missing_aligner_is_reported_as_missing() {
        let dir = temp("missing");
        let path = std::env::join_paths([&dir]).unwrap();
        assert_eq!(found_in_path_in(&path, "clustalo"), None);
        let error = run_in(&path, &ALIGNERS[2], &inputs(), &AtomicBool::new(false)).unwrap_err();
        assert!(error.contains("not found in PATH") || error.contains("no está en el PATH"));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn external_rows_become_an_msa_result() {
        let rows = crate::formats::alignment::parse(">a\nAC-GT\n>b\nACAGT\n").unwrap();
        let rows = rows
            .into_iter()
            .map(|(name, sequence)| crate::analysis::msa::MsaRow { name, sequence })
            .collect();
        let result = crate::analysis::msa::from_aligned(rows, SeqKind::Dna).unwrap();
        assert_eq!(result.rows.len(), 2);
        assert_eq!(result.rows[0].sequence, "AC-GT");
    }

    #[cfg(unix)]
    #[test]
    fn a_fake_aligner_runs_and_keeps_input_names_and_cleans_up() {
        let dir = temp("fake");
        fake(&dir, "mafft", "cat \"$3\"");
        let path = std::env::join_paths([&dir]).unwrap();
        let rows = run_in(&path, &ALIGNERS[0], &inputs(), &AtomicBool::new(false)).unwrap();
        assert_eq!(rows[1], ("seq 1".to_owned(), "ACGA".to_owned()));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[cfg(unix)]
    #[test]
    fn muscle_falls_back_to_the_v3_syntax() {
        let dir = temp("muscle");
        // v5 syntax (-align) fails; v3 (-in/-out) copies the input.
        fake(
            &dir,
            "muscle",
            "[ \"$1\" = \"-in\" ] || exit 1\ncp \"$2\" \"$4\"",
        );
        let path = std::env::join_paths([&dir]).unwrap();
        let rows = run_in(&path, &ALIGNERS[1], &inputs(), &AtomicBool::new(false)).unwrap();
        assert_eq!(rows.len(), 2);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn cap3_is_not_importable() {
        assert!(!ALIGNERS[4].importable());
        let error = run(&ALIGNERS[4], &inputs(), &AtomicBool::new(false)).unwrap_err();
        assert!(error.contains("CAP3"));
    }

    #[cfg(unix)]
    #[test]
    #[ignore = "lento: lanza sleep y lo cancela"]
    fn cancelling_an_external_run_kills_the_child() {
        let cancel = std::sync::Arc::new(AtomicBool::new(false));
        let flag = cancel.clone();
        let handle = std::thread::spawn(move || {
            std::thread::sleep(Duration::from_millis(200));
            flag.store(true, Ordering::Relaxed);
        });
        let started = Instant::now();
        let result = exec(Command::new("sleep").arg("30"), &cancel);
        handle.join().unwrap();
        assert!(result.is_err());
        assert!(started.elapsed() < Duration::from_secs(5));
    }
}
