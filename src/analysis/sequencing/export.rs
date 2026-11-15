//! Export functions for sequencing reports.

use std::path::Path;

use crate::analysis::sequencing::{SequencingReport, SequencingWarning};

/// Write a file atomically (write to temp, then rename).
pub fn write_atomically(path: &Path, contents: &str) -> Result<(), String> {
    let tmp_path = path.with_extension(format!(
        "{}.tmp",
        path.extension().and_then(|e| e.to_str()).unwrap_or("tmp")
    ));
    std::fs::write(&tmp_path, contents)
        .map_err(|e| format!("No se pudo escribir archivo temporal: {e}"))?;
    std::fs::rename(&tmp_path, path).map_err(|e| format!("No se pudo mover archivo: {e}"))?;
    Ok(())
}

/// Export report to Markdown.
pub fn to_markdown(report: &SequencingReport) -> String {
    let mut out = String::new();

    out.push_str(&format!(
        "# Informe de secuenciación: {}\n\n",
        report.dataset_name
    ));

    // Warnings
    if !report.warnings.is_empty() {
        out.push_str("## ⚠️ Advertencias\n\n");
        for w in &report.warnings {
            match w {
                SequencingWarning::CycleLimitExceeded {
                    max_tracked,
                    actual_max,
                } => {
                    out.push_str(&format!("- Lecturas más largas que el límite de ciclos monitorizados ({max_tracked}). Longitud máxima observada: {actual_max} bp. Los ciclos adicionales se incluyen en los totales globales pero no en los gráficos por posición.\n"));
                }
                SequencingWarning::EmptyFile { path } => {
                    out.push_str(&format!(
                        "- Archivo vacío o sin lecturas válidas: {}\n",
                        path.display()
                    ));
                }
            }
        }
        out.push('\n');
    }

    // Dataset summary
    out.push_str("## Resumen del dataset\n\n");
    out.push_str(&format!(
        "- **Archivos analizados**: {}\n",
        report.files.len()
    ));
    out.push_str(&format!(
        "- **Lecturas totales**: {}\n",
        report.totals.reads
    ));
    out.push_str(&format!("- **Bases totales**: {}\n", report.totals.bases));
    out.push_str(&format!(
        "- **Longitud mínima**: {} bp\n",
        report.totals.min_length
    ));
    out.push_str(&format!(
        "- **Longitud máxima**: {} bp\n",
        report.totals.max_length
    ));
    out.push_str(&format!(
        "- **Longitud media**: {:.1} bp\n",
        report.totals.mean_length
    ));
    out.push_str(&format!(
        "- **Longitud mediana**: {} bp\n",
        report.median_length()
    ));
    out.push_str(&format!(
        "- **Contenido GC**: {:.2}%\n",
        report.totals.gc_fraction * 100.0
    ));
    out.push_str(&format!(
        "- **Bases N**: {:.2}%\n",
        report.totals.n_fraction * 100.0
    ));
    out.push_str(&format!(
        "- **Q20**: {:.2}%\n",
        report.totals.q20_fraction * 100.0
    ));
    out.push_str(&format!(
        "- **Q30**: {:.2}%\n",
        report.totals.q30_fraction * 100.0
    ));
    out.push_str(&format!(
        "- **Calidad media (Phred)**: {:.1}\n",
        report.totals.mean_q
    ));
    out.push_str(&format!(
        "- **Fidelidad media**: {:.4}%\n",
        report.totals.mean_fidelity * 100.0
    ));
    out.push_str(&format!(
        "- **Errores esperados**: {:.2}\n\n",
        report.totals.estimated_errors
    ));

    // Per-file table
    out.push_str("## Archivos analizados\n\n");
    out.push_str("| Archivo | Lecturas | Bases | Long. media | GC % | Q30 % |\n");
    out.push_str("|---------|----------|-------|-------------|------|-------|\n");
    for f in &report.files {
        out.push_str(&format!(
            "| {} | {} | {} | {:.1} | {:.2} | {:.2} |\n",
            f.path.file_name().unwrap_or_default().to_string_lossy(),
            f.reads,
            f.bases,
            f.mean_length,
            f.gc_fraction * 100.0,
            f.q30_fraction * 100.0
        ));
    }
    out.push('\n');

    out
}

/// Export per-cycle metrics to CSV.
pub fn cycles_to_csv(report: &SequencingReport) -> String {
    let mut out = String::new();

    out.push_str("cycle,reads,A,C,G,T,N,other,mean_q,fidelity\n");

    for c in &report.cycles {
        out.push_str(&format!(
            "{},{},{},{},{},{},{},{},{:.2},{:.4}\n",
            c.cycle, c.reads, c.a, c.c, c.g, c.t, c.n, c.other, c.mean_q, c.fidelity
        ));
    }

    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::sequencing::{
        CycleMetrics, FileSummary, Histogram, SequencingReport, SequencingTotals,
    };
    use std::path::PathBuf;

    fn make_test_report() -> SequencingReport {
        SequencingReport {
            dataset_name: "test".to_string(),
            files: vec![FileSummary {
                path: PathBuf::from("test.fastq"),
                reads: 100,
                bases: 10000,
                mean_length: 100.0,
                gc_fraction: 0.5,
                q30_fraction: 0.9,
            }],
            totals: SequencingTotals {
                reads: 100,
                bases: 10000,
                min_length: 50,
                max_length: 150,
                mean_length: 100.0,
                gc_fraction: 0.5,
                n_fraction: 0.01,
                q20_fraction: 0.95,
                q30_fraction: 0.9,
                mean_q: 35.0,
                mean_fidelity: 0.999,
                estimated_errors: 10.0,
            },
            cycles: vec![
                CycleMetrics {
                    cycle: 1,
                    reads: 100,
                    a: 25,
                    c: 25,
                    g: 25,
                    t: 25,
                    n: 0,
                    other: 0,
                    mean_q: 35.0,
                    fidelity: 0.999,
                },
                CycleMetrics {
                    cycle: 2,
                    reads: 100,
                    a: 26,
                    c: 24,
                    g: 25,
                    t: 25,
                    n: 0,
                    other: 0,
                    mean_q: 34.0,
                    fidelity: 0.998,
                },
            ],
            quality_histogram: Histogram {
                bins: vec![0; 94],
                min: Some(0.0),
                max: Some(93.0),
                sum: 0.0,
                count: 0,
            },
            length_histogram: Histogram {
                bins: vec![0; 101],
                min: Some(50.0),
                max: Some(150.0),
                sum: 10000.0,
                count: 100,
            },
            gc_histogram: Histogram {
                bins: vec![0; 101],
                min: Some(0.0),
                max: Some(100.0),
                sum: 5000.0,
                count: 100,
            },
            warnings: vec![],
            consensus: None,
            paired_consensuses: Vec::new(),
        }
    }

    #[test]
    fn test_to_markdown() {
        let report = make_test_report();
        let md = to_markdown(&report);
        assert!(md.contains("Informe de secuenciación"));
        assert!(md.contains("test"));
        assert!(md.contains("100"));
        assert!(md.contains("Q30"));
    }

    #[test]
    fn test_cycles_to_csv() {
        let report = make_test_report();
        let csv = cycles_to_csv(&report);
        assert!(csv.contains("cycle,reads"));
        assert!(csv.contains("1,100,25,25,25,25,0,0"));
    }
}
