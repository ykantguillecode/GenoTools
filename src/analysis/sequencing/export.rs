//! Export functions for sequencing reports.

use crate::analysis::sequencing::{SequencingReport, SequencingWarning};

/// Export report to Markdown.
pub fn to_markdown(report: &SequencingReport) -> String {
    let mut out = String::new();

    out.push_str(&trf!(
        "# Sequencing report: {}\n\n",
        "# Informe de secuenciación: {}\n\n",
        report.dataset_name
    ));

    // Warnings
    if !report.warnings.is_empty() {
        out.push_str(tr!("## ⚠️ Warnings\n\n", "## ⚠️ Advertencias\n\n"));
        for w in &report.warnings {
            match w {
                SequencingWarning::CycleLimitExceeded {
                    max_tracked,
                    actual_max,
                } => {
                    out.push_str(&trf!("- Reads are longer than the tracked cycle limit ({max_tracked}). Maximum observed length: {actual_max} bp. Extra cycles count towards the global totals but are not shown in the per-position charts.\n", "- Lecturas más largas que el límite de ciclos monitorizados ({max_tracked}). Longitud máxima observada: {actual_max} pb. Los ciclos adicionales se incluyen en los totales globales pero no en los gráficos por posición.\n"));
                }
                SequencingWarning::FileSkipped { path, reason } => {
                    out.push_str(&trf!(
                        "- Skipped {}: {reason}\n",
                        "- Se omitió {}: {reason}\n",
                        path.file_name().unwrap_or_default().to_string_lossy()
                    ));
                }
                SequencingWarning::PairFailed {
                    forward,
                    reverse,
                    reason,
                } => {
                    out.push_str(&trf!(
                        "- No consensus for pair {} / {}: {reason}\n",
                        "- Sin consenso para la pareja {} / {}: {reason}\n",
                        forward.display(),
                        reverse.display()
                    ));
                }
                SequencingWarning::ConsensusSkipped { reason } => {
                    out.push_str(&trf!(
                        "- No consensus: {reason}\n",
                        "- Sin consenso: {reason}\n"
                    ));
                }
                SequencingWarning::ConsensusPartial { used, sampled } => {
                    out.push_str(&trf!(
                        "- The consensus matches {} of {} sampled reads ({:.0}%); the rest may be another locus, contamination or failed reads.\n",
                        "- El consenso coincide con {} de {} lecturas muestreadas ({:.0}%); el resto puede ser otro locus, contaminación o lecturas fallidas.\n",
                        used,
                        sampled,
                        *used as f32 * 100.0 / *sampled as f32
                    ));
                }
            }
        }
        out.push('\n');
    }

    // Dataset summary
    out.push_str(tr!("## Dataset summary\n\n", "## Resumen del dataset\n\n"));
    out.push_str(&trf!(
        "- **Files analyzed**: {}\n",
        "- **Archivos analizados**: {}\n",
        report.files.len()
    ));
    out.push_str(&trf!(
        "- **Total reads**: {}\n",
        "- **Lecturas totales**: {}\n",
        report.totals.reads
    ));
    out.push_str(&trf!(
        "- **Total bases**: {}\n",
        "- **Bases totales**: {}\n",
        report.totals.bases
    ));
    out.push_str(&trf!(
        "- **Minimum length**: {} bp\n",
        "- **Longitud mínima**: {} pb\n",
        report.totals.min_length
    ));
    out.push_str(&trf!(
        "- **Maximum length**: {} bp\n",
        "- **Longitud máxima**: {} pb\n",
        report.totals.max_length
    ));
    out.push_str(&trf!(
        "- **Mean length**: {:.1} bp\n",
        "- **Longitud media**: {:.1} pb\n",
        report.totals.mean_length
    ));
    out.push_str(&trf!(
        "- **Median length**: {} bp\n",
        "- **Longitud mediana**: {} pb\n",
        report.median_length()
    ));
    out.push_str(&trf!(
        "- **GC content**: {:.2}%\n",
        "- **Contenido GC**: {:.2}%\n",
        report.totals.gc_fraction * 100.0
    ));
    out.push_str(&trf!(
        "- **N bases**: {:.2}%\n",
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
    out.push_str(&trf!(
        "- **Mean quality (Phred)**: {:.1}\n",
        "- **Calidad media (Phred)**: {:.1}\n",
        report.totals.mean_q
    ));
    out.push_str(&trf!(
        "- **Mean fidelity**: {:.4}%\n",
        "- **Fidelidad media**: {:.4}%\n",
        report.totals.mean_fidelity * 100.0
    ));
    out.push_str(&trf!(
        "- **Expected errors**: {:.2}\n\n",
        "- **Errores esperados**: {:.2}\n\n",
        report.totals.estimated_errors
    ));

    // Per-file table
    out.push_str(tr!("## Files analyzed\n\n", "## Archivos analizados\n\n"));
    out.push_str(tr!(
        "| File | Reads | Bases | Mean length | GC % | Q30 % |\n",
        "| Archivo | Lecturas | Bases | Long. media | GC % | Q30 % |\n"
    ));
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

    if let Some(consensus) = &report.consensus {
        out.push_str(tr!(
            "## Consensus sequence\n\n",
            "## Secuencia consenso\n\n"
        ));
        out.push_str(&trf!(
            "- **Length**: {} bp\n",
            "- **Longitud**: {} pb\n",
            consensus.length
        ));
        if consensus.kit_removed
            && let Some(kit) = &consensus.kit_trim
        {
            out.push_str(&trf!(
                "- **Removed**: {}\n",
                "- **Eliminado**: {}\n",
                kit.summary()
            ));
        }
        out.push_str("\n```\n");
        out.push_str(&consensus.to_fasta(&format!("{}_consensus", report.dataset_name)));
        out.push_str("```\n\n");
    }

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
                count: 0,
            },
            length_histogram: Histogram {
                bins: vec![0; 101],
                count: 100,
            },
            gc_histogram: Histogram {
                bins: vec![0; 101],
                count: 100,
            },
            warnings: vec![],
            consensus: None,
            reads: Vec::new(),
            paired_consensuses: Vec::new(),
        }
    }

    #[test]
    fn test_to_markdown() {
        let report = make_test_report();
        let md = to_markdown(&report);
        assert!(md.contains("# Sequencing report: test"));
        assert!(md.contains("test"));
        assert!(md.contains("100"));
        assert!(md.contains("Q30"));
    }

    #[test]
    fn markdown_has_the_consensus() {
        let mut report = make_test_report();
        report.consensus = Some(crate::analysis::sequencing::report::ConsensusSequence {
            sequence: "ACGT".to_string(),
            length: 4,
            quality: vec![30.0; 4],
            confidence: vec![1.0; 4],
            coverage: vec![1; 4],
            ambiguities: vec!['A', 'C', 'G', 'T'],
            reads_used: 1,
            reads_sampled: 1,
            kit_trim: None,
            kit_removed: false,
        });

        assert!(to_markdown(&report).contains(">test_consensus\nACGT"));
    }

    #[test]
    fn test_cycles_to_csv() {
        let report = make_test_report();
        let csv = cycles_to_csv(&report);
        assert!(csv.contains("cycle,reads"));
        assert!(csv.contains("1,100,25,25,25,25,0,0"));
    }
}
