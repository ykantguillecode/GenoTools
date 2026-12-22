//! Export functions for sequencing reports.

use crate::analysis::sequencing::report::{AssemblyReport, MappingReport, ReadTech};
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
                SequencingWarning::Shotgun { message } => {
                    out.push_str(&format!("- {message}\n"));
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

    if let Some(shotgun) = &report.shotgun {
        let f = &shotgun.filter;
        out.push_str(tr!("## Shotgun filtering\n\n", "## Filtrado shotgun\n\n"));
        out.push_str(&trf!(
            "- **Detected technology**: {}\n- **Reads kept**: {} of {}\n- **Bases kept**: {} of {}\n- {}\n\n",
            "- **Tecnología detectada**: {}\n- **Lecturas conservadas**: {} de {}\n- **Bases conservadas**: {} de {}\n- {}\n\n",
            shotgun.tech.label(),
            f.reads_kept,
            f.reads_in,
            f.bases_kept,
            f.bases_in,
            shotgun.tech.criterion()
        ));
        if let Some(m) = &shotgun.mapping {
            push_mapping(&mut out, m, shotgun.tech, f.reads_kept);
        }
        if let Some(a) = &shotgun.assembly {
            push_assembly(&mut out, a);
        }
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

/// "Mapping" section of the Markdown report: summary, thresholds and limits.
fn push_mapping(out: &mut String, m: &MappingReport, tech: ReadTech, reads_kept: u64) {
    out.push_str(&trf!(
        "## Mapping to {}\n\n",
        "## Mapeo a {}\n\n",
        m.reference_name
    ));
    out.push_str(&trf!(
        "- **Reference**: {} bp, {}\n- **Mapped reads**: {} of {} ({} ambiguous)\n- **Mean depth**: {:.1}x\n- **Coverage >= 1x**: {:.1}%\n- **Coverage >= 10x**: {:.1}%\n- **Low-coverage regions**: {}\n- **Variants listed**: {}\n",
        "- **Referencia**: {} pb, {}\n- **Lecturas mapeadas**: {} de {} ({} ambiguas)\n- **Profundidad media**: {:.1}x\n- **Cobertura >= 1x**: {:.1} %\n- **Cobertura >= 10x**: {:.1} %\n- **Regiones de baja cobertura**: {}\n- **Variantes listadas**: {}\n",
        m.reference_len,
        if m.circular { tr!("circular", "circular") } else { tr!("linear", "lineal") },
        m.mapped,
        reads_kept,
        m.ambiguous,
        m.mean_depth,
        m.breadth * 100.0,
        m.callable * 100.0,
        m.low.len(),
        m.variants.len()
    ));
    out.push_str(&format!("\n{}\n\n", tech.variant_criterion()));
    out.push_str(tr!(
        "Limits: pairs are mapped separately; indels over about 200 bp are not resolved; reads in repeats do not give reliable depth per copy; no PCR duplicate filtering. Positions are 1-based.\n",
        "Límites: las parejas se mapean por separado; los indels de más de unas 200 pb no se resuelven; las lecturas en repeticiones no dan una profundidad fiable por copia; no se filtran duplicados de PCR. Las posiciones empiezan en 1.\n"
    ));
    if m.variants_truncated {
        out.push_str(tr!(
            "\nThe variant list was truncated; the consensus is not offered.\n",
            "\nLa lista de variantes se truncó; no se ofrece el consenso.\n"
        ));
    }
    out.push('\n');
}

/// "De novo assembly" section of the Markdown report.
fn push_assembly(out: &mut String, a: &AssemblyReport) {
    out.push_str(tr!("## De novo assembly\n\n", "## Ensamblado de novo\n\n"));
    out.push_str(&trf!(
        "- **Contigs**: {}\n- **Total length**: {} bp\n- **N50**: {} bp\n- **k**: {}\n- **Minimum k-mer count**: {}\n\n",
        "- **Contigs**: {}\n- **Longitud total**: {} pb\n- **N50**: {} pb\n- **k**: {}\n- **Recuento mínimo de k-meros**: {}\n\n",
        a.contig_count,
        a.total_len,
        a.n50,
        a.k,
        a.min_count
    ));
    for (i, c) in a.contigs.iter().enumerate() {
        out.push_str(&format!(
            "- contig_{}: {} {}, {:.1}x, {}\n",
            i + 1,
            c.sequence.len(),
            tr!("bp", "pb"),
            c.depth,
            if c.circular {
                tr!("circular", "circular")
            } else {
                tr!("linear", "lineal")
            }
        ));
    }
    out.push_str(&format!("\n{}\n\n", contigs_note()));
}

/// Fixed caveat shown wherever contigs are listed.
pub fn contigs_note() -> &'static str {
    tr!(
        "Contigs are not ordered or checked against a reference.",
        "Los contigs no están ordenados ni comprobados contra una referencia."
    )
}

/// Every listed contig as FASTA, named `contig_N`.
pub fn contigs_to_fasta(a: &AssemblyReport) -> String {
    a.contigs
        .iter()
        .enumerate()
        .map(|(i, c)| format!(">contig_{}\n{}\n", i + 1, c.sequence))
        .collect()
}

/// Export the variants of a mapping to CSV (positions are 1-based; an insertion goes before `position`).
pub fn variants_to_csv(m: &MappingReport) -> String {
    let mut out = String::from(
        "position,ref,alt,depth,alt_forward,alt_reverse,frequency,strand_bias,homopolymer\n",
    );
    for v in &m.variants {
        out.push_str(&format!(
            "{},{},{},{},{},{},{:.4},{},{}\n",
            v.pos + 1,
            v.reference,
            v.alt,
            v.depth,
            v.forward,
            v.reverse,
            v.frequency,
            v.strand_bias,
            v.homopolymer
        ));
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
            shotgun: None,
        }
    }

    fn mapped_report(truncated: bool) -> SequencingReport {
        use crate::analysis::sequencing::report::{FilterStats, ShotgunReport, Variant};
        let mut report = make_test_report();
        report.shotgun = Some(ShotgunReport {
            tech: ReadTech::Short,
            filter: FilterStats {
                reads_in: 100,
                reads_kept: 90,
                bases_in: 10_000,
                bases_kept: 9_000,
            },
            mapping: Some(MappingReport {
                reference_name: "pUC19".into(),
                reference_len: 2686,
                circular: true,
                mapped: 80,
                ambiguous: 2,
                mean_depth: 12.5,
                breadth: 0.99,
                callable: 0.9,
                bin: 2,
                depth_mean: vec![12.0],
                depth_min: vec![10.0],
                low: vec![],
                variants: vec![Variant {
                    pos: 149,
                    reference: "A".into(),
                    alt: "G".into(),
                    depth: 30,
                    forward: 8,
                    reverse: 7,
                    frequency: 0.5,
                    strand_bias: false,
                    homopolymer: true,
                }],
                variants_truncated: truncated,
            }),
            assembly: None,
        });
        report
    }

    fn mapping_of(report: &SequencingReport) -> &MappingReport {
        report.shotgun.as_ref().unwrap().mapping.as_ref().unwrap()
    }

    #[test]
    fn variants_csv_is_one_based() {
        let report = mapped_report(false);
        let csv = variants_to_csv(mapping_of(&report));
        let mut lines = csv.lines();
        assert_eq!(
            lines.next(),
            Some(
                "position,ref,alt,depth,alt_forward,alt_reverse,frequency,strand_bias,homopolymer"
            )
        );
        assert_eq!(lines.next(), Some("150,A,G,30,8,7,0.5000,false,true"));
    }

    #[test]
    fn markdown_has_the_mapping_section() {
        let md = to_markdown(&mapped_report(true));
        assert!(md.contains("pUC19"));
        assert!(md.contains("Mean depth") || md.contains("Profundidad media"));
        assert!(md.contains("Q20"));
        assert!(md.contains("200 bp") || md.contains("200 pb"));
        assert!(md.contains("truncated") || md.contains("truncó"));
        assert!(!to_markdown(&make_test_report()).contains("pUC19"));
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

    #[test]
    fn contigs_fasta_has_every_listed_contig() {
        let a = crate::ui::sequencing_assembly::tests::shotgun_with_assembly()
            .assembly
            .unwrap();
        let fasta = contigs_to_fasta(&a);
        assert_eq!(fasta.matches('>').count(), 2);
        assert!(fasta.starts_with(">contig_1\nACGT"));
        assert!(fasta.contains(">contig_2\nTTGCA"));
    }

    #[test]
    fn markdown_has_the_assembly_section() {
        let mut report = make_test_report();
        report.shotgun = Some(crate::ui::sequencing_assembly::tests::shotgun_with_assembly());
        let md = to_markdown(&report);
        assert!(md.contains("## De novo assembly") || md.contains("## Ensamblado de novo"));
        assert!(md.contains("**N50**: 2000"));
        assert!(md.contains(contigs_note()));
    }
}
