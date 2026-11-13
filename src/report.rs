use std::io;
use std::path::{Path, PathBuf};

use crate::model::provenance::PrimerRef;
use crate::model::{DocumentData, Provenance, SeqKind};

pub fn markdown(data: &DocumentData) -> String {
    let sequence = &data.sequence;
    let mut output = String::new();
    output.push_str(&format!("# {}\n\n", sequence.name));
    if !sequence.description.is_empty() {
        output.push_str(&format!("{}\n\n", sequence.description));
    }
    output.push_str("## Sequence\n\n");
    output.push_str(&format!("- Type: {}\n", sequence.kind.label()));
    output.push_str(&format!("- Topology: {}\n", sequence.topology.label()));
    output.push_str(&format!(
        "- Length: {} {}\n",
        sequence.len(),
        sequence.kind.unit()
    ));
    if matches!(sequence.kind, SeqKind::Dna | SeqKind::Rna) {
        output.push_str(&format!(
            "- GC content: {:.2}%\n",
            gc_content(&sequence.residues)
        ));
    }
    output.push_str(&format!("- Annotations: {}\n\n", sequence.features.len()));

    if sequence.features.is_empty() {
        output.push_str("## Annotations\n\nNone.\n\n");
    } else {
        output.push_str("## Annotations\n\n");
        for feature in &sequence.features {
            let ranges = feature
                .ranges
                .iter()
                .map(|range| format!("[{}, {})", range.start, range.end))
                .collect::<Vec<_>>()
                .join(", ");
            output.push_str(&format!(
                "- **{}** ({}, strand {}, coordinates {})\n",
                feature.name,
                feature.kind,
                feature.strand.symbol(),
                ranges
            ));
        }
        output.push('\n');
    }

    output.push_str("## Primers\n\n");
    if data.primers.is_empty() {
        output.push_str("None.\n\n");
    } else {
        for primer in &data.primers {
            let color = primer
                .color
                .map(|rgb| format!("#{:02X}{:02X}{:02X}", rgb[0], rgb[1], rgb[2]))
                .unwrap_or_else(|| "automatic".to_owned());
            output.push_str(&format!(
                "- **{}**: `{}`; tail length {}; color {}\n",
                primer.name, primer.sequence, primer.tail_len, color
            ));
        }
        output.push('\n');
    }

    output.push_str("## PCR conditions\n\n");
    output.push_str(&format!(
        "- Oligo concentration: {} nM\n",
        data.reaction.oligo_nm
    ));
    output.push_str(&format!(
        "- Monovalent salt: {} mM\n",
        data.reaction.mono_mm
    ));
    output.push_str(&format!("- Magnesium: {} mM\n", data.reaction.mg_mm));
    output.push_str(&format!("- dNTP: {} mM\n\n", data.reaction.dntp_mm));

    if let Some(provenance) = &data.provenance {
        output.push_str(&provenance_markdown(provenance));
    }

    if sequence.warnings.is_empty() {
        output.push_str("## Warnings\n\nNone.\n");
    } else {
        output.push_str("## Warnings\n\n");
        for warning in &sequence.warnings {
            output.push_str(&format!("- {warning}\n"));
        }
    }
    output
}

fn provenance_markdown(provenance: &Provenance) -> String {
    let mut output = String::from("## Provenance\n\n");

    match provenance {
        Provenance::Pcr(pcr) => {
            output.push_str("- Method: PCR\n");

            output.push_str(&format!(
                "- Created: {} (gene-rs {})\n",
                pcr.created_at, pcr.application,
            ));

            output.push_str(&format!(
                "- Template: **{}** ({}, {} bp); fingerprint `{}`\n",
                pcr.template.name,
                pcr.template.topology.label(),
                pcr.template.length,
                pcr.template.fingerprint,
            ));

            if let Some(source) = &pcr.template.source {
                output.push_str(&format!("- Template source: `{}`\n", source.display()));
            }

            output.push_str(&primer_ref_line("Forward primer", &pcr.forward));

            output.push_str(&primer_ref_line("Reverse primer", &pcr.reverse));

            output.push_str(&format!("- Product length: {} bp\n", pcr.product_len));

            output.push_str(&format!(
                "- Parameters: max mismatches {}; 3′ window {}; \
                 max 3′ mismatches {}; exact 3′ end {}; product {}–{} bp; \
                 circular products {}\n\n",
                pcr.parameters.max_mismatches,
                pcr.parameters.three_prime_window,
                pcr.parameters
                    .max_three_prime_mismatches
                    .map(|value| value.to_string())
                    .unwrap_or_else(|| "none".to_owned()),
                if pcr.parameters.require_exact_three_prime_end {
                    "yes"
                } else {
                    "no"
                },
                pcr.parameters.min_product,
                pcr.parameters.max_product,
                if pcr.parameters.circular_products {
                    "yes"
                } else {
                    "no"
                },
            ));
        }

        Provenance::Overlap(overlap) => {
            output.push_str("- Method: Overlap extension PCR\n");

            output.push_str(&format!(
                "- Created: {} (gene-rs {})\n",
                overlap.created_at, overlap.application,
            ));

            output.push_str(&format!("- Product length: {} bp\n", overlap.product_len));

            output.push_str(&format!(
                "- Parameters: overlap {}–{} bp\n",
                overlap.parameters.min_overlap, overlap.parameters.max_overlap,
            ));

            output.push_str("- Fragments, in assembly order:\n");

            for (index, fragment) in overlap.fragments.iter().enumerate() {
                output.push_str(&format!(
                    "  {}. **{}** ({}, {} bp, {}, overlap with previous {} bp); \
                     fingerprint `{}`\n",
                    index + 1,
                    fragment.name,
                    fragment.topology.label(),
                    fragment.length,
                    fragment.orientation.label(),
                    fragment.overlap_with_previous,
                    fragment.fingerprint,
                ));

                if let Some(source) = &fragment.source {
                    output.push_str(&format!("     Source: `{}`\n", source.display()));
                }
            }

            if !overlap.designed_junctions.is_empty() {
                output.push_str("- Designed junctions:\n");

                for junction in &overlap.designed_junctions {
                    output.push_str(&format!(
                        "  - **{} → {}**: `{}` ({} bp), added by the right forward primer\n",
                        overlap
                            .fragments
                            .get(junction.left)
                            .map(|fragment| fragment.name.as_str())
                            .unwrap_or("?"),
                        overlap
                            .fragments
                            .get(junction.right)
                            .map(|fragment| fragment.name.as_str())
                            .unwrap_or("?"),
                        junction.sequence,
                        junction.overlap_len,
                    ));
                }
            }

            if let Some(external) = &overlap.external_primers {
                output.push_str("- External primers:\n");

                for (label, primer) in [
                    ("Forward", &external.forward),
                    ("Reverse", &external.reverse),
                ] {
                    output.push_str(&format!(
                        "  - {}: **{}** `{}` (tail {} nt, document «{}», site {} {})\n",
                        label,
                        primer.name,
                        primer.sequence,
                        primer.tail_len,
                        primer.document,
                        primer.site_start + 1,
                        primer.site_direction.symbol(),
                    ));

                    if let Some(source) = &primer.source {
                        output.push_str(&format!("     Source: `{}`\n", source.display()));
                    }
                }
            }

            output.push('\n');
        }

        Provenance::Unknown => output.push_str("- Method: unknown\n\n"),
    }

    output
}

fn primer_ref_line(label: &str, primer: &PrimerRef) -> String {
    let site = match (primer.site_start, primer.site_direction) {
        (Some(start), Some(direction)) => format!(", site {start} ({})", direction.symbol()),
        (Some(start), None) => format!(", site {start}"),
        _ => String::new(),
    };

    format!(
        "- {}: **{}** `{}` (tail {} nt{}, {} mismatch(es))\n",
        label,
        primer.name,
        primer.sequence,
        primer.tail_len,
        site,
        primer.mismatches.len(),
    )
}

pub fn gc_content(residues: &str) -> f64 {
    if residues.is_empty() {
        return 0.0;
    }
    let gc = residues
        .bytes()
        .filter(|base| matches!(base.to_ascii_uppercase(), b'G' | b'C'))
        .count();
    (gc as f64 * 100.0) / residues.len() as f64
}

pub fn non_colliding_path(path: &Path) -> PathBuf {
    if !path.exists() {
        return path.to_owned();
    }
    let stem = path
        .file_stem()
        .and_then(|value| value.to_str())
        .unwrap_or("report");
    let extension = path
        .extension()
        .and_then(|value| value.to_str())
        .unwrap_or("md");
    for index in 2.. {
        let candidate = path
            .parent()
            .unwrap_or_else(|| Path::new("."))
            .join(format!("{stem}-{index}.{extension}"));
        if !candidate.exists() {
            return candidate;
        }
    }
    path.to_owned()
}

pub fn write_path(data: &DocumentData, path: &Path) -> io::Result<PathBuf> {
    let destination = non_colliding_path(path);
    let temporary = destination.with_file_name(format!(
        ".{}.gene-rs-report.tmp",
        destination
            .file_name()
            .and_then(|value| value.to_str())
            .unwrap_or("report")
    ));
    let result = (|| {
        std::fs::write(&temporary, markdown(data).as_bytes())?;
        std::fs::rename(&temporary, &destination)
    })();
    if result.is_err() {
        let _ = std::fs::remove_file(&temporary);
    }
    result.map(|()| destination)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::primer::Primer;
    use crate::model::provenance::{
        OverlapDesignedJunction, OverlapFragmentRef, OverlapParameters, OverlapProvenance,
        PcrParameters, PcrProvenance, TemplateRef,
    };
    use crate::model::{Feature, Sequence, Strand, Topology};
    use std::path::PathBuf;
    use std::time::{SystemTime, UNIX_EPOCH};

    #[test]
    fn report_contains_persistent_content_but_not_runtime_warnings() {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.name = "Example".into();
        sequence.residues = "ACGT".into();
        sequence.topology = Topology::Circular;
        sequence.warnings.push("temporary".into());
        sequence.features.push(Feature {
            name: "gene".into(),
            kind: "CDS".into(),
            strand: Strand::Forward,
            ranges: crate::model::single_range(0..4),
            qualifiers: Vec::new(),
        });
        let mut data = DocumentData::new(sequence);
        data.primers.push(Primer {
            name: "P1".into(),
            sequence: "GGACGT".into(),
            tail_len: 2,
            color: Some([1, 2, 3]),
        });
        let report = markdown(&data);
        assert!(report.contains("Example"));
        assert!(report.contains("GC content: 50.00%"));
        assert!(report.contains("tail length 2"));
        assert!(report.contains("temporary"));
    }

    #[test]
    fn report_uses_a_non_colliding_destination() {
        let directory = std::env::temp_dir().join(format!(
            "gene-rs-report-{}",
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .map(|value| value.as_nanos())
                .unwrap_or(0)
        ));
        std::fs::create_dir_all(&directory).expect("temporary test directory");
        let path = directory.join("document.md");
        std::fs::write(&path, "existing").expect("existing report");
        let data = DocumentData::new(Sequence::new_empty(SeqKind::Dna));

        let written = write_path(&data, &path).expect("report should be written");

        assert_eq!(written, directory.join("document-2.md"));
        assert_eq!(
            std::fs::read_to_string(&path).expect("existing report"),
            "existing"
        );
        assert!(written.exists());
        std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
    }

    fn provenance_document() -> DocumentData {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = "Amplicon".into();
        sequence.residues = "AAAACCCCGGGG".into();

        let mut data = DocumentData::new(sequence);

        data.provenance = Some(Provenance::Pcr(PcrProvenance {
            created_at: "2026-01-01T00:00:00Z".into(),
            application: "0.1.0".into(),
            template: TemplateRef {
                name: "Template".into(),
                topology: Topology::Linear,
                length: 12,
                source: Some(PathBuf::from("/tmp/template.gb")),
                fingerprint: "0123456789abcdef".into(),
            },
            forward: PrimerRef {
                name: "F".into(),
                sequence: "CCCC".into(),
                tail_len: 0,
                site_start: Some(4),
                site_direction: Some(Strand::Forward),
                mismatches: Vec::new(),
            },
            reverse: PrimerRef {
                name: "R".into(),
                sequence: "CCCC".into(),
                tail_len: 0,
                site_start: Some(8),
                site_direction: Some(Strand::Reverse),
                mismatches: Vec::new(),
            },
            product_len: 8,
            parameters: PcrParameters {
                max_mismatches: 0,
                three_prime_window: 5,
                max_three_prime_mismatches: Some(0),
                require_exact_three_prime_end: true,
                min_product: 1,
                max_product: 5_000,
                circular_products: false,
            },
        }));

        data
    }

    #[test]
    fn report_includes_pcr_provenance() {
        let report = markdown(&provenance_document());

        assert!(report.contains("## Provenance"));
        assert!(report.contains("- Method: PCR"));
        assert!(report.contains("Created: 2026-01-01T00:00:00Z"));
        assert!(report.contains("**Template**"));
        assert!(report.contains("/tmp/template.gb"));
        assert!(report.contains("**F**"));
        assert!(report.contains("site 4 (+)"));
        assert!(report.contains("site 8 (−)"));
        assert!(report.contains("- Product length: 8 bp"));
        assert!(report.contains("max mismatches 0"));
    }

    fn overlap_document() -> DocumentData {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = "Assembly".into();
        sequence.residues = "AAAACCCCGGGG".into();

        let mut data = DocumentData::new(sequence);

        data.provenance = Some(Provenance::Overlap(OverlapProvenance {
            created_at: "2026-01-01T00:00:00Z".into(),
            application: "0.1.0".into(),
            fragments: vec![
                OverlapFragmentRef {
                    name: "Left".into(),
                    topology: Topology::Linear,
                    length: 12,
                    source: Some(PathBuf::from("/tmp/left.gb")),
                    fingerprint: "0123456789abcdef".into(),
                    orientation: crate::analysis::overlap::Orientation::Forward,
                    overlap_with_previous: 0,
                },
                OverlapFragmentRef {
                    name: "Right".into(),
                    topology: Topology::Linear,
                    length: 12,
                    source: None,
                    fingerprint: "fedcba9876543210".into(),
                    orientation: crate::analysis::overlap::Orientation::Reverse,
                    overlap_with_previous: 4,
                },
            ],
            parameters: OverlapParameters {
                min_overlap: 4,
                max_overlap: 12,
            },
            product_len: 20,
            external_primers: None,
            designed_junctions: Vec::new(),
        }));

        data
    }

    #[test]
    fn report_includes_overlap_provenance() {
        let report = markdown(&overlap_document());

        assert!(report.contains("## Provenance"));
        assert!(report.contains("- Method: Overlap extension PCR"));
        assert!(report.contains("- Product length: 20 bp"));
        assert!(report.contains("overlap 4–12 bp"));
        assert!(report.contains("**Left**"));
        assert!(report.contains("Forward"));
        assert!(report.contains("**Right**"));
        assert!(report.contains("Reverse"));
        assert!(report.contains("overlap with previous 4 bp"));
        assert!(report.contains("/tmp/left.gb"));
    }

    #[test]
    fn report_includes_designed_junctions() {
        let mut data = overlap_document();

        if let Some(Provenance::Overlap(overlap)) = &mut data.provenance {
            overlap.designed_junctions.push(OverlapDesignedJunction {
                left: 0,
                right: 1,
                overlap_len: 4,
                sequence: "GGGG".to_owned(),
            });
        }

        let report = markdown(&data);

        assert!(report.contains("- Designed junctions:"));
        assert!(report.contains("**Left → Right**: `GGGG` (4 bp)"));
        assert!(report.contains("added by the right forward primer"));
    }

    #[test]
    fn report_without_provenance_omits_the_section() {
        let data = DocumentData::new(Sequence::new_empty(SeqKind::Dna));

        assert!(!markdown(&data).contains("## Provenance"));
    }
}
