use std::io;
use std::path::{Path, PathBuf};

use crate::model::provenance::{
    GATEWAY_BP, GATEWAY_LR, GC, GOLDEN_GATE, PrimerRef, TA, TOPO_BLUNT, TOPO_DIRECTIONAL, TOPO_TA,
};
use crate::model::{DocumentData, Provenance, SeqKind};

pub fn markdown(data: &DocumentData) -> String {
    let sequence = &data.sequence;
    let mut output = String::new();
    output.push_str(&format!("# {}\n\n", sequence.name));
    if !sequence.description.is_empty() {
        output.push_str(&format!("{}\n\n", sequence.description));
    }
    output.push_str(tr!("## Sequence\n\n", "## Secuencia\n\n"));
    output.push_str(&trf!("- Type: {}\n", "- Tipo: {}\n", sequence.kind.label()));
    output.push_str(&trf!(
        "- Topology: {}\n",
        "- Topología: {}\n",
        sequence.topology.label()
    ));
    output.push_str(&trf!(
        "- Length: {} {}\n",
        "- Longitud: {} {}\n",
        sequence.len(),
        sequence.kind.unit()
    ));
    if matches!(sequence.kind, SeqKind::Dna | SeqKind::Rna) {
        output.push_str(&trf!(
            "- GC content: {:.2}%\n",
            "- Contenido GC: {:.2}%\n",
            gc_content(&sequence.residues)
        ));
    }
    output.push_str(&trf!(
        "- Annotations: {}\n\n",
        "- Anotaciones: {}\n\n",
        sequence.features.len()
    ));

    if sequence.features.is_empty() {
        output.push_str(tr!(
            "## Annotations\n\nNone.\n\n",
            "## Anotaciones\n\nNinguna.\n\n"
        ));
    } else {
        output.push_str(tr!("## Annotations\n\n", "## Anotaciones\n\n"));
        for feature in &sequence.features {
            let ranges = feature
                .ranges
                .iter()
                .map(|range| format!("[{}, {})", range.start, range.end))
                .collect::<Vec<_>>()
                .join(", ");
            output.push_str(&trf!(
                "- **{}** ({}, strand {}, coordinates {})\n",
                "- **{}** ({}, hebra {}, coordenadas {})\n",
                feature.name,
                feature.kind,
                feature.strand.symbol(),
                ranges
            ));
        }
        output.push('\n');
    }

    output.push_str(tr!("## Primers\n\n", "## Primers\n\n"));
    if data.primers.is_empty() {
        output.push_str(tr!("None.\n\n", "Ninguno.\n\n"));
    } else {
        for primer in &data.primers {
            let color = primer
                .color
                .map(|rgb| format!("#{:02X}{:02X}{:02X}", rgb[0], rgb[1], rgb[2]))
                .unwrap_or_else(|| tr!("automatic", "automático").to_owned());
            output.push_str(&trf!(
                "- **{}**: `{}`; tail length {}; color {}\n",
                "- **{}**: `{}`; longitud de cola {}; color {}\n",
                primer.name,
                primer.sequence,
                primer.tail_len,
                color
            ));
        }
        output.push('\n');
    }

    output.push_str(tr!("## PCR conditions\n\n", "## Condiciones de PCR\n\n"));
    output.push_str(&trf!(
        "- Oligo concentration: {} nM\n",
        "- Concentración de oligo: {} nM\n",
        data.reaction.oligo_nm
    ));
    output.push_str(&trf!(
        "- Monovalent salt: {} mM\n",
        "- Sal monovalente: {} mM\n",
        data.reaction.mono_mm
    ));
    output.push_str(&trf!(
        "- Magnesium: {} mM\n",
        "- Magnesio: {} mM\n",
        data.reaction.mg_mm
    ));
    output.push_str(&trf!(
        "- dNTP: {} mM\n\n",
        "- dNTP: {} mM\n\n",
        data.reaction.dntp_mm
    ));

    if let Some(provenance) = &data.provenance {
        output.push_str(&provenance_markdown(provenance));
    }

    if sequence.warnings.is_empty() {
        output.push_str(tr!("## Warnings\n\nNone.\n", "## Avisos\n\nNinguno.\n"));
    } else {
        output.push_str(tr!("## Warnings\n\n", "## Avisos\n\n"));
        for warning in &sequence.warnings {
            output.push_str(&format!("- {warning}\n"));
        }
    }
    output
}

fn provenance_markdown(provenance: &Provenance) -> String {
    let mut output = String::from(tr!("## Provenance\n\n", "## Procedencia\n\n"));

    match provenance {
        Provenance::Pcr(pcr) => {
            output.push_str(tr!("- Method: PCR\n", "- Método: PCR\n"));

            output.push_str(&trf!(
                "- Created: {} (GenoTools {})\n",
                "- Creado: {} (GenoTools {})\n",
                pcr.created_at,
                pcr.application,
            ));

            output.push_str(&trf!(
                "- Template: **{}** ({}, {} bp); fingerprint `{}`\n",
                "- Plantilla: **{}** ({}, {} pb); huella `{}`\n",
                pcr.template.name,
                pcr.template.topology.label(),
                pcr.template.length,
                pcr.template.fingerprint,
            ));

            if let Some(source) = &pcr.template.source {
                output.push_str(&trf!(
                    "- Template source: `{}`\n",
                    "- Origen de la plantilla: `{}`\n",
                    source.display()
                ));
            }

            output.push_str(&primer_ref_line(
                tr!("Forward primer", "Primer directo"),
                &pcr.forward,
            ));

            output.push_str(&primer_ref_line(
                tr!("Reverse primer", "Primer inverso"),
                &pcr.reverse,
            ));

            output.push_str(&trf!(
                "- Product length: {} bp\n",
                "- Longitud del producto: {} pb\n",
                pcr.product_len
            ));

            output.push_str(&trf!("- Parameters: max mismatches {}; 3′ window {}; \
                 max 3′ mismatches {}; exact 3′ end {}; product {}–{} bp; \
                 circular products {}\n\n", "- Parámetros: desapareamientos máximos {}; ventana 3′ {}; desapareamientos 3′ máximos {}; extremo 3′ exacto {}; producto {}–{} pb; productos circulares {}\n\n",
                pcr.parameters.max_mismatches,
                pcr.parameters.three_prime_window,
                pcr.parameters
                    .max_three_prime_mismatches
                    .map(|value| value.to_string())
                    .unwrap_or_else(|| tr!("none", "ninguno").to_owned()),
                if pcr.parameters.require_exact_three_prime_end {
                    tr!("yes", "sí")
                } else {
                    "no"
                },
                pcr.parameters.min_product,
                pcr.parameters.max_product,
                if pcr.parameters.circular_products {
                    tr!("yes", "sí")
                } else {
                    "no"
                },
            ));
        }

        Provenance::Overlap(overlap) => {
            output.push_str(tr!(
                "- Method: Overlap extension PCR\n",
                "- Método: PCR por extensión de solapamiento\n"
            ));

            output.push_str(&trf!(
                "- Created: {} (GenoTools {})\n",
                "- Creado: {} (GenoTools {})\n",
                overlap.created_at,
                overlap.application,
            ));

            output.push_str(&trf!(
                "- Product length: {} bp\n",
                "- Longitud del producto: {} pb\n",
                overlap.product_len
            ));

            output.push_str(&trf!(
                "- Parameters: overlap {}–{} bp\n",
                "- Parámetros: solapamiento {}–{} pb\n",
                overlap.parameters.min_overlap,
                overlap.parameters.max_overlap,
            ));

            let method = overlap.parameters.method.label();
            let topology = if overlap.parameters.circular {
                crate::model::Topology::Circular
            } else {
                crate::model::Topology::Linear
            }
            .label();

            output.push_str(&trf!(
                "- Method: {} · Product topology: {}\n",
                "- Método: {} · Topología del producto: {}\n",
                method,
                topology,
            ));

            output.push_str(tr!(
                "- Fragments, in assembly order:\n",
                "- Fragmentos, en orden de ensamblaje:\n"
            ));

            for (index, fragment) in overlap.fragments.iter().enumerate() {
                output.push_str(&trf!("  {}. **{}** ({}, {} bp, {}, overlap with previous {} bp); \
                     fingerprint `{}`\n", "  {}. **{}** ({}, {} pb, {}, solapamiento con el anterior {} pb); huella `{}`\n",
                    index + 1,
                    fragment.name,
                    fragment.topology.label(),
                    fragment.length,
                    fragment.orientation.label(),
                    fragment.overlap_with_previous,
                    fragment.fingerprint,
                ));

                if let Some(source) = &fragment.source {
                    output.push_str(&trf!(
                        "     Source: `{}`\n",
                        "     Origen: `{}`\n",
                        source.display()
                    ));
                }
            }

            if !overlap.designed_junctions.is_empty() {
                output.push_str(tr!("- Designed junctions:\n", "- Uniones diseñadas:\n"));

                for junction in &overlap.designed_junctions {
                    output.push_str(&trf!(
                        "  - **{} → {}**: `{}` ({} bp), added by the right forward primer\n",
                        "  - **{} → {}**: `{}` ({} pb), añadido por el primer directo derecho\n",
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
                output.push_str(tr!("- External primers:\n", "- Primers externos:\n"));

                for (label, primer) in [
                    (tr!("Forward", "Directo"), &external.forward),
                    (tr!("Reverse", "Inverso"), &external.reverse),
                ] {
                    output.push_str(&trf!(
                        "  - {}: **{}** `{}` (tail {} nt, document «{}», site {} {})\n",
                        "  - {}: **{}** `{}` (cola {} nt, documento «{}», sitio {} {})\n",
                        label,
                        primer.name,
                        primer.sequence,
                        primer.tail_len,
                        primer.document,
                        primer.site_start + 1,
                        primer.site_direction.symbol(),
                    ));

                    if let Some(source) = &primer.source {
                        output.push_str(&trf!(
                            "     Source: `{}`\n",
                            "     Origen: `{}`\n",
                            source.display()
                        ));
                    }
                }
            }

            output.push('\n');
        }

        Provenance::Cloning(cloning) => {
            output.push_str(match cloning.protocol.as_deref() {
                Some(GOLDEN_GATE) => tr!(
                    "- Method: Golden Gate (Type IIS) cloning\n",
                    "- Método: clonación Golden Gate (Tipo IIS)\n"
                ),
                Some(GATEWAY_BP) => tr!(
                    "- Method: Gateway BP recombination\n",
                    "- Método: recombinación Gateway BP\n"
                ),
                Some(GATEWAY_LR) => tr!(
                    "- Method: Gateway LR recombination\n",
                    "- Método: recombinación Gateway LR\n"
                ),
                Some(TA) => tr!("- Method: TA cloning\n", "- Método: clonación TA\n"),
                Some(GC) => tr!("- Method: GC cloning\n", "- Método: clonación GC\n"),
                Some(TOPO_TA) => tr!(
                    "- Method: TOPO TA cloning\n",
                    "- Método: clonación TOPO TA\n"
                ),
                Some(TOPO_DIRECTIONAL) => tr!(
                    "- Method: Directional TOPO cloning\n",
                    "- Método: clonación TOPO direccional\n"
                ),
                Some(TOPO_BLUNT) => tr!(
                    "- Method: Blunt TOPO cloning\n",
                    "- Método: clonación TOPO de extremos romos\n"
                ),
                _ => tr!(
                    "- Method: Restriction-ligation cloning\n",
                    "- Método: clonación por restricción y ligación\n"
                ),
            });

            output.push_str(&trf!(
                "- Created: {} (GenoTools {})\n",
                "- Creado: {} (GenoTools {})\n",
                cloning.created_at,
                cloning.application,
            ));

            output.push_str(&trf!(
                "- Product length: {} bp\n",
                "- Longitud del producto: {} pb\n",
                cloning.product_len
            ));

            output.push_str(&trf!(
                "- Product topology: {}\n",
                "- Topología del producto: {}\n",
                cloning.topology.label()
            ));

            output.push_str(tr!("- Parts:\n\n", "- Partes:\n\n"));
            output.push_str(tr!(
                "| Role | Name | Topology | Length | Enzymes | Fragment | Orientation | Fingerprint |\n",
                "| Rol | Nombre | Topología | Longitud | Enzimas | Fragmento | Orientación | Huella |\n"
            ));
            output.push_str("|---|---|---|---|---|---|---|---|\n");

            let parts = std::iter::once((tr!("Vector", "Vector"), &cloning.vector)).chain(
                cloning
                    .inserts
                    .iter()
                    .map(|p| (tr!("Insert", "Inserto"), p)),
            );

            for (role, part) in parts {
                let enzymes = if part.enzymes.is_empty() {
                    "—".to_owned()
                } else {
                    part.enzymes.join(", ")
                };
                output.push_str(&format!(
                    "| {} | {} | {} | {} bp | {} | {}+{} | {} | `{}` |\n",
                    role,
                    part.name,
                    part.topology.label(),
                    part.length,
                    enzymes,
                    part.fragment_start + 1,
                    part.fragment_len,
                    part.orientation.label(),
                    part.fingerprint,
                ));
            }

            output.push('\n');

            output.push_str(tr!("- Junctions:\n", "- Uniones:\n"));

            for junction in &cloning.junctions {
                output.push_str(&trf!(
                    "  - position {}: {} ({})\n",
                    "  - posición {}: {} ({})\n",
                    junction.position + 1,
                    junction.end,
                    junction.enzymes,
                ));
            }

            if !cloning.dropped_features.is_empty() {
                output.push_str(&trf!(
                    "- Dropped features: {}\n",
                    "- Rasgos descartados: {}\n",
                    cloning.dropped_features.join(", ")
                ));
            }

            output.push('\n');
        }

        Provenance::Unknown => {
            output.push_str(tr!("- Method: unknown\n\n", "- Método: desconocido\n\n"))
        }
    }

    output
}

fn primer_ref_line(label: &str, primer: &PrimerRef) -> String {
    let site = match (primer.site_start, primer.site_direction) {
        (Some(start), Some(direction)) => trf!(
            ", site {start} ({})",
            ", sitio {start} ({})",
            direction.symbol()
        ),
        (Some(start), None) => trf!(", site {start}", ", sitio {start}"),
        _ => String::new(),
    };

    trn!(
        primer.mismatches.len(),
        "- {}: **{}** `{}` (tail {} nt{}, {} mismatch(es))\n",
        "- {}: **{}** `{}` (tail {} nt{}, {} mismatch(es))\n",
        "- {}: **{}** `{}` (cola {} nt{}, {} desapareamiento)\n",
        "- {}: **{}** `{}` (cola {} nt{}, {} desapareamientos)\n",
        label,
        primer.name,
        primer.sequence,
        primer.tail_len,
        site,
        primer.mismatches.len()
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
    crate::export::write_atomically(&destination, markdown(data).as_bytes())?;
    Ok(destination)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::primer::Primer;
    use crate::model::provenance::{
        CloningPartRef, CloningProvenance, JunctionRef, OverlapDesignedJunction,
        OverlapFragmentRef, OverlapParameters, OverlapProvenance, PcrParameters, PcrProvenance,
        TemplateRef,
    };
    use crate::model::{Feature, Sequence, Strand, Topology};
    use std::path::PathBuf;
    use std::time::{SystemTime, UNIX_EPOCH};

    #[test]
    fn report_contains_document_content_and_warnings() {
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
            "genotools-report-{}",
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
                circular: false,
                method: Default::default(),
            },
            product_len: 20,
            external_primers: None,
            designed_junctions: Vec::new(),
        }));

        data
    }

    #[test]
    fn report_mentions_the_homology_method_and_topology() {
        let mut data = overlap_document();

        if let Some(Provenance::Overlap(overlap)) = &mut data.provenance {
            overlap.parameters.circular = true;
            overlap.parameters.method = crate::analysis::overlap::HomologyMethod::NebuilderHifi;
        }

        assert!(markdown(&data).contains("- Method: NEBuilder HiFi · Product topology: circular"));

        crate::i18n::set_lang(crate::i18n::Lang::Es);
        let es = markdown(&data);
        crate::i18n::set_lang(crate::i18n::Lang::En);

        assert!(es.contains("- Método: NEBuilder HiFi · Topología del producto: circular"));
        assert!(markdown(&overlap_document()).contains("Product topology: linear"));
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
    fn report_names_the_golden_gate_method() {
        let mut data = DocumentData::new(Sequence::new_empty(SeqKind::Dna));
        let part = |name: &str| CloningPartRef {
            name: name.into(),
            topology: Topology::Linear,
            length: 40,
            source: None,
            fingerprint: "0123456789abcdef".into(),
            enzymes: vec!["BsaI".into()],
            fragment_start: 6,
            fragment_len: 30,
            orientation: crate::analysis::overlap::Orientation::Forward,
        };
        data.provenance = Some(Provenance::Cloning(CloningProvenance {
            created_at: "2026-01-01T00:00:00Z".into(),
            application: "0.1.0".into(),
            vector: part("pVec"),
            inserts: vec![part("gene")],
            junctions: Vec::new(),
            product_len: 70,
            topology: Topology::Circular,
            dropped_features: Vec::new(),
            protocol: Some(GOLDEN_GATE.into()),
        }));
        assert!(markdown(&data).contains("- Method: Golden Gate (Type IIS) cloning"));
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        let es = markdown(&data);
        crate::i18n::set_lang(crate::i18n::Lang::En);
        assert!(es.contains("- Método: clonación Golden Gate (Tipo IIS)"));
        assert!(!es.contains("Restriction-ligation"));
    }

    fn cloning_data(protocol: Option<&str>, enzymes: &[&str]) -> DocumentData {
        let part = |name: &str| CloningPartRef {
            name: name.into(),
            topology: Topology::Linear,
            length: 40,
            source: None,
            fingerprint: "0123456789abcdef".into(),
            enzymes: enzymes.iter().map(|e| e.to_string()).collect(),
            fragment_start: 6,
            fragment_len: 30,
            orientation: crate::analysis::overlap::Orientation::Forward,
        };
        let mut data = DocumentData::new(Sequence::new_empty(SeqKind::Dna));
        data.provenance = Some(Provenance::Cloning(CloningProvenance {
            created_at: "2026-01-01T00:00:00Z".into(),
            application: "0.1.0".into(),
            vector: part("pVec"),
            inserts: vec![part("gene")],
            junctions: Vec::new(),
            product_len: 70,
            topology: Topology::Circular,
            dropped_features: Vec::new(),
            protocol: protocol.map(Into::into),
        }));
        data
    }

    #[test]
    fn report_names_each_recombination_protocol() {
        let cases = [
            (
                GATEWAY_BP,
                "- Method: Gateway BP recombination",
                "- Método: recombinación Gateway BP",
            ),
            (
                GATEWAY_LR,
                "- Method: Gateway LR recombination",
                "- Método: recombinación Gateway LR",
            ),
            (TA, "- Method: TA cloning", "- Método: clonación TA"),
            (GC, "- Method: GC cloning", "- Método: clonación GC"),
            (
                TOPO_TA,
                "- Method: TOPO TA cloning",
                "- Método: clonación TOPO TA",
            ),
            (
                TOPO_DIRECTIONAL,
                "- Method: Directional TOPO cloning",
                "- Método: clonación TOPO direccional",
            ),
            (
                TOPO_BLUNT,
                "- Method: Blunt TOPO cloning",
                "- Método: clonación TOPO de extremos romos",
            ),
        ];
        for (protocol, en, es) in cases {
            let data = cloning_data(Some(protocol), &[]);
            assert!(markdown(&data).contains(&format!("{en}\n")), "{protocol}");
            crate::i18n::set_lang(crate::i18n::Lang::Es);
            let spanish = markdown(&data);
            crate::i18n::set_lang(crate::i18n::Lang::En);
            assert!(spanish.contains(&format!("{es}\n")), "{protocol}");
            assert!(!spanish.contains("Restriction-ligation"), "{protocol}");
        }
    }

    #[test]
    fn parts_without_enzymes_render_an_empty_column() {
        let report = markdown(&cloning_data(Some(GATEWAY_BP), &[]));
        assert!(report.contains("| — | 7+30 |"), "{report}");
    }

    #[test]
    fn report_lists_the_cloning_junctions() {
        let part = |name: &str| CloningPartRef {
            name: name.into(),
            topology: Topology::Linear,
            length: 40,
            source: None,
            fingerprint: "0123456789abcdef".into(),
            enzymes: vec!["EcoRI".into(), "BamHI".into()],
            fragment_start: 6,
            fragment_len: 30,
            orientation: crate::analysis::overlap::Orientation::Forward,
        };
        let mut data = DocumentData::new(Sequence::new_empty(SeqKind::Dna));

        data.provenance = Some(Provenance::Cloning(CloningProvenance {
            created_at: "2026-01-01T00:00:00Z".into(),
            application: "0.1.0".into(),
            vector: part("pVec"),
            inserts: vec![part("gene")],
            junctions: vec![
                JunctionRef {
                    position: 9,
                    end: "5' AATT".into(),
                    enzymes: "EcoRI/EcoRI".into(),
                },
                JunctionRef {
                    position: 39,
                    end: "5' GATC".into(),
                    enzymes: "BamHI/BamHI".into(),
                },
            ],
            product_len: 70,
            topology: Topology::Circular,
            dropped_features: vec!["across-cut".into()],
            protocol: None,
        }));

        let report = markdown(&data);

        assert!(report.contains("## Provenance"));
        assert!(report.contains("- Method: Restriction-ligation cloning"));
        assert!(report.contains("| Vector | pVec |"));
        assert!(report.contains("| Insert | gene |"));
        assert!(report.contains("position 10: 5' AATT (EcoRI/EcoRI)"));
        assert!(report.contains("position 40: 5' GATC (BamHI/BamHI)"));
        assert!(report.contains("- Dropped features: across-cut"));
    }

    #[test]
    fn report_without_provenance_omits_the_section() {
        let data = DocumentData::new(Sequence::new_empty(SeqKind::Dna));

        assert!(!markdown(&data).contains("## Provenance"));
    }
}
