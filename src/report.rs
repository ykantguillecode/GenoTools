use std::io;
use std::path::{Path, PathBuf};

use crate::model::{DocumentData, SeqKind};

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
    use crate::model::{Feature, Sequence, Strand, Topology};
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
            ranges: vec![0..4],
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
}
