//! Exportación de secuencias.
//!
//! No guarda DocumentData ni sesiones.
//! La entrada debe ser la secuencia original,
//! no la representación visual con predicciones.
//!
//!
//! Una exportación no es un guardado de sesión:
//! - No debe marcar el documento como guardado.
//! - No debe establecer `DocumentStorage::save_path`.
//! - Debe actualizar `DocumentStorage::export_path`.
//! - Debe avisar cuando no pueda conservar primers, PCR o estado de trabajo.

use std::io;
use std::path::Path;

use crate::analysis::anneal::{MatchOptions, find_matches};
use crate::formats::genbank::{feature_name, location_string};
use crate::formats::{FASTA_EXTENSIONS, GENBANK_EXTENSIONS, lowercase_extension};
use crate::model::primer::Primer;
use crate::model::{Feature, SeqKind, Sequence, Topology, single_range};

pub fn write_path(sequence: &Sequence, path: &Path) -> io::Result<()> {
    let extension = lowercase_extension(path);

    let text = match extension.as_str() {
        e if FASTA_EXTENSIONS.contains(&e) => to_fasta(sequence),

        e if GENBANK_EXTENSIONS.contains(&e) => to_genbank(sequence),

        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                trf!(
                    "Unrecognized export format: “{}”. Use GenBank or FASTA.",
                    "Formato de exportación no reconocido: \
                         «{}». Utiliza GenBank o FASTA.",
                    extension
                ),
            ));
        }
    };

    write_atomically(path, text.as_bytes())
}

/// Copia de la secuencia con cada primer como `primer_bind` en sus sitios exactos
/// (solo la región de unión, sin la cola 5′).
pub fn with_primer_features(sequence: &Sequence, primers: &[Primer]) -> Sequence {
    let exact = MatchOptions {
        max_mismatches: 0,
        three_prime_window: 0,
        max_three_prime_mismatches: None,
    };
    let n = sequence.len();
    let mut output = sequence.clone();

    for primer in primers {
        for hit in find_matches(sequence, primer.binding_region(), &exact) {
            let site = hit.site;
            let end = site.start + site.len;
            output.features.push(Feature {
                name: primer.name.clone(),
                kind: "primer_bind".to_owned(),
                strand: site.direction,
                ranges: if site.wraps_origin(n) {
                    vec![site.start..n, 0..end - n]
                } else {
                    single_range(site.start..end)
                },
                qualifiers: vec![("note".to_owned(), format!("sequence: {}", primer.sequence))],
            });
        }
    }

    output
}

pub(crate) fn write_atomically(path: &Path, bytes: &[u8]) -> io::Result<()> {
    let parent = path
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty());
    let directory = parent.unwrap_or_else(|| Path::new("."));
    let name = path
        .file_name()
        .and_then(|name| name.to_str())
        .unwrap_or("export");
    let temporary = directory.join(format!(".{name}.genotools-export.tmp"));

    let result = (|| {
        std::fs::write(&temporary, bytes)?;
        std::fs::rename(&temporary, path)
    })();

    if result.is_err() {
        let _ = std::fs::remove_file(&temporary);
    }

    result
}

pub fn to_fasta(sequence: &Sequence) -> String {
    let mut output = format!(">{}", sequence.name.replace('\n', " "),);
    let circular = sequence.topology == Topology::Circular
        && !sequence.description.to_lowercase().contains("circular");

    if !sequence.description.is_empty() {
        output.push(' ');

        output.push_str(&sequence.description.replace('\n', " "));
    }

    if circular {
        output.push_str(" [topology=circular]");
    }

    output.push('\n');

    for chunk in sequence.residues.as_bytes().chunks(70) {
        output.push_str(std::str::from_utf8(chunk).unwrap_or(""));

        output.push('\n');
    }

    output
}

pub fn to_genbank(sequence: &Sequence) -> String {
    let mut output = String::new();

    let name = sequence
        .name
        .split_whitespace()
        .collect::<Vec<_>>()
        .join("_");

    let name: String = name.chars().take(16).collect();

    let name = if name.is_empty() {
        "unnamed".to_owned()
    } else {
        name
    };

    let (unit, molecule) = match sequence.kind {
        SeqKind::Dna => ("bp", "DNA"),
        SeqKind::Rna => ("bp", "RNA"),
        SeqKind::Protein => ("aa", ""),
    };

    let topology = match sequence.topology {
        Topology::Circular => "circular",
        Topology::Linear => "linear",
    };

    output.push_str(&format!(
        "LOCUS       {:<16} {:>11} {}    {:<6}  {:<8} UNK {}\n",
        name,
        sequence.len(),
        unit,
        molecule,
        topology,
        today(),
    ));

    let definition = if sequence.description.trim().is_empty() {
        "."
    } else {
        sequence.description.trim()
    };

    output.push_str(&wrap_words("DEFINITION  ", 12, definition, 79));

    output.push_str("FEATURES             Location/Qualifiers\n");

    for feature in sequence
        .features
        .iter()
        .filter(|feature| !feature.ranges.is_empty())
    {
        output.push_str(&feature_annotation(feature, sequence));
    }

    output.push_str("ORIGIN\n");

    let lower = sequence.residues.to_ascii_lowercase();

    for (line_index, line) in lower.as_bytes().chunks(60).enumerate() {
        output.push_str(&format!("{:>9}", line_index * 60 + 1,));

        for group in line.chunks(10) {
            output.push(' ');

            output.push_str(std::str::from_utf8(group).unwrap_or(""));
        }

        output.push('\n');
    }

    output.push_str("//\n");

    output
}

/// Formatea una feature como bloque GenBank, sin la cabecera del registro.
pub fn feature_annotation(feature: &Feature, sequence: &Sequence) -> String {
    let mut output = String::new();

    chunked(
        &format!("     {:<15} ", feature.kind),
        &location_string(
            &feature.ranges,
            feature.strand,
            (sequence.topology == Topology::Circular).then_some(sequence.len()),
        ),
        true,
        &mut output,
    );

    let padding = " ".repeat(21);
    let mut qualifiers = feature.qualifiers.clone();

    // sin /label el nombre no sobrevive a la reimportación si feature_name da otro valor
    if !feature.name.is_empty() && feature_name(&feature.kind, &qualifiers) != feature.name {
        match qualifiers.iter_mut().find(|(key, _)| key == "label") {
            Some((_, value)) => *value = feature.name.clone(),
            None => qualifiers.insert(0, ("label".to_owned(), feature.name.clone())),
        }
    }

    for (key, value) in &qualifiers {
        let text = if value.is_empty() {
            format!("/{key}")
        } else {
            format!(
                "/{key}=\"{}\"",
                value.replace('\n', " ").replace('"', "\"\""),
            )
        };

        chunked(&padding, &text, key == "translation", &mut output);
    }

    output
}

fn split_at_width(text: &str, width: usize, hard_split: bool) -> (&str, &str) {
    if text.chars().count() <= width {
        return (text, "");
    }

    let index = text
        .char_indices()
        .nth(width)
        .map(|(index, _)| index)
        .unwrap_or(text.len());

    match text[..index].rfind(' ') {
        Some(space) if space > 0 => (&text[..space], &text[space + 1..]),

        _ if hard_split => (&text[..index], &text[index..]),

        // el parser une las líneas con un espacio: no se parte un token sin espacios
        _ => match text[index..].find(' ') {
            Some(space) => (&text[..index + space], &text[index + space + 1..]),
            None => (text, ""),
        },
    }
}

fn chunked(prefix: &str, text: &str, hard_split: bool, output: &mut String) {
    let padding = " ".repeat(21);

    let mut rest = text;
    let mut first = true;

    loop {
        let (head, tail) = split_at_width(rest, 58, hard_split);

        output.push_str(if first { prefix } else { &padding });

        output.push_str(head);
        output.push('\n');

        first = false;

        if tail.is_empty() {
            break;
        }

        rest = tail;
    }
}

fn wrap_words(first: &str, indent: usize, text: &str, width: usize) -> String {
    let padding = " ".repeat(indent);

    let mut output = String::new();

    let mut line = first.to_owned();

    let mut empty = true;

    for word in text.split_whitespace() {
        if !empty && line.len() + 1 + word.len() > width {
            output.push_str(&line);
            output.push('\n');

            line = padding.clone();

            empty = true;
        }

        if !empty {
            line.push(' ');
        }

        line.push_str(word);
        empty = false;
    }

    output.push_str(&line);
    output.push('\n');

    output
}

fn today() -> String {
    const MONTHS: [&str; 12] = [
        "JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC",
    ];

    let (year, month, day) = crate::time::utc_date();

    format!("{:02}-{}-{}", day, MONTHS[(month - 1) as usize], year,)
}

#[cfg(test)]
mod tests {

    fn primer(name: &str, sequence: &str, tail_len: usize) -> Primer {
        Primer {
            name: name.to_owned(),
            sequence: sequence.to_owned(),
            tail_len,
            color: None,
        }
    }

    fn dna(residues: &str, topology: Topology) -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = residues.to_owned();
        sequence.topology = topology;
        sequence
    }

    #[test]
    fn primers_become_primer_bind_features() {
        let template = dna("AAAACCCCGGGGTTTT", Topology::Linear);
        let exported = with_primer_features(&template, &[primer("P1", "ccCCGG", 2)]);
        let text = to_genbank(&exported);

        assert!(text.contains("primer_bind"));
        assert!(text.contains("7..10"));
        assert!(text.contains("complement(7..10)"));
        assert!(text.contains("/label=\"P1\""));
        assert!(text.contains("/note=\"sequence: ccCCGG\""));

        let none = with_primer_features(&template, &[primer("P2", "TTTTTTTT", 0)]);
        assert_eq!(none.features.len(), 0);
    }

    #[test]
    fn primer_across_the_origin_is_a_join() {
        let template = dna("GGAAAAAAAACC", Topology::Circular);
        let text = to_genbank(&with_primer_features(&template, &[primer("P1", "CCGG", 0)]));

        assert!(text.contains("join(11..12,1..2)"));
    }
    use super::*;

    use crate::formats;
    use crate::model::Strand;

    fn sample() -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = "test".to_owned();

        sequence.description = "Una secuencia de prueba".to_owned();

        sequence.topology = Topology::Circular;

        sequence.residues = "ATGAAATTTGGGCCCTAA".repeat(10);

        sequence.features.push(Feature {
            name: "gen1".into(),
            kind: "CDS".into(),
            strand: Strand::Reverse,
            ranges: vec![3..30, 40..60],
            qualifiers: vec![("label".into(), "gen1".into())],
        });

        sequence
    }

    fn sorted(feature: &Feature) -> Vec<std::ops::Range<usize>> {
        let mut ranges = feature.ranges.clone();

        ranges.sort_by_key(|range| range.start);

        ranges
    }

    #[test]
    fn genbank_round_trip() {
        let sequence = sample();

        let path =
            std::env::temp_dir().join(format!("genotools_roundtrip_{}.gb", std::process::id()));

        write_path(&sequence, &path).unwrap();

        let restored = formats::read_path(&path)
            .map_err(|error| error.to_string())
            .unwrap();

        let back = &restored[0];

        assert_eq!(back.residues, sequence.residues,);

        assert_eq!(back.topology, Topology::Circular,);

        let feature = back
            .features
            .iter()
            .find(|feature| feature.kind == "CDS")
            .unwrap();

        assert_eq!(sorted(feature), sorted(&sequence.features[0]),);

        assert_eq!(feature.strand, Strand::Reverse,);

        let _ = std::fs::remove_file(path);
    }

    fn feature_round_trip(feature: Feature) -> Feature {
        let mut sequence = sample();
        sequence.features = vec![feature];
        let text = to_genbank(&sequence);
        let back = crate::formats::genbank::parse(&text).unwrap();
        back[0].features[0].clone()
    }

    #[test]
    fn genbank_qualifier_round_trips() {
        let mk = |name: &str, qualifiers: Vec<(String, String)>| Feature {
            name: name.into(),
            kind: "misc_feature".into(),
            strand: Strand::Forward,
            ranges: vec![3..30, 40..60],
            qualifiers,
        };
        let q = |k: &str, v: &str| (k.to_owned(), v.to_owned());

        let back = feature_round_trip(mk("g", vec![q("note", "a\"b")]));
        assert!(back.qualifiers.contains(&q("note", "a\"b")));

        let long = "x".repeat(100);
        let back = feature_round_trip(mk("g", vec![q("db_xref", &long)]));
        assert_eq!(
            back.qualifiers
                .iter()
                .find(|(k, _)| k == "db_xref")
                .unwrap()
                .1,
            long
        );

        let back = feature_round_trip(mk("X", vec![q("note", "X")]));
        assert_eq!(back.name, "X");
        let back = feature_round_trip(mk("new", vec![q("label", "old")]));
        assert_eq!(back.name, "new");
        assert_eq!(
            back.qualifiers.iter().filter(|(k, _)| k == "label").count(),
            1
        );
    }

    #[test]
    fn fasta_keeps_circular_topology() {
        let sequence = sample();
        let back = formats::fasta::parse(&to_fasta(&sequence)).unwrap();
        assert_eq!(back[0].topology, Topology::Circular);
        let mut linear = sample();
        linear.topology = Topology::Linear;
        assert!(!to_fasta(&linear).contains("topology"));
    }

    #[test]
    fn genbank_insertion_round_trip() {
        let mut sequence = sample();

        sequence.features = [
            (Strand::Forward, crate::model::single_range(5..5)),
            (Strand::Reverse, crate::model::single_range(5..5)),
            (Strand::Reverse, vec![0..3, 5..5]),
        ]
        .map(|(strand, ranges)| Feature {
            name: "ins".into(),
            kind: "variation".into(),
            strand,
            ranges,
            qualifiers: Vec::new(),
        })
        .into();

        let back = formats::genbank::parse(&to_genbank(&sequence)).unwrap();

        let locations = |features: &[Feature]| {
            features
                .iter()
                .map(|feature| (feature.strand, feature.ranges.clone()))
                .collect::<Vec<_>>()
        };

        assert_eq!(locations(&back[0].features), locations(&sequence.features));
    }

    #[test]
    fn origin_insertion_uses_the_standard_location_and_round_trips() {
        let mut sequence = Sequence::new_empty(crate::model::SeqKind::Dna);
        sequence.residues = "ACGTACGTACGTACGTACGT".into();
        sequence.topology = Topology::Circular;
        sequence.features.push(Feature {
            name: "site".into(),
            kind: "misc_feature".into(),
            strand: Strand::Forward,
            ranges: crate::model::single_range(0..0),
            qualifiers: Vec::new(),
        });

        let text = to_genbank(&sequence);

        assert!(text.contains(" 20^1"));
        assert!(!text.contains(" 0^1"));

        let back = formats::genbank::parse(&text).unwrap();

        assert_eq!(back[0].features[0].ranges, crate::model::single_range(0..0));
    }

    #[test]
    fn fasta_round_trip() {
        let sequence = sample();

        let path =
            std::env::temp_dir().join(format!("genotools_roundtrip_{}.fasta", std::process::id()));

        write_path(&sequence, &path).unwrap();

        let restored = formats::read_path(&path)
            .map_err(|error| error.to_string())
            .unwrap();

        assert_eq!(restored[0].residues, sequence.residues,);

        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn original_orf_annotation_is_exported() {
        let mut sequence = sample();

        sequence.features.push(Feature {
            name: "Imported ORF".into(),
            kind: "ORF".into(),
            strand: Strand::Forward,
            ranges: crate::model::single_range(0..9),
            qualifiers: Vec::new(),
        });

        let text = to_genbank(&sequence);

        assert!(text.contains("Imported ORF"));

        assert!(text.contains("     ORF"));
    }

    #[test]
    fn feature_annotation_contains_location_and_qualifiers() {
        let sequence = sample();
        let text = feature_annotation(&sequence.features[0], &sequence);

        assert!(text.contains("CDS"));
        assert!(text.contains("complement(join(4..30,41..60))"));
        assert!(text.contains("/label=\"gen1\""));
    }

    #[test]
    fn unknown_extension_is_rejected() {
        let sequence = sample();

        let path = std::env::temp_dir().join("genotools_invalid_export.grsx");

        let error = write_path(&sequence, &path).unwrap_err();

        assert_eq!(error.kind(), io::ErrorKind::InvalidInput,);
    }

    #[test]
    fn date_has_genbank_shape() {
        let date = today();

        assert_eq!(date.len(), 11,);

        assert_eq!(&date[2..3], "-",);
    }
}
