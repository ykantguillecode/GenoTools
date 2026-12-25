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
use std::path::{Path, PathBuf};

use crate::analysis::anneal::{MatchOptions, find_matches};
use crate::formats::genbank::{feature_name, location_string};
use crate::formats::gff3;
use crate::formats::{
    EMBL_EXTENSIONS, FASTA_EXTENSIONS, GENBANK_EXTENSIONS, GFF3_EXTENSIONS, lowercase_extension,
};
use crate::model::primer::Primer;
use crate::model::{Feature, SeqKind, Sequence, Strand, Topology, single_range};

/// Filtros del diálogo de exportación; GenBank primero (selección por defecto).
pub const EXPORT_FILTERS: &[(&str, &[&str])] = &[
    ("GenBank", &["gb", "gbk"]),
    ("EMBL", &["embl"]),
    ("GFF3", &["gff3", "gff"]),
    ("FASTA", &["fa", "fasta"]),
];

/// Ancho de la clave en las columnas GenBank/EMBL (`{:<15}` en este fichero).
pub const MAX_KIND_LEN: usize = 15;

pub fn write_path(sequence: &Sequence, path: &Path) -> io::Result<()> {
    let extension = lowercase_extension(path);

    let text = match extension.as_str() {
        e if FASTA_EXTENSIONS.contains(&e) => to_fasta(sequence),

        e if GENBANK_EXTENSIONS.contains(&e) => to_genbank(sequence),

        e if EMBL_EXTENSIONS.contains(&e) => to_embl(sequence)?,

        e if GFF3_EXTENSIONS.contains(&e) => to_gff3(sequence),

        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                trf!(
                    "Unrecognized export format: “{}”. Use GenBank, EMBL, GFF3 or FASTA.",
                    "Formato de exportación no reconocido: \
                         «{}». Utiliza GenBank, EMBL, GFF3 o FASTA.",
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
    let exact = MatchOptions::exact();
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

pub fn write_atomically(path: &Path, bytes: &[u8]) -> io::Result<()> {
    let parent = path
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty());
    let directory = parent.unwrap_or_else(|| Path::new("."));
    let name = path
        .file_name()
        .and_then(|name| name.to_str())
        .unwrap_or("export");
    let temporary = directory.join(format!(".{name}.salas-export.tmp"));

    let result = (|| {
        std::fs::write(&temporary, bytes)?;
        std::fs::rename(&temporary, path)
    })();

    if result.is_err() {
        let _ = std::fs::remove_file(&temporary);
    }

    result
}

/// `path` si está libre; si no, el primer `{stem}-{tag}{n}.{ext}` (n desde 2) que no exista.
pub fn first_free_path(
    path: &Path,
    tag: &str,
    default_stem: &str,
    default_extension: &str,
) -> PathBuf {
    if !path.exists() {
        return path.to_owned();
    }

    let parent = path.parent().unwrap_or_else(|| Path::new("."));
    let stem = path
        .file_stem()
        .and_then(|value| value.to_str())
        .unwrap_or(default_stem);
    let extension = path
        .extension()
        .and_then(|value| value.to_str())
        .unwrap_or(default_extension);

    let mut index = 2u64;

    loop {
        let candidate = parent.join(format!("{stem}-{tag}{index}.{extension}"));

        if !candidate.exists() {
            return candidate;
        }

        index += 1;
    }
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

/// Nombre de registro común a GenBank, EMBL y GFF3: sin espacios ni `;`.
fn record_name(sequence: &Sequence) -> String {
    let name = sequence
        .name
        .split_whitespace()
        .collect::<Vec<_>>()
        .join("_")
        .replace(';', "_");

    if name.is_empty() {
        "unnamed".to_owned()
    } else {
        name
    }
}

/// GFF3 con la secuencia tras `##FASTA`. Pierde sitios de inserción (rangos vacíos).
pub fn to_gff3(sequence: &Sequence) -> String {
    let id = record_name(sequence);
    let seqid = gff3::escape(&id, false);
    let n = sequence.len();
    let circular = sequence.topology == Topology::Circular;
    let mut output = format!("##gff-version 3\n##sequence-region {seqid} 1 {n}\n");
    if circular {
        output.push_str(&format!(
            "{seqid}\tSalas\tregion\t1\t{n}\t.\t+\t.\tID={};Is_circular=true\n",
            gff3::escape(&id, true)
        ));
    }

    for (index, feature) in sequence.features.iter().enumerate() {
        // Un par `[a..n, 0..b]` en circular es una sola línea con end = n + b.
        let mut units: Vec<(usize, usize)> = Vec::new();
        let mut previous_end = None;
        for range in feature.ranges.iter().filter(|r| !r.is_empty()) {
            match units.last_mut() {
                Some(last) if circular && previous_end == Some(n) && range.start == 0 => {
                    last.1 = n + range.end;
                }
                _ => units.push((range.start + 1, range.end)),
            }
            previous_end = Some(range.end);
        }
        if units.is_empty() {
            continue;
        }

        let mut attributes = format!("ID=f{}", index + 1);
        if !feature.name.is_empty() {
            attributes.push_str(&format!(";Name={}", gff3::escape(&feature.name, true)));
        }
        let mut keys: Vec<&str> = Vec::new();
        for (key, _) in &feature.qualifiers {
            if !keys.contains(&key.as_str()) {
                keys.push(key);
            }
        }
        for key in keys {
            let values: Vec<String> = feature
                .qualifiers
                .iter()
                .filter(|(k, _)| k == key)
                .map(|(_, v)| gff3::escape(v, true))
                .collect();
            attributes.push_str(&format!(
                ";{}={}",
                gff3::escape(key, true),
                values.join(",")
            ));
        }

        // Fase en orden de lectura: la hebra reversa recorre las líneas al revés.
        let mut phases = vec![".".to_owned(); units.len()];
        if feature.kind == "CDS" {
            let skip = crate::analysis::codons::codon_skip(feature);
            let order: Vec<usize> = if feature.strand == Strand::Reverse {
                (0..units.len()).rev().collect()
            } else {
                (0..units.len()).collect()
            };
            let mut consumed = 0;
            for i in order {
                phases[i] = ((3 - (consumed + 3 - skip) % 3) % 3).to_string();
                consumed += units[i].1 + 1 - units[i].0;
            }
        }

        let kind = if feature.kind.is_empty() {
            "misc_feature".to_owned()
        } else {
            gff3::escape(&feature.kind, false)
        };
        let strand = if feature.strand == Strand::Reverse {
            '-'
        } else {
            '+'
        };
        for ((start, end), phase) in units.iter().zip(&phases) {
            output.push_str(&format!(
                "{seqid}\tSalas\t{kind}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attributes}\n"
            ));
        }
    }

    let mut fasta = sequence.clone();
    fasta.name = id;
    fasta.topology = Topology::Linear;
    output.push_str("##FASTA\n");
    output.push_str(&to_fasta(&fasta));
    output
}

pub fn to_embl(sequence: &Sequence) -> io::Result<String> {
    if sequence.kind == SeqKind::Protein {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            tr!(
                "EMBL cannot store protein sequences.",
                "EMBL no puede guardar secuencias de proteína."
            ),
        ));
    }

    let molecule = if sequence.kind == SeqKind::Rna {
        "RNA"
    } else {
        "DNA"
    };
    let topology = match sequence.topology {
        Topology::Circular => "circular",
        Topology::Linear => "linear",
    };
    let n = sequence.len();
    let mut output = format!(
        "ID   {}; SV 1; {topology}; unassigned {molecule}; STD; SYN; {n} BP.\nXX\n",
        record_name(sequence)
    );

    let description = sequence.description.trim();
    output.push_str(
        &wrap_words(
            "DE   ",
            5,
            if description.is_empty() {
                &sequence.name
            } else {
                description
            },
            79,
        )
        .replace("\n     ", "\nDE   "),
    );
    output.push_str("XX\nFH   Key             Location/Qualifiers\nFH\n");

    for feature in sequence.features.iter().filter(|f| !f.ranges.is_empty()) {
        for line in feature_annotation(feature, sequence).lines() {
            output.push_str("FT");
            output.push_str(&line[2..]);
            output.push('\n');
        }
    }
    output.push_str("XX\n");

    let lower = sequence.residues.to_ascii_lowercase();
    let count = |set: &[u8]| lower.bytes().filter(|b| set.contains(b)).count();
    let (a, c, g, t) = (count(b"a"), count(b"c"), count(b"g"), count(b"tu"));
    output.push_str(&format!(
        "SQ   Sequence {n} BP; {a} A; {c} C; {g} G; {t} T; {} other;\n",
        n - a - c - g - t
    ));

    for (index, line) in lower.as_bytes().chunks(60).enumerate() {
        let blocks: Vec<&str> = line
            .chunks(10)
            .map(|b| std::str::from_utf8(b).unwrap_or(""))
            .collect();
        let end = index * 60 + line.len();
        output.push_str(&format!("     {:<65}{:>10}\n", blocks.join(" "), end));
    }
    output.push_str("//\n");

    Ok(output)
}

pub fn to_genbank(sequence: &Sequence) -> String {
    let mut output = String::new();

    let name: String = record_name(sequence).chars().take(16).collect();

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

    let meta = &sequence.meta;

    if !meta.accession.trim().is_empty() {
        output.push_str(&format!("ACCESSION   {}\n", meta.accession.trim()));
    }

    if !meta.author.trim().is_empty() {
        output.push_str(&format!("REFERENCE   1  (bases 1 to {})\n", sequence.len()));
        output.push_str(&wrap_words("  AUTHORS   ", 12, meta.author.trim(), 79));
    }

    // shortcut: el comentario pierde los saltos de línea al exportar, párrafos si hace falta
    if !meta.comment.trim().is_empty() {
        output.push_str(&wrap_words("COMMENT     ", 12, meta.comment.trim(), 79));
    }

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
    fn every_export_filter_extension_is_writable() {
        let mut sequence = dna("AAAACCCCGGGGTTTT", Topology::Linear);
        sequence.name = "t".to_owned();
        sequence.features.push(Feature {
            name: "f".to_owned(),
            kind: "misc_feature".to_owned(),
            strand: Strand::Forward,
            ranges: vec![2..8],
            qualifiers: vec![],
        });
        let dir = std::env::temp_dir().join(format!("salas_filters_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for (name, extensions) in EXPORT_FILTERS {
            for extension in *extensions {
                let path = dir.join(format!("x.{extension}"));
                write_path(&sequence, &path).unwrap_or_else(|e| panic!("{name}.{extension}: {e}"));
                assert!(path.exists());
            }
        }
        std::fs::remove_dir_all(dir).unwrap();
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
    fn metadata_round_trips_through_genbank() {
        let mut sequence = sample();
        sequence.meta.accession = "X12345".into();
        sequence.meta.author = "Smith J, Doe A".into();
        sequence.meta.comment =
            "Made by hand in the lab on a long enough line to need wrapping across rows.".into();

        let text = to_genbank(&sequence);
        assert!(text.contains("ACCESSION   X12345\n"));
        let back = &formats::genbank::parse(&text).unwrap()[0];

        assert_eq!(back.meta, sequence.meta);
    }

    #[test]
    fn a_document_without_metadata_writes_the_same_genbank_as_before() {
        let text = to_genbank(&sample());
        for key in ["ACCESSION", "REFERENCE", "AUTHORS", "COMMENT"] {
            assert!(!text.contains(key), "{key}");
        }
    }

    #[test]
    fn genbank_round_trip() {
        let sequence = sample();

        let path = std::env::temp_dir().join(format!("salas_roundtrip_{}.gb", std::process::id()));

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

    const RT_GB: &str = "LOCUS       my plasmid; x      60 bp    DNA     circular SYN 07-MAR-2017
DEFINITION  Round trip fixture.
FEATURES             Location/Qualifiers
     CDS             join(3..8,12..15)
                     /gene=\"fw\"
                     /note=\"say \"\"hi\"\"\"
                     /pseudo
     CDS             complement(join(20..25,30..35))
                     /label=rev
                     /note=\"a long value that has to be wrapped over several lines because it exceeds the width of the qualifier column\"
     misc_feature    join(55..60,1..4)
                     /label=wrapfw
     misc_feature    complement(join(57..60,1..2))
                     /label=wraprv
     variation       60^1
                     /label=ins
ORIGIN
        1 atgcgtacgt acgtaaacgt cgatcgatgc atgcatgcgg ttaacgatcg atcgtagcta
//
";

    #[test]
    fn genbank_embl_genbank_round_trip() {
        let first = formats::genbank::parse(RT_GB).unwrap().remove(0);
        assert_eq!(first.features.len(), 5);
        let embl_text = to_embl(&first).unwrap();
        let from_embl = formats::embl::parse(&embl_text).unwrap().remove(0);
        assert!(from_embl.warnings.is_empty(), "{:?}", from_embl.warnings);
        let second = formats::genbank::parse(&to_genbank(&from_embl))
            .unwrap()
            .remove(0);

        assert_eq!(second.residues, first.residues);
        assert_eq!(second.topology, first.topology);
        assert_eq!(second.features, first.features);
        assert_eq!(from_embl.description, first.description);
        assert_eq!(from_embl.name, record_name(&first));
        let short: String = record_name(&first).chars().take(16).collect();
        assert_eq!(second.name, short);
    }

    #[test]
    fn embl_sequence_lines_have_counts() {
        let mut sequence = sample();
        sequence.residues = "acgt".repeat(20);
        let text = to_embl(&sequence).unwrap();
        assert!(text.contains("SQ   Sequence 80 BP; 20 A; 20 C; 20 G; 20 T; 0 other;\n"));
        let lines: Vec<&str> = text
            .lines()
            .skip_while(|l| !l.starts_with("SQ"))
            .skip(1)
            .collect();
        assert_eq!(lines.len(), 3);
        assert!(lines[0].starts_with("     acgtacgtac gtacgtacgt"));
        assert_eq!(lines[0].len(), 80);
        assert!(lines[0].ends_with(" 60"));
        assert!(lines[1].trim_end().ends_with(" 80"));
        assert_eq!(lines[1].len(), 80);
        assert_eq!(lines[2], "//");
    }

    #[test]
    fn embl_rejects_protein() {
        let mut sequence = sample();
        sequence.kind = SeqKind::Protein;
        let error = to_embl(&sequence).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidInput);
    }

    #[test]
    fn embl_ft_lines_start_at_column_22() {
        let mut sequence = sample();
        sequence.features[0].qualifiers = vec![("note".into(), "n".into())];
        let text = to_embl(&sequence).unwrap();
        let ft: Vec<&str> = text.lines().filter(|l| l.starts_with("FT")).collect();
        assert!(ft[0].starts_with("FT   CDS             "), "{}", ft[0]);
        assert_eq!(ft[0].find("complement"), Some(21));
        assert!(
            ft.iter()
                .any(|l| l.starts_with("FT                   /label=\"gen1\"")
                    || l.starts_with("FT                   /note=\"n\""))
        );
        assert!(text.contains("FH   Key             Location/Qualifiers\nFH\n"));
    }

    #[test]
    fn fasta_round_trip() {
        let sequence = sample();

        let path =
            std::env::temp_dir().join(format!("salas_roundtrip_{}.fasta", std::process::id()));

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

        let path = std::env::temp_dir().join("salas_invalid_export.grsx");

        let error = write_path(&sequence, &path).unwrap_err();

        assert_eq!(error.kind(), io::ErrorKind::InvalidInput,);
    }

    #[test]
    fn date_has_genbank_shape() {
        let date = today();

        assert_eq!(date.len(), 11,);

        assert_eq!(&date[2..3], "-",);
    }

    #[test]
    fn custom_kind_exports_under_its_own_genbank_key() {
        let mut sequence = Sequence::new_empty(crate::model::SeqKind::Dna);
        sequence.residues = "ACGTACGTACGTACGTACGT".into();
        for kind in ["my_part", "123456789012345"] {
            sequence.features.push(Feature {
                name: "x".into(),
                kind: kind.into(),
                strand: Strand::Forward,
                ranges: crate::model::single_range(0..5),
                qualifiers: Vec::new(),
            });
        }
        for text in [to_genbank(&sequence), to_embl(&sequence).unwrap()] {
            assert!(text.contains("my_part        1..5") || text.contains("my_part         1..5"));
            assert!(text.contains("123456789012345 1..5"));
        }
        let back = formats::genbank::parse(&to_genbank(&sequence)).unwrap();
        assert_eq!(back[0].features[0].kind, "my_part");
        assert_eq!(back[0].features[1].kind, "123456789012345");
    }
}
