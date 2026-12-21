//! GFF3 (Sequence Ontology v1.26) con secuencia embebida tras `##FASTA`.
//!
//! Las coordenadas son de base 1 e inclusivas. Una feature que cruza el origen de una
//! secuencia circular se escribe con `end = longitud + fin` (spec: "making end = the
//! position of the end + the length of the landmark feature").

use std::collections::HashMap;

use super::{ParseError, fasta};
use crate::formats::genbank::feature_name;
use crate::model::{Feature, Sequence, Strand, Topology, single_range};

/// Percent-escapes `s`: tab, newline, CR, `%` and control characters always; in column 9
/// (`attribute`) also `; = & ,`.
pub(crate) fn escape(s: &str, attribute: bool) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        let reserved =
            c.is_control() || c == '%' || (attribute && matches!(c, ';' | '=' | '&' | ','));
        if reserved {
            let mut buf = [0u8; 4];
            for b in c.encode_utf8(&mut buf).bytes() {
                out.push_str(&format!("%{b:02X}"));
            }
        } else {
            out.push(c);
        }
    }
    out
}

/// Decodes `%XX` bytes; a stray `%` is kept.
pub(crate) fn unescape(s: &str) -> String {
    let bytes = s.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        let hex = |b: u8| (b as char).to_digit(16);
        if bytes[i] == b'%'
            && let (Some(h), Some(l)) = (
                bytes.get(i + 1).copied().and_then(hex),
                bytes.get(i + 2).copied().and_then(hex),
            )
        {
            out.push((h * 16 + l) as u8);
            i += 3;
        } else {
            out.push(bytes[i]);
            i += 1;
        }
    }
    String::from_utf8_lossy(&out).into_owned()
}

struct Line {
    n: usize,
    seqid: String,
    kind: String,
    start: Option<usize>,
    end: Option<usize>,
    strand: Strand,
    attrs: Vec<(String, String)>,
}

fn format_error(line: usize, msg: &str) -> ParseError {
    ParseError::Format {
        line,
        msg: msg.to_owned(),
    }
}

fn parse_attrs(column: &str) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for part in column.split(';') {
        let part = part.trim();
        if part.is_empty() {
            continue;
        }
        let (key, value) = part.split_once('=').unwrap_or((part, ""));
        let key = unescape(key.trim());
        for v in value.split(',') {
            out.push((key.clone(), unescape(v)));
        }
    }
    out
}

fn first<'a>(attrs: &'a [(String, String)], key: &str) -> Option<&'a str> {
    attrs
        .iter()
        .find(|(k, v)| k == key && !v.is_empty())
        .map(|(_, v)| v.as_str())
}

pub fn parse(text: &str) -> Result<Vec<Sequence>, ParseError> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut lines = Vec::new();
    let mut seen_version = false;
    let mut fasta_at: Option<(usize, usize)> = None; // (byte offset, lines before)
    let mut pos = 0;
    let mut total = 0;

    for (i, raw) in text.split_inclusive('\n').enumerate() {
        let n = i + 1;
        total = n;
        let line_start = pos;
        pos += raw.len();
        let line = raw.trim_end_matches(['\n', '\r']);
        if line.trim().is_empty() {
            continue;
        }
        if !seen_version {
            let ok = line
                .strip_prefix("##gff-version")
                .is_some_and(|v| v.trim().starts_with('3'));
            if !ok {
                return Err(format_error(
                    n,
                    &tr!(
                        "not a GFF3 file: the first line must be ##gff-version 3",
                        "no es un archivo GFF3: la primera línea debe ser ##gff-version 3"
                    ),
                ));
            }
            seen_version = true;
            continue;
        }
        if line.trim() == "##FASTA" {
            fasta_at = Some((pos, n));
            break;
        }
        if line.starts_with('>') {
            fasta_at = Some((line_start, n - 1));
            break;
        }
        if line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() != 9 {
            return Err(format_error(
                n,
                &trf!(
                    "expected 9 tab-separated columns, found {count}",
                    "se esperaban 9 columnas separadas por tabuladores, hay {count}",
                    count = cols.len()
                ),
            ));
        }
        lines.push(Line {
            n,
            seqid: unescape(cols[0]),
            kind: unescape(cols[2]),
            start: cols[3].trim().parse().ok(),
            end: cols[4].trim().parse().ok(),
            strand: if cols[6].trim() == "-" {
                Strand::Reverse
            } else {
                Strand::Forward
            },
            attrs: parse_attrs(cols[8]),
        });
    }

    if !seen_version {
        return Err(format_error(
            1,
            &tr!(
                "not a GFF3 file: missing ##gff-version 3",
                "no es un archivo GFF3: falta ##gff-version 3"
            ),
        ));
    }
    let Some((offset, before)) = fasta_at else {
        return Err(format_error(
            total + 1,
            &tr!(
                "GFF3 without a ##FASTA section: there is no sequence to open",
                "GFF3 sin sección ##FASTA: no hay secuencia que abrir"
            ),
        ));
    };

    let mut sequences = fasta::parse(text.get(offset..).unwrap_or("")).map_err(|e| match e {
        ParseError::Format { line, msg } => ParseError::Format {
            line: line + before,
            msg,
        },
        other => other,
    })?;

    let index: HashMap<String, usize> = sequences
        .iter()
        .enumerate()
        .rev()
        .map(|(i, s)| (s.name.clone(), i))
        .collect();
    let is_circular_region = |l: &Line, len: usize| {
        l.kind == "region"
            && l.start == Some(1)
            && l.end == Some(len)
            && first(&l.attrs, "Is_circular").is_some_and(|v| v.eq_ignore_ascii_case("true"))
    };

    for s in &mut sequences {
        s.topology = Topology::Linear;
    }
    for l in &lines {
        if let Some(&i) = index.get(&l.seqid)
            && is_circular_region(l, sequences[i].residues.len())
        {
            sequences[i].topology = Topology::Circular;
        }
    }

    // shortcut: ranges keep file order; a file listing a reverse-strand feature's lines in
    // another order than GenoTools writes them is read as-is, revisit if a tool needs it.
    let mut groups: HashMap<(usize, String), usize> = HashMap::new();
    for l in &lines {
        let Some(&si) = index.get(&l.seqid) else {
            sequences[0].warnings.push(trf!(
                "line {line}: unknown sequence “{seqid}”, skipped",
                "línea {line}: secuencia desconocida «{seqid}», omitida",
                line = l.n,
                seqid = l.seqid
            ));
            continue;
        };
        let seq = &mut sequences[si];
        let len = seq.residues.len();
        if is_circular_region(l, len) {
            continue;
        }
        let circular = seq.topology == Topology::Circular;
        let ranges = match (l.start, l.end) {
            (Some(s), Some(e)) if s >= 1 && s <= e && e <= len => Some(single_range(s - 1..e)),
            (Some(s), Some(e)) if circular && s >= 1 && s <= len && e > len && e - len < s => {
                Some(vec![s - 1..len, 0..e - len])
            }
            _ => None,
        };
        let Some(ranges) = ranges else {
            seq.warnings.push(trf!(
                "line {line}: invalid coordinates, feature skipped",
                "línea {line}: coordenadas no válidas, feature omitida",
                line = l.n
            ));
            continue;
        };
        let id = first(&l.attrs, "ID");
        if let Some(id) = id
            && let Some(&fi) = groups.get(&(si, id.to_owned()))
        {
            seq.features[fi].ranges.extend(ranges);
            continue;
        }
        let qualifiers: Vec<(String, String)> = l
            .attrs
            .iter()
            .filter(|(k, _)| k != "ID" && k != "Name")
            .cloned()
            .collect();
        let name = first(&l.attrs, "Name")
            .or(id)
            .map_or_else(|| feature_name(&l.kind, &qualifiers), str::to_owned);
        if let Some(id) = id {
            groups.insert((si, id.to_owned()), seq.features.len());
        }
        seq.features.push(Feature {
            name,
            kind: l.kind.clone(),
            strand: l.strand,
            ranges,
            qualifiers,
        });
    }

    Ok(sequences)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::export::to_gff3;
    use crate::model::SeqKind;
    use std::ops::Range;

    fn seq(residues: &str, circular: bool) -> Sequence {
        Sequence {
            name: "pTest".into(),
            description: "a test plasmid".into(),
            kind: SeqKind::Dna,
            topology: if circular {
                Topology::Circular
            } else {
                Topology::Linear
            },
            residues: residues.into(),
            features: Vec::new(),
            warnings: Vec::new(),
            methylation: Default::default(),
            meta: Default::default(),
        }
    }

    fn feat(name: &str, kind: &str, strand: Strand, ranges: Vec<Range<usize>>) -> Feature {
        Feature {
            name: name.into(),
            kind: kind.into(),
            strand,
            ranges,
            qualifiers: Vec::new(),
        }
    }

    const R30: &str = "ACGTACGTACGTACGTACGTACGTACGTAC";

    #[test]
    fn gff3_round_trip_preserves_features() {
        let mut s = seq(R30, true);
        let mut cds = feat("abc", "CDS", Strand::Reverse, vec![0..6, 9..15]);
        cds.qualifiers = vec![
            ("gene".into(), "a;b=c,d%".into()),
            ("note".into(), "one".into()),
            ("note".into(), "two".into()),
            ("pseudo".into(), String::new()),
        ];
        s.features.push(cds);
        s.features.push(feat(
            "wrap",
            "misc_feature",
            Strand::Forward,
            vec![27..30, 0..3],
        ));
        s.features
            .push(feat("plain", "gene", Strand::Forward, vec![10..20]));
        let text = to_gff3(&s);
        let back = parse(&text).unwrap();
        assert_eq!(back.len(), 1);
        let b = &back[0];
        assert_eq!(b.residues, s.residues);
        assert_eq!(b.topology, Topology::Circular);
        assert_eq!(b.name, "pTest");
        assert_eq!(b.features.len(), 3);
        for (x, y) in s.features.iter().zip(&b.features) {
            assert_eq!((&x.name, &x.kind, x.strand), (&y.name, &y.kind, y.strand));
            assert_eq!(x.ranges, y.ranges);
            let (mut qx, mut qy) = (x.qualifiers.clone(), y.qualifiers.clone());
            qx.sort();
            qy.sort();
            assert_eq!(qx, qy);
        }
    }

    #[test]
    fn origin_crossing_feature_uses_end_past_length() {
        let mut s = seq(R30, true);
        s.features.push(feat(
            "wrap",
            "misc_feature",
            Strand::Forward,
            vec![27..30, 0..3],
        ));
        let text = to_gff3(&s);
        let line = text
            .lines()
            .find(|l| l.contains("\tmisc_feature\t"))
            .unwrap();
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!((cols[3], cols[4]), ("28", "33"));
        assert!(text.contains("Is_circular=true"));
        // a linear sequence rejects the same coordinates
        let linear = text.replace(";Is_circular=true", "");
        let b = &parse(&linear).unwrap()[0];
        assert!(b.features.iter().all(|f| f.name != "wrap"));
        assert_eq!(b.warnings.len(), 1);
    }

    #[test]
    fn cds_phase_follows_reading_order() {
        let phases = |strand| {
            let mut s = seq(R30, false);
            s.features
                .push(feat("c", "CDS", strand, vec![0..4, 10..16]));
            to_gff3(&s)
                .lines()
                .filter(|l| l.contains("\tCDS\t"))
                .map(|l| l.split('\t').nth(7).unwrap().to_owned())
                .collect::<Vec<_>>()
        };
        assert_eq!(phases(Strand::Forward), ["0", "2"]);
        assert_eq!(phases(Strand::Reverse), ["0", "0"]);
        let mut s = seq(R30, false);
        let mut f = feat("c", "CDS", Strand::Forward, vec![0..10]);
        f.qualifiers = vec![("codon_start".into(), "2".into())];
        s.features.push(f);
        assert!(to_gff3(&s).contains("\t+\t1\t"));
    }

    #[test]
    fn escapes_round_trip() {
        let raw = "a;b=c&d,e%f\tg é\n";
        for attribute in [true, false] {
            let e = escape(raw, attribute);
            assert!(!e.contains('\t') && !e.contains('\n'));
            assert_eq!(unescape(&e), raw);
        }
        assert!(escape(raw, true).contains("%3B"));
        assert!(!escape("a;b", false).contains('%'));
        assert_eq!(unescape("100% sure %zz %4"), "100% sure %zz %4");
    }

    #[test]
    fn without_fasta_is_an_error() {
        let text = "##gff-version 3\nx\t.\tgene\t1\t3\t.\t+\t.\tID=a\n";
        assert!(matches!(parse(text), Err(ParseError::Format { .. })));
    }

    #[test]
    fn gff2_is_an_error() {
        let text = "x\tsrc\tgene\t1\t3\t.\t+\t.\tgene_id \"a\";\n##FASTA\n>x\nACGT\n";
        match parse(text) {
            Err(ParseError::Format { line, .. }) => assert_eq!(line, 1),
            other => panic!("{other:?}"),
        }
        assert!(parse("##gff-version 2\n##FASTA\n>x\nACGT\n").is_err());
    }

    #[test]
    fn wrong_column_count_reports_line() {
        let text = "##gff-version 3\n# c\nx\t.\tgene\t1\t3\t.\t+\t.\n##FASTA\n>x\nACGT\n";
        match parse(text) {
            Err(ParseError::Format { line, .. }) => assert_eq!(line, 3),
            other => panic!("{other:?}"),
        }
        // FASTA errors are shifted by the section offset
        let bad = "##gff-version 3\n##FASTA\n>x\nAC1T\n";
        match parse(bad) {
            Err(ParseError::Format { line, .. }) => assert_eq!(line, 4),
            other => panic!("{other:?}"),
        }
    }

    #[test]
    fn bad_coordinates_warn_and_skip() {
        let text = "##gff-version 3\n\
x\t.\tgene\t0\t3\t.\t+\t.\tID=a\n\
x\t.\tgene\t3\t2\t.\t+\t.\tID=b\n\
x\t.\tgene\t2\t99\t.\t+\t.\tID=c\n\
x\t.\tgene\tfoo\t3\t.\t+\t.\tID=d\n\
nope\t.\tgene\t1\t3\t.\t+\t.\tID=e\n\
x\t.\tgene\t2\t4\t.\t-\t.\tID=ok;Name=fine\n\
##FASTA\n>x\nACGTACGT\n";
        let s = &parse(text).unwrap()[0];
        assert_eq!(s.features.len(), 1);
        assert_eq!(s.features[0].name, "fine");
        assert_eq!(s.features[0].strand, Strand::Reverse);
        assert_eq!(s.features[0].ranges, vec![1..4]);
        assert_eq!(s.warnings.len(), 5);
    }

    #[test]
    fn multiple_sequences_by_seqid() {
        let text = "##gff-version 3\n\
a\t.\tgene\t1\t2\t.\t+\t.\tID=g;Name=one\n\
b\t.\tgene\t2\t3\t.\t+\t.\tID=g;Name=two\n\
a\t.\tgene\t5\t6\t.\t+\t.\tID=g\n\
b\t.\tregion\t1\t4\t.\t+\t.\tID=b;Is_circular=true\n\
##FASTA\n>a\nACGTACGT\n>b\nTTTT\n";
        let r = parse(text).unwrap();
        assert_eq!(r.len(), 2);
        assert_eq!(r[0].features.len(), 1);
        assert_eq!(r[0].features[0].ranges, vec![0..2, 4..6]);
        assert_eq!(r[0].topology, Topology::Linear);
        assert_eq!(r[1].features.len(), 1);
        assert_eq!(r[1].features[0].name, "two");
        assert_eq!(r[1].topology, Topology::Circular);
    }

    #[test]
    fn truncated_gff3_never_panics() {
        let text = "##gff-version 3\n\
##sequence-region x 1 8\n\
x\tGenoTools\tgene\t1\t3\t.\t+\t.\tID=f1;Name=caf%C3%A9é;note=a%2Cb%\n\
##FASTA\n>x é desc\nACGTACGT\n";
        for (i, _) in text.char_indices().chain([(text.len(), ' ')]) {
            let _ = parse(&text[..i]);
        }
    }

    #[test]
    fn large_gff3() {
        let mut text = String::from("##gff-version 3\n");
        for i in 0..20_000 {
            text.push_str(&format!(
                "x\t.\tgene\t{}\t{}\t.\t+\t.\tID=g{i};Name=n{i}\n",
                i % 90 + 1,
                i % 90 + 5
            ));
        }
        text.push_str("##FASTA\n>x\n");
        text.push_str(&"ACGT".repeat(50));
        text.push('\n');
        let r = parse(&text).unwrap();
        assert_eq!(r[0].features.len(), 20_000);
    }
}
