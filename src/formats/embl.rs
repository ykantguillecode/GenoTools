use super::ParseError;
use super::genbank::{Builder, Section, finish};
use crate::model::{SeqKind, Sequence, Topology};

/// Returns the text after a two-letter EMBL line code, if `line` has that code.
fn tag<'a>(line: &'a str, code: &str) -> Option<&'a str> {
    let rest = line.strip_prefix(code)?;
    (rest.is_empty() || rest.starts_with(char::is_whitespace)).then_some(rest)
}

pub fn parse(text: &str) -> Result<Vec<Sequence>, ParseError> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut out = Vec::new();
    let mut current: Option<Builder> = None;
    let mut in_de = false;

    for (i, line) in text.lines().enumerate() {
        let n = i + 1;

        if let Some(rest) = tag(line, "ID") {
            if let Some(b) = current.take() {
                out.push(finish(b)?);
            }
            current = Some(parse_id(rest, n)?);
            in_de = false;
            continue;
        }
        if line.trim() == "//" {
            if let Some(b) = current.take() {
                out.push(finish(b)?);
            }
            continue;
        }
        let Some(b) = current.as_mut() else {
            if line.trim().is_empty() {
                continue;
            }
            return Err(ParseError::Format {
                line: n,
                msg: tr!("expected an ID line", "se esperaba una línea ID").into(),
            });
        };

        if b.section == Section::Origin {
            b.residues.extend(
                line.chars()
                    .filter(|c| c.is_ascii_alphabetic())
                    .map(|c| c.to_ascii_uppercase()),
            );
        } else if let Some(rest) = tag(line, "DE") {
            if in_de && !b.definition.is_empty() {
                b.definition.push(' ');
            }
            b.definition.push_str(rest.trim());
            in_de = true;
        } else if let Some(rest) = tag(line, "FT") {
            in_de = false;
            if !rest.trim().is_empty() {
                // "FT   key  loc" -> five-space GenBank layout; qualifiers keep column 21.
                b.feature_lines.push((n, format!("  {rest}")));
            }
        } else {
            in_de = false;
            if tag(line, "SQ").is_some() {
                b.section = Section::Origin;
            }
        }
    }

    if let Some(b) = current.take() {
        out.push(finish(b)?);
    }
    if out.is_empty() {
        return Err(ParseError::Format {
            line: 1,
            msg: tr!(
                "no EMBL record found (ID is missing)",
                "no se encontró ningún registro EMBL (falta ID)"
            )
            .into(),
        });
    }
    Ok(out)
}

fn parse_id(rest: &str, n: usize) -> Result<Builder, ParseError> {
    let name = rest
        .split(|c: char| c == ';' || c.is_whitespace())
        .find(|t| !t.is_empty())
        .ok_or_else(|| ParseError::Format {
            line: n,
            msg: tr!("ID without a name", "ID sin nombre").into(),
        })?;
    // Skip the name so a name containing "RNA" does not change the kind.
    let after = rest.trim_start().strip_prefix(name).unwrap_or("");
    let tokens: Vec<&str> = after
        .split(|c: char| c == ';' || c.is_whitespace())
        .filter(|t| !t.is_empty())
        .collect();
    let declared_len = tokens
        .iter()
        .position(|t| t.trim_end_matches('.') == "BP")
        .and_then(|i| i.checked_sub(1))
        .and_then(|i| tokens[i].parse().ok());

    let mut b = Builder::new(n, name.to_owned());
    b.declared_len = declared_len;
    if after.to_lowercase().contains("circular") {
        b.topology = Topology::Circular;
    }
    if after.contains("RNA") {
        b.kind = SeqKind::Rna;
    }
    Ok(b)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Strand;

    const SEQ: &str = "acgtacgtac gtacgtacgt acgtacgtac";
    const SAMPLE: &str = "ID   pTest; SV 1; circular; genomic DNA; STD; SYN; 30 BP.
XX
AC   X00001;
DE   Test plasmid with
DE   two lines.
FH   Key             Location/Qualifiers
FT   source          1..30
FT                   /organism=\"synthetic\"
FT   CDS             complement(join(1..6,10..15))
FT                   /gene=\"abc\"
FT                   /note=\"first part
FT                   second part\"
FT   misc_feature    join(28..30,1..3)
FT                   /label=wrap
SQ   Sequence 30 BP; 8 A; 8 C; 8 G; 6 T; 0 other;
     acgtacgtac gtacgtacgt acgtacgtac                                    30
//
";

    fn rec(id: &str, extra: &str, seq: &str) -> String {
        format!("{id}\n{extra}SQ   Sequence;\n     {seq}\n//\n")
    }

    #[test]
    fn parses_embl_sample() {
        let seqs = parse(SAMPLE).unwrap();
        assert_eq!(seqs.len(), 1);
        let s = &seqs[0];
        assert_eq!(s.name, "pTest");
        assert_eq!(s.topology, Topology::Circular);
        assert_eq!(s.kind, SeqKind::Dna);
        assert_eq!(s.description, "Test plasmid with two lines");
        assert_eq!(s.residues, SEQ.replace(' ', "").to_uppercase());
        assert!(s.warnings.is_empty(), "{:?}", s.warnings);
        assert_eq!(s.features.len(), 3);
        let cds = &s.features[1];
        assert_eq!(cds.kind, "CDS");
        assert_eq!(cds.strand, Strand::Reverse);
        let mut r = cds.ranges.clone();
        r.sort_by_key(|r| r.start);
        assert_eq!(r, vec![0..6, 9..15]);
        assert_eq!(cds.name, "abc");
        assert_eq!(
            cds.qualifiers,
            vec![
                ("gene".to_owned(), "abc".to_owned()),
                ("note".to_owned(), "first part second part".to_owned())
            ]
        );
        let wrap = &s.features[2];
        assert_eq!(wrap.strand, Strand::Forward);
        assert_eq!(wrap.ranges, vec![27..30, 0..3]);
        assert_eq!(wrap.name, "wrap");
    }

    #[test]
    fn declared_length_mismatch_warns() {
        let t = rec("ID   x; SV 1; linear; DNA; STD; SYN; 99 BP.", "", "acgt");
        let s = &parse(&t).unwrap()[0];
        assert_eq!(s.warnings.len(), 1);
        assert!(s.warnings[0].contains("99"));
    }

    #[test]
    fn multi_record_embl() {
        let t = format!(
            "{}{}",
            rec("ID   a; SV 1; linear; DNA; STD; SYN; 4 BP.", "", "acgt"),
            rec("ID   b; SV 1; linear; mRNA; STD; SYN; 2 BP.", "", "ac")
        );
        let v = parse(&t).unwrap();
        assert_eq!(v.len(), 2);
        assert_eq!((v[0].name.as_str(), v[0].residues.as_str()), ("a", "ACGT"));
        assert_eq!(v[1].name, "b");
        assert_eq!(v[1].kind, SeqKind::Rna);
    }

    #[test]
    fn embl_errors() {
        assert!(parse("").is_err());
        assert!(parse("DE   no id\nSQ\n     acgt\n//\n").is_err());
        assert!(parse("ID   x; SV 1; linear; DNA; 0 BP.\nSQ   Sequence;\n//\n").is_err());
        let garbage = String::from_utf8_lossy(&[0xff, 0xfe, b'I', b'D', 0x80, b'\n', 0xc3]);
        assert!(parse(&garbage).is_err());
    }

    #[test]
    fn truncated_embl_never_panics() {
        for (i, _) in SAMPLE.char_indices().chain([(SAMPLE.len(), ' ')]) {
            let _ = parse(&SAMPLE[..i]);
        }
    }

    #[test]
    fn large_embl_record() {
        let n = 2_000_000;
        let mut t = String::from("ID   big; SV 1; linear; DNA; STD; SYN; 2000000 BP.\n");
        for i in 0..5000 {
            let a = i * 300 + 1;
            t.push_str(&format!(
                "FT   misc_feature    {a}..{}\nFT                   /label=\"f{i}\"\n",
                a + 99
            ));
        }
        t.push_str("SQ   Sequence;\n");
        let line = "acgtacgtac".repeat(6);
        for _ in 0..n / 60 {
            t.push_str("     ");
            t.push_str(&line);
            t.push('\n');
        }
        t.push_str("     acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt\n//\n");
        let s = &parse(&t).unwrap()[0];
        assert_eq!(s.residues.len(), n / 60 * 60 + 40);
        assert_eq!(s.features.len(), 5000);
    }
}
