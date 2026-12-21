use super::ParseError;
use crate::model::{SeqKind, Sequence, Topology};

struct Record {
    name: String,
    description: String,
    residues: String,
    header_line: usize,
}

pub fn parse(text: &str) -> Result<Vec<Sequence>, ParseError> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut out = Vec::new();
    let mut current: Option<Record> = None;

    for (i, raw) in text.lines().enumerate() {
        let n = i + 1;
        let line = raw.trim();
        if line.is_empty() || line.starts_with(';') {
            continue;
        }

        if let Some(header) = line.strip_prefix('>') {
            if let Some(rec) = current.take() {
                out.push(finish(rec)?);
            }
            let header = header.trim();
            let (name, desc) = match header.split_once(char::is_whitespace) {
                Some((a, b)) => (a, b.trim()),
                None => (header, ""),
            };
            current = Some(Record {
                name: name.to_owned(),
                description: desc.to_owned(),
                residues: String::new(),
                header_line: n,
            });
        } else {
            let rec = current.as_mut().ok_or_else(|| ParseError::Format {
                line: n,
                msg: tr!(
                    "sequence before the first '>' header",
                    "secuencia antes de la primera cabecera '>'"
                )
                .into(),
            })?;
            for c in line.chars() {
                if c.is_whitespace() {
                    continue;
                }
                if c.is_ascii_alphabetic() || c == '-' || c == '*' || c == '.' {
                    rec.residues.push(c.to_ascii_uppercase());
                } else {
                    return Err(ParseError::Format {
                        line: n,
                        msg: trf!("invalid character '{c}'", "carácter no válido '{c}'"),
                    });
                }
            }
        }
    }

    if let Some(rec) = current.take() {
        out.push(finish(rec)?);
    }
    if out.is_empty() {
        return Err(ParseError::Format {
            line: 1,
            msg: tr!(
                "no FASTA record found",
                "no se encontró ningún registro FASTA"
            )
            .into(),
        });
    }
    Ok(out)
}

fn finish(rec: Record) -> Result<Sequence, ParseError> {
    let residues = rec.residues.trim_end_matches('*').to_owned();
    if residues.is_empty() {
        return Err(ParseError::Format {
            line: rec.header_line,
            msg: trf!(
                "record '{}' has no sequence",
                "el registro '{}' no tiene secuencia",
                rec.name
            ),
        });
    }

    let topology = if rec.description.to_lowercase().contains("circular") {
        Topology::Circular
    } else {
        Topology::Linear
    };

    Ok(Sequence {
        methylation: Default::default(),
        meta: Default::default(),
        name: if rec.name.is_empty() {
            tr!("Untitled", "Sin título").into()
        } else {
            rec.name
        },
        description: rec.description,
        kind: guess_kind(&residues),
        topology,
        residues,
        features: Vec::new(),
        warnings: Vec::new(),
    })
}

pub(crate) fn guess_kind(residues: &str) -> SeqKind {
    let nucleotide = residues.chars().all(|c| "ACGTURYKMSWBDHVN-.".contains(c));
    if !nucleotide {
        SeqKind::Protein
    } else if residues.contains('U') && !residues.contains('T') {
        SeqKind::Rna
    } else {
        SeqKind::Dna
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn multi_record_crlf_lowercase() {
        let t = ">a desc uno\r\nacgt\r\nacgt\r\n\r\n>b\r\nGGCC\r\n";
        let r = parse(t).unwrap();
        assert_eq!(r.len(), 2);
        assert_eq!(r[0].name, "a");
        assert_eq!(r[0].description, "desc uno");
        assert_eq!(r[0].residues, "ACGTACGT");
        assert_eq!(r[1].residues, "GGCC");
    }

    #[test]
    fn detects_kinds() {
        assert_eq!(parse(">x\nACGU\n").unwrap()[0].kind, SeqKind::Rna);
        assert_eq!(parse(">x\nACGT\n").unwrap()[0].kind, SeqKind::Dna);
        assert_eq!(
            parse(">x\nMKVLAAGIVE*\n").unwrap()[0].kind,
            SeqKind::Protein
        );
    }

    #[test]
    fn circular_hint() {
        let r = parse(">p circular plasmid\nACGT\n").unwrap();
        assert_eq!(r[0].topology, Topology::Circular);
    }

    #[test]
    fn errors() {
        assert!(parse("ACGT\n").is_err());
        assert!(parse(">x\nAC1T\n").is_err());
        assert!(parse(">x\n>y\nACGT\n").is_err());
        assert!(parse("").is_err());
    }
}
