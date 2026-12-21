use super::ParseError;
use crate::model::{Feature, SeqKind, Sequence, Strand, Topology};
use std::ops::Range;

#[derive(PartialEq)]
pub(super) enum Section {
    Header,
    Features,
    Origin,
}

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Continuing {
    None,
    Authors,
    Comment,
}

pub(super) struct Builder {
    pub(super) locus_line: usize,
    pub(super) name: String,
    pub(super) declared_len: Option<usize>,
    pub(super) kind: SeqKind,
    pub(super) topology: Topology,
    pub(super) definition: String,
    pub(super) in_definition: bool,
    pub(super) meta: crate::model::Metadata,
    /// Campo de metadatos cuyas líneas de continuación se están leyendo.
    pub(super) continuing: Continuing,
    pub(super) section: Section,
    pub(super) feature_lines: Vec<(usize, String)>,
    pub(super) residues: String,
}

pub fn parse(text: &str) -> Result<Vec<Sequence>, ParseError> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut out = Vec::new();
    let mut current: Option<Builder> = None;

    for (i, line) in text.lines().enumerate() {
        let n = i + 1;

        if line.starts_with("LOCUS") {
            if let Some(b) = current.take() {
                out.push(finish(b)?);
            }
            current = Some(parse_locus(line, n)?);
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
                msg: tr!("expected a LOCUS line", "se esperaba una línea LOCUS").into(),
            });
        };

        match b.section {
            Section::Origin => {
                b.residues.extend(
                    line.chars()
                        .filter(|c| c.is_ascii_alphabetic())
                        .map(|c| c.to_ascii_uppercase()),
                );
            }
            Section::Features => {
                if line.starts_with("ORIGIN") {
                    b.section = Section::Origin;
                } else if line.starts_with(|c: char| !c.is_whitespace()) {
                    // CONTIG, BASE COUNT u otras cabeceras: se ignoran
                } else if !line.trim().is_empty() {
                    b.feature_lines.push((n, line.to_owned()));
                }
            }
            Section::Header => {
                if line.trim().is_empty() {
                    // línea en blanco (p. ej. dentro de COMMENT): ni añade texto ni corta la continuación
                    continue;
                }
                let top_level = !line.starts_with(' ');
                if top_level {
                    b.continuing = Continuing::None;
                }
                if let Some(rest) = line.strip_prefix("DEFINITION") {
                    b.definition = rest.trim().to_owned();
                    b.in_definition = true;
                } else if line.starts_with("FEATURES") {
                    b.section = Section::Features;
                    b.in_definition = false;
                } else if line.starts_with("ORIGIN") {
                    b.section = Section::Origin;
                    b.in_definition = false;
                } else if let Some(rest) = line.strip_prefix("ACCESSION") {
                    b.in_definition = false;
                    // shortcut: solo el primer accession, no se guardan los secundarios, ampliar si hace falta
                    b.meta.accession = rest.split_whitespace().next().unwrap_or("").to_owned();
                } else if let Some(rest) = line.strip_prefix("COMMENT") {
                    b.in_definition = false;
                    b.meta.comment = rest.trim().to_owned();
                    b.continuing = Continuing::Comment;
                } else if let Some(rest) = line.trim_start().strip_prefix("AUTHORS")
                    && !top_level
                {
                    // shortcut: solo los autores de la primera referencia, varias referencias cuando se editen
                    if b.meta.author.is_empty() {
                        b.meta.author = rest.trim().to_owned();
                        b.continuing = Continuing::Authors;
                    }
                } else if line.starts_with("            ") && b.continuing != Continuing::None {
                    let field = match b.continuing {
                        Continuing::Authors => &mut b.meta.author,
                        _ => &mut b.meta.comment,
                    };
                    field.push(' ');
                    field.push_str(line.trim());
                } else if line.starts_with(' ') && b.in_definition {
                    b.definition.push(' ');
                    b.definition.push_str(line.trim());
                } else if !line.starts_with(' ') {
                    b.in_definition = false;
                } else {
                    // Otra subcabecera de REFERENCE (TITLE, JOURNAL): corta la continuación.
                    b.continuing = Continuing::None;
                }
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
                "no GenBank record found (LOCUS is missing)",
                "no se encontró ningún registro GenBank (falta LOCUS)"
            )
            .into(),
        });
    }
    Ok(out)
}

fn parse_locus(line: &str, n: usize) -> Result<Builder, ParseError> {
    let tokens: Vec<&str> = line.split_whitespace().collect();
    let name = tokens.get(1).ok_or_else(|| ParseError::Format {
        line: n,
        msg: tr!("LOCUS without a name", "LOCUS sin nombre").into(),
    })?;

    // Longitud: primer token numérico tras el nombre; la unidad es el siguiente.
    let len_idx = (2..tokens.len()).find(|&i| tokens[i].parse::<usize>().is_ok());
    let declared_len = len_idx.and_then(|i| tokens[i].parse().ok());
    let unit = len_idx
        .and_then(|i| tokens.get(i + 1))
        .map(|u| u.to_lowercase())
        .unwrap_or_default();

    let rest: Vec<String> = tokens
        .iter()
        .skip(len_idx.map(|i| i + 1).unwrap_or(2))
        .map(|t| t.to_lowercase())
        .collect();

    let topology = if rest.iter().any(|t| t == "circular") {
        Topology::Circular
    } else {
        Topology::Linear
    };
    let kind = if unit == "aa" {
        SeqKind::Protein
    } else if rest.iter().any(|t| t.contains("rna")) {
        SeqKind::Rna
    } else {
        SeqKind::Dna
    };

    let mut b = Builder::new(n, (*name).to_owned());
    b.declared_len = declared_len;
    b.kind = kind;
    b.topology = topology;
    Ok(b)
}

impl Builder {
    pub(super) fn new(line: usize, name: String) -> Builder {
        Builder {
            locus_line: line,
            name,
            declared_len: None,
            kind: SeqKind::Dna,
            topology: Topology::Linear,
            definition: String::new(),
            in_definition: false,
            meta: Default::default(),
            continuing: Continuing::None,
            section: Section::Header,
            feature_lines: Vec::new(),
            residues: String::new(),
        }
    }
}

pub(super) fn finish(b: Builder) -> Result<Sequence, ParseError> {
    if b.residues.is_empty() {
        return Err(ParseError::Format {
            line: b.locus_line,
            msg: trf!(
                "record '{}' has no sequence (empty ORIGIN)",
                "el registro '{}' no tiene secuencia (ORIGIN vacío)",
                b.name
            ),
        });
    }

    let mut warnings = Vec::new();
    if let Some(d) = b.declared_len
        && d != b.residues.len()
    {
        warnings.push(trf!(
            "declared length {d} differs from sequence length {}",
            "la longitud declarada {d} difiere de la longitud de la secuencia {}",
            b.residues.len()
        ));
    }
    let features = parse_features(
        &b.feature_lines,
        b.residues.len(),
        b.topology == Topology::Circular,
        &mut warnings,
    );

    Ok(Sequence {
        methylation: Default::default(),
        meta: b.meta,
        name: b.name,
        description: b.definition.trim_end_matches('.').trim().to_owned(),
        kind: b.kind,
        topology: b.topology,
        residues: b.residues,
        features,
        warnings,
    })
}

struct RawFeature {
    line: usize,
    key: String,
    location: String,
    qualifiers: Vec<(String, String)>,
}

pub(super) fn parse_features(
    lines: &[(usize, String)],
    seq_len: usize,
    circular: bool,
    warnings: &mut Vec<String>,
) -> Vec<Feature> {
    let mut raws: Vec<RawFeature> = Vec::new();

    for (n, l) in lines {
        let trimmed = l.trim();
        let indent = l.len() - l.trim_start().len();

        if indent < 10 {
            // nueva feature: "     CDS             complement(1..6)"
            let (key, loc) = trimmed
                .split_once(char::is_whitespace)
                .map(|(k, r)| (k, r.trim()))
                .unwrap_or((trimmed, ""));
            raws.push(RawFeature {
                line: *n,
                key: key.to_owned(),
                location: loc.to_owned(),
                qualifiers: Vec::new(),
            });
        } else if let Some(cur) = raws.last_mut() {
            // una línea con '/' dentro de un valor entre comillas aún abierto es continuación
            let open_quote = cur
                .qualifiers
                .last()
                .is_some_and(|(_, v)| v.starts_with('"') && v.matches('"').count() % 2 == 1);
            if let Some(q) = trimmed.strip_prefix('/').filter(|_| !open_quote) {
                let (k, v) = q.split_once('=').unwrap_or((q, ""));
                cur.qualifiers.push((k.to_owned(), v.to_owned()));
            } else if let Some((k, v)) = cur.qualifiers.last_mut() {
                if k != "translation" {
                    v.push(' ');
                }
                v.push_str(trimmed);
            } else {
                cur.location.push_str(trimmed);
            }
        }
    }

    let mut out = Vec::new();
    for raw in raws {
        match parse_location(&raw.location) {
            Ok((mut ranges, strand)) => {
                if ranges.iter().any(|r| r.end > seq_len) {
                    warnings.push(trf!(
                        "line {}: feature {} extends past the sequence",
                        "línea {}: la feature {} sale fuera de la secuencia",
                        raw.line,
                        raw.key
                    ));
                    continue;
                }
                // `{len}^1` is the insertion site at the origin of a circular sequence.
                if circular {
                    for range in &mut ranges {
                        if range.start == seq_len && range.end == seq_len {
                            *range = 0..0;
                        }
                    }
                }
                let qualifiers: Vec<(String, String)> = raw
                    .qualifiers
                    .into_iter()
                    .map(|(k, v)| {
                        let v = v
                            .strip_prefix('"')
                            .and_then(|v| v.strip_suffix('"'))
                            .unwrap_or(&v)
                            .replace("\"\"", "\"");
                        (k, v)
                    })
                    .collect();
                out.push(Feature {
                    name: feature_name(&raw.key, &qualifiers),
                    kind: raw.key,
                    strand,
                    ranges,
                    qualifiers,
                });
            }
            Err(e) => warnings.push(trf!(
                "line {}: feature {} skipped ({e})",
                "línea {}: feature {} omitida ({e})",
                raw.line,
                raw.key
            )),
        }
    }
    out
}

pub(crate) fn feature_name(key: &str, quals: &[(String, String)]) -> String {
    for wanted in ["label", "gene", "product", "standard_name", "name"] {
        if let Some((_, v)) = quals.iter().find(|(k, _)| k == wanted)
            && !v.is_empty()
        {
            return v.clone();
        }
    }
    key.to_owned()
}

// ---------- localizaciones ----------

pub(crate) fn parse_location(raw: &str) -> Result<(Vec<Range<usize>>, Strand), String> {
    let s: String = raw.chars().filter(|c| !c.is_whitespace()).collect();
    let mut parts = Vec::new();
    parse_expr(&s, &mut parts, false, 0)?;
    if parts.is_empty() {
        return Err(tr!("empty location", "localización vacía").into());
    }
    let reverse = parts[0].1;
    if parts.iter().any(|(_, c)| *c != reverse) {
        return Err(tr!("mixed-strand location", "localización de hebras mixtas").into());
    }
    let strand = if reverse {
        Strand::Reverse
    } else {
        Strand::Forward
    };
    Ok((parts.into_iter().map(|(r, _)| r).collect(), strand))
}

/// Devuelve una localización GenBank equivalente a los rangos
/// y la hebra indicada.
pub(crate) fn location_string(
    ranges: &[Range<usize>],
    strand: Strand,
    circular_len: Option<usize>,
) -> String {
    let spans: Vec<String> = ranges
        .iter()
        .map(|range| {
            if range.start == range.end {
                match circular_len {
                    Some(len) if range.start == 0 || range.start == len => format!("{len}^1"),
                    _ => format!("{}^{}", range.start, range.start + 1),
                }
            } else {
                format!("{}..{}", range.start + 1, range.end)
            }
        })
        .collect();

    let core = if spans.len() == 1 {
        spans.into_iter().next().unwrap_or_default()
    } else {
        format!("join({})", spans.join(","))
    };

    if strand == Strand::Reverse {
        format!("complement({core})")
    } else {
        core
    }
}

fn parse_expr(
    s: &str,
    out: &mut Vec<(Range<usize>, bool)>,
    comp: bool,
    depth: usize,
) -> Result<(), String> {
    if depth > 32 {
        return Err("localización demasiado anidada".into());
    }
    if let Some(inner) = call(s, "complement") {
        return parse_expr(inner, out, true, depth + 1);
    }
    if let Some(inner) = call(s, "join").or_else(|| call(s, "order")) {
        let start = out.len();
        for part in split_top(inner) {
            parse_expr(part, out, comp, depth + 1)?;
        }
        // join(complement(a),complement(b)) se guarda como complement(join(b,a)).
        if !comp && out.len() > start && out[start..].iter().all(|(_, c)| *c) {
            out[start..].reverse();
        }
        return Ok(());
    }
    out.push((parse_span(s)?, comp));
    Ok(())
}

fn call<'a>(s: &'a str, name: &str) -> Option<&'a str> {
    s.strip_prefix(name)?.strip_prefix('(')?.strip_suffix(')')
}

fn split_top(s: &str) -> Vec<&str> {
    let mut parts = Vec::new();
    let mut depth = 0i32;
    let mut start = 0;
    for (i, c) in s.char_indices() {
        match c {
            '(' => depth += 1,
            ')' => depth -= 1,
            ',' if depth == 0 => {
                parts.push(&s[start..i]);
                start = i + 1;
            }
            _ => {}
        }
    }
    parts.push(&s[start..]);
    parts
}

fn parse_span(s: &str) -> Result<Range<usize>, String> {
    let num = |t: &str| -> Result<usize, String> {
        t.trim_start_matches(['<', '>'])
            .parse::<usize>()
            .map_err(|_| trf!("invalid position '{t}'", "posición no válida '{t}'"))
    };

    // Entre dos bases (a^b): inserción de longitud cero.
    if let Some((a, b)) = s.split_once('^') {
        let a = num(a)?;
        num(b)?;
        return Ok(a..a);
    }

    let (a, b) = if let Some((a, b)) = s.split_once("..") {
        (num(a)?, num(b)?)
    } else if let Some((a, b)) = s.split_once('.') {
        (num(a)?, num(b)?) // "una base dentro de a.b": se aproxima por el rango
    } else {
        let n = num(s)?;
        (n, n)
    };

    if a == 0 || a > b {
        return Err(trf!("invalid range '{s}'", "rango no válido '{s}'"));
    }
    Ok(a - 1..b)
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAMPLE: &str = "\
LOCUS       pTest                     30 bp    DNA     circular SYN 07-MAR-2017
DEFINITION  Test plasmid
            second line.
ACCESSION   .
FEATURES             Location/Qualifiers
     source          1..30
                     /organism=\"synthetic\"
     CDS             complement(join(1..6,
                     10..15))
                     /label=geneA
                     /note=\"hola
                     mundo\"
     promoter        20..25
                     /label=P1
ORIGIN
        1 atgcgtacgt tagctagcta gctaggatcc
//
";

    #[test]
    fn two_references_and_a_multiline_comment_with_a_blank_line() {
        let gb = "LOCUS       t   10 bp    DNA     linear SYN 07-MAR-2017\nACCESSION   X1 X2\nREFERENCE   1  (bases 1 to 10)\n  AUTHORS   Ann, B.\n            Cruz, D.\n  TITLE     one\nREFERENCE   2\n  AUTHORS   Other, Z.\nCOMMENT     first\n            second\n            \n            third\nFEATURES             Location/Qualifiers\n     gene            1..5\nORIGIN\n        1 atgcgtacgt\n//\n";
        let s = &parse(gb).unwrap()[0];
        assert_eq!(s.meta.accession, "X1");
        assert_eq!(s.meta.author, "Ann, B. Cruz, D.");
        assert_eq!(s.meta.comment, "first second third");
        assert_eq!(s.features.len(), 1);
    }

    #[test]
    fn qualifier_quotes_and_slash_continuation() {
        let gb = "LOCUS       t   10 bp    DNA     linear SYN 07-MAR-2017\nFEATURES             Location/Qualifiers\n     gene            1..5\n                     /note=\"say \"\"hi\"\"\"\n                     /label=\"see\n                     /usr/x\"\nORIGIN\n        1 atgcgtacgt\n//\n";
        let f = &parse(gb).unwrap()[0].features[0];
        assert_eq!(f.qualifiers[0], ("note".into(), "say \"hi\"".into()));
        assert_eq!(f.qualifiers[1], ("label".into(), "see /usr/x".into()));
        assert_eq!(f.qualifiers.len(), 2);
    }

    #[test]
    fn deeply_nested_location_errs() {
        let s = "complement(".repeat(10_000) + "1..2" + &")".repeat(10_000);
        assert!(parse_location(&s).is_err());
    }

    #[test]
    fn parses_sample() {
        let r = parse(SAMPLE).unwrap();
        assert_eq!(r.len(), 1);
        let s = &r[0];
        assert_eq!(s.name, "pTest");
        assert_eq!(s.topology, Topology::Circular);
        assert_eq!(s.kind, SeqKind::Dna);
        assert_eq!(s.len(), 30);
        assert_eq!(s.description, "Test plasmid second line");
        assert_eq!(s.features.len(), 3);
        assert!(s.warnings.is_empty());

        let cds = &s.features[1];
        assert_eq!(cds.name, "geneA");
        assert_eq!(cds.strand, Strand::Reverse);
        assert_eq!(cds.ranges, vec![0..6, 9..15]);
        assert_eq!(cds.qualifier("note"), Some("hola mundo"));

        let p = &s.features[2];
        assert_eq!(p.name, "P1");
        assert_eq!(p.strand, Strand::Forward);
        assert_eq!(p.ranges, crate::model::single_range(19..25));
    }

    #[test]
    fn locations() {
        assert_eq!(
            parse_location("<1..206").unwrap().0,
            crate::model::single_range(0..206)
        );
        assert_eq!(
            parse_location("4821..>5028").unwrap().0,
            crate::model::single_range(4820..5028)
        );
        assert_eq!(
            parse_location("7").unwrap().0,
            crate::model::single_range(6..7)
        );
        assert!(parse_location("J00194.1:100..202").is_err());
        assert!(parse_location("0..5").is_err());
    }

    #[test]
    fn rna_and_errors() {
        let t = "LOCUS       x      4 bp    ss-RNA     linear   VRL 01-JAN-2000\nORIGIN\n        1 acgu\n//\n";
        let r = parse(t).unwrap();
        assert_eq!(r[0].kind, SeqKind::Rna);
        assert_eq!(r[0].topology, Topology::Linear);

        assert!(parse("LOCUS x 4 bp DNA linear\nORIGIN\n//\n").is_err());
        assert!(parse("hola\n").is_err());
        assert!(parse("").is_err());
    }

    #[test]
    fn insertion_location_round_trips() {
        for location in ["5^6", "0^1"] {
            let (ranges, strand) = parse_location(location).unwrap();
            assert_eq!(location_string(&ranges, strand, None), location);
        }
    }

    #[test]
    fn join_of_complements_keeps_reading_order() {
        let (r1, s1) = parse_location("join(complement(1..6),complement(10..15))").unwrap();
        let (r2, s2) = parse_location("complement(join(10..15,1..6))").unwrap();
        assert_eq!((&r1, s1), (&r2, s2));
        assert_eq!(s1, Strand::Reverse);
    }

    #[test]
    fn mixed_strand_join_is_skipped_with_warning() {
        assert!(parse_location("join(1..3,complement(5..8))").is_err());
        let gb = "LOCUS       t   10 bp    DNA     linear SYN 07-MAR-2017\nFEATURES             Location/Qualifiers\n     gene            join(1..3,complement(5..8))\nORIGIN\n        1 atgcgtacgt\n//\n";
        let r = &parse(gb).unwrap()[0];
        assert!(r.features.is_empty());
        assert!(!r.warnings.is_empty());
    }

    #[test]
    fn truncated_genbank_never_panics() {
        for i in (0..=SAMPLE.len()).filter(|&i| SAMPLE.is_char_boundary(i)) {
            let _ = parse(&SAMPLE[..i]);
        }
    }
}
