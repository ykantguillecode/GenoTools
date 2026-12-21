use super::ParseError;
use crate::model::{Feature, SeqKind, Sequence, Strand, Topology};

/// Lee entradas UniProtKB/Swiss-Prot en formato plano (ID/AC/DE/FT/SQ/`//`).
pub fn parse(text: &str) -> Result<Vec<Sequence>, ParseError> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut out = Vec::new();
    let mut current: Option<Entry> = None;

    for (i, line) in text.lines().enumerate() {
        let n = i + 1;
        if line.trim() == "//" {
            if let Some(e) = current.take() {
                out.push(e.finish()?);
            }
        } else if let Some(rest) = line.strip_prefix("ID   ") {
            if let Some(e) = current.take() {
                out.push(e.finish()?);
            }
            current = Some(Entry::new(n, rest)?);
        } else if let Some(e) = current.as_mut() {
            e.line(line);
        } else if !line.trim().is_empty() {
            return Err(ParseError::Format {
                line: n,
                msg: tr!("expected an ID line", "se esperaba una línea ID").into(),
            });
        }
    }
    if let Some(e) = current.take() {
        out.push(e.finish()?);
    }
    if out.is_empty() {
        return Err(ParseError::Format {
            line: 1,
            msg: tr!(
                "no UniProt record found (ID is missing)",
                "no se encontró ningún registro UniProt (falta ID)"
            )
            .into(),
        });
    }
    Ok(out)
}

struct RawFeature {
    key: String,
    location: String,
    qualifiers: Vec<(String, String)>,
}

struct Entry {
    line: usize,
    name: String,
    declared_len: Option<usize>,
    accession: Option<String>,
    de: Vec<String>,
    features: Vec<RawFeature>,
    in_sequence: bool,
    residues: String,
}

impl Entry {
    fn new(line: usize, rest: &str) -> Result<Self, ParseError> {
        let mut tokens = rest.split_whitespace();
        let name = tokens.next().ok_or_else(|| ParseError::Format {
            line,
            msg: tr!("ID without a name", "ID sin nombre").into(),
        })?;
        let tokens: Vec<&str> = tokens.collect();
        let declared_len = tokens
            .iter()
            .position(|t| t.trim_end_matches('.') == "AA")
            .and_then(|i| i.checked_sub(1))
            .and_then(|i| tokens[i].parse().ok());
        Ok(Self {
            line,
            name: name.to_owned(),
            declared_len,
            accession: None,
            de: Vec::new(),
            features: Vec::new(),
            in_sequence: false,
            residues: String::new(),
        })
    }

    fn line(&mut self, line: &str) {
        if self.in_sequence {
            self.residues.extend(
                line.chars()
                    .filter(|c| c.is_ascii_alphabetic())
                    .map(|c| c.to_ascii_uppercase()),
            );
        } else if let Some(rest) = line.strip_prefix("AC   ") {
            if self.accession.is_none() {
                self.accession = rest
                    .split(';')
                    .map(str::trim)
                    .find(|t| !t.is_empty())
                    .map(str::to_owned);
            }
        } else if let Some(rest) = line.strip_prefix("DE   ") {
            self.de.push(rest.trim().to_owned());
        } else if let Some(rest) = line.strip_prefix("FT   ") {
            self.feature_line(rest);
        } else if line.starts_with("SQ   ") {
            self.in_sequence = true;
        }
    }

    // No reutiliza `embl.rs`: la tabla FT de UniProt tiene posiciones inciertas (`<1..?`) que se omiten con aviso y otro reparto de columnas.
    fn feature_line(&mut self, rest: &str) {
        let trimmed = rest.trim();
        if trimmed.is_empty() {
            return;
        }
        if !rest.starts_with(' ') {
            let (key, location) = trimmed
                .split_once(char::is_whitespace)
                .unwrap_or((trimmed, ""));
            self.features.push(RawFeature {
                key: key.to_owned(),
                location: location.trim().to_owned(),
                qualifiers: Vec::new(),
            });
        } else if let Some(f) = self.features.last_mut() {
            if let Some(q) = trimmed.strip_prefix('/') {
                let (k, v) = q.split_once('=').unwrap_or((q, ""));
                f.qualifiers.push((k.to_owned(), v.to_owned()));
            } else if let Some((_, v)) = f.qualifiers.last_mut() {
                v.push(' ');
                v.push_str(trimmed);
            }
        }
    }

    fn description(&self) -> String {
        let joined = self.de.join(" ");
        // shortcut: solo el primer RecName/SubName Full=, sin AltName ni Flags, cuando se quiera más.
        let full = ["RecName: Full=", "SubName: Full="]
            .iter()
            .find_map(|p| joined.split_once(p).map(|(_, r)| r));
        let full = full.unwrap_or("");
        let end = full.find([';', '{']).unwrap_or(full.len());
        full[..end].trim().to_owned()
    }

    fn finish(self) -> Result<Sequence, ParseError> {
        if self.residues.is_empty() {
            return Err(ParseError::Format {
                line: self.line,
                msg: trf!(
                    "record '{}' has no sequence",
                    "el registro '{}' no tiene secuencia",
                    self.name
                ),
            });
        }
        let len = self.residues.len();
        let mut warnings = Vec::new();
        if let Some(d) = self.declared_len
            && d != len
        {
            warnings.push(trf!(
                "declared length {d} differs from sequence length {len}",
                "la longitud declarada {d} difiere de la longitud de la secuencia {len}"
            ));
        }

        let mut features = Vec::new();
        let mut source = Feature {
            name: self.name.clone(),
            kind: "source".into(),
            strand: Strand::Forward,
            ranges: vec![0..len],
            qualifiers: Vec::new(),
        };
        if let Some(ac) = &self.accession {
            source
                .qualifiers
                .push(("db_xref".into(), format!("UniProtKB:{ac}")));
        }
        features.push(source);
        for f in &self.features {
            match location(&f.location, len) {
                Some(range) => {
                    let note = f
                        .qualifiers
                        .iter()
                        .find(|(k, _)| k == "note")
                        .map(|(_, v)| v.trim_matches('"').to_owned());
                    features.push(Feature {
                        name: note.unwrap_or_else(|| f.key.clone()),
                        kind: f.key.clone(),
                        strand: Strand::Forward,
                        ranges: vec![range],
                        qualifiers: f
                            .qualifiers
                            .iter()
                            .map(|(k, v)| (k.clone(), v.trim_matches('"').to_owned()))
                            .collect(),
                    });
                }
                None => warnings.push(trf!(
                    "feature {} skipped: position '{}' is uncertain or out of range",
                    "rasgo {} omitido: la posición '{}' es incierta o está fuera de rango",
                    f.key,
                    f.location
                )),
            }
        }

        Ok(Sequence {
            methylation: Default::default(),
            meta: Default::default(),
            name: self.name.clone(),
            description: self.description(),
            kind: SeqKind::Protein,
            topology: Topology::Linear,
            residues: self.residues,
            features,
            warnings,
        })
    }
}

/// `a..b` o `a` (base 1, inclusivo) a un rango semiabierto; `None` si es incierto o no cabe.
fn location(text: &str, len: usize) -> Option<std::ops::Range<usize>> {
    let (a, b) = text.split_once("..").unwrap_or((text, text));
    let (a, b): (usize, usize) = (a.trim().parse().ok()?, b.trim().parse().ok()?);
    (a >= 1 && a <= b && b <= len).then(|| a - 1..b)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn entry(id_len: usize, ft: &str) -> String {
        format!(
            "ID   TEST_HUMAN              Reviewed;          {id_len} AA.
AC   P12345; Q99999;
DE   RecName: Full=Test protein {{ECO:0000255}};
DE   AltName: Full=Other;
{ft}SQ   SEQUENCE   10 AA;  1000 MW;  0000 CRC64;
     MKTAYIAKQR
//
"
        )
    }

    const FT: &str = "FT   CHAIN           2..8
FT                   /note=\"Test chain
FT                   second line\"
FT                   /id=\"PRO_0000000001\"
FT   MOD_RES         5
FT                   /note=\"Phosphoserine\"
";

    #[test]
    fn a_swissprot_entry_becomes_a_protein_document() {
        let s = &parse(&entry(10, FT)).unwrap()[0];
        assert_eq!(s.name, "TEST_HUMAN");
        assert_eq!(s.kind, SeqKind::Protein);
        assert_eq!(s.topology, Topology::Linear);
        assert_eq!(s.residues, "MKTAYIAKQR");
        assert_eq!(s.description, "Test protein");
        assert!(s.warnings.is_empty(), "{:?}", s.warnings);
        let src = &s.features[0];
        assert_eq!(src.kind, "source");
        assert_eq!(src.ranges, vec![0..10]);
        assert!(
            src.qualifiers
                .contains(&("db_xref".into(), "UniProtKB:P12345".into()))
        );
    }

    #[test]
    fn swissprot_features_keep_their_key_and_note() {
        let s = &parse(&entry(10, FT)).unwrap()[0];
        assert_eq!(s.features.len(), 3);
        let chain = &s.features[1];
        assert_eq!(
            (chain.kind.as_str(), chain.ranges.clone()),
            ("CHAIN", vec![1..8])
        );
        assert_eq!(chain.name, "Test chain second line");
        let site = &s.features[2];
        assert_eq!(
            (site.kind.as_str(), site.ranges.clone()),
            ("MOD_RES", vec![4..5])
        );
        assert_eq!(site.name, "Phosphoserine");
    }

    #[test]
    fn an_uncertain_feature_position_is_skipped_with_a_warning() {
        let ft = "FT   DOMAIN          <1..?\nFT   REGION          3..4\n";
        let s = &parse(&entry(10, ft)).unwrap()[0];
        assert_eq!(s.features.len(), 2);
        assert_eq!(s.features[1].kind, "REGION");
        assert_eq!(s.warnings.len(), 1);
        assert!(s.warnings[0].contains("DOMAIN"));
    }

    #[test]
    fn a_declared_length_that_does_not_match_warns() {
        let s = &parse(&entry(99, "")).unwrap()[0];
        assert_eq!(s.warnings.len(), 1);
        assert!(s.warnings[0].contains("99"));
    }

    #[test]
    fn two_entries_in_one_file_open_as_two_documents() {
        let both = format!(
            "{}{}",
            entry(10, ""),
            entry(10, "").replace("TEST_HUMAN", "TWO_HUMAN")
        );
        let v = parse(&both).unwrap();
        assert_eq!(v.len(), 2);
        assert_eq!(v[1].name, "TWO_HUMAN");
    }

    #[test]
    fn a_txt_file_that_is_not_swissprot_is_still_unsupported() {
        let dir = std::env::temp_dir().join(format!("genotools_sp_txt_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (plain, sp) = (dir.join("a.txt"), dir.join("b.txt"));
        std::fs::write(&plain, "hello\n").unwrap();
        std::fs::write(&sp, entry(10, "")).unwrap();
        let plain_err = super::super::read_imported_path(&plain).unwrap_err();
        let sp_ok = super::super::read_imported_path(&sp);
        std::fs::remove_dir_all(&dir).ok();
        let ParseError::Path { source, .. } = plain_err else {
            panic!()
        };
        assert!(matches!(*source, ParseError::Unsupported(_)));
        assert_eq!(sp_ok.unwrap()[0].sequence.kind, SeqKind::Protein);
    }

    #[test]
    fn swissprot_errors_never_panic() {
        assert!(parse("").is_err());
        assert!(parse("DE   no id\n").is_err());
        let t = entry(10, FT);
        for (i, _) in t.char_indices() {
            let _ = parse(&t[..i]);
        }
    }
}
