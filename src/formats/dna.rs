use super::{ImportedSequence, ParseError};
use crate::analysis::iupac;
use crate::model::primer::Primer;
use crate::model::{Feature, SeqKind, Sequence, Strand, Topology};
use std::ops::Range;

const MAX_PACKET_SIZE: usize = 64 * 1024 * 1024;

pub fn parse(bytes: &[u8]) -> Result<ImportedSequence, ParseError> {
    if bytes.is_empty() {
        return Err(ParseError::Format {
            line: 1,
            msg: tr!("empty .dna file", "archivo .dna vacío").into(),
        });
    }

    let mut offset = 0;
    let mut sequence: Option<String> = None;
    let mut topology = Topology::Linear;
    let untitled = tr!("Untitled", "Sin título");
    let name = untitled.to_owned();
    let mut description = String::new();
    let mut features = Vec::new();
    let mut primers = Vec::new();
    let mut warnings = Vec::new();

    // Secciones que pueden requerir la secuencia para validarse.
    let mut raw_features: Vec<String> = Vec::new();
    let mut raw_primers: Vec<String> = Vec::new();

    while offset < bytes.len() {
        if bytes.len() - offset < 5 {
            return Err(format_error(tr!("truncated packet", "paquete truncado")));
        }

        let packet_type = bytes[offset];
        let length = u32::from_be_bytes([
            bytes[offset + 1],
            bytes[offset + 2],
            bytes[offset + 3],
            bytes[offset + 4],
        ]) as usize;
        offset += 5;

        if length > MAX_PACKET_SIZE || length > bytes.len().saturating_sub(offset) {
            return Err(format_error(tr!(
                "invalid or truncated packet length",
                "longitud de paquete inválida o truncada"
            )));
        }

        let payload = &bytes[offset..offset + length];
        offset += length;

        match packet_type {
            0x09 => validate_cookie(payload)?,
            0x00 => {
                if sequence.is_some() {
                    return Err(format_error(tr!(
                        "duplicate sequence packet",
                        "paquete de secuencia duplicado"
                    )));
                }
                if payload.is_empty() {
                    return Err(format_error(tr!(
                        "empty sequence packet",
                        "paquete de secuencia vacío"
                    )));
                }

                topology = if payload[0] & 1 != 0 {
                    Topology::Circular
                } else {
                    Topology::Linear
                };

                let residues = std::str::from_utf8(&payload[1..])
                    .map_err(|_| {
                        format_error(tr!(
                            "the sequence is not valid UTF-8",
                            "la secuencia no es UTF-8 válida"
                        ))
                    })?
                    .to_owned();

                if !residues.is_ascii() {
                    return Err(format_error(tr!(
                        "the sequence contains non-ASCII characters",
                        "la secuencia contiene caracteres no ASCII"
                    )));
                }

                if residues.is_empty() {
                    return Err(format_error(tr!(
                        "the sequence is empty",
                        "la secuencia está vacía"
                    )));
                }

                sequence = Some(residues);
            }
            0x06 => {
                let xml = xml_text(payload)?;
                if let Some(value) = child_text(xml, "Comments") {
                    description = value;
                }
            }
            0x0a => {
                let xml = xml_text(payload)?;
                raw_features.push(xml.to_owned());
            }
            0x05 => {
                let xml = xml_text(payload)?;
                raw_primers.push(xml.to_owned());
            }
            _ => warnings.push(trf!(
                "Unrecognized SnapGene packet 0x{packet_type:02x}; skipped.",
                "Paquete SnapGene 0x{packet_type:02x} no reconocido; se omitió."
            )),
        }
    }

    let residues = sequence.ok_or_else(|| {
        format_error(tr!(
            "sequence packet not found",
            "no se encontró el paquete de secuencia"
        ))
    })?;
    let sequence_length = residues.len();

    // Las features y los primers se validan después de conocer la secuencia,
    // porque su orden dentro del archivo puede variar.
    for xml in &raw_features {
        features.extend(parse_features(
            xml,
            sequence_length,
            topology,
            &mut warnings,
        ));
    }

    for xml in &raw_primers {
        primers.extend(parse_primers(xml, &residues, &mut warnings)?);
    }

    if features
        .iter()
        .any(|feature: &Feature| feature.ranges.is_empty())
    {
        return Err(format_error("se encontró una anotación sin coordenadas"));
    }

    Ok(ImportedSequence {
        sequence: Sequence {
            methylation: Default::default(),
            meta: Default::default(),
            name,
            description,
            kind: SeqKind::Dna,
            topology,
            residues,
            features,
            warnings,
        },
        primers,
    })
}

fn validate_cookie(payload: &[u8]) -> Result<(), ParseError> {
    // No imponemos una longitud exacta: las versiones de SnapGene pueden
    // incluir metadatos adicionales tras el prefijo.
    if payload.len() < 14 || &payload[..8] != b"SnapGene" {
        return Err(format_error(tr!(
            "invalid SnapGene header",
            "cabecera SnapGene inválida"
        )));
    }
    Ok(())
}

fn xml_text(payload: &[u8]) -> Result<&str, ParseError> {
    std::str::from_utf8(payload).map_err(|_| {
        format_error(tr!(
            "XML section is not valid UTF-8",
            "sección XML no válida en UTF-8"
        ))
    })
}

fn parse_features(
    xml: &str,
    length: usize,
    topology: Topology,
    warnings: &mut Vec<String>,
) -> Vec<Feature> {
    let mut result = Vec::new();

    'features: for block in blocks(xml, "Feature") {
        let header = opening_tag(block).unwrap_or(block);
        let name = attribute(header, "name")
            .unwrap_or_else(|| tr!("Unnamed feature", "Feature sin nombre").into());
        let kind = attribute(header, "type").unwrap_or_else(|| "misc_feature".into());

        let strand = match attribute(header, "directionality").as_deref() {
            None | Some("1") => Strand::Forward,
            Some("2") => Strand::Reverse,
            Some(value) => {
                warnings.push(trf!(
                    "Feature “{name}” has unrecognized orientation “{value}”; skipped.",
                    "Feature «{name}» tiene orientación «{value}» no reconocida; se omitió."
                ));
                continue;
            }
        };

        let mut ranges = Vec::new();

        for segment in self_closing_tags(block, "Segment") {
            let segment_header = opening_tag(segment).unwrap_or(segment);

            if attribute(segment_header, "type").as_deref() == Some("gap") {
                warnings.push(trf!(
                    "Feature “{name}” contains a gap segment; that segment was skipped.",
                    "Feature «{name}» contiene un segmento gap; se omitió ese segmento."
                ));
                continue;
            }

            let Some(raw_range) = attribute(segment_header, "range") else {
                warnings.push(trf!(
                    "Feature “{name}” has a segment without a range; skipped.",
                    "Feature «{name}» tiene un segmento sin rango; se omitió."
                ));
                continue;
            };

            match parse_range(&raw_range, length, topology, &name) {
                Ok(segment) => ranges.extend(segment),
                Err(reason) => {
                    warnings.push(trf!("{reason}; skipped.", "{reason}; se omitió."));
                    continue 'features;
                }
            }
        }

        if ranges.is_empty() {
            warnings.push(trf!(
                "Feature “{name}” has no importable segments; skipped.",
                "Feature «{name}» no tiene segmentos importables; se omitió."
            ));
            continue;
        }

        if block.contains("color=") {
            warnings.push(trf!("Feature “{name}” has a color, but annotation colors are not kept.", "Feature «{name}» tiene color, pero el modelo interno no conserva colores de anotaciones."));
        }

        let mut qualifiers = Vec::new();

        for qualifier in blocks(block, "Q") {
            let qualifier_header = opening_tag(qualifier).unwrap_or(qualifier);
            let Some(key) = attribute(qualifier_header, "name") else {
                continue;
            };

            for value in self_closing_tags(qualifier, "V") {
                let value_header = opening_tag(value).unwrap_or(value);

                if let Some(text) =
                    attribute(value_header, "text").or_else(|| attribute(value_header, "predef"))
                {
                    qualifiers.push((key.clone(), strip_rich_text(decode_entities(&text))));
                } else if let Some(value) = attribute(value_header, "int") {
                    qualifiers.push((key.clone(), value));
                }
            }
        }

        result.push(Feature {
            name,
            kind,
            strand,
            ranges,
            qualifiers,
        });
    }

    result
}

fn parse_primers(
    xml: &str,
    residues: &str,
    warnings: &mut Vec<String>,
) -> Result<Vec<Primer>, ParseError> {
    let mut result = Vec::new();

    for block in blocks(xml, "Primer") {
        let header = opening_tag(block).unwrap_or(block);
        let name = attribute(header, "name")
            .unwrap_or_else(|| tr!("Unnamed primer", "Primer sin nombre").into());

        let explicit_sequence = attribute(header, "sequence")
            .or_else(|| attribute(header, "seq"))
            .or_else(|| attribute(header, "oligo"));

        let has_explicit_sequence = explicit_sequence.is_some();

        let sites = self_closing_tags(block, "BindingSite");
        let sequence = explicit_sequence.or_else(|| binding_site_bases(sites.first()?, residues));

        let Some(sequence) = sequence else {
            warnings.push(trf!(
                "Primer “{name}” does not contain a complete sequence; skipped.",
                "Primer «{name}» no contiene una secuencia completa; se omitió."
            ));
            continue;
        };

        if !has_explicit_sequence {
            warnings.push(trf!("Primer “{name}” was imported from its binding site; no 5′ tail could be determined.", "Primer «{name}» se importó desde su sitio de unión; no se pudo determinar una cola 5′."));
        }

        if sequence.is_empty() {
            warnings.push(trf!(
                "Primer “{name}” has an empty sequence; skipped.",
                "Primer «{name}» tiene una secuencia vacía; se omitió."
            ));
            continue;
        }

        if !sequence.is_ascii() {
            warnings.push(trf!(
                "Primer “{name}” contains non-ASCII characters; skipped.",
                "Primer «{name}» contiene caracteres no ASCII; se omitió."
            ));
            continue;
        }

        // The tail is whatever precedes the first binding site found at the 3′ end.
        let mut tail_len = 0;
        if has_explicit_sequence && !sites.is_empty() {
            let tail = sites.iter().find_map(|site| {
                let bases = binding_site_bases(site, residues)?;
                let tail = sequence.len().checked_sub(bases.len())?;
                sequence.as_bytes()[tail..]
                    .eq_ignore_ascii_case(bases.as_bytes())
                    .then_some(tail)
            });
            match tail {
                Some(tail) => tail_len = tail,
                None => warnings.push(trf!("Primer “{name}” does not match its binding site; no 5′ tail could be determined.", "Primer «{name}» no coincide con su sitio de unión; no se pudo determinar una cola 5′.")),
            }
        }

        let color = match attribute(header, "color") {
            None => None,
            Some(value) => match parse_color(&value) {
                Some(color) => Some(color),
                None => {
                    warnings.push(trf!(
                        "Primer “{name}” has an unrecognized color; skipped.",
                        "Primer «{name}» tiene un color no reconocido; se omitió."
                    ));
                    None
                }
            },
        };

        result.push(Primer {
            name,
            sequence,
            tail_len,
            color,
        });
    }

    Ok(result)
}

/// Bases of a `BindingSite`, read 5′→3′ on the strand the primer binds.
fn binding_site_bases(site: &str, residues: &str) -> Option<String> {
    let header = opening_tag(site).unwrap_or(site);
    let location = attribute(header, "location")?;
    let range = parse_primer_range(&location, residues.len()).ok()?;
    let bases = residues.get(range)?;

    Some(
        if attribute(header, "boundStrand").as_deref() == Some("1") {
            iupac::reverse_complement(bases, false)
        } else {
            bases.to_owned()
        },
    )
}

fn parse_range(
    value: &str,
    length: usize,
    topology: Topology,
    name: &str,
) -> Result<Vec<Range<usize>>, String> {
    let (start, end) = value.split_once('-').ok_or_else(|| {
        trf!(
            "Feature “{name}” has an invalid range",
            "Feature «{name}» tiene rango inválido"
        )
    })?;

    let start = start.trim().parse::<usize>().map_err(|_| {
        trf!(
            "Feature “{name}” has an invalid coordinate",
            "Feature «{name}» tiene coordenada inválida"
        )
    })?;

    let end = end.trim().parse::<usize>().map_err(|_| {
        trf!(
            "Feature “{name}” has an invalid coordinate",
            "Feature «{name}» tiene coordenada inválida"
        )
    })?;

    if start == 0 || end == 0 || start > length || end > length {
        return Err(trf!(
            "Feature “{name}” is outside the sequence bounds",
            "Feature «{name}» está fuera de los límites de la secuencia"
        ));
    }

    if start > end {
        if topology != Topology::Circular {
            return Err(trf!(
                "Feature “{name}” has a reversed range",
                "Feature «{name}» tiene un rango invertido"
            ));
        }

        return Ok(vec![start - 1..length, 0..end]);
    }

    Ok(crate::model::single_range(start - 1..end))
}

fn parse_primer_range(value: &str, length: usize) -> Result<Range<usize>, ParseError> {
    let (start, end) = value.split_once('-').ok_or_else(|| {
        format_error(tr!(
            "invalid primer binding site",
            "sitio de unión de primer inválido"
        ))
    })?;

    let start = start.trim().parse::<usize>().map_err(|_| {
        format_error(tr!(
            "invalid primer binding site",
            "sitio de unión de primer inválido"
        ))
    })?;

    let end = end.trim().parse::<usize>().map_err(|_| {
        format_error(tr!(
            "invalid primer binding site",
            "sitio de unión de primer inválido"
        ))
    })?;

    if start == 0 || start > end || end > length {
        return Err(format_error(tr!(
            "primer binding site out of bounds",
            "sitio de unión de primer fuera de límites"
        )));
    }

    Ok(start - 1..end)
}

fn parse_color(value: &str) -> Option<[u8; 3]> {
    let value = value.strip_prefix('#')?;
    if value.len() != 6 || !value.is_ascii() {
        return None;
    }

    Some([
        u8::from_str_radix(&value[0..2], 16).ok()?,
        u8::from_str_radix(&value[2..4], 16).ok()?,
        u8::from_str_radix(&value[4..6], 16).ok()?,
    ])
}

fn blocks<'a>(xml: &'a str, tag: &str) -> Vec<&'a str> {
    let close = format!("</{tag}>");

    let mut result = Vec::new();
    let mut cursor = 0;

    while let Some(begin) = find_tag(xml, cursor, tag) {
        let Some(close_offset) = xml[begin..].find(&close) else {
            break;
        };

        let finish = begin + close_offset + close.len();
        result.push(&xml[begin..finish]);
        cursor = finish;
    }

    result
}

fn self_closing_tags<'a>(xml: &'a str, tag: &str) -> Vec<&'a str> {
    let mut result = Vec::new();
    let mut cursor = 0;

    while let Some(begin) = find_tag(xml, cursor, tag) {
        let Some(end) = xml[begin..].find("/>") else {
            break;
        };

        let finish = begin + end + 2;
        result.push(&xml[begin..finish]);
        cursor = finish;
    }

    result
}

fn find_tag(xml: &str, from: usize, tag: &str) -> Option<usize> {
    let needle = format!("<{tag}");

    xml[from..]
        .match_indices(&needle)
        .map(|(relative, _)| from + relative)
        .find(|begin| {
            let after = begin + needle.len();
            matches!(
                xml.as_bytes().get(after),
                Some(b' ') | Some(b'>') | Some(b'/') | Some(b'\n') | Some(b'\r') | Some(b'\t')
            )
        })
}

fn opening_tag(block: &str) -> Option<&str> {
    let end = block.find('>')?;
    Some(&block[..=end])
}

fn attribute(tag: &str, name: &str) -> Option<String> {
    let needle = format!("{name}=\"");
    let mut search_from = 0;

    while let Some(relative) = tag[search_from..].find(&needle) {
        let start = search_from + relative;
        let boundary_ok = start == 0
            || matches!(
                tag.as_bytes()[start - 1],
                b' ' | b'\n' | b'\r' | b'\t' | b'<'
            );

        if boundary_ok {
            let value_start = start + needle.len();
            let value_end = tag[value_start..].find('"')? + value_start;
            return Some(decode_entities(&tag[value_start..value_end]));
        }

        search_from = start + needle.len();
    }

    None
}

fn child_text(xml: &str, tag: &str) -> Option<String> {
    let start = format!("<{tag}>");
    let end = format!("</{tag}>");

    let begin = xml.find(&start)? + start.len();
    let finish = xml[begin..].find(&end)? + begin;

    Some(decode_entities(xml[begin..finish].trim()))
}

/// SnapGene guarda algunos calificadores como HTML; se deja solo el texto.
fn strip_rich_text(text: String) -> String {
    if !text.starts_with("<html>") {
        return text;
    }
    let mut out = String::new();
    let mut in_tag = false;
    for c in text.replace("<br>", " ").chars() {
        match c {
            '<' => in_tag = true,
            '>' => in_tag = false,
            _ if !in_tag => out.push(c),
            _ => {}
        }
    }
    out.trim().to_owned()
}

fn decode_entities(value: &str) -> String {
    value
        .replace("&lt;", "<")
        .replace("&gt;", ">")
        .replace("&quot;", "\"")
        .replace("&apos;", "'")
        .replace("&amp;", "&")
}

fn format_error(message: &str) -> ParseError {
    ParseError::Format {
        line: 1,
        msg: message.to_owned(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn packet(kind: u8, payload: &[u8]) -> Vec<u8> {
        let mut result = vec![kind];
        result.extend((payload.len() as u32).to_be_bytes());
        result.extend(payload);
        result
    }

    #[test]
    fn imports_sequence_features_and_circular_topology() {
        let feature = br#"<Features><Feature name="gene" directionality="2" type="CDS"><Segment range="2-4"/></Feature></Features>"#;

        let mut bytes = packet(0x09, b"SnapGene\0\x01\0\x0f\0\x14");
        bytes.extend(packet(0x00, b"\x01ACGT"));
        bytes.extend(packet(0x0a, feature));

        let sequence = parse(&bytes).expect("valid SnapGene packet stream");

        assert_eq!(sequence.sequence.topology, Topology::Circular);
        assert_eq!(
            sequence.sequence.features[0].ranges,
            crate::model::single_range(1..4)
        );
        assert_eq!(sequence.sequence.features[0].strand, Strand::Reverse);
    }

    #[test]
    fn imports_features_after_primers_and_sequence() {
        let primers =
            br#"<Primers><Primer name="P1"><BindingSite location="1-4" boundStrand="0"/></Primer></Primers>"#;
        let features =
            br#"<Features><Feature name="gene"><Segment range="1-4"/></Feature></Features>"#;

        let mut bytes = packet(0x09, b"SnapGene\0\x01\0\x0f\0\x14");
        bytes.extend(packet(0x05, primers));
        bytes.extend(packet(0x0a, features));
        bytes.extend(packet(0x00, b"\x00ACGT"));

        let imported = parse(&bytes).expect("packet order should not matter");

        assert_eq!(imported.primers[0].sequence, "ACGT");
        assert_eq!(
            imported.sequence.features[0].ranges,
            crate::model::single_range(0..4)
        );
    }

    #[test]
    fn import_errors_switch_to_spanish() {
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        assert_eq!(format_error("x").to_string(), "línea 1: x",);
    }

    #[test]
    fn rejects_truncated_packets() {
        let error = parse(&packet(0x09, b"SnapGene")).expect_err("truncated cookie");
        assert!(error.to_string().contains("header"));
    }

    #[test]
    fn feature_outside_sequence_is_skipped_with_a_warning() {
        let feature =
            br#"<Features><Feature name="bad"><Segment range="1-9"/></Feature></Features>"#;

        let mut bytes = packet(0x09, b"SnapGene\0\x01\0\x0f\0\x14");
        bytes.extend(packet(0x00, b"\x00ACGT"));
        bytes.extend(packet(0x0a, feature));

        let imported = parse(&bytes).expect("a bad feature does not reject the file");

        assert!(imported.sequence.features.is_empty());
        assert!(
            imported
                .sequence
                .warnings
                .iter()
                .any(|warning| warning.contains("outside"))
        );
    }

    #[test]
    fn single_base_feature_imports_as_one_base() {
        let feature =
            br#"<Features><Feature name="one"><Segment range="2-2"/></Feature></Features>"#;

        let mut bytes = packet(0x09, b"SnapGene\0\x01\0\x0f\0\x14");
        bytes.extend(packet(0x00, b"\x00ACGT"));
        bytes.extend(packet(0x0a, feature));

        let imported = parse(&bytes).expect("one-base feature");

        assert_eq!(
            imported.sequence.features[0].ranges,
            crate::model::single_range(1..2)
        );
    }

    #[test]
    fn imports_primer_binding_sequence_with_warning_about_tail() {
        let primers =
            br#"<Primers><Primer name="P1"><BindingSite location="1-4" boundStrand="0"/></Primer></Primers>"#;

        let mut bytes = packet(0x09, b"SnapGene\0\x01\0\x0f\0\x14");
        bytes.extend(packet(0x00, b"\x00ACGT"));
        bytes.extend(packet(0x05, primers));

        let imported = parse(&bytes).expect("valid primer packet");

        assert_eq!(imported.primers[0].sequence, "ACGT");
        assert_eq!(imported.primers[0].tail_len, 0);
        assert!(
            imported
                .sequence
                .warnings
                .iter()
                .any(|warning| warning.contains("tail"))
        );
    }

    fn import_primer(residues: &str, sequence: &str, strand: u8) -> ImportedSequence {
        let primers = format!(
            "<Primers><Primer name=\"P1\" sequence=\"{sequence}\"><BindingSite location=\"1-4\" boundStrand=\"{strand}\"/></Primer></Primers>"
        );
        let mut bytes = packet(0x09, b"SnapGene\0\x01\0\x0f\0\x14");
        bytes.extend(packet(0x00, format!("\0{residues}").as_bytes()));
        bytes.extend(packet(0x05, primers.as_bytes()));
        parse(&bytes).expect("valid primer packet")
    }

    #[test]
    fn explicit_primer_sequence_keeps_its_5_prime_tail() {
        let forward = import_primer("ACGT", "GAATTCacgt", 0);
        assert_eq!(forward.primers[0].tail_len, 6);
        assert!(!forward.sequence.warnings.iter().any(|w| w.contains("tail")));

        let reverse = import_primer("AACC", "GAATTCGGTT", 1);
        assert_eq!(reverse.primers[0].tail_len, 6);
    }

    #[test]
    fn mismatched_binding_site_gives_no_tail_and_a_warning() {
        let imported = import_primer("ACGT", "GAATTCAAAA", 0);
        assert_eq!(imported.primers[0].tail_len, 0);
        assert!(
            imported
                .sequence
                .warnings
                .iter()
                .any(|w| w.contains("tail"))
        );

        // Shorter than its binding site: no match, no panic.
        assert_eq!(import_primer("ACGT", "GT", 0).primers[0].tail_len, 0);
    }

    #[test]
    fn non_ascii_primer_sequence_is_skipped_with_a_warning() {
        let imported = import_primer("ACGT", "AéGT", 0);
        assert!(imported.primers.is_empty());
        assert!(
            imported
                .sequence
                .warnings
                .iter()
                .any(|w| w.contains("ASCII"))
        );
    }

    #[test]
    fn reverse_complement_handles_ambiguity_codes() {
        assert_eq!(iupac::reverse_complement("ACGTRY", false), "RYACGT");

        // U se complementa a A en la ruta de importación, conservando la caja.
        let site = r#"<BindingSite location="1-4" boundStrand="1">"#;
        assert_eq!(binding_site_bases(site, "AUau").as_deref(), Some("atAT"));
    }

    #[test]
    fn rejects_non_ascii_residues() {
        let mut bytes = packet(0x09, b"SnapGene\0\x01\0\x0f\0\x14");
        bytes.extend(packet(0x00, "\x00ACéGT".as_bytes()));
        assert!(parse(&bytes).is_err());
    }

    #[test]
    fn non_ascii_primer_color_does_not_panic() {
        let primers =
            "<Primers><Primer name=\"P1\" sequence=\"ACGT\" color=\"#aé123\"></Primer></Primers>";
        let mut bytes = packet(0x09, b"SnapGene\0\x01\0\x0f\0\x14");
        bytes.extend(packet(0x00, b"\x00ACGT"));
        bytes.extend(packet(0x05, primers.as_bytes()));
        let parsed = parse(&bytes).expect("a bad colour is not fatal");
        assert!(parsed.sequence.warnings.iter().any(|w| w.contains("color")));
    }

    #[test]
    fn rich_text_qualifier_is_stripped() {
        let text = decode_entities(
            "&lt;html&gt;&lt;body&gt;hello&lt;br&gt;world&lt;/body&gt;&lt;/html&gt;",
        );
        assert_eq!(strip_rich_text(text), "hello world");
        assert_eq!(strip_rich_text("plain <b>".into()), "plain <b>");
    }
}
