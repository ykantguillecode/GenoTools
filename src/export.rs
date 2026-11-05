use crate::model::{Feature, SeqKind, Sequence, Strand, Topology};
use std::path::Path;
use std::time::{SystemTime, UNIX_EPOCH};

/// Escribe la secuencia; el formato se decide por la extensión (FASTA si es fa/fasta/fna/faa/fas, GenBank en otro caso).
pub fn write_path(seq: &Sequence, path: &Path) -> std::io::Result<()> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    let text = match ext.as_str() {
        "fa" | "fasta" | "fna" | "faa" | "fas" => to_fasta(seq),
        _ => to_genbank(seq),
    };
    std::fs::write(path, text)
}

pub fn to_fasta(seq: &Sequence) -> String {
    let mut s = format!(">{}", seq.name.replace('\n', " "));
    if !seq.description.is_empty() {
        s.push(' ');
        s.push_str(&seq.description.replace('\n', " "));
    }
    s.push('\n');
    for chunk in seq.residues.as_bytes().chunks(70) {
        s.push_str(std::str::from_utf8(chunk).unwrap_or(""));
        s.push('\n');
    }
    s
}

pub fn to_genbank(seq: &Sequence) -> String {
    let mut out = String::new();

    let name: String = seq.name.split_whitespace().collect::<Vec<_>>().join("_");
    let name: String = name.chars().take(16).collect();
    let name = if name.is_empty() {
        "unnamed".to_owned()
    } else {
        name
    };
    let (unit, mol) = match seq.kind {
        SeqKind::Dna => ("bp", "DNA"),
        SeqKind::Rna => ("bp", "RNA"),
        SeqKind::Protein => ("aa", ""),
    };
    let topo = if seq.topology == Topology::Circular {
        "circular"
    } else {
        "linear"
    };

    out.push_str(&format!(
        "LOCUS       {:<16} {:>11} {}    {:<6}  {:<8} UNK {}\n",
        name,
        seq.len(),
        unit,
        mol,
        topo,
        today()
    ));
    let def = if seq.description.trim().is_empty() {
        "."
    } else {
        seq.description.trim()
    };
    out.push_str(&wrap_words("DEFINITION  ", 12, def, 79));

    out.push_str("FEATURES             Location/Qualifiers\n");
    for f in seq
        .features
        .iter()
        .filter(|f| !f.kind.starts_with("ORF") && f.ranges.iter().any(|r| r.end > r.start))
    {
        chunked(&format!("     {:<15} ", f.kind), &location(f), &mut out);

        let pad = " ".repeat(21);
        let mut quals: Vec<(String, String)> = f.qualifiers.clone();
        if !f.name.is_empty() && !quals.iter().any(|(_, v)| v == &f.name) {
            quals.push(("label".to_owned(), f.name.clone()));
        }
        for (k, v) in &quals {
            let text = if v.is_empty() {
                format!("/{k}")
            } else {
                format!("/{k}=\"{}\"", v.replace('\n', " ").replace('"', "\"\""))
            };
            chunked(&pad, &text, &mut out);
        }
    }

    out.push_str("ORIGIN\n");
    let lower = seq.residues.to_ascii_lowercase();
    for (li, line) in lower.as_bytes().chunks(60).enumerate() {
        out.push_str(&format!("{:>9}", li * 60 + 1));
        for g in line.chunks(10) {
            out.push(' ');
            out.push_str(std::str::from_utf8(g).unwrap_or(""));
        }
        out.push('\n');
    }
    out.push_str("//\n");
    out
}

fn location(f: &Feature) -> String {
    let mut parts: Vec<String> = f
        .ranges
        .iter()
        .filter(|r| r.end > r.start)
        .map(|r| {
            if r.end - r.start == 1 {
                format!("{}", r.start + 1)
            } else {
                format!("{}..{}", r.start + 1, r.end)
            }
        })
        .collect();
    let inner = if parts.len() == 1 {
        parts.remove(0)
    } else {
        format!("join({})", parts.join(","))
    };
    if f.strand == Strand::Reverse {
        format!("complement({inner})")
    } else {
        inner
    }
}

/// Divide `s` en un trozo de ancho <= w (cortando en un espacio si hay) y el resto.
fn split_at_width(s: &str, w: usize) -> (&str, &str) {
    if s.chars().count() <= w {
        return (s, "");
    }
    let idx = s.char_indices().nth(w).map(|(i, _)| i).unwrap_or(s.len());
    match s[..idx].rfind(' ') {
        Some(sp) if sp > 0 => (&s[..sp], &s[sp + 1..]),
        _ => (&s[..idx], &s[idx..]),
    }
}

/// Escribe `text` en líneas de 58 caracteres; la primera con `prefix`, el resto con sangría de 21.
fn chunked(prefix: &str, text: &str, out: &mut String) {
    let pad = " ".repeat(21);
    let mut rest = text;
    let mut first = true;
    loop {
        let (head, tail) = split_at_width(rest, 58);
        out.push_str(if first { prefix } else { &pad });
        out.push_str(head);
        out.push('\n');
        first = false;
        if tail.is_empty() {
            break;
        }
        rest = tail;
    }
}

fn wrap_words(first: &str, indent: usize, text: &str, width: usize) -> String {
    let pad = " ".repeat(indent);
    let mut out = String::new();
    let mut line = first.to_owned();
    let mut empty = true;
    for w in text.split_whitespace() {
        if !empty && line.len() + 1 + w.len() > width {
            out.push_str(&line);
            out.push('\n');
            line = pad.clone();
            empty = true;
        }
        if !empty {
            line.push(' ');
        }
        line.push_str(w);
        empty = false;
    }
    out.push_str(&line);
    out.push('\n');
    out
}

/// Fecha actual en formato GenBank (DD-MON-YYYY), sin dependencias externas.
fn today() -> String {
    const MONTHS: [&str; 12] = [
        "JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC",
    ];
    let secs = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0) as i64;
    let z = secs / 86_400 + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + if m <= 2 { 1 } else { 0 };
    format!("{:02}-{}-{}", d, MONTHS[(m - 1) as usize], y)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats;

    fn sample() -> Sequence {
        let mut s = Sequence::new_empty(SeqKind::Dna);
        s.name = "test".into();
        s.description = "Una secuencia de prueba".into();
        s.topology = Topology::Circular;
        s.residues = "ATGAAATTTGGGCCCTAA".repeat(10);
        s.features.push(Feature {
            name: "gen1".into(),
            kind: "CDS".into(),
            strand: Strand::Reverse,
            ranges: vec![3..30, 40..60],
            qualifiers: vec![("label".into(), "gen1".into())],
        });
        s
    }

    fn sorted(f: &Feature) -> Vec<std::ops::Range<usize>> {
        let mut r = f.ranges.clone();
        r.sort_by_key(|x| x.start);
        r
    }

    #[test]
    fn genbank_round_trip() {
        let s = sample();
        let path = std::env::temp_dir().join("gene_rs_roundtrip.gb");
        write_path(&s, &path).unwrap();
        let back = formats::read_path(&path)
            .map_err(|e| e.to_string())
            .unwrap();
        let b = &back[0];
        assert_eq!(b.residues, s.residues);
        assert_eq!(b.topology, Topology::Circular);
        let f = b.features.iter().find(|f| f.kind == "CDS").unwrap();
        assert_eq!(sorted(f), sorted(&s.features[0]));
        assert_eq!(f.strand, Strand::Reverse);
    }

    #[test]
    fn fasta_round_trip() {
        let s = sample();
        let path = std::env::temp_dir().join("gene_rs_roundtrip.fasta");
        write_path(&s, &path).unwrap();
        let back = formats::read_path(&path)
            .map_err(|e| e.to_string())
            .unwrap();
        assert_eq!(back[0].residues, s.residues);
    }

    #[test]
    fn date_has_genbank_shape() {
        let d = today();
        assert_eq!(d.len(), 11);
        assert_eq!(&d[2..3], "-");
    }
}
