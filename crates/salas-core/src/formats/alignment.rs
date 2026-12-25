//! Lectura de alineamientos ya hechos: FASTA alineado, Clustal y PHYLIP.
//! El formato se detecta por el contenido, no por la extensión.

use super::ParseError;

type Rows = Vec<(String, String)>;

fn fail(line: usize, msg: String) -> ParseError {
    ParseError::Format { line, msg }
}

/// Lee un alineamiento y devuelve `(nombre, secuencia con huecos)` por fila.
pub fn parse(text: &str) -> Result<Rows, ParseError> {
    let first = text.lines().enumerate().find(|(_, l)| !l.trim().is_empty());
    let Some((first_line, first)) = first else {
        return Err(fail(1, tr!("empty file", "archivo vacío").to_owned()));
    };
    let head = first.trim();
    let (rows, starts) = if head.starts_with("CLUSTAL") || head.starts_with("MUSCLE") {
        clustal(text, first_line)
    } else if head.starts_with('>') {
        fasta(text)
    } else if phylip_header(head).is_some() {
        phylip(text, first_line)?
    } else {
        return Err(fail(
            first_line + 1,
            tr!(
                "not an aligned FASTA, Clustal or PHYLIP file",
                "no es un FASTA alineado, Clustal ni PHYLIP"
            )
            .to_owned(),
        ));
    };
    if rows.len() < 2 {
        return Err(fail(
            first_line + 1,
            tr!(
                "an alignment needs at least two sequences",
                "un alineamiento necesita al menos dos secuencias"
            )
            .to_owned(),
        ));
    }
    let width = rows[0].1.len();
    if let Some(i) = rows.iter().position(|r| r.1.len() != width) {
        return Err(fail(
            starts[i],
            trf!(
                "row “{}” has {} columns, the first one has {width}",
                "la fila «{}» tiene {} columnas y la primera {width}",
                rows[i].0,
                rows[i].1.len()
            ),
        ));
    }
    Ok(rows)
}

/// Cada fila con el número de línea (1-based) donde empieza.
type Parsed = (Rows, Vec<usize>);

// No reutiliza `fasta::parse`: aquí hacen falta filas crudas (nombre, texto con huecos) y la línea de cada una, no `Sequence`.
fn fasta(text: &str) -> Parsed {
    let (mut rows, mut starts): (Rows, Vec<usize>) = (Vec::new(), Vec::new());
    for (n, line) in text.lines().enumerate() {
        let line = line.trim();
        if let Some(header) = line.strip_prefix('>') {
            let name = header.split_whitespace().next().unwrap_or("").to_owned();
            rows.push((name, String::new()));
            starts.push(n + 1);
        } else if let Some(row) = rows.last_mut() {
            row.1.extend(line.split_whitespace().flat_map(str::chars));
        }
    }
    (rows, starts)
}

fn clustal(text: &str, header: usize) -> Parsed {
    let (mut rows, mut starts): (Rows, Vec<usize>) = (Vec::new(), Vec::new());
    for (n, line) in text.lines().enumerate().skip(header + 1) {
        // Las líneas de conservación (`*:.`) empiezan con espacio.
        if line.trim().is_empty() || line.starts_with(char::is_whitespace) {
            continue;
        }
        let mut parts = line.split_whitespace();
        let (Some(name), Some(chunk)) = (parts.next(), parts.next()) else {
            continue;
        };
        match rows.iter_mut().find(|r| r.0 == name) {
            Some(row) => row.1.push_str(chunk),
            None => {
                rows.push((name.to_owned(), chunk.to_owned()));
                starts.push(n + 1);
            }
        }
    }
    (rows, starts)
}

fn phylip_header(line: &str) -> Option<(usize, usize)> {
    let mut parts = line.split_whitespace();
    let (n, m) = (parts.next()?.parse().ok()?, parts.next()?.parse().ok()?);
    parts.next().is_none().then_some((n, m))
}

// shortcut: el nombre se separa del resto por espacios (PHYLIP relajado), no por
// las 10 primeras columnas; mejorar si aparecen archivos con nombre pegado.
fn phylip(text: &str, header: usize) -> Result<Parsed, ParseError> {
    let (n, m) = phylip_header(text.lines().nth(header).unwrap_or("")).unwrap_or((0, 0));
    let body: Vec<(usize, &str)> = text
        .lines()
        .enumerate()
        .skip(header + 1)
        .filter(|(_, l)| !l.trim().is_empty())
        .map(|(i, l)| (i + 1, l))
        .collect();
    let squash = |s: &str| s.split_whitespace().collect::<String>();
    let record = |&(line, l): &(usize, &str)| {
        let l = l.trim_start();
        let (name, rest) = l.split_once(char::is_whitespace).unwrap_or((l, ""));
        (line, name.to_owned(), squash(rest))
    };

    // Secuencial: cada registro acumula líneas hasta llegar a `m` columnas.
    let mut seq: Vec<(usize, String, String)> = Vec::new();
    for entry in &body {
        match seq.last_mut() {
            Some(last) if last.2.len() < m => last.2.push_str(&squash(entry.1)),
            _ => seq.push(record(entry)),
        }
    }
    // Intercalado: n primeras líneas con nombre, el resto reparte en ciclo.
    let mut inter: Vec<(usize, String, String)> = body.iter().take(n).map(record).collect();
    if inter.len() == n {
        for (i, entry) in body.iter().skip(n).enumerate() {
            inter[i % n].2.push_str(&squash(entry.1));
        }
    }
    let ok = |v: &Vec<(usize, String, String)>| v.len() == n && v.iter().all(|r| r.2.len() == m);
    let chosen = if ok(&seq) {
        seq
    } else if ok(&inter) {
        inter
    } else {
        // Informa de la primera fila con longitud errónea del intento secuencial.
        let bad = seq.iter().find(|r| r.2.len() != m);
        let (line, name, len) = bad.map_or((header + 1, String::new(), 0), |r| {
            (r.0, r.1.clone(), r.2.len())
        });
        return Err(fail(
            line,
            trf!(
                "PHYLIP expects {n} rows of {m} columns; row “{name}” has {len}",
                "PHYLIP espera {n} filas de {m} columnas; la fila «{name}» tiene {len}"
            ),
        ));
    };
    Ok((
        chosen.iter().map(|r| (r.1.clone(), r.2.clone())).collect(),
        chosen.iter().map(|r| r.0).collect(),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn aligned_fasta_rows_keep_their_gaps() {
        let rows = parse(">a one\nAC-GT\nA\n>b\nACGGT-\n").unwrap();
        assert_eq!(rows[0], ("a".into(), "AC-GTA".into()));
        assert_eq!(rows[1], ("b".into(), "ACGGT-".into()));
    }

    #[test]
    fn clustal_blocks_are_joined_in_order() {
        let text = "CLUSTAL W (1.83) multiple sequence alignment\n\n\
            s1      ACGT-A   6\ns2      ACGTTA   6\n         ****.*\n\n\
            s1      GG\ns2      GC\n         *.\n";
        let rows = parse(text).unwrap();
        assert_eq!(rows[0], ("s1".into(), "ACGT-AGG".into()));
        assert_eq!(rows[1], ("s2".into(), "ACGTTAGC".into()));
    }

    #[test]
    fn phylip_interleaved_and_sequential_give_the_same_rows() {
        let sequential = "2 8\ns1 ACGT-AGG\ns2 ACGTTAGC\n";
        let split = "2 8\ns1 ACGT\n-AGG\ns2 ACGT\nTAGC\n";
        let interleaved = "2 8\ns1 ACGT\ns2 ACGT\n\n-AGG\nTAGC\n";
        let expected = parse(sequential).unwrap();
        assert_eq!(expected[0].1, "ACGT-AGG");
        assert_eq!(parse(split).unwrap(), expected);
        assert_eq!(parse(interleaved).unwrap(), expected);
    }

    #[test]
    fn rows_of_different_length_are_rejected_with_the_line() {
        match parse(">a\nACGT\n>b\nAC\n") {
            Err(ParseError::Format { line, .. }) => assert_eq!(line, 3),
            other => panic!("{other:?}"),
        }
        assert!(parse(">a\nACGT\n").is_err());
        assert!(parse("hello\n").is_err());
    }
}
