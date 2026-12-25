//! FASTQ parser with streaming support for `.fastq`, `.fq`, `.fastq.gz`, `.fq.gz`.
//!
//! The parser reads records one at a time, reuses buffers, and supports both
//! Phred+33 and Phred+64 quality encodings.

use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

use flate2::read::MultiGzDecoder;

/// Quality score encoding.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, serde::Serialize, serde::Deserialize)]
pub enum QualityEncoding {
    /// Phred+33 (Illumina 1.8+, Sanger) — default.
    #[default]
    Phred33,
    /// Phred+64 (Illumina 1.3–1.7).
    Phred64,
}

impl QualityEncoding {
    /// Convert a quality character to a Phred score.
    ///
    /// Returns `None` for characters below the encoding offset or above Q93;
    /// treating them as Q0 would silently accept corrupted quality strings.
    pub fn to_phred(self, c: u8) -> Option<u8> {
        let offset = match self {
            QualityEncoding::Phred33 => 33,
            QualityEncoding::Phred64 => 64,
        };

        c.checked_sub(offset).filter(|&score| score <= 93)
    }
}

/// Errors that can occur while parsing FASTQ.
#[derive(Debug)]
pub enum FastqError {
    Io(io::Error),
    MissingAt {
        path: String,
        record: usize,
        line: usize,
    },
    InvalidSequenceChar {
        path: String,
        record: usize,
        line: usize,
        ch: char,
    },
    MissingPlus {
        path: String,
        record: usize,
    },
    QualityLengthMismatch {
        path: String,
        record: usize,
        quality_len: usize,
        sequence_len: usize,
    },
    QualityOutOfRange {
        path: String,
        record: usize,
        line: usize,
        encoding: QualityEncoding,
    },
    EmptyFile {
        path: String,
    },
}

impl std::fmt::Display for FastqError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&match self {
            Self::Io(source) => trf!("I/O error: {source}", "error de E/S: {source}"),
            Self::MissingAt { path, record, line } => trf!(
                "file {path}: record {record}: line {line}: expected '@' at start of header",
                "archivo {path}: registro {record}: línea {line}: se esperaba '@' al inicio de la cabecera"
            ),
            Self::InvalidSequenceChar {
                path,
                record,
                line,
                ch,
            } => trf!(
                "file {path}: record {record}: line {line}: invalid sequence character '{ch}'",
                "archivo {path}: registro {record}: línea {line}: carácter de secuencia no válido '{ch}'"
            ),
            Self::MissingPlus { path, record } => trf!(
                "file {path}: record {record}: missing '+' separator line",
                "archivo {path}: registro {record}: falta la línea separadora '+'"
            ),
            Self::QualityLengthMismatch {
                path,
                record,
                quality_len,
                sequence_len,
            } => trf!(
                "file {path}: record {record}: quality length ({quality_len}) != sequence length ({sequence_len})",
                "archivo {path}: registro {record}: longitud de calidad ({quality_len}) != longitud de secuencia ({sequence_len})"
            ),
            Self::QualityOutOfRange {
                path,
                record,
                line,
                encoding,
            } => trf!(
                "file {path}: record {record}: line {line}: quality character out of range for {encoding:?}",
                "archivo {path}: registro {record}: línea {line}: carácter de calidad fuera de rango para {encoding:?}"
            ),
            Self::EmptyFile { path } => trf!(
                "file {path}: empty file or no valid records",
                "archivo {path}: archivo vacío o sin registros válidos"
            ),
        })
    }
}

impl std::error::Error for FastqError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(source) => Some(source),
            _ => None,
        }
    }
}

impl From<io::Error> for FastqError {
    fn from(source: io::Error) -> Self {
        Self::Io(source)
    }
}

/// A single FASTQ record with pre-converted Phred quality scores.
#[derive(Debug, Clone, Default)]
pub struct FastqRecord {
    pub id: String,
    pub description: String,
    pub sequence: String,
    /// Phred quality scores, 0..=93 (already converted from ASCII).
    pub qualities: Vec<u8>,
}

impl FastqRecord {
    /// Clear the record for reuse, preserving allocations.
    pub fn clear(&mut self) {
        self.id.clear();
        self.description.clear();
        self.sequence.clear();
        self.qualities.clear();
    }
}

/// Streaming FASTQ reader.
pub struct FastqReader<R: BufRead> {
    reader: R,
    encoding: QualityEncoding,
    path: String,
    record_count: usize,
    line_number: usize,
    // Reusable buffers
    header_buf: String,
    sequence_buf: String,
    quality_buf: String,
}

/// Longest line accepted, so a newline-free file cannot exhaust memory.
const MAX_LINE: u64 = 256 << 20;

fn read_line_capped<R: BufRead + ?Sized>(
    reader: &mut R,
    buf: &mut String,
    limit: u64,
) -> io::Result<usize> {
    let n = reader.take(limit).read_line(buf)?;
    if n as u64 >= limit && !buf.ends_with('\n') {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "line too long"));
    }
    Ok(n)
}

impl<R: BufRead> FastqReader<R> {
    /// Create a new FASTQ reader.
    pub fn new(reader: R, encoding: QualityEncoding) -> Self {
        Self {
            reader,
            encoding,
            path: String::new(),
            record_count: 0,
            line_number: 0,
            header_buf: String::new(),
            sequence_buf: String::new(),
            quality_buf: String::new(),
        }
    }

    /// Set the source path for error messages.
    pub fn set_path(&mut self, path: &Path) {
        self.path = path.display().to_string();
    }

    /// Read the next record into `record`.
    ///
    /// Returns `Ok(true)` if a record was read, `Ok(false)` at EOF.
    pub fn read_into(&mut self, record: &mut FastqRecord) -> Result<bool, FastqError> {
        record.clear();

        // Read header line (skip empty lines)
        self.header_buf.clear();
        let first_record = self.record_count == 0;
        loop {
            let bytes_read = read_line_capped(&mut self.reader, &mut self.header_buf, MAX_LINE)?;
            self.line_number += 1;
            if bytes_read == 0 {
                // EOF
                if first_record {
                    return Err(FastqError::EmptyFile {
                        path: self.path.clone(),
                    });
                }
                return Ok(false);
            }
            let trimmed = self
                .header_buf
                .trim_end_matches('\n')
                .trim_end_matches('\r');
            // Strip BOM if present at start of file
            let trimmed = trimmed.strip_prefix('\u{feff}').unwrap_or(trimmed);
            if !trimmed.is_empty() {
                self.header_buf = trimmed.to_string();
                break;
            }
            self.header_buf.clear();
        }

        let header = self
            .header_buf
            .trim_end_matches('\n')
            .trim_end_matches('\r');
        if !header.starts_with('@') {
            return Err(FastqError::MissingAt {
                path: self.path.clone(),
                record: self.record_count + 1,
                line: self.line_number,
            });
        }

        let header = &header[1..]; // skip '@'
        let (id, description) = match header.split_once(char::is_whitespace) {
            Some((a, b)) => (a, b.trim()),
            None => (header, ""),
        };
        record.id = id.to_owned();
        record.description = description.to_owned();

        // Read sequence (may span multiple lines)
        self.sequence_buf.clear();
        loop {
            self.quality_buf.clear();
            let bytes_read = read_line_capped(&mut self.reader, &mut self.quality_buf, MAX_LINE)?;
            self.line_number += 1;
            if bytes_read == 0 {
                return Err(FastqError::MissingPlus {
                    path: self.path.clone(),
                    record: self.record_count + 1,
                });
            }
            let line = self
                .quality_buf
                .trim_end_matches('\n')
                .trim_end_matches('\r');
            if line.starts_with('+') {
                break;
            }
            for c in line.chars() {
                if c.is_whitespace() {
                    continue;
                }
                if c.is_ascii_alphabetic() || c == '-' || c == '.' {
                    self.sequence_buf.push(c.to_ascii_uppercase());
                } else {
                    return Err(FastqError::InvalidSequenceChar {
                        path: self.path.clone(),
                        record: self.record_count + 1,
                        line: self.line_number,
                        ch: c,
                    });
                }
            }
        }

        let sequence_len = self.sequence_buf.len();
        if sequence_len == 0 {
            // Empty read: the caller counts it; consume its (empty) quality line.
            self.quality_buf.clear();
            read_line_capped(&mut self.reader, &mut self.quality_buf, MAX_LINE)?;
            self.line_number += 1;
            let quality_len = self.quality_buf.trim_end_matches(['\n', '\r']).len();
            if quality_len != 0 {
                return Err(FastqError::QualityLengthMismatch {
                    path: self.path.clone(),
                    record: self.record_count + 1,
                    quality_len,
                    sequence_len,
                });
            }
            record.sequence.clear();
            record.qualities.clear();
            self.record_count += 1;
            return Ok(true);
        }
        std::mem::swap(&mut record.sequence, &mut self.sequence_buf);

        // Read quality (may span multiple lines)
        self.quality_buf.clear();
        let mut quality_len = 0;
        while quality_len < sequence_len {
            let bytes_read = read_line_capped(&mut self.reader, &mut self.quality_buf, MAX_LINE)?;
            self.line_number += 1;
            if bytes_read == 0 {
                break;
            }
            let line = self
                .quality_buf
                .trim_end_matches('\n')
                .trim_end_matches('\r');
            quality_len += line.len();
            for c in line.chars() {
                let q = u8::try_from(c)
                    .ok()
                    .and_then(|byte| self.encoding.to_phred(byte))
                    .ok_or_else(|| FastqError::QualityOutOfRange {
                        path: self.path.clone(),
                        record: self.record_count + 1,
                        line: self.line_number,
                        encoding: self.encoding,
                    })?;
                record.qualities.push(q);
            }
            self.quality_buf.clear();
        }

        if record.qualities.len() != sequence_len {
            return Err(FastqError::QualityLengthMismatch {
                path: self.path.clone(),
                record: self.record_count + 1,
                quality_len: record.qualities.len(),
                sequence_len,
            });
        }

        self.record_count += 1;
        Ok(true)
    }
}

/// Open a FASTQ file (plain or gzipped) and return a buffered reader.
pub fn open_fastq(path: &Path) -> io::Result<Box<dyn BufRead>> {
    let file = std::fs::File::open(path)?;
    let mut reader = BufReader::new(file);
    // Peek at the first 2 bytes to check for gzip magic without consuming
    let buf = reader.fill_buf()?;
    if buf.len() >= 2 && buf[0] == 0x1f && buf[1] == 0x8b {
        // gzip magic bytes - DON'T consume them; Multi: bgzip/cat-ed files have several members
        let decoder = MultiGzDecoder::new(reader);
        Ok(Box::new(BufReader::with_capacity(1_048_576, decoder)))
    } else {
        // Not gzipped - just use the reader as-is (peek doesn't consume)
        Ok(Box::new(BufReader::with_capacity(1_048_576, reader)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn parse_all(text: &str, encoding: QualityEncoding) -> Result<Vec<FastqRecord>, FastqError> {
        let cursor = Cursor::new(text);
        let mut reader = FastqReader::new(BufReader::new(cursor), encoding);
        let mut records = Vec::new();
        let mut record = FastqRecord::default();
        while reader.read_into(&mut record)? {
            records.push(record.clone());
        }
        Ok(records)
    }

    #[test]
    fn errors_follow_the_language() {
        let error = FastqError::MissingAt {
            path: "a.fq".to_owned(),
            record: 2,
            line: 5,
        };
        assert_eq!(
            error.to_string(),
            "file a.fq: record 2: line 5: expected '@' at start of header"
        );

        crate::i18n::set_lang(crate::i18n::Lang::Es);
        assert_eq!(
            error.to_string(),
            "archivo a.fq: registro 2: línea 5: se esperaba '@' al inicio de la cabecera"
        );
    }

    #[test]
    fn overlong_line_is_rejected() {
        let mut buf = String::new();
        let err = read_line_capped(&mut Cursor::new("A".repeat(1024)), &mut buf, 100).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        buf.clear();
        assert_eq!(
            read_line_capped(&mut Cursor::new("ACGT\n"), &mut buf, 100).unwrap(),
            5
        );
    }

    #[test]
    fn simple_four_line() {
        let fastq = "@seq1 desc\nACGT\n+\nIIII\n";
        let records = parse_all(fastq, QualityEncoding::Phred33).unwrap();
        assert_eq!(records.len(), 1);
        assert_eq!(records[0].id, "seq1");
        assert_eq!(records[0].description, "desc");
        assert_eq!(records[0].sequence, "ACGT");
        assert_eq!(records[0].qualities, vec![40, 40, 40, 40]); // 'I' = 73 - 33 = 40
    }

    #[test]
    fn multiline_sequence_and_quality() {
        let fastq = "@seq1\nACGT\nACGT\n+\nIIII\nIIII\n";
        let records = parse_all(fastq, QualityEncoding::Phred33).unwrap();
        assert_eq!(records.len(), 1);
        assert_eq!(records[0].sequence, "ACGTACGT");
        assert_eq!(records[0].qualities.len(), 8);
    }

    #[test]
    fn multiple_records() {
        let fastq = "@seq1\nACGT\n+\nIIII\n@seq2\nTGCA\n+\nJJJJ\n";
        let records = parse_all(fastq, QualityEncoding::Phred33).unwrap();
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].id, "seq1");
        assert_eq!(records[1].id, "seq2");
    }

    #[test]
    fn crlf_and_bom() {
        let fastq = "\u{feff}@seq1\r\nACGT\r\n+\r\nIIII\r\n";
        let records = parse_all(fastq, QualityEncoding::Phred33).unwrap();
        assert_eq!(records.len(), 1);
        assert_eq!(records[0].sequence, "ACGT");
    }

    #[test]
    fn phred64() {
        let fastq = "@seq1\nACGT\n+\ncccc\n"; // 'c' = 99 - 64 = 35
        let records = parse_all(fastq, QualityEncoding::Phred64).unwrap();
        assert_eq!(records[0].qualities, vec![35, 35, 35, 35]);
    }

    #[test]
    fn error_missing_at() {
        let fastq = "seq1\nACGT\n+\nIIII\n";
        let err = parse_all(fastq, QualityEncoding::Phred33).unwrap_err();
        assert!(matches!(err, FastqError::MissingAt { .. }));
    }

    #[test]
    fn empty_sequence_with_quality_is_rejected() {
        let fastq = "@seq1\n\n+\nIIII\n";
        let err = parse_all(fastq, QualityEncoding::Phred33).unwrap_err();
        assert!(matches!(err, FastqError::QualityLengthMismatch { .. }));
    }

    #[test]
    fn empty_record_is_read_and_next_one_follows() {
        let fastq = "@a\n\n+\n\n@b\nACGT\n+\nIIII\n";
        let records = parse_all(fastq, QualityEncoding::Phred33).unwrap();
        assert_eq!(records.len(), 2);
        assert!(records[0].sequence.is_empty() && records[0].qualities.is_empty());
        assert_eq!(records[1].sequence, "ACGT");
    }

    #[test]
    fn reads_concatenated_gzip_members() {
        use flate2::{Compression, write::GzEncoder};
        use std::io::Write;
        let member = |text: &str| {
            let mut e = GzEncoder::new(Vec::new(), Compression::fast());
            e.write_all(text.as_bytes()).unwrap();
            e.finish().unwrap()
        };
        let mut bytes = member("@a\nACGT\n+\nIIII\n");
        bytes.extend(member("@b\nTTTT\n+\nIIII\n"));
        let path = std::env::temp_dir().join(format!("salas-multigz-{}.fq.gz", std::process::id()));
        std::fs::write(&path, bytes).unwrap();
        let reader = open_fastq(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        let mut reader = FastqReader::new(reader, QualityEncoding::Phred33);
        let mut record = FastqRecord::default();
        let mut n = 0;
        while reader.read_into(&mut record).unwrap() {
            n += 1;
        }
        assert_eq!(n, 2);
    }

    #[test]
    fn error_invalid_sequence_char() {
        let fastq = "@seq1\nAC1T\n+\nIIII\n";
        let err = parse_all(fastq, QualityEncoding::Phred33).unwrap_err();
        assert!(matches!(err, FastqError::InvalidSequenceChar { .. }));
    }

    #[test]
    fn error_missing_plus() {
        let fastq = "@seq1\nACGT\nIIII\n";
        let err = parse_all(fastq, QualityEncoding::Phred33).unwrap_err();
        assert!(matches!(err, FastqError::MissingPlus { .. }));
    }

    #[test]
    fn error_quality_length_mismatch() {
        let fastq = "@seq1\nACGT\n+\nIII\n";
        let err = parse_all(fastq, QualityEncoding::Phred33).unwrap_err();
        assert!(matches!(err, FastqError::QualityLengthMismatch { .. }));
    }

    #[test]
    fn error_quality_out_of_range() {
        // DEL = 127 - 33 = 94 > 93
        let fastq = "@seq1\nACGT\n+\n\x7f\n";
        let err = parse_all(fastq, QualityEncoding::Phred33).unwrap_err();
        assert!(matches!(err, FastqError::QualityOutOfRange { .. }));
    }

    #[test]
    fn empty_file() {
        let fastq = "";
        let err = parse_all(fastq, QualityEncoding::Phred33).unwrap_err();
        assert!(matches!(err, FastqError::EmptyFile { .. }));
    }

    #[test]
    fn whitespace_in_sequence() {
        let fastq = "@seq1\nAC GT\nACGT\n+\nIIIIIIII\n";
        let records = parse_all(fastq, QualityEncoding::Phred33).unwrap();
        assert_eq!(records[0].sequence, "ACGTACGT");
    }

    #[test]
    fn quality_below_encoding_offset_is_rejected() {
        assert_eq!(QualityEncoding::Phred33.to_phred(b' '), None);
        assert_eq!(QualityEncoding::Phred64.to_phred(b'?'), None);
    }

    #[test]
    fn non_ascii_quality_is_rejected() {
        let fastq = "@r\nACGT\n+\nII\u{100}I\n";

        assert!(matches!(
            parse_all(fastq, QualityEncoding::Phred33),
            Err(FastqError::QualityOutOfRange { .. })
        ));
    }
}
