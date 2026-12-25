//! ABI (Sanger chromatogram) parser using openreadout-ce.
//!
//! Reads `.ab1` / `.abi` files and extracts base-called sequence with Phred quality scores.
//! Also exposes raw chromatogram trace data for visualization.

use std::io;
use std::path::Path;

use openreadout_ce::AbifReader;
use openreadout_core::reader::{Dataset, FormatReader};

/// Errors that can occur while reading ABI base calls.
#[derive(Debug)]
pub enum AbiError {
    NoBaseCalls {
        path: String,
    },

    MissingColumn {
        path: String,
        column: String,
    },

    ReadTable {
        path: String,
        source: openreadout_core::Error,
    },
}

impl std::fmt::Display for AbiError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&match self {
            Self::NoBaseCalls { path } => trf!(
                "file {path}: no base calls table found",
                "archivo {path}: no hay tabla de bases"
            ),
            Self::MissingColumn { path, column } => trf!(
                "file {path}: base calls table missing required column: {column}",
                "archivo {path}: falta una columna en la tabla de bases: {column}"
            ),
            Self::ReadTable { path, source } => {
                trf!("file {path}: {source}", "archivo {path}: {source}")
            }
        })
    }
}

impl std::error::Error for AbiError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::ReadTable { source, .. } => Some(source),
            _ => None,
        }
    }
}

/// Raw chromatogram trace data (4 dye channels).
#[derive(Debug, Clone, Default, serde::Serialize, serde::Deserialize)]
pub struct ChromatogramData {
    pub a: Vec<i32>,
    pub c: Vec<i32>,
    pub g: Vec<i32>,
    pub t: Vec<i32>,
    /// Peak positions (scan numbers) for each called base.
    pub base_positions: Vec<f32>,
}

/// Open an ABI file (plain, not gzipped) and return a readable source.
pub fn open_abi(path: &Path) -> io::Result<Box<dyn Dataset>> {
    let reader = AbifReader;
    FormatReader::open(&reader, path).map_err(|e| io::Error::other(format!("openreadout: {e}")))
}

/// Read the first base calls table from an ABI dataset.
///
/// Returns (sequence, qualities, chromatogram_data).
pub fn read_base_calls(
    dataset: &mut dyn Dataset,
    path: &Path,
) -> Result<(String, Vec<u8>, ChromatogramData), AbiError> {
    let info = dataset.info().map_err(|e| AbiError::ReadTable {
        path: path.display().to_string(),
        source: e,
    })?;

    // Find base calls table (kind = "base_calls")
    let base_calls_table = info.tables.iter().find(|t| {
        t.extra
            .get("kind")
            .and_then(|v| v.as_str())
            .is_some_and(|s| s == "base_calls")
    });

    let table = base_calls_table.ok_or_else(|| AbiError::NoBaseCalls {
        path: path.display().to_string(),
    })?;

    // Read the full table
    let rows = dataset
        .read_table(table.index, 0, table.row_count)
        .map_err(|e| AbiError::ReadTable {
            path: path.display().to_string(),
            source: e,
        })?;

    // Helper to get column index by name
    let col_idx = |name: &str| -> Result<usize, AbiError> {
        table
            .columns
            .iter()
            .position(|c| c.name == name)
            .ok_or_else(|| AbiError::MissingColumn {
                path: path.display().to_string(),
                column: name.to_string(),
            })
    };

    let base_col = col_idx("base")?;
    // No quality column: the calls are kept, with all-zero qualities (reported as "no quality").
    let qual_col = col_idx("quality").ok();

    // Get base categories (mapping from index to character)
    let missing = |name: &str| AbiError::MissingColumn {
        path: path.display().to_string(),
        column: name.to_string(),
    };
    let base_values = rows.columns.get(base_col).ok_or_else(|| missing("base"))?;
    let qual_values = qual_col.and_then(|c| rows.columns.get(c));

    let base_cats: Vec<String> = table.columns[base_col]
        .extra
        .get("categories")
        .and_then(|v| v.as_array())
        .map(|a| {
            a.iter()
                .filter_map(|v| v.as_str().map(str::to_string))
                .collect()
        })
        .unwrap_or_default();

    // Extract sequence from base column
    let sequence = bases_from_codes(base_values, &base_cats);

    // Extract qualities (Phred scores, already in correct scale)
    let qualities: Vec<u8> = match qual_values {
        Some(values) => values
            .iter()
            .map(|&v| {
                if v.is_finite() {
                    v.clamp(0.0, 93.0).round() as u8
                } else {
                    0
                }
            })
            .collect(),
        None => vec![0; sequence.len()],
    };

    // Try to extract chromatogram data (trace channels)
    let chromatogram = extract_chromatogram(dataset);

    Ok((sequence, qualities, chromatogram))
}

/// Base calls as uppercase text (some files store lowercase calls).
fn bases_from_codes(codes: &[f64], categories: &[String]) -> String {
    codes
        .iter()
        .map(|&v| {
            if v.is_finite() && v >= 0.0 {
                categories.get(v as usize).map_or("N", String::as_str)
            } else {
                "N"
            }
        })
        .collect::<String>()
        .to_ascii_uppercase()
}

/// Extract raw chromatogram trace data from the dataset.
fn extract_chromatogram(dataset: &mut dyn Dataset) -> ChromatogramData {
    let mut chrom = ChromatogramData::default();

    // A trace holds all four dye channels. Trace 0 is the analysed trace
    // (A, C, G, T); if it is unavailable, fall back to the raw trace.
    let mut channels: Vec<Vec<i32>> = Vec::new();
    for trace_idx in 0..2 {
        let Ok(trace) = dataset.read_trace(trace_idx, 0, 0, u64::MAX) else {
            continue;
        };
        let samples: Vec<Vec<i32>> = trace
            .channels
            .iter()
            .map(|ch| ch.iter().map(|&v| v.round() as i32).collect())
            .collect();
        if samples.len() >= 4 {
            channels = samples;
            break;
        }
        if channels.is_empty() {
            channels = samples;
        }
    }

    let mut channels = channels.into_iter();
    chrom.a = channels.next().unwrap_or_default();
    chrom.c = channels.next().unwrap_or_default();
    chrom.g = channels.next().unwrap_or_default();
    chrom.t = channels.next().unwrap_or_default();

    // Try to get base positions (peak locations)
    // This would come from the base calls table "scan" column or similar
    if let Ok(info) = dataset.info()
        && let Some(table) = info.tables.iter().find(|t| {
            t.extra
                .get("kind")
                .and_then(|v| v.as_str())
                .is_some_and(|s| s == "base_calls")
        })
        && let Ok(rows) = dataset.read_table(table.index, 0, table.row_count)
        && let Some(scan_col) = table.columns.iter().position(|c| c.name == "scan")
        && let Some(scan) = rows.columns.get(scan_col)
    {
        chrom.base_positions = scan
            .iter()
            .map(|&v| if v.is_finite() { v as f32 } else { 0.0 })
            .collect();
    }

    chrom
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    #[test]
    fn lowercase_base_calls_are_uppercased() {
        let cats = ["a".to_string(), "c".to_string(), "g".to_string()];
        assert_eq!(
            bases_from_codes(&[0.0, 1.0, 2.0, f64::NAN, 9.0], &cats),
            "ACGNN"
        );
    }

    #[test]
    fn test_open_abi_missing_file() {
        let path = Path::new("/nonexistent/file.ab1");
        let result = open_abi(path);
        assert!(result.is_err());
    }
}
