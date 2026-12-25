//! Read filtering for shotgun runs: technology detection, trimming and a streaming pass.

use std::ops::Range;
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};

use crate::analysis::sequencing::accumulator::mott_trim;
use crate::analysis::sequencing::quality::{error_prob_to_phred, phred_to_error_prob};
use crate::analysis::sequencing::report::{
    FileSummary, FilterStats, ReadTech, SequencingTotals, SequencingWarning,
};
use crate::formats::fastq::{FastqReader, FastqRecord, QualityEncoding, open_fastq};

pub(super) const MIN_SHORT_LEN: usize = 35;
pub(super) const MIN_LONG_LEN: usize = 100;
pub(super) const MIN_LONG_Q: f64 = 7.0;
const MOTT_CUTOFF: f64 = 0.05;

/// Long when reads exceed 1000 bp or the mean fidelity is below 97 %.
pub(super) fn detect_tech(totals: &SequencingTotals) -> ReadTech {
    tech_of(totals.max_length, totals.mean_fidelity)
}

fn tech_of(max_length: usize, mean_fidelity: f64) -> ReadTech {
    if max_length > 1000 || mean_fidelity < 0.97 {
        ReadTech::Long
    } else {
        ReadTech::Short
    }
}

/// Technology of one file, from its own summary.
pub(super) fn file_tech(f: &FileSummary) -> ReadTech {
    // Without quality values the technology goes by length alone.
    let fidelity = if f.no_quality {
        1.0
    } else {
        1.0 - 10f64.powf(-f64::from(f.mean_q) / 10.0)
    };
    tech_of(f.max_length, fidelity)
}

/// Warns when the files disagree on technology.
pub(super) fn mixed_technologies(files: &[FileSummary]) -> Option<SequencingWarning> {
    let (mut short, mut long) = (Vec::new(), Vec::new());
    for f in files.iter().filter(|f| f.reads > 0) {
        match file_tech(f) {
            ReadTech::Short => short.push(f.path.clone()),
            ReadTech::Long => long.push(f.path.clone()),
        }
    }
    (!short.is_empty() && !long.is_empty())
        .then_some(SequencingWarning::MixedTechnologies { short, long })
}

/// Stretch of the read that survives filtering; `None` drops the read.
pub(super) fn usable(quality: &[u8], tech: ReadTech) -> Option<Range<usize>> {
    match tech {
        ReadTech::Short => {
            let (start, end) = mott_trim(quality, MOTT_CUTOFF);
            (end - start >= MIN_SHORT_LEN).then_some(start..end)
        }
        ReadTech::Long => {
            if quality.len() < MIN_LONG_LEN {
                return None;
            }
            // La Q media se saca promediando probabilidades de error, no puntuaciones.
            let mean_error =
                quality.iter().map(|&q| phred_to_error_prob(q)).sum::<f64>() / quality.len() as f64;
            (f64::from(error_prob_to_phred(mean_error)) >= MIN_LONG_Q).then_some(0..quality.len())
        }
    }
}

/// Callback with a kept read: bases, Phred scores and the technology of its file.
pub(super) type ReadSink<'a> = dyn FnMut(&[u8], &[u8], ReadTech) -> Result<(), String> + 'a;

/// Streams the FASTQ files and hands each kept (trimmed) read to `f` as bases and Phred scores.
pub(super) fn for_each_read(
    files: &[(PathBuf, ReadTech)],
    encoding: QualityEncoding,
    cancel: &AtomicBool,
    f: &mut ReadSink,
) -> Result<FilterStats, String> {
    let mut stats = FilterStats::default();
    let mut record = FastqRecord::default();
    for &(ref path, tech) in files {
        let reader = open_fastq(path).map_err(|e| {
            trf!(
                "Could not open {}: {}",
                "No se pudo abrir {}: {}",
                path.display(),
                e
            )
        })?;
        let mut reader = FastqReader::new(reader, encoding);
        reader.set_path(path);
        while reader.read_into(&mut record).map_err(|e| e.to_string())? {
            if cancel.load(Ordering::Relaxed) {
                return Err(tr!("Cancelled", "Cancelado").to_string());
            }
            stats.reads_in += 1;
            stats.bases_in += record.qualities.len() as u64;
            if let Some(range) = usable(&record.qualities, tech) {
                stats.reads_kept += 1;
                stats.bases_kept += range.len() as u64;
                f(
                    &record.sequence.as_bytes()[range.clone()],
                    &record.qualities[range],
                    tech,
                )?;
            }
        }
    }
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn totals(max_length: usize, mean_fidelity: f64) -> SequencingTotals {
        SequencingTotals {
            reads: 1,
            bases: 1,
            min_length: 1,
            max_length,
            mean_length: 1.0,
            gc_fraction: 0.5,
            n_fraction: 0.0,
            q20_fraction: 1.0,
            q30_fraction: 1.0,
            mean_q: 30.0,
            mean_fidelity,
            estimated_errors: 0.0,
        }
    }

    #[test]
    fn tech_is_detected_from_the_totals() {
        assert_eq!(detect_tech(&totals(150, 0.999)), ReadTech::Short);
        assert_eq!(detect_tech(&totals(1001, 0.999)), ReadTech::Long);
        assert_eq!(detect_tech(&totals(150, 0.96)), ReadTech::Long);
        assert_eq!(detect_tech(&totals(1000, 0.97)), ReadTech::Short);
    }

    fn file(name: &str, max_length: usize, mean_q: f32) -> FileSummary {
        FileSummary {
            path: PathBuf::from(name),
            reads: 10,
            max_length,
            mean_q,
            ..Default::default()
        }
    }

    #[test]
    fn mixed_short_and_long_files_warn() {
        let short = file("illumina.fastq", 150, 35.0);
        assert!(mixed_technologies(&[short.clone(), file("short2.fastq", 151, 36.0)]).is_none());
        let Some(SequencingWarning::MixedTechnologies { short: s, long: l }) =
            mixed_technologies(&[short, file("ont.fastq", 5000, 12.0)])
        else {
            panic!("expected a warning");
        };
        assert_eq!(s, [PathBuf::from("illumina.fastq")]);
        assert_eq!(l, [PathBuf::from("ont.fastq")]);
    }

    #[test]
    fn short_reads_are_trimmed_and_long_reads_are_not() {
        // 10 bases Q2 + 60 bases Q40 + 10 bases Q2.
        let mut quality = vec![2u8; 10];
        quality.extend([40u8; 60]);
        quality.extend([2u8; 10]);
        assert_eq!(usable(&quality, ReadTech::Short), Some(10..70));
        // Demasiado corta tras el recorte.
        assert_eq!(usable(&quality[..40], ReadTech::Short), None);

        // En lecturas largas la lectura entera se conserva con su Q media.
        let mut long = vec![2u8; 100];
        long.extend([30u8; 400]);
        assert_eq!(usable(&long, ReadTech::Long), Some(0..500));
    }

    #[test]
    fn long_reads_are_filtered_by_mean_error() {
        // Q media por probabilidades: la mitad Q3 pesa más que la mitad Q40.
        let mixed: Vec<u8> = (0..200).map(|i| if i % 2 == 0 { 3 } else { 40 }).collect();
        assert_eq!(usable(&mixed, ReadTech::Long), None);
        assert_eq!(usable(&[8; 200], ReadTech::Long), Some(0..200));
        assert_eq!(usable(&[6; 200], ReadTech::Long), None);
        assert_eq!(usable(&[40; 99], ReadTech::Long), None);
    }
}
