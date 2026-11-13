use std::ops::Range;
use std::sync::atomic::{AtomicBool, Ordering};

use crate::analysis::alignment::{
    AlignmentConfig, find_local_matches, find_local_matches_cancellable,
};
use crate::analysis::iupac;
use crate::model::Strand;

use super::library::FeatureLibraryEntry;

#[derive(Clone, Copy, Debug)]
pub struct MatchOptions {
    pub min_identity: f32,
    pub min_coverage: f32,
    pub min_length: usize,
}

impl Default for MatchOptions {
    fn default() -> Self {
        Self {
            min_identity: 80.0,
            min_coverage: 70.0,
            // Las features cortas (por ejemplo Shine-Dalgarno o Kozak)
            // también deben pasar al motor de alineamiento.
            min_length: 4,
        }
    }
}

#[derive(Clone, Debug)]
pub struct FeatureMatch {
    pub entry: FeatureLibraryEntry,
    pub ranges: Vec<Range<usize>>,
    pub strand: Strand,
    pub identity: f32,
    pub coverage: f32,
}

impl FeatureMatch {
    pub fn start(&self) -> usize {
        self.ranges.first().map_or(0, |range| range.start)
    }

    pub fn end(&self) -> usize {
        self.ranges.last().map_or(0, |range| range.end)
    }
}

/// Busca las entradas de la biblioteca en una secuencia y en su
/// hebra reversa. Los resultados se ordenan por posición.
pub fn scan(
    entries: &[FeatureLibraryEntry],
    target: &str,
    options: &MatchOptions,
) -> Vec<FeatureMatch> {
    scan_impl(entries, target, options, None).expect("sin cancelación, el escaneo termina")
}

/// Variante cancelable para el escaneo en segundo plano.
pub(crate) fn scan_cancellable(
    entries: &[FeatureLibraryEntry],
    target: &str,
    options: &MatchOptions,
    cancel: &AtomicBool,
) -> Option<Vec<FeatureMatch>> {
    scan_impl(entries, target, options, Some(cancel))
}

fn scan_impl(
    entries: &[FeatureLibraryEntry],
    target: &str,
    options: &MatchOptions,
    cancel: Option<&AtomicBool>,
) -> Option<Vec<FeatureMatch>> {
    let target = normalize(target);
    if target.is_empty() {
        return Some(Vec::new());
    }

    let reverse_target = normalize(&iupac::reverse_complement(&target, false));
    let config = AlignmentConfig::dna_local();
    let mut matches = Vec::new();

    for entry in entries {
        if cancel.is_some_and(|cancel| cancel.load(Ordering::Relaxed)) {
            return None;
        }

        let query = entry.normalized_sequence();
        if query.len() < options.min_length {
            continue;
        }

        let forward_matches = match cancel {
            Some(cancel) => find_local_matches_cancellable(&query, &target, &config, cancel)?,
            None => find_local_matches(&query, &target, &config),
        };

        for alignment in forward_matches {
            let coverage = alignment.query_end.saturating_sub(alignment.query_start) as f32
                / query.len().max(1) as f32
                * 100.0;

            if alignment.identity < options.min_identity
                || coverage < options.min_coverage
                || alignment.target_end.saturating_sub(alignment.target_start) < options.min_length
            {
                continue;
            }

            matches.push(FeatureMatch {
                entry: entry.clone(),
                ranges: crate::model::single_range(alignment.target_start..alignment.target_end),
                strand: Strand::Forward,
                identity: alignment.identity,
                coverage,
            });
        }

        let reverse_matches = match cancel {
            Some(cancel) => {
                find_local_matches_cancellable(&query, &reverse_target, &config, cancel)?
            }
            None => find_local_matches(&query, &reverse_target, &config),
        };

        for alignment in reverse_matches {
            let coverage = alignment.query_end.saturating_sub(alignment.query_start) as f32
                / query.len().max(1) as f32
                * 100.0;

            if alignment.identity < options.min_identity
                || coverage < options.min_coverage
                || alignment.target_end.saturating_sub(alignment.target_start) < options.min_length
            {
                continue;
            }

            let start = target.len().saturating_sub(alignment.target_end);
            let end = target.len().saturating_sub(alignment.target_start);

            matches.push(FeatureMatch {
                entry: entry.clone(),
                ranges: crate::model::single_range(start..end),
                strand: Strand::Reverse,
                identity: alignment.identity,
                coverage,
            });
        }
    }

    matches.sort_by(|left, right| {
        left.start()
            .cmp(&right.start())
            .then_with(|| right.identity.total_cmp(&left.identity))
    });

    let mut unique = Vec::new();
    for candidate in matches {
        if unique.iter().any(|existing: &FeatureMatch| {
            existing.entry.name == candidate.entry.name
                && existing.ranges == candidate.ranges
                && existing.strand == candidate.strand
        }) {
            continue;
        }
        unique.push(candidate);
    }

    Some(unique)
}

fn normalize(sequence: &str) -> String {
    sequence
        .chars()
        .filter(|base| base.is_ascii_alphabetic())
        .map(|base| base.to_ascii_uppercase())
        .map(|base| if base == 'U' { 'T' } else { base })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::features::library::FeatureType;

    fn entry(name: &str, sequence: &str) -> FeatureLibraryEntry {
        FeatureLibraryEntry {
            name: name.to_owned(),
            feature_type: FeatureType::Promoter,
            sequence: sequence.to_owned(),
            description: String::new(),
            source: String::new(),
            tags: Vec::new(),
        }
    }

    #[test]
    fn finds_forward_and_reverse_matches() {
        let sequence = "TAATACGACTCACTATAGGG";
        let reverse = iupac::reverse_complement(sequence, false);
        let target = format!("AAAA{sequence}CCCC{reverse}GGGG");

        let matches = scan(&[entry("T7", sequence)], &target, &MatchOptions::default());

        assert_eq!(matches.len(), 2);
        assert_eq!(matches[0].strand, Strand::Forward);
        assert_eq!(matches[0].ranges, crate::model::single_range(4..24));
        assert_eq!(matches[1].strand, Strand::Reverse);
        assert_eq!(matches[1].ranges, crate::model::single_range(28..48));
    }

    #[test]
    fn thresholds_filter_weak_matches() {
        let target = "AAAAAAAAAAAAAAAAAAAA";
        let query = "CCCCCCCCCCCCCCCCCCCC";

        let matches = scan(&[entry("weak", query)], target, &MatchOptions::default());

        assert!(matches.is_empty());
    }

    #[test]
    fn finds_short_common_features() {
        let entries = [
            entry("Shine-Dalgarno RBS", "AGGAGG"),
            entry("Kozak sequence", "GCCACCATGG"),
        ];
        let target = "TTTTAGGAGGGGGGCCACCATGGAAAA";
        let shine_start = target.find("AGGAGG").unwrap();
        let kozak_start = target.find("GCCACCATGG").unwrap();

        let matches = scan(&entries, target, &MatchOptions::default());

        let shine_dalgarno = matches
            .iter()
            .find(|hit| hit.entry.name == "Shine-Dalgarno RBS")
            .expect("debe encontrar Shine-Dalgarno");
        let kozak = matches
            .iter()
            .find(|hit| hit.entry.name == "Kozak sequence")
            .expect("debe encontrar Kozak");

        assert_eq!(
            shine_dalgarno.ranges,
            crate::model::single_range(shine_start..shine_start + 6)
        );
        assert_eq!(
            kozak.ranges,
            crate::model::single_range(kozak_start..kozak_start + 10)
        );
        assert_eq!(shine_dalgarno.identity, 100.0);
        assert_eq!(kozak.identity, 100.0);
    }
}
