//! Reparto de features en carriles sin solapes.

use crate::analysis::codons::is_orf_kind;
use crate::analysis::orf::qualifier;
use crate::analysis::orf_score::Verdict;
use crate::model::{Feature, Sequence};

pub const MAX_LANES: usize = 8;

pub const HIDDEN: usize = usize::MAX;

#[derive(Clone, Copy)]
pub struct LaneFilter {
    pub annotations: bool,
    pub orfs: bool,
    pub hide_unlikely: bool,
}

fn frame_of(feature: &Feature) -> i32 {
    feature
        .qualifier(qualifier::FRAME)
        .and_then(|value| value.trim().parse::<i32>().ok())
        .unwrap_or(0)
}

fn lane_is_free(lane: &[(usize, usize)], ranges: &[(usize, usize)]) -> bool {
    ranges.iter().all(|&(start, end)| {
        lane.iter()
            .all(|&(other_start, other_end)| end <= other_start || start >= other_end)
    })
}

/// API compatible para conjuntos sin procedencia explícita.
pub fn compute_lanes(sequence: &Sequence, filter: LaneFilter) -> (Vec<usize>, usize) {
    compute_lanes_internal(sequence, filter, |index| {
        is_orf_kind(&sequence.features[index].kind)
    })
}

/// Las primeras annotation_count features son anotaciones.
/// Las restantes son predicciones generadas.
///
/// Un feature importado de tipo "ORF" continúa siendo
/// una anotación original.
pub fn compute_lanes_with_origin(
    sequence: &Sequence,
    filter: LaneFilter,
    annotation_count: usize,
) -> (Vec<usize>, usize) {
    let annotation_count = annotation_count.min(sequence.features.len());

    compute_lanes_internal(sequence, filter, |index| index >= annotation_count)
}

fn compute_lanes_internal(
    sequence: &Sequence,
    filter: LaneFilter,
    predicted: impl Fn(usize) -> bool,
) -> (Vec<usize>, usize) {
    let visible = |index: usize| {
        let feature = &sequence.features[index];

        feature.kind != "source"
            && if feature.kind == "ancestry" {
                // Solo existe en la vista mientras la capa está activa.
                true
            } else if predicted(index) {
                filter.orfs
                    && !(filter.hide_unlikely
                        && feature.qualifier(qualifier::VERDICT) == Some(Verdict::Unlikely.label()))
            } else {
                filter.annotations
            }
    };

    let ranges_of = |index: usize| {
        sequence.features[index]
            .ranges
            .iter()
            // An insertion still needs room for its marker.
            .map(|range| (range.start, range.end.max(range.start + 1)))
            .collect::<Vec<_>>()
    };

    let mut lanes = vec![HIDDEN; sequence.features.len()];

    let mut occupied: Vec<Vec<(usize, usize)>> = Vec::new();

    let mut annotations: Vec<usize> = (0..sequence.features.len())
        .filter(|&index| visible(index) && !predicted(index))
        .collect();

    annotations.sort_by_key(|&index| sequence.features[index].start());

    for index in annotations {
        let ranges = ranges_of(index);

        match occupied.iter().position(|lane| lane_is_free(lane, &ranges)) {
            Some(lane) => {
                occupied[lane].extend(ranges);
                lanes[index] = lane;
            }

            None if occupied.len() < MAX_LANES => {
                occupied.push(ranges);

                lanes[index] = occupied.len() - 1;
            }

            None => {}
        }
    }

    let mut predictions: Vec<usize> = (0..sequence.features.len())
        .filter(|&index| visible(index) && predicted(index))
        .collect();

    predictions.sort_by_key(|&index| {
        let feature = &sequence.features[index];

        let frame = frame_of(feature);

        (frame < 0, frame.unsigned_abs(), feature.start())
    });

    let mut frame_lanes: Vec<(i32, usize)> = Vec::new();

    for index in predictions {
        let frame = frame_of(&sequence.features[index]);

        let ranges = ranges_of(index);

        // Reutilizar cualquier carril libre del marco,
        // no solamente el primero que se creó.
        let known = frame_lanes
            .iter()
            .filter(|(candidate, _)| *candidate == frame)
            .map(|&(_, lane)| lane)
            .find(|&lane| lane_is_free(&occupied[lane], &ranges));

        let lane = match known {
            Some(lane) => Some(lane),

            None if occupied.len() < MAX_LANES => {
                occupied.push(Vec::new());

                let lane = occupied.len() - 1;

                frame_lanes.push((frame, lane));

                Some(lane)
            }

            None => None,
        };

        if let Some(lane) = lane {
            occupied[lane].extend(ranges);
            lanes[index] = lane;
        }
    }

    (lanes, occupied.len())
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::model::{SeqKind, Strand};

    fn feature(name: &str, kind: &str, start: usize, end: usize) -> Feature {
        Feature {
            name: name.to_owned(),
            kind: kind.to_owned(),
            strand: Strand::Forward,
            ranges: crate::model::single_range(start..end),
            qualifiers: Vec::new(),
        }
    }

    #[test]
    fn free_lane_detects_overlap() {
        let lane = [(10, 20)];

        assert!(lane_is_free(&lane, &[(20, 30)],));

        assert!(lane_is_free(&lane, &[(0, 10)],));

        assert!(!lane_is_free(&lane, &[(15, 25)],));
    }

    #[test]
    fn imported_orf_is_an_annotation_with_explicit_origin() {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.features = vec![
            feature("Imported", "ORF", 0, 10),
            feature("Predicted", "ORF", 20, 30),
        ];

        let (lanes, _) = compute_lanes_with_origin(
            &sequence,
            LaneFilter {
                annotations: true,
                orfs: false,
                hide_unlikely: false,
            },
            1,
        );

        assert_ne!(lanes[0], HIDDEN,);

        assert_eq!(lanes[1], HIDDEN,);
    }

    #[test]
    fn prediction_layer_does_not_show_original_annotations() {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.features = vec![
            feature("Annotation", "gene", 0, 10),
            feature("Prediction", "ORF", 20, 30),
        ];

        let (lanes, _) = compute_lanes_with_origin(
            &sequence,
            LaneFilter {
                annotations: false,
                orfs: true,
                hide_unlikely: false,
            },
            1,
        );

        assert_eq!(lanes[0], HIDDEN,);

        assert_ne!(lanes[1], HIDDEN,);
    }
}
