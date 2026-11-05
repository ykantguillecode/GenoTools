//! Reparto de features en carriles sin solapes.

use crate::analysis::codons::is_orf_kind;
use crate::model::{Feature, Sequence};

pub const MAX_LANES: usize = 8;
/// Carril de los features que no se dibujan.
pub const HIDDEN: usize = usize::MAX;

/// Qué capas están visibles.
#[derive(Clone, Copy)]
pub struct LaneFilter {
    pub annotations: bool,
    pub orfs: bool,
    pub hide_unlikely: bool,
}

fn frame_of(f: &Feature) -> i32 {
    f.qualifier("frame")
        .and_then(|v| v.trim().parse::<i32>().ok())
        .unwrap_or(0)
}

fn lane_is_free(lane: &[(usize, usize)], ranges: &[(usize, usize)]) -> bool {
    ranges
        .iter()
        .all(|&(s, e)| lane.iter().all(|&(os, oe)| e <= os || s >= oe))
}

/// Reparte las features visibles en carriles sin solapes. Las anotaciones van primero
/// (por posición) y los ORFs después, con una fila por marco de lectura.
/// Las capas ocultas quedan en HIDDEN.
pub fn compute_lanes(seq: &Sequence, filter: LaneFilter) -> (Vec<usize>, usize) {
    let visible = |f: &Feature| {
        f.kind != "source"
            && if is_orf_kind(&f.kind) {
                filter.orfs
                    && !(filter.hide_unlikely && f.qualifier("orf_verdict") == Some("unlikely"))
            } else {
                filter.annotations
            }
    };
    let ranges_of = |i: usize| -> Vec<(usize, usize)> {
        seq.features[i]
            .ranges
            .iter()
            .map(|r| (r.start, r.end))
            .collect()
    };

    let mut lanes = vec![HIDDEN; seq.features.len()];
    let mut occupied: Vec<Vec<(usize, usize)>> = Vec::new();

    let mut annots: Vec<usize> = (0..seq.features.len())
        .filter(|&i| visible(&seq.features[i]) && !is_orf_kind(&seq.features[i].kind))
        .collect();
    annots.sort_by_key(|&i| seq.features[i].start());

    for i in annots {
        let ranges = ranges_of(i);
        match occupied.iter().position(|lane| lane_is_free(lane, &ranges)) {
            Some(l) => {
                occupied[l].extend(ranges);
                lanes[i] = l;
            }
            None if occupied.len() < MAX_LANES => {
                occupied.push(ranges);
                lanes[i] = occupied.len() - 1;
            }
            None => {}
        }
    }

    let mut orfs: Vec<usize> = (0..seq.features.len())
        .filter(|&i| visible(&seq.features[i]) && is_orf_kind(&seq.features[i].kind))
        .collect();
    orfs.sort_by_key(|&i| {
        let f = &seq.features[i];
        let fr = frame_of(f);
        (fr < 0, fr.abs(), f.start())
    });

    let mut frame_lane: Vec<(i32, usize)> = Vec::new();
    for i in orfs {
        let fr = frame_of(&seq.features[i]);
        let ranges = ranges_of(i);
        let known = frame_lane.iter().find(|(f, _)| *f == fr).map(|&(_, l)| l);
        let lane = match known {
            Some(l) if lane_is_free(&occupied[l], &ranges) => Some(l),
            _ if occupied.len() < MAX_LANES => {
                occupied.push(Vec::new());
                Some(occupied.len() - 1)
            }
            _ => None,
        };
        if let Some(l) = lane {
            occupied[l].extend(ranges);
            lanes[i] = l;
            if known.is_none() {
                frame_lane.push((fr, l));
            }
        }
    }
    (lanes, occupied.len())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn free_lane_detects_overlap() {
        let lane = [(10, 20)];
        assert!(lane_is_free(&lane, &[(20, 30)]));
        assert!(lane_is_free(&lane, &[(0, 10)]));
        assert!(!lane_is_free(&lane, &[(15, 25)]));
    }
}
