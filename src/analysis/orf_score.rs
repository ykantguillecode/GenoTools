//! Puntuación heurística de un ORF: señal de inicio (Shine-Dalgarno o Kozak)
//! y probabilidad de que su longitud sea fruto del azar.

use crate::analysis::genetic_code::GeneticCode;
use crate::analysis::iupac::{complement, dna_base};
use crate::analysis::orf::{Orf, qualifier};
use crate::model::{Feature, Sequence, Strand, Topology};

#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub enum Organism {
    #[default]
    Bacterial,
    Eukaryotic,
}

impl Organism {
    pub const ALL: [Organism; 2] = [Organism::Bacterial, Organism::Eukaryotic];

    pub fn label(self) -> &'static str {
        match self {
            Organism::Bacterial => tr!("Bacterial (Shine-Dalgarno)", "Bacteriana (Shine-Dalgarno)"),
            Organism::Eukaryotic => tr!("Eukaryotic (Kozak)", "Eucariota (Kozak)"),
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Verdict {
    Likely,
    Possible,
    Unlikely,
}

impl Verdict {
    pub fn label(self) -> &'static str {
        match self {
            Verdict::Likely => "likely",
            Verdict::Possible => "possible",
            Verdict::Unlikely => "unlikely",
        }
    }
}

pub struct OrfScore {
    pub signal: &'static str,
    pub strength: Option<&'static str>,
    pub start_score: Option<f32>,
    pub chance_e: f64,
    pub verdict: Verdict,
}

impl OrfScore {
    pub fn add_qualifiers(&self, f: &mut Feature) {
        let start = match (self.strength, self.start_score) {
            (Some(s), Some(v)) => format!("{} {} ({:.2})", self.signal, s, v),
            _ => format!("{} n/a", self.signal),
        };
        f.qualifiers
            .push((qualifier::START_SIGNAL.to_owned(), start));
        f.qualifiers.push((
            qualifier::CHANCE_E.to_owned(),
            format!("{:.1e}", self.chance_e),
        ));
        f.qualifiers.push((
            qualifier::VERDICT.to_owned(),
            self.verdict.label().to_owned(),
        ));
    }
}

/// Frecuencias de T, C, A, G de la secuencia.
pub struct Composition {
    freq: [f64; 4],
    n: usize,
}

impl Composition {
    pub fn of(seq: &Sequence) -> Self {
        let mut c = [0usize; 4];
        for b in seq.residues.bytes() {
            match b.to_ascii_uppercase() {
                b'T' | b'U' => c[0] += 1,
                b'C' => c[1] += 1,
                b'A' => c[2] += 1,
                b'G' => c[3] += 1,
                _ => {}
            }
        }
        let t = c.iter().sum::<usize>().max(1) as f64;
        Self {
            freq: c.map(|x| x as f64 / t),
            n: seq.len(),
        }
    }
}

/// Número esperado de ORFs al azar con al menos `aa` aminoácidos (ver texto).
fn chance_e(comp: &Composition, aa: usize, code: &GeneticCode) -> f64 {
    let f = &comp.freq;
    let p_stop: f64 = (0..64usize)
        .filter(|&i| code.is_stop(i))
        .map(|i| f[i / 16] * f[(i / 4) % 4] * f[i % 4])
        .sum();
    let p_atg = f[2] * f[0] * f[3];
    2.0 * comp.n as f64 * p_atg * (1.0 - p_stop).powi(aa as i32)
}

// ---------- Contexto del inicio ----------

const UP: usize = 25;

fn base_at(res: &[u8], i: isize, circular: bool) -> Option<u8> {
    let n = res.len() as isize;
    let j = if circular {
        i.rem_euclid(n)
    } else if i < 0 || i >= n {
        return None;
    } else {
        i
    };
    Some(dna_base(res[j as usize]))
}

/// (antes del inicio, de más lejos a más cerca; desde la A del ATG hacia delante),
/// ambos en el sentido de lectura del ORF.
fn oriented_context(seq: &Sequence, orf: &Orf) -> (Vec<u8>, Vec<u8>) {
    let res = seq.residues.as_bytes();
    let n = res.len();
    let circular = seq.topology == Topology::Circular;
    let (a, step): (isize, isize) = match orf.strand {
        Strand::Forward => (orf.ranges[0].start as isize, 1),
        Strand::Reverse => (
            ((orf.ranges.last().map_or(0, |r| r.end) + n - 1) % n) as isize,
            -1,
        ),
    };
    let base = |i: isize| {
        base_at(res, i, circular).map(|b| {
            if step == 1 {
                b
            } else {
                complement(b as char, false) as u8
            }
        })
    };
    let up: Vec<u8> = (1..=UP as isize)
        .rev()
        .filter_map(|k| base(a - step * k))
        .collect();
    let mut down = Vec::new();
    for k in 0..6 {
        match base(a + step * k) {
            Some(b) => down.push(b),
            None => break,
        }
    }
    (up, down)
}

// ---------- Shine-Dalgarno ----------

const SD: &[u8; 6] = b"AGGAGG";
const SD_W: [f32; 6] = [2.0, 3.0, 3.0, 2.0, 3.0, 3.0]; // A:U = 2, G:C = 3

/// Mejor coincidencia con AGGAGG en el espaciador permitido. Devuelve 0..1.
fn sd_score(up: &[u8]) -> f32 {
    if up.len() < 6 {
        return 0.0;
    }
    let max: f32 = SD_W.iter().sum();
    let mut best = 0.0f32;
    for w in 0..=up.len() - 6 {
        let spacer = up.len() - (w + 6);
        let factor = match spacer {
            5..=9 => 1.0,
            4 | 10 => 0.8,
            3 | 11 | 12 => 0.5,
            _ => continue,
        };
        let matched: f32 = (0..6)
            .filter(|&k| up[w + k] == SD[k])
            .map(|k| SD_W[k])
            .sum();
        best = best.max(matched / max * factor);
    }
    best
}

fn sd_strength(s: f32) -> &'static str {
    if s >= 0.65 {
        "strong"
    } else if s >= 0.40 {
        "moderate"
    } else {
        "weak"
    }
}

// ---------- Kozak ----------

fn kozak(up: &[u8], down: &[u8]) -> (f32, &'static str) {
    let at = |k: usize| up.len().checked_sub(k).and_then(|i| up.get(i)).copied();
    let d = |i: usize| down.get(i).copied();
    let (mut got, mut avail) = (0.0f32, 0.0f32);
    let mut tally = |w: f32, v: Option<bool>| {
        if let Some(ok) = v {
            avail += w;
            if ok {
                got += w;
            }
        }
    };
    let m3 = at(3).map(|b| b == b'A' || b == b'G');
    let p4 = d(3).map(|b| b == b'G');
    tally(2.0, m3);
    tally(2.0, p4);
    tally(1.0, at(4).map(|b| b == b'C' || b == b'A'));
    tally(1.0, d(4).map(|b| b == b'A'));
    tally(1.0, d(5).map(|b| b == b'T'));
    let score = if avail > 0.0 { got / avail } else { 0.0 };
    let label = match (m3 == Some(true), p4 == Some(true)) {
        (true, true) => "strong",
        (false, false) => "weak",
        _ => "adequate",
    };
    (score, label)
}

// ---------- Puntuación final ----------

pub fn score(
    seq: &Sequence,
    orf: &Orf,
    comp: &Composition,
    code: &GeneticCode,
    org: Organism,
) -> OrfScore {
    let signal = match org {
        Organism::Bacterial => "Shine-Dalgarno",
        Organism::Eukaryotic => "Kozak",
    };
    let (strength, start_score) = if orf.trunc5 {
        (None, None)
    } else {
        let (up, down) = oriented_context(seq, orf);
        match org {
            Organism::Bacterial if up.len() >= 9 => {
                let s = sd_score(&up);
                (Some(sd_strength(s)), Some(s))
            }
            Organism::Eukaryotic => {
                let (s, label) = kozak(&up, &down);
                (Some(label), Some(s))
            }
            _ => (None, None),
        }
    };

    let e = chance_e(comp, orf.aa, code);
    let len_pts = if e < 1e-3 {
        2
    } else if e < 0.05 {
        1
    } else {
        0
    };
    let start_pts = match strength {
        Some("strong") => 2,
        Some("moderate") | Some("adequate") => 1,
        Some(_) => 0,
        None => 1,
    };
    let verdict = match len_pts + start_pts {
        3.. => Verdict::Likely,
        2 => Verdict::Possible,
        _ => Verdict::Unlikely,
    };
    OrfScore {
        signal,
        strength,
        start_score,
        chance_e: e,
        verdict,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn orf_detail_keys_match_written_qualifiers() {
        let score = OrfScore {
            signal: "RBS",
            strength: Some("strong"),
            start_score: Some(0.9),
            chance_e: 1e-5,
            verdict: Verdict::Likely,
        };
        let mut feature = Feature {
            name: String::new(),
            kind: "ORF".to_owned(),
            strand: crate::model::Strand::Forward,
            ranges: Vec::new(),
            qualifiers: vec![(qualifier::FRAME.to_owned(), "+1".to_owned())],
        };
        score.add_qualifiers(&mut feature);
        let written: Vec<&str> = feature.qualifiers.iter().map(|(k, _)| k.as_str()).collect();
        assert_eq!(written, qualifier::DETAIL);
    }

    #[test]
    fn same_start_context_on_both_strands() {
        let up = "TTTAAGAAGGAGATATACAT";
        let fwd_text = format!("{up}ATGAAATAA");
        let rev_text = crate::analysis::iupac::revcomp(&fwd_text);
        let mk = |text: &str| {
            let mut s = Sequence::new_empty(crate::model::SeqKind::Dna);
            s.residues = text.to_owned();
            s
        };
        let orf = |strand, range| Orf {
            strand,
            ranges: vec![range],
            aa: 2,
            protein: "MK".to_owned(),
            frame: 1,
            trunc5: false,
            trunc3: false,
        };
        let fwd = oriented_context(&mk(&fwd_text), &orf(Strand::Forward, 20..29));
        let rev = oriented_context(&mk(&rev_text), &orf(Strand::Reverse, 0..9));
        assert_eq!(fwd, rev);
        assert_eq!(fwd.0.len(), 20);
    }

    #[test]
    fn t7_rbs_is_a_strong_shine_dalgarno() {
        // Zona previa al ATG de pET: ...AAGAAGGAGATATACAT|ATG
        assert!(sd_score(b"TTTAAGAAGGAGATATACAT") > 0.8);
        assert!(sd_score(b"TTTTTTTTTTTTTTTTTTTT") < 0.2);
    }

    #[test]
    fn kozak_consensus_is_strong() {
        let (s, label) = kozak(b"GCCACC", b"ATGGCT");
        assert_eq!(label, "strong");
        assert!(s > 0.8);
        assert_eq!(kozak(b"GCCTCC", b"ATGTCT").1, "weak");
    }

    #[test]
    fn longer_orfs_are_less_likely_by_chance() {
        let comp = Composition {
            freq: [0.25; 4],
            n: 6000,
        };
        let code = &crate::analysis::genetic_code::CODES[0];
        assert!(chance_e(&comp, 300, code) < chance_e(&comp, 100, code));
        assert!(chance_e(&comp, 300, code) < 1e-3);
    }
}
