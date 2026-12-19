use crate::analysis::genetic_code::GeneticCode;
use crate::analysis::translate::{base_code, codon_from_codes};
use crate::model::{Feature, SeqKind, Sequence, Strand, Topology};
use std::ops::Range;

/// ATG con la codificación T=0, C=1, A=2, G=3 (índice = 16*b1 + 4*b2 + b3).
const ATG: usize = 35;

/// Claves de los qualifiers que escribe la predicción de ORFs (y que la interfaz lee).
pub mod qualifier {
    pub const FRAME: &str = "frame";
    pub const START_SIGNAL: &str = "start_signal";
    pub const CHANCE_E: &str = "chance_e";
    pub const VERDICT: &str = "orf_verdict";
    /// Los que la ficha de una feature muestra como filas propias (ver `feature_menu`).
    pub const DETAIL: [&str; 4] = [FRAME, START_SIGNAL, CHANCE_E, VERDICT];
}

pub struct OrfOptions<'a> {
    pub min_aa: usize,
    pub code: &'a GeneticCode,
    /// Admitir también los codones de inicio alternativos de la tabla (GTG, TTG…).
    pub alt_starts: bool,
    /// Incluir ORFs abiertos en un extremo de una secuencia lineal.
    pub truncated: bool,
}

impl OrfOptions<'_> {
    fn is_start(&self, idx: usize) -> bool {
        if self.alt_starts {
            self.code.is_start(idx)
        } else {
            idx == ATG
        }
    }
}

pub struct Orf {
    pub strand: Strand,
    pub ranges: Vec<Range<usize>>,
    pub aa: usize,
    pub protein: String,
    pub frame: i8,
    /// Sin codón de inicio: el marco está abierto al principio de la secuencia.
    pub trunc5: bool,
    /// Sin codón de parada: el marco llega hasta el final de la secuencia.
    pub trunc3: bool,
}

impl Orf {
    pub fn is_partial(&self) -> bool {
        self.trunc5 || self.trunc3
    }

    /// Límite (entre bases) donde acaba el codón de parada, en coordenadas de la hebra superior.
    fn stop_edge(&self, n: usize) -> usize {
        match self.strand {
            Strand::Forward => self.ranges.last().map_or(0, |r| r.end % n),
            Strand::Reverse => self.ranges.first().map_or(0, |r| r.start),
        }
    }

    /// Límite donde empieza el codón de inicio.
    fn start_edge(&self, n: usize) -> usize {
        match self.strand {
            Strand::Forward => self.ranges.first().map_or(0, |r| r.start),
            Strand::Reverse => self.ranges.last().map_or(0, |r| r.end % n),
        }
    }

    /// ¿Es el mismo ORF que esta CDS anotada? Se compara el extremo de parada
    /// (o el de inicio si el ORF no tiene parada); mismo extremo y hebra implican el mismo marco.
    fn matches(&self, cds: &Feature, n: usize) -> bool {
        if cds.strand != self.strand {
            return false;
        }
        match (self.strand, self.trunc3) {
            (Strand::Forward, false) => {
                let e = self.stop_edge(n);
                cds.ranges.iter().any(|r| r.end % n == e)
            }
            (Strand::Reverse, false) => {
                let e = self.stop_edge(n);
                cds.ranges.iter().any(|r| r.start == e)
            }
            (Strand::Forward, true) => {
                let s = self.start_edge(n);
                cds.ranges.iter().any(|r| r.start == s)
            }
            (Strand::Reverse, true) => {
                let s = self.start_edge(n);
                cds.ranges.iter().any(|r| r.end % n == s)
            }
        }
    }

    pub fn into_feature(self, number: usize) -> Feature {
        let partial = self.is_partial();
        let mut qualifiers = vec![
            ("note".to_owned(), format!("ORF {number}")),
            (qualifier::FRAME.to_owned(), format!("{:+}", self.frame)),
            ("detected".to_owned(), "GenoTools".to_owned()),
        ];
        if partial {
            let which = match (self.trunc5, self.trunc3) {
                (true, true) => "5' and 3'",
                (true, false) => "5'",
                _ => "3'",
            };
            qualifiers.push(("truncated".to_owned(), which.to_owned()));
        }
        qualifiers.push(("translation".to_owned(), self.protein));

        Feature {
            name: if partial {
                trf!("ORF {} aa (partial)", "ORF {} aa (parcial)", self.aa)
            } else {
                format!("ORF {} aa", self.aa)
            },
            kind: if partial { "ORF_partial" } else { "ORF" }.to_owned(),
            strand: self.strand,
            ranges: self.ranges,
            qualifiers,
        }
    }
}

/// Descarta los ORFs detectados que ya existen como CDS anotadas.
/// Sin CDS en la secuencia (por ejemplo, un FASTA) no se comprueba nada.
pub fn drop_annotated(orfs: Vec<Orf>, features: &[Feature], n: usize) -> Vec<Orf> {
    let cds: Vec<&Feature> = features.iter().filter(|f| f.kind == "CDS").collect();
    if cds.is_empty() || n == 0 {
        return orfs;
    }
    orfs.into_iter()
        .filter(|o| !cds.iter().any(|c| o.matches(c, n)))
        .collect()
}

fn code(b: u8) -> u8 {
    base_code(b).unwrap_or(255) // cualquier otro símbolo rompe el codón
}

#[derive(Clone)]
struct Raw {
    start: usize,
    len: usize,
    trunc5: bool,
    trunc3: bool,
}

/// Busca ORFs en una hebra, en sus propias coordenadas.
fn scan(codes: &[u8], circular: bool, o: &OrfOptions) -> Vec<Raw> {
    let n = codes.len();
    if n < 6 {
        return Vec::new();
    }
    let ext: Vec<u8> = if circular {
        codes.iter().chain(codes.iter()).copied().collect()
    } else {
        codes.to_vec()
    };

    let mut complete: Vec<Raw> = Vec::new();
    let mut partial: Vec<Raw> = Vec::new();

    for frame in 0..3 {
        let mut starts: Vec<usize> = Vec::new();
        let mut first_stretch = true; // todavía no hubo parada en este marco
        let mut i = frame;

        while i + 3 <= ext.len() {
            let c = &ext[i..i + 3];
            if c.iter().any(|&b| b > 3) {
                starts.clear();
                first_stretch = false;
                i += 3;
                continue;
            }
            let idx = codon_from_codes(c[0], c[1], c[2]);

            if o.code.is_stop(idx) {
                if !starts.is_empty() {
                    for s in starts.drain(..) {
                        let len = i + 3 - s;
                        let fits = !circular || len <= n;
                        if fits && len / 3 > o.min_aa {
                            complete.push(Raw {
                                start: s,
                                len,
                                trunc5: false,
                                trunc3: false,
                            });
                        }
                    }
                } else if o.truncated && !circular && first_stretch {
                    // Marco abierto desde el principio de la secuencia, sin inicio, hasta la parada.
                    let len = i + 3 - frame;
                    if len / 3 > o.min_aa {
                        partial.push(Raw {
                            start: frame,
                            len,
                            trunc5: true,
                            trunc3: false,
                        });
                    }
                }
                first_stretch = false;
            } else if i < n && o.is_start(idx) {
                starts.push(i);
            }
            i += 3;
        }

        // Tramo que llega al final de la secuencia sin parada.
        if o.truncated && !circular {
            if !starts.is_empty() {
                for s in starts {
                    let len = (n - s) / 3 * 3;
                    if len >= 3 && len / 3 >= o.min_aa {
                        partial.push(Raw {
                            start: s,
                            len,
                            trunc5: false,
                            trunc3: true,
                        });
                    }
                }
            } else if first_stretch {
                let s = frame;
                let len = (n - s) / 3 * 3;
                if len >= 3 && len / 3 >= o.min_aa {
                    partial.push(Raw {
                        start: s,
                        len,
                        trunc5: true,
                        trunc3: true,
                    });
                }
            }
        }
    }

    let mut v: Vec<Raw> = complete.into_iter().chain(partial).collect();
    v.sort_by_key(|r| (r.start, r.len));
    v
}

fn translate(codes: &[u8], raw: &Raw, o: &OrfOptions) -> String {
    let n = codes.len();
    let codons = if raw.trunc3 {
        raw.len / 3
    } else {
        raw.len / 3 - 1
    }; // sin la parada final
    (0..codons)
        .map(|k| {
            // El codón de inicio se traduce siempre como Met, sea ATG o alternativo.
            if k == 0 && !raw.trunc5 {
                return 'M';
            }
            let p = raw.start + 3 * k;
            let idx = codon_from_codes(codes[p % n], codes[(p + 1) % n], codes[(p + 2) % n]);
            o.code.aa(idx)
        })
        .collect()
}

fn to_ranges(start: usize, len: usize, n: usize) -> Vec<Range<usize>> {
    if start + len <= n {
        crate::model::single_range(start..start + len)
    } else {
        vec![start..n, 0..start + len - n]
    }
}

/// Todos los ORFs de ambas hebras con al menos `min_aa` aminoácidos (sin contar la parada).
pub fn find_orfs(seq: &Sequence, o: &OrfOptions) -> Vec<Orf> {
    if seq.kind == SeqKind::Protein || seq.is_empty() {
        return Vec::new();
    }
    let n = seq.len();
    let circular = seq.topology == Topology::Circular;

    let fwd: Vec<u8> = seq.residues.bytes().map(code).collect();
    let rev: Vec<u8> = fwd
        .iter()
        .rev()
        .map(|&c| if c > 3 { c } else { c ^ 2 }) // complemento: T<->A, C<->G
        .collect();

    let mut out = Vec::new();
    for (strand, codes) in [(Strand::Forward, &fwd), (Strand::Reverse, &rev)] {
        for raw in scan(codes, circular, o) {
            let protein = translate(codes, &raw, o);
            let start_orig = match strand {
                Strand::Forward => raw.start,
                Strand::Reverse => (2 * n - raw.start - raw.len) % n,
            };
            let frame = (raw.start % 3) as i8 + 1;
            out.push(Orf {
                strand,
                ranges: to_ranges(start_orig, raw.len, n),
                aa: if raw.trunc3 {
                    raw.len / 3
                } else {
                    raw.len / 3 - 1
                },
                protein,
                frame: if strand == Strand::Forward {
                    frame
                } else {
                    -frame
                },
                trunc5: raw.trunc5,
                trunc3: raw.trunc3,
            });
        }
    }
    let mut out = keep_longest(out, n);
    out.sort_by_key(|o| o.ranges[0].start);
    out
}

/// Entre los ORFs que comparten hebra y parada (mismo marco), conserva solo el más largo.
/// Los truncados en 3' no tienen parada: se agrupan por hebra y marco.
fn keep_longest(orfs: Vec<Orf>, n: usize) -> Vec<Orf> {
    use std::collections::{HashMap, HashSet};
    let mut best: HashMap<(bool, usize, bool), usize> = HashMap::new();
    for (i, o) in orfs.iter().enumerate() {
        let key = (
            o.strand == Strand::Reverse,
            if o.trunc3 {
                n + o.frame.unsigned_abs() as usize
            } else {
                o.stop_edge(n)
            },
            o.trunc3,
        );
        match best.get(&key) {
            Some(&j) if orfs[j].aa >= o.aa => {}
            _ => {
                best.insert(key, i);
            }
        }
    }
    let keep: HashSet<usize> = best.into_values().collect();
    orfs.into_iter()
        .enumerate()
        .filter(|(i, _)| keep.contains(i))
        .map(|(_, o)| o)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::fixtures;
    use crate::analysis::genetic_code::CODES;

    fn opts(min_aa: usize, code_id: u8, truncated: bool) -> OrfOptions<'static> {
        OrfOptions {
            min_aa,
            code: CODES.iter().find(|c| c.id == code_id).unwrap(),
            alt_starts: false,
            truncated,
        }
    }

    #[test]
    fn forward_orf_and_min_length() {
        let s = fixtures::dna("t", "ATGAAATAG", false);
        let o = find_orfs(&s, &opts(2, 1, false));
        assert_eq!(o.len(), 1);
        assert_eq!(o[0].ranges, crate::model::single_range(0..9));
        assert_eq!(o[0].protein, "MK");
        assert_eq!(o[0].aa, 2);
        assert!(!o[0].is_partial());
        assert!(find_orfs(&s, &opts(3, 1, false)).is_empty());
    }

    #[test]
    fn reverse_orf() {
        let o = find_orfs(&fixtures::dna("t", "CTATTTCAT", false), &opts(2, 1, false));
        assert_eq!(o.len(), 1);
        assert_eq!(o[0].strand, Strand::Reverse);
        assert_eq!(o[0].ranges, crate::model::single_range(0..9));
        assert_eq!(o[0].protein, "MK");
    }

    #[test]
    fn circular_orf_crosses_origin() {
        let c = find_orfs(&fixtures::dna("t", "AAATAGTTATG", true), &opts(2, 1, false));
        assert!(c.iter().any(|o| o.strand == Strand::Forward
            && o.ranges == vec![8..11, 0..6]
            && o.protein == "MK"));
        assert!(
            find_orfs(
                &fixtures::dna("t", "AAATAGTTATG", false),
                &opts(2, 1, false)
            )
            .is_empty()
        );
    }

    #[test]
    fn genetic_code_changes_stops() {
        // AGA es parada en la tabla 2 (mitocondria de vertebrados) y Arg en la estándar.
        let s = fixtures::dna("t", "ATGAAAAGA", false);
        let m = find_orfs(&s, &opts(2, 2, false));
        assert!(
            m.iter()
                .any(|o| o.strand == Strand::Forward && o.protein == "MK")
        );
        let st = find_orfs(&s, &opts(2, 1, false));
        assert!(!st.iter().any(|o| o.strand == Strand::Forward));
    }

    #[test]
    fn truncated_three_prime() {
        let s = fixtures::dna("t", "ATGAAAAAA", false);
        assert!(find_orfs(&s, &opts(2, 1, false)).is_empty());
        let t = find_orfs(&s, &opts(2, 1, true));
        assert!(t.iter().any(|o| o.strand == Strand::Forward
            && o.trunc3
            && !o.trunc5
            && o.ranges == crate::model::single_range(0..9)
            && o.protein == "MKK"
            && o.aa == 3));
    }

    #[test]
    fn truncated_five_prime() {
        let s = fixtures::dna("t", "AAATTTTAA", false);
        assert!(find_orfs(&s, &opts(2, 1, false)).is_empty());
        let t = find_orfs(&s, &opts(2, 1, true));
        assert!(t.iter().any(|o| o.strand == Strand::Forward
            && o.trunc5
            && !o.trunc3
            && o.ranges == crate::model::single_range(0..9)
            && o.protein == "KF"));
    }

    #[test]
    fn nested_starts_keep_longest() {
        let o = find_orfs(
            &fixtures::dna("t", "ATGATGAAATAA", false),
            &opts(1, 1, false),
        );
        let fwd: Vec<_> = o.iter().filter(|o| o.strand == Strand::Forward).collect();
        assert_eq!(fwd.len(), 1);
        assert_eq!(fwd[0].ranges, crate::model::single_range(0..12));
        assert_eq!(fwd[0].protein, "MMK");
    }

    #[test]
    fn ambiguous_bases_break_codons() {
        assert!(find_orfs(&fixtures::dna("t", "ATGANATAG", false), &opts(1, 1, false)).is_empty());
    }

    #[test]
    fn annotated_orfs_are_not_duplicated() {
        let s = fixtures::dna("t", "ATGAAATAG", false);
        let found = || find_orfs(&s, &opts(2, 1, false));
        let cds = |r: Range<usize>| Feature {
            name: "x".into(),
            kind: "CDS".into(),
            strand: Strand::Forward,
            ranges: vec![r],
            qualifiers: vec![],
        };

        // Misma parada y hebra: es el mismo ORF.
        assert!(drop_annotated(found(), &[cds(0..9)], 9).is_empty());
        // Otra parada: no coincide.
        assert_eq!(drop_annotated(found(), &[cds(0..6)], 9).len(), 1);
        // Sin anotaciones (FASTA): no se comprueba nada.
        assert_eq!(drop_annotated(found(), &[], 9).len(), 1);
    }
}
