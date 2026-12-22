//! Marcadores, agarosa y carriles de digestión. Sin dependencias de la interfaz.

use std::collections::BTreeMap;

use crate::analysis::digest::{Fragment, fragments};
use crate::analysis::restriction::{ENZYMES, Site};
use crate::model::{Sequence, Topology};

// ---------- Ladders ----------

#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub enum Ladder {
    #[default]
    OneKb,
    HundredBp,
    LambdaHindIII,
    GeneRuler1kb,
    GeneRuler100Plus,
    OneKbPlus,
    GeneRuler1kbPlus,
    /// Índice en `Settings::ladders`; sus bandas las resuelve la interfaz.
    User(u8),
}

impl Ladder {
    pub const ALL: [Ladder; 7] = [
        Ladder::OneKb,
        Ladder::HundredBp,
        Ladder::LambdaHindIII,
        Ladder::GeneRuler1kb,
        Ladder::GeneRuler100Plus,
        Ladder::OneKbPlus,
        Ladder::GeneRuler1kbPlus,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Ladder::OneKb => "1 kb",
            Ladder::HundredBp => "100 bp",
            Ladder::LambdaHindIII => "Lambda/HindIII",
            Ladder::GeneRuler1kb => "GeneRuler 1 kb",
            Ladder::GeneRuler100Plus => "GeneRuler 100 bp Plus",
            Ladder::OneKbPlus => "1 Kb Plus (Invitrogen)",
            Ladder::GeneRuler1kbPlus => "GeneRuler 1 kb Plus",
            Ladder::User(_) => tr!("User ladder", "Marcador propio"),
        }
    }

    /// Tamaños de banda de mayor a menor.
    pub fn bands(self) -> &'static [usize] {
        match self {
            // fuente secundaria (NEB N3232, rango 500-10 002 pb; lista de ApE y fichas de distribuidores; sin hoja primaria, neb.com devuelve HTTP 403); NEB redondea a kb.
            // shortcut: bandas redondeadas (la real son 10 002, 8 001, 6 001, 5 001, 4 001, 3 001, 2 000, 1 500, 1 000, 517 y 500), sustituir con la hoja NEB.
            Ladder::OneKb => &[10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 500],
            // fuente secundaria (NEB N3231, 12 bandas de 100 a 1517 pb, 500 y 1000 intensificadas; lista de ApE y fichas de distribuidores; sin hoja primaria, neb.com devuelve HTTP 403).
            // shortcut: sin hoja primaria de NEB, sustituir si el dueño la aporta.
            Ladder::HundredBp => &[
                1517, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100,
            ],
            // fuente: Thermo Fisher MAN0012986, cat. SM0101/SM0102, https://assets.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012986_Lambda_DNA_HindIII_Marker2_250ug_UG.pdf, consultado 2026-12-22 (8 fragmentos; 23130 y 4361 pueden dar una banda de 27491 por los extremos cos). Coincide con NEB N3012.
            Ladder::LambdaHindIII => &[23130, 9416, 6557, 4361, 2322, 2027, 564, 125],
            // fuente: Thermo Fisher MAN0013004 Rev. D.00, cat. SM0311/SM0312, https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0013004_GeneRuler_1kb_DNALadder_250ug_UG.pdf, consultado 2026-12-22
            Ladder::GeneRuler1kb => &[
                10000, 8000, 6000, 5000, 4000, 3500, 3000, 2500, 2000, 1500, 1000, 750, 500, 250,
            ],
            // fuente: Thermo Fisher MAN0013008 Rev. D.00, cat. SM0321/SM0322, https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0013008_GeneRuler_100bp_Plus_DNALadder_50ug_UG.pdf, consultado 2026-12-22
            Ladder::GeneRuler100Plus => &[
                3000, 2000, 1500, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100,
            ],
            // fuente: Invitrogen MAN0000898 Rev. A.0, cat. 10787018/10787026, https://assets.thermofisher.com/TFS-Assets/LSG/manuals/1Kb_Plus_DNA_ladder_man.pdf, consultado 2026-12-22 (18 fragmentos, referencia 1500)
            Ladder::OneKbPlus => &[
                15000, 10000, 8000, 7000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 850, 650, 500,
                400, 300, 200, 100,
            ],
            // fuente: Thermo Fisher MAN0013047 Rev. D.00 (26-jul-2019), cat. SM1331/SM1332, https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0013047_GeneRuler_1kb_Plus_DNALadder_250ug_UG.pdf, consultado 2026-12-18
            Ladder::GeneRuler1kbPlus => &[
                20000, 10000, 7000, 5000, 4000, 3000, 2000, 1500, 1000, 700, 500, 400, 300, 200, 75,
            ],
            Ladder::User(_) => &[],
        }
    }

    /// Brillo relativo 0..1 de cada banda (las de referencia brillan más).
    pub fn intensity(self, size: usize) -> f32 {
        let bright = |yes: bool| if yes { 1.0 } else { 0.55 };
        match self {
            Ladder::OneKb => bright(size == 3000),
            Ladder::HundredBp => bright(size == 500 || size == 1000),
            Ladder::LambdaHindIII => (size as f32 / 23130.0).sqrt().clamp(0.3, 1.0),
            Ladder::GeneRuler1kb => bright(matches!(size, 6000 | 3000 | 1000)),
            Ladder::GeneRuler100Plus => bright(size == 1000 || size == 500),
            Ladder::OneKbPlus => bright(size == 1500),
            Ladder::GeneRuler1kbPlus => bright(matches!(size, 5000 | 1500 | 500)),
            Ladder::User(_) => bright(false),
        }
    }
}

// ---------- Agarosa ----------

#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub enum Agarose {
    P07,
    #[default]
    P10,
    P15,
    P20,
}

impl Agarose {
    pub const ALL: [Agarose; 4] = [Agarose::P07, Agarose::P10, Agarose::P15, Agarose::P20];

    pub fn label(self) -> &'static str {
        match self {
            Agarose::P07 => "0.7 %",
            Agarose::P10 => "1.0 %",
            Agarose::P15 => "1.5 %",
            Agarose::P20 => "2.0 %",
        }
    }

    /// Rango de resolución típico aproximado (pb).
    pub fn range(self) -> (f32, f32) {
        match self {
            Agarose::P07 => (800.0, 12000.0),
            Agarose::P10 => (500.0, 10000.0),
            Agarose::P15 => (200.0, 3000.0),
            Agarose::P20 => (100.0, 2000.0),
        }
    }

    /// Posición normalizada: 0 = pocillo, 1 = frente. Lineal en log10(tamaño);
    /// la escala va de 2×máximo a mínimo/2, así que no depende de las muestras.
    pub fn pos(self, size: usize) -> f32 {
        let (lo, hi) = self.range();
        let (top, bottom) = (hi * 2.0, lo / 2.0);
        ((top.log10() - (size as f32).max(1.0).log10()) / (top.log10() - bottom.log10()))
            .clamp(0.0, 1.0)
    }
}

// ---------- Carriles de digestión ----------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LaneKind {
    Digest,
    Uncut,
    Pcr,
    /// Otro documento abierto; sus bandas se dibujan pero no se pueden seleccionar aquí.
    External,
}

#[derive(Clone)]
pub struct Lane {
    pub label: String,

    /// Longitud del documento del que sale el carril (para los rangos de banda).
    pub len: usize,

    pub kind: LaneKind,

    pub cuts: usize,

    pub frags: Vec<Fragment>, // ordenados de mayor a menor

    /// Círculo sin cortar: su movilidad no es la de un fragmento lineal.
    pub intact_circle: bool,
}

pub fn make_lane(label: String, n: usize, circular: bool, mut cuts: Vec<usize>) -> Lane {
    cuts.sort_unstable();
    cuts.dedup();
    if !circular {
        cuts.retain(|&c| c > 0 && c < n);
    }
    let mut frags = fragments(n, circular, &cuts);
    frags.sort_by(|a, b| b.len.cmp(&a.len).then(a.start.cmp(&b.start)));
    Lane {
        label,

        len: n,

        kind: LaneKind::Digest,

        cuts: cuts.len(),

        frags,

        intact_circle: circular && cuts.is_empty(),
    }
}

/// Carril de un producto de PCR.
///
/// El fragmento ocupa el tramo de plantilla amplificado, pero su longitud
/// es la del producto final: las colas 5′ no existen en la plantilla y aun
/// así corren con el tamaño real del amplicón.
pub fn product_lane(
    label: String,
    template_len: usize,
    template_start: usize,
    template_span: usize,
    product_len: usize,
) -> Option<Lane> {
    if template_len == 0
        || product_len == 0
        || template_span == 0
        || template_start >= template_len
        || template_span > template_len
    {
        return None;
    }

    let raw_end = template_start + template_span;

    let end = if raw_end > template_len {
        raw_end - template_len
    } else {
        raw_end
    };

    Some(Lane {
        label,

        len: template_len,

        kind: LaneKind::Pcr,

        cuts: 0,

        frags: vec![Fragment {
            start: template_start,

            end,

            len: product_len,
        }],

        intact_circle: false,
    })
}

/// Un carril por enzima elegido (digestión simple) y, con 2 o más, uno combinado.
pub fn build_lanes(seq: &Sequence, selected: &[usize], sites: &[Site]) -> Vec<Lane> {
    let enzymes = &*ENZYMES;
    let n = seq.len();
    let circular = seq.topology == Topology::Circular;
    let mut lanes = Vec::new();

    for &i in selected {
        let cuts: Vec<usize> = sites
            .iter()
            .filter(|s| s.enzyme == i)
            .map(|s| s.top_cut)
            .collect();
        lanes.push(make_lane(enzymes[i].name.to_owned(), n, circular, cuts));
    }

    if selected.len() >= 2 {
        let cuts: Vec<usize> = sites
            .iter()
            .filter(|s| selected.contains(&s.enzyme))
            .map(|s| s.top_cut)
            .collect();
        lanes.push(make_lane(tr!("All", "Todos").to_owned(), n, circular, cuts));
    }
    lanes
}

/// Documento abierto que puede aportar un carril al gel de otro.
pub struct GelSource {
    pub uid: String,
    pub name: String,
    pub lane: Lane,
}

/// Carril de otro documento: digestión con sus propios enzimas elegidos (sin ellos, sin cortar).
// shortcut: cada carril externo usa la selección de enzimas de su propio documento y no existe un documento de gel aparte, añadir uno si hace falta mezclar enzimas
pub fn external_lane(seq: &Sequence, selected: &[usize], sites: &[Site]) -> Lane {
    let cuts = sites
        .iter()
        .filter(|s| selected.contains(&s.enzyme))
        .map(|s| s.top_cut)
        .collect();
    // `.get`: un índice obsoleto (lista de enzimas cambiada) no debe provocar un panic
    let names: Vec<&str> = selected
        .iter()
        .filter_map(|&i| ENZYMES.get(i).map(|e| e.name))
        .collect();
    let what = if names.is_empty() {
        tr!("uncut", "sin digerir").to_owned()
    } else {
        names.join("+")
    };
    let mut lane = make_lane(
        format!("{} · {what}", seq.name),
        seq.len(),
        seq.topology == Topology::Circular,
        cuts,
    );
    lane.kind = LaneKind::External;
    lane
}

pub fn last_base(f: &Fragment, n: usize) -> usize {
    if f.end == 0 { n } else { f.end }
}

// shortcut: un fragmento que cruza el origen se trunca al final de la secuencia (rango inclusivo sin dar la vuelta), devolver un rango partido si hace falta
pub fn range_of(f: &Fragment, n: usize) -> (usize, usize) {
    let wraps = f.end <= f.start;
    (f.start, if wraps { n - 1 } else { f.end - 1 })
}

// ---------- Bandas ----------

/// Banda de un carril: fragmentos del mismo tamaño agrupados.
pub struct Band {
    pub size: usize,
    pub count: usize,
    pub mass: f32,
    pub range: (usize, usize),
}

pub fn bands_of(lane: &Lane) -> Vec<Band> {
    let total: usize = lane.frags.iter().map(|f| f.len).sum::<usize>().max(1);
    let mut map: BTreeMap<usize, (usize, (usize, usize))> = BTreeMap::new();
    for f in &lane.frags {
        map.entry(f.len).or_insert((0, range_of(f, lane.len))).0 += 1;
    }
    map.into_iter()
        .rev()
        .map(|(size, (count, range))| Band {
            size,
            count,
            mass: (size * count) as f32 / total as f32,
            range,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ladder_bands_strictly_decrease() {
        for ladder in [
            Ladder::OneKb,
            Ladder::HundredBp,
            Ladder::LambdaHindIII,
            Ladder::GeneRuler1kb,
            Ladder::GeneRuler100Plus,
            Ladder::OneKbPlus,
            Ladder::GeneRuler1kbPlus,
        ] {
            assert!(
                ladder.bands().windows(2).all(|w| w[0] > w[1]),
                "{}",
                ladder.label()
            );
        }
    }

    #[test]
    fn ladders_are_sorted_and_complete() {
        for l in Ladder::ALL {
            assert!(l.bands().windows(2).all(|w| w[0] > w[1]), "{}", l.label());
        }
        assert_eq!(Ladder::GeneRuler1kb.bands().len(), 14);
        assert_eq!(Ladder::GeneRuler100Plus.bands().len(), 14);
        assert_eq!(Ladder::OneKbPlus.bands().len(), 18);
    }

    #[test]
    fn invitrogen_1kb_plus_matches_man0000898() {
        let l = Ladder::OneKbPlus;
        assert_eq!(
            l.bands(),
            &[
                15000, 10000, 8000, 7000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 850, 650, 500,
                400, 300, 200, 100
            ]
        );
        for &b in l.bands() {
            assert_eq!(l.intensity(b) == 1.0, b == 1500, "{b}");
        }
        assert_eq!(l.label(), "1 Kb Plus (Invitrogen)");
    }

    #[test]
    fn gene_ruler_1kb_plus_matches_thermo_manual() {
        let l = Ladder::GeneRuler1kbPlus;
        assert_eq!(
            l.bands(),
            &[
                20000, 10000, 7000, 5000, 4000, 3000, 2000, 1500, 1000, 700, 500, 400, 300, 200, 75
            ]
        );
        for &b in l.bands() {
            let bright = matches!(b, 5000 | 1500 | 500);
            assert_eq!(l.intensity(b) == 1.0, bright, "{b}");
        }
        assert_eq!(l.label(), "GeneRuler 1 kb Plus");
    }

    #[test]
    fn larger_fragments_run_less() {
        for a in Agarose::ALL {
            assert!(a.pos(5000) < a.pos(1000));
            assert!(a.pos(1000) < a.pos(500));
        }
    }

    #[test]
    fn product_lane_spans_the_template_but_runs_at_product_size() {
        let lane = product_lane("PCR 5".to_owned(), 20, 4, 8, 14).expect("lane");

        assert_eq!(lane.kind, LaneKind::Pcr);
        assert_eq!(lane.cuts, 0);
        assert_eq!(lane.frags.len(), 1);
        assert_eq!(
            lane.frags[0],
            Fragment {
                start: 4,
                end: 12,
                len: 14,
            },
        );

        assert_eq!(range_of(&lane.frags[0], 20), (4, 11));

        let bands = bands_of(&lane);

        assert_eq!(bands.len(), 1);
        assert_eq!(bands[0].size, 14);
        assert_eq!(bands[0].mass, 1.0);
        assert_eq!(bands[0].range, (4, 11));
    }

    #[test]
    fn product_lane_can_wrap_the_origin() {
        let lane = product_lane("PCR".to_owned(), 8, 4, 8, 8).expect("lane");

        assert_eq!(
            lane.frags[0],
            Fragment {
                start: 4,
                end: 4,
                len: 8,
            },
        );

        assert_eq!(range_of(&lane.frags[0], 8), (4, 7));
    }

    #[test]
    fn product_lane_rejects_invalid_geometry() {
        assert!(product_lane("x".to_owned(), 0, 0, 1, 1).is_none());
        assert!(product_lane("x".to_owned(), 10, 10, 1, 1).is_none());
        assert!(product_lane("x".to_owned(), 10, 0, 0, 1).is_none());
        assert!(product_lane("x".to_owned(), 10, 0, 11, 11).is_none());
        assert!(product_lane("x".to_owned(), 10, 0, 5, 0).is_none());
    }

    #[test]
    fn a_lane_carries_the_length_of_its_own_document() {
        assert_eq!(make_lane("x".to_owned(), 77, false, vec![10]).len, 77);
        assert_eq!(product_lane("x".to_owned(), 20, 4, 8, 14).unwrap().len, 20);
    }

    #[test]
    fn an_external_lane_bands_use_its_own_length() {
        let mut seq = Sequence::new_empty(crate::model::SeqKind::Dna);
        seq.name = "other".to_owned();
        seq.residues = "A".repeat(50);
        seq.topology = Topology::Circular;
        let site = Site {
            enzyme: 0,
            start: 40,
            len: 6,
            forward: true,
            top_cut: 40,
            bottom_cut: 40,
        };
        let lane = external_lane(&seq, &[0], &[site]);
        assert_eq!(lane.kind, LaneKind::External);
        assert_eq!(lane.len, 50);
        assert!(lane.label.starts_with("other · "));
        let bands = bands_of(&lane);
        assert_eq!(bands.len(), 1);
        assert_eq!(bands[0].size, 50);
        // El tamaño y el final del rango usan la longitud del carril, no la de otro documento.
        assert_eq!(bands[0].range.0, 40);
        assert!(bands[0].range.1 < lane.len);
    }

    #[test]
    fn an_external_lane_ignores_a_stale_enzyme_index() {
        let mut seq = Sequence::new_empty(crate::model::SeqKind::Dna);
        seq.residues = "A".repeat(50);
        let lane = external_lane(&seq, &[usize::MAX], &[]);
        assert!(lane.label.ends_with("sin digerir") || lane.label.ends_with("uncut"));
    }

    #[test]
    fn digest_lanes_keep_their_kind() {
        let lane = make_lane("EcoRI".to_owned(), 10, false, Vec::new());

        assert_eq!(lane.kind, LaneKind::Digest);
    }

    #[test]
    fn only_an_uncut_circle_is_intact() {
        assert!(make_lane("x".to_owned(), 3000, true, vec![]).intact_circle);
        assert!(!make_lane("x".to_owned(), 3000, true, vec![10]).intact_circle);
        assert!(!make_lane("x".to_owned(), 3000, false, vec![]).intact_circle);
    }

    #[test]
    fn combined_lane_label_follows_the_language() {
        let mut seq = Sequence::new_empty(crate::model::SeqKind::Dna);
        seq.residues = "A".repeat(100);
        let sites = [(0, 30), (1, 60)].map(|(enzyme, top_cut)| Site {
            enzyme,
            start: top_cut,
            len: 6,
            forward: true,
            top_cut,
            bottom_cut: top_cut,
        });
        let last = || {
            build_lanes(&seq, &[0, 1], &sites)
                .pop()
                .expect("lane")
                .label
        };

        assert_eq!(last(), "All");
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        assert_eq!(last(), "Todos");
        crate::i18n::set_lang(crate::i18n::Lang::En);
    }
}
