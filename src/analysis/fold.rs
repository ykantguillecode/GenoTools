//! Plegamiento de ssDNA por mínima energía libre (recursiones de Zuker, sin pseudonudos).
//!
//! Mismo modelo que `oligo::hairpin` (apilamientos de `tm::nn`, bucle de horquilla
//! `oligo::loop_dg`, bucle mínimo de 3, sin términos terminales) más bulges, bucles internos
//! y multibucles. Es una estimación: ADN (SantaLucia) o ARN (Turner 2004, modelo reducido, solo a 37 °C), 1 M Na⁺ y sin pseudonudos. Energías en `i32`
//! de 0.01 kcal/mol.
// shortcut: ΔG at 1 M NaCl, no salt correction (as oligo.rs); revisit with a salt box.

use std::sync::atomic::{AtomicBool, AtomicU32, Ordering};

use super::oligo::loop_dg;
use super::tm::nn;
use crate::model::SeqKind;

pub const MAX_FOLD_LEN: usize = 3000;
/// Alternativas solo hasta esta longitud. Medido en release con la tabla S2 del multibucle de ADN:
/// ADN 600 nt = 11.7 s (antes de la tabla 5.7 s), ARN 400 nt = 3.0 s; un MFE solo de 3000 nt tarda 69 s (cancelable).
pub fn alt_len_limit(kind: SeqKind) -> usize {
    // shortcut: límite por escala cúbica (n^3) desde esas mediciones: ADN 450 nt ≈ 4.9 s; medir de nuevo si cambia el modelo.
    match kind {
        SeqKind::Rna => 400,
        _ => 450,
    }
}
pub const MAX_STRUCTURES: usize = 10;
/// Ventana de energía de las alternativas, en kcal/mol.
pub const DELTA_WINDOW: f64 = 5.0;
const MAX_INTERNAL: usize = 30;
const MIN_HAIRPIN: usize = 3;
const INF: i32 = i32::MAX / 4;

#[derive(Clone, Debug, PartialEq)]
pub struct Folded {
    /// kcal/mol.
    pub dg: f64,
    /// i < j, base 0 en la entrada.
    pub pairs: Vec<(usize, usize)>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum FoldError {
    TooLong { len: usize },
    NotNucleotide,
    RnaOnlyAt37 { temp_c: f64 },
    Cancelled,
}

impl FoldError {
    pub fn message(&self) -> String {
        match self {
            Self::TooLong { len } => trf!(
                "Folding is limited to {MAX_FOLD_LEN} nt; this sequence has {len} nt. Select a shorter region.",
                "El plegamiento se limita a {MAX_FOLD_LEN} nt; esta secuencia tiene {len} nt. Selecciona una región más corta."
            ),
            Self::NotNucleotide => tr!(
                "Only nucleotide sequences can be folded.",
                "Solo se pueden plegar secuencias de nucleótidos."
            )
            .to_string(),
            Self::RnaOnlyAt37 { temp_c } => trf!(
                "RNA is folded at 37 °C only ({temp_c} °C requested): the RNA parameters have no enthalpies.",
                "El ARN solo se pliega a 37 °C (se pidieron {temp_c} °C): los parámetros de ARN no tienen entalpías."
            ),
            Self::Cancelled => tr!("Folding cancelled.", "Plegamiento cancelado.").to_string(),
        }
    }
}

/// Parámetros en 0.01 kcal/mol a una temperatura.
struct Params {
    /// `stack[p][q]`: par (i,j) de tipo `p` seguido de (i+1,j-1) de tipo `q`; tipos AU,CG,GC,UA,GU,UG = 0..6
    /// (ver `pair_type`). En ADN, ΔG(T) = ΔH − T·ΔS en [0..4][0..4] y el resto es `INF`.
    stack: [[i32; 6]; 6],
    /// Índice = tamaño del bucle; solo se usa desde `MIN_HAIRPIN`.
    hairpin: Vec<i32>,
    /// Índice = tamaño total, 1..=MAX_INTERNAL.
    bulge: [i32; MAX_INTERNAL + 1],
    /// Índice = n1 + n2, 2..=MAX_INTERNAL.
    internal: [i32; MAX_INTERNAL + 1],
    ml_a: i32,
    ml_b: i32,
    ml_c: i32,
    /// Tabla S2 exacta del multibucle (solo ADN); en ARN `None` y rige el modelo lineal.
    ml_s2: Option<MlS2>,
    /// Por par AU/GU al final de una hélice (exterior, multibucle, bulge > 1). 0 en ADN.
    term_au: i32,
    /// Por par AU/GU que cierra un bucle interno; sustituye a `term_au`. 0 en ADN.
    internal_au: i32,
    /// Por |n1 - n2| en bucles internos. 0 en ADN.
    asym: i32,
    /// Admite G·U. `false` en ADN.
    gu: bool,
}

/// Casos de la Tabla S2 que no son el ajuste lineal (u = bases sin aparear, h = hélices con la de cierre).
#[derive(Clone, Copy)]
struct MlS2 {
    /// h ≠ 4 y u = 0.
    tight: i32,
    /// h = 4 y u = 0.
    four_tight: i32,
    /// h = 4, ordenada en el origen para u ≥ 1.
    four: i32,
    /// h = 4, por base sin aparear.
    four_free: i32,
}

/// Extrapolación por encima de la tabla: misma fórmula que `oligo::loop_dg` (Jacobson-Stockmayer).
fn extrapolate(at10: f64, n: usize) -> f64 {
    at10 + 2.44 * 1.987e-3 * 310.15 * (n as f64 / 10.0).ln()
}

// Verified: SantaLucia & Hicks 2004, Annu Rev Biophys Biomol Struct 33:415-440, Table 4 (1 M NaCl, 37 °C; loop dH = 0);
// extrapolation 2.44·R·T·ln(n/x) is their Eq. 7.
/// Bulge n = 1..=10, kcal/mol a 37 °C.
const BULGE_37: [f64; 10] = [4.0, 2.9, 3.1, 3.2, 3.3, 3.5, 3.7, 3.9, 4.1, 4.3];

// Verified: SantaLucia & Hicks 2004, Table 4 (same as BULGE_37). Their n = 3..8 values rest on the author's unpublished measurements.
// shortcut: n = 2 (1x1) is not in that table (the paper uses mismatch tables): uses the n = 3 value;
// no terminal mismatch terms; improve with the real mismatch tables.
/// Bucle interno n = 3..=10, kcal/mol a 37 °C.
const INTERNAL_37: [f64; 8] = [3.2, 3.6, 4.0, 4.4, 4.6, 4.8, 4.9, 4.9];

// Verified source: SantaLucia & Hicks 2004, supplementary Table S2 ("Preliminary DNA multi-branched loop dG37"), plus the
// +2.6 kcal/mol added to every table value; h = helices (closing one included), u = unpaired bases, exact for u = 0..6, h = 3..7.
// For u >= 1 and h = 3, 5, 6, 7 the table is exactly 2.4 + 0.2·h + 0.2·u (ML_A/B/C below); the 0-unpaired column is above that
// fit (+1.6, +1.2, +1.0, +0.8 for h = 3, 5, 6, 7) and is the flat ML_TIGHT_37; the h = 4 row is -0.8 + 0.4·u (+2.6) for u >= 1
// and -1.0 (+2.6) for u = 0.
// shortcut: u > 6 keeps +0.2 per unpaired base (h = 4: +0.4 until it meets the linear fit at u = 7) instead of Jacobson-Stockmayer,
// which would need the exact u in the DP state; improve if long multiloop arms matter.
// shortcut: h > 7 follows the trend (+0.2 per helix with u >= 1, flat 2.0 + 2.6 with u = 0), the table stops at 7.
// Risk: the paper calls the table preliminary and its h = 4, u = 0 cell is negative (1.6 in total), so the MFE favors compact
// 4-way junctions; reproduced as published. Tests are exact at 37 °C only: other temperatures scale these constants like the loops.
const ML_A_37: f64 = 2.4;
const ML_B_37: f64 = 0.2;
const ML_C_37: f64 = 0.2;
const ML_TIGHT_37: f64 = 2.0 + 2.6;
const ML_FOUR_TIGHT_37: f64 = -1.0 + 2.6;
const ML_FOUR_37: f64 = -0.8 + 2.6;
const ML_FOUR_FREE_37: f64 = 0.4;

// RNA, Turner 2004 via NNDB (https://rna.urmc.rochester.edu/NNDB/), kcal/mol, 37 °C; values in docs/phase10-rna-params.md.
// Citations: Mittal, Turner & Mathews 2024 J. Mol. Biol. 168549; Turner & Mathews 2009 Nucleic Acids Res. 38:D280;
// Mathews et al. 2004 PNAS 101:7287; Xia et al. 1998 Biochemistry 37:14719. Nothing taken from ViennaRNA.
// shortcut: reduced model (no terminal mismatches, dangling ends, special hairpins, 1x1/1x2/2x2 tables, internal-loop
// mismatches, GU motif, bulge degeneracy, multiloop asymmetry, salt); add those tables to improve the estimate.
/// Filas = par exterior, columnas = segundo par; tipos AU,CG,GC,UA,GU,UG.
const RNA_STACK_37: [[f64; 6]; 6] = [
    // AU    CG    GC    UA    GU    UG
    [-0.9, -2.2, -2.1, -1.1, -0.6, -1.4], // AU
    [-2.1, -3.3, -2.4, -2.1, -1.4, -2.1], // CG
    [-2.4, -3.4, -3.3, -2.2, -1.5, -2.5], // GC
    [-1.3, -2.4, -2.1, -0.9, -1.0, -1.3], // UA
    [-1.3, -2.5, -2.1, -1.4, -0.5, 1.3],  // GU
    [-1.0, -1.5, -1.4, -0.6, 0.3, -0.5],  // UG
];
/// Horquilla n = 3..=30.
const RNA_HAIRPIN_37: [f64; 28] = [
    5.4, 5.6, 5.7, 5.4, 6.0, 5.5, 6.4, 6.5, 6.6, 6.7, 6.8, 6.9, 6.9, 7.0, 7.1, 7.1, 7.2, 7.2, 7.3,
    7.3, 7.4, 7.4, 7.5, 7.5, 7.5, 7.6, 7.6, 7.7,
];
/// Bulge n = 1..=30.
const RNA_BULGE_37: [f64; 30] = [
    3.8, 2.8, 3.2, 3.6, 4.0, 4.4, 4.6, 4.7, 4.8, 4.9, 5.0, 5.1, 5.2, 5.3, 5.4, 5.4, 5.5, 5.5, 5.6,
    5.7, 5.7, 5.8, 5.8, 5.8, 5.9, 5.9, 6.0, 6.0, 6.0, 6.1,
];
/// Bucle interno n = 4..=30.
const RNA_INTERNAL_37: [f64; 27] = [
    1.1, 2.0, 2.0, 2.1, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8, 2.9, 2.9, 3.0, 3.1, 3.1, 3.2, 3.3, 3.3, 3.4,
    3.4, 3.5, 3.5, 3.5, 3.6, 3.6, 3.7, 3.7,
];
const RNA_TERM_AU_37: f64 = 0.45;
const RNA_INTERNAL_AU_37: f64 = 0.7;
const RNA_ASYM_37: f64 = 0.6;
// Verified: NNDB Turner 2004 multibranch table (turner_2004_multi_branch.htm), dG37: a = +9.25, c = -0.63 per helix.
// shortcut: the b·(average asymmetry, max 2.0; +0.91) term does not fit the linear WM recursion and the strain term
// (+3.14, 3-branch loops with <2 unpaired) is omitted; add both to improve the estimate.
const RNA_ML_A_37: f64 = 9.25;
const RNA_ML_PER_HELIX_37: f64 = -0.63;

impl Params {
    fn dna(temp_c: f64) -> Self {
        let t = temp_c + 273.15;
        let scale = t / 310.15;
        let units = |kcal: f64| (kcal * 100.0).round() as i32;

        let mut stack = [[INF; 6]; 6];
        for (a, row) in stack.iter_mut().take(4).enumerate() {
            for (b, cell) in row.iter_mut().take(4).enumerate() {
                let (dh, ds) = nn(b"ACGT"[a], b"ACGT"[b]);
                *cell = units(dh - t * ds / 1000.0);
            }
        }

        let hairpin = (0..=MAX_FOLD_LEN)
            .map(|n| {
                if n < MIN_HAIRPIN {
                    INF
                } else {
                    units(loop_dg(n) * scale)
                }
            })
            .collect();

        let mut bulge = [INF; MAX_INTERNAL + 1];
        for (n, cell) in bulge.iter_mut().enumerate().skip(1) {
            let g37 = BULGE_37
                .get(n - 1)
                .copied()
                .unwrap_or_else(|| extrapolate(BULGE_37[9], n));
            *cell = units(g37 * scale);
        }

        let mut internal = [INF; MAX_INTERNAL + 1];
        for (n, cell) in internal.iter_mut().enumerate().skip(2) {
            let g37 = match n {
                2 => INTERNAL_37[0],
                3..=10 => INTERNAL_37[n - 3],
                _ => extrapolate(INTERNAL_37[7], n),
            };
            *cell = units(g37 * scale);
        }

        Self {
            stack,
            hairpin,
            bulge,
            internal,
            ml_a: units(ML_A_37 * scale),
            ml_b: units(ML_B_37 * scale),
            ml_c: units(ML_C_37 * scale),
            ml_s2: Some(MlS2 {
                tight: units(ML_TIGHT_37 * scale),
                four_tight: units(ML_FOUR_TIGHT_37 * scale),
                four: units(ML_FOUR_37 * scale),
                four_free: units(ML_FOUR_FREE_37 * scale),
            }),
            term_au: 0,
            internal_au: 0,
            asym: units(0.3 * scale), // Eq. 12 of SantaLucia & Hicks 2004: |A-B|·0.3, "not completely proven"
            gu: false,
        }
    }

    fn rna() -> Self {
        let units = |kcal: f64| (kcal * 100.0).round() as i32;
        let mut stack = [[INF; 6]; 6];
        for (row, src) in stack.iter_mut().zip(RNA_STACK_37) {
            for (cell, g) in row.iter_mut().zip(src) {
                *cell = units(g);
            }
        }
        let hairpin = (0..=MAX_FOLD_LEN)
            .map(|n| match n {
                0..MIN_HAIRPIN => INF,
                3..=30 => units(RNA_HAIRPIN_37[n - 3]),
                _ => units(6.4 + 1.75 * 1.987e-3 * 310.15 * (n as f64 / 9.0).ln()),
            })
            .collect();
        let mut bulge = [INF; MAX_INTERNAL + 1];
        for (cell, g) in bulge[1..].iter_mut().zip(RNA_BULGE_37) {
            *cell = units(g);
        }
        let mut internal = [INF; MAX_INTERNAL + 1];
        for (cell, g) in internal[4..].iter_mut().zip(RNA_INTERNAL_37) {
            *cell = units(g);
        }
        // shortcut: 1x1 and 1x2 loops use the n = 4 initiation, NNDB has dedicated tables; add them to improve.
        internal[2] = internal[4];
        internal[3] = internal[4];
        Self {
            stack,
            hairpin,
            bulge,
            internal,
            ml_a: units(RNA_ML_A_37),
            ml_b: units(RNA_ML_PER_HELIX_37),
            ml_c: 0,
            ml_s2: None,
            term_au: units(RNA_TERM_AU_37),
            internal_au: units(RNA_INTERNAL_AU_37),
            asym: units(RNA_ASYM_37),
            gu: true,
        }
    }
}

/// Pares prohibidos (bitset n×n).
struct PairMask {
    n: usize,
    bits: Vec<u64>,
}

impl PairMask {
    fn new(n: usize) -> Self {
        Self {
            n,
            bits: vec![0; (n * n).div_ceil(64)],
        }
    }

    fn forbid(&mut self, i: usize, j: usize) {
        let k = i * self.n + j;
        self.bits[k / 64] |= 1 << (k % 64);
    }

    fn forbidden(&self, i: usize, j: usize) -> bool {
        let k = i * self.n + j;
        self.bits[k / 64] >> (k % 64) & 1 == 1
    }
}

/// ACGT -> 0..3; cualquier otra base -> 4 (no se aparea). Orden A,C,G,T a propósito: distinto del T,C,A,G de
/// `translate::base_code` (las tablas de energía de fold.rs se indexan así).
fn encode(bases: &str) -> Vec<u8> {
    bases
        .bytes()
        .map(|b| match b.to_ascii_uppercase() {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' | b'U' => 3,
            _ => 4,
        })
        .collect()
}

fn complementary(a: u8, b: u8) -> bool {
    a < 4 && b < 4 && a + b == 3
}

/// ¿Pueden aparearse las bases (5′ `a`, 3′ `b`)? Watson-Crick, y G·U/U·G si `p.gu`.
fn pairs(p: &Params, a: u8, b: u8) -> bool {
    complementary(a, b) || p.gu && matches!((a, b), (2, 3) | (3, 2))
}

/// Tipo de par 0..6 (AU,CG,GC,UA,GU,UG); solo vale si `pairs(p, a, b)`. Un Watson-Crick coincide con `a`.
fn pair_type(a: u8, b: u8) -> usize {
    match (a, b) {
        (2, 3) => 4,
        (3, 2) => 5,
        _ => a as usize,
    }
}

/// Penalización de extremo AU/GU de un par (i,j) en el exterior, un multibucle o un bulge > 1. 0 en ADN.
fn end(p: &Params, s: &[u8], i: usize, j: usize) -> i32 {
    if matches!(pair_type(s[i], s[j]), 0 | 3 | 4 | 5) {
        p.term_au
    } else {
        0
    }
}

/// Igual que `end` pero con el término de cierre de bucle interno.
fn internal_end(p: &Params, s: &[u8], i: usize, j: usize) -> i32 {
    if matches!(pair_type(s[i], s[j]), 0 | 3 | 4 | 5) {
        p.internal_au
    } else {
        0
    }
}

/// Matrices triangulares V y WM.
struct Tri {
    n: usize,
    off: Vec<usize>,
    data: Vec<i32>,
}

impl Tri {
    fn new(n: usize) -> Self {
        let mut off = Vec::with_capacity(n);
        let mut total = 0;
        for i in 0..n {
            off.push(total);
            total += n - i;
        }
        Self {
            n,
            off,
            data: vec![INF; total],
        }
    }

    #[inline]
    fn get(&self, i: usize, j: usize) -> i32 {
        if i > j || j >= self.n {
            INF
        } else {
            self.data[self.off[i] + j - i]
        }
    }

    #[inline]
    fn set(&mut self, i: usize, j: usize, v: i32) {
        self.data[self.off[i] + j - i] = v;
    }
}

/// Familias de ramas exactas del multibucle de ADN: `x[k](a,b)` = mínimo con exactamente k+1 ramas (pares de V) dentro de
/// [a,b], con `free` por base fuera de ramas (`INF` = ramas contiguas). Con `open_last`, el último índice es «k+1 o más».
struct Branches {
    free: i32,
    open_last: bool,
    x: Vec<Tri>,
}

impl Branches {
    fn new(n: usize, free: i32, slots: usize, open_last: bool) -> Self {
        Self {
            free,
            open_last,
            x: (0..slots).map(|_| Tri::new(n)).collect(),
        }
    }

    /// Resto tras la primera rama: k-1 ramas (o k-1 / k si es el último índice abierto).
    fn rest(&self, k: usize, a: usize, b: usize) -> i32 {
        let r = self.x[k - 1].get(a, b);
        if self.open_last && k == self.x.len() - 1 {
            r.min(self.x[k].get(a, b))
        } else {
            r
        }
    }

    /// Rellena (i,j) tras fijar V(i,j); `row` = m < j con V(i,m) < INF. Comprobar siempre `< INF`: V es negativo.
    fn fill(&mut self, v: &Tri, row: &[usize], i: usize, j: usize) {
        let mut b0 = v.get(i, j);
        if self.free < INF {
            b0 = b0
                .min(self.x[0].get(i + 1, j) + self.free)
                .min(self.x[0].get(i, j - 1) + self.free);
        }
        self.x[0].set(i, j, b0.min(INF));
        for k in 1..self.x.len() {
            let mut best = INF;
            if self.free < INF {
                best = self.x[k].get(i + 1, j) + self.free;
            }
            for &m in row {
                let rest = self.rest(k, m + 1, j);
                if rest < INF {
                    best = best.min(v.get(i, m) + rest);
                }
            }
            self.x[k].set(i, j, best.min(INF));
        }
    }
}

/// Matrices del multibucle exacto de ADN.
struct MlTables {
    /// `C(i,j) = min_u wm(i,u-1) + wm(u,j)` (≥ 2 ramas, sin base libre extra).
    split: Tri,
    /// Ramas contiguas: 1, 2, 3 y 4 o más.
    tight: Branches,
    /// Exactamente 3 ramas, `four_free` por base libre.
    four: Branches,
}

/// Candidatos de cierre de V(i,j) con la Tabla S2, en el orden del traceback: tight (2 o 4+ ramas), 4 ramas sin bases libres,
/// 4 ramas con bases libres, base libre en i+1, en j-1 y en un hueco. `INF` si no aplica.
// `end()` por rama no se suma: vale 0 en ADN.
fn ml_terms(p: &Params, s2: &MlS2, ml: &MlTables, wm: &Tri, i: usize, j: usize) -> [i32; 6] {
    let add = |x: i32, c: i32| if x < INF { x + c } else { INF };
    let (a, b) = (i + 1, j - 1);
    let tight = ml.tight.x[1].get(a, b).min(ml.tight.x[3].get(a, b));
    let lo = p.ml_a + p.ml_b;
    let mut gap = INF;
    for u in i + 2..j - 1 {
        let (l, r) = (wm.get(a, u - 1), wm.get(u + 1, b));
        if l < INF && r < INF {
            gap = gap.min(l + r);
        }
    }
    [
        add(tight, s2.tight),
        add(ml.tight.x[2].get(a, b), s2.four_tight),
        add(ml.four.x[2].get(a, b), s2.four),
        add(ml.split.get(i + 2, b), p.ml_c + lo),
        add(ml.split.get(a, j - 2), p.ml_c + lo),
        add(gap, p.ml_c + lo),
    ]
}

/// Energía del bucle cerrado por (i,j) y (k,l), o `None` si no es un apilamiento/bulge/interno válido.
fn interior(p: &Params, s: &[u8], i: usize, k: usize, l: usize, j: usize) -> i32 {
    let (n1, n2) = (k - i - 1, j - l - 1);
    let st = || p.stack[pair_type(s[i], s[j])][pair_type(s[k], s[l])];
    match (n1, n2) {
        (0, 0) => st(),
        (0, n) | (n, 0) => {
            p.bulge[n]
                + if n == 1 {
                    st()
                } else {
                    end(p, s, i, j) + end(p, s, k, l)
                }
        }
        (a, b) => {
            p.internal[a + b]
                + p.asym * a.abs_diff(b) as i32
                + internal_end(p, s, i, j)
                + internal_end(p, s, k, l)
        }
    }
}

/// `None` = cancelado.
fn mfe(
    s: &[u8],
    p: &Params,
    forbid: &PairMask,
    cancel: &AtomicBool,
    progress: &AtomicU32,
) -> Option<Folded> {
    let n = s.len();
    if n < MIN_HAIRPIN + 2 {
        return Some(Folded {
            dg: 0.0,
            pairs: Vec::new(),
        });
    }
    let can_pair =
        |i: usize, j: usize| j - i > MIN_HAIRPIN && pairs(p, s[i], s[j]) && !forbid.forbidden(i, j);
    let mut v = Tri::new(n);
    let mut wm = Tri::new(n);
    // Solo ADN: el ARN no reserva nada extra.
    let mut ml = p.ml_s2.map(|s2| {
        let four_free = s2.four_free;
        MlTables {
            split: Tri::new(n),
            tight: Branches::new(n, INF, 4, true),
            four: Branches::new(n, four_free, 3, false),
        }
    });
    let mut row: Vec<usize> = Vec::new();

    for i in (0..n).rev() {
        row.clear();
        if cancel.load(Ordering::Relaxed) {
            return None;
        }
        progress.store(((n - i) * 100 / n) as u32, Ordering::Relaxed);

        for j in i + 1..n {
            let mut best = INF;
            if can_pair(i, j) {
                best = p.hairpin[j - i - 1];
                for k in i + 1..j {
                    let n1 = k - i - 1;
                    if n1 > MAX_INTERNAL {
                        break;
                    }
                    for l in (k + MIN_HAIRPIN + 1..j).rev() {
                        if n1 + (j - l - 1) > MAX_INTERNAL {
                            break;
                        }
                        let inner = v.get(k, l);
                        if inner < INF {
                            best = best.min(inner + interior(p, s, i, k, l, j));
                        }
                    }
                }
                if let (Some(s2), Some(ml)) = (&p.ml_s2, &ml) {
                    for t in ml_terms(p, s2, ml, &wm, i, j) {
                        best = best.min(t);
                    }
                } else {
                    for u in i + 1..j - 1 {
                        let (a, b) = (wm.get(i + 1, u), wm.get(u + 1, j - 1));
                        if a < INF && b < INF {
                            best = best.min(a + b + p.ml_a + p.ml_b + end(p, s, i, j));
                        }
                    }
                }
            }
            v.set(i, j, best);

            let mut w = wm
                .get(i + 1, j)
                .min(wm.get(i, j - 1))
                .saturating_add(p.ml_c);
            if best < INF {
                w = w.min(best + p.ml_b + end(p, s, i, j));
            }
            let mut split = INF;
            for u in i + 1..=j {
                let (a, b) = (wm.get(i, u - 1), wm.get(u, j));
                w = w.min(a.saturating_add(b));
                if a < INF && b < INF {
                    split = split.min(a + b);
                }
            }
            wm.set(i, j, w.min(INF));
            if let Some(ml) = &mut ml {
                ml.split.set(i, j, split);
                ml.tight.fill(&v, &row, i, j);
                ml.four.fill(&v, &row, i, j);
                if best < INF {
                    row.push(j);
                }
            }
        }
    }

    // Exterior: w[j] = mejor energía del prefijo de longitud j.
    let mut w = vec![0i32; n + 1];
    for j in 1..=n {
        w[j] = w[j - 1];
        for i in 0..j.saturating_sub(MIN_HAIRPIN + 1) {
            let e = v.get(i, j - 1);
            if e < INF {
                w[j] = w[j].min(w[i] + e + end(p, s, i, j - 1));
            }
        }
    }

    // Traceback.
    let mut pairs = Vec::new();
    let mut stack = Vec::new();
    let mut j = n;
    while j > 0 {
        if w[j] == w[j - 1] {
            j -= 1;
            continue;
        }
        let i = (0..j)
            .find(|&i| {
                v.get(i, j - 1) < INF && w[i] + v.get(i, j - 1) + end(p, s, i, j - 1) == w[j]
            })
            .expect("traceback exterior");
        stack.push(Task::V(i, j - 1));
        j = i;
    }
    while let Some(task) = stack.pop() {
        match task {
            Task::V(i, j) => {
                pairs.push((i, j));
                let target = v.get(i, j);
                if target == p.hairpin[j - i - 1] {
                    continue;
                }
                let mut found = false;
                'search: for k in i + 1..j {
                    let n1 = k - i - 1;
                    if n1 > MAX_INTERNAL {
                        break;
                    }
                    for l in (k + MIN_HAIRPIN + 1..j).rev() {
                        if n1 + (j - l - 1) > MAX_INTERNAL {
                            break;
                        }
                        let inner = v.get(k, l);
                        if inner < INF && inner + interior(p, s, i, k, l, j) == target {
                            stack.push(Task::V(k, l));
                            found = true;
                            break 'search;
                        }
                    }
                }
                if !found && let (Some(s2), Some(ml)) = (&p.ml_s2, &ml) {
                    let terms = ml_terms(p, s2, ml, &wm, i, j);
                    let (a, b) = (i + 1, j - 1);
                    match terms
                        .iter()
                        .position(|&t| t < INF && t == target)
                        .expect("traceback multibucle S2")
                    {
                        0 => {
                            let k = if ml.tight.x[1].get(a, b) < INF
                                && ml.tight.x[1].get(a, b) + s2.tight == target
                            {
                                1
                            } else {
                                3
                            };
                            stack.push(Task::Br(Fam::Tight, k, a, b));
                        }
                        1 => stack.push(Task::Br(Fam::Tight, 2, a, b)),
                        2 => stack.push(Task::Br(Fam::Four, 2, a, b)),
                        3 => stack.push(Task::Split(i + 2, b)),
                        4 => stack.push(Task::Split(a, j - 2)),
                        _ => {
                            let u = (i + 2..j - 1)
                                .find(|&u| {
                                    let (l, r) = (wm.get(a, u - 1), wm.get(u + 1, b));
                                    l < INF && r < INF && l + r + p.ml_c + p.ml_a + p.ml_b == target
                                })
                                .expect("traceback hueco del multibucle");
                            stack.push(Task::Wm(a, u - 1));
                            stack.push(Task::Wm(u + 1, b));
                        }
                    }
                } else if !found {
                    let u = (i + 1..j - 1)
                        .find(|&u| {
                            let (a, b) = (wm.get(i + 1, u), wm.get(u + 1, j - 1));
                            a < INF
                                && b < INF
                                && a + b + p.ml_a + p.ml_b + end(p, s, i, j) == target
                        })
                        .expect("traceback multibucle");
                    stack.push(Task::Wm(i + 1, u));
                    stack.push(Task::Wm(u + 1, j - 1));
                }
            }
            Task::Split(a, b) => {
                let target = ml.as_ref().expect("split solo en ADN").split.get(a, b);
                let u = (a + 1..=b)
                    .find(|&u| {
                        let (l, r) = (wm.get(a, u - 1), wm.get(u, b));
                        l < INF && r < INF && l + r == target
                    })
                    .expect("traceback split");
                stack.push(Task::Wm(a, u - 1));
                stack.push(Task::Wm(u, b));
            }
            Task::Br(fam, k, a, b) => {
                let ml = ml.as_ref().expect("ramas solo en ADN");
                let br = match fam {
                    Fam::Tight => &ml.tight,
                    Fam::Four => &ml.four,
                };
                let target = br.x[k].get(a, b);
                let free = br.free;
                if k == 0 {
                    if v.get(a, b) == target {
                        stack.push(Task::V(a, b));
                    } else if br.x[0].get(a + 1, b) < INF && br.x[0].get(a + 1, b) + free == target
                    {
                        stack.push(Task::Br(fam, 0, a + 1, b));
                    } else {
                        stack.push(Task::Br(fam, 0, a, b - 1));
                    }
                } else if free < INF
                    && br.x[k].get(a + 1, b) < INF
                    && br.x[k].get(a + 1, b) + free == target
                {
                    stack.push(Task::Br(fam, k, a + 1, b));
                } else {
                    let open = br.open_last && k == br.x.len() - 1;
                    let (m, kk) = (a + 1..b)
                        .find_map(|m| {
                            let vm = v.get(a, m);
                            if vm >= INF {
                                return None;
                            }
                            let r = br.x[k - 1].get(m + 1, b);
                            if r < INF && vm + r == target {
                                return Some((m, k - 1));
                            }
                            let r = br.x[k].get(m + 1, b);
                            (open && r < INF && vm + r == target).then_some((m, k))
                        })
                        .expect("traceback ramas");
                    stack.push(Task::V(a, m));
                    stack.push(Task::Br(fam, kk, m + 1, b));
                }
            }
            Task::Wm(i, j) => {
                let target = wm.get(i, j);
                if v.get(i, j) < INF && v.get(i, j) + p.ml_b + end(p, s, i, j) == target {
                    stack.push(Task::V(i, j));
                } else if wm.get(i + 1, j) < INF && wm.get(i + 1, j) + p.ml_c == target {
                    stack.push(Task::Wm(i + 1, j));
                } else if j > i && wm.get(i, j - 1) < INF && wm.get(i, j - 1) + p.ml_c == target {
                    stack.push(Task::Wm(i, j - 1));
                } else {
                    let u = (i + 1..=j)
                        .find(|&u| {
                            let (a, b) = (wm.get(i, u - 1), wm.get(u, j));
                            a < INF && b < INF && a + b == target
                        })
                        .expect("traceback WM");
                    stack.push(Task::Wm(i, u - 1));
                    stack.push(Task::Wm(u, j));
                }
            }
        }
    }
    pairs.sort_unstable();
    Some(Folded {
        dg: w[n] as f64 / 100.0,
        pairs,
    })
}

#[derive(Clone, Copy)]
enum Fam {
    Tight,
    Four,
}

enum Task {
    V(usize, usize),
    Wm(usize, usize),
    /// Reparte `split(a,b)` en dos `Wm`.
    Split(usize, usize),
    /// Familia de ramas, índice k y rango.
    Br(Fam, usize, usize, usize),
}

/// Parte los pares en hélices (pares apilados consecutivos).
fn helices(pairs: &[(usize, usize)]) -> Vec<Vec<(usize, usize)>> {
    let mut out: Vec<Vec<(usize, usize)>> = Vec::new();
    for &(i, j) in pairs {
        match out.last_mut() {
            Some(h) if h.last().is_some_and(|&(a, b)| a + 1 == i && b == j + 1) => h.push((i, j)),
            _ => out.push(vec![(i, j)]),
        }
    }
    out
}

/// Bases fuera de ACGT (tras U->T) no se aparean. Devuelve la MFE primero.
pub fn fold(
    bases: &str,
    kind: SeqKind,
    temp_c: f64,
    cancel: &AtomicBool,
    progress: &AtomicU32,
) -> Result<Vec<Folded>, FoldError> {
    fold_with(bases, kind, temp_c, cancel, progress, alt_len_limit(kind))
}

fn fold_with(
    bases: &str,
    kind: SeqKind,
    temp_c: f64,
    cancel: &AtomicBool,
    progress: &AtomicU32,
    alt_limit: usize,
) -> Result<Vec<Folded>, FoldError> {
    if kind == SeqKind::Protein {
        return Err(FoldError::NotNucleotide);
    }
    let len = bases.chars().count();
    if len > MAX_FOLD_LEN {
        return Err(FoldError::TooLong { len });
    }
    let p = if kind == SeqKind::Rna {
        // shortcut: RNA ΔG37 only, no ΔH; add ΔH tables to fold at other temperatures.
        if (temp_c - 37.0).abs() > 1e-9 {
            return Err(FoldError::RnaOnlyAt37 { temp_c });
        }
        Params::rna()
    } else {
        Params::dna(temp_c)
    };
    let s = encode(bases);
    let best =
        mfe(&s, &p, &PairMask::new(s.len()), cancel, progress).ok_or(FoldError::Cancelled)?;
    let mut all = vec![best.clone()];

    if s.len() <= alt_limit {
        // shortcut: alternatives by excluding one helix of the MFE at a time, not a full suboptimal set.
        for helix in helices(&best.pairs) {
            let mut m = PairMask::new(s.len());
            for &(i, j) in &helix {
                m.forbid(i, j);
            }
            let alt = mfe(&s, &p, &m, cancel, progress).ok_or(FoldError::Cancelled)?;
            if !alt.pairs.is_empty() && !all.iter().any(|f| f.pairs == alt.pairs) {
                all.push(alt);
            }
        }
        all[1..].sort_by(|a, b| a.dg.total_cmp(&b.dg));
        let limit = best.dg + DELTA_WINDOW + 1e-9;
        all.retain(|f| f.dg <= limit);
        all.truncate(MAX_STRUCTURES);
    }
    Ok(all)
}

pub fn dot_bracket(len: usize, pairs: &[(usize, usize)]) -> String {
    let mut out = vec![b'.'; len];
    for &(i, j) in pairs {
        out[i] = b'(';
        out[j] = b')';
    }
    String::from_utf8(out).expect("ascii")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::fixtures::splitmix64;
    use crate::analysis::oligo;
    use crate::analysis::tm::nn;

    fn run(seq: &str) -> Vec<Folded> {
        fold(
            seq,
            SeqKind::Dna,
            37.0,
            &AtomicBool::new(false),
            &AtomicU32::new(0),
        )
        .unwrap()
    }

    fn random_dna(seed: &mut u64, len: usize) -> String {
        (0..len)
            .map(|_| b"ACGT"[(splitmix64(seed) % 4) as usize] as char)
            .collect()
    }

    #[test]
    fn stack_matches_tm_nn_at_37c() {
        let p = Params::dna(37.0);
        for (a, x) in b"ACGT".iter().enumerate() {
            for (b, y) in b"ACGT".iter().enumerate() {
                let (dh, ds) = nn(*x, *y);
                let want = ((dh - 310.15 * ds / 1000.0) * 100.0).round() as i32;
                assert_eq!(p.stack[a][b], want);
            }
        }
    }

    #[test]
    fn hairpin_table_is_oligo_loop_dg() {
        let p = Params::dna(37.0);
        assert_eq!((p.hairpin[3], p.hairpin[10]), (350, 460));
        for (n, &dg) in p.hairpin.iter().enumerate().take(61).skip(3) {
            assert_eq!(dg, (loop_dg(n) * 100.0).round() as i32, "n={n}");
        }
    }

    #[test]
    fn loops_scale_with_temperature_and_stacks_use_dh_ds() {
        let (p37, p60) = (Params::dna(37.0), Params::dna(60.0));
        let scale: f64 = 333.15 / 310.15;
        assert_eq!(p60.hairpin[4], (3.5 * scale * 100.0).round() as i32);
        let (dh, ds) = nn(b'C', b'G');
        assert_eq!(
            p60.stack[1][2],
            ((dh - 333.15 * ds / 1000.0) * 100.0).round() as i32
        );
        assert!(
            p60.stack[1][2] > p37.stack[1][2],
            "menos estable a más temperatura"
        );
    }

    /// Tabla S2 (SantaLucia y Hicks 2004, suplemento) sin el +2.6; filas h = 3..7, columnas u = 0..6.
    const S2: [[f64; 7]; 5] = [
        [2.0, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6],
        [-1.0, -0.4, 0.0, 0.4, 0.8, 1.2, 1.6],
        [2.0, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0],
        [2.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2],
        [2.0, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4],
    ];

    /// Forma cerrada del multibucle de ADN (0.01 kcal/mol): tabla para u <= 6 y h <= 7, extrapolación declarada fuera.
    fn ml_s2_energy(p: &Params, h: usize, u: usize) -> i32 {
        let s2 = p.ml_s2.expect("ADN");
        let linear = p.ml_a + p.ml_b * h as i32 + p.ml_c * u as i32;
        match (h, u) {
            (4, 0) => s2.four_tight,
            (_, 0) => s2.tight,
            (4, _) => linear.min(s2.four + s2.four_free * u as i32),
            _ => linear,
        }
    }

    #[test]
    fn multiloop_energy_is_table_s2_for_every_cell() {
        let p = Params::dna(37.0);
        for (r, row) in S2.iter().enumerate() {
            for (u, g) in row.iter().enumerate() {
                assert_eq!(
                    ml_s2_energy(&p, r + 3, u),
                    ((g + 2.6) * 100.0).round() as i32,
                    "h={} u={u}",
                    r + 3
                );
            }
        }
    }

    #[test]
    fn four_helix_row_is_the_most_favorable() {
        let p = Params::dna(37.0);
        for u in 0..=5 {
            let four = ml_s2_energy(&p, 4, u);
            assert!(
                four < ml_s2_energy(&p, 3, u) && four < ml_s2_energy(&p, 5, u),
                "u={u}"
            );
        }
        assert_eq!(ml_s2_energy(&p, 4, 6), ml_s2_energy(&p, 3, 6));
        assert_eq!(ml_s2_energy(&p, 3, 6), 420);
    }

    #[test]
    fn multiloop_beyond_the_table_follows_the_declared_rule() {
        let p = Params::dna(37.0);
        for h in [3, 5, 6, 7] {
            for u in 6..12 {
                assert_eq!(
                    ml_s2_energy(&p, h, u + 1) - ml_s2_energy(&p, h, u),
                    20,
                    "h={h} u={u}"
                );
            }
        }
        for u in 7..=12 {
            assert_eq!(
                ml_s2_energy(&p, 4, u),
                p.ml_a + 4 * p.ml_b + u as i32 * p.ml_c
            );
        }
        for u in 1..=12 {
            assert_eq!(ml_s2_energy(&p, 8, u), ml_s2_energy(&p, 7, u) + 20, "u={u}");
            assert!(ml_s2_energy(&p, 4, u + 1) > ml_s2_energy(&p, 4, u));
        }
        assert_eq!(ml_s2_energy(&p, 8, 0), 460);
    }

    #[test]
    fn bulge_and_internal_extrapolate_above_the_table() {
        let p = Params::dna(37.0);
        assert_eq!(p.bulge[1], 400);
        assert_eq!(p.bulge[10], 430);
        assert_eq!(p.internal[2], p.internal[3]);
        assert_eq!(p.internal[10], 490);
        for n in 11..=MAX_INTERNAL {
            assert_eq!(p.bulge[n], (extrapolate(4.3, n) * 100.0).round() as i32);
            assert_eq!(p.internal[n], (extrapolate(4.9, n) * 100.0).round() as i32);
            assert!(p.bulge[n] > p.bulge[n - 1] && p.internal[n] > p.internal[n - 1]);
        }
    }

    #[test]
    fn gggg_aaaa_cccc_matches_oligo_hairpin() {
        let f = &run("GGGGAAAACCCC")[0];
        let h = oligo::hairpin("GGGGAAAACCCC").unwrap();
        assert!((f.dg - h.dg).abs() <= 0.1, "{} vs {}", f.dg, h.dg);
        assert!((f.dg + 1.98).abs() <= 0.05);
        assert_eq!(f.pairs, vec![(0, 11), (1, 10), (2, 9), (3, 8)]);
    }

    #[test]
    fn cccc_tttttt_gggg_matches_oligo_hairpin() {
        let f = &run("CCCCTTTTTTGGGG")[0];
        let h = oligo::hairpin("CCCCTTTTTTGGGG").unwrap();
        assert!((f.dg - h.dg).abs() <= 0.1, "{} vs {}", f.dg, h.dg);
        assert!((f.dg + 1.48).abs() <= 0.05);
    }

    #[test]
    fn no_complementary_pair_folds_open_at_zero() {
        let f = &run("AAAAAAAAAA")[0];
        assert_eq!((f.dg, f.pairs.len()), (0.0, 0));
    }

    #[test]
    fn positive_hairpin_is_left_open() {
        assert!(oligo::hairpin("ACGTACGTAC").unwrap().dg > 0.0);
        let f = &run("ACGTACGTAC")[0];
        assert_eq!((f.dg, f.pairs.len()), (0.0, 0));
    }

    #[test]
    fn fold_is_never_worse_than_the_oligo_hairpin() {
        let mut seed = 7;
        for t in 0..200 {
            let seq = random_dna(&mut seed, 12 + t % 13);
            let f = &run(&seq)[0];
            // 0.05: each stack is rounded to 0.01 before summing.
            let h = oligo::hairpin(&seq).map_or(0.0, |h| h.dg.min(0.0));
            assert!(f.dg <= h + 0.05, "{seq}: fold {} hairpin {h}", f.dg);
        }
    }

    #[test]
    fn dot_bracket_round_trips_pairs() {
        let f = &run("GGGGAAAACCCC")[0];
        let db = dot_bracket(12, &f.pairs);
        assert_eq!(db, "((((....))))");
        let mut open = Vec::new();
        let mut back = Vec::new();
        for (k, c) in db.bytes().enumerate() {
            match c {
                b'(' => open.push(k),
                b')' => back.push((open.pop().unwrap(), k)),
                _ => {}
            }
        }
        back.sort_unstable();
        assert_eq!(back, f.pairs);
    }

    #[test]
    fn ambiguous_bases_do_not_pair() {
        let f = &run("GGGGAAAANCCC")[0];
        assert!(f.pairs.iter().all(|&(i, j)| i != 8 && j != 8));
        let n = &run("NNNNNNNNNNNN")[0];
        assert!(n.pairs.is_empty());
    }

    #[test]
    fn fold_is_refused_above_3000_nt_with_a_named_limit() {
        let seq = "A".repeat(MAX_FOLD_LEN + 1);
        let e = fold(
            &seq,
            SeqKind::Dna,
            37.0,
            &AtomicBool::new(false),
            &AtomicU32::new(0),
        )
        .unwrap_err();
        assert_eq!(e, FoldError::TooLong { len: 3001 });
        assert!(e.message().contains("3000") && e.message().contains("3001"));
    }

    #[test]
    fn protein_is_refused() {
        let e = fold(
            "MKV",
            SeqKind::Protein,
            37.0,
            &AtomicBool::new(false),
            &AtomicU32::new(0),
        )
        .unwrap_err();
        assert_eq!(e, FoldError::NotNucleotide);
    }

    /// Energía (0.01 kcal/mol) de una estructura anidada puntuada bucle a bucle, sin pasar por el DP; añade a `mls` el
    /// número de hélices de cada multibucle (cierre incluido).
    fn eval_loops(
        p: &Params,
        s: &[u8],
        pairs: &[(usize, usize)],
        ml: &impl Fn(usize, usize) -> i32,
        mls: &mut Vec<usize>,
    ) -> i32 {
        let mut partner = vec![usize::MAX; s.len()];
        for &(i, j) in pairs {
            partner[i] = j;
        }
        // Pares hijos directos de (i, j), o del exterior si `range` es todo el vector.
        let children = |from: usize, to: usize| {
            let (mut out, mut x) = (Vec::new(), from);
            while x < to {
                if partner[x] != usize::MAX {
                    out.push((x, partner[x]));
                    x = partner[x] + 1;
                } else {
                    x += 1;
                }
            }
            out
        };
        fn pair_dg(
            p: &Params,
            s: &[u8],
            ml: &impl Fn(usize, usize) -> i32,
            children: &impl Fn(usize, usize) -> Vec<(usize, usize)>,
            mls: &mut Vec<usize>,
            i: usize,
            j: usize,
        ) -> i32 {
            let ch = children(i + 1, j);
            let mut e = match ch.as_slice() {
                [] => p.hairpin[j - i - 1],
                &[(k, l)] => interior(p, s, i, k, l, j),
                _ => {
                    let h = ch.len() + 1;
                    let u = j - i - 1 - ch.iter().map(|&(k, l)| l - k + 1).sum::<usize>();
                    mls.push(h);
                    ml(h, u)
                        + end(p, s, i, j)
                        + ch.iter().map(|&(k, l)| end(p, s, k, l)).sum::<i32>()
                }
            };
            for &(k, l) in &ch {
                e += pair_dg(p, s, ml, children, mls, k, l);
            }
            e
        }
        children(0, s.len())
            .iter()
            .map(|&(i, j)| end(p, s, i, j) + pair_dg(p, s, ml, &children, mls, i, j))
            .sum()
    }

    fn eval_dg(
        p: &Params,
        s: &[u8],
        pairs: &[(usize, usize)],
        ml: impl Fn(usize, usize) -> i32,
    ) -> i32 {
        eval_loops(p, s, pairs, &ml, &mut Vec::new())
    }

    fn run_rna(seq: &str) -> Vec<Folded> {
        fold(
            seq,
            SeqKind::Rna,
            37.0,
            &AtomicBool::new(false),
            &AtomicU32::new(0),
        )
        .unwrap()
    }

    #[test]
    fn rna_stack_matches_nndb_table() {
        let p = Params::rna();
        for ((a, b), g) in [
            ((1, 1), -330),
            ((2, 1), -340),
            ((0, 3), -110),
            ((3, 0), -130),
            ((4, 5), 130),
            ((5, 4), 30),
            ((0, 4), -60),
            ((2, 5), -250),
        ] {
            assert_eq!(p.stack[a][b], g, "stack[{a}][{b}]");
        }
    }

    #[test]
    fn rna_stack_table_is_strand_symmetric() {
        let p = Params::rna();
        let rev = [3, 2, 1, 0, 5, 4];
        for a in 0..6 {
            for b in 0..6 {
                assert_eq!(p.stack[a][b], p.stack[rev[b]][rev[a]], "{a} {b}");
            }
        }
    }

    #[test]
    fn rna_loop_tables_match_nndb() {
        let p = Params::rna();
        assert!(p.hairpin[..3].iter().all(|&g| g == INF));
        assert_eq!((p.hairpin[3], p.hairpin[9], p.hairpin[30]), (540, 640, 770));
        assert_eq!(
            p.hairpin[31],
            ((6.4 + 1.75 * 1.987e-3 * 310.15 * (31f64 / 9.0).ln()) * 100.0).round() as i32
        );
        assert_eq!((p.bulge[1], p.bulge[2], p.bulge[30]), (380, 280, 610));
        assert_eq!((p.internal[4], p.internal[30]), (110, 370));
    }

    #[test]
    fn rna_scalar_terms_are_the_documented_values() {
        let p = Params::rna();
        assert_eq!((p.term_au, p.internal_au, p.asym, p.gu), (45, 70, 60, true));
    }

    #[test]
    fn rna_multiloop_uses_the_nndb_table_a_and_c() {
        let p = Params::rna();
        assert_eq!((p.ml_a, p.ml_b, p.ml_c), (925, -63, 0));
    }

    #[test]
    fn rna_interior_terms_add_up() {
        let p = Params::rna();
        // 1x3 interno cerrado por A·U fuera y G·C dentro.
        assert_eq!(interior(&p, &encode("AAGAAACAAAU"), 0, 2, 6, 10), 300);
        // Bulge de 1 entre G·C y C·G.
        assert_eq!(interior(&p, &encode("GACGC"), 0, 2, 3, 4), 40);
        // Bulge de 2 entre A·U y G·C.
        assert_eq!(interior(&p, &encode("AAAGCU"), 0, 3, 4, 5), 325);
    }

    #[test]
    fn rna_folds_instead_of_being_refused() {
        assert!(
            fold(
                "GGGGAAAACCCC",
                SeqKind::Rna,
                37.0,
                &AtomicBool::new(false),
                &AtomicU32::new(0),
            )
            .is_ok()
        );
    }

    #[test]
    fn rna_gc_hairpin_matches_the_hand_sum() {
        let f = &run_rna("GGGGAAAACCCC")[0];
        assert_eq!(f.dg, -4.30);
        assert_eq!(f.pairs, vec![(0, 11), (1, 10), (2, 9), (3, 8)]);
    }

    #[test]
    fn rna_terminal_au_penalty_at_the_exterior_end() {
        let f = &run_rna("AGGGAAAACCCU")[0];
        assert!(f.pairs.contains(&(0, 11)));
        assert_eq!(f.dg, -2.65);
    }

    #[test]
    fn rna_allows_gu_pairs() {
        // Sin G·U la hélice se queda en 3 pares (G·C, C·G, G·C); el cuarto, G3·U8, solo existe en ARN.
        // ΔG a mano: GC→CG -3.4, CG→GC -2.4, GC→GU -1.5, horquilla de 4 nt +5.6 = -1.70.
        let seq = "GCGGAAAAUCGC";
        let b = seq.as_bytes();
        let rna = &run_rna(seq)[0];
        assert!(
            rna.pairs
                .iter()
                .any(|&(i, j)| matches!((b[i], b[j]), (b'G', b'U') | (b'U', b'G')))
        );
        assert!(rna.pairs.iter().all(|&(i, j)| matches!(
            (b[i], b[j]),
            (b'A', b'U') | (b'U', b'A') | (b'C', b'G') | (b'G', b'C') | (b'G', b'U') | (b'U', b'G')
        )));
        assert_eq!(rna.pairs, vec![(0, 11), (1, 10), (2, 9), (3, 8)]);
        assert_eq!(rna.dg, -1.70);
        let dna_seq = seq.replace('U', "T");
        let d = dna_seq.as_bytes();
        let dna = &run(&dna_seq)[0];
        assert!(
            dna.pairs
                .iter()
                .all(|&(i, j)| !matches!((d[i], d[j]), (b'G', b'T') | (b'T', b'G')))
        );
    }

    #[test]
    fn rna_and_dna_agree_on_a_gc_stem() {
        for seq in ["GGGGAAAACCCC", "GGGCGCAAAAGCGCCC"] {
            let rna = &run_rna(seq)[0];
            let dna = &run(seq)[0];
            assert_eq!(rna.pairs, dna.pairs, "{seq}");
        }
        let rna = &run_rna("GGGCGCAAAAGCGCCC")[0];
        assert_eq!(rna.dg, -10.20);
        assert!(rna.dg < run("GGGCGCAAAAGCGCCC")[0].dg);
    }

    #[test]
    fn rna_t_and_u_are_the_same_base() {
        assert_eq!(run_rna("GGGGUUUUCCCC"), run_rna("GGGGTTTTCCCC"));
    }

    #[test]
    fn rna_pairs_are_valid_and_nested() {
        for seed in 1..=50u64 {
            let mut st = seed;
            let seq = random_dna(&mut st, 20 + (seed as usize * 7) % 41);
            let b = seq.as_bytes();
            let f = &run_rna(&seq)[0];
            for &(i, j) in &f.pairs {
                assert!(j - i > 3);
                let ok = matches!(
                    (b[i], b[j]),
                    (b'A', b'T')
                        | (b'T', b'A')
                        | (b'C', b'G')
                        | (b'G', b'C')
                        | (b'G', b'T')
                        | (b'T', b'G')
                );
                assert!(ok, "{seq} {i} {j}");
            }
            for &(i, j) in &f.pairs {
                for &(k, l) in &f.pairs {
                    assert!(!(i < k && k < j && j < l), "cross {seq}");
                }
            }
        }
    }

    #[test]
    fn rna_is_refused_away_from_37c() {
        let e = fold(
            "GGGGAAAACCCC",
            SeqKind::Rna,
            60.0,
            &AtomicBool::new(false),
            &AtomicU32::new(0),
        )
        .unwrap_err();
        assert_eq!(e, FoldError::RnaOnlyAt37 { temp_c: 60.0 });
        assert!(e.message().contains("37"));
    }

    #[test]
    fn cancel_returns_cancelled() {
        let e = fold(
            "GGGGAAAACCCC",
            SeqKind::Dna,
            37.0,
            &AtomicBool::new(true),
            &AtomicU32::new(0),
        )
        .unwrap_err();
        assert_eq!(e, FoldError::Cancelled);
    }

    fn rich(seed: u64, len: usize) -> String {
        let mut s = seed;
        random_dna(&mut s, len)
    }

    #[test]
    fn alternatives_are_distinct_and_sorted() {
        let all = run(&rich(11, 90));
        for (a, b) in all.iter().zip(all.iter().skip(1)).skip(1) {
            assert!(a.dg <= b.dg);
        }
        for (x, f) in all.iter().enumerate() {
            assert!(all.iter().skip(x + 1).all(|g| g.pairs != f.pairs));
        }
    }

    #[test]
    fn alternatives_stay_within_the_window_and_cap() {
        for seed in 1..6 {
            let all = run(&rich(seed, 100));
            assert!(all.len() <= MAX_STRUCTURES);
            assert!(all.iter().all(|f| f.dg <= all[0].dg + DELTA_WINDOW + 1e-6));
        }
    }

    #[test]
    fn mfe_is_first() {
        for seed in 1..6 {
            let all = run(&rich(seed, 80));
            assert!(all.iter().all(|f| f.dg >= all[0].dg));
        }
    }

    #[test]
    fn rna_alt_limit_is_lower_and_fold_respects_each() {
        assert!(alt_len_limit(SeqKind::Rna) < alt_len_limit(SeqKind::Dna));
        let n = |kind, len: usize| {
            let seq: String = "GGGGAAAACCCC".chars().cycle().take(len).collect();
            fold(
                &seq,
                kind,
                37.0,
                &AtomicBool::new(false),
                &AtomicU32::new(0),
            )
            .unwrap()
            .len()
        };
        // un nt por encima del límite de cada especie: solo la MFE
        assert_eq!(n(SeqKind::Rna, alt_len_limit(SeqKind::Rna) + 1), 1);
        assert_eq!(n(SeqKind::Dna, alt_len_limit(SeqKind::Dna) + 1), 1);
    }

    #[test]
    fn no_alternatives_above_the_length_limit() {
        let seq = "GGGGAAAACCCCTTTTGGGGAAAACCCC".to_string();
        let go = |limit| {
            fold_with(
                &seq,
                SeqKind::Dna,
                37.0,
                &AtomicBool::new(false),
                &AtomicU32::new(0),
                limit,
            )
            .unwrap()
        };
        assert_eq!(go(27).len(), 1);
        assert!(go(28).len() > 1);
    }

    /// Valores fijados con el multibucle de ADN de la Tabla S2 (SantaLucia y Hicks 2004, suplemento); se regeneraron al sustituir los parámetros provisionales.
    #[test]
    fn dna_folds_are_pinned() {
        let want: [(&str, &[(f64, &str)]); 5] = [
            (
                "1",
                &[
                    (
                        -3.22,
                        ".(((((((..(((...)))(((...)))...(((........))).)))))))...........................",
                    ),
                    (
                        -2.69,
                        ".(((((((..(((...))).......((((.......)))).....)))))))...........................",
                    ),
                    (
                        -2.35,
                        ".(((((((......................................)))))))...........................",
                    ),
                ],
            ),
            (
                "2",
                &[
                    (
                        -2.04,
                        ".....................(((((...........)))))...(((....))).........................",
                    ),
                    (
                        -1.85,
                        ".....................(((((...........)))))......................................",
                    ),
                    (
                        -0.66,
                        "..........((((........))))((((...............(((....))))))).....................",
                    ),
                ],
            ),
            (
                "3",
                &[(
                    -0.16,
                    "(((....)))......................................................................",
                )],
            ),
            (
                "4",
                &[
                    (
                        -2.21,
                        ".........((((.....((.....))))))..................................((((.....))))..",
                    ),
                    (
                        -1.87,
                        ".........((((..............))))..................................((((.....))))..",
                    ),
                    (
                        -1.52,
                        "..(((.....)))....................................................((((.....))))..",
                    ),
                    (
                        -1.08,
                        ".........((((.....((.....)))))).................................................",
                    ),
                ],
            ),
            (
                "GGGGAAAACCCCTTTTGGGGAAAACCCC",
                &[
                    (-3.98, "((((....))))....((((....))))"),
                    (-2.68, "((((....((((....))))....))))"),
                ],
            ),
        ];
        for (key, folds) in want {
            let seq = key
                .parse::<u64>()
                .map_or_else(|_| key.to_string(), |s| rich(s, 80));
            let got = run(&seq);
            assert_eq!(got.len(), folds.len(), "{key}");
            for (f, (dg, db)) in got.iter().zip(folds) {
                assert_eq!(
                    (f.dg, dot_bracket(seq.len(), &f.pairs).as_str()),
                    (*dg, *db),
                    "{key}"
                );
            }
        }
    }

    /// Valores fijados con el modelo de multibucle de ARN previo a la fase 13b; el MFE de cada uno contiene un multibucle.
    #[test]
    fn rna_folds_are_pinned() {
        let want: [(u64, &[(f64, &str)]); 3] = [
            (
                110,
                &[
                    (
                        -13.82,
                        "((((((((....((((.(((.....))).)))).(((((.((....)).)))))..(((...)))......)))))))).",
                    ),
                    (
                        -12.89,
                        "((((((((....((((.(((.....))).)))).(((((.((....)).))))).................)))))))).",
                    ),
                    (
                        -12.77,
                        "((((((((....((((.(((.....))).))))..(((((.......)))))....(((...)))......)))))))).",
                    ),
                    (
                        -12.15,
                        "((((((((..........(((........((...(((((.((....)).))))))))))............)))))))).",
                    ),
                    (
                        -9.7,
                        "(((((((..(((..((.............((...(((((.((....)).))))))))).))).))).....)))).....",
                    ),
                ],
            ),
            (
                141,
                &[
                    (
                        -12.04,
                        "..((.(((...((.(((((.........)))))))((((((((.........))))))))..............))).))",
                    ),
                    (
                        -11.4,
                        "...........((.(((((.........)))))))((((((((.........))))))))....................",
                    ),
                    (
                        -11.05,
                        "..((((..(((.((((((.((.(((((((...)))...)))).))..)).))))....)))..)))).............",
                    ),
                ],
            ),
            (
                814,
                &[
                    (
                        -20.59,
                        "..................(((((((((..(((((((((......))))))))).((((((....)))))))).)))))))",
                    ),
                    (
                        -19.34,
                        "..................(((((((....(((((((((......))))))))).((((((....))))))...)))))))",
                    ),
                ],
            ),
        ];
        for (seed, folds) in want {
            let seq = rich(seed, 80);
            let got = run_rna(&seq);
            assert_eq!(got.len(), folds.len(), "{seed}");
            for (f, (dg, db)) in got.iter().zip(folds) {
                assert_eq!(
                    (f.dg, dot_bracket(seq.len(), &f.pairs).as_str()),
                    (*dg, *db),
                    "{seed}"
                );
            }
            let mut mls = Vec::new();
            eval_loops(
                &Params::rna(),
                &encode(&seq),
                &got[0].pairs,
                &|_, _| 0,
                &mut mls,
            );
            assert!(!mls.is_empty(), "{seed}: el MFE no tiene multibucle");
        }
    }

    #[test]
    fn dna_mfe_energy_equals_rescoring_of_its_structure() {
        let p = Params::dna(37.0);
        let ml = |h: usize, u: usize| ml_s2_energy(&p, h, u);
        let (mut h4, mut other) = (0, 0);
        for k in 1..=30u64 {
            let mut seed = k;
            let len = 60 + (splitmix64(&mut seed) % 61) as usize;
            let seq = random_dna(&mut seed, len);
            let s = encode(&seq);
            for f in run(&seq) {
                assert_eq!(
                    (f.dg * 100.0).round() as i32,
                    eval_dg(&p, &s, &f.pairs, ml),
                    "secuencia {k}: {seq}"
                );
                let mut mls = Vec::new();
                eval_loops(&p, &s, &f.pairs, &ml, &mut mls);
                h4 += mls.iter().filter(|&&h| h == 4).count();
                other += mls.iter().filter(|&&h| h != 4).count();
            }
        }
        assert!(h4 > 0 && other > 0, "h4 {h4}, otros {other}");
    }

    /// Tallo de cierre GGGGGG..CCCCCC con h-1 ramas CGCGC TTTT GCGCG y u bases A repartidas; el `PairMask` deja solo los
    /// pares diseñados, así que el MFE solo elige entre sus subconjuntos.
    #[test]
    fn designed_multiloops_fold_with_the_table_energy() {
        let p = Params::dna(37.0);
        for (h, u) in [(3, 0), (3, 3), (4, 0), (4, 2), (5, 0), (5, 1)] {
            let (mut seq, mut pairs) = ("GGGGGG".to_string(), Vec::new());
            let gaps = h; // h-1 ramas = h huecos
            for g in 0..gaps {
                seq.push_str(&"A".repeat(u / gaps + usize::from(g < u % gaps)));
                if g < h - 1 {
                    let o = seq.len();
                    seq.push_str("CGCGCTTTTGCGCG");
                    pairs.extend((0..5).map(|d| (o + d, o + 13 - d)));
                }
            }
            seq.push_str("CCCCCC");
            let n = seq.len();
            pairs.extend((0..6).map(|d| (d, n - 1 - d)));
            pairs.sort_unstable();
            let mut mask = PairMask::new(n);
            for i in 0..n {
                for j in i + 1..n {
                    if !pairs.contains(&(i, j)) {
                        mask.forbid(i, j);
                    }
                }
            }
            let s = encode(&seq);
            let f = mfe(&s, &p, &mask, &AtomicBool::new(false), &AtomicU32::new(0)).unwrap();
            assert_eq!(f.pairs, pairs, "h={h} u={u}: {seq}");
            let table = ((S2[h - 3][u] + 2.6) * 100.0).round() as i32;
            assert_eq!(
                (f.dg * 100.0).round() as i32,
                eval_dg(&p, &s, &pairs, |_, _| 0) + table,
                "h={h} u={u}"
            );
        }
    }

    #[test]
    fn dna_never_pairs_g_with_t() {
        let f = &run("GGGGAAAATCCC")[0];
        assert!(!f.pairs.contains(&(3, 8)));
    }

    #[test]
    #[ignore]
    fn fold_3000_nt_timing() {
        let go = |kind: SeqKind, len: usize| {
            let seq = rich(5, len);
            let t = std::time::Instant::now();
            let all = fold(
                &seq,
                kind,
                37.0,
                &AtomicBool::new(false),
                &AtomicU32::new(0),
            )
            .unwrap();
            println!(
                "{kind:?} {len} nt: {:?}, {} structures, dG {}",
                t.elapsed(),
                all.len(),
                all[0].dg
            );
        };
        go(SeqKind::Dna, 3000);
        go(SeqKind::Dna, 1000);
        go(SeqKind::Dna, alt_len_limit(SeqKind::Dna));
        go(SeqKind::Rna, alt_len_limit(SeqKind::Rna));
    }
}
