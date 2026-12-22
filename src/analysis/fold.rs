//! Plegamiento de ssDNA por mínima energía libre (recursiones de Zuker, sin pseudonudos).
//!
//! Mismo modelo que `oligo::hairpin` (apilamientos de `tm::nn`, bucle de horquilla
//! `oligo::loop_dg`, bucle mínimo de 3, sin términos terminales) más bulges, bucles internos
//! y multibucles. Es una estimación: ADN (SantaLucia) o ARN (Turner 2004, modelo reducido, solo a 37 °C), 1 M Na⁺ y sin pseudonudos. Energías en `i32`
//! de 0.01 kcal/mol.
// shortcut: ΔG at 1 M NaCl, no salt correction (as oligo.rs); revisit with a salt box.

use std::sync::atomic::{AtomicBool, AtomicU32, Ordering};

use super::fold_tables::{RnaTables, rna_tables};
use super::oligo::loop_dg;
use super::tm::nn;
use crate::model::SeqKind;

pub const MAX_FOLD_LEN: usize = 3000;
/// Alternativas solo hasta esta longitud. Medido en release (fase 18 A6, `fold_3000_nt_timing`, alternativas en paralelo con
/// 12 hilos): ARN 400 nt con alternativas 1.2 s; ADN 450 nt con alternativas 0.9 s; ADN 1000 nt (solo MFE) 1.2 s; MFE solo de
/// 3000 nt: ARN 25.3 s, ADN 47.3 s (cancelable). Antes de paralelizar: ARN 400 nt 3.8 s, ADN 450 nt 3.7 s.
pub fn alt_len_limit(kind: SeqKind) -> usize {
    // shortcut: ARN se queda en 400 y ADN en 450 (no pasan de 4.5 s ni con 1 hilo: ≈ 3.8 s antes de paralelizar); subirlos exige medir con 1 hilo.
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
    /// `b` de NNDB por unidad de asimetría media (0,91 en ARN, 0 en ADN) y strain de los multibucles de 3 hélices sin
    /// bases libres suficientes; solo se aplican tras el DP (`multiloop_extra`).
    ml_asym: i32,
    ml_strain: i32,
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
    /// Tablas NNDB (mismatch terminal, horquillas especiales); `None` en ADN, que no las usa.
    rna: Option<&'static RnaTables>,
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
// shortcut: model without the special GU motif, salt or other temperatures (see docs/phase10-rna-params.md); add those to improve the estimate.
/// Filas = par exterior, columnas = segundo par; tipos AU,CG,GC,UA,GU,UG.
pub(crate) const RNA_STACK_37: [[f64; 6]; 6] = [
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
// Verified: NNDB Turner 2004 multibranch table (turner_2004_multi_branch.htm), dG37: a = +9.25, c = -0.63 per helix.
// shortcut: b·(average asymmetry, max 2.0) and the strain term (3-way loops with fewer than 2 unpaired bases) are applied after
// the DP (`multiloop_extra`): above 400 nt (no alternatives) they only correct the ΔG of the one structure, the MFE does not
// search for them; put them in the DP (gaps on both sides of each helix) if that matters.
const RNA_ML_A_37: f64 = 9.25;
const RNA_ML_PER_HELIX_37: f64 = -0.63;
// En 0,01 kcal/mol (+0,91 y +3,14): 3.14 como `f64` dispara `clippy::approx_constant`.
const RNA_ML_ASYM_37: i32 = 91;
const RNA_ML_STRAIN_37: i32 = 314;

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
            ml_asym: 0,
            ml_strain: 0,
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
            rna: None,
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
        let tables = rna_tables();
        internal[4..7].copy_from_slice(&tables.il_init);
        Self {
            stack,
            hairpin,
            bulge,
            internal,
            ml_a: units(RNA_ML_A_37),
            ml_b: units(RNA_ML_PER_HELIX_37),
            ml_c: 0,
            ml_asym: RNA_ML_ASYM_37,
            ml_strain: RNA_ML_STRAIN_37,
            ml_s2: None,
            term_au: units(RNA_TERM_AU_37),
            internal_au: tables.il_au,
            asym: tables.il_asym,
            gu: true,
            rna: Some(tables),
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

/// ΔG del bucle de horquilla cerrado por (i,j), en centésimas. ADN: la tabla de iniciación. ARN (NNDB 5.1): los bucles
/// de 3, 4 y 6 bases de la tabla especial (secuencia con el par de cierre) sustituyen todo el término; si no, iniciación,
/// mismatch terminal (n ≥ 4), bono UU/GA (−0.9) o GG (−0.8), cierre GU especial (−2.2) y todo-C (0.3·n + 1.6, o 1.5
/// con n = 3). Con n = 3 no hay mismatch terminal ni bonos. Fuera de la tabla especial también suma `end` (penalización
/// AU/GU del par que cierra: el ejemplo 1 de NNDB la incluye); en las especiales se asume absorbida en el valor tabulado.
fn hairpin_dg(p: &Params, s: &[u8], i: usize, j: usize) -> i32 {
    let n = j - i - 1;
    let (init, Some(t)) = (p.hairpin[n], p.rna) else {
        return p.hairpin[n];
    };
    const LETTERS: [char; 5] = ['A', 'C', 'G', 'U', 'N'];
    let list = match n {
        3 => &t.triloop,
        4 => &t.tetraloop,
        6 => &t.hexaloop,
        _ => &[][..],
    };
    if !list.is_empty() {
        let key: String = s[i..=j].iter().map(|&b| LETTERS[b as usize]).collect();
        if let Some(&(_, e)) = list.iter().find(|(k, _)| **k == *key) {
            return e;
        }
    }
    let all_c = s[i + 1..j].iter().all(|&b| b == 1);
    if n == 3 {
        return init + end(p, s, i, j) + if all_c { 150 } else { 0 };
    }
    let (x, y) = (s[i + 1], s[j - 1]);
    // Una base no ACGU (4) en el bucle no tiene mismatch tabulado: suma 0 (como en bucles internos sin tabla).
    let tmm = t.tmm[pair_type(s[i], s[j])];
    let mut e = init
        + end(p, s, i, j)
        + tmm
            .get(x as usize)
            .and_then(|r| r.get(y as usize))
            .copied()
            .unwrap_or(0);
    if matches!((x, y), (3, 3) | (2, 0)) {
        e -= 90; // UU o GA (5'→3' en la hebra de la horquilla); AG no
    } else if (x, y) == (2, 2) {
        e -= 80;
    }
    // shortcut: el cierre G·U especial mira solo dos G antes de i; NNDB no precisa más contexto.
    if i >= 2 && s[i - 2] == 2 && s[i - 1] == 2 && (s[i], s[j]) == (2, 3) {
        e -= 220;
    }
    if all_c {
        e += 30 * n as i32 + 160;
    }
    e
}

/// Penalización de extremo AU/GU de un par (i,j) en el exterior, un multibucle o un bulge > 1. 0 en ADN.
fn end(p: &Params, s: &[u8], i: usize, j: usize) -> i32 {
    if matches!(pair_type(s[i], s[j]), 0 | 3 | 4 | 5) {
        p.term_au
    } else {
        0
    }
}

/// Modelo «d2» de NNDB (ARN) para una rama (i,j) de un bucle exterior o multibucle: el par se lee con `j` arriba e `i`
/// abajo; con vecino 5′ (`i-1`, `left`) y 3′ (`j+1`, `right`) paga el mismatch terminal, con uno solo el dangle y con
/// ninguno nada. El par que cierra un multibucle, visto desde dentro, se pasa como (j,i): vecinos `j-1` e `i+1`.
/// Una base `N` cuenta como vecino ausente. 0 en ADN. No incluye la penalización AU/GU (`end`).
// El ADN sigue con este modelo d2 en el exterior; el ARN lo usa solo para el valor de un vecino (`mfe_rna` reparte las bases: d3).
fn branch_stack(p: &Params, s: &[u8], i: usize, j: usize, left: bool, right: bool) -> i32 {
    let Some(t) = p.rna else { return 0 };
    let nb = |ok: bool, k: usize| (ok && s[k] < 4).then(|| s[k] as usize);
    let pt = pair_type(s[j], s[i]);
    match (nb(left, i.wrapping_sub(1)), nb(right, j + 1)) {
        (Some(x5), Some(x3)) => t.tmm[pt][x3][x5],
        (Some(x5), None) => t.dangle5[pt][x5],
        (None, Some(x3)) => t.dangle3[pt][x3],
        (None, None) => 0,
    }
}

/// Término de rama de WM y del exterior: penalización AU/GU más `branch_stack` con los vecinos que existan en `s`.
fn branch_end(p: &Params, s: &[u8], i: usize, j: usize) -> i32 {
    end(p, s, i, j) + branch_stack(p, s, i, j, i > 0, j + 1 < s.len())
}

/// Cierre del multibucle (i,j) visto desde dentro: `end` más `branch_stack` del par invertido.
#[cfg(test)]
fn closing_end(p: &Params, s: &[u8], i: usize, j: usize) -> i32 {
    end(p, s, i, j) + branch_stack(p, s, j, i, true, true)
}

/// Apilamiento coaxial plano (NNDB 8.2) de dos hélices contiguas: los dos pares se leen como un apilamiento helicoidal,
/// `a` seguido de `b` (cada uno como (base en la hebra, su pareja)). `INF` en ADN. No incluye `end`.
fn coax_flush(p: &Params, s: &[u8], a: (usize, usize), b: (usize, usize)) -> i32 {
    if p.rna.is_none() {
        return INF;
    }
    p.stack[pair_type(s[a.0], s[a.1])][pair_type(s[b.0], s[b.1])]
}

/// Apilamiento coaxial mediado por mismatch (NNDB 8.3) de la rama (i,j) con sus vecinos `i-1` y `j+1`: mismatch terminal
/// (cadena continua) más -2.1 (cadena discontinua) y el bono -0.4 si `i-1`/`j+1` pueden formar un par Watson-Crick o -0.2
/// si GU. `INF` en ADN o si falta un vecino o es `N`.
fn coax_mm(p: &Params, s: &[u8], i: usize, j: usize) -> i32 {
    if p.rna.is_none() || i == 0 || j + 1 >= s.len() || s[i - 1] >= 4 || s[j + 1] >= 4 {
        return INF;
    }
    let (x, y) = (s[i - 1], s[j + 1]);
    let bonus = if complementary(x, y) {
        -40
    } else if pairs(p, x, y) {
        -20
    } else {
        0
    };
    branch_stack(p, s, i, j, true, true) - 210 + bonus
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

    /// Fila `i` completa: el elemento `x` es la celda `(i, i + x)`.
    #[inline]
    fn row(&self, i: usize) -> &[i32] {
        &self.data[self.off[i]..self.off[i] + self.n - i]
    }
}

/// `dst[x] = min(dst[x], src[x] + add)` saturando: lo que no es alcanzable (≥ INF/2) nunca baja de INF.
fn push_min(dst: &mut [i32], src: &[i32], add: i32) {
    if add >= INF / 2 {
        return;
    }
    for (d, &s) in dst.iter_mut().zip(src) {
        if s < INF / 2 && s + add < *d {
            *d = s + add;
        }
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
        (a, b) => match p.rna {
            Some(t) => rna_internal(p, t, s, (i, k, l, j), a, b),
            None => {
                p.internal[a + b]
                    + p.asym * a.abs_diff(b) as i32
                    + internal_end(p, s, i, j)
                    + internal_end(p, s, k, l)
            }
        },
    }
}

/// Valor de las tablas 1x1, 1x2/2x1 y 2x2, o `None` si el bucle tiene una base no ACGU. 2x1 (2 bases arriba) se lee
/// girando el bucle 180 grados: par (l,k) fuera, par (j,i) dentro, X/Y de la otra hebra.
fn rna_small(
    t: &RnaTables,
    s: &[u8],
    (i, k, l, j): (usize, usize, usize, usize),
    a: usize,
    b: usize,
) -> Option<i32> {
    let (p1, p2) = (pair_type(s[i], s[j]), pair_type(s[k], s[l]));
    let acgu = |x: u8| (x < 4).then_some(x as usize);
    match (a, b) {
        (1, 1) => (|| Some(t.int11[p1][p2][acgu(s[i + 1])?][acgu(s[j - 1])?]))(),
        (1, 2) => (|| {
            let blk = &t.int21[(p1 * 4 + acgu(s[l + 1])?) * 6 + p2];
            Some(blk[acgu(s[i + 1])?][acgu(s[j - 1])?])
        })(),
        (2, 1) => (|| {
            let (q1, q2) = (pair_type(s[l], s[k]), pair_type(s[j], s[i]));
            let blk = &t.int21[(q1 * 4 + acgu(s[i + 1])?) * 6 + q2];
            Some(blk[acgu(s[l + 1])?][acgu(s[k - 1])?])
        })(),
        (2, 2) => (|| {
            let (x1, x2) = (acgu(s[i + 1])?, acgu(s[j - 1])?);
            let (y1, y2) = (acgu(s[k - 1])?, acgu(s[l + 1])?);
            Some(t.int22[(p1 * 6 + p2) * 256 + (x1 * 4 + x2) * 16 + (y1 * 4 + y2)])
        })(),
        _ => None,
    }
}

/// Bucle interno de ARN (NNDB 7): 1x1, 1x2/2x1 y 2x2 salen de tabla, que ya incluye el cierre AU/GU (no se suma
/// `internal_end`). El resto: iniciación + asimetría + cierre AU/GU + mismatches (1x(n-1): 0; 2x3: tabla propia;
/// otros: tabla «other»). Una base no ACGU en el bucle no tiene entrada: cae en la fórmula con mismatch 0.
fn rna_internal(
    p: &Params,
    t: &RnaTables,
    s: &[u8],
    (i, k, l, j): (usize, usize, usize, usize),
    a: usize,
    b: usize,
) -> i32 {
    if a <= 2
        && b <= 2
        && let Some(e) = rna_small(t, s, (i, k, l, j), a, b)
    {
        return e;
    }
    let mm = if a == 1 || b == 1 {
        0
    } else {
        let (o, c) = (
            (s[i], s[j], s[i + 1], s[j - 1]),
            (s[l], s[k], s[l + 1], s[k - 1]),
        );
        if (a, b) == (2, 3) || (a, b) == (3, 2) {
            il_mm23(t, o) + il_mm23(t, c)
        } else {
            il_mm_other(t, o.2, o.3) + il_mm_other(t, c.2, c.3)
        }
    };
    p.internal[(a + b).max(4)]
        + p.asym * a.abs_diff(b) as i32
        + internal_end(p, s, i, j)
        + internal_end(p, s, k, l)
        + mm
}

/// Mismatch «otros»: `x` sigue al par en la hebra 5', `y` en la 3'. Una base no ACGU vale 0.
fn il_mm_other(t: &RnaTables, x: u8, y: u8) -> i32 {
    t.mm_other
        .get(x as usize)
        .and_then(|r| r.get(y as usize))
        .copied()
        .unwrap_or(0)
}

/// Mismatch de 2x3 para el par (`top`, `bot`) con `x` e `y` tras él (R = A/G, Y = C/U; G·U es R·Y y U·G es Y·R).
fn il_mm23(t: &RnaTables, (top, bot, x, y): (u8, u8, u8, u8)) -> i32 {
    let class = |b: u8| usize::from(b == 1 || b == 3);
    t.mm23[class(top) * 2 + class(bot)]
        .get(x as usize)
        .and_then(|r| r.get(y as usize))
        .copied()
        .unwrap_or(0)
}

/// Mejor bucle de horquilla o interior (stack, bulge, interno) cerrado por (i,j); `INF` si ninguno cabe.
#[inline]
fn inner_dg(p: &Params, s: &[u8], v: &Tri, i: usize, j: usize) -> i32 {
    let mut best = hairpin_dg(p, s, i, j);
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
    best
}

/// El primer par interior (k,l) cuyo bucle suma `target` con V(k,l), en el mismo orden que `inner_dg`.
fn inner_find(
    p: &Params,
    s: &[u8],
    v: &Tri,
    i: usize,
    j: usize,
    target: i32,
) -> Option<(usize, usize)> {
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
            if inner < INF && inner + interior(p, s, i, k, l, j) == target {
                return Some((k, l));
            }
        }
    }
    None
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
    if p.rna.is_some() {
        return mfe_rna(s, p, forbid, cancel, progress);
    }
    let can_pair =
        |i: usize, j: usize| j - i > MIN_HAIRPIN && pairs(p, s[i], s[j]) && !forbid.forbidden(i, j);
    let mut v = Tri::new(n);
    let mut wm = Tri::new(n);
    // Solo ADN (el ARN va por `mfe_rna`).
    let mut ml = p.ml_s2.map(|s2| {
        let four_free = s2.four_free;
        MlTables {
            split: Tri::new(n),
            tight: Branches::new(n, INF, 4, true),
            four: Branches::new(n, four_free, 3, false),
        }
    });
    let mut row: Vec<usize> = Vec::new();
    let mut cand = vec![INF; n];

    for i in (0..n).rev() {
        row.clear();
        cand.fill(INF);
        if cancel.load(Ordering::Relaxed) {
            return None;
        }
        progress.store(((n - i) * 100 / n) as u32, Ordering::Relaxed);

        for j in i + 1..n {
            let mut best = INF;
            if can_pair(i, j) {
                best = inner_dg(p, s, &v, i, j);
                if let (Some(s2), Some(ml)) = (&p.ml_s2, &ml) {
                    for t in ml_terms(p, s2, ml, &wm, i, j) {
                        best = best.min(t);
                    }
                }
            }
            v.set(i, j, best);

            let mut w = wm
                .get(i + 1, j)
                .min(wm.get(i, j - 1))
                .saturating_add(p.ml_c);
            if best < INF {
                w = w.min(best + p.ml_b + branch_end(p, s, i, j));
            }
            // Partición: `cand[j]` acumula min_u WM(i,u-1) + WM(u,j), empujado al fijar cada WM(i,·).
            let split = cand[j];
            w = w.min(split);
            let w = if w < INF / 2 { w } else { INF };
            wm.set(i, j, w);
            if j + 1 < n {
                push_min(&mut cand[j + 1..], wm.row(j + 1), w);
            }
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
                w[j] = w[j].min(w[i] + e + branch_end(p, s, i, j - 1));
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
                v.get(i, j - 1) < INF && w[i] + v.get(i, j - 1) + branch_end(p, s, i, j - 1) == w[j]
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
                if target == hairpin_dg(p, s, i, j) {
                    continue;
                }
                let found = if let Some((k, l)) = inner_find(p, s, &v, i, j, target) {
                    stack.push(Task::V(k, l));
                    true
                } else {
                    false
                };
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
                if v.get(i, j) < INF && v.get(i, j) + p.ml_b + branch_end(p, s, i, j) == target {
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

/// Suma que conserva `INF` (lo inalcanzable nunca baja de `INF`).
fn plus(a: i32, b: i32) -> i32 {
    if a >= INF / 2 || b >= INF / 2 {
        INF
    } else {
        a + b
    }
}

/// Penalización AU/GU de un par por (base 5′, base 3′); 0 en ADN y con una base no ACGU. Misma `end`, tabulada.
fn end_table(p: &Params) -> [[i32; 5]; 5] {
    let mut t = [[0; 5]; 5];
    for a in 0..4u8 {
        for b in 0..4u8 {
            if pairs(p, a, b) {
                t[a as usize][b as usize] = end(p, &[a, b], 0, 1);
            }
        }
    }
    t
}

/// Cómo una rama (i,j) de un bucle usa sus vecinos con el modelo d3 exacto de ARN: la región [i,j] es de la rama, así que
/// cada base se paga una sola vez. Orden: nada, 5′ (base `i`, par (i+1,j)), 3′ (base `j`, par (i,j-1)) y ambos. Incluye
/// `end` del par, no `ml_b`.
fn stem_opts(p: &Params, s: &[u8], endt: &[[i32; 5]; 5], v: &Tri, i: usize, j: usize) -> [i32; 4] {
    let mut out = [INF; 4];
    for (o, (da, db)) in [(0, 0), (1, 0), (0, 1), (1, 1)].into_iter().enumerate() {
        let Some(b) = j.checked_sub(db) else { continue };
        let a = i + da;
        let e = v.get(a, b);
        if e < INF / 2 {
            out[o] =
                e + endt[s[a] as usize][s[b] as usize] + branch_stack(p, s, a, b, da == 1, db == 1);
        }
    }
    out
}

/// Par (a,b) que usa la opción `o` de `stem_opts` para la región (i,j).
fn stem_pair(o: usize, i: usize, j: usize) -> (usize, usize) {
    [(i, j), (i + 1, j), (i, j - 1), (i + 1, j - 1)][o]
}

/// Tablas del ARN: V, WM (≥ 1 rama), WM2 (≥ 2 ramas; un par coaxial cuenta como 2), X (par coaxial exacto en [i,j]) y
/// M (rama con mismatch coaxial: V + end + `coax_mm`).
struct RnaDp {
    v: Tri,
    wm: Tri,
    wm2: Tri,
    x: Tri,
    m: Tri,
}

/// Acumuladores de la fila `a` para el apilamiento coaxial del par de cierre (solo dos filas vivas). `fb[x][b]`: primera
/// rama (a,k) con `s[k] = x` más el resto WM(k+1,b); `rb[x][b]`: WM(a,k-1) más la última rama (k,b) con `s[k] = x` (su
/// `end` se suma al leer); `fm`: primera rama con mismatch M(a,k) más WM(k+2,b); `rm`: WM(a,k-2) más la última rama con
/// mismatch M(k,b). Todos incluyen `ml_b` de la rama; `fb` incluye su `end`.
struct CoaxRows {
    fb: [Vec<i32>; 4],
    rb: [Vec<i32>; 4],
    fm: Vec<i32>,
    rm: Vec<i32>,
}

impl CoaxRows {
    fn new(n: usize) -> Self {
        Self {
            fb: std::array::from_fn(|_| vec![INF; n]),
            rb: std::array::from_fn(|_| vec![INF; n]),
            fm: vec![INF; n],
            rm: vec![INF; n],
        }
    }

    fn clear(&mut self) {
        for r in self.fb.iter_mut().chain(self.rb.iter_mut()) {
            r.fill(INF);
        }
        self.fm.fill(INF);
        self.rm.fill(INF);
    }

    /// Rellena la fila `a` cuando V(a,·) y WM(a,·) ya están (y todas las filas posteriores).
    fn fill(&mut self, p: &Params, s: &[u8], endt: &[[i32; 5]; 5], t: &RnaDp, a: usize) {
        let n = s.len();
        for k in a + 1..n {
            let (vak, mak) = (t.v.get(a, k), t.m.get(a, k));
            if vak < INF / 2 && k + 1 < n {
                let add = vak + endt[s[a] as usize][s[k] as usize] + p.ml_b;
                push_min(&mut self.fb[s[k] as usize][k + 1..], t.wm.row(k + 1), add);
                if mak < INF / 2 && k + 2 < n {
                    push_min(&mut self.fm[k + 2..], t.wm.row(k + 2), mak + p.ml_b);
                }
            }
            if s[k] < 4 {
                let l = t.wm.get(a, k - 1);
                if l < INF / 2 {
                    push_min(&mut self.rb[s[k] as usize][k..], t.v.row(k), l + p.ml_b);
                }
                if k >= a + 2 {
                    let l = t.wm.get(a, k - 2);
                    if l < INF / 2 {
                        push_min(&mut self.rm[k..], t.m.row(k), l + p.ml_b);
                    }
                }
            }
        }
    }
}

/// Cierre de multibucle de ARN de V(i,j), con la rama de cierre pagando `ml_a + ml_b + end`. Sin coaxial: WM2 del
/// interior con el cierre usando 0, 1 o 2 vecinos (`branch_stack` del par invertido). Con coaxial (6 formas): plano del
/// cierre con la primera (1) o la última (2) rama; mismatch del cierre con la primera (3) o la última (4); mismatch de la
/// primera (5) o la última (6) rama con el cierre. `r1` = fila i+1 y `r2` = fila i+2 de los acumuladores.
fn ml_closing(
    p: &Params,
    s: &[u8],
    endt: &[[i32; 5]; 5],
    t: &RnaDp,
    (r1, r2): (&CoaxRows, &CoaxRows),
    i: usize,
    j: usize,
) -> i32 {
    let bs = |l: bool, r: bool| branch_stack(p, s, j, i, l, r);
    let mut best = t
        .wm2
        .get(i + 1, j - 1)
        .min(plus(t.wm2.get(i + 2, j - 1), bs(false, true)))
        .min(plus(t.wm2.get(i + 1, j - 2), bs(true, false)))
        .min(plus(t.wm2.get(i + 2, j - 2), bs(true, true)));
    let (pij, pji) = (pair_type(s[i], s[j]), pair_type(s[j], s[i]));
    let mmc = coax_mm(p, s, j, i);
    for xb in 0..4u8 {
        let x = xb as usize;
        best = best
            .min(plus(r1.fb[x][j - 1], p.stack[pij][pair_type(s[i + 1], xb)]))
            .min(plus(
                plus(r1.rb[x][j - 1], endt[x][s[j - 1] as usize]),
                p.stack[pair_type(s[j - 1], xb)][pji],
            ));
        if mmc < INF {
            best = best
                .min(plus(r2.fb[x][j - 2], mmc))
                .min(plus(plus(r2.rb[x][j - 2], endt[x][s[j - 2] as usize]), mmc));
        }
    }
    best = best.min(r2.fm[j - 1]).min(r1.rm[j - 2]);
    plus(best, p.ml_a + p.ml_b + endt[s[i] as usize][s[j] as usize])
}

enum RTask {
    V(usize, usize),
    Wm(usize, usize),
    Wm2(usize, usize),
    Coax(usize, usize),
}

/// Reconstruye el cierre de multibucle de V(i,j) = `target`: busca la forma de `ml_closing` que lo suma y, para las
/// coaxiales, la rama `k` que la cumple, con las mismas energías.
fn ml_closing_trace(
    p: &Params,
    s: &[u8],
    endt: &[[i32; 5]; 5],
    t: &RnaDp,
    (i, j): (usize, usize),
    target: i32,
) -> Vec<RTask> {
    let rest = target - (p.ml_a + p.ml_b + endt[s[i] as usize][s[j] as usize]);
    let bs = |l: bool, r: bool| branch_stack(p, s, j, i, l, r);
    for (e, (a, b)) in [
        (t.wm2.get(i + 1, j - 1), (i + 1, j - 1)),
        (
            plus(t.wm2.get(i + 2, j - 1), bs(false, true)),
            (i + 2, j - 1),
        ),
        (
            plus(t.wm2.get(i + 1, j - 2), bs(true, false)),
            (i + 1, j - 2),
        ),
        (
            plus(t.wm2.get(i + 2, j - 2), bs(true, true)),
            (i + 2, j - 2),
        ),
    ] {
        if e < INF / 2 && e == rest {
            return vec![RTask::Wm2(a, b)];
        }
    }
    let (pij, pji) = (pair_type(s[i], s[j]), pair_type(s[j], s[i]));
    let mmc = coax_mm(p, s, j, i);
    let ev = |a: usize, b: usize| endt[s[a] as usize][s[b] as usize];
    let hit = |e: i32| e < INF / 2 && e == rest;
    for k in i + 2..j - 1 {
        let flush = p.stack[pij][pair_type(s[i + 1], s[k])];
        let e = plus(
            plus(t.v.get(i + 1, k), t.wm.get(k + 1, j - 1)),
            ev(i + 1, k) + p.ml_b + flush,
        );
        if hit(e) {
            return vec![RTask::V(i + 1, k), RTask::Wm(k + 1, j - 1)];
        }
    }
    for k in i + 2..j - 1 {
        let flush = p.stack[pair_type(s[j - 1], s[k])][pji];
        let e = plus(
            plus(t.wm.get(i + 1, k - 1), t.v.get(k, j - 1)),
            p.ml_b + ev(k, j - 1) + flush,
        );
        if hit(e) {
            return vec![RTask::Wm(i + 1, k - 1), RTask::V(k, j - 1)];
        }
    }
    if mmc < INF {
        for k in i + 3..j - 2 {
            let e = plus(
                plus(t.v.get(i + 2, k), t.wm.get(k + 1, j - 2)),
                ev(i + 2, k) + p.ml_b + mmc,
            );
            if hit(e) {
                return vec![RTask::V(i + 2, k), RTask::Wm(k + 1, j - 2)];
            }
        }
        for k in i + 3..j - 1 {
            let e = plus(
                plus(t.wm.get(i + 2, k - 1), t.v.get(k, j - 2)),
                p.ml_b + ev(k, j - 2) + mmc,
            );
            if hit(e) {
                return vec![RTask::Wm(i + 2, k - 1), RTask::V(k, j - 2)];
            }
        }
    }
    for k in i + 3..j {
        let e = plus(plus(t.m.get(i + 2, k), t.wm.get(k + 2, j - 1)), p.ml_b);
        if hit(e) {
            return vec![RTask::V(i + 2, k), RTask::Wm(k + 2, j - 1)];
        }
    }
    for k in i + 3..j {
        let e = plus(plus(t.wm.get(i + 1, k - 2), t.m.get(k, j - 2)), p.ml_b);
        if hit(e) {
            return vec![RTask::Wm(i + 1, k - 2), RTask::V(k, j - 2)];
        }
    }
    panic!("traceback multibucle ARN")
}

/// MFE de ARN con el modelo completo de bucles múltiples y exterior de NNDB salvo asimetría y strain: d3 exacto (cada base
/// una vez), apilamiento coaxial plano y con mismatch entre ramas hermanas y con el par de cierre. `None` = cancelado.
// shortcut: el coaxial solo une hélices contiguas o con una base entre ambas (regla de NNDB); la asimetría y el strain
// y el motivo GU especial quedan fuera; la asimetría y el strain se suman después (`multiloop_extra`), no dentro del DP.
fn mfe_rna(
    s: &[u8],
    p: &Params,
    forbid: &PairMask,
    cancel: &AtomicBool,
    progress: &AtomicU32,
) -> Option<Folded> {
    let n = s.len();
    let can_pair =
        |i: usize, j: usize| j - i > MIN_HAIRPIN && pairs(p, s[i], s[j]) && !forbid.forbidden(i, j);
    let endt = end_table(p);
    let mut t = RnaDp {
        v: Tri::new(n),
        wm: Tri::new(n),
        wm2: Tri::new(n),
        x: Tri::new(n),
        m: Tri::new(n),
    };
    let (mut r1, mut r2) = (CoaxRows::new(n), CoaxRows::new(n));
    let (mut row, mut prev_row): (Vec<usize>, Vec<usize>) = (Vec::new(), Vec::new());
    let mut cand = vec![INF; n];
    let mut xc = vec![INF; n];
    let c = p.ml_c;

    for i in (0..n).rev() {
        cand.fill(INF);
        xc.fill(INF);
        if cancel.load(Ordering::Relaxed) {
            return None;
        }
        progress.store(((n - i) * 100 / n) as u32, Ordering::Relaxed);
        // X, segunda forma: rama con mismatch (i+1,k) y hermana (k+2,j).
        for &k in &prev_row {
            let (m0, r) = (t.m.get(i + 1, k), k + 2);
            if m0 < INF / 2 && r < n {
                for (d, &vv) in t.v.row(r).iter().enumerate() {
                    if vv < INF / 2 {
                        let j = r + d;
                        xc[j] = xc[j].min(m0 + vv + endt[s[r] as usize][s[j] as usize]);
                    }
                }
            }
        }

        for j in i + 1..n {
            let mut best = INF;
            if can_pair(i, j) {
                best = inner_dg(p, s, &t.v, i, j);
                let ml = ml_closing(p, s, &endt, &t, (&r1, &r2), i, j);
                best = best.min(ml);
            }
            t.v.set(i, j, best);
            if best < INF {
                row.push(j);
                let ve = best + endt[s[i] as usize][s[j] as usize];
                let mm = coax_mm(p, s, i, j);
                if mm < INF {
                    t.m.set(i, j, ve + mm);
                }
                if j + 1 < n {
                    // X, primera forma (plana): V(i,j) y V(j+1,k) con el plano de (j,i) a (j+1,k).
                    let r = j + 1;
                    if s[r] < 4 {
                        let pa = pair_type(s[j], s[i]);
                        let tb: [i32; 4] = std::array::from_fn(|b| {
                            endt[s[r] as usize][b] + p.stack[pa][pair_type(s[r], b as u8)]
                        });
                        for (d, &vv) in t.v.row(r).iter().enumerate() {
                            if vv < INF / 2 {
                                let k = r + d;
                                xc[k] = xc[k].min(ve + vv + tb[s[k] as usize]);
                            }
                        }
                    }
                    // X, tercera forma: V(i,j), una base y la rama con mismatch (j+2,k).
                    if j + 2 < n {
                        push_min(&mut xc[j + 3..], t.m.row(j + 2), ve);
                    }
                }
            }
            let xv = if xc[j] < INF / 2 { xc[j] } else { INF };
            t.x.set(i, j, xv);

            let mut w2 = t
                .wm2
                .get(i + 1, j)
                .min(t.wm2.get(i, j - 1))
                .saturating_add(c)
                .min(cand[j]);
            if xv < INF {
                w2 = w2.min(xv + 2 * p.ml_b);
            }
            let w2 = if w2 < INF / 2 { w2 } else { INF };
            t.wm2.set(i, j, w2);

            let mut w =
                t.wm.get(i + 1, j)
                    .min(t.wm.get(i, j - 1))
                    .saturating_add(c)
                    .min(w2);
            let st = stem_opts(p, s, &endt, &t.v, i, j)
                .into_iter()
                .min()
                .unwrap_or(INF);
            if st < INF / 2 {
                w = w.min(st + p.ml_b);
            }
            let w = if w < INF / 2 { w } else { INF };
            t.wm.set(i, j, w);
            if j + 1 < n {
                push_min(&mut cand[j + 1..], t.wm.row(j + 1), w);
            }
        }
        std::mem::swap(&mut r1, &mut r2);
        r1.clear();
        r1.fill(p, s, &endt, &t, i);
        std::mem::swap(&mut row, &mut prev_row);
        row.clear();
    }

    // Exterior: w[j] = mejor energía del prefijo de longitud j; la última región es una rama o un par coaxial.
    let region = |i: usize, j: usize| {
        let st = stem_opts(p, s, &endt, &t.v, i, j)
            .into_iter()
            .min()
            .unwrap_or(INF);
        st.min(t.x.get(i, j))
    };
    let mut w = vec![0i32; n + 1];
    for j in 1..=n {
        w[j] = w[j - 1];
        for i in 0..j {
            let e = region(i, j - 1);
            if e < INF / 2 {
                w[j] = w[j].min(w[i] + e);
            }
        }
    }

    // Traceback.
    let mut pairs = Vec::new();
    let mut stack = Vec::new();
    let stem_task = |i: usize, j: usize, target: i32| {
        let o = stem_opts(p, s, &endt, &t.v, i, j)
            .iter()
            .position(|&e| e < INF / 2 && e == target)?;
        let (a, b) = stem_pair(o, i, j);
        Some(RTask::V(a, b))
    };
    let mut j = n;
    while j > 0 {
        if w[j] == w[j - 1] {
            j -= 1;
            continue;
        }
        let i = (0..j)
            .find(|&i| {
                let (st, x) = (
                    stem_opts(p, s, &endt, &t.v, i, j - 1)
                        .into_iter()
                        .min()
                        .unwrap_or(INF),
                    t.x.get(i, j - 1),
                );
                (st < INF / 2 && w[i] + st == w[j]) || (x < INF / 2 && w[i] + x == w[j])
            })
            .expect("traceback exterior");
        let rem = w[j] - w[i];
        stack.push(stem_task(i, j - 1, rem).unwrap_or(RTask::Coax(i, j - 1)));
        j = i;
    }
    while let Some(task) = stack.pop() {
        match task {
            RTask::V(i, j) => {
                pairs.push((i, j));
                let target = t.v.get(i, j);
                if target == hairpin_dg(p, s, i, j) {
                    continue;
                }
                if let Some((k, l)) = inner_find(p, s, &t.v, i, j, target) {
                    stack.push(RTask::V(k, l));
                } else {
                    stack.extend(ml_closing_trace(p, s, &endt, &t, (i, j), target));
                }
            }
            RTask::Wm(i, j) => {
                let target = t.wm.get(i, j);
                if let Some(task) = stem_task(i, j, target - p.ml_b) {
                    stack.push(task);
                } else if t.wm.get(i + 1, j) < INF / 2 && t.wm.get(i + 1, j) + c == target {
                    stack.push(RTask::Wm(i + 1, j));
                } else if t.wm.get(i, j - 1) < INF / 2 && t.wm.get(i, j - 1) + c == target {
                    stack.push(RTask::Wm(i, j - 1));
                } else {
                    stack.push(RTask::Wm2(i, j));
                }
            }
            RTask::Wm2(i, j) => {
                let target = t.wm2.get(i, j);
                if t.wm2.get(i + 1, j) < INF / 2 && t.wm2.get(i + 1, j) + c == target {
                    stack.push(RTask::Wm2(i + 1, j));
                } else if t.wm2.get(i, j - 1) < INF / 2 && t.wm2.get(i, j - 1) + c == target {
                    stack.push(RTask::Wm2(i, j - 1));
                } else if t.x.get(i, j) < INF / 2 && t.x.get(i, j) + 2 * p.ml_b == target {
                    stack.push(RTask::Coax(i, j));
                } else {
                    let u = (i + 1..=j)
                        .find(|&u| {
                            let (a, b) = (t.wm.get(i, u - 1), t.wm.get(u, j));
                            a < INF / 2 && b < INF / 2 && a + b == target
                        })
                        .expect("traceback WM2");
                    stack.push(RTask::Wm(i, u - 1));
                    stack.push(RTask::Wm(u, j));
                }
            }
            RTask::Coax(i, j) => {
                let target = t.x.get(i, j);
                let ev = |a: usize, b: usize| endt[s[a] as usize][s[b] as usize];
                let mut found = None;
                for k in i + 1..j {
                    let (v1, m2, v3) = (t.v.get(i, k), t.m.get(i + 1, k), t.v.get(i, k));
                    if v1 < INF / 2 {
                        let r = t.v.get(k + 1, j);
                        let e = plus(
                            plus(v1, r),
                            ev(i, k) + ev(k + 1, j) + coax_flush(p, s, (k, i), (k + 1, j)),
                        );
                        if e < INF / 2 && e == target {
                            found = Some([(i, k), (k + 1, j)]);
                            break;
                        }
                    }
                    if m2 < INF / 2 {
                        let e = plus(plus(m2, t.v.get(k + 2, j)), ev(k + 2, j));
                        if e < INF / 2 && e == target {
                            found = Some([(i + 1, k), (k + 2, j)]);
                            break;
                        }
                    }
                    if v3 < INF / 2 {
                        let e = plus(plus(v3, t.m.get(k + 2, j - 1)), ev(i, k));
                        if e < INF / 2 && e == target {
                            found = Some([(i, k), (k + 2, j - 1)]);
                            break;
                        }
                    }
                }
                let [a, b] = found.expect("traceback coaxial");
                stack.push(RTask::V(a.0, a.1));
                stack.push(RTask::V(b.0, b.1));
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

/// Asimetría y strain de NNDB de todos los multibucles (0,01 kcal/mol), solo ARN (ADN: 0). Con las hélices del bucle en
/// orden (la de cierre y las ramas) y `g[m]` las bases libres entre cada una y la siguiente (cíclico), la asimetría de una
/// hélice es |g anterior - g siguiente|; la media es la suma entre el número de hélices, limitada a 2,0. El strain
/// se paga en bucles de 3 hélices con menos de 2 bases libres en total. Se aplica tras el DP (`shortcut:` en `RNA_ML_ASYM_37`).
fn multiloop_extra(p: &Params, pairs: &[(usize, usize)]) -> i32 {
    if p.ml_asym == 0 && p.ml_strain == 0 {
        return 0;
    }
    let mut sorted = pairs.to_vec();
    sorted.sort_unstable();
    // hijos directos de cada par (índice en `sorted`), en orden de posición
    let mut kids: Vec<Vec<usize>> = vec![Vec::new(); sorted.len()];
    let mut open: Vec<usize> = Vec::new();
    for (k, &(i, _)) in sorted.iter().enumerate() {
        while open.last().is_some_and(|&o| sorted[o].1 < i) {
            open.pop();
        }
        if let Some(&o) = open.last() {
            kids[o].push(k);
        }
        open.push(k);
    }
    let mut extra = 0;
    for (k, ch) in kids.iter().enumerate().filter(|(_, c)| c.len() >= 2) {
        let (i, j) = sorted[k];
        let mut gaps = vec![sorted[ch[0]].0 - i - 1];
        gaps.extend(ch.windows(2).map(|w| sorted[w[1]].0 - sorted[w[0]].1 - 1));
        gaps.push(j - sorted[*ch.last().expect("hijos")].1 - 1);
        let h = ch.len() + 1;
        // gaps[0] separa el cierre de la 1.ª rama y gaps[h-1] la última rama del cierre
        let sum: usize = (0..h)
            .map(|m| gaps[(m + h - 1) % h].abs_diff(gaps[m]))
            .sum();
        let avg = (sum as f64 / h as f64).min(2.0);
        extra += (p.ml_asym as f64 * avg).round() as i32;
        if h == 3 && gaps.iter().sum::<usize>() < 2 {
            extra += p.ml_strain;
        }
    }
    extra
}

/// Repunta con `multiloop_extra` y devuelve el ΔG nuevo.
fn rescored(p: &Params, f: &mut Folded) {
    f.dg = ((f.dg * 100.0).round() as i32 + multiloop_extra(p, &f.pairs)) as f64 / 100.0;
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

/// MFE sin cada hélice, una por hilo (`available_parallelism`), devueltas en el orden de las hélices. Solo la primera MFE
/// publica el progreso.
fn alternatives(
    s: &[u8],
    p: &Params,
    helices: &[Vec<(usize, usize)>],
    cancel: &AtomicBool,
) -> Result<Vec<Folded>, FoldError> {
    let one = |helix: &Vec<(usize, usize)>| {
        let mut m = PairMask::new(s.len());
        for &(i, j) in helix {
            m.forbid(i, j);
        }
        mfe(s, p, &m, cancel, &AtomicU32::new(0))
    };
    let workers = std::thread::available_parallelism().map_or(1, |n| n.get());
    let results: Vec<Option<Folded>> = if helices.len() < 2 || workers < 2 {
        helices.iter().map(one).collect()
    } else {
        let next = std::sync::atomic::AtomicUsize::new(0);
        let slots: Vec<std::sync::Mutex<Option<Folded>>> = helices
            .iter()
            .map(|_| std::sync::Mutex::new(None))
            .collect();
        std::thread::scope(|sc| {
            for _ in 0..workers.min(helices.len()) {
                sc.spawn(|| {
                    loop {
                        let k = next.fetch_add(1, Ordering::Relaxed);
                        let Some(h) = helices.get(k) else { break };
                        *slots[k].lock().expect("slot") = one(h);
                    }
                });
            }
        });
        slots
            .into_iter()
            .map(|m| m.into_inner().expect("slot"))
            .collect()
    };
    results
        .into_iter()
        .map(|r| r.ok_or(FoldError::Cancelled))
        .collect()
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
    let mut best =
        mfe(&s, &p, &PairMask::new(s.len()), cancel, progress).ok_or(FoldError::Cancelled)?;
    rescored(&p, &mut best);
    let mut all = vec![best.clone()];

    if s.len() <= alt_limit {
        // shortcut: alternatives by excluding one helix of the MFE at a time, not a full suboptimal set.
        let alts = alternatives(&s, &p, &helices(&best.pairs), cancel)?;
        for mut alt in alts {
            rescored(&p, &mut alt);
            if !alt.pairs.is_empty() && !all.iter().any(|f| f.pairs == alt.pairs) {
                all.push(alt);
            }
        }
        // estable: con empate gana la MFE del DP; repuntuar puede cambiar cuál es la menor
        all.sort_by(|a, b| a.dg.total_cmp(&b.dg));
        let limit = all[0].dg + DELTA_WINDOW + 1e-9;
        all.retain(|f| f.dg <= limit);
        all.truncate(MAX_STRUCTURES);
    }
    Ok(drop_positive(all))
}

/// Tras repuntuar, una estructura por encima de 0 pierde frente a la cadena abierta; si no queda ninguna, devuelve esta.
fn drop_positive(mut all: Vec<Folded>) -> Vec<Folded> {
    all.retain(|f| f.dg <= 0.0);
    if all.is_empty() {
        all.push(Folded {
            dg: 0.0,
            pairs: Vec::new(),
        });
    }
    all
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
        eval_loops_mode(p, s, pairs, ml, mls, (true, true))
    }

    /// Como `eval_loops`; en ARN `coax` = (plano, mismatch) permite cada tipo de apilamiento coaxial en el oráculo.
    fn eval_loops_mode(
        p: &Params,
        s: &[u8],
        pairs: &[(usize, usize)],
        ml: &impl Fn(usize, usize) -> i32,
        mls: &mut Vec<usize>,
        coax: (bool, bool),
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
            coax: (bool, bool),
            i: usize,
            j: usize,
        ) -> i32 {
            let ch = children(i + 1, j);
            let mut e = match ch.as_slice() {
                [] => hairpin_dg(p, s, i, j),
                &[(k, l)] => interior(p, s, i, k, l, j),
                _ => {
                    let h = ch.len() + 1;
                    let u = j - i - 1 - ch.iter().map(|&(k, l)| l - k + 1).sum::<usize>();
                    mls.push(h);
                    if p.rna.is_some() {
                        let stems: Vec<_> =
                            std::iter::once((j, i)).chain(ch.iter().copied()).collect();
                        ml(h, u)
                            + end(p, s, i, j)
                            + ch.iter().map(|&(k, l)| end(p, s, k, l)).sum::<i32>()
                            + best_stacking_mode(p, s, &stems, true, coax)
                    } else {
                        ml(h, u)
                            + closing_end(p, s, i, j)
                            + ch.iter().map(|&(k, l)| branch_end(p, s, k, l)).sum::<i32>()
                    }
                }
            };
            for &(k, l) in &ch {
                e += pair_dg(p, s, ml, children, mls, coax, k, l);
            }
            e
        }
        let top = children(0, s.len());
        let ends: i32 = if p.rna.is_some() {
            top.iter().map(|&(i, j)| end(p, s, i, j)).sum::<i32>()
                + best_stacking_mode(p, s, &top, false, coax)
        } else {
            top.iter().map(|&(i, j)| branch_end(p, s, i, j)).sum()
        };
        ends + top
            .iter()
            .map(|&(i, j)| pair_dg(p, s, ml, &children, mls, coax, i, j))
            .sum::<i32>()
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

    /// Ejemplos de NNDB 7.3 (la parte del bucle; el total suma stacks y la iniciación bimolecular de 4.09).
    #[test]
    fn nndb_internal_loop_2x2_example_matches() {
        // 5' CA GA CG / 3' GU AG GC: bucle 2x2 entre A·U y C·G = -1.1.
        assert_eq!(
            interior(&Params::rna(), &encode("CAGACGCGGAUG"), 1, 4, 7, 10),
            -110
        );
    }

    #[test]
    fn nndb_internal_loop_1x5_example_matches() {
        // 2.0 (n = 6) + 0.6·4 + mismatches 0 + 0.7 (cierre A·U) = 5.1; la web redondea el total a +4.7.
        assert_eq!(
            interior(&Params::rna(), &encode("CAGCGCGGAAAGUG"), 1, 3, 6, 12),
            510
        );
    }

    #[test]
    fn nndb_internal_loop_2x3_example_matches() {
        // 2.0 + 0.6 + GG (-0.8) + RY/GA (-1.2) + 0.7 = 1.3; el total de la web (+0.9) con los stacks.
        assert_eq!(
            interior(&Params::rna(), &encode("CAGACGCGGAGUG"), 1, 4, 7, 11),
            130
        );
    }

    #[test]
    fn int11_and_int22_do_not_add_the_au_closure_twice() {
        let p = Params::rna();
        let t = rna_tables();
        // 1x1 con A·U fuera y G·C dentro: el valor de la tabla, sin +0.7.
        let s = encode("AGGCUU");
        assert_eq!(internal_end(&p, &s, 0, 5), 70);
        assert_eq!(interior(&p, &s, 0, 2, 3, 5), t.int11[0][2][2][3]); // fuera AU, dentro GC, X = G, Y = U
        // 2x2 del ejemplo: cierre A·U, valor de tabla exacto.
        let s = encode("CAGACGCGGAUG");
        assert_eq!(internal_end(&p, &s, 1, 10), 70);
        assert_eq!(interior(&p, &s, 1, 4, 7, 10), -110);
    }

    #[test]
    fn int21_orientation_is_the_same_from_both_strands() {
        let p = Params::rna();
        // Celdas de la tabla int21 AU/AU con extra A: X = G da 2.6, X = U con Y = U da 3.0 y con Y = A da 3.7.
        for (seq, want) in [("AGAUAAU", 260), ("AUAUAUU", 300), ("AUAUAAU", 370)] {
            let s = encode(seq);
            assert_eq!(interior(&p, &s, 0, 2, 3, 6), want, "{seq}");
            // Mismo bucle visto desde la otra hebra: 2x1 con el par (l,k) fuera y (j,i) dentro.
            let rot: Vec<u8> = s[3..=6].iter().chain(&s[0..=2]).copied().collect();
            assert_eq!(interior(&p, &rot, 0, 3, 4, 6), want, "{seq} girado");
        }
    }

    /// Girar el bucle 180 grados no cambia su energía: fija que `int22` se lee con X1X2 = columna izquierda.
    #[test]
    fn int22_is_symmetric_under_rotation() {
        let t = rna_tables();
        let flip = |p: usize| [3, 2, 1, 0, 5, 4][p];
        for (p1, p2, x, y) in (0..6).flat_map(|a| {
            (0..6).flat_map(move |b| (0..16).flat_map(move |x| (0..16).map(move |y| (a, b, x, y))))
        }) {
            let (x1, x2, y1, y2) = (x / 4, x % 4, y / 4, y % 4);
            let a = t.int22[(p1 * 6 + p2) * 256 + x * 16 + y];
            let b = t.int22[(flip(p2) * 6 + flip(p1)) * 256 + (y2 * 4 + y1) * 16 + (x2 * 4 + x1)];
            assert_eq!(a, b, "{p1} {p2} {x} {y}");
        }
    }

    #[test]
    fn int11_is_symmetric_under_rotation() {
        let t = rna_tables();
        let flip = |p: usize| [3, 2, 1, 0, 5, 4][p];
        for (p1, p2, x, y) in (0..6).flat_map(|a| {
            (0..6).flat_map(move |b| (0..4).flat_map(move |x| (0..4).map(move |y| (a, b, x, y))))
        }) {
            assert_eq!(
                t.int11[p1][p2][x][y],
                t.int11[flip(p2)][flip(p1)][y][x],
                "{p1} {p2} {x} {y}"
            );
        }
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
        assert_eq!(f.dg, -5.40); // antes -4.30: + mismatch terminal G·C/AA (-1.10)
        assert_eq!(f.pairs, vec![(0, 11), (1, 10), (2, 9), (3, 8)]);
    }

    /// ΔG total de una estructura de ARN con la función de energía (sin pasar por el DP).
    fn rna_total(seq: &str, pairs: &[(usize, usize)]) -> f64 {
        eval_dg(&Params::rna(), &encode(seq), pairs, |_, _| 0) as f64 / 100.0
    }

    #[test]
    fn nndb_hairpin_example_1_matches_the_published_dg() {
        let seq = "CACAAAAAAAUGUG";
        let pairs = [(0, 13), (1, 12), (2, 11), (3, 10)];
        // La web suma con 2 decimales (-1.41); el fichero de stacks trae 1 decimal (-2.1, -2.2, -2.1): -1.35, dentro de ±0.05.
        assert!((rna_total(seq, &pairs) * 100.0 - -140.0).abs() <= 5.0);
        assert_eq!(rna_total(seq, &pairs), -1.35);
        let f = &run_rna(seq)[0];
        assert_eq!(f.pairs, pairs);
        assert_eq!(f.dg, -1.35);
    }

    #[test]
    fn nndb_hairpin_example_2_has_the_gg_first_mismatch_bonus() {
        let seq = "CACAGGAAGUGUG";
        let pairs = [(0, 12), (1, 11), (2, 10), (3, 9)];
        assert!((rna_total(seq, &pairs) * 100.0 - -190.0).abs() <= 5.0);
        assert_eq!(rna_total(seq, &pairs), -1.85); // la web: -1.91 (mismos redondeos de stacks)
        let f = &run_rna(seq)[0];
        assert_eq!(f.pairs, pairs);
        assert_eq!(f.dg, -1.85);
    }

    #[test]
    fn nndb_hairpin_all_c_and_gu_closure_examples_match() {
        // 6 bases todo C: 2.1 en NNDB (2.15 con los stacks de 1 decimal).
        let pairs = [(0, 13), (1, 12), (2, 11), (3, 10)];
        assert_eq!(rna_total("CACACCCCCCUGUG", &pairs), 2.15);
        // 5 bases con cierre G·U especial tras GG.
        let gu = [(0, 12), (1, 11), (2, 10), (3, 9)];
        assert_eq!(rna_total("CGGGGAAAGUCCG", &gu), -4.85); // -4.8 en NNDB, stacks de 1 decimal
        // Sin las dos G delante, el mismo cierre G·U no recibe el -2.2.
        let p = Params::rna();
        let with = hairpin_dg(&p, &encode("CGGGGAAAGU"), 3, 9);
        assert_eq!(hairpin_dg(&p, &encode("CGAGGAAAGU"), 3, 9) - with, 220);
    }

    #[test]
    fn three_base_hairpins_have_no_mismatch_and_c3_pays() {
        let p = Params::rna();
        // A·U cierra: iniciación(3) + AU de extremo; ni mismatch ni bonos.
        assert_eq!(hairpin_dg(&p, &encode("AGGAU"), 0, 4), 540 + 45);
        // C3 cerrado por C·G: +1.5.
        assert_eq!(hairpin_dg(&p, &encode("CCCCG"), 0, 4), 540 + 150);
    }

    #[test]
    fn uucg_tetraloop_uses_the_special_table() {
        let p = Params::rna();
        let s = encode("CUUCGG");
        assert_eq!(hairpin_dg(&p, &s, 0, 5), 370);
        // Sin la tabla especial saldría iniciación(4) + mismatch terminal, otra cifra.
        let plain = Params {
            rna: None,
            ..Params::rna()
        };
        assert_ne!(hairpin_dg(&plain, &s, 0, 5), 370);
        // Con otro par de cierre (A·U) la secuencia ya no está en la tabla.
        assert_ne!(hairpin_dg(&p, &encode("AUUCGU"), 0, 5), 370);
    }

    #[test]
    fn dna_folding_is_unchanged() {
        let p = Params::dna(37.0);
        let s = encode(&rich(7, 60));
        for i in 0..s.len() {
            for j in i + MIN_HAIRPIN + 1..s.len() {
                assert_eq!(hairpin_dg(&p, &s, i, j), p.hairpin[j - i - 1]);
            }
        }
        // Y el pliegue fijado de ADN sigue en `dna_folds_are_pinned`.
    }

    #[test]
    fn rna_terminal_au_penalty_at_the_exterior_end() {
        let f = &run_rna("AGGGAAAACCCU")[0];
        assert!(f.pairs.contains(&(0, 11)));
        assert_eq!(f.dg, -3.75); // antes -2.65: + mismatch terminal G·C/AA (-1.10)
    }

    #[test]
    fn rna_allows_gu_pairs() {
        // Sin G·U la hélice se queda en 3 pares G·C; el cuarto, G3·U8, solo existe en ARN.
        // ΔG a mano: GC→GC -3.3 (x2), GC→GU -1.5, iniciación(4) +5.6, extremo GU +0.45, mismatch GU/AA -0.3 y cierre G·U
        // especial tras GG -2.2 = -4.55.
        let seq = "GGGGAAAAUCCC";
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
        assert_eq!(rna.dg, -4.55);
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
        assert_eq!(rna.dg, -11.70); // antes -10.20: + mismatch terminal C·G/AA (-1.50)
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
            let all = run_rna(&rich(seed, 80));
            assert!(all.iter().all(|f| f.dg >= all[0].dg));
        }
    }

    /// Ejemplo de NNDB (4 hélices, huecos 2, 1, 5, 0): asimetrías 2+1+4+5, media 3,0 limitada a 2,0, 0,91·2 = 1,82.
    #[test]
    fn average_asymmetry_matches_the_nndb_example() {
        let p = Params::rna();
        let four = [(0, 27), (3, 8), (10, 15), (21, 26)];
        assert_eq!(multiloop_extra(&p, &four), 182);
        // 8,55 de iniciación = 9,25 + 1,82 - 0,63·4 (tabla a, b, c)
        assert_eq!(p.ml_a + 182 + 4 * p.ml_b, 855);
        // por debajo del tope: huecos 0, 0, 2 -> asimetrías 2, 0, 2, media 4/3
        assert_eq!(multiloop_extra(&p, &[(0, 15), (1, 6), (7, 12)]), 121);
        assert_eq!(multiloop_extra(&Params::dna(37.0), &four), 0);
    }

    #[test]
    fn strain_only_for_three_way_with_under_two_unpaired() {
        let p = Params::rna();
        assert_eq!(multiloop_extra(&p, &[(0, 13), (1, 6), (7, 12)]), 314);
        // un hueco libre: strain + asimetría 2/3
        assert_eq!(multiloop_extra(&p, &[(0, 14), (1, 6), (7, 12)]), 314 + 61);
        // dos libres: sin strain
        assert_eq!(multiloop_extra(&p, &[(0, 15), (1, 6), (7, 12)]), 121);
        // cuatro hélices sin huecos: ni strain ni asimetría
        assert_eq!(multiloop_extra(&p, &[(0, 19), (1, 4), (5, 8), (9, 18)]), 0);
        // dos hélices (bucle interno) y exterior: nada
        assert_eq!(multiloop_extra(&p, &[(0, 20), (1, 19)]), 0);
        assert_eq!(multiloop_extra(&p, &[(0, 5), (6, 11), (12, 17)]), 0);
    }

    #[test]
    fn positive_rescored_fold_returns_open_chain() {
        let f = |dg| Folded {
            dg,
            pairs: vec![(0, 5)],
        };
        let out = drop_positive(vec![f(0.4), f(0.9)]);
        assert_eq!(
            out,
            vec![Folded {
                dg: 0.0,
                pairs: Vec::new()
            }]
        );
        assert_eq!(drop_positive(vec![f(-1.0), f(0.4)]), vec![f(-1.0)]);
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

    /// Valores fijados con el ARN de la fase 18 (A3-A4: d3 exacto y apilamiento coaxial en el DP, validados contra el oráculo
    /// por `rna_mfe_energy_equals_brute_force_rescoring`); antes: fase 17 T5 (d2 sin coaxial). Regenerados en A5: cada
    /// multibucle suma ahora asimetría (+1,82 con media >= 2; +1,21 con 4/3) y strain; los 3 pliegues pierden esos kcal/mol en el ΔG,
    /// la primera estructura sigue siendo la misma y la de la semilla 149 reordena dos alternativas y gana una cuarta porque la ventana de
    /// 5 kcal/mol cuelga ahora de una MFE repuntuada más alta. Cada pliegue contiene un multibucle en alguna estructura.
    #[test]
    fn rna_folds_are_pinned() {
        let want: [(u64, &[(f64, &str)]); 3] = [
            (
                110,
                &[
                    (
                        -22.55,
                        "((((((((....((((.(((.....))).)))).(((((.((....)).)))))..(((...)))......)))))))).",
                    ),
                    (
                        -20.58,
                        "((((((((.(((....)))...(((.....))).(((((.((....)).)))))..(((...)))......)))))))).",
                    ),
                    (
                        -20.37,
                        "((((((((....((((.(((.....))).)))).(((((.((....)).))))).................)))))))).",
                    ),
                    (
                        -19.45,
                        "((((((((....((((.(((.....))).)))).(((((..........)))))..(((...)))......)))))))).",
                    ),
                    (
                        -17.55,
                        "..(((((...))))).((((..(((.....))).(((((.((....)).)))))..(((...))).........))))..",
                    ),
                ],
            ),
            (
                149,
                &[
                    (
                        -20.57,
                        "...(((.(((((((.(((.((.....)).))))))).....(((((((....))))))).))).))).((((...)))).",
                    ),
                    (
                        -20.50,
                        ".....(((((.....)))))...((.((((.(((.((....(((((((....)))))))......)))))..)))).)).",
                    ),
                    (
                        -18.87,
                        "...(((.(((((((.(((..((....)).))))))).....(((((((....))))))).))).))).((((...)))).",
                    ),
                    (
                        -17.20,
                        "...(((.((((....(((((...(..(((.(((....)))))).).)))))........)))).))).((((...)))).",
                    ),
                ],
            ),
            (
                814,
                &[
                    (
                        -26.93,
                        ".....((((......))))((((((((..(((((((((......))))))))).((((((....)))))))).)))))).",
                    ),
                    (
                        -25.57,
                        ".....((((......))))((((((....(((((((((......))))))))).((((((....))))))...)))))).",
                    ),
                    (
                        -24.63,
                        "..................(((((((((..(((((((((......))))))))).((((((....)))))))).)))))))",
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
            let has_multiloop = got.iter().any(|f| {
                let mut mls = Vec::new();
                eval_loops(&Params::rna(), &encode(&seq), &f.pairs, &|_, _| 0, &mut mls);
                !mls.is_empty()
            });
            assert!(has_multiloop, "{seed}: ninguna estructura tiene multibucle");
        }
    }

    /// Ejemplo de multibucle de NNDB (4 ramas, sin apilamiento coaxial): la configuración 1 (dangle 3′ U sobre UA -0.1, mismatch
    /// CG/GA -1.4, dangle 3′ A sobre GC -1.1, dangle 5′ C sobre GC -0.3) suma -2.9 y la 2 (-0.1, dangle 5′ A sobre CG -0.2,
    /// mismatch GC/AG -1.3, -0.3) suma -1.9; el modelo d2 solo mira los vecinos, así que la prueba pasa los que cada
    /// configuración usa. Confirma la orientación: rama (i,j) con `j` arriba e `i` abajo; cierre como (j,i).
    #[test]
    fn nndb_multibranch_example_picks_configuration_one() {
        let p = Params::rna();
        let s = encode("UUAGAAAACGCAAAAGACCAAAAGA");
        let (h2, h3, h4) = ((3, 8), (10, 15), (18, 23));
        let bs = |(i, j): (usize, usize), l, r| branch_stack(&p, &s, i, j, l, r);
        let closing = |l, r| branch_stack(&p, &s, 24, 0, l, r);
        let c1 =
            closing(false, true) + bs(h2, true, true) + bs(h3, false, true) + bs(h4, true, false);
        let c2 =
            closing(false, true) + bs(h2, true, false) + bs(h3, true, true) + bs(h4, true, false);
        assert_eq!((c1, c2), (-10 - 140 - 110 - 30, -10 - 20 - 130 - 30));
        assert_eq!(c1.min(c2), -290);
    }

    /// Oráculo de apilamiento de un bucle (sin `end`): enumera todas las configuraciones de dangles, mismatches y coaxiales.
    /// `stems` va en el orden del bucle y cada una es (x, y) como una rama (vecinos 5′ `x-1` y 3′ `y+1`); con `closed`,
    /// `stems[0]` es el par de cierre pasado invertido, (j, i), y el bucle es cíclico. Reglas de NNDB: cada extremo de
    /// hélice y cada base se usan una vez; el coaxial plano exige 0 bases entre las hélices y el mediado por mismatch
    /// exactamente 1 (que forma el mismatch con el vecino exterior de una de las dos).
    fn best_stacking(p: &Params, s: &[u8], stems: &[(usize, usize)], closed: bool) -> i32 {
        best_stacking_mode(p, s, stems, closed, (true, true))
    }

    /// `coax` = (plano, mismatch): qué tipos de apilamiento coaxial puede usar el oráculo.
    fn best_stacking_mode(
        p: &Params,
        s: &[u8],
        stems: &[(usize, usize)],
        closed: bool,
        coax: (bool, bool),
    ) -> i32 {
        struct Ctx<'a> {
            p: &'a Params,
            s: &'a [u8],
            stems: &'a [(usize, usize)],
            edges: usize,
            coax: (bool, bool),
        }
        // Solo las bases sin aparear (ninguna de las dos de una hélice del bucle) sirven de vecino.
        fn free(c: &Ctx, used: &[bool], k: usize) -> bool {
            k < c.s.len()
                && c.s[k] < 4
                && !used[k]
                && !c.stems.iter().any(|&(x, y)| k == x || k == y)
        }
        fn dangles(c: &Ctx, taken: &mut [bool], used: &mut [bool], k: usize) -> i32 {
            let Some(&(x, y)) = c.stems.get(k) else {
                return 0;
            };
            if taken[k] {
                return dangles(c, taken, used, k + 1);
            }
            let mut best = dangles(c, taken, used, k + 1);
            let (l, r) = (x > 0 && free(c, used, x - 1), free(c, used, y + 1));
            for (use_l, use_r) in [(true, false), (false, true), (true, true)] {
                if (use_l && !l) || (use_r && !r) {
                    continue;
                }
                let e = branch_stack(c.p, c.s, x, y, use_l, use_r);
                if use_l {
                    used[x - 1] = true;
                }
                if use_r {
                    used[y + 1] = true;
                }
                best = best.min(e + dangles(c, taken, used, k + 1));
                if use_l {
                    used[x - 1] = false;
                }
                if use_r {
                    used[y + 1] = false;
                }
            }
            best
        }
        fn edge(c: &Ctx, taken: &mut Vec<bool>, used: &mut Vec<bool>, e: usize) -> i32 {
            if e == c.edges {
                return dangles(c, taken, used, 0);
            }
            let m = c.stems.len();
            let (t, u) = (e, (e + 1) % m);
            let mut best = edge(c, taken, used, e + 1);
            if taken[t] || taken[u] {
                return best;
            }
            let (a, b) = (c.stems[t], c.stems[u]);
            let gap = b.0 - a.1 - 1;
            taken[t] = true;
            taken[u] = true;
            if gap == 0 && c.coax.0 {
                let f = coax_flush(c.p, c.s, (a.1, a.0), b);
                best = best.min(f + edge(c, taken, used, e + 1));
            } else if gap == 1 && c.coax.1 {
                // El mismatch usa la base de en medio y el vecino exterior de la hélice que lo lleva.
                for (h, outer) in [(a, a.0.wrapping_sub(1)), (b, b.1 + 1)] {
                    if !free(c, used, outer) || !free(c, used, gap_base(a, b)) {
                        continue;
                    }
                    let e_mm = coax_mm(c.p, c.s, h.0, h.1);
                    if e_mm >= INF {
                        continue;
                    }
                    used[outer] = true;
                    used[gap_base(a, b)] = true;
                    best = best.min(e_mm + edge(c, taken, used, e + 1));
                    used[outer] = false;
                    used[gap_base(a, b)] = false;
                }
            }
            taken[t] = false;
            taken[u] = false;
            best
        }
        fn gap_base(a: (usize, usize), _b: (usize, usize)) -> usize {
            a.1 + 1
        }
        let m = stems.len();
        let edges = if m < 2 {
            0
        } else if closed {
            m
        } else {
            m - 1
        };
        let c = Ctx {
            p,
            s,
            stems,
            edges,
            coax,
        };
        edge(&c, &mut vec![false; m], &mut vec![false; s.len()], 0)
    }

    /// Ejemplo de multibucle de NNDB con 4 hélices: de las 8 configuraciones de la página, la 7 (coaxial plano entre las
    /// hélices 1 y 4 y coaxial con mismatch entre la 2 y la 3) es la mejor, -5.9.
    #[test]
    fn nndb_multibranch_example_picks_configuration_seven() {
        let p = Params::rna();
        let s = encode("UUAGAAAACGCAAAAGAGGUCCAAAAGA");
        let (h2, h3, h4) = ((3, 8), (10, 15), (21, 26));
        let bs = |(i, j): (usize, usize), l, r| branch_stack(&p, &s, i, j, l, r);
        let closing = |l, r| branch_stack(&p, &s, 27, 0, l, r);
        let flush = coax_flush(&p, &s, (26, 21), (27, 0)); // hélice 4 -> cierre (hélice 1)
        let c1 =
            closing(false, true) + bs(h2, true, true) + bs(h3, false, true) + bs(h4, true, false);
        let c3 = flush + bs(h2, true, true) + bs(h3, false, true);
        let c5 = closing(false, true) + coax_mm(&p, &s, 3, 8) + bs(h4, true, false);
        let c7 = flush + coax_mm(&p, &s, 3, 8);
        let c8 = flush + coax_mm(&p, &s, 10, 15);
        assert_eq!((c1, c3, c5, c7, c8), (-290, -490, -390, -590, -580));
        let stems = [(27, 0), h2, h3, h4];
        assert_eq!(best_stacking(&p, &s, &stems, true), -590);
    }

    #[test]
    fn nndb_exterior_example_uses_flush_coax() {
        let p = Params::rna();
        let s = encode("UUAAAAAGAAAACCUGGAAAACG");
        let (h1, h2, h3) = ((1, 6), (7, 12), (16, 21));
        let bs = |(i, j): (usize, usize), l, r| branch_stack(&p, &s, i, j, l, r);
        let plain = bs(h1, true, false) + bs(h2, false, true) + bs(h3, true, true);
        assert_eq!(plain, -20 - 80 - 160);
        assert_eq!(plain, -260);
        assert_eq!(coax_flush(&p, &s, (6, 1), h2) + bs(h3, true, true), -370); // NNDB: -2.08 - 1.6
        // Optimo exhaustivo: la página solo lista dos configuraciones y deja fuera el dangle 3' G sobre CG de la hélice 3
        // (-1.7), que con la coaxial plana (-2.1) da -3.8, no -3.7.
        assert_eq!(bs(h3, false, true), -170);
        assert_eq!(best_stacking(&p, &s, &[h1, h2, h3], false), -380);
    }

    #[test]
    fn nndb_coax_flush_example() {
        // AU seguido de CG: la web da -2.24 (hoja de ΔG con 2 decimales); la tabla del repo tiene 1 decimal.
        let p = Params::rna();
        let s = encode("ACGU");
        assert_eq!(coax_flush(&p, &s, (0, 3), (1, 2)), -220);
        assert_eq!(coax_flush(&p, &encode("AUCG"), (0, 1), (2, 3)), -220);
        assert_eq!(coax_flush(&Params::dna(37.0), &s, (0, 3), (1, 2)), INF);
    }

    #[test]
    fn nndb_coax_mismatch_example() {
        // AU seguido del mismatch GG (-0.8) más la cadena discontinua (-2.1) = -2.9.
        let p = Params::rna();
        assert_eq!(coax_mm(&p, &encode("GUAAAG"), 1, 4), -290);
        assert_eq!(coax_mm(&p, &encode("NUAAAG"), 1, 4), INF);
        assert_eq!(coax_mm(&p, &encode("UAAAG"), 0, 3), INF);
        assert_eq!(coax_mm(&Params::dna(37.0), &encode("GUAAAG"), 1, 4), INF);
    }

    #[test]
    fn coax_mm_wc_and_gu_bonus() {
        let p = Params::rna();
        let base = |nb5: &str, nb3: &str| {
            let s = encode(&format!("{nb5}GAAACC{nb3}"));
            let tm = branch_stack(&p, &s, 1, 6, true, true);
            (coax_mm(&p, &s, 1, 6), tm - 210)
        };
        let (e, tm) = base("A", "A"); // no puede formar par
        assert_eq!(e, tm);
        let (e, tm) = base("A", "U");
        assert_eq!(e, tm - 40);
        let (e, tm) = base("G", "U");
        assert_eq!(e, tm - 20);
        let (e, tm) = base("U", "G");
        assert_eq!(e, tm - 20);
    }

    /// La A libre entre dos horquillas es vecino 3′ de la primera (CG, dangle 3′) y 5′ de la segunda (CG, dangle 5′), pero
    /// solo puede usarse una vez (d3 exacto): el ΔG gana el mejor de los dos, no la suma (con la suma de d2 sería -1.9).
    #[test]
    fn exterior_dangles_lower_the_dg_of_a_two_hairpin_rna() {
        let hp = "GGGGAAAACCCC";
        let alone = run_rna(hp)[0].dg;
        let t = rna_tables();
        let (d3, d5) = (t.dangle3[1][0], t.dangle5[1][0]);
        assert_eq!((d3, d5), (-170, -20)); // NNDB: CX/G con A = -1.7; CG con A 5′ = -0.2
        let f = &run_rna(&format!("{hp}A{hp}"))[0];
        assert_eq!(f.pairs.len(), 8);
        let without = 2.0 * alone;
        assert!(f.dg < without);
        let got = (f.dg * 100.0).round() as i32;
        let base = (without * 100.0).round() as i32;
        assert_eq!(got, base + d3.min(d5));
        assert!(got > base + d3 + d5);
    }

    /// Cada base sirve de vecino a una sola rama: con una A entre dos horquillas el DP paga un solo dangle, y en un
    /// multibucle con una base entre cada par de hélices el DP suma lo que puntúa el oráculo (sin repetir ninguna).
    #[test]
    fn d3_never_counts_a_base_twice() {
        let p = Params::rna();
        let ml = |h: usize, _u: usize| p.ml_a + p.ml_b * h as i32;
        let hp = "GGGGAAAACCCC";
        let seq = format!("{hp}A{hp}A{hp}");
        let s = encode(&seq);
        let f = &run_rna(&seq)[0];
        assert_eq!(f.pairs.len(), 12);
        let naive: i32 = [(0, 11), (13, 24), (26, 37)]
            .iter()
            .map(|&(i, j)| {
                [(false, false), (true, false), (false, true), (true, true)]
                    .iter()
                    .map(|&(l, r)| branch_stack(&p, &s, i, j, l && i > 0, r && j + 1 < s.len()))
                    .min()
                    .unwrap()
            })
            .sum();
        let stems = [(0, 11), (13, 24), (26, 37)];
        let ends: i32 = stems.iter().map(|&(i, j)| end(&p, &s, i, j)).sum();
        let once = best_stacking_mode(&p, &s, &stems, false, (false, false));
        assert!(once > naive, "{once} {naive}"); // las dos A se reparten: no valen para dos ramas
        assert_eq!(
            (f.dg * 100.0).round() as i32,
            eval_dg(&p, &s, &f.pairs, ml),
            "{ends}"
        );
    }

    #[test]
    fn branch_stack_picks_mismatch_dangle_or_nothing_and_ignores_n() {
        let p = Params::rna();
        let s = encode("AGGGAAAACCCA");
        let pt = pair_type(s[11 - 1], s[1]);
        let t = rna_tables();
        assert_eq!(
            branch_stack(&p, &s, 1, 10, true, true),
            t.tmm[pt][s[11] as usize][s[0] as usize]
        );
        assert_eq!(
            branch_stack(&p, &s, 1, 10, true, false),
            t.dangle5[pt][s[0] as usize]
        );
        assert_eq!(
            branch_stack(&p, &s, 1, 10, false, true),
            t.dangle3[pt][s[11] as usize]
        );
        assert_eq!(branch_stack(&p, &s, 1, 10, false, false), 0);
        let n = encode("NGGGAAAACCCN");
        assert_eq!(branch_stack(&p, &n, 1, 10, true, true), 0);
    }

    #[test]
    fn dna_is_unaffected_by_dangles() {
        let p = Params::dna(37.0);
        let s = encode("AGGGAAAACCCA");
        for (l, r) in [(false, false), (true, false), (false, true), (true, true)] {
            assert_eq!(branch_stack(&p, &s, 1, 10, l, r), 0);
        }
        assert_eq!(closing_end(&p, &s, 0, 11), end(&p, &s, 0, 11));
        assert_eq!(branch_end(&p, &s, 1, 10), end(&p, &s, 1, 10));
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

    fn random_rna(seed: &mut u64, len: usize) -> String {
        (0..len)
            .map(|_| b"ACGU"[(splitmix64(seed) % 4) as usize] as char)
            .collect()
    }

    /// Hélices cortas con horquillas entre un tallo de cierre y 0 o 1 bases libres: favorece multibucles con ramas
    /// contiguas o separadas por una base (los casos del apilamiento coaxial).
    fn multiloop_rna(seed: &mut u64, len: usize) -> String {
        let mut pick = |set: &str, n: usize| -> String {
            (0..n)
                .map(|_| set.as_bytes()[(splitmix64(seed) % set.len() as u64) as usize] as char)
                .collect()
        };
        let rc = |x: &str| -> String {
            x.chars()
                .rev()
                .map(|b| match b {
                    'A' => 'U',
                    'U' => 'A',
                    'C' => 'G',
                    _ => 'C',
                })
                .collect()
        };
        let mut out = pick("ACGU", 1);
        while out.len() < len {
            let stem = pick("GCGCAUGC", 3 + out.len() % 2);
            let mut body = String::new();
            for b in 0..3 + out.len() % 2 {
                let arm = pick("GCGCAUGC", 3 + b % 2);
                let loop_ = pick("AAUGC", 4);
                body.push_str(&format!("{arm}{loop_}{}{}", rc(&arm), pick("AGC", b % 2)));
            }
            out.push_str(&format!("{stem}{body}{}{}", rc(&stem), pick("ACGU", 2)));
        }
        out.truncate(len.max(30));
        out
    }

    /// El ΔG de `fold` de ARN es la suma de bucles por el oráculo más `multiloop_extra` (asimetría y strain, tras el DP): nada se
    /// cuenta dos veces, `end` va una vez por rama y los dos tipos de coaxial salen de la misma tabla que el oráculo.
    #[test]
    fn rna_mfe_energy_equals_brute_force_rescoring() {
        let p = Params::rna();
        let ml = |h: usize, _u: usize| p.ml_a + p.ml_b * h as i32;
        let (mut loops, mut flush, mut mismatch) = (0, 0, 0);
        for k in 1..=200u64 {
            let mut seed = k;
            let len = 30 + (splitmix64(&mut seed) % 61) as usize;
            let seq = if k % 2 == 0 {
                random_rna(&mut seed, len)
            } else {
                multiloop_rna(&mut seed, len)
            };
            let s = encode(&seq);
            for f in run_rna(&seq) {
                let mut mls = Vec::new();
                let full = eval_loops(&p, &s, &f.pairs, &ml, &mut mls);
                let full = full + multiloop_extra(&p, &f.pairs);
                assert_eq!((f.dg * 100.0).round() as i32, full, "secuencia {k}: {seq}");
                loops += mls.len();
                let eval = |c| eval_loops_mode(&p, &s, &f.pairs, &ml, &mut Vec::new(), c);
                flush += usize::from(eval((false, true)) > full);
                mismatch += usize::from(eval((true, false)) > full);
            }
        }
        println!("multibucles {loops}, planos {flush}, con mismatch {mismatch}");
        assert!(
            loops > 0 && flush > 0 && mismatch > 0,
            "multibucles {loops}, planos {flush}, con mismatch {mismatch}"
        );
    }

    /// Multibucles diseñados de 3, 4 y 5 ramas con 0, 1 y 2 bases entre hélices: el DP puntúa como el oráculo y no queda
    /// por encima de la estructura completa.
    #[test]
    fn designed_rna_multiloops_match_the_oracle() {
        let p = Params::rna();
        let ml = |h: usize, _u: usize| p.ml_a + p.ml_b * h as i32;
        for h in 3..=5usize {
            for gap in 0..=2usize {
                let (mut seq, mut pairs) = ("GGGGGG".to_string(), Vec::new());
                for g in 0..h {
                    let filler = &"GAUCAGUA"[g..g + gap];
                    seq.push_str(filler);
                    if g < h - 1 {
                        let o = seq.len();
                        seq.push_str("CGCGCUUUUGCGCG");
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
                let got = (f.dg * 100.0).round() as i32;
                assert_eq!(got, eval_dg(&p, &s, &f.pairs, ml), "h={h} gap={gap}: {seq}");
                assert!(got <= eval_dg(&p, &s, &pairs, ml), "h={h} gap={gap}: {seq}");
            }
        }
    }

    #[test]
    fn push_min_keeps_inf_unreachable() {
        let mut dst = [INF, 50, INF, -10];
        push_min(&mut dst, &[-500, INF, INF - 300, 20], -100);
        assert_eq!(dst, [-600, 50, INF, -80]);
        push_min(&mut dst, &[-500; 4], INF);
        assert_eq!(dst, [-600, 50, INF, -80]);
    }

    #[test]
    fn parallel_alternatives_keep_order() {
        let seq = rich(7, 120);
        let s = encode(&seq);
        let p = Params::dna(37.0);
        let cancel = AtomicBool::new(false);
        let best = mfe(&s, &p, &PairMask::new(s.len()), &cancel, &AtomicU32::new(0)).unwrap();
        let hs = helices(&best.pairs);
        assert!(hs.len() > 1);
        let par = alternatives(&s, &p, &hs, &cancel).unwrap();
        for (h, a) in hs.iter().zip(&par) {
            let mut m = PairMask::new(s.len());
            for &(i, j) in h {
                m.forbid(i, j);
            }
            let ser = mfe(&s, &p, &m, &cancel, &AtomicU32::new(0)).unwrap();
            assert_eq!((a.dg, &a.pairs), (ser.dg, &ser.pairs));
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
        go(SeqKind::Rna, 3000);
    }
}
