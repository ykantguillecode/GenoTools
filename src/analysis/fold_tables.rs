//! Tablas NNDB de Turner 2004 para ARN (kcal/mol a 37 C, guardadas en centesimas) leídas de `assets/rna/`.
//!
//! Orden de pares en todos los índices: AU, CG, GC, UA, GU, UG (arriba/abajo). Orden de bases: A, C, G, U.
//! `.` en el fichero = infinito (`INF`). Formato real comprobado fichero a fichero:
//! - `stack`, `terminal_mismatch`: 6 bloques 4x4; el bloque es el par exterior (`AX/UY` = AU), filas X, columnas Y.
//!   OJO: estos dos ficheros ordenan los bloques AU, CG, GC, GU, UA, UG (GU antes que UA), distinto de los demás
//!   y de lo que decía el plan; `STACK_FILE_ORDER` lo reordena al orden común.
//! - `dangle`: 32 bloques de una fila de 4 sin etiqueta de fila; bloque = base superior * 4 + base inferior;
//!   los 16 primeros son dangle 3' (`AX/A`: X cuelga tras la base superior), los 16 siguientes 5' (`A/AX`).
//! - `int11`: 36 bloques 4x4, bloque = par1 * 6 + par2, filas X, columnas Y.
//! - `int21`: 144 bloques 4x4. Cabecera de bloque: arriba `X`, abajo `Y` + base extra fija (`YA`). Los bloques
//!   recorren par2 (6) dentro de la base extra (4: A, C, G, U) dentro de par1 (6, el par izquierdo de la
//!   cabecera): índice = (par1 * 4 + extra) * 6 + par2; filas X (lado de 1 base), columnas Y (lado de 2 bases).
//! - `int22`: 36 bloques 16x16, filas X1X2 y columnas Y1Y2 en orden AA, AC, ..., UU. Cabecera `P1t X1 Y1 P2t / P1b X2 Y2 P2b`:
//!   X1X2 = columna izquierda (arriba, abajo) y Y1Y2 = columna derecha. OJO: los bloques van en el orden de `stack`
//!   (AU, CG, GC, GU, UA, UG) tanto para par1 como para par2 (los llevamos al común); int11 e int21 ya vienen en el común.
//! - `triloop`, `tetraloop`, `hexaloop`: `secuencia<espacio>energía`, la secuencia incluye el par de cierre.

use std::sync::OnceLock;

/// Energía prohibida (`.` en el fichero), en centesimas; deja margen para sumar sin desbordar.
pub(crate) const INF: i32 = i32::MAX / 4;

#[allow(dead_code)] // `stack`, `il_mm23` e `il_mm_other` solo se leen en los tests (el DP usa sus derivadas)
pub(crate) struct RnaTables {
    /// `stack[par exterior][segundo par]`.
    pub stack: [[i32; 6]; 6],
    /// `tmm[par][X][Y]`.
    pub tmm: [[[i32; 4]; 4]; 6],
    /// `dangle3[par][X]` y `dangle5[par][X]`.
    pub dangle3: [[i32; 4]; 6],
    pub dangle5: [[i32; 4]; 6],
    /// `int11[par1][par2][X][Y]`.
    pub int11: [[[[i32; 4]; 4]; 6]; 6],
    /// Índice `(par1 * 4 + extra) * 6 + par2`, luego `[X][Y]`.
    pub int21: Box<[[[i32; 4]; 4]]>,
    /// Índice `(par1 * 6 + par2) * 256 + (x1 * 4 + x2) * 16 + (y1 * 4 + y2)`.
    pub int22: Box<[i32]>,
    /// Bucles especiales con su par de cierre (3, 4 y 6 bases).
    pub triloop: Vec<(Box<str>, i32)>,
    pub tetraloop: Vec<(Box<str>, i32)>,
    pub hexaloop: Vec<(Box<str>, i32)>,
    /// Iniciación del bucle interno de 4, 5 y 6 bases.
    pub il_init: [i32; 3],
    pub il_asym: i32,
    pub il_au: i32,
    /// Mismatch 2x3 (`YR/AG`, `RY/GA`, `YR/GA`, `GG`, `UU`) y «otros» (`AG`, `GA`, `GG`, `UU`).
    pub il_mm23: Vec<(Box<str>, i32)>,
    pub il_mm_other: Vec<(Box<str>, i32)>,
    /// Derivadas de las dos anteriores para el DP: `mm_other[x][y]` y `mm23[clase del par][x][y]`, con clase
    /// `top_es_Y * 2 + bottom_es_Y` (R = A/G, Y = C/U).
    pub mm_other: [[i32; 4]; 4],
    pub mm23: [[[i32; 4]; 4]; 4],
}

/// Centesimas de un número de NNDB; `.` es `INF`; `None` si el token no es un valor.
fn parse_dg(tok: &str) -> Option<i32> {
    if tok == "." {
        return Some(INF);
    }
    tok.parse::<f64>()
        .ok()
        .filter(|v| v.is_finite())
        .map(|v| (v * 100.0).round() as i32)
}

/// Filas de datos en orden: `cols` valores, con una etiqueta de solo letras opcional delante.
/// Las cabeceras (`A C G U`, `AX`, `A X1 Y1 A`) no cumplen esa forma y se ignoran.
fn parse_rows(text: &str, cols: usize) -> Vec<Vec<i32>> {
    let mut rows = Vec::new();
    for line in text.lines().filter(|l| !l.trim_start().starts_with('#')) {
        let toks: Vec<&str> = line.split_whitespace().collect();
        let vals = match toks.len() {
            n if n == cols => &toks[..],
            n if n == cols + 1 && toks[0].bytes().all(|b| b.is_ascii_uppercase()) => &toks[1..],
            _ => continue,
        };
        let parsed: Option<Vec<i32>> = vals.iter().map(|t| parse_dg(t)).collect();
        rows.extend(parsed);
    }
    rows
}

/// Bloques de `rows_per_block` filas; falla si no salen exactamente `expect` bloques.
fn parse_blocks(text: &str, cols: usize, expect: usize) -> Vec<Vec<i32>> {
    let rows = parse_rows(text, cols);
    let rpb = cols; // los bloques son cuadrados: 4x4 o 16x16
    assert_eq!(
        rows.len(),
        expect * rpb,
        "tabla NNDB con {} filas, se esperaban {}",
        rows.len(),
        expect * rpb
    );
    rows.chunks(rpb).map(|b| b.concat()).collect()
}

/// Bloque de 4x4 de `parse_blocks` a matriz.
fn block4(b: &[i32]) -> [[i32; 4]; 4] {
    std::array::from_fn(|x| std::array::from_fn(|y| b[x * 4 + y]))
}

/// Par (arriba, abajo) -> 0..6 (AU, CG, GC, UA, GU, UG); `None` si no es un par.
fn pair_kind(top: usize, bottom: usize) -> Option<usize> {
    [(0, 3), (1, 2), (2, 1), (3, 0), (2, 3), (3, 2)]
        .iter()
        .position(|&p| p == (top, bottom))
}

/// Pares (arriba, abajo) en el orden de los índices.
const PAIRS: [(usize, usize); 6] = [(0, 3), (1, 2), (2, 1), (3, 0), (2, 3), (3, 2)];

fn parse_special(text: &str) -> Vec<(Box<str>, i32)> {
    let out: Vec<(Box<str>, i32)> = text
        .lines()
        .filter(|l| !l.trim_start().starts_with('#'))
        .filter_map(|l| {
            let mut it = l.split_whitespace();
            let (seq, e) = (it.next()?, it.next()?);
            Some((seq.into(), parse_dg(e)?))
        })
        .collect();
    assert!(!out.is_empty(), "tabla de bucles especiales vacía");
    out
}

type InternalLoop = (
    [i32; 3],
    i32,
    i32,
    Vec<(Box<str>, i32)>,
    Vec<(Box<str>, i32)>,
);

fn parse_internal_loop(text: &str) -> InternalLoop {
    let (mut init, mut asym, mut au) = ([INF; 3], INF, INF);
    let (mut mm23, mut other) = (Vec::new(), Vec::new());
    let mut section = "";
    for line in text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
    {
        let lower = line.to_lowercase();
        if let Some(num) = line.parse::<f64>().ok().and(parse_dg(line)) {
            match section {
                "asym" => asym = num,
                "au" => au = num,
                _ => {}
            }
        } else if lower.starts_with("initiation") {
            section = "init";
        } else if lower.starts_with("asymmetry") {
            section = "asym";
        } else if lower.starts_with("au/gu") {
            section = "au";
        } else if lower.starts_with("2x3") {
            section = "mm23";
        } else if lower.starts_with("other") {
            section = "other";
        } else if lower.ends_with(':') {
            section = "";
        } else {
            let mut it = line.split_whitespace();
            let (Some(k), Some(v)) = (it.next(), it.next().and_then(parse_dg)) else {
                continue;
            };
            match section {
                "init" => {
                    if let Some(i) = k
                        .parse::<usize>()
                        .ok()
                        .and_then(|n| n.checked_sub(4))
                        .filter(|&i| i < 3)
                    {
                        init[i] = v;
                    }
                }
                "mm23" => mm23.push((k.into(), v)),
                "other" => other.push((k.into(), v)),
                _ => {}
            }
        }
    }
    (init, asym, au, mm23, other)
}

/// Posición, en el orden común, del bloque i de `stack` y `terminal_mismatch`.
const STACK_FILE_ORDER: [usize; 6] = [0, 1, 2, 4, 3, 5];

fn load() -> RnaTables {
    let stack_blocks = parse_blocks(include_str!("../../assets/rna/turner2004_stack.txt"), 4, 6);
    let mut stack = [[INF; 6]; 6];
    for (i, b) in stack_blocks.iter().enumerate() {
        let (p1, m) = (STACK_FILE_ORDER[i], block4(b));
        for (p2, &(x, y)) in PAIRS.iter().enumerate() {
            stack[p1][p2] = m[x][y];
        }
    }
    let tmm = {
        let b = parse_blocks(
            include_str!("../../assets/rna/turner2004_terminal_mismatch.txt"),
            4,
            6,
        );
        let mut t = [[[INF; 4]; 4]; 6];
        for (i, blk) in b.iter().enumerate() {
            t[STACK_FILE_ORDER[i]] = block4(blk);
        }
        t
    };
    // dangle: filas de 4 sin etiqueta; 16 de 3' y 16 de 5', cada una top * 4 + bottom.
    let (mut dangle3, mut dangle5) = ([[INF; 4]; 6], [[INF; 4]; 6]);
    let dang = parse_rows(include_str!("../../assets/rna/turner2004_dangle.txt"), 4);
    assert_eq!(dang.len(), 32, "dangle NNDB: se esperaban 32 filas");
    for (i, row) in dang.iter().enumerate() {
        let (top, bottom) = ((i % 16) / 4, i % 4);
        if let Some(p) = pair_kind(top, bottom) {
            let dest = if i < 16 { &mut dangle3 } else { &mut dangle5 };
            dest[p].copy_from_slice(row);
        }
    }
    let i11 = parse_blocks(include_str!("../../assets/rna/turner2004_int11.txt"), 4, 36);
    let int11 = std::array::from_fn(|p1| std::array::from_fn(|p2| block4(&i11[p1 * 6 + p2])));
    let int21 = parse_blocks(
        include_str!("../../assets/rna/turner2004_int21.txt"),
        4,
        144,
    )
    .iter()
    .map(|b| block4(b))
    .collect();
    // int22 ordena par1 y par2 como `stack` (GU antes que UA): se lleva al orden común.
    let mut int22 = vec![0; 36 * 256];
    for (f, b) in parse_blocks(
        include_str!("../../assets/rna/turner2004_int22.txt"),
        16,
        36,
    )
    .iter()
    .enumerate()
    {
        let c = STACK_FILE_ORDER[f / 6] * 6 + STACK_FILE_ORDER[f % 6];
        int22[c * 256..(c + 1) * 256].copy_from_slice(b);
    }
    let int22 = int22.into();
    let (il_init, il_asym, il_au, il_mm23, il_mm_other) = parse_internal_loop(include_str!(
        "../../assets/rna/turner2004_internal_loop.txt"
    ));
    let find = |list: &[(Box<str>, i32)], key: &str| {
        list.iter()
            .find(|(k, _)| **k == *key)
            .map_or(0, |&(_, e)| e)
    };
    const L: [char; 4] = ['A', 'C', 'G', 'U'];
    let mm_other = std::array::from_fn(|x| {
        std::array::from_fn(|y| find(&il_mm_other, &format!("{}{}", L[x], L[y])))
    });
    // GG y UU valen para todo par; AG con YR y GA con RY o YR; el resto no tiene bono.
    let mm23 = std::array::from_fn(|c| {
        let (top, bot) = (['R', 'Y'][c / 2], ['R', 'Y'][c % 2]);
        std::array::from_fn(|x| {
            std::array::from_fn(|y| match (x, y) {
                (2, 2) | (3, 3) => find(&il_mm23, &format!("{}{}", L[x], L[y])),
                (0, 2) | (2, 0) => find(&il_mm23, &format!("{top}{bot}/{}{}", L[x], L[y])),
                _ => 0,
            })
        })
    });
    RnaTables {
        mm_other,
        mm23,
        stack,
        tmm,
        dangle3,
        dangle5,
        int11,
        int21,
        int22,
        triloop: parse_special(include_str!("../../assets/rna/turner2004_triloop.txt")),
        tetraloop: parse_special(include_str!("../../assets/rna/turner2004_tetraloop.txt")),
        hexaloop: parse_special(include_str!("../../assets/rna/turner2004_hexaloop.txt")),
        il_init,
        il_asym,
        il_au,
        il_mm23,
        il_mm_other,
    }
}

pub(crate) fn rna_tables() -> &'static RnaTables {
    static T: OnceLock<RnaTables> = OnceLock::new();
    T.get_or_init(load)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn special(list: &[(Box<str>, i32)], seq: &str) -> Option<i32> {
        list.iter().find(|(s, _)| &**s == seq).map(|&(_, e)| e)
    }

    #[test]
    fn parses_every_nndb_table_with_the_expected_block_count() {
        let t = rna_tables(); // `load` ya exige 6/6/32/36/144/36 bloques con sus filas.
        assert_eq!(t.int21.len(), 144);
        assert_eq!(t.int22.len(), 36 * 256);
        assert_eq!(
            (t.triloop.len(), t.tetraloop.len(), t.hexaloop.len()),
            (2, 16, 4)
        );
        assert_eq!(t.il_init, [110, 200, 200]);
        assert_eq!((t.il_asym, t.il_au), (60, 70));
        assert_eq!((t.il_mm23.len(), t.il_mm_other.len()), (5, 4));
        assert_eq!(special(&t.il_mm23, "RY/GA"), Some(-120));
        assert_eq!(special(&t.il_mm_other, "GG"), Some(-120));
        // Terminal mismatch AU/AA = -0.8 (ejemplo 1 de NNDB) y AU/GG = -0.8.
        assert_eq!(t.tmm[0][0][0], -80);
        assert_eq!(t.tmm[0][2][2], -80);
    }

    #[test]
    fn stack_table_matches_the_hardcoded_one() {
        let t = rna_tables();
        for (p1, row) in crate::analysis::fold::RNA_STACK_37.iter().enumerate() {
            for (p2, &v) in row.iter().enumerate() {
                assert_eq!(
                    t.stack[p1][p2],
                    (v * 100.0).round() as i32,
                    "celda {p1},{p2}"
                );
            }
        }
    }

    #[test]
    fn int21_block_index_is_pair1_extra_pair2() {
        let t = rna_tables();
        let at = |p1: usize, extra: usize, p2: usize| &t.int21[(p1 * 4 + extra) * 6 + p2];
        // Bloque 0: AU, extra A, AU: fila G = 2.6 (G arriba), fila U col U = 3.0.
        assert_eq!(at(0, 0, 0)[2][0], 260);
        assert_eq!(at(0, 0, 0)[3][3], 300);
        // Bloque 1 varía par2 (AU, CG); bloque 6 varía la base extra (C).
        assert_eq!(at(0, 0, 1)[2][0], 190);
        assert_eq!(at(0, 1, 0)[2][1], 370);
        // Bloque 24 = par1 CG (cabecera `C A / G U`, extra A, par2 AU); bloque 143 = UG, extra U, UG.
        assert_eq!(at(1, 0, 0)[0][2], 190);
        assert_eq!(at(5, 3, 5)[3][0], 300);
        // Dos 2x1 distintos por la base extra: no son el mismo bloque.
        assert_ne!(at(0, 0, 0), at(0, 1, 0));
    }

    #[test]
    fn dot_means_infinity() {
        assert_eq!(parse_dg("."), Some(INF));
        assert_eq!(parse_dg("-0.9"), Some(-90));
        assert_eq!(parse_dg("+1.3"), Some(130));
        assert_eq!(parse_dg("2.8"), Some(280));
        assert_eq!(parse_dg("AX"), None);
        let t = rna_tables();
        assert_eq!(t.stack[0][0], -90);
        assert_eq!(t.stack[0][1], -220);
        assert!(t.int21.iter().flatten().flatten().all(|&v| v < INF));
    }

    #[test]
    fn dangle_values_cited_in_the_plan() {
        let t = rna_tables();
        let (a, c, u) = (0, 1, 3);
        assert_eq!(t.dangle3[1][c], -80); // CG con C colgante 3'
        assert_eq!(t.dangle3[2][a], -110); // GC con A 3'
        assert_eq!(t.dangle5[2][c], -30); // GC con C 5'
        assert_eq!(t.dangle5[0][u], -20); // AU con U 5'
    }

    #[test]
    fn tetraloop_cuucgg_is_3_7() {
        let t = rna_tables();
        assert_eq!(special(&t.tetraloop, "CUUCGG"), Some(370));
        assert_eq!(special(&t.triloop, "CAACG"), Some(680));
    }
}
