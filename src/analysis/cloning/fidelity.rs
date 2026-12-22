//! Fidelidad de ligación de un conjunto de salidizos de Golden Gate.
//!
//! Datos: Pryor JM, Potapov V, Kucera RB, Bilotti K, Cantor EJ, Lohman GJS (2020) PLoS ONE
//! 15(9):e0238592, doi:10.1371/journal.pone.0238592, tablas S1 (BsaI-HFv2), S2 (BsmBI-v2), S3
//! (Esp3I), S4 (BbsI-HF), todas de 4 bases, y S5 (SapI, 3 bases). Licencia CC BY 4.0, Pryor et al.
//! 2020; los CSV de `assets/cloning/` son esas tablas en formato disperso, sin cambiar ningún valor.
//!
//! Fórmula: para cada salidizo x del conjunto, 2·N(x, rc x) / (Σ_y N(x,y) + Σ_y N(rc x,y)) con y
//! en el conjunto y sus complementarios inversos (las dos hebras del par cuentan juntas); la
//! fidelidad del conjunto es el producto. Con la tabla BsmBI-v2 (S2) este cálculo da 80,9 % para el
//! conjunto MoClo de plantas, que es el 81 % de la Fig. 4A del artículo.
// shortcut: una enzima Tipo IIS sin tabla propia (BtgZI, isoesquizómeros...) usa la de BsaI-HFv2
// (4 bases) o la de SapI (3); añadir su tabla si algún día se publica.

use std::collections::{BTreeMap, HashMap};
use std::sync::OnceLock;

use crate::analysis::iupac::revcomp;

/// Cita corta para mostrar junto al resultado.
pub const ATTRIBUTION: &str = "Pryor et al. 2020, PLoS ONE 15(9):e0238592 (CC BY 4.0)";

type Table = HashMap<(String, String), u64>;

#[derive(Clone, Debug, PartialEq)]
pub struct OverhangFidelity {
    /// Probabilidad de que todos los salidizos se ligen con su pareja correcta (0..=1).
    pub on_target: f64,
    /// Par de salidizos que más fidelidad quita y la fracción de ligaciones que le corresponde.
    pub worst_pair: Option<(String, String, f64)>,
}

fn parse(text: &str) -> Table {
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .filter_map(|l| {
            let mut f = l.split(',');
            let (a, b, n) = (f.next()?, f.next()?, f.next()?.trim().parse().ok()?);
            Some(((a.to_owned(), b.to_owned()), n))
        })
        .collect()
}

fn load(cell: &'static OnceLock<Table>, text: &'static str) -> &'static Table {
    cell.get_or_init(|| parse(text))
}

/// Tabla propia de la enzima, si el artículo la publica.
fn own_table(enzyme: &str) -> Option<&'static Table> {
    static BSAI: OnceLock<Table> = OnceLock::new();
    static BSMBI: OnceLock<Table> = OnceLock::new();
    static ESP3I: OnceLock<Table> = OnceLock::new();
    static BBSI: OnceLock<Table> = OnceLock::new();
    static SAPI: OnceLock<Table> = OnceLock::new();
    Some(match enzyme {
        "BsaI" => load(
            &BSAI,
            include_str!("../../../assets/cloning/ligation_fidelity_bsai_hfv2.csv"),
        ),
        "BsmBI" => load(
            &BSMBI,
            include_str!("../../../assets/cloning/ligation_fidelity_bsmbi_v2.csv"),
        ),
        "Esp3I" => load(
            &ESP3I,
            include_str!("../../../assets/cloning/ligation_fidelity_esp3i.csv"),
        ),
        "BbsI" => load(
            &BBSI,
            include_str!("../../../assets/cloning/ligation_fidelity_bbsi_hf.csv"),
        ),
        "SapI" => load(
            &SAPI,
            include_str!("../../../assets/cloning/ligation_fidelity_sapi.csv"),
        ),
        _ => return None,
    })
}

/// `true` si hay tabla medida para esa enzima (si no, `fidelity` aproxima por la longitud).
pub fn has_own_table(enzyme: &str) -> bool {
    own_table(enzyme).is_some()
}

/// Tabla de la enzima; sin tabla propia, la de BsaI (4 bases) o SapI (3) según la longitud.
fn table(enzyme: &str, len: usize) -> Option<&'static Table> {
    own_table(enzyme).or_else(|| match len {
        4 => own_table("BsaI"),
        3 => own_table("SapI"),
        _ => None,
    })
}

/// `None` si la longitud no es 3 o 4 o no corresponde a la tabla de la enzima, si algún salidizo no
/// es ACGT de esa longitud, o si hay uno repetido, palindrómico o complementario inverso de otro
/// (esos conjuntos no son un ensamblaje).
pub fn fidelity(overhangs: &[String], enzyme: &str) -> Option<OverhangFidelity> {
    let enzyme_len = overhangs.first()?.len();
    let table = table(enzyme, enzyme_len)?;
    // Las tablas de 4 bases no puntúan salidizos de 3 ni al revés.
    if table
        .keys()
        .next()
        .is_some_and(|(k, _)| k.len() != enzyme_len)
    {
        return None;
    }
    let set: Vec<&str> = overhangs.iter().map(String::as_str).collect();
    if set.is_empty()
        || set
            .iter()
            .any(|s| s.len() != enzyme_len || !s.bytes().all(|b| b"ACGT".contains(&b)))
    {
        return None;
    }
    let rcs: Vec<String> = set.iter().map(|s| revcomp(s)).collect();
    let strands: Vec<&str> = set
        .iter()
        .copied()
        .chain(rcs.iter().map(String::as_str))
        .collect();
    let mut sorted = strands.clone();
    sorted.sort_unstable();
    if sorted.windows(2).any(|w| w[0] == w[1]) {
        return None; // duplicado, palindrómico o x junto a rc(x)
    }
    let n = |a: &str, b: &str| {
        table
            .get(&(a.to_owned(), b.to_owned()))
            .copied()
            .unwrap_or(0) as f64
    };
    let row = |a: &str| strands.iter().map(|b| n(a, b)).sum::<f64>();
    let mut on_target = 1.0;
    let mut losses: BTreeMap<(String, String), f64> = BTreeMap::new();
    for (x, rx) in set.iter().zip(&rcs) {
        let total = row(x) + row(rx);
        if total == 0.0 {
            return None; // sin datos para este salidizo
        }
        on_target *= 2.0 * n(x, rx) / total;
        for (r, rr) in [(*x, rx.as_str()), (rx.as_str(), *x)] {
            for y in &strands {
                let c = n(r, y);
                if *y != rr && c > 0.0 {
                    // Cada hebra se lleva a su miembro del conjunto para sumar el mismo par una vez.
                    let base = |s: &str| {
                        if set.contains(&s) {
                            s.to_owned()
                        } else {
                            revcomp(s)
                        }
                    };
                    let (a, b) = (base(r), base(y));
                    *losses
                        .entry(if a <= b { (a, b) } else { (b, a) })
                        .or_default() += c / total;
                }
            }
        }
    }
    let worst_pair = losses
        .into_iter()
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .map(|((a, b), l)| (a, b, l));
    Some(OverhangFidelity {
        on_target,
        worst_pair,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn set(s: &str) -> Vec<String> {
        s.split_whitespace().map(str::to_owned).collect()
    }

    const PLANT: &str = "GGAG TGAC TCCC TACT CCAT AATG AGCC TTCG GCTT GGTA CGCT";

    #[test]
    fn plant_moclo_set_with_bsmbi_table_matches_fig_4a() {
        // Fig. 4A del artículo (BsmBI-v2): 81 %.
        let f = fidelity(&set(PLANT), "BsmBI").unwrap();
        assert!((f.on_target - 0.809).abs() < 0.015, "{}", f.on_target);
        let (a, b, _) = f.worst_pair.unwrap();
        assert_eq!((a.as_str(), b.as_str()), ("GGTA", "TACT"));
    }

    #[test]
    fn plant_moclo_set_with_bsai_table() {
        let f = fidelity(&set(PLANT), "BsaI").unwrap();
        assert!((f.on_target - 0.81).abs() < 0.015, "{}", f.on_target);
        let (a, b, loss) = f.worst_pair.unwrap();
        assert_eq!((a.as_str(), b.as_str()), ("AGCC", "CGCT"));
        assert!(loss > 0.05, "{loss}");
    }

    #[test]
    fn every_table_loads_and_is_nearly_symmetric() {
        for (name, len) in [
            ("BsaI", 4),
            ("BsmBI", 4),
            ("Esp3I", 4),
            ("BbsI", 4),
            ("SapI", 3),
        ] {
            assert!(has_own_table(name));
            let t = own_table(name).unwrap();
            let rows: std::collections::HashSet<_> = t.keys().map(|(a, _)| a.as_str()).collect();
            assert_eq!(rows.len(), 4usize.pow(len as u32), "{name}");
            assert!(
                t.keys().all(|(a, b)| a.len() == len && b.len() == len),
                "{name}"
            );
            // Formato disperso: pares con recuento en un sentido y 0 en el otro son posibles, pero la
            // inmensa mayoría de la masa tiene su pareja inversa.
            let both = t
                .keys()
                .filter(|(a, b)| t.contains_key(&(b.clone(), a.clone())))
                .count();
            assert!(both * 10 > t.len() * 8, "{name}: {both}/{}", t.len());
        }
        assert!(!has_own_table("BtgZI"));
    }

    #[test]
    fn each_enzyme_table_gives_a_different_score() {
        let s = set(PLANT);
        let v = |e| fidelity(&s, e).unwrap().on_target;
        let all = [v("BsaI"), v("BsmBI"), v("Esp3I"), v("BbsI")];
        for i in 0..4 {
            for j in i + 1..4 {
                assert!((all[i] - all[j]).abs() > 1e-4, "{all:?}");
            }
        }
        // Sin tabla propia se aproxima con la de BsaI.
        assert_eq!(v("BtgZI"), v("BsaI"));
    }

    #[test]
    fn three_base_set_uses_the_sapi_table() {
        let f = fidelity(&set("AAC GTT"), "SapI");
        assert!(f.is_none(), "AAC and GTT are reverse complements");
        let f = fidelity(&set("AAC AGG CCT"), "SapI");
        assert!(f.is_none(), "AGG and CCT are reverse complements");
        let f = fidelity(&set("AAC AGC CAG TGG"), "SapI").unwrap();
        assert!(f.on_target > 0.0 && f.on_target < 1.0, "{}", f.on_target);
        // Una tabla de 4 bases no puede puntuar salidizos de 3, ni la de SapI los de 4.
        assert!(fidelity(&set("AAC AGC CAG TGG"), "BsaI").is_none());
        assert!(fidelity(&set(PLANT), "SapI").is_none());
    }

    #[test]
    fn bad_sets_have_no_score() {
        assert!(fidelity(&set("GGAG GGAG"), "BsaI").is_none());
        assert!(fidelity(&set("AATT"), "BsaI").is_none());
        assert!(fidelity(&set("GGAG TGA"), "BsaI").is_none());
        assert!(fidelity(&set("GGAN"), "BsaI").is_none());
        assert!(fidelity(&set("GGAGT"), "BsaI").is_none());
        assert!(fidelity(&[], "BsaI").is_none());
    }
}
