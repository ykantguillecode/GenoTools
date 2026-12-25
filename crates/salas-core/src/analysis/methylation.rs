//! Metilación del huésped (Dam, Dcm, CpG) y su efecto sobre los enzimas de restricción.
//! La tabla de sensibilidades es dato (`assets/enzymes/methylation.json`): sin entrada, sin efecto.

use std::sync::OnceLock;

use serde::{Deserialize, Serialize};

use crate::analysis::iupac::{mask, mask_fits};
use crate::model::{Sequence, Topology};

const BUNDLED_TABLE: &str = include_str!("../../assets/enzymes/methylation.json");

#[derive(Clone, Copy, Default, PartialEq, Eq, Debug, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Host {
    EcoliDamDcm,
    Cpg,
    /// Último por `serde(other)`: un nombre desconocido (de otra versión) vuelve a "no modelado".
    #[default]
    #[serde(other)]
    None,
}

impl Host {
    pub const ALL: [Host; 3] = [Host::None, Host::EcoliDamDcm, Host::Cpg];

    pub fn label(self) -> &'static str {
        match self {
            Host::None => tr!("Not modelled", "No modelado"),
            Host::EcoliDamDcm => tr!("E. coli dam+/dcm+", "E. coli dam+/dcm+"),
            Host::Cpg => tr!("CpG (mammalian)", "CpG (mamífero)"),
        }
    }

    pub fn has(self, m: Methylase) -> bool {
        match self {
            Host::None => false,
            Host::EcoliDamDcm => matches!(m, Methylase::Dam | Methylase::Dcm),
            Host::Cpg => m == Methylase::Cpg,
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Methylase {
    Dam,
    Dcm,
    Cpg,
}

impl Methylase {
    pub const ALL: [Methylase; 3] = [Methylase::Dam, Methylase::Dcm, Methylase::Cpg];

    pub fn motif(self) -> &'static str {
        match self {
            Methylase::Dam => "GATC",
            Methylase::Dcm => "CCWGG",
            Methylase::Cpg => "CG",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Methylase::Dam => "Dam",
            Methylase::Dcm => "Dcm",
            Methylase::Cpg => "CpG",
        }
    }

    pub fn bit(self) -> u8 {
        match self {
            Methylase::Dam => 1,
            Methylase::Dcm => 2,
            Methylase::Cpg => 4,
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Effect {
    Blocked,
    Impaired,
    Unaffected,
}

#[derive(Deserialize)]
struct Entry {
    enzyme: String,
    #[serde(default)]
    dam: Option<Effect>,
    #[serde(default)]
    dcm: Option<Effect>,
    #[serde(default)]
    cpg: Option<Effect>,
    #[serde(default)]
    source: String,
}

#[derive(Default, Deserialize)]
pub struct Table {
    #[serde(default)]
    entries: Vec<Entry>,
}

impl Table {
    pub fn from_json(text: &str) -> Result<Table, serde_json::Error> {
        let t: Table = serde_json::from_str(text)?;
        if let Some(e) = t.entries.iter().find(|e| e.source.trim().is_empty()) {
            return Err(serde::de::Error::custom(format!(
                "entry {} has no source",
                e.enzyme
            )));
        }
        Ok(t)
    }

    /// `None` = desconocido (no modelado).
    pub fn effect(&self, enzyme: &str, m: Methylase) -> Option<Effect> {
        let e = self.entries.iter().find(|e| e.enzyme == enzyme)?;
        match m {
            Methylase::Dam => e.dam,
            Methylase::Dcm => e.dcm,
            Methylase::Cpg => e.cpg,
        }
    }

    pub fn knows(&self, enzyme: &str) -> bool {
        self.entries.iter().any(|e| e.enzyme == enzyme)
    }

    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }
}

fn shipped() -> &'static Table {
    static TABLE: OnceLock<Table> = OnceLock::new();
    TABLE.get_or_init(|| Table::from_json(BUNDLED_TABLE).unwrap_or_default())
}

#[cfg(any(test, feature = "test-support"))]
thread_local! {
    static TEST_TABLE: std::cell::RefCell<Option<Table>> = const { std::cell::RefCell::new(None) };
}

/// Mantiene la tabla de prueba mientras viva; al soltarla vuelve la tabla incluida.
#[cfg(any(test, feature = "test-support"))]
#[must_use]
pub struct TableGuard;

#[cfg(any(test, feature = "test-support"))]
impl Drop for TableGuard {
    fn drop(&mut self) {
        TEST_TABLE.with_borrow_mut(|slot| *slot = None);
    }
}

#[cfg(any(test, feature = "test-support"))]
pub fn set_test_table(t: Table) -> TableGuard {
    TEST_TABLE.with_borrow_mut(|slot| *slot = Some(t));
    TableGuard
}

fn with_table<R>(f: impl FnOnce(&Table) -> R) -> R {
    #[cfg(any(test, feature = "test-support"))]
    if TEST_TABLE.with_borrow(|t| t.is_some()) {
        return TEST_TABLE.with_borrow(|t| f(t.as_ref().unwrap()));
    }
    f(shipped())
}

#[cfg(not(any(test, feature = "test-support")))]
static USER_MARKS: std::sync::RwLock<Vec<(String, u8)>> = std::sync::RwLock::new(Vec::new());
#[cfg(any(test, feature = "test-support"))]
thread_local! {
    static USER_MARKS: std::cell::RefCell<Vec<(String, u8)>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// Marcas del usuario (enzima, bits de `Methylase::bit`) que bloquean el corte.
/// shortcut: el bloqueo real solo viene de marcas del usuario; la tabla incluida sigue sin declarar ningún "blocked" (falta fuente con licencia)
pub fn set_user_marks(marks: Vec<(String, u8)>) {
    #[cfg(not(any(test, feature = "test-support")))]
    {
        *USER_MARKS
            .write()
            .unwrap_or_else(std::sync::PoisonError::into_inner) = marks;
    }
    #[cfg(any(test, feature = "test-support"))]
    USER_MARKS.with_borrow_mut(|m| *m = marks);
}

fn user_marked(enzyme: &str, m: Methylase) -> bool {
    let hit = |marks: &Vec<(String, u8)>| {
        marks
            .iter()
            .any(|(n, bits)| n == enzyme && bits & m.bit() != 0)
    };
    #[cfg(not(any(test, feature = "test-support")))]
    return hit(&USER_MARKS
        .read()
        .unwrap_or_else(std::sync::PoisonError::into_inner));
    #[cfg(any(test, feature = "test-support"))]
    USER_MARKS.with_borrow(hit)
}

pub fn effect(enzyme: &str, m: Methylase) -> Option<Effect> {
    if user_marked(enzyme, m) {
        return Some(Effect::Blocked);
    }
    with_table(|t| t.effect(enzyme, m))
}

pub fn knows(enzyme: &str) -> bool {
    with_table(|t| t.knows(enzyme))
}

/// Número de entradas de la tabla incluida (para la nota de atribución).
pub fn shipped_len() -> usize {
    shipped().len()
}

/// Texto de un efecto de metilación (para etiquetas y tabla); `None` si no hay efecto.
pub fn reason(block: Option<(Methylase, Effect)>) -> Option<String> {
    match block? {
        (m, Effect::Blocked) => Some(trf!(
            "Blocked by {} methylation",
            "Bloqueado por metilación {}",
            m.label()
        )),
        (m, Effect::Impaired) => Some(trf!(
            "Impaired by {} methylation",
            "Dañado por metilación {}",
            m.label()
        )),
        _ => None,
    }
}

/// Máscara por base de los motivos que la cubren (bits de `Methylase::bit`);
/// da la vuelta por el origen en circulares.
pub fn methylated(seq: &Sequence) -> Vec<u8> {
    let b = seq.residues.as_bytes();
    let n = b.len();
    let mut out = vec![0u8; n];
    let circular = seq.topology == Topology::Circular;
    for m in Methylase::ALL {
        let motif: Vec<u8> = m.motif().bytes().map(mask).collect();
        let k = motif.len();
        if k > n {
            continue;
        }
        let starts = if circular { n } else { n - k + 1 };
        for i in 0..starts {
            let hit = motif
                .iter()
                .enumerate()
                .all(|(j, &mm)| mask_fits(mask(b[(i + j) % n]), mm));
            if hit {
                for j in 0..k {
                    out[(i + j) % n] |= m.bit();
                }
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::fixtures;

    #[test]
    fn host_names_are_pinned_and_unknown_ones_fall_back_to_none() {
        let names: Vec<String> = Host::ALL
            .iter()
            .map(|h| serde_json::to_string(h).unwrap())
            .collect();
        assert_eq!(names, [r#""none""#, r#""ecoli_dam_dcm""#, r#""cpg""#]);
        assert_eq!(
            serde_json::from_str::<Host>(r#""future_host""#).unwrap(),
            Host::None
        );
        assert_eq!(Host::default(), Host::None);
    }
    use crate::analysis::restriction::{Digest, ENZYMES};

    #[test]
    fn a_user_mark_blocks_the_enzyme_in_a_dam_host() {
        set_user_marks(vec![("ClaI".into(), Methylase::Dam.bit())]);
        assert_eq!(effect("ClaI", Methylase::Dam), Some(Effect::Blocked));
        assert_ne!(effect("ClaI", Methylase::Dcm), Some(Effect::Blocked));
        set_user_marks(vec![]);
    }

    #[test]
    fn without_marks_the_shipped_table_decides() {
        let _t = set_test_table(fixture());
        assert_eq!(effect("XbaI", Methylase::Dam), Some(Effect::Impaired));
        assert_eq!(effect("EcoRI", Methylase::Dam), None);
    }

    #[test]
    fn clearing_the_marks_restores_the_shipped_effect() {
        let _t = set_test_table(fixture());
        set_user_marks(vec![("XbaI".into(), Methylase::Dam.bit())]);
        assert_eq!(effect("XbaI", Methylase::Dam), Some(Effect::Blocked));
        set_user_marks(vec![]);
        assert_eq!(effect("XbaI", Methylase::Dam), Some(Effect::Impaired));
    }

    // Synthetic fixture: NOT real data. Never copy it into methylation.json.
    fn fixture() -> Table {
        Table::from_json(
            r#"{"entries":[
              {"enzyme":"ClaI","dam":"blocked","source":"test"},
              {"enzyme":"XbaI","dam":"impaired","source":"test"}]}"#,
        )
        .unwrap()
    }

    #[test]
    fn dam_mask_marks_gatc_and_wraps_the_origin() {
        // GATC split across the origin: positions 6,7 then 0,1.
        let m = methylated(&fixtures::dna("t", "TCAAAAGA", true));
        assert_eq!(m, vec![1, 1, 0, 0, 0, 0, 1, 1]);
        let lin = methylated(&fixtures::dna("t", "TCAAAAGA", false));
        assert!(lin.iter().all(|&b| b & 1 == 0));
    }

    #[test]
    fn dcm_mask_resolves_the_w_in_ccwgg() {
        let m = methylated(&fixtures::dna("t", "CCAGGACCTGGACCCGG", false));
        assert_eq!(&m[..5], &[2; 5]);
        assert_eq!(m[5], 0);
        assert_eq!(&m[6..11], &[2; 5]);
        assert!(m[11..].iter().all(|&b| b & 2 == 0)); // CCCGG: C is not W
    }

    #[test]
    fn cpg_mask_marks_every_cg() {
        let m = methylated(&fixtures::dna("t", "ACGTCG", false));
        assert_eq!(m, vec![0, 4, 4, 0, 4, 4]);
    }

    #[test]
    fn table_rejects_an_entry_without_a_source() {
        assert!(Table::from_json(r#"{"entries":[{"enzyme":"ClaI","dam":"blocked"}]}"#).is_err());
        assert!(
            Table::from_json(r#"{"entries":[{"enzyme":"ClaI","dam":"blocked","source":" "}]}"#)
                .is_err()
        );
    }

    #[test]
    fn unknown_enzyme_has_no_effect() {
        let _table = set_test_table(fixture());
        assert_eq!(effect("EcoRI", Methylase::Dam), None);
        assert!(!knows("EcoRI"));
        assert_ne!(effect("ClaI", Methylase::Dcm), Some(Effect::Blocked));
        assert_eq!(effect("ClaI", Methylase::Dam), Some(Effect::Blocked));
    }

    #[test]
    fn shipped_table_entries_name_known_enzymes_and_cite_a_source() {
        let t = Table::from_json(BUNDLED_TABLE).expect("shipped table parses");
        for e in &t.entries {
            assert!(ENZYMES.iter().any(|x| x.name == e.enzyme), "{}", e.enzyme);
            assert!(!e.source.trim().is_empty(), "{}", e.enzyme);
        }
    }

    #[test]
    fn clai_site_overlapping_gatc_is_blocked_in_a_dam_host() {
        let _table = set_test_table(fixture());
        let d = Digest::analyse(&fixtures::dna("t", "AAGATCGATAA", false));
        let ci = ENZYMES.iter().position(|e| e.name == "ClaI").unwrap();
        let site = d.sites.iter().find(|s| s.enzyme == ci).unwrap();
        assert_eq!(
            d.block(site, Host::EcoliDamDcm),
            Some((Methylase::Dam, Effect::Blocked))
        );
        assert!(d.blocked(site, Host::EcoliDamDcm));
        assert_eq!(
            d.cuts(Host::EcoliDamDcm).filter(|s| s.enzyme == ci).count(),
            0
        );
        // A clean ClaI site is untouched.
        let d = Digest::analyse(&fixtures::dna("t", "AAATCGATAAA", false));
        assert_eq!(
            d.cuts(Host::EcoliDamDcm).filter(|s| s.enzyme == ci).count(),
            1
        );
    }

    #[test]
    fn xbai_with_an_adjacent_gatc_is_impaired_not_blocked() {
        let _table = set_test_table(fixture());
        let d = Digest::analyse(&fixtures::dna("t", "AATCTAGATCAA", false));
        let xi = ENZYMES.iter().position(|e| e.name == "XbaI").unwrap();
        let site = d.sites.iter().find(|s| s.enzyme == xi).unwrap();
        assert_eq!(
            d.block(site, Host::EcoliDamDcm),
            Some((Methylase::Dam, Effect::Impaired))
        );
        assert!(!d.blocked(site, Host::EcoliDamDcm));
        assert_eq!(
            d.cuts(Host::EcoliDamDcm).filter(|s| s.enzyme == xi).count(),
            1
        );
    }

    #[test]
    fn no_host_blocks_nothing() {
        let _table = set_test_table(fixture());
        let d = Digest::analyse(&fixtures::dna("t", "AAGATCGATAA", false));
        assert!(d.sites.iter().all(|s| d.block(s, Host::None).is_none()));
        assert_eq!(d.cuts(Host::None).count(), d.sites.len());
    }
}
