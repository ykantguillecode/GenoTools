//! Catálogo y construcción de colas 5′ para primers.

use crate::model::primer::Primer;

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum TailKind {
    /// Sitio de restricción con bases protectoras.
    Restriction {
        enzyme: String,
        site: String,
        spacer: String,
    },

    /// Adaptador corto.
    Adapter {
        label: String,
        sequence: String,
    },

    /// Etiqueta de proteína o purificación.
    Tag {
        label: String,
        sequence: String,
    },

    /// Homología para overlap extension PCR.
    /// El tipo existe desde ahora; su UI llegará más adelante.
    Overlap {
        label: String,
        sequence: String,
    },
}

impl TailKind {
    pub fn label(&self) -> &str {
        match self {
            TailKind::Restriction { enzyme, .. } => enzyme,
            TailKind::Adapter { label, .. } => label,
            TailKind::Tag { label, .. } => label,
            TailKind::Overlap { label, .. } => label,
        }
    }

    /// Descripción para menús y tooltips.
    pub fn kind_label(&self) -> &'static str {
        match self {
            TailKind::Restriction { .. } => "Restricción",
            TailKind::Adapter { .. } => "Adaptador",
            TailKind::Tag { .. } => "Tag",
            TailKind::Overlap { .. } => "Overlap",
        }
    }

    /// Secuencia de la cola, ya en el orden final 5′→3′.
    pub fn tail_sequence(&self) -> String {
        match self {
            TailKind::Restriction { site, spacer, .. } => {
                format!("{spacer}{site}")
            }
            TailKind::Adapter { sequence, .. }
            | TailKind::Tag { sequence, .. }
            | TailKind::Overlap { sequence, .. } => sequence.clone(),
        }
    }
}

/// Catálogo inicial de colas.
pub fn catalog() -> Vec<TailKind> {
    vec![
        TailKind::Restriction {
            enzyme: "EcoRI".into(),
            site: "GAATTC".into(),
            spacer: "GGG".into(),
        },
        TailKind::Restriction {
            enzyme: "BamHI".into(),
            site: "GGATCC".into(),
            spacer: "GGG".into(),
        },
        TailKind::Restriction {
            enzyme: "XhoI".into(),
            site: "CTCGAG".into(),
            spacer: "GGG".into(),
        },
        TailKind::Restriction {
            enzyme: "NcoI".into(),
            site: "CCATGG".into(),
            spacer: "GGG".into(),
        },
        TailKind::Adapter {
            label: "M13 Forward".into(),
            sequence: "GTAAAACGACGGCCAGT".into(),
        },
        TailKind::Adapter {
            label: "T7".into(),
            sequence: "TAATACGACTCACTATAGGG".into(),
        },
        TailKind::Tag {
            label: "6×His".into(),
            sequence: "CACCATCACCATCACCAT".into(),
        },
        TailKind::Tag {
            label: "FLAG".into(),
            sequence: "GACTACAAGGACGACGATGACAAG".into(),
        },
        TailKind::Tag {
            label: "HA".into(),
            sequence: "TACCCATACGATGTTCCAGATTACGCT".into(),
        },
        TailKind::Tag {
            label: "c-Myc".into(),
            sequence: "GAACAAAAACTCATCTCAGAAGAGGATCTG".into(),
        },
        TailKind::Tag {
            label: "Strep-tag II".into(),
            sequence: "TGGAGCCACCCGCAGTTCGAAAAA".into(),
        },
    ]
}

/// Construye un primer con una cola 5′ a partir de su región de unión.
pub fn apply_tail(
    name: &str,
    binding: &str,
    tail: &TailKind,
) -> Result<Primer, String> {
    let binding = normalize(binding)?;

    if binding.len() < 12 {
        return Err("La región de unión debe tener al menos 12 nt.".into());
    }

    let tail_sequence = normalize(&tail.tail_sequence())?;

    if tail_sequence.is_empty() {
        return Err("La cola no puede estar vacía.".into());
    }

    Ok(Primer {
        name: name.to_owned(),
        sequence: format!("{tail_sequence}{binding}"),
        tail_len: tail_sequence.len(),
    })
}

/// Normaliza una secuencia de ADN sin eliminar bases inválidas.
pub fn normalize(sequence: &str) -> Result<String, String> {
    let s: String = sequence
        .chars()
        .filter(|c| !c.is_whitespace())
        .map(|c| c.to_ascii_uppercase())
        .collect();

    if !s
        .bytes()
        .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
    {
        return Err("Las colas solo aceptan A, C, G y T por ahora.".into());
    }

    Ok(s)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn applies_restriction_tail() {
        let tail = TailKind::Restriction {
            enzyme: "EcoRI".into(),
            site: "GAATTC".into(),
            spacer: "GGG".into(),
        };

        let p = apply_tail("F", "ACGTACGTACGT", &tail).unwrap();

        assert_eq!(p.tail(), "GGGGAATTC");
        assert_eq!(p.binding_region(), "ACGTACGTACGT");
        assert_eq!(p.tail_len, 9);
    }

    #[test]
    fn applies_tag_tail() {
        let tail = TailKind::Tag {
            label: "6×His".into(),
            sequence: "CACCATCACCATCACCAT".into(),
        };

        let p = apply_tail("F", "ACGTACGTACGT", &tail).unwrap();

        assert_eq!(p.tail(), "CACCATCACCATCACCAT");
        assert_eq!(p.binding_region(), "ACGTACGTACGT");
    }

    #[test]
    fn rejects_invalid_binding() {
        let tail = TailKind::Adapter {
            label: "T7".into(),
            sequence: "TAATACGACTCACTATAGGG".into(),
        };

        assert!(apply_tail("F", "ACGTN", &tail).is_err());
        assert!(apply_tail("F", "ACGTACGTACGT", &tail).is_ok());
    }
}