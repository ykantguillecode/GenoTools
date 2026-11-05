//! Catálogo y construcción de colas 5′ para primers.

use crate::model::primer::Primer;

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum TailKind {
    Restriction {
        enzyme: String,
        site: String,
        spacer: String,
    },
    Adapter {
        label: String,
        sequence: String,
    },
    Tag {
        label: String,
        sequence: String,
    },
    Overlap {
        label: String,
        sequence: String,
    },
}

impl TailKind {
    pub fn label(&self) -> &str {
        match self {
            Self::Restriction { enzyme, .. } => enzyme,
            Self::Adapter { label, .. } | Self::Tag { label, .. } | Self::Overlap { label, .. } => {
                label
            }
        }
    }

    pub fn kind_label(&self) -> &'static str {
        match self {
            Self::Restriction { .. } => "Restricción",
            Self::Adapter { .. } => "Adaptador",
            Self::Tag { .. } => "Tag",
            Self::Overlap { .. } => "Overlap",
        }
    }

    /// Secuencia final de la cola, en 5′→3′.
    pub fn tail_sequence(&self) -> String {
        match self {
            Self::Restriction { site, spacer, .. } => {
                format!("{spacer}{site}")
            }
            Self::Adapter { sequence, .. }
            | Self::Tag { sequence, .. }
            | Self::Overlap { sequence, .. } => sequence.clone(),
        }
    }
}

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

pub fn apply_tail(name: &str, binding: &str, tail: &TailKind) -> Result<Primer, String> {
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
        color: None,
    })
}

/// Normaliza ADN sin eliminar silenciosamente bases inválidas.
pub fn normalize(sequence: &str) -> Result<String, String> {
    let sequence: String = sequence
        .chars()
        .filter(|base| !base.is_whitespace())
        .map(|base| base.to_ascii_uppercase())
        .collect();

    if !sequence
        .bytes()
        .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
    {
        return Err("Las colas solo aceptan A, C, G y T por ahora.".into());
    }

    Ok(sequence)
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

        let primer = apply_tail("F", "ACGTACGTACGT", &tail).unwrap();

        assert_eq!(primer.tail(), "GGGGAATTC");
        assert_eq!(primer.binding_region(), "ACGTACGTACGT");
        assert_eq!(primer.tail_len, 9);
        assert_eq!(primer.color, None);
    }

    #[test]
    fn applies_tag_tail() {
        let tail = TailKind::Tag {
            label: "6×His".into(),
            sequence: "CACCATCACCATCACCAT".into(),
        };

        let primer = apply_tail("F", "ACGTACGTACGT", &tail).unwrap();

        assert_eq!(primer.tail(), "CACCATCACCATCACCAT");
        assert_eq!(primer.binding_region(), "ACGTACGTACGT");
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
