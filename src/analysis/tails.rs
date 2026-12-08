//! Catálogo y construcción de colas 5′ para primers.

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
}

impl TailKind {
    pub fn label(&self) -> &str {
        match self {
            Self::Restriction { enzyme, .. } => enzyme,
            Self::Adapter { label, .. } | Self::Tag { label, .. } => label,
        }
    }

    /// Secuencia final de la cola, en 5′→3′.
    pub fn tail_sequence(&self) -> String {
        match self {
            Self::Restriction { site, spacer, .. } => {
                format!("{spacer}{site}")
            }
            Self::Adapter { sequence, .. } | Self::Tag { sequence, .. } => sequence.clone(),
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

        assert_eq!(tail.tail_sequence(), "GGGGAATTC");
    }
}
