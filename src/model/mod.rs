pub mod document;
pub mod edit;
pub mod primer;
pub mod provenance;
mod sequence;

pub use document::DocumentData;
pub use provenance::Provenance;
pub use sequence::{Feature, Metadata, Sequence, Span, Strand, Topology};
pub(crate) use sequence::{format_location, keeps_feature, single_range};

use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub enum SeqKind {
    Dna,
    Rna,
    Protein,
}

impl SeqKind {
    pub fn label(self) -> &'static str {
        match self {
            Self::Dna => tr!("DNA", "ADN"),
            Self::Rna => tr!("RNA", "ARN"),
            Self::Protein => tr!("protein", "proteína"),
        }
    }

    pub fn unit(self) -> &'static str {
        match self {
            Self::Protein => "aa",
            _ => tr!("bp", "pb"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unit_follows_the_language() {
        assert_eq!(SeqKind::Dna.unit(), "bp");

        crate::i18n::set_lang(crate::i18n::Lang::Es);
        assert_eq!((SeqKind::Dna.unit(), SeqKind::Protein.unit()), ("pb", "aa"));
    }
}
