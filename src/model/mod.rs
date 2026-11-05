pub mod edit;
pub mod primer;
mod sequence;

pub use sequence::{Feature, Sequence, Strand, Topology};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum SeqKind {
    Dna,
    Rna,
    Protein,
}

impl SeqKind {
    pub fn label(self) -> &'static str {
        match self {
            SeqKind::Dna => "DNA",
            SeqKind::Rna => "RNA",
            SeqKind::Protein => "protein",
        }
    }

    pub fn unit(self) -> &'static str {
        match self {
            SeqKind::Protein => "aa",
            _ => "bp",
        }
    }
}
