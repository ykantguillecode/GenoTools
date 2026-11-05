//! Modelo de primers: secuencia, cola 5′ y color.

use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Primer {
    pub name: String,

    /// Secuencia completa en 5′→3′.
    pub sequence: String,

    /// Número de bases de cola en el extremo 5′.
    pub tail_len: usize,

    /// Color RGB personalizado.
    /// None utiliza el color automático de la vista.
    #[serde(default)]
    pub color: Option<[u8; 3]>,
}

impl Primer {
    pub fn binding_region(&self) -> &str {
        let start = self.tail_len.min(self.sequence.len());

        &self.sequence[start..]
    }

    pub fn tail(&self) -> &str {
        let end = self.tail_len.min(self.sequence.len());

        &self.sequence[..end]
    }

    pub fn binding_len(&self) -> usize {
        self.sequence.len().saturating_sub(self.tail_len)
    }

    pub fn tail_len_clamped(&self) -> usize {
        self.tail_len.min(self.sequence.len())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn primer_without_tail() {
        let primer = Primer {
            name: "F".into(),
            sequence: "ACGTACGTACGT".into(),
            tail_len: 0,
            color: None,
        };

        assert_eq!(primer.binding_region(), "ACGTACGTACGT",);

        assert_eq!(primer.tail(), "",);

        assert_eq!(primer.binding_len(), 12,);
    }

    #[test]
    fn primer_with_tail() {
        let primer = Primer {
            name: "F".into(),
            sequence: "GGGGAATTCACGTACGTACGT".into(),
            tail_len: 9,
            color: None,
        };

        assert_eq!(primer.tail(), "GGGGAATTC",);

        assert_eq!(primer.binding_region(), "ACGTACGTACGT",);

        assert_eq!(primer.binding_len(), 12,);
    }

    #[test]
    fn cloning_preserves_color() {
        let primer = Primer {
            name: "F".into(),
            sequence: "ACGTACGT".into(),
            tail_len: 0,
            color: Some([120, 190, 80]),
        };

        assert_eq!(primer.clone(), primer,);
    }
}
