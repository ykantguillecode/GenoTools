//! Modelo de primers: secuencia completa, cola 5′ y región de unión.

use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Primer {
    pub name: String,

    /// Secuencia completa en 5′→3′, incluida la cola 5′ si existe.
    pub sequence: String,

    /// Número de bases de cola en el extremo 5′.
    /// `0` significa que toda la secuencia es región de unión.
    pub tail_len: usize,
}

impl Primer {
    /// Región que anneala a la plantilla, en 5′→3′.
    pub fn binding_region(&self) -> &str {
        let start = self.tail_len.min(self.sequence.len());
        &self.sequence[start..]
    }

    /// Cola 5′, si existe.
    pub fn tail(&self) -> &str {
        let end = self.tail_len.min(self.sequence.len());
        &self.sequence[..end]
    }

    /// Longitud de la región de unión.
    pub fn binding_len(&self) -> usize {
        self.sequence.len().saturating_sub(self.tail_len)
    }

    /// Longitud de la cola 5′.
    pub fn tail_len_clamped(&self) -> usize {
        self.tail_len.min(self.sequence.len())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn primer_without_tail() {
        let p = Primer {
            name: "F".into(),
            sequence: "ACGTACGTACGT".into(),
            tail_len: 0,
        };

        assert_eq!(p.binding_region(), "ACGTACGTACGT");
        assert_eq!(p.tail(), "");
        assert_eq!(p.binding_len(), 12);
    }

    #[test]
    fn primer_with_tail() {
        let p = Primer {
            name: "F".into(),
            sequence: "GGGGAATTCACGTACGTACGT".into(),
            tail_len: 9,
        };

        assert_eq!(p.tail(), "GGGGAATTC");
        assert_eq!(p.binding_region(), "ACGTACGTACGT");
        assert_eq!(p.binding_len(), 12);
    }
}
