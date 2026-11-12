//! Procedencia de los documentos creados por el programa.
//!
//! La procedencia es contenido persistente: se guarda en `DocumentData`,
//! se serializa en las sesiones `.grsx` y se muestra en los informes.
//! Las sesiones anteriores, sin este campo, siguen siendo válidas.

use std::path::PathBuf;

use serde::{Deserialize, Serialize};

use crate::analysis::anneal::Mismatch;
use crate::analysis::pcr::{PcrOptions, PcrProduct};
use crate::model::primer::Primer;
use crate::model::{Sequence, Strand, Topology};
use crate::time::utc_timestamp;

/// Operación que originó un documento.
///
/// El método se guarda como etiqueta para poder añadir operaciones de
/// clonación sin cambiar la estructura de las sesiones existentes. Un
/// método desconocido se conserva como [`Provenance::Unknown`].
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "method", rename_all = "lowercase")]
pub enum Provenance {
    Pcr(PcrProvenance),

    #[serde(other)]
    Unknown,
}

/// Datos de una PCR que produjo el documento.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PcrProvenance {
    /// Marca temporal UTC de la creación del producto.
    pub created_at: String,

    /// Versión de la aplicación que creó el producto.
    pub application: String,

    pub template: TemplateRef,

    pub forward: PrimerRef,

    pub reverse: PrimerRef,

    /// Longitud completa del producto, incluidas las colas 5′.
    pub product_len: usize,

    pub parameters: PcrParameters,
}

impl PcrProvenance {
    /// Construye la procedencia de un producto aceptado.
    ///
    /// No comprueba que el producto sea aceptable: esa decisión ya se ha
    /// tomado antes de crear el documento.
    pub fn from_product(
        template: &Sequence,
        template_source: Option<PathBuf>,
        forward: &Primer,
        reverse: &Primer,
        product: &PcrProduct,
        options: &PcrOptions,
    ) -> Result<Self, String> {
        if !product.accepted() {
            return Err(
                "No se puede registrar la procedencia de un producto no aceptado.".to_owned(),
            );
        }

        Ok(Self {
            created_at: utc_timestamp(),

            application: env!("CARGO_PKG_VERSION").to_owned(),

            template: TemplateRef::new(template, template_source),

            forward: PrimerRef::new(
                forward,
                Some((product.forward_site.start, product.forward_site.direction)),
                &product.forward_mismatches,
            ),

            reverse: PrimerRef::new(
                reverse,
                Some((product.reverse_site.start, product.reverse_site.direction)),
                &product.reverse_mismatches,
            ),

            product_len: product.product_len(),

            parameters: PcrParameters::from(options),
        })
    }
}

/// Referencia a la plantilla utilizada.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct TemplateRef {
    pub name: String,

    pub topology: Topology,

    pub length: usize,

    /// Archivo del que procedía la plantilla, si lo tenía.
    #[serde(default)]
    pub source: Option<PathBuf>,

    /// Huella FNV-1a de las bases, para detectar una plantilla distinta.
    pub fingerprint: String,
}

impl TemplateRef {
    pub fn new(sequence: &Sequence, source: Option<PathBuf>) -> Self {
        Self {
            name: sequence.name.clone(),
            topology: sequence.topology,
            length: sequence.len(),
            source,
            fingerprint: fingerprint(&sequence.residues),
        }
    }
}

/// Referencia a un primer y al sitio donde se unió.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PrimerRef {
    pub name: String,

    /// Secuencia completa en 5′→3′, incluida la cola.
    pub sequence: String,

    pub tail_len: usize,

    /// Inicio del sitio sobre la plantilla, base 0.
    #[serde(default)]
    pub site_start: Option<usize>,

    #[serde(default)]
    pub site_direction: Option<Strand>,

    /// Diferencias respecto a la plantilla, de 5′ a 3′.
    #[serde(default)]
    pub mismatches: Vec<MismatchRecord>,
}

impl PrimerRef {
    pub fn new(primer: &Primer, site: Option<(usize, Strand)>, mismatches: &[Mismatch]) -> Self {
        Self {
            name: primer.name.clone(),
            sequence: primer.sequence.clone(),
            tail_len: primer.tail_len,
            site_start: site.map(|(start, _)| start),
            site_direction: site.map(|(_, direction)| direction),
            mismatches: mismatches.iter().map(MismatchRecord::from).collect(),
        }
    }
}

/// Diferencia concreta entre un primer y la plantilla.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct MismatchRecord {
    /// Índice dentro del primer en orientación 5′→3′.
    pub primer_index: usize,

    /// Posición sobre la plantilla, base 0.
    pub reference_pos: usize,

    pub primer_base: char,

    pub reference_base: char,
}

impl From<&Mismatch> for MismatchRecord {
    fn from(mismatch: &Mismatch) -> Self {
        Self {
            primer_index: mismatch.primer_index,
            reference_pos: mismatch.reference_pos,
            primer_base: mismatch.primer_base,
            reference_base: mismatch.reference_base,
        }
    }
}

/// Copia persistente de los criterios de aceptación utilizados.
///
/// Es una estructura independiente de [`PcrOptions`] para que un cambio
/// de valores por defecto no reinterprete sesiones antiguas.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PcrParameters {
    pub max_mismatches: usize,

    pub three_prime_window: usize,

    pub max_three_prime_mismatches: Option<usize>,

    pub require_exact_three_prime_end: bool,

    pub min_product: usize,

    pub max_product: usize,

    pub circular_products: bool,
}

impl From<&PcrOptions> for PcrParameters {
    fn from(options: &PcrOptions) -> Self {
        Self {
            max_mismatches: options.max_mismatches,
            three_prime_window: options.three_prime_window,
            max_three_prime_mismatches: options.max_three_prime_mismatches,
            require_exact_three_prime_end: options.require_exact_three_prime_end,
            min_product: options.min_product,
            max_product: options.max_product,
            circular_products: options.circular_products,
        }
    }
}

/// Huella FNV-1a de 64 bits de una secuencia, en hexadecimal.
///
/// Conserva mayúsculas y minúsculas para distinguir plantillas que solo
/// difieren en el caso.
pub fn fingerprint(residues: &str) -> String {
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;

    for byte in residues.as_bytes() {
        hash ^= u64::from(*byte);
        hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }

    format!("{hash:016x}")
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::analysis::pcr;
    use crate::analysis::tm::TmParams;
    use crate::model::{SeqKind, Sequence};

    fn template() -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = "Template".to_owned();
        sequence.residues = "AAAACCCCGGGG".to_owned();

        sequence
    }

    fn primer(name: &str, sequence: &str, tail_len: usize) -> Primer {
        Primer {
            name: name.to_owned(),
            sequence: sequence.to_owned(),
            tail_len,
            color: None,
        }
    }

    fn sample() -> PcrProvenance {
        let template = template();

        let forward = primer("F", "CCCC", 0);
        let reverse = primer("R", "CCCC", 0);

        let options = PcrOptions {
            min_product: 1,
            ..PcrOptions::default()
        };

        let product = pcr::simulate(
            &template,
            &forward,
            &reverse,
            &TmParams::default(),
            &options,
        )
        .unwrap()
        .into_iter()
        .find(|product| product.accepted())
        .expect("accepted product");

        PcrProvenance::from_product(&template, None, &forward, &reverse, &product, &options)
            .expect("accepted product provenance")
    }

    #[test]
    fn from_product_records_sites_and_parameters() {
        let provenance = sample();

        assert_eq!(provenance.template.name, "Template");
        assert_eq!(provenance.template.length, 12);
        assert_eq!(provenance.template.topology, Topology::Linear);
        assert_eq!(provenance.template.source, None);
        assert_eq!(provenance.template.fingerprint, fingerprint("AAAACCCCGGGG"),);

        assert_eq!(provenance.forward.site_start, Some(4));
        assert_eq!(provenance.forward.site_direction, Some(Strand::Forward));
        assert_eq!(provenance.reverse.site_start, Some(8));
        assert_eq!(provenance.reverse.site_direction, Some(Strand::Reverse));

        assert!(provenance.forward.mismatches.is_empty());
        assert!(provenance.reverse.mismatches.is_empty());

        assert_eq!(provenance.product_len, 8);
        assert_eq!(provenance.parameters.min_product, 1);
        assert_eq!(provenance.parameters.max_product, 5_000);

        assert!(!provenance.created_at.is_empty());
        assert!(!provenance.application.is_empty());
    }

    #[test]
    fn parameters_mirror_the_options() {
        let options = PcrOptions {
            max_mismatches: 2,
            three_prime_window: 4,
            max_three_prime_mismatches: None,
            require_exact_three_prime_end: false,
            min_product: 100,
            max_product: 900,
            circular_products: true,
        };

        let parameters = PcrParameters::from(&options);

        assert_eq!(parameters.max_mismatches, 2);
        assert_eq!(parameters.three_prime_window, 4);
        assert_eq!(parameters.max_three_prime_mismatches, None);
        assert!(!parameters.require_exact_three_prime_end);
        assert_eq!(parameters.min_product, 100);
        assert_eq!(parameters.max_product, 900);
        assert!(parameters.circular_products);
    }

    #[test]
    fn provenance_serializes_with_a_method_tag() {
        let provenance = Provenance::Pcr(sample());

        let json = serde_json::to_string(&provenance).unwrap();

        assert!(json.contains("\"method\":\"pcr\""));

        let restored: Provenance = serde_json::from_str(&json).unwrap();

        assert_eq!(restored, provenance);
    }

    #[test]
    fn unknown_methods_are_tolerated() {
        let restored: Provenance = serde_json::from_str(r#"{"method":"ligation"}"#).unwrap();

        assert_eq!(restored, Provenance::Unknown);

        let json = serde_json::to_string(&Provenance::Unknown).unwrap();

        assert_eq!(json, r#"{"method":"unknown"}"#);
    }

    #[test]
    fn from_product_rejects_a_rejected_candidate() {
        let template = template();

        let forward = primer("F", "CCCC", 0);
        let reverse = primer("R", "CCCC", 0);

        let options = PcrOptions {
            min_product: 100,
            ..PcrOptions::default()
        };

        let products = pcr::simulate(
            &template,
            &forward,
            &reverse,
            &TmParams::default(),
            &options,
        )
        .unwrap();

        let rejected = products
            .iter()
            .find(|product| !product.accepted())
            .expect("rejected candidate");

        assert!(
            PcrProvenance::from_product(&template, None, &forward, &reverse, rejected, &options,)
                .is_err(),
        );
    }

    #[test]
    fn fingerprint_depends_on_the_residues() {
        assert_eq!(fingerprint("ACGT"), fingerprint("ACGT"));
        assert_ne!(fingerprint("ACGT"), fingerprint("acgt"));
        assert_ne!(fingerprint("ACGT"), fingerprint("ACGA"));
        assert_eq!(fingerprint("ACGT").len(), 16);
        assert!(fingerprint("ACGT").chars().all(|c| c.is_ascii_hexdigit()));
    }
}
