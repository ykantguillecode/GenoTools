//! Procedencia de los documentos creados por el programa.
//!
//! La procedencia es contenido persistente: se guarda en `DocumentData`,
//! se serializa en las sesiones `.grsx` y se muestra en los informes.
//! Las sesiones anteriores, sin este campo, siguen siendo válidas.

use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

use serde::{Deserialize, Serialize};

use crate::analysis::anneal::Mismatch;
use crate::analysis::overlap::{
    Assembly, AssemblyFragment, AssemblyOptions, HomologyMethod, JunctionKind, Orientation,
};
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

    Overlap(OverlapProvenance),

    Cloning(CloningProvenance),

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
            return Err(tr!(
                "The history of a rejected product cannot be recorded.",
                "No se puede registrar la procedencia de un producto no aceptado."
            )
            .to_owned());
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

/// Clonación por restricción y ligación que produjo el documento.
///
/// No lleva campo `method`: la etiqueta de [`Provenance`] ya se llama así y
/// chocaría al serializar.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CloningProvenance {
    pub created_at: String,

    pub application: String,

    pub vector: CloningPartRef,

    pub inserts: Vec<CloningPartRef>,

    pub junctions: Vec<JunctionRef>,

    pub product_len: usize,

    pub topology: Topology,

    /// Rasgos que no caben en el producto (cortados por un sitio).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub dropped_features: Vec<String>,

    /// Protocolo concreto (`GOLDEN_GATE`); `None` en la clonación por restricción clásica.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub protocol: Option<String>,
}

/// Valor de `CloningProvenance::protocol` para los productos Golden Gate.
pub const GOLDEN_GATE: &str = "golden_gate";

/// Valor de `CloningProvenance::protocol` (gateway_bp).
pub const GATEWAY_BP: &str = "gateway_bp";

/// Valor de `CloningProvenance::protocol` (gateway_lr).
pub const GATEWAY_LR: &str = "gateway_lr";

/// Valor de `CloningProvenance::protocol` (ta).
pub const TA: &str = "ta";

/// Valor de `CloningProvenance::protocol` (gc).
pub const GC: &str = "gc";

/// Valor de `CloningProvenance::protocol` (topo_ta).
pub const TOPO_TA: &str = "topo_ta";

/// Valor de `CloningProvenance::protocol` (topo_directional).
pub const TOPO_DIRECTIONAL: &str = "topo_directional";

/// Valor de `CloningProvenance::protocol` (topo_blunt).
pub const TOPO_BLUNT: &str = "topo_blunt";

/// Parte (vector o inserto) usada en una clonación.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CloningPartRef {
    pub name: String,

    pub topology: Topology,

    pub length: usize,

    #[serde(default)]
    pub source: Option<PathBuf>,

    pub fingerprint: String,

    /// Nombres de las enzimas usadas para cortar la parte.
    pub enzymes: Vec<String>,

    pub fragment_start: usize,

    pub fragment_len: usize,

    pub orientation: Orientation,
}

/// Unión entre dos fragmentos en el producto.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct JunctionRef {
    pub position: usize,

    /// Extremo ligado, p. ej. «5' AATT» o «blunt».
    pub end: String,

    /// Enzimas de ambos lados, p. ej. «EcoRI/EcoRI».
    pub enzymes: String,
}

/// Datos de un ensamblaje por solapamiento que produjo el documento.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct OverlapProvenance {
    pub created_at: String,

    pub application: String,

    /// Fragmentos en el orden y la orientación usados.
    pub fragments: Vec<OverlapFragmentRef>,

    pub parameters: OverlapParameters,

    pub product_len: usize,

    /// Primers externos elegidos para amplificar el producto final.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub external_primers: Option<OverlapExternalPrimers>,

    /// Uniones creadas con un solapamiento tomado del fragmento izquierdo.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub designed_junctions: Vec<OverlapDesignedJunction>,
}

impl OverlapProvenance {
    /// Construye la procedencia a partir de un ensamblaje válido.
    pub fn from_assembly(
        fragments: &[AssemblyFragment<'_>],
        sources: &[Option<PathBuf>],
        assembly: &Assembly,
        options: &AssemblyOptions,
    ) -> Result<Self, String> {
        if fragments.len() < 2 {
            return Err(tr!(
                "An assembly needs at least two fragments to record its history.",
                "Un ensamblaje necesita al menos dos fragmentos para registrar su procedencia."
            )
            .to_owned());
        }

        if fragments.len() != sources.len() {
            return Err(tr!(
                "Each fragment needs a source reference, even an empty one.",
                "Cada fragmento necesita una referencia de origen, aunque sea vacía."
            )
            .to_owned());
        }

        if assembly.placements.len() != fragments.len()
            || assembly.junctions.len() + 1 != fragments.len() + usize::from(assembly.circular)
        {
            return Err(tr!(
                "The assembly does not match the list of fragments provided.",
                "El ensamblaje no coincide con la lista de fragmentos proporcionada."
            )
            .to_owned());
        }

        let mut references = Vec::with_capacity(fragments.len());

        for (index, fragment) in fragments.iter().enumerate() {
            let placement = assembly.placements.get(index).ok_or_else(|| {
                tr!(
                    "A fragment position is missing from the assembly.",
                    "Falta la posición de un fragmento en el ensamblaje."
                )
                .to_owned()
            })?;

            if placement.input != index || placement.orientation != fragment.orientation {
                return Err(tr!(
                    "The assembly does not match the order or orientation of the fragments.",
                    "El ensamblaje no coincide con el orden o la orientación de los fragmentos."
                )
                .to_owned());
            }

            references.push(OverlapFragmentRef {
                name: fragment.sequence.name.clone(),
                topology: fragment.sequence.topology,
                length: fragment.sequence.len(),
                source: sources[index].clone(),
                fingerprint: fingerprint(&fragment.sequence.residues),
                orientation: fragment.orientation,
                overlap_with_previous: placement.overlap_with_previous,
            });
        }

        let mut designed_junctions = Vec::new();

        for junction in &assembly.junctions {
            if junction.kind != JunctionKind::Designed {
                continue;
            }

            let sequence = assembly
                .residues
                .get(junction.product_start..junction.product_end)
                .ok_or_else(|| {
                    tr!(
                        "A designed junction has no valid coordinates.",
                        "Una unión diseñada no tiene coordenadas válidas."
                    )
                    .to_owned()
                })?
                .to_owned();

            designed_junctions.push(OverlapDesignedJunction {
                left: junction.left,
                right: junction.right,
                overlap_len: junction.overlap_len,
                sequence,
            });
        }

        Ok(Self {
            created_at: utc_timestamp(),

            application: env!("CARGO_PKG_VERSION").to_owned(),

            fragments: references,

            parameters: OverlapParameters::from(options),

            product_len: assembly.len(),

            external_primers: None,

            designed_junctions,
        })
    }
}

/// Unión creada a partir de un solapamiento tomado del fragmento izquierdo.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct OverlapDesignedJunction {
    pub left: usize,

    pub right: usize,

    pub overlap_len: usize,

    /// Secuencia del solapamiento en orientación del producto.
    pub sequence: String,
}

/// Par de primers externos del producto ensamblado.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct OverlapExternalPrimers {
    pub forward: OverlapExternalPrimerRef,

    pub reverse: OverlapExternalPrimerRef,
}

/// Referencia persistente a un primer externo y su sitio en el producto.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct OverlapExternalPrimerRef {
    pub name: String,

    pub sequence: String,

    pub tail_len: usize,

    /// Documento del que se eligió el primer.
    pub document: String,

    #[serde(default)]
    pub source: Option<PathBuf>,

    pub site_start: usize,

    pub site_direction: Strand,
}

impl OverlapExternalPrimerRef {
    pub fn new(
        primer: &Primer,
        document: String,
        source: Option<PathBuf>,
        site_start: usize,
        site_direction: Strand,
    ) -> Self {
        Self {
            name: primer.name.clone(),
            sequence: primer.sequence.clone(),
            tail_len: primer.tail_len,
            document,
            source,
            site_start,
            site_direction,
        }
    }
}

/// Referencia persistente a un fragmento de un ensamblaje.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct OverlapFragmentRef {
    pub name: String,

    pub topology: Topology,

    pub length: usize,

    #[serde(default)]
    pub source: Option<PathBuf>,

    pub fingerprint: String,

    pub orientation: Orientation,

    /// Solapamiento compartido con el fragmento anterior.
    pub overlap_with_previous: usize,
}

/// Copia persistente de las opciones de ensamblaje.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct OverlapParameters {
    pub min_overlap: usize,

    pub max_overlap: usize,

    #[serde(default)]
    pub circular: bool,

    #[serde(default)]
    pub method: HomologyMethod,
}

impl From<&AssemblyOptions> for OverlapParameters {
    fn from(options: &AssemblyOptions) -> Self {
        Self {
            min_overlap: options.min_overlap,
            max_overlap: options.max_overlap,
            circular: options.circular,
            method: options.method,
        }
    }
}

/// Documento del que deriva otro: la referencia guardada y, si se conoce, su `uid`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ParentRef {
    /// Identidad del documento padre; `None` si no estaba abierto al crear el producto.
    #[serde(default)]
    pub uid: Option<String>,

    pub reference: TemplateRef,

    /// Nodo frontera tras recortar el historial.
    #[serde(default)]
    pub trimmed: bool,
}

/// Identificador único de un documento: marca de tiempo, contador de proceso y contenido.
///
/// El contador evita colisiones al duplicar un documento dentro del mismo segundo.
pub fn new_uid(residues: &str) -> String {
    static COUNTER: AtomicU64 = AtomicU64::new(0);

    let n = COUNTER.fetch_add(1, Ordering::Relaxed);

    fingerprint(&format!("{}|{n}|{residues}", utc_timestamp()))
}

/// Nombre en inglés de la operación; se traduce al mostrarlo.
pub fn operation_label(p: &Provenance) -> &'static str {
    match p {
        Provenance::Pcr(_) => "PCR",
        Provenance::Overlap(_) => "Overlap assembly",
        Provenance::Cloning(c) => match c.protocol.as_deref() {
            Some(GOLDEN_GATE) => "Golden Gate",
            Some(GATEWAY_BP | GATEWAY_LR) => "Gateway BP/LR",
            Some(TA | GC) => "TA/GC cloning",
            Some(TOPO_TA | TOPO_DIRECTIONAL | TOPO_BLUNT) => "TOPO cloning",
            _ => "Restriction cloning",
        },
        Provenance::Unknown => "Unknown",
    }
}

/// Marca temporal de creación; vacía si la operación es desconocida.
pub fn created_at(p: &Provenance) -> &str {
    match p {
        Provenance::Pcr(v) => &v.created_at,
        Provenance::Overlap(v) => &v.created_at,
        Provenance::Cloning(v) => &v.created_at,
        Provenance::Unknown => "",
    }
}

/// Padres deducidos solo de la procedencia (sin `uid`).
pub fn parent_refs(p: &Provenance) -> Vec<ParentRef> {
    let parent = |reference: TemplateRef| ParentRef {
        uid: None,
        reference,
        trimmed: false,
    };

    match p {
        Provenance::Pcr(v) => vec![parent(v.template.clone())],
        Provenance::Overlap(v) => v
            .fragments
            .iter()
            .map(|f| {
                parent(TemplateRef {
                    name: f.name.clone(),
                    topology: f.topology,
                    length: f.length,
                    source: f.source.clone(),
                    fingerprint: f.fingerprint.clone(),
                })
            })
            .collect(),
        Provenance::Cloning(v) => std::iter::once(&v.vector)
            .chain(&v.inserts)
            .map(|f| {
                parent(TemplateRef {
                    name: f.name.clone(),
                    topology: f.topology,
                    length: f.length,
                    source: f.source.clone(),
                    fingerprint: f.fingerprint.clone(),
                })
            })
            .collect(),
        Provenance::Unknown => Vec::new(),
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
    fn overlap_provenance_records_method_and_topology() {
        let options = AssemblyOptions {
            circular: true,
            method: HomologyMethod::InFusion,
            ..Default::default()
        };
        let parameters = OverlapParameters::from(&options);

        assert!(parameters.circular);
        assert_eq!(parameters.method, HomologyMethod::InFusion);
    }

    #[test]
    fn overlap_parameters_without_method_fields_load_as_gibson_linear() {
        let parameters: OverlapParameters =
            serde_json::from_str(r#"{"min_overlap":4,"max_overlap":12}"#).unwrap();

        assert!(!parameters.circular);
        assert_eq!(parameters.method, HomologyMethod::Gibson);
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

    fn cloning_sample() -> CloningProvenance {
        let part = |name: &str, enzymes: &[&str]| CloningPartRef {
            name: name.into(),
            topology: Topology::Linear,
            length: 40,
            source: Some(PathBuf::from("/tmp/p.gb")),
            fingerprint: fingerprint(name),
            enzymes: enzymes.iter().map(|e| e.to_string()).collect(),
            fragment_start: 6,
            fragment_len: 30,
            orientation: Orientation::Reverse,
        };

        CloningProvenance {
            created_at: "2026-01-01T00:00:00Z".into(),
            application: "0.1.0".into(),
            vector: part("vec", &["EcoRI", "BamHI"]),
            inserts: vec![part("ins", &["EcoRI", "BamHI"])],
            junctions: vec![JunctionRef {
                position: 10,
                end: "5' AATT".into(),
                enzymes: "EcoRI/EcoRI".into(),
            }],
            product_len: 70,
            topology: Topology::Circular,
            dropped_features: vec!["across-cut".into()],
            protocol: None,
        }
    }

    #[test]
    fn cloning_provenance_round_trips_through_json() {
        let provenance = Provenance::Cloning(cloning_sample());

        let json = serde_json::to_string(&provenance).unwrap();

        assert!(json.contains("\"method\":\"cloning\""));

        let restored: Provenance = serde_json::from_str(&json).unwrap();

        assert_eq!(restored, provenance);
    }

    #[test]
    fn golden_gate_provenance_round_trips_through_json() {
        let mut c = cloning_sample();
        c.protocol = Some(GOLDEN_GATE.into());
        let provenance = Provenance::Cloning(c);
        let json = serde_json::to_string(&provenance).unwrap();
        assert!(json.contains("\"protocol\":\"golden_gate\""), "{json}");
        let restored: Provenance = serde_json::from_str(&json).unwrap();
        assert_eq!(restored, provenance);
    }

    #[test]
    fn gateway_provenance_round_trips_through_json() {
        for protocol in [GATEWAY_BP, GATEWAY_LR] {
            let mut c = cloning_sample();
            c.protocol = Some(protocol.into());
            c.vector.enzymes.clear();
            let provenance = Provenance::Cloning(c);
            let json = serde_json::to_string(&provenance).unwrap();
            assert!(
                json.contains(&format!("\"protocol\":\"{protocol}\"")),
                "{json}"
            );
            assert_eq!(
                serde_json::from_str::<Provenance>(&json).unwrap(),
                provenance
            );
        }
    }

    #[test]
    fn overhang_provenance_round_trips_through_json() {
        for protocol in [TA, GC, TOPO_TA, TOPO_DIRECTIONAL, TOPO_BLUNT] {
            let mut c = cloning_sample();
            c.protocol = Some(protocol.into());
            let provenance = Provenance::Cloning(c);
            let json = serde_json::to_string(&provenance).unwrap();
            assert!(
                json.contains(&format!("\"protocol\":\"{protocol}\"")),
                "{json}"
            );
            assert_eq!(
                serde_json::from_str::<Provenance>(&json).unwrap(),
                provenance
            );
        }
    }

    #[test]
    fn cloning_provenance_without_protocol_still_loads() {
        let json = serde_json::to_string(&Provenance::Cloning(cloning_sample())).unwrap();
        assert!(!json.contains("protocol"), "{json}");
        let restored: Provenance = serde_json::from_str(&json).unwrap();
        match restored {
            Provenance::Cloning(c) => assert_eq!(c.protocol, None),
            other => panic!("{other:?}"),
        }
    }

    #[test]
    fn unknown_cloning_method_loads_as_unknown() {
        // No hay campo `method` libre: la etiqueta es el método.
        let restored: Provenance =
            serde_json::from_str(r#"{"method":"golden_gate","vector":{}}"#).unwrap();

        assert_eq!(restored, Provenance::Unknown);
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

    fn overlap_fragment(name: &str, residues: &str) -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.name = name.to_owned();
        sequence.residues = residues.to_owned();

        sequence
    }

    #[test]
    fn from_assembly_records_fragments_in_order() {
        let left = overlap_fragment("Left", "AAAACCCCGGGG");
        let right = overlap_fragment("Right", "TTTTAAAACCCC");

        let fragments = [
            crate::analysis::overlap::AssemblyFragment::forward(&left),
            crate::analysis::overlap::AssemblyFragment::reverse(&right),
        ];

        let options = crate::analysis::overlap::AssemblyOptions {
            min_overlap: 4,
            max_overlap: 12,
            ..Default::default()
        };

        let assembly =
            crate::analysis::overlap::assemble(&fragments, &options).expect("overlap assembly");

        let sources = [Some(PathBuf::from("/tmp/left.gb")), None];

        let provenance =
            OverlapProvenance::from_assembly(&fragments, &sources, &assembly, &options)
                .expect("overlap provenance");

        assert_eq!(provenance.product_len, 20);
        assert_eq!(provenance.fragments.len(), 2);
        assert_eq!(provenance.fragments[0].name, "Left");
        assert_eq!(provenance.fragments[0].length, 12);
        assert_eq!(
            provenance.fragments[0].source,
            Some(PathBuf::from("/tmp/left.gb"))
        );
        assert_eq!(provenance.fragments[0].orientation, Orientation::Forward);
        assert_eq!(provenance.fragments[0].overlap_with_previous, 0);
        assert_eq!(provenance.fragments[1].name, "Right");
        assert_eq!(provenance.fragments[1].orientation, Orientation::Reverse);
        assert_eq!(provenance.fragments[1].overlap_with_previous, 4);
        assert_eq!(provenance.parameters.min_overlap, 4);
        assert_eq!(provenance.parameters.max_overlap, 12);
    }

    #[test]
    fn from_designed_assembly_records_the_designed_junctions() {
        let left = overlap_fragment("Left", "AAAACCCCGGGG");
        let right = overlap_fragment("Right", "TTTTAAAA");

        let fragments = [
            crate::analysis::overlap::AssemblyFragment::forward(&left),
            crate::analysis::overlap::AssemblyFragment::forward(&right),
        ];

        let options = crate::analysis::overlap::AssemblyOptions {
            min_overlap: 4,
            max_overlap: 12,
            ..Default::default()
        };

        let assembly =
            crate::analysis::overlap::assemble_designed(&fragments, 4).expect("designed assembly");

        let provenance =
            OverlapProvenance::from_assembly(&fragments, &[None, None], &assembly, &options)
                .expect("designed provenance");

        assert_eq!(
            provenance.designed_junctions,
            vec![OverlapDesignedJunction {
                left: 0,
                right: 1,
                overlap_len: 4,
                sequence: "GGGG".to_owned(),
            }],
        );
        assert_eq!(provenance.product_len, 20);
        assert_eq!(provenance.fragments[1].overlap_with_previous, 4);
    }

    #[test]
    fn from_assembly_rejects_mismatched_sources() {
        let left = overlap_fragment("Left", "AAAACCCCGGGG");
        let right = overlap_fragment("Right", "GGGGTTTTAAAA");

        let fragments = [
            crate::analysis::overlap::AssemblyFragment::forward(&left),
            crate::analysis::overlap::AssemblyFragment::forward(&right),
        ];

        let options = crate::analysis::overlap::AssemblyOptions {
            min_overlap: 4,
            max_overlap: 12,
            ..Default::default()
        };

        let assembly =
            crate::analysis::overlap::assemble(&fragments, &options).expect("overlap assembly");

        assert!(
            OverlapProvenance::from_assembly(&fragments, &[None], &assembly, &options,).is_err(),
        );
    }

    #[test]
    fn overlap_provenance_serializes_with_a_method_tag() {
        let left = overlap_fragment("Left", "AAAACCCCGGGG");
        let right = overlap_fragment("Right", "GGGGTTTTAAAA");

        let fragments = [
            crate::analysis::overlap::AssemblyFragment::forward(&left),
            crate::analysis::overlap::AssemblyFragment::forward(&right),
        ];

        let options = crate::analysis::overlap::AssemblyOptions {
            min_overlap: 4,
            max_overlap: 12,
            ..Default::default()
        };

        let assembly =
            crate::analysis::overlap::assemble(&fragments, &options).expect("overlap assembly");

        let provenance = Provenance::Overlap(
            OverlapProvenance::from_assembly(&fragments, &[None, None], &assembly, &options)
                .expect("overlap provenance"),
        );

        let json = serde_json::to_string(&provenance).unwrap();

        assert!(json.contains("\"method\":\"overlap\""));

        let restored: Provenance = serde_json::from_str(&json).unwrap();

        assert_eq!(restored, provenance);
    }

    #[test]
    fn uid_differs_for_documents_created_in_the_same_second() {
        assert_ne!(new_uid("ACGT"), new_uid("ACGT"));
    }

    #[test]
    fn parent_refs_cover_every_cloning_part() {
        let mut c = cloning_sample();
        let mut second = c.inserts[0].clone();
        second.name = "ins2".into();
        second.fingerprint = fingerprint("ins2");
        c.inserts.push(second);

        let refs = parent_refs(&Provenance::Cloning(c));
        let names: Vec<_> = refs.iter().map(|r| r.reference.name.as_str()).collect();

        assert_eq!(names, ["vec", "ins", "ins2"]);
        assert!(refs.iter().all(|r| r.uid.is_none() && !r.trimmed));
        assert_eq!(refs[1].reference.fingerprint, fingerprint("ins"));

        let pcr = parent_refs(&Provenance::Pcr(sample()));
        assert_eq!(pcr.len(), 1);
        assert_eq!(pcr[0].reference.name, "Template");

        assert!(parent_refs(&Provenance::Unknown).is_empty());
    }

    #[test]
    fn operation_label_names_each_protocol() {
        let label = |protocol: Option<&str>| {
            let mut c = cloning_sample();
            c.protocol = protocol.map(str::to_owned);
            operation_label(&Provenance::Cloning(c))
        };

        assert_eq!(label(None), "Restriction cloning");
        assert_eq!(label(Some(GOLDEN_GATE)), "Golden Gate");
        assert_eq!(label(Some(GATEWAY_BP)), "Gateway BP/LR");
        assert_eq!(label(Some(GATEWAY_LR)), "Gateway BP/LR");
        assert_eq!(label(Some(TA)), "TA/GC cloning");
        assert_eq!(label(Some(GC)), "TA/GC cloning");
        assert_eq!(label(Some(TOPO_TA)), "TOPO cloning");
        assert_eq!(label(Some(TOPO_DIRECTIONAL)), "TOPO cloning");
        assert_eq!(label(Some(TOPO_BLUNT)), "TOPO cloning");
        assert_eq!(operation_label(&Provenance::Pcr(sample())), "PCR");
        assert_eq!(operation_label(&Provenance::Unknown), "Unknown");
        assert_eq!(created_at(&Provenance::Unknown), "");
        assert!(!created_at(&Provenance::Pcr(sample())).is_empty());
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
