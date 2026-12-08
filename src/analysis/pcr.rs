//! Simulación de PCR clásica.
//!
//! La búsqueda de sitios reutiliza `anneal` con un margen de diferencias
//! mayor que el aceptado: un sitio aproximado se muestra, pero solo se
//! acepta como producto si cumple [`PcrOptions`].
//!
//! Coordenadas base 0. Los intervalos son semiabiertos `[start, end)`.
//! La secuencia del producto es la hebra superior, desde el extremo 5′
//! del primer directo hasta el extremo 5′ del primer inverso, incluidas
//! ambas colas 5′. La cola del primer inverso aparece como complemento
//! inverso en el extremo 3′ del producto.
//!
//! Nunca se simula más de una vuelta de una plantilla circular.

use std::ops::Range;

use crate::analysis::anneal::{self, AnnealMatch, BindingSite, MatchOptions, Mismatch};
use crate::analysis::iupac::revcomp;
use crate::analysis::tm::{self, TmParams};
use crate::model::primer::Primer;
use crate::model::{Feature, SeqKind, Sequence, Strand, Topology, keeps_feature};

/// Número máximo de parejas de sitios que se evalúan en una simulación.
const MAX_PAIR_COMPARISONS: usize = 20_000;

/// Diferencias adicionales que se buscan para poder mostrar sitios
/// descartados por los criterios de aceptación.
const SEARCH_MISMATCH_SLACK: usize = 1;

/// Límite absoluto de la búsqueda aproximada.
const MAX_SEARCH_MISMATCHES: usize = 3;

// ---------- Opciones ----------

/// Criterios de aceptación de un producto de PCR.
///
/// Son independientes de las opciones de visualización de sitios de la
/// pestaña Primers: un sitio aproximado puede mostrarse y, a la vez, no
/// aceptarse como producto.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PcrOptions {
    /// Diferencias admitidas en cada región de unión.
    pub max_mismatches: usize,

    /// Bases terminales 3′ que se contabilizan como zona 3′.
    pub three_prime_window: usize,

    /// Límite de diferencias en la zona 3′. `None` no limita.
    pub max_three_prime_mismatches: Option<usize>,

    /// Exige que la última base 3′ de cada primer coincida.
    pub require_exact_three_prime_end: bool,

    /// Longitud mínima del producto, incluidas las colas 5′.
    pub min_product: usize,

    /// Longitud máxima del producto, incluidas las colas 5′.
    pub max_product: usize,

    /// Permite productos que cruzan el origen de una plantilla circular.
    pub circular_products: bool,
}

impl Default for PcrOptions {
    fn default() -> Self {
        Self {
            max_mismatches: 0,
            three_prime_window: 5,
            max_three_prime_mismatches: Some(0),
            require_exact_three_prime_end: true,
            min_product: 50,
            max_product: 5_000,
            circular_products: false,
        }
    }
}

// ---------- Motivos de rechazo ----------

/// Motivo por el que una pareja de sitios no se acepta como producto.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RejectReason {
    /// Las regiones de unión se solapan o no se enfrentan correctamente.
    OverlappingPrimers,

    /// El producto saldría del extremo de una plantilla lineal.
    CrossesTemplateEnd,

    /// El producto daría más de una vuelta a una plantilla circular.
    SpansMoreThanTemplate,

    /// El producto cruza el origen y la opción está desactivada.
    WrapsOriginNotAllowed,

    /// Hay más diferencias de las admitidas en la región de unión.
    TooManyMismatches { found: usize, allowed: usize },

    /// Hay más diferencias de las admitidas en la zona 3′.
    ThreePrimeMismatches { found: usize, allowed: usize },

    /// La base 3′ terminal no coincide.
    InexactThreePrimeEnd,

    /// El producto es más corto que el mínimo configurado.
    ProductTooShort { len: usize, min: usize },

    /// El producto es más largo que el máximo configurado.
    ProductTooLong { len: usize, max: usize },
}

impl std::fmt::Display for RejectReason {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::OverlappingPrimers => formatter.write_str(tr!(
                "binding regions overlap",
                "las regiones de unión se solapan"
            )),

            Self::CrossesTemplateEnd => formatter.write_str(tr!(
                "product runs past the end of a linear template",
                "el producto cruza el final de una plantilla lineal"
            )),

            Self::SpansMoreThanTemplate => formatter.write_str(tr!(
                "product would go more than once around the template",
                "el producto daría más de una vuelta a la plantilla"
            )),

            Self::WrapsOriginNotAllowed => formatter.write_str(tr!(
                "product crosses the origin and that option is off",
                "el producto cruza el origen y la opción está desactivada"
            )),

            Self::TooManyMismatches { found, allowed } => formatter.write_str(&trn!(
                *found,
                "{found} mismatch in the binding region, {allowed} allowed",
                "{found} mismatches in the binding region, {allowed} allowed",
                "hay {found} desapareamiento en la unión y se admiten {allowed}",
                "hay {found} desapareamientos en la unión y se admiten {allowed}"
            )),

            Self::ThreePrimeMismatches { found, allowed } => formatter.write_str(&trn!(
                *found,
                "{found} mismatch in the 3′ end, {allowed} allowed",
                "{found} mismatches in the 3′ end, {allowed} allowed",
                "hay {found} desapareamiento en la zona 3′ y se admiten {allowed}",
                "hay {found} desapareamientos en la zona 3′ y se admiten {allowed}"
            )),

            Self::InexactThreePrimeEnd => formatter.write_str(tr!(
                "3′ terminal base does not match",
                "la base 3′ terminal no coincide"
            )),

            Self::ProductTooShort { len, min } => formatter.write_str(&trf!(
                "product is {len} bp and the minimum is {min}",
                "el producto mide {len} pb y el mínimo es {min}"
            )),

            Self::ProductTooLong { len, max } => formatter.write_str(&trf!(
                "product is {len} bp and the maximum is {max}",
                "el producto mide {len} pb y el máximo es {max}"
            )),
        }
    }
}

// ---------- Productos ----------

/// Pareja de sitios evaluada, con el producto que generaría.
///
/// Las parejas rechazadas se devuelven igualmente para que la interfaz
/// pueda explicar por qué no se aceptan. Solo las que tienen
/// `rejection == None` son productos válidos.
#[derive(Clone, Debug, PartialEq)]
pub struct PcrProduct {
    /// Secuencia de la hebra superior, con las dos colas 5′.
    ///
    /// Es `None` cuando la pareja no permite construir un producto
    /// (solapamiento, cruce del final o más de una vuelta).
    pub sequence: Option<String>,

    /// Inicio del producto sobre la plantilla, base 0.
    pub template_start: usize,

    /// Longitud ocupada sobre la plantilla, sin contar las colas.
    pub span_len: usize,

    /// Suma de las dos colas 5′.
    pub tail_len: usize,

    /// El producto cruza el origen de una plantilla circular.
    pub wraps: bool,

    pub forward_site: BindingSite,
    pub reverse_site: BindingSite,

    /// Diferencias del primer directo, de 5′ a 3′.
    pub forward_mismatches: Vec<Mismatch>,

    /// Diferencias del primer inverso, de 5′ a 3′.
    pub reverse_mismatches: Vec<Mismatch>,

    /// Anotaciones de la plantilla recortadas al producto.
    pub features: Vec<Feature>,

    /// Motivo de rechazo, si la pareja no se acepta.
    pub rejection: Option<RejectReason>,

    /// Tm de la región de unión del primer directo.
    pub tm_forward: Option<f64>,

    /// Tm de la región de unión del primer inverso.
    pub tm_reverse: Option<f64>,

    /// Avisos para el documento que se cree a partir del producto.
    pub warnings: Vec<String>,
}

impl PcrProduct {
    pub fn accepted(&self) -> bool {
        self.rejection.is_none()
    }

    /// Longitud completa del producto, incluidas las colas 5′.
    pub fn product_len(&self) -> usize {
        self.tail_len + self.span_len
    }

    /// Diferencias totales en las dos regiones de unión.
    pub fn total_mismatches(&self) -> usize {
        self.forward_mismatches.len() + self.reverse_mismatches.len()
    }

    /// Diferencias del primer directo dentro de la zona 3′.
    pub fn forward_three_prime_mismatches(&self, window: usize) -> usize {
        three_prime_mismatch_count(&self.forward_mismatches, self.forward_site.len, window)
    }

    /// Diferencias del primer inverso dentro de la zona 3′.
    pub fn reverse_three_prime_mismatches(&self, window: usize) -> usize {
        three_prime_mismatch_count(&self.reverse_mismatches, self.reverse_site.len, window)
    }
}

// ---------- Errores ----------

/// Errores de entrada de la simulación.
///
/// Que una pareja no produzca un producto no es un error: se devuelve
/// una lista vacía o una pareja con `rejection`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PcrError {
    NotDna,

    EmptyTemplate,

    NonAsciiTemplate,

    PrimerTooShort { name: String, binding_len: usize },

    InvalidPrimer { name: String },

    InvalidOptions { message: String },

    TooManyCandidates { pairs: usize },
}

impl std::fmt::Display for PcrError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NotDna => formatter.write_str(tr!("PCR is only available for DNA", "la PCR solo está disponible para ADN")),

            Self::EmptyTemplate => formatter.write_str(tr!("the template is empty", "la plantilla está vacía")),

            Self::NonAsciiTemplate => {
                formatter.write_str(tr!("the template contains non-ASCII characters", "la plantilla contiene caracteres no ASCII"))
            }

            Self::PrimerTooShort { name, binding_len } => formatter.write_str(&trn!(*binding_len, "primer “{name}” has a {binding_len}-base binding region; at least 2 are required", "primer “{name}” has a {binding_len}-base binding region; at least 2 are required", "el primer «{name}» tiene una región de unión de {binding_len} base; se requieren al menos 2", "el primer «{name}» tiene una región de unión de {binding_len} bases; se requieren al menos 2")),

Self::InvalidPrimer { name } => formatter.write_str(&trf!("primer “{name}” may only contain A, C, G and T in the binding region", "el primer «{name}» solo puede contener A, C, G y T en la región de unión")),

Self::InvalidOptions { message } => {
                formatter.write_str(&trf!("invalid PCR options: {message}", "opciones de PCR no válidas: {message}"))
            }

            Self::TooManyCandidates { pairs } => formatter.write_str(&trf!("the simulation would produce {pairs} site pairs; lower the mismatch tolerance or narrow the primers", "la simulación produciría {pairs} parejas de sitios; reduce la tolerancia de desapareamientos o acota los primers")),
        }
    }
}

impl std::error::Error for PcrError {}

// ---------- Simulación ----------

/// Evalúa todas las parejas de sitios de los dos primers.
///
/// Devuelve las parejas aceptadas primero, ordenadas por número de
/// diferencias y longitud; después las rechazadas. La plantilla y los
/// primers no se modifican.
pub fn simulate(
    template: &Sequence,
    forward: &Primer,
    reverse: &Primer,
    reaction: &TmParams,
    options: &PcrOptions,
) -> Result<Vec<PcrProduct>, PcrError> {
    validate_options(options)?;

    if template.kind != SeqKind::Dna {
        return Err(PcrError::NotDna);
    }

    if !template.residues.is_ascii() {
        return Err(PcrError::NonAsciiTemplate);
    }

    if template.is_empty() {
        return Err(PcrError::EmptyTemplate);
    }

    validate_primer(forward)?;
    validate_primer(reverse)?;

    // La búsqueda es más permisiva que la aceptación: así se pueden
    // mostrar sitios descartados por diferencias o por la zona 3′.
    let search = MatchOptions {
        max_mismatches: options
            .max_mismatches
            .saturating_add(SEARCH_MISMATCH_SLACK)
            .min(MAX_SEARCH_MISMATCHES),
        three_prime_window: options.three_prime_window,
        max_three_prime_mismatches: None,
    };

    let forward_hits = anneal::find_matches(template, forward.binding_region(), &search);
    let reverse_hits = anneal::find_matches(template, reverse.binding_region(), &search);

    let pairs = forward_hits
        .len()
        .checked_mul(reverse_hits.len())
        .ok_or(PcrError::TooManyCandidates { pairs: usize::MAX })?;

    if pairs > MAX_PAIR_COMPARISONS {
        return Err(PcrError::TooManyCandidates { pairs });
    }

    let tm_forward = tm::tm(forward.binding_region(), reaction);
    let tm_reverse = tm::tm(reverse.binding_region(), reaction);

    let mut products = Vec::new();

    for forward_hit in forward_hits
        .iter()
        .filter(|hit| hit.site.direction == Strand::Forward)
    {
        for reverse_hit in reverse_hits
            .iter()
            .filter(|hit| hit.site.direction == Strand::Reverse)
        {
            products.push(build_product(
                template,
                forward,
                reverse,
                forward_hit,
                reverse_hit,
                tm_forward,
                tm_reverse,
                options,
            ));
        }
    }

    products.sort_by(compare_products);

    Ok(products)
}

fn validate_options(options: &PcrOptions) -> Result<(), PcrError> {
    if options.min_product == 0 || options.min_product > options.max_product {
        return Err(PcrError::InvalidOptions {
            message: tr!(
                "minimum product size must be positive and not exceed the maximum",
                "el tamaño mínimo del producto debe ser positivo y no superar el máximo"
            )
            .to_owned(),
        });
    }

    Ok(())
}

fn validate_primer(primer: &Primer) -> Result<(), PcrError> {
    if !primer.sequence.is_ascii() {
        return Err(PcrError::InvalidPrimer {
            name: primer.name.clone(),
        });
    }

    let binding = primer.binding_region();

    if binding.len() < 2 {
        return Err(PcrError::PrimerTooShort {
            name: primer.name.clone(),
            binding_len: binding.len(),
        });
    }

    if !binding
        .bytes()
        .all(|base| matches!(base.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
    {
        return Err(PcrError::InvalidPrimer {
            name: primer.name.clone(),
        });
    }

    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn build_product(
    template: &Sequence,
    forward: &Primer,
    reverse: &Primer,
    forward_hit: &AnnealMatch,
    reverse_hit: &AnnealMatch,
    tm_forward: Option<f64>,
    tm_reverse: Option<f64>,
    options: &PcrOptions,
) -> PcrProduct {
    let n = template.len();
    let circular = template.topology == Topology::Circular;
    let forward_site = &forward_hit.site;
    let reverse_site = &reverse_hit.site;

    // Posición del sitio inverso respecto al inicio del producto.
    let relative_reverse = (reverse_site.start + n - forward_site.start) % n;
    let span = relative_reverse + reverse_site.len;
    let end = forward_site.start + span;
    let wraps = end > n;

    let mut product = PcrProduct {
        sequence: None,

        template_start: forward_site.start,
        span_len: span,
        tail_len: forward.tail().len() + reverse.tail().len(),
        wraps,

        forward_site: forward_site.clone(),
        reverse_site: reverse_site.clone(),

        forward_mismatches: forward_hit.mismatches.clone(),
        reverse_mismatches: reverse_hit.mismatches.clone(),

        features: Vec::new(),

        rejection: None,

        tm_forward,
        tm_reverse,

        warnings: Vec::new(),
    };

    // Sin geometría no hay producto que construir.
    if relative_reverse < forward_site.len {
        product.rejection = Some(RejectReason::OverlappingPrimers);

        return product;
    }

    if !circular && end > n {
        product.rejection = Some(RejectReason::CrossesTemplateEnd);

        return product;
    }

    if circular {
        if span > n {
            product.rejection = Some(RejectReason::SpansMoreThanTemplate);

            return product;
        }

        if wraps && !options.circular_products {
            product.rejection = Some(RejectReason::WrapsOriginNotAllowed);

            return product;
        }
    }

    // A partir de aquí el producto puede construirse aunque no se acepte.
    let span_sequence = span_sequence(&template.residues, forward_site.start, span, wraps);

    let mut sequence =
        String::with_capacity(forward.tail().len() + span_sequence.len() + reverse.tail().len());

    sequence.push_str(forward.tail());
    sequence.push_str(&span_sequence);
    sequence.push_str(&revcomp(reverse.tail()));

    product.features = map_features(&template.features, n, forward_site.start, span, circular);

    // The product starts with the forward tail, before the template window.
    let shift = forward.tail().len();

    for range in product.features.iter_mut().flat_map(|f| &mut f.ranges) {
        *range = range.start + shift..range.end + shift;
    }

    product.sequence = Some(sequence);

    apply_acceptance(&mut product, forward, reverse, options);

    product
}

/// Aplica los criterios de aceptación que no dependen de la geometría.
///
/// Se conserva el primer motivo encontrado para que la interfaz muestre
/// una explicación estable.
fn apply_acceptance(
    product: &mut PcrProduct,
    forward: &Primer,
    reverse: &Primer,
    options: &PcrOptions,
) {
    let found = product
        .forward_mismatches
        .len()
        .max(product.reverse_mismatches.len());

    if product.rejection.is_none() && found > options.max_mismatches {
        product.rejection = Some(RejectReason::TooManyMismatches {
            found,
            allowed: options.max_mismatches,
        });
    }

    if product.rejection.is_none()
        && let Some(allowed) = options.max_three_prime_mismatches
    {
        let found = three_prime_mismatch_count(
            &product.forward_mismatches,
            product.forward_site.len,
            options.three_prime_window,
        )
        .max(three_prime_mismatch_count(
            &product.reverse_mismatches,
            product.reverse_site.len,
            options.three_prime_window,
        ));

        if found > allowed {
            product.rejection = Some(RejectReason::ThreePrimeMismatches { found, allowed });
        }
    }

    if product.rejection.is_none()
        && options.require_exact_three_prime_end
        && (has_terminal_mismatch(&product.forward_mismatches, forward.binding_len())
            || has_terminal_mismatch(&product.reverse_mismatches, reverse.binding_len()))
    {
        product.rejection = Some(RejectReason::InexactThreePrimeEnd);
    }

    if product.rejection.is_none() {
        let len = product.product_len();

        if len < options.min_product {
            product.rejection = Some(RejectReason::ProductTooShort {
                len,
                min: options.min_product,
            });
        } else if len > options.max_product {
            product.rejection = Some(RejectReason::ProductTooLong {
                len,
                max: options.max_product,
            });
        }
    }

    if !product.forward_mismatches.is_empty() {
        product.warnings.push(trn!(
            product.forward_mismatches.len(),
            "Forward primer “{}” bound with {} mismatch.",
            "Forward primer “{}” bound with {} mismatches.",
            "El primer directo «{}» se unió con {} desapareamiento.",
            "El primer directo «{}» se unió con {} desapareamientos.",
            forward.name,
            product.forward_mismatches.len()
        ));
    }

    if !product.reverse_mismatches.is_empty() {
        product.warnings.push(trn!(
            product.reverse_mismatches.len(),
            "Reverse primer “{}” bound with {} mismatch.",
            "Reverse primer “{}” bound with {} mismatches.",
            "El primer inverso «{}» se unió con {} desapareamiento.",
            "El primer inverso «{}» se unió con {} desapareamientos.",
            reverse.name,
            product.reverse_mismatches.len()
        ));
    }

    if product.wraps {
        product.warnings.push(
            tr!(
                "The product crosses the origin of the circular template.",
                "El producto cruza el origen de la plantilla circular."
            )
            .to_owned(),
        );
    }

    if let Some(reason) = &product.rejection {
        product
            .warnings
            .push(trf!("Not accepted: {reason}.", "No aceptado: {reason}."));
    }
}

/// Diferencias situadas en la zona 3′ de la región de unión.
///
/// `anneal` cuenta la misma zona al buscar; aquí se recalcula sobre las
/// diferencias devueltas para no depender de esa configuración.
fn three_prime_mismatch_count(mismatches: &[Mismatch], binding_len: usize, window: usize) -> usize {
    let window = window.min(binding_len);
    let start = binding_len - window;

    mismatches
        .iter()
        .filter(|mismatch| mismatch.primer_index >= start)
        .count()
}

fn has_terminal_mismatch(mismatches: &[Mismatch], binding_len: usize) -> bool {
    binding_len > 0
        && mismatches
            .iter()
            .any(|mismatch| mismatch.primer_index + 1 == binding_len)
}

/// Copia la parte de la plantilla que ocupa el producto.
fn span_sequence(residues: &str, start: usize, span: usize, wraps: bool) -> String {
    if wraps {
        let mut sequence = String::with_capacity(span);

        sequence.push_str(&residues[start..]);
        sequence.push_str(&residues[..span - (residues.len() - start)]);

        sequence
    } else {
        residues[start..start + span].to_owned()
    }
}

/// Reubica las anotaciones en coordenadas del producto.
///
/// Las anotaciones parcialmente contenidas se recortan. Las que cruzan
/// el origen respecto al inicio del producto se dividen en dos rangos.
fn map_features(
    features: &[Feature],
    template_len: usize,
    start: usize,
    span: usize,
    circular: bool,
) -> Vec<Feature> {
    let window_end = start + span;
    let copies: usize = if circular { 2 } else { 1 };

    let mut mapped = Vec::new();

    for feature in features {
        let mut ranges: Vec<Range<usize>> = Vec::new();

        for range in &feature.ranges {
            if range.end < range.start {
                continue;
            }

            for copy in 0..copies {
                let offset = copy * template_len;

                let lo = range.start.saturating_add(offset).max(start);
                let hi = range.end.saturating_add(offset).min(window_end);

                if lo < hi || (range.is_empty() && lo == hi) {
                    ranges.push(lo - start..hi - start);

                    // A full turn reaches an insertion at its start twice.
                    if range.is_empty() {
                        break;
                    }
                }
            }
        }

        ranges.sort_by_key(|range| (range.start, range.end));

        let mut merged: Vec<Range<usize>> = Vec::new();

        for range in ranges {
            if let Some(last) = merged.last_mut()
                && range.start <= last.end
                && last.start != last.end
            {
                last.end = last.end.max(range.end);

                continue;
            }

            merged.push(range);
        }

        if keeps_feature(&feature.ranges, &merged) {
            mapped.push(Feature {
                ranges: merged,
                ..feature.clone()
            });
        }
    }

    mapped
}

fn compare_products(first: &PcrProduct, second: &PcrProduct) -> std::cmp::Ordering {
    first
        .rejection
        .is_some()
        .cmp(&second.rejection.is_some())
        .then_with(|| first.total_mismatches().cmp(&second.total_mismatches()))
        .then_with(|| first.span_len.cmp(&second.span_len))
        .then_with(|| first.template_start.cmp(&second.template_start))
        .then_with(|| first.reverse_site.start.cmp(&second.reverse_site.start))
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::model::Strand;

    const TEMPLATE: &str = "AGCTTGACCTGATCGTACGATCGGATCCAGT";

    fn sequence(residues: &str, topology: Topology) -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.residues = residues.to_owned();
        sequence.topology = topology;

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

    fn permissive() -> PcrOptions {
        PcrOptions {
            min_product: 1,
            max_product: 10_000,
            ..PcrOptions::default()
        }
    }

    fn default_reaction() -> TmParams {
        TmParams::default()
    }

    #[test]
    fn exact_linear_pair_yields_the_expected_product() {
        let template = sequence(TEMPLATE, Topology::Linear);

        let forward = primer("F", "AGCTTG", 0);
        let reverse = primer("R", "GTACGA", 0);

        let products = simulate(
            &template,
            &forward,
            &reverse,
            &default_reaction(),
            &permissive(),
        )
        .unwrap();

        assert_eq!(products.len(), 1);

        let product = &products[0];

        assert!(product.accepted(), "{:?}", product.rejection);

        assert_eq!(product.sequence.as_deref(), Some("AGCTTGACCTGATCGTAC"),);

        assert_eq!(product.template_start, 0);
        assert_eq!(product.span_len, 18);
        assert_eq!(product.tail_len, 0);
        assert_eq!(product.product_len(), 18);
        assert!(!product.wraps);

        assert_eq!(product.forward_site.direction, Strand::Forward);
        assert_eq!(product.reverse_site.direction, Strand::Reverse);
        assert_eq!(product.reverse_site.start, 12);

        assert!(product.forward_mismatches.is_empty());
        assert!(product.reverse_mismatches.is_empty());

        assert!(product.tm_forward.is_some());
        assert!(product.tm_reverse.is_some());
    }

    #[test]
    fn tails_are_added_and_the_reverse_tail_is_reverse_complemented() {
        let template = sequence("AAAACCCCGGGG", Topology::Linear);

        let forward = primer("F", "AAACCCC", 3);
        let reverse = primer("R", "TTTCCCC", 3);

        let products = simulate(
            &template,
            &forward,
            &reverse,
            &default_reaction(),
            &permissive(),
        )
        .unwrap();

        let product = products
            .iter()
            .find(|product| product.accepted())
            .expect("accepted product");

        assert_eq!(product.sequence.as_deref(), Some("AAACCCCGGGGAAA"));
        assert_eq!(product.tail_len, 6);
        assert_eq!(product.span_len, 8);
        assert_eq!(product.product_len(), 14);
    }

    #[test]
    fn five_prime_mismatch_is_accepted_when_allowed() {
        let template = sequence(TEMPLATE, Topology::Linear);

        let forward = primer("F", "CGCTTG", 0);
        let reverse = primer("R", "GTACGA", 0);

        let options = PcrOptions {
            max_mismatches: 1,
            ..permissive()
        };

        let products = simulate(&template, &forward, &reverse, &default_reaction(), &options)
            .expect("simulation");

        let product = products
            .iter()
            .find(|product| product.template_start == 0 && product.span_len == 18)
            .expect("site at the template start");

        assert!(product.accepted(), "{:?}", product.rejection);
        assert_eq!(product.forward_mismatches.len(), 1);
        assert_eq!(product.forward_mismatches[0].primer_index, 0);

        // El producto copia la base de la plantilla, no la del primer.
        assert_eq!(product.sequence.as_deref(), Some("AGCTTGACCTGATCGTAC"));
    }

    #[test]
    fn zero_mismatch_option_rejects_an_approximate_site() {
        let template = sequence(TEMPLATE, Topology::Linear);

        let forward = primer("F", "CGCTTG", 0);
        let reverse = primer("R", "GTACGA", 0);

        let products = simulate(
            &template,
            &forward,
            &reverse,
            &default_reaction(),
            &permissive(),
        )
        .unwrap();

        let product = products
            .iter()
            .find(|product| product.template_start == 0 && product.span_len == 18)
            .expect("site at the template start");

        assert_eq!(
            product.rejection,
            Some(RejectReason::TooManyMismatches {
                found: 1,
                allowed: 0,
            }),
        );

        // El producto se construye igualmente para poder previsualizarlo.
        assert!(product.sequence.is_some());
    }

    #[test]
    fn three_prime_mismatch_is_rejected_by_the_default_protection() {
        let template = sequence(TEMPLATE, Topology::Linear);

        let forward = primer("F", "AGCTTA", 0);
        let reverse = primer("R", "GTACGA", 0);

        let options = PcrOptions {
            max_mismatches: 1,
            ..permissive()
        };

        let products = simulate(&template, &forward, &reverse, &default_reaction(), &options)
            .expect("simulation");

        let product = products
            .iter()
            .find(|product| product.template_start == 0 && product.span_len == 18)
            .expect("site at the template start");

        assert_eq!(
            product.rejection,
            Some(RejectReason::ThreePrimeMismatches {
                found: 1,
                allowed: 0,
            }),
        );

        assert_eq!(product.forward_three_prime_mismatches(5), 1);
        assert_eq!(product.reverse_three_prime_mismatches(5), 0);
        assert_eq!(product.forward_three_prime_mismatches(0), 0);
    }

    #[test]
    fn inexact_three_prime_end_is_an_explicit_option() {
        let template = sequence(TEMPLATE, Topology::Linear);

        let forward = primer("F", "AGCTTA", 0);
        let reverse = primer("R", "GTACGA", 0);

        let strict = PcrOptions {
            max_mismatches: 1,
            max_three_prime_mismatches: None,
            require_exact_three_prime_end: true,
            ..permissive()
        };

        let products = simulate(&template, &forward, &reverse, &default_reaction(), &strict)
            .expect("simulation");

        let product = products
            .iter()
            .find(|product| product.template_start == 0 && product.span_len == 18)
            .expect("site at the template start");

        assert_eq!(product.rejection, Some(RejectReason::InexactThreePrimeEnd));

        let relaxed = PcrOptions {
            max_mismatches: 1,
            max_three_prime_mismatches: None,
            require_exact_three_prime_end: false,
            ..permissive()
        };

        let products = simulate(&template, &forward, &reverse, &default_reaction(), &relaxed)
            .expect("simulation");

        let product = products
            .iter()
            .find(|product| product.template_start == 0 && product.span_len == 18)
            .expect("site at the template start");

        assert!(product.accepted(), "{:?}", product.rejection);

        // La base 3′ del producto es la de la plantilla.
        assert_eq!(product.sequence.as_deref(), Some("AGCTTGACCTGATCGTAC"));
    }

    #[test]
    fn product_size_limits_are_applied() {
        let template = sequence(TEMPLATE, Topology::Linear);

        let forward = primer("F", "AGCTTG", 0);
        let reverse = primer("R", "GTACGA", 0);

        let too_short = PcrOptions {
            min_product: 19,
            ..permissive()
        };

        let products = simulate(
            &template,
            &forward,
            &reverse,
            &default_reaction(),
            &too_short,
        )
        .unwrap();

        assert_eq!(
            products[0].rejection,
            Some(RejectReason::ProductTooShort { len: 18, min: 19 }),
        );

        assert!(products[0].sequence.is_some());

        let too_long = PcrOptions {
            max_product: 17,
            ..permissive()
        };

        let products = simulate(
            &template,
            &forward,
            &reverse,
            &default_reaction(),
            &too_long,
        )
        .unwrap();

        assert_eq!(
            products[0].rejection,
            Some(RejectReason::ProductTooLong { len: 18, max: 17 }),
        );
    }

    #[test]
    fn circular_product_across_the_origin_is_opt_in() {
        let template = sequence("AAAACCCC", Topology::Circular);

        let forward = primer("F", "CCCC", 0);
        let reverse = primer("R", "TTTT", 0);

        let strict = simulate(
            &template,
            &forward,
            &reverse,
            &default_reaction(),
            &permissive(),
        )
        .expect("simulation");

        assert!(strict.iter().all(|product| !product.accepted()));

        assert!(
            strict
                .iter()
                .any(|product| { product.rejection == Some(RejectReason::WrapsOriginNotAllowed) })
        );

        let relaxed = PcrOptions {
            circular_products: true,
            ..permissive()
        };

        let products = simulate(&template, &forward, &reverse, &default_reaction(), &relaxed)
            .expect("simulation");

        let product = products
            .iter()
            .find(|product| product.accepted())
            .expect("accepted circular product");

        assert_eq!(product.sequence.as_deref(), Some("CCCCAAAA"));
        assert_eq!(product.template_start, 4);
        assert_eq!(product.span_len, 8);
        assert!(product.wraps);
    }

    #[test]
    fn features_are_remapped_and_clipped() {
        let mut template = sequence("AAAACCCCGGGG", Topology::Linear);

        template.features = vec![
            feature("inside", crate::model::single_range(4..8), Strand::Forward),
            feature("after", crate::model::single_range(8..12), Strand::Forward),
            feature("partial", crate::model::single_range(2..6), Strand::Forward),
            feature("outside", crate::model::single_range(0..2), Strand::Forward),
            feature(
                "reverse",
                crate::model::single_range(6..10),
                Strand::Reverse,
            ),
        ];

        template.features[0]
            .qualifiers
            .push(("label".to_owned(), "inside".to_owned()));

        let forward = primer("F", "CCCC", 0);
        let reverse = primer("R", "CCCC", 0);

        let products = simulate(
            &template,
            &forward,
            &reverse,
            &default_reaction(),
            &permissive(),
        )
        .unwrap();

        let product = products
            .iter()
            .find(|product| product.accepted())
            .expect("accepted product");

        assert_eq!(product.sequence.as_deref(), Some("CCCCGGGG"));
        assert_eq!(product.template_start, 4);

        let find = |name: &str| {
            product
                .features
                .iter()
                .find(|feature| feature.name == name)
                .unwrap_or_else(|| panic!("feature {name}"))
        };

        assert_eq!(find("inside").ranges, crate::model::single_range(0..4));
        assert_eq!(find("after").ranges, crate::model::single_range(4..8));
        assert_eq!(find("partial").ranges, crate::model::single_range(0..2));
        assert_eq!(find("reverse").ranges, crate::model::single_range(2..6));
        assert_eq!(find("reverse").strand, Strand::Reverse);
        assert_eq!(find("inside").qualifier("label"), Some("inside"));

        assert!(
            product
                .features
                .iter()
                .all(|feature| feature.name != "outside")
        );

        assert_eq!(product.features.len(), 4);
    }

    #[test]
    fn features_split_across_the_circular_origin_are_remapped() {
        let mut template = sequence("AAAACCCC", Topology::Circular);

        template.features = vec![
            feature("origin", crate::model::single_range(0..4), Strand::Forward),
            feature("inside", crate::model::single_range(6..8), Strand::Forward),
            feature(
                "next-turn",
                crate::model::single_range(0..2),
                Strand::Forward,
            ),
            feature("split", crate::model::single_range(2..6), Strand::Forward),
            feature("adjacent", vec![6..8, 0..2], Strand::Forward),
        ];

        let forward = primer("F", "CCCC", 0);
        let reverse = primer("R", "TTTT", 0);

        let options = PcrOptions {
            circular_products: true,
            ..permissive()
        };

        let products = simulate(&template, &forward, &reverse, &default_reaction(), &options)
            .expect("simulation");

        let product = products
            .iter()
            .find(|product| product.accepted())
            .expect("accepted circular product");

        let find = |name: &str| {
            product
                .features
                .iter()
                .find(|feature| feature.name == name)
                .unwrap_or_else(|| panic!("feature {name}"))
        };

        assert_eq!(find("origin").ranges, crate::model::single_range(4..8));
        assert_eq!(find("inside").ranges, crate::model::single_range(2..4));
        assert_eq!(find("next-turn").ranges, crate::model::single_range(4..6));
        assert_eq!(find("split").ranges, vec![0..2, 6..8]);
        assert_eq!(find("adjacent").ranges, crate::model::single_range(2..6));
    }

    #[test]
    fn primers_facing_away_from_a_linear_template_are_rejected() {
        let template = sequence("AAAACCCCGGGG", Topology::Linear);

        let forward = primer("F", "CCCC", 0);
        let reverse = primer("R", "TTTT", 0);

        let products = simulate(
            &template,
            &forward,
            &reverse,
            &default_reaction(),
            &permissive(),
        )
        .unwrap();

        assert!(!products.is_empty());

        assert!(
            products
                .iter()
                .all(|product| product.rejection == Some(RejectReason::CrossesTemplateEnd))
        );

        assert!(products.iter().all(|product| product.sequence.is_none()));
    }

    #[test]
    fn overlapping_binding_sites_are_rejected() {
        let template = sequence("AAAACCCC", Topology::Circular);

        let forward = primer("F", "CCCC", 0);
        let reverse = primer("R", "GG", 0);

        let products = simulate(
            &template,
            &forward,
            &reverse,
            &default_reaction(),
            &permissive(),
        )
        .unwrap();

        assert!(!products.is_empty());
        assert!(products.iter().all(|product| !product.accepted()));

        assert!(
            products
                .iter()
                .any(|product| product.rejection == Some(RejectReason::OverlappingPrimers))
        );
    }

    #[test]
    fn a_product_spanning_more_than_one_turn_is_rejected() {
        let template = sequence("GAAAC", Topology::Circular);

        let forward = primer("F", "GA", 0);
        let reverse = primer("R", "TCG", 0);

        let products = simulate(
            &template,
            &forward,
            &reverse,
            &default_reaction(),
            &permissive(),
        )
        .unwrap();

        assert!(products.iter().all(|product| !product.accepted()));

        assert!(
            products
                .iter()
                .any(|product| product.rejection == Some(RejectReason::SpansMoreThanTemplate))
        );
    }

    #[test]
    fn a_forward_primer_with_only_reverse_sites_gives_no_products() {
        let template = sequence("GAAAC", Topology::Linear);

        let forward = primer("F", "GTT", 0);
        let reverse = primer("R", "TTTT", 0);

        let products = simulate(
            &template,
            &forward,
            &reverse,
            &default_reaction(),
            &permissive(),
        )
        .unwrap();

        assert!(products.is_empty());
    }

    #[test]
    fn invalid_inputs_are_reported() {
        let dna = sequence("ACGT", Topology::Linear);

        let forward = primer("F", "ACG", 0);
        let reverse = primer("R", "CGT", 0);

        let options = permissive();

        let mut protein = dna.clone();
        protein.kind = SeqKind::Protein;

        assert_eq!(
            simulate(&protein, &forward, &reverse, &default_reaction(), &options),
            Err(PcrError::NotDna),
        );

        let empty = sequence("", Topology::Linear);

        assert_eq!(
            simulate(&empty, &forward, &reverse, &default_reaction(), &options),
            Err(PcrError::EmptyTemplate),
        );

        let short = primer("F", "A", 0);

        assert_eq!(
            simulate(&dna, &short, &reverse, &default_reaction(), &options),
            Err(PcrError::PrimerTooShort {
                name: "F".to_owned(),
                binding_len: 1,
            }),
        );

        let ambiguous = primer("F", "ACGN", 0);

        assert_eq!(
            simulate(&dna, &ambiguous, &reverse, &default_reaction(), &options),
            Err(PcrError::InvalidPrimer {
                name: "F".to_owned(),
            }),
        );

        let non_ascii = sequence("ACGT€", Topology::Linear);

        assert_eq!(
            simulate(
                &non_ascii,
                &forward,
                &reverse,
                &default_reaction(),
                &options
            ),
            Err(PcrError::NonAsciiTemplate),
        );

        let invalid = PcrOptions {
            min_product: 10,
            max_product: 5,
            ..permissive()
        };

        assert!(matches!(
            simulate(&dna, &forward, &reverse, &default_reaction(), &invalid),
            Err(PcrError::InvalidOptions { .. }),
        ));
    }

    #[test]
    fn the_template_is_not_modified() {
        let mut template = sequence(TEMPLATE, Topology::Linear);

        template.features = vec![feature(
            "gene",
            crate::model::single_range(4..12),
            Strand::Forward,
        )];

        let original = template.clone();

        let forward = primer("F", "AGCTTG", 0);
        let reverse = primer("R", "GTACGA", 0);

        simulate(
            &template,
            &forward,
            &reverse,
            &default_reaction(),
            &permissive(),
        )
        .unwrap();

        assert_eq!(template, original);
    }

    #[test]
    fn simulation_is_deterministic_and_lists_accepted_products_first() {
        let template = sequence("ACGTACGTACGTACGTACGT", Topology::Linear);

        let forward = primer("F", "ACGT", 0);
        let reverse = primer("R", "ACGT", 0);

        let first = simulate(
            &template,
            &forward,
            &reverse,
            &default_reaction(),
            &permissive(),
        )
        .expect("simulation");

        let second = simulate(
            &template,
            &forward,
            &reverse,
            &default_reaction(),
            &permissive(),
        )
        .expect("simulation");

        assert_eq!(first, second);
        assert!(first.iter().any(|product| product.accepted()));

        assert!(
            first
                .windows(2)
                .all(|pair| pair[0].rejection.is_some() <= pair[1].rejection.is_some())
        );

        // La búsqueda permite un margen, pero nunca acepta más
        // diferencias de las configuradas.
        assert!(
            first
                .iter()
                .filter(|product| product.accepted())
                .all(|product| product.total_mismatches() == 0)
        );
    }

    fn feature(name: &str, ranges: Vec<Range<usize>>, strand: Strand) -> Feature {
        Feature {
            name: name.to_owned(),
            kind: "misc_feature".to_owned(),
            strand,
            ranges,
            qualifiers: Vec::new(),
        }
    }

    #[test]
    fn products_keep_insertion_features() {
        let mut insertion = Feature {
            name: "ins".to_owned(),
            kind: "variation".to_owned(),
            strand: Strand::Forward,
            ranges: crate::model::single_range(5..5),
            qualifiers: Vec::new(),
        };
        insertion.ranges.push(6..8);

        let mapped = map_features(&[insertion], 20, 2, 10, false);

        assert_eq!(mapped[0].ranges, vec![3..3, 4..6]);
    }

    #[test]
    fn full_turn_products_list_an_insertion_once() {
        let insertion = feature("ins", crate::model::single_range(3..3), Strand::Forward);

        let mapped = map_features(&[insertion], 10, 3, 10, true);

        assert_eq!(mapped[0].ranges, crate::model::single_range(0..0));
    }

    #[test]
    fn products_drop_features_left_with_only_insertions() {
        let lost = feature("lost", vec![3..3, 12..15], Strand::Forward);

        assert_eq!(map_features(&[lost], 20, 2, 8, false), Vec::new());
    }

    #[test]
    fn insertions_do_not_stop_parts_from_merging() {
        for (middle, last) in [(3..3, 4..8), (5..5, 5..8)] {
            let parts = feature("f", vec![0..5, middle, last], Strand::Forward);

            let mapped = map_features(&[parts], 20, 0, 10, false);

            assert_eq!(mapped[0].ranges, crate::model::single_range(0..8));
        }
    }

    #[test]
    fn product_features_are_shifted_by_the_forward_tail() {
        let mut template = sequence("AAAACCCCGGGG", Topology::Linear);
        template.features = vec![feature(
            "g",
            crate::model::single_range(8..12),
            Strand::Forward,
        )];

        let products = simulate(
            &template,
            &primer("F", "TTTCCCC", 3),
            &primer("R", "CCCC", 0),
            &default_reaction(),
            &permissive(),
        )
        .unwrap();
        let product = products.iter().find(|product| product.accepted()).unwrap();

        let range = product.features[0].ranges[0].clone();
        assert_eq!(&product.sequence.as_deref().unwrap()[range], "GGGG");
    }
}
