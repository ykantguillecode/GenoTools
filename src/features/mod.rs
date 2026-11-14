//! Biblioteca de features comunes y búsqueda de coincidencias.

pub mod library;
pub mod matcher;

pub use library::{FeatureLibrary, FeatureLibraryEntry, FeatureType};
#[cfg(test)]
pub use matcher::scan;
pub use matcher::{FeatureMatch, MatchOptions};
