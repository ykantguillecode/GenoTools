use std::collections::HashSet;
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

use serde::{Deserialize, Deserializer, Serialize, Serializer};

use crate::model::{Feature, Strand};

const BUNDLED_LIBRARY: &str = include_str!("../../assets/features/common_features.json");

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FeatureType {
    Promoter,
    Terminator,
    RibosomeBindingSite,
    OriginOfReplication,
    AntibioticResistance,
    SelectableMarker,
    FusionTag,
    SignalPeptide,
    Enhancer,
    Insulator,
    Other(String),
}

impl FeatureType {
    pub fn label(&self) -> &str {
        match self {
            Self::Promoter => "Promoter",
            Self::Terminator => "Terminator",
            Self::RibosomeBindingSite => "Ribosome binding site",
            Self::OriginOfReplication => "Origin of replication",
            Self::AntibioticResistance => "Antibiotic resistance",
            Self::SelectableMarker => "Selectable marker",
            Self::FusionTag => "Fusion tag",
            Self::SignalPeptide => "Signal peptide",
            Self::Enhancer => "Enhancer",
            Self::Insulator => "Insulator",
            Self::Other(value) => value,
        }
    }

    pub fn genbank_kind(&self) -> &'static str {
        match self {
            Self::Promoter => "promoter",
            Self::Terminator => "terminator",
            Self::RibosomeBindingSite => "RBS",
            Self::OriginOfReplication => "rep_origin",
            Self::AntibioticResistance | Self::SelectableMarker | Self::FusionTag => "CDS",
            Self::SignalPeptide => "sig_peptide",
            Self::Enhancer | Self::Insulator => "regulatory",
            Self::Other(_) => "misc_feature",
        }
    }

    fn from_label(label: &str) -> Self {
        match label {
            "Promoter" => Self::Promoter,
            "Terminator" => Self::Terminator,
            "RibosomeBindingSite" | "Ribosome binding site" => Self::RibosomeBindingSite,
            "OriginOfReplication" | "Origin of replication" => Self::OriginOfReplication,
            "AntibioticResistance" | "Antibiotic resistance" => Self::AntibioticResistance,
            "SelectableMarker" | "Selectable marker" => Self::SelectableMarker,
            "FusionTag" | "Fusion tag" => Self::FusionTag,
            "SignalPeptide" | "Signal peptide" => Self::SignalPeptide,
            "Enhancer" => Self::Enhancer,
            "Insulator" => Self::Insulator,
            other => Self::Other(other.to_owned()),
        }
    }
}

impl Serialize for FeatureType {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        serializer.serialize_str(match self {
            Self::Promoter => "Promoter",
            Self::Terminator => "Terminator",
            Self::RibosomeBindingSite => "RibosomeBindingSite",
            Self::OriginOfReplication => "OriginOfReplication",
            Self::AntibioticResistance => "AntibioticResistance",
            Self::SelectableMarker => "SelectableMarker",
            Self::FusionTag => "FusionTag",
            Self::SignalPeptide => "SignalPeptide",
            Self::Enhancer => "Enhancer",
            Self::Insulator => "Insulator",
            Self::Other(value) => value,
        })
    }
}

impl<'de> Deserialize<'de> for FeatureType {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        let label = String::deserialize(deserializer)?;
        Ok(Self::from_label(&label))
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct FeatureLibraryEntry {
    pub name: String,

    #[serde(rename = "type")]
    pub feature_type: FeatureType,

    pub sequence: String,

    #[serde(default)]
    pub description: String,

    #[serde(default)]
    pub source: String,

    #[serde(default)]
    pub tags: Vec<String>,
}

impl FeatureLibraryEntry {
    pub fn normalized_sequence(&self) -> String {
        normalize_sequence(&self.sequence)
    }

    pub fn annotation(&self, ranges: Vec<Range<usize>>, strand: Strand) -> Feature {
        let mut qualifiers = vec![("label".to_owned(), self.name.clone())];

        if !self.description.trim().is_empty() {
            qualifiers.push(("note".to_owned(), self.description.clone()));
        }

        if !self.source.trim().is_empty() {
            qualifiers.push(("source".to_owned(), self.source.clone()));
        }

        Feature {
            name: self.name.clone(),
            kind: self.feature_type.genbank_kind().to_owned(),
            strand,
            ranges,
            qualifiers,
        }
    }
}

/// Problema al leer la biblioteca. Guarda los datos, no el texto: `FeatureLibrary::shared()`
/// vive todo el proceso y el idioma puede cambiar, así que se traduce al mostrarlo.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum LibraryWarning {
    Bundled { error: String },
    UserFile { path: PathBuf, error: String },
}

impl std::fmt::Display for LibraryWarning {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&match self {
            Self::Bundled { error } => trf!(
                "Could not read the bundled library: {error}",
                "No se pudo leer la biblioteca incluida: {error}"
            ),
            Self::UserFile { path, error } => trf!(
                "Could not read {}: {error}",
                "No se pudo leer {}: {error}",
                path.display()
            ),
        })
    }
}

pub struct FeatureLibrary {
    entries: Vec<FeatureLibraryEntry>,
    warnings: Vec<LibraryWarning>,
}

impl FeatureLibrary {
    pub fn load() -> Self {
        let mut library = Self {
            entries: Vec::new(),
            warnings: Vec::new(),
        };

        match serde_json::from_str::<Vec<FeatureLibraryEntry>>(BUNDLED_LIBRARY) {
            Ok(entries) => library.entries.extend(entries),
            Err(error) => library.warnings.push(LibraryWarning::Bundled {
                error: error.to_string(),
            }),
        }

        // Los tests no leen la configuración real del usuario.
        #[cfg(not(any(test, feature = "test-support")))]
        if let Some(directory) = crate::config::config_path("features") {
            library.load_directory(&directory);
        }

        let mut seen = HashSet::new();
        library.entries.retain_mut(|entry| {
            entry.sequence = entry.normalized_sequence();
            entry.name = entry.name.trim().to_owned();
            entry.description = entry.description.trim().to_owned();
            entry.source = entry.source.trim().to_owned();
            entry.tags = entry
                .tags
                .iter()
                .map(|tag| tag.trim().to_owned())
                .filter(|tag| !tag.is_empty())
                .collect();

            if entry.name.is_empty() || entry.sequence.is_empty() {
                return false;
            }

            seen.insert((entry.name.clone(), entry.sequence.clone()))
        });

        library.entries.sort_by(|left, right| {
            left.feature_type
                .label()
                .cmp(right.feature_type.label())
                .then_with(|| left.name.cmp(&right.name))
        });

        library
    }

    #[cfg_attr(any(test, feature = "test-support"), allow(dead_code))]
    fn load_directory(&mut self, directory: &Path) {
        let Ok(read_dir) = std::fs::read_dir(directory) else {
            return;
        };

        for entry in read_dir.flatten() {
            let path = entry.path();

            if path.extension().and_then(|extension| extension.to_str()) != Some("json") {
                continue;
            }

            match std::fs::read_to_string(&path)
                .map_err(|error| error.to_string())
                .and_then(|text| {
                    serde_json::from_str::<Vec<FeatureLibraryEntry>>(&text)
                        .map_err(|error| error.to_string())
                }) {
                Ok(entries) => self.entries.extend(entries),
                Err(error) => self.warnings.push(LibraryWarning::UserFile { path, error }),
            }
        }
    }

    pub fn shared() -> &'static Self {
        static LIBRARY: OnceLock<FeatureLibrary> = OnceLock::new();
        LIBRARY.get_or_init(Self::load)
    }

    pub fn entries(&self) -> &[FeatureLibraryEntry] {
        &self.entries
    }

    pub fn warnings(&self) -> &[LibraryWarning] {
        &self.warnings
    }

    pub fn types(&self) -> Vec<String> {
        let mut types: Vec<String> = self
            .entries
            .iter()
            .map(|entry| entry.feature_type.label().to_owned())
            .collect();

        types.sort();
        types.dedup();
        types
    }

    pub fn tags(&self) -> Vec<String> {
        let mut tags: Vec<String> = self
            .entries
            .iter()
            .flat_map(|entry| entry.tags.iter().cloned())
            .collect();

        tags.sort();
        tags.dedup();
        tags
    }
}

pub(super) fn normalize_sequence(sequence: &str) -> String {
    sequence
        .chars()
        .filter(|base| base.is_ascii_alphabetic())
        .map(|base| base.to_ascii_uppercase())
        .map(|base| if base == 'U' { 'T' } else { base })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bundled_library_parses_and_has_core_features() {
        let library = FeatureLibrary::load();

        assert!(
            !library.entries().is_empty(),
            "la biblioteca no puede estar vacía"
        );
        assert!(
            library
                .entries()
                .iter()
                .any(|entry| entry.name == "T7 promoter")
        );
        assert!(
            library
                .entries()
                .iter()
                .all(|entry| !entry.sequence.is_empty())
        );
    }

    #[test]
    fn unreadable_user_files_become_visible_warnings() {
        let dir = std::env::temp_dir().join(format!("salas-features-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("broken.json"), "{").unwrap();

        let mut library = FeatureLibrary {
            entries: Vec::new(),
            warnings: Vec::new(),
        };
        library.load_directory(&dir);
        std::fs::remove_dir_all(&dir).unwrap();

        let text = library.warnings()[0].to_string();
        assert!(text.contains("broken.json"));

        // El texto sigue al idioma activo, no al de la carga.
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        let spanish = library.warnings()[0].to_string();
        crate::i18n::set_lang(crate::i18n::Lang::En);
        assert!(spanish.starts_with("No se pudo leer"), "{spanish}");
    }

    #[test]
    fn feature_type_accepts_json_names_and_unknown_values() {
        let promoter: FeatureType = serde_json::from_str("\"Promoter\"").unwrap();
        let other: FeatureType = serde_json::from_str("\"CRISPR guide\"").unwrap();

        assert_eq!(promoter, FeatureType::Promoter);
        assert_eq!(other, FeatureType::Other("CRISPR guide".to_owned()));
    }

    #[test]
    fn library_entry_builds_annotation() {
        let entry = FeatureLibraryEntry {
            name: "T7 promoter".to_owned(),
            feature_type: FeatureType::Promoter,
            sequence: "taatacgactcactataggg".to_owned(),
            description: "T7 RNA polymerase promoter".to_owned(),
            source: "common".to_owned(),
            tags: vec!["T7".to_owned()],
        };

        let feature = entry.annotation(crate::model::single_range(5..25), Strand::Forward);

        assert_eq!(feature.kind, "promoter");
        assert_eq!(feature.qualifier("label"), Some("T7 promoter"));
        assert_eq!(entry.normalized_sequence(), "TAATACGACTCACTATAGGG");
    }

    #[test]
    fn bundled_entries_are_sane() {
        let library = FeatureLibrary::load();
        let entries = library.entries();
        let mut seen = HashSet::new();
        for e in entries {
            let seq = e.normalized_sequence();
            assert!(seen.insert(seq.clone()), "{}: duplicate sequence", e.name);
            match e.feature_type {
                FeatureType::Promoter
                | FeatureType::Terminator
                | FeatureType::OriginOfReplication => {
                    assert!(seq.len() <= 700, "{}: too long", e.name)
                }
                _ => {}
            }
            let orf = matches!(
                e.feature_type,
                FeatureType::AntibioticResistance | FeatureType::SelectableMarker
            ) || e.name == "lacI";
            if orf {
                assert!(seq.starts_with("ATG"), "{}: no ATG", e.name);
                assert_eq!(seq.len() % 3, 0, "{}: not multiple of 3", e.name);
                let stop = |c: &[u8]| matches!(c, b"TAA" | b"TAG" | b"TGA");
                let codons: Vec<&[u8]> = seq.as_bytes().chunks(3).collect();
                assert!(
                    !codons[..codons.len() - 1].iter().any(|c| stop(c)),
                    "{}: in-frame stop",
                    e.name
                );
            }
        }
    }

    #[test]
    fn new_bundled_entries_cite_an_accession() {
        let library = FeatureLibrary::load();
        let new = [
            "tetR (tetA)",
            "rop",
            "pUC19 MCS",
            "lambda operator OR1",
            "lambda operator OR2",
            "lambda operator OR3",
            "lambda operator OL1",
            "lambda operator OL2",
            "lambda operator OL3",
            "lambda attP core",
        ];
        for name in new {
            let e = library
                .entries()
                .iter()
                .find(|e| e.name == name)
                .unwrap_or_else(|| panic!("{name}: missing"));
            let accession = e
                .source
                .split_whitespace()
                .next()
                .unwrap_or("")
                .replace('_', "");
            let letters = accession
                .chars()
                .take_while(|c| c.is_ascii_uppercase())
                .count();
            assert!(
                (1..=2).contains(&letters)
                    && accession.chars().any(|c| c.is_ascii_digit())
                    && accession.contains('.'),
                "{name}: source without accession: {}",
                e.source
            );
        }
    }
}
