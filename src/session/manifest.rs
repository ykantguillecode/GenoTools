//! Manifiesto de una sesión `.grsx`.

use serde::{Deserialize, Serialize};

use super::{
    ANCESTOR_PREFIX, ANCESTORS_DIR, DOCUMENT_EXTENSION, DOCUMENT_PREFIX, DOCUMENTS_DIR,
    LEGACY_SESSION_FORMAT, SESSION_FORMAT, SESSION_FORMAT_VERSION,
};

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SessionManifest {
    pub format: String,

    pub version: u32,

    pub created_at: String,

    pub modified_at: String,

    pub application: String,

    pub documents: Vec<DocumentRef>,

    pub active_document: Option<usize>,

    /// Ancestros no abiertos; las sesiones anteriores no tienen este campo.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub ancestors: Vec<AncestorRef>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct AncestorRef {
    pub uid: String,

    pub entry: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DocumentRef {
    pub id: String,

    pub entry: String,
}

impl SessionManifest {
    pub fn new(created_at: String, modified_at: String) -> Self {
        Self {
            format: SESSION_FORMAT.to_owned(),

            version: SESSION_FORMAT_VERSION,

            created_at,
            modified_at,

            application: "GenoTools".to_owned(),

            documents: Vec::new(),

            active_document: None,

            ancestors: Vec::new(),
        }
    }

    pub fn document_entry(index: usize) -> String {
        format!(
            "{DOCUMENTS_DIR}/\
             {DOCUMENT_PREFIX}{index:04}.\
             {DOCUMENT_EXTENSION}",
        )
    }

    pub fn ancestor_entry(index: usize) -> String {
        format!("{ANCESTORS_DIR}/{ANCESTOR_PREFIX}{index:04}.{DOCUMENT_EXTENSION}")
    }

    pub fn document_id(index: usize) -> String {
        format!("{DOCUMENT_PREFIX}{index:04}",)
    }

    pub fn validate(&self) -> Result<(), String> {
        if self.format != SESSION_FORMAT && self.format != LEGACY_SESSION_FORMAT {
            return Err(trf!(
                "Unrecognized session format: “{}”.",
                "Formato de sesión no reconocido: «{}».",
                self.format
            ));
        }

        if self.version > SESSION_FORMAT_VERSION {
            return Err(trf!(
                "The session uses format version {}, but this application supports up to version {}.",
                "La sesión usa la versión {} del formato, \
                 pero esta aplicación admite como máximo la {}.",
                self.version,
                SESSION_FORMAT_VERSION
            ));
        }

        if self.documents.is_empty() {
            return Err(tr!(
                "The session contains no documents.",
                "La sesión no contiene documentos."
            )
            .to_owned());
        }

        for (index, document) in self.documents.iter().enumerate() {
            let expected_id = Self::document_id(index);

            if document.id != expected_id {
                return Err(trf!(
                    "Unexpected document identifier at position {}: “{}”.",
                    "Identificador de documento inesperado \
                     en la posición {}: «{}».",
                    index,
                    document.id
                ));
            }

            let expected_entry = Self::document_entry(index);

            if document.entry != expected_entry {
                return Err(trf!(
                    "Unexpected document path at position {}: “{}”.",
                    "Ruta de documento inesperada \
                     en la posición {}: «{}».",
                    index,
                    document.entry
                ));
            }
        }

        let mut seen = std::collections::HashSet::new();

        for (index, ancestor) in self.ancestors.iter().enumerate() {
            if ancestor.uid.is_empty() || !seen.insert(ancestor.uid.as_str()) {
                return Err(trf!(
                    "Invalid or repeated ancestor identifier at position {}.",
                    "Identificador de ancestro inválido o repetido en la posición {}.",
                    index
                ));
            }

            if ancestor.entry != Self::ancestor_entry(index) {
                return Err(trf!(
                    "Unexpected ancestor path at position {}: “{}”.",
                    "Ruta de ancestro inesperada en la posición {}: «{}».",
                    index,
                    ancestor.entry
                ));
            }
        }

        if let Some(active) = self.active_document
            && active >= self.documents.len()
        {
            return Err(trf!(
                "The active document {} does not exist.",
                "El documento activo {} no existe.",
                active
            ));
        }

        Ok(())
    }

    pub fn to_json(&self) -> Result<String, serde_json::Error> {
        serde_json::to_string_pretty(self)
    }

    pub fn from_json(text: &str) -> Result<Self, serde_json::Error> {
        serde_json::from_str(text)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample() -> SessionManifest {
        let mut manifest =
            SessionManifest::new("2026-01-01T00:00:00Z".into(), "2026-01-01T00:00:00Z".into());

        manifest.documents.push(DocumentRef {
            id: SessionManifest::document_id(0),

            entry: SessionManifest::document_entry(0),
        });

        manifest.active_document = Some(0);

        manifest
    }

    #[test]
    fn valid_manifest_passes() {
        assert!(sample().validate().is_ok(),);
    }

    #[test]
    fn legacy_session_format_is_still_accepted() {
        let mut manifest = sample();

        manifest.format = LEGACY_SESSION_FORMAT.to_owned();

        assert!(manifest.validate().is_ok(),);
    }

    #[test]
    fn future_version_is_rejected() {
        let mut manifest = sample();

        manifest.version = SESSION_FORMAT_VERSION + 1;

        assert!(manifest.validate().is_err(),);
    }

    #[test]
    fn active_index_is_validated() {
        let mut manifest = sample();

        manifest.active_document = Some(1);

        assert!(manifest.validate().is_err(),);
    }

    #[test]
    fn manifest_json_round_trip() {
        let manifest = sample();

        let json = manifest.to_json().unwrap();

        let restored = SessionManifest::from_json(&json).unwrap();

        assert_eq!(restored, manifest,);
    }

    #[test]
    fn entry_names_are_stable() {
        assert_eq!(
            SessionManifest::document_entry(0),
            "documents/document-0000.json",
        );

        assert_eq!(
            SessionManifest::document_entry(17),
            "documents/document-0017.json",
        );
    }
}
