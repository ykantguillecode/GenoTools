//! Linaje de los documentos: registro de padres al abrir un producto.

use super::*;
use crate::model::DocumentData;
use crate::model::provenance::{ParentRef, fingerprint, parent_refs};
use crate::session::AncestorBlob;

impl GenoTools {
    /// Rellena el `uid` de cada padre con el de un documento abierto de igual huella.
    ///
    /// shortcut: two open documents with identical residues resolve to the first match;
    /// upgrade when documents get per-document uids in the candidate lists.
    pub(super) fn resolve_parent_uids(&self, parents: &mut [ParentRef]) {
        for parent in parents {
            parent.uid = self.tabs.iter().find_map(|tab| match tab {
                Tab::Sequence(document)
                    if fingerprint(&document.data.sequence.residues)
                        == parent.reference.fingerprint =>
                {
                    document.data.uid.clone()
                }
                _ => None,
            });
        }
    }

    /// Abre un producto en una pestaña nueva y registra de quién deriva.
    pub(super) fn adopt_product(&mut self, mut document: Document, notice: Option<String>) {
        document.data.sequence.name = self.available_document_name(&document.data.sequence.name);

        if let Some(provenance) = &document.data.provenance {
            let mut parents = parent_refs(provenance);

            self.resolve_parent_uids(&mut parents);

            document.data.parents = parents;
        }

        self.tabs.push(Tab::sequence(document));

        self.active = self.tabs.len() - 1;

        self.error = None;

        if notice.is_some() {
            self.notice = notice;
        }
    }

    /// Uids de todos los ancestros alcanzables desde `roots`, a través de
    /// documentos abiertos y del pool. Seguro ante ciclos.
    fn referenced_uids(&self, roots: &[&DocumentData]) -> Vec<String> {
        let mut seen: Vec<String> = Vec::new();
        let mut stack: Vec<&DocumentData> = roots.to_vec();

        while let Some(data) = stack.pop() {
            // Un padre recortado es una hoja: no se sigue ni se incrusta.
            for uid in data
                .parents
                .iter()
                .filter(|p| !p.trimmed)
                .filter_map(|p| p.uid.as_ref())
            {
                if seen.contains(uid) {
                    continue;
                }

                seen.push(uid.clone());

                if let Some(next) = self.open_data(uid).or_else(|| self.ancestors.get(uid)) {
                    stack.push(next);
                }
            }
        }

        seen
    }

    fn open_data(&self, uid: &str) -> Option<&DocumentData> {
        self.tabs.iter().find_map(|tab| match tab {
            Tab::Sequence(d) if d.data.uid.as_deref() == Some(uid) => Some(&d.data),
            _ => None,
        })
    }

    /// Ancestros a incrustar al guardar `documents`: los alcanzables que no
    /// van en el propio guardado, sin duplicados.
    pub(crate) fn ancestor_closure_of(&self, documents: &[&Document]) -> Vec<AncestorBlob> {
        let roots: Vec<&DocumentData> = documents.iter().map(|d| &d.data).collect();

        self.referenced_uids(&roots)
            .into_iter()
            .filter(|uid| !documents.iter().any(|d| d.data.uid.as_ref() == Some(uid)))
            .filter_map(|uid| {
                let data = self
                    .open_data(&uid)
                    .or_else(|| self.ancestors.get(&uid))?
                    .clone();

                Some(AncestorBlob { uid, data })
            })
            .collect()
    }

    /// Cierre de ancestros de todos los documentos abiertos.
    #[cfg(test)]
    pub(crate) fn ancestor_closure(&self) -> Vec<AncestorBlob> {
        self.ancestor_closure_of(&self.session_documents())
    }

    /// Recorta el historial del documento activo a `depth` niveles: los padres
    /// a esa profundidad quedan marcados `trimmed` y todo lo que ya nadie alcanza
    /// sale del pool (y del siguiente guardado).
    pub(crate) fn trim_history(&mut self, depth: usize) {
        let depth = depth.max(1);
        let Some(Tab::Sequence(active)) = self.tabs.get(self.active) else {
            return;
        };
        let Some(root) = active.data.uid.clone() else {
            return;
        };

        // Uids a profundidad mínima `depth - 1`: sus padres son la frontera.
        let mut seen = vec![root.clone()];
        let mut level = vec![root];

        for _ in 1..depth {
            let mut next = Vec::new();

            for uid in &level {
                let Some(data) = self.open_data(uid).or_else(|| self.ancestors.get(uid)) else {
                    continue;
                };

                for parent_uid in data
                    .parents
                    .iter()
                    .filter(|p| !p.trimmed)
                    .filter_map(|p| p.uid.as_ref())
                {
                    if !seen.contains(parent_uid) {
                        seen.push(parent_uid.clone());
                        next.push(parent_uid.clone());
                    }
                }
            }

            level = next;
        }

        for tab in &mut self.tabs {
            if let Tab::Sequence(d) = tab
                && d.data.uid.as_ref().is_some_and(|u| level.contains(u))
            {
                d.data.parents.iter_mut().for_each(|p| p.trimmed = true);
                // La procedencia no cuenta como contenido: se fuerza el aviso de cambios.
                d.storage.saved_content = None;
            }
        }

        for (uid, data) in &mut self.ancestors {
            if level.contains(uid) {
                data.parents.iter_mut().for_each(|p| p.trimmed = true);
            }
        }

        let open: Vec<&DocumentData> = self.session_documents().iter().map(|d| &d.data).collect();
        let keep = self.referenced_uids(&open);

        self.ancestors.retain(|uid, _| keep.contains(uid));
    }

    /// Al cerrar una pestaña, conserva su documento si algún abierto desciende de él.
    pub(super) fn keep_if_ancestor(&mut self, data: DocumentData) {
        let Some(uid) = data.uid.clone() else {
            return;
        };

        let open: Vec<&DocumentData> = self.session_documents().iter().map(|d| &d.data).collect();

        if self.referenced_uids(&open).contains(&uid) {
            self.ancestors.insert(uid, data);
        }
    }

    /// Árbol de linaje de la pestaña `index`; solo se construye con la vista History visible.
    pub(super) fn history_nodes(
        &self,
        index: usize,
    ) -> Option<Vec<crate::ui::history_page::HistoryNode>> {
        let Some(Tab::Sequence(document)) = self.tabs.get(index) else {
            return None;
        };

        if document.view.tab != crate::ui::doc_tabs::DocTab::History {
            return None;
        }

        // Los abiertos mandan sobre los guardados con el mismo uid.
        let mut pool: std::collections::HashMap<String, &DocumentData> = self
            .ancestors
            .iter()
            .map(|(uid, data)| (uid.clone(), data))
            .collect();

        for tab in &self.tabs {
            if let Tab::Sequence(d) = tab
                && let Some(uid) = &d.data.uid
            {
                pool.insert(uid.clone(), &d.data);
            }
        }

        Some(crate::ui::history_page::nodes(&document.data, &pool))
    }

    /// Clic en un ancestro: cambia a su pestaña o abre el guardado sin registrarlo como producto.
    pub(super) fn open_history_node(&mut self, uid: &str) {
        let open = self
            .tabs
            .iter()
            .position(|tab| matches!(tab, Tab::Sequence(d) if d.data.uid.as_deref() == Some(uid)));

        if let Some(index) = open {
            self.active = index;
        } else if let Some(data) = self.ancestors.get(uid).cloned() {
            // `from_data` conserva el uid que ya trae.
            self.tabs.push(Tab::sequence(Document::from_data(data)));
            self.active = self.tabs.len() - 1;
        }
    }

    /// Recorre los padres abiertos de `data`; devuelve `(profundidad, operación)`
    /// de cada documento con procedencia.
    #[cfg(test)]
    pub(super) fn lineage(&self, data: &DocumentData) -> Vec<(usize, &'static str)> {
        fn walk(
            app: &GenoTools,
            data: &DocumentData,
            depth: usize,
            out: &mut Vec<(usize, &'static str)>,
        ) {
            if let Some(provenance) = &data.provenance {
                out.push((depth, crate::model::provenance::operation_label(provenance)));
            }

            for parent in &data.parents {
                let open = app.tabs.iter().find_map(|tab| match tab {
                    Tab::Sequence(d) if d.data.uid.is_some() && d.data.uid == parent.uid => {
                        Some(&d.data)
                    }
                    _ => None,
                });

                if let Some(open) = open {
                    walk(app, open, depth + 1, out);
                }
            }
        }

        let mut out = Vec::new();

        walk(self, data, 0, &mut out);

        out
    }
}
