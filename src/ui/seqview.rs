use eframe::egui::{self, Align2, FontId, Sense, Stroke, vec2};
use serde::{Deserialize, Serialize};
use std::ops::Range;
use std::path::PathBuf;
use std::sync::Arc;
use std::time::{Duration, Instant};

pub use crate::analysis::codons::{protein_kda, translation_of};
pub use crate::analysis::iupac::complement;
pub use crate::analysis::layout::HIDDEN;
pub use crate::ui::colors::display_color;
pub use crate::ui::doc_tabs::DocTab;
pub use crate::ui::feature_draw::{CodonStyle, draw_codon_letters, feature_tip};

use crate::analysis::gel::{Agarose, Ladder};
use crate::analysis::layout::{LaneFilter, compute_lanes_with_origin};
use crate::feature_menu::{self, FeatureUi};
use crate::genetic_code::CODES;
use crate::mapview;
use crate::model::edit::{self, History};
use crate::model::{DocumentData, Feature, SeqKind, Sequence, Strand, Topology, keeps_feature};
use crate::orf::{self, OrfOptions};
use crate::orf_score::{self, Organism};
use crate::restriction::{Digest, ENZYMES};
use crate::search::{Marks, SearchState};
use crate::ui::common_features;
use crate::ui::digest_ui;
use crate::ui::edit_input::EditCmd;
use crate::ui::features_page;
use crate::ui::layout::DOC_HEADER_H;
use crate::ui::pcr_page::{self, PcrDerived, PcrState};
use crate::ui::primers_page::{self, PrimerDerived, PrimersState};
use crate::ui::sequence_page;
use crate::ui::sequence_viewer::Metrics as SequenceMetrics;
use crate::ui::settings;
use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame::WindowFrame;
use crate::ui::{display_panel, doc_tabs, overlay, search_bar, status_bar};

const ANALYSIS_DELAY: Duration = Duration::from_millis(400);

pub(crate) const AUTO_DIGEST_LIMIT: usize = 1_000_000;

pub(crate) const TM_MIN_LEN: usize = 6;
pub(crate) const TM_MAX_LEN: usize = 100;

// ---------- Filtro de enzimas ----------

#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EnzymeFilter {
    Off,
    Unique6,
    Unique,
    UniqueDual,
    All,
}

impl EnzymeFilter {
    pub(crate) const MODES: [Self; 5] = [
        Self::Off,
        Self::Unique6,
        Self::Unique,
        Self::UniqueDual,
        Self::All,
    ];

    pub(crate) fn label(self) -> &'static str {
        match self {
            Self::Off => tr!("None", "Ninguno"),
            Self::Unique6 => tr!("Single cutters, 6+ bp", "Corte único de 6+ pb"),
            Self::Unique => tr!("Single cutters", "Corte único"),
            Self::UniqueDual => tr!("Single and double cutters", "Corte único y doble"),
            Self::All => tr!("All cutters", "Todos los cortes"),
        }
    }

    pub(crate) fn accepts(self, count: usize, specific_len: usize) -> bool {
        match self {
            Self::Off => false,
            Self::Unique6 => count == 1 && specific_len >= 6,
            Self::Unique => count == 1,
            Self::UniqueDual => count == 1 || count == 2,
            Self::All => count >= 1,
        }
    }
}

// ---------- Capas ----------

#[derive(Clone, Copy)]
pub(crate) struct Layers {
    pub annotations: bool,
    pub orfs: bool,
    pub restriction: bool,
    pub hide_unlikely: bool,
}

impl Default for Layers {
    fn default() -> Self {
        Self {
            annotations: true,
            orfs: false,
            restriction: true,
            hide_unlikely: false,
        }
    }
}

impl Layers {
    fn lane_filter(&self) -> LaneFilter {
        LaneFilter {
            annotations: self.annotations,
            orfs: self.orfs,
            hide_unlikely: self.hide_unlikely,
        }
    }
}

// ---------- Almacenamiento ----------

/// Información de almacenamiento del documento.
///
/// No pertenece a la secuencia ni a los análisis.
#[derive(Default)]
pub struct DocumentStorage {
    /// Archivo del que se importó o abrió el documento.
    pub source: Option<PathBuf>,

    /// Destino del guardado completo del documento.
    ///
    /// Una exportación FASTA/GenBank no establece esta ruta.
    pub save_path: Option<PathBuf>,

    /// Último destino de exportación de secuencia.
    pub export_path: Option<PathBuf>,

    /// Referencia para comprobar cambios pendientes.
    pub(crate) saved_content: Option<DocumentData>,
}

// ---------- Datos derivados ----------

/// Todo lo contenido aquí es reconstruible.
///
/// display_sequence es una representación para las vistas:
/// anotaciones originales primero y predicciones después.
/// Nunca debe utilizarse como fuente del guardado completo.
pub(crate) struct DocumentDerived {
    pub digest: Digest,

    pub predicted_orfs: Vec<Feature>,

    orf_lang: crate::i18n::Lang,

    pub lanes: Vec<usize>,
    pub n_lanes: usize,

    pub display_sequence: Arc<Sequence>,

    /// Revisión del contenido visual. Permite invalidar caches costosas
    /// (por ejemplo PCR) sin comparar secuencias completas cada frame.
    pub content_revision: u64,

    /// Número de features originales al principio
    /// de display_sequence.features.
    pub annotation_count: usize,

    pub primer_sites: PrimerDerived,

    pub pcr: PcrDerived,

    /// PCR panel UI state (primers, options, lanes)
    pub pcr_state: PcrState,

    /// Pending PCR document to be opened as new tab
    pub pending_pcr_document: Option<DocumentData>,

    /// Aviso (`Ok`) o error (`Err`) que la aplicación recoge tras el frame.
    pub pending_message: Option<Result<String, String>>,

    /// Coincidencias de la biblioteca de features comunes.
    pub common_feature_matches: Vec<crate::features::FeatureMatch>,
}

impl DocumentDerived {
    pub fn new(sequence: &Sequence) -> Self {
        Self {
            orf_lang: crate::i18n::lang(),
            digest: empty_digest(),
            predicted_orfs: Vec::new(),

            lanes: Vec::new(),
            n_lanes: 0,

            display_sequence: Arc::new(sequence.clone()),

            content_revision: 0,

            annotation_count: sequence.features.len(),

            primer_sites: PrimerDerived::default(),

            pcr: PcrDerived::default(),

            pcr_state: PcrState::default(),

            pending_pcr_document: None,

            pending_message: None,

            common_feature_matches: Vec::new(),
        }
    }

    /// Reconstruye la representación visual.
    ///
    /// La secuencia original no se modifica.
    fn rebuild_display(&mut self, sequence: &Sequence) {
        let mut display = sequence.clone();

        self.annotation_count = sequence.features.len();

        display.features.extend(self.predicted_orfs.iter().cloned());

        self.content_revision = self.content_revision.wrapping_add(1);
        self.display_sequence = Arc::new(display);
    }
}

// ---------- Documento ----------

pub struct Document {
    /// Única fuente de verdad de los datos del documento.
    pub data: DocumentData,

    /// Estado de trabajo y controles de interfaz.
    pub view: SeqViewState,

    /// Análisis y representación reconstruibles.
    pub(crate) derived: DocumentDerived,

    /// Historial de edición de la secuencia original.
    pub history: History,

    pub storage: DocumentStorage,

    /// Retardo de análisis tras editar bases.
    pub(crate) pending: Option<Instant>,

    /// Controlador de búsqueda.
    ///
    /// No se serializa como parte de DocumentData.
    /// Sus resultados se recalculan tras cambios.
    pub(crate) search: SearchState,
}

impl Document {
    /// Crea un documento nuevo sin guardado completo.
    pub fn new(sequence: Sequence) -> Self {
        let mut data = DocumentData::new(sequence);
        data.reaction = settings::current().reaction;
        Self::from_data(data)
    }

    /// Construye un documento a partir de sus datos.
    ///
    /// No presupone que esos datos estén guardados.
    pub fn from_data(data: DocumentData) -> Self {
        let mut view = SeqViewState::new(&data.sequence);

        view.layers.orfs &= data.sequence.len() <= AUTO_DIGEST_LIMIT;

        let derived = DocumentDerived::new(&data.sequence);

        let mut document = Self {
            data,
            view,
            derived,

            history: History::default(),
            storage: DocumentStorage::default(),

            pending: None,
            search: SearchState::default(),
        };

        document.rebuild();

        document
    }

    /// Documento leído desde un formato de secuencia.
    ///
    /// Establece como referencia el contenido importado.
    /// Esto no lo convierte en un archivo nativo de GenoTools.
    pub fn from_import(sequence: Sequence, source: PathBuf) -> Self {
        let mut document = Self::new(sequence);

        document.storage.source = Some(source);

        document.mark_saved();

        document
    }

    /// Copia de los datos persistentes.
    ///
    /// No incluye los ORFs calculados, los carriles,
    /// la digestión ni el estado de ventanas.
    pub fn snapshot(&self) -> DocumentData {
        let mut snapshot = self.data.clone();

        snapshot.sequence.warnings.clear();

        snapshot
    }

    /// Comprueba el documento completo.
    ///
    /// No depende únicamente del historial de bases.
    pub fn is_dirty(&self) -> bool {
        match &self.storage.saved_content {
            Some(saved) => !self.data.same_content(saved),
            None => true,
        }
    }

    /// Debe llamarse tras cargar una referencia guardada
    /// o después de completar un guardado íntegro.
    ///
    /// No debe llamarse tras exportar solo Sequence.
    pub fn mark_saved(&mut self) {
        self.storage.saved_content = Some(self.snapshot());

        self.history.mark_saved();
    }

    /// Registra una exportación sin declarar guardados
    /// los datos que ese formato no representa.
    pub fn record_export(&mut self, path: PathBuf) {
        self.storage.export_path = Some(path);
    }

    pub fn duplicate(&self) -> Self {
        let mut duplicate = Self::from_data(self.data.clone());
        duplicate.apply_workspace(&self.workspace());
        duplicate
    }

    pub fn selection_copy(&self, name: String) -> Option<Self> {
        let (lo, hi) = self.view.selection()?;
        let end = hi.checked_add(1)?;
        let residues = self.data.sequence.residues.get(lo..end)?.to_owned();

        let features = self
            .data
            .sequence
            .features
            .iter()
            .filter_map(|feature| {
                let ranges = feature
                    .ranges
                    .iter()
                    .filter_map(|range| {
                        let start = range.start.max(lo);
                        let end = range.end.min(end);
                        (start < end || (range.is_empty() && start == end))
                            .then(|| (start - lo)..(end - lo))
                    })
                    .collect::<Vec<_>>();

                keeps_feature(&feature.ranges, &ranges).then(|| Feature {
                    ranges,
                    ..feature.clone()
                })
            })
            .collect();

        let sequence = Sequence {
            name,
            description: self.data.sequence.description.clone(),
            kind: self.data.sequence.kind,
            topology: Topology::Linear,
            residues,
            features,
            warnings: Vec::new(),
        };

        Some(Self::new(sequence))
    }

    fn apply_feature_move(&mut self, edit: crate::feature_menu::FeatureMove) {
        let len = self.data.sequence.len();
        if edit
            .ranges
            .iter()
            .any(|range| range.start > range.end || range.end > len)
        {
            return;
        }

        let Some(feature) = self.data.sequence.features.get(edit.index) else {
            return;
        };

        if feature.ranges == edit.ranges {
            return;
        }

        let before = self.data.sequence.features.clone();
        self.data.sequence.features[edit.index].ranges = edit.ranges;
        let after = self.data.sequence.features.clone();
        self.history.record_feature_change(before, after);

        self.derived.rebuild_display(&self.data.sequence);
        relayout(&self.view, &mut self.derived);
        self.search.dirty = true;

        if self.view.feature_ui.properties_index() == Some(edit.index)
            && let Some(feature) = self.data.sequence.features.get(edit.index)
        {
            self.view
                .feature_ui
                .set_properties(Some(edit.index), feature);
        }
    }

    fn apply_feature_edit(&mut self, edit: crate::ui::feature_editor::FeatureEdit) {
        let index = edit
            .index
            .filter(|index| self.data.sequence.features.get(*index) == Some(&edit.original))
            .or_else(|| {
                self.data
                    .sequence
                    .features
                    .iter()
                    .position(|feature| feature == &edit.original)
            });

        let Some(index) = index else {
            return;
        };

        let len = self.data.sequence.len();
        if edit
            .updated
            .ranges
            .iter()
            .any(|range| range.start > range.end || range.end > len)
        {
            return;
        }

        let before = self.data.sequence.features.clone();
        self.data.sequence.features[index] = edit.updated.clone();
        let after = self.data.sequence.features.clone();

        if !self.history.record_feature_change(before, after) {
            return;
        }

        self.derived.rebuild_display(&self.data.sequence);
        relayout(&self.view, &mut self.derived);
        self.search.dirty = true;
        self.view
            .feature_ui
            .set_properties(Some(index), &edit.updated);
    }

    /// Busca features conocidas en todo el documento o en un rango.
    #[cfg(test)]
    pub fn scan_common_features(&mut self, scope: Option<Range<usize>>) -> usize {
        let sequence = &self.data.sequence;
        let (start, end) = scope
            .map(|range| {
                (
                    range.start.min(sequence.len()),
                    range.end.min(sequence.len()),
                )
            })
            .unwrap_or((0, sequence.len()));

        if start >= end {
            self.derived.common_feature_matches.clear();
            self.view.feature_ui.common.message =
                Some("El rango de búsqueda está vacío.".to_owned());
            return 0;
        }

        if sequence.kind == SeqKind::Protein {
            self.derived.common_feature_matches.clear();
            self.view.feature_ui.common.message =
                Some("La biblioteca de features comunes es de nucleótidos.".to_owned());
            return 0;
        }

        let library = crate::features::FeatureLibrary::shared();
        let target = &sequence.residues[start..end];
        let mut matches = crate::features::scan(
            library.entries(),
            target,
            &crate::features::MatchOptions::default(),
        );

        for hit in &mut matches {
            for range in &mut hit.ranges {
                range.start += start;
                range.end += start;
            }
        }

        self.derived.common_feature_matches = matches;
        self.view.feature_ui.common.panel_open = true;
        self.view.feature_ui.common.show_on_map = true;
        self.view.feature_ui.common.message = Some(format!(
            "{} coincidencia(s) en el rango {}..{}.",
            self.derived.common_feature_matches.len(),
            start + 1,
            end
        ));

        self.derived.common_feature_matches.len()
    }

    pub fn annotate_common_match(&mut self, hit: crate::features::FeatureMatch) {
        let feature = hit.entry.annotation(hit.ranges, hit.strand);
        self.add_annotation(feature);
    }

    pub fn annotate_common_entry(
        &mut self,
        entry: &crate::features::FeatureLibraryEntry,
        ranges: Vec<Range<usize>>,
        strand: Strand,
    ) -> bool {
        let entry_len = entry.sequence.len();
        let annotated_len: usize = ranges
            .iter()
            .map(|range| range.end.saturating_sub(range.start))
            .sum();

        if entry_len == 0 || annotated_len != entry_len {
            self.view.feature_ui.common.message = Some(trf!(
                "The annotated length ({annotated_len} bp) does not match the entry “{}” ({entry_len} bp).",
                "La longitud anotada ({annotated_len} pb) no coincide con la entrada «{}» ({entry_len} pb).",
                entry.name
            ));
            return false;
        }

        let feature = entry.annotation(ranges, strand);
        self.add_annotation(feature)
    }

    pub(crate) fn add_annotation(&mut self, feature: Feature) -> bool {
        let len = self.data.sequence.len();
        if feature.ranges.is_empty()
            || feature
                .ranges
                .iter()
                .any(|range| range.start > range.end || range.end > len)
        {
            return false;
        }

        if self.data.sequence.features.iter().any(|existing| {
            existing.name == feature.name
                && existing.kind == feature.kind
                && existing.ranges == feature.ranges
                && existing.strand == feature.strand
        }) {
            self.view.feature_ui.common.message = Some(trf!(
                "“{}” is already annotated.",
                "«{}» ya está anotada.",
                feature.name
            ));
            return false;
        }

        let before = self.data.sequence.features.clone();
        self.data.sequence.features.push(feature.clone());
        let after = self.data.sequence.features.clone();
        self.history.record_feature_change(before, after);

        self.derived.rebuild_display(&self.data.sequence);
        relayout(&self.view, &mut self.derived);
        self.search.dirty = true;
        self.view.feature_ui.common.message = Some(trf!(
            "“{}” added to the document.",
            "«{}» añadida al documento.",
            feature.name
        ));

        true
    }

    fn rebuild(&mut self) {
        self.derived.digest = analyse_digest(&self.data.sequence);

        refresh_orfs(&self.data.sequence, &self.view, &mut self.derived);

        self.search.dirty = true;
    }

    /// Descarta inmediatamente resultados que han
    /// quedado obsoletos y retrasa el recálculo caro.
    fn schedule_analysis(&mut self) {
        self.view.feature_ui.invalidate_alignments();

        self.derived.digest = empty_digest();

        self.derived.predicted_orfs.clear();
        self.derived.common_feature_matches.clear();
        self.view.feature_ui.common.message = None;

        self.derived.rebuild_display(&self.data.sequence);

        relayout(&self.view, &mut self.derived);

        self.search.dirty = true;
        self.pending = Some(Instant::now());
    }

    pub(crate) fn flush_analysis(&mut self, ctx: &egui::Context) {
        let Some(started) = self.pending else {
            return;
        };

        let elapsed = started.elapsed();

        if elapsed >= ANALYSIS_DELAY {
            self.pending = None;
            self.rebuild();
        } else {
            ctx.request_repaint_after(ANALYSIS_DELAY - elapsed);
        }
    }

    pub(crate) fn apply_edit(&mut self, command: EditCmd) {
        match command {
            EditCmd::Replace { start, end, text } => self.replace(start, end, &text),
            EditCmd::Undo => self.undo(),
            EditCmd::Redo => self.redo(),
        }
    }

    fn replace(&mut self, start: usize, end: usize, text: &str) {
        let clean = edit::sanitize(self.data.sequence.kind, text).to_ascii_lowercase();

        if clean.is_empty() && !text.is_empty() {
            return;
        }

        let lo = start.min(end).min(self.data.sequence.len());

        if self
            .history
            .apply(&mut self.data.sequence, start, end, &clean)
        {
            self.view.anchor = None;

            self.view.caret = Some(lo + clean.len());

            self.view.scroll_to = Some(lo + clean.len());

            self.schedule_analysis();
        }
    }

    /// Captura el estado de trabajo restaurable.
    pub fn workspace(&self) -> WorkspaceState {
        WorkspaceState {
            zoom: self.view.zoom,

            view_start: self.view.view_start,

            selected: self.view.selected.clone(),

            enzyme_query: self.view.enzyme_query.clone(),

            show_all_enzymes: self.view.show_all_enzymes,

            show_uncut: self.view.show_uncut,

            annotations: self.view.layers.annotations,

            orfs: self.view.layers.orfs,

            restriction: self.view.layers.restriction,

            hide_unlikely: self.view.layers.hide_unlikely,

            orf_min_aa: self.view.orf_min_aa,

            code_idx: self.view.code_idx,

            alt_starts: self.view.alt_starts,

            show_truncated: self.view.show_truncated,

            pcr_panel_open: self.view.pcr_panel_open,

            gel_panel_open: self.view.gel_panel_open,

            common_features_panel_open: self.view.feature_ui.common.panel_open,

            common_features_on_map: self.view.feature_ui.common.show_on_map,
        }
    }

    /// Restaura el estado de trabajo.
    ///
    /// Los valores se acotan para que una sesión
    /// manipulada no pueda dejar la vista en un
    /// estado inválido.
    pub fn apply_workspace(&mut self, workspace: &WorkspaceState) {
        self.view.zoom = workspace.zoom.max(1.0);

        self.view.view_start = workspace.view_start.max(0.0);

        self.view.selected = workspace
            .selected
            .iter()
            .copied()
            .filter(|&index| index < ENZYMES.len())
            .collect();

        self.view.enzyme_query = workspace.enzyme_query.clone();

        self.view.show_all_enzymes = workspace.show_all_enzymes;

        self.view.show_uncut = workspace.show_uncut;

        self.view.layers.annotations = workspace.annotations;

        self.view.layers.orfs = workspace.orfs;

        self.view.layers.restriction = workspace.restriction;

        self.view.layers.hide_unlikely = workspace.hide_unlikely;

        self.view.orf_min_aa = workspace.orf_min_aa.max(1);

        self.view.code_idx = workspace.code_idx.min(CODES.len() - 1);

        self.view.alt_starts = workspace.alt_starts;

        self.view.show_truncated = workspace.show_truncated;

        self.view.pcr_panel_open = workspace.pcr_panel_open;
        self.view.gel_panel_open = workspace.gel_panel_open;
        self.view.feature_ui.common.panel_open = workspace.common_features_panel_open;
        self.view.feature_ui.common.show_on_map = workspace.common_features_on_map;

        self.rebuild();
    }

    fn select_after(&mut self, range: Range<usize>) {
        self.view.scroll_to = Some(range.start);

        if range.is_empty() {
            self.view.anchor = None;
            self.view.caret = Some(range.start);
        } else {
            self.view.anchor = Some(range.start);

            self.view.head = range.end - 1;

            self.view.caret = None;
        }

        self.schedule_analysis();
    }

    pub fn undo(&mut self) {
        if let Some(range) = self.history.undo(&mut self.data.sequence) {
            self.select_after(range);
        }
    }

    pub fn redo(&mut self) {
        if let Some(range) = self.history.redo(&mut self.data.sequence) {
            self.select_after(range);
        }
    }

    pub fn copy_selection(&self, ctx: &egui::Context) {
        let Some((lo, hi)) = self.view.selection() else {
            return;
        };

        let Some(selected) = self.data.sequence.residues.get(lo..=hi) else {
            return;
        };

        ctx.copy_text(selected.to_owned());
    }

    pub fn select_all(&mut self) {
        if !self.data.sequence.is_empty() {
            self.view.anchor = Some(0);

            self.view.head = self.data.sequence.len() - 1;

            self.view.caret = None;
        }
    }

    pub fn open_search(&mut self) {
        self.search.open = true;
        self.search.focus = true;
    }

    pub(crate) fn goto_hit(&mut self, index: usize) {
        let n = self.data.sequence.len();

        if n == 0 {
            return;
        }

        let Some(hit) = self.search.hits.get(index) else {
            return;
        };

        let start = hit.start.min(n - 1);

        let len = hit.len;

        let end = start.saturating_add(len).min(n);

        self.view.anchor = Some(start);

        self.view.head = end.saturating_sub(1).max(start);

        self.view.caret = None;

        self.view.scroll_to = Some(start);

        if matches!(
            self.view.tab,
            DocTab::Features | DocTab::Enzymes | DocTab::Digest
        ) {
            self.view.tab = DocTab::Sequence;
        }

        if self.view.zoom > 1.0 {
            self.view.view_start =
                start as f32 + len as f32 / 2.0 - n as f32 / self.view.zoom / 2.0;
        }
    }
}

// ---------- Estado de vista ----------

pub struct SeqViewState {
    pub(crate) tab: DocTab,

    pub(crate) anchor: Option<usize>,
    pub(crate) head: usize,

    pub(crate) filter: EnzymeFilter,

    /// Índices de enzimas elegidas para la digestión.
    pub(crate) selected: Vec<usize>,

    /// Cached sequence viewer metrics (geometry, layout).
    /// Invalidated when sequence, width, zoom, or font changes.
    pub(crate) cached_metrics: Option<SequenceMetrics>,

    /// Revision of the sequence content when metrics were computed.
    /// Used to detect when cache is stale.
    pub(crate) metrics_content_revision: u64,

    /// Font size when metrics were computed.
    pub(crate) metrics_font_size: f32,

    /// Zoom level when metrics were computed.
    pub(crate) metrics_zoom: f32,

    /// Available width when metrics were computed.
    pub(crate) metrics_width: f32,

    pub(crate) enzyme_query: String,
    pub(crate) show_all_enzymes: bool,

    pub(crate) ladder: Ladder,
    pub(crate) agarose: Agarose,
    pub(crate) show_uncut: bool,

    pub(crate) layers: Layers,

    pub(crate) orf_min_aa: usize,
    pub(crate) code_idx: usize,
    pub(crate) alt_starts: bool,
    pub(crate) show_truncated: bool,
    pub(crate) organism: Organism,

    pub(crate) display_open: bool,

    /// Panel toggles for SnapGene-style layout
    pub(crate) pcr_panel_open: bool,
    pub(crate) pcr_page_open: bool,
    pub(crate) gel_panel_open: bool,

    pub zoom: f32,
    pub view_start: f32,

    pub(crate) caret: Option<usize>,
    pub(crate) scroll_to: Option<usize>,
    /// El próximo `scroll_to` centra el destino sin animación (minimapa).
    pub(crate) scroll_center: bool,
    /// Bases `[inicio, fin)` a la vista en Sequence; no se guarda.
    pub(crate) visible_bases: (usize, usize),

    pub(crate) feature_ui: FeatureUi,

    /// Ventanas y controles de primers.
    ///
    /// La lista de oligos pertenece a DocumentData.
    pub(crate) primers: PrimersState,

    pub request_tab: Option<DocTab>,
}

impl SeqViewState {
    pub fn new(sequence: &Sequence) -> Self {
        let settings = settings::current();
        let code_idx = sequence
            .features
            .iter()
            .filter(|feature| feature.kind == "CDS")
            .find_map(|feature| feature.qualifier("transl_table"))
            .and_then(|value| value.trim().parse::<u8>().ok())
            .and_then(|id| CODES.iter().position(|code| code.id == id))
            .or_else(|| {
                CODES
                    .iter()
                    .position(|code| code.id == settings.genetic_code)
            })
            .unwrap_or(0);

        Self {
            tab: DocTab::Sequence,

            anchor: None,
            head: 0,

            filter: settings.enzyme_filter,

            selected: Vec::new(),

            cached_metrics: None,
            metrics_content_revision: 0,
            metrics_font_size: 14.0,
            metrics_zoom: 1.0,
            metrics_width: 0.0,

            enzyme_query: String::new(),
            show_all_enzymes: false,

            ladder: Ladder::default(),
            agarose: Agarose::default(),
            show_uncut: false,

            layers: Layers {
                annotations: settings.show_features,
                restriction: settings.show_enzymes,
                orfs: settings.show_orfs,
                ..Layers::default()
            },

            orf_min_aa: settings.orf_min_aa,
            code_idx,
            alt_starts: false,
            show_truncated: false,
            organism: Organism::default(),

            display_open: false,

            // Panel toggles for SnapGene-style layout
            pcr_panel_open: false,
            pcr_page_open: false,
            gel_panel_open: false,

            zoom: 1.0,
            view_start: 0.0,

            caret: None,
            scroll_to: None,
            scroll_center: false,
            visible_bases: (0, 0),

            feature_ui: FeatureUi::default(),

            primers: PrimersState::default(),

            request_tab: None,
        }
    }

    /// Selects the bases a feature covers. An insertion site leaves neither a
    /// selection nor a caret, so Delete cannot touch the bases around it.
    pub fn select_feature(&mut self, feature: &Feature) {
        let span = feature.selectable_span();
        self.anchor = span.map(|(start, _)| start);
        if let Some((_, end)) = span {
            self.head = end;
        }
        self.caret = None;
    }

    /// Multiplies the map zoom, keeping the centre of the view in place.
    pub(crate) fn zoom_by(&mut self, factor: f32, len: usize) {
        let centre = self.view_start + len as f32 / self.zoom / 2.0;
        self.zoom = (self.zoom * factor).clamp(1.0, mapview::max_zoom(len));
        self.view_start = (centre - len as f32 / self.zoom / 2.0).max(0.0);
    }

    pub(crate) fn selection(&self) -> Option<(usize, usize)> {
        self.anchor
            .map(|anchor| (anchor.min(self.head), anchor.max(self.head)))
    }

    pub(crate) fn site_visible(
        &self,
        derived: &DocumentDerived,
        enzyme: usize,
        specific_len: usize,
    ) -> bool {
        let Some(&count) = derived.digest.counts.get(enzyme) else {
            return false;
        };

        self.layers.restriction
            && (self.filter.accepts(count, specific_len) || self.selected.contains(&enzyme))
    }
}

/// Estado de trabajo restaurable de un documento.
///
/// No forma parte de los datos científicos del documento:
/// solo conserva preferencias y vista para reabrir la sesión
/// aproximadamente donde se dejó.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct WorkspaceState {
    #[serde(default)]
    pub zoom: f32,

    #[serde(default)]
    pub view_start: f32,

    #[serde(default)]
    pub selected: Vec<usize>,

    #[serde(default)]
    pub enzyme_query: String,

    #[serde(default)]
    pub show_all_enzymes: bool,

    #[serde(default)]
    pub show_uncut: bool,

    #[serde(default)]
    pub annotations: bool,

    #[serde(default)]
    pub orfs: bool,

    #[serde(default)]
    pub restriction: bool,

    #[serde(default)]
    pub hide_unlikely: bool,

    #[serde(default)]
    pub orf_min_aa: usize,

    #[serde(default)]
    pub code_idx: usize,

    #[serde(default)]
    pub alt_starts: bool,

    #[serde(default)]
    pub show_truncated: bool,

    /// Panel toggles for SnapGene-style layout
    #[serde(default)]
    pub pcr_panel_open: bool,

    #[serde(default)]
    pub gel_panel_open: bool,

    #[serde(default)]
    pub common_features_panel_open: bool,

    #[serde(default)]
    pub common_features_on_map: bool,
}

// ---------- Reconstrucción de análisis ----------

fn empty_digest() -> Digest {
    Digest {
        sites: Vec::new(),
        counts: vec![0; ENZYMES.len()],
    }
}

fn analyse_digest(sequence: &Sequence) -> Digest {
    if sequence.len() <= AUTO_DIGEST_LIMIT {
        Digest::analyse(sequence)
    } else {
        Digest::default()
    }
}

pub(crate) fn relayout(view: &SeqViewState, derived: &mut DocumentDerived) {
    let (lanes, count) = compute_lanes_with_origin(
        &derived.display_sequence,
        view.layers.lane_filter(),
        derived.annotation_count,
    );

    derived.lanes = lanes;
    derived.n_lanes = count;
}

/// Reconstruye exclusivamente las predicciones.
///
/// No elimina ni añade features en la secuencia original.
pub(crate) fn refresh_orfs(
    sequence: &Sequence,
    view: &SeqViewState,
    derived: &mut DocumentDerived,
) {
    derived.predicted_orfs.clear();

    if view.layers.orfs && sequence.kind != SeqKind::Protein && !sequence.is_empty() {
        let code_idx = view.code_idx.min(CODES.len() - 1);

        let code = &CODES[code_idx];

        let options = OrfOptions {
            min_aa: view.orf_min_aa,
            code,
            alt_starts: view.alt_starts,
            truncated: view.show_truncated,
        };

        // El análisis recibe su propia copia normalizada.
        // No modifica el caso de la secuencia original.
        let mut input = sequence.clone();

        input.residues.make_ascii_uppercase();

        let found = orf::find_orfs(&input, &options);

        let found = orf::drop_annotated(found, &sequence.features, sequence.len());

        let composition = orf_score::Composition::of(&input);

        derived.orf_lang = crate::i18n::lang();
        derived.predicted_orfs = found
            .into_iter()
            .enumerate()
            .map(|(index, orf)| {
                let score = orf_score::score(&input, &orf, &composition, code, view.organism);

                let mut feature = orf.into_feature(index + 1);

                score.add_qualifiers(&mut feature);

                feature
            })
            .collect();
    }

    derived.rebuild_display(sequence);

    relayout(view, derived);
}

// ---------- Punto de entrada ----------

pub fn show(ui: &mut egui::Ui, document: &mut Document) -> Option<Document> {
    document.flush_analysis(ui.ctx());

    // Los nombres de los ORFs predichos llevan texto traducido.
    if !document.derived.predicted_orfs.is_empty()
        && document.derived.orf_lang != crate::i18n::lang()
    {
        refresh_orfs(
            &document.data.sequence,
            &document.view,
            &mut document.derived,
        );
    }

    // Zonas de fuera hacia dentro: cabecera, barra de información,
    // pestañas de vista y barra lateral; el resto es la vista.
    let p = palette(ui);
    let mut changes = egui::Panel::top("doc_header")
        .exact_size(DOC_HEADER_H)
        .resizable(false)
        .frame(
            egui::Frame::new()
                .fill(p.surface)
                .inner_margin(egui::Margin::symmetric(spacing::SP_SM as i8, 0)),
        )
        .show(ui, |ui| {
            display_panel::header(
                ui,
                &mut document.data.sequence,
                &mut document.view,
                &document.derived,
            )
        })
        .inner;

    status_bar::show(
        ui,
        &document.data.sequence,
        &document.view,
        &document.data.reaction,
    );

    doc_tabs::view_tabs(ui, &mut document.view.tab);

    if matches!(document.view.tab, DocTab::Map | DocTab::Sequence) {
        let strip = display_panel::side_strip(ui, &document.data.sequence, &mut document.view);
        changes.analysis |= strip.analysis;
        changes.layout |= strip.layout;
    }

    if changes.analysis {
        document.pending = None;
        document.rebuild();
    } else if changes.layout {
        relayout(&document.view, &mut document.derived);
    }

    if document.view.tab == DocTab::Sequence && !document.data.sequence.is_empty() {
        sequence_page::minimap(ui, &document.data.sequence, &mut document.view);
    }

    let view_rect = ui.available_rect_before_wrap();

    let mut command = None;
    let mut new_document = None;

    {
        let Document {
            data,
            view,
            derived,
            search,
            pending,
            ..
        } = &mut *document;

        let marks = if pending.is_some() {
            Marks::empty()
        } else {
            search.marks()
        };

        // Arc permite consultar la representación visual
        // mientras la interfaz modifica otros derivados.
        let display = Arc::clone(&derived.display_sequence);

        egui::CentralPanel::default()
            .frame(
                egui::Frame::new()
                    .fill(p.surface)
                    .inner_margin(spacing::SP_SM as i8),
            )
            .show(ui, |ui| {
                // Las zonas van pegadas; el contenido recupera su separación.
                ui.spacing_mut().item_spacing = ui.ctx().global_style().spacing.item_spacing;
                match view.tab {
                    DocTab::Map => {
                        if data.sequence.is_empty() {
                            map_placeholder(ui, &data.sequence);
                        } else {
                            mapview::show(
                                ui,
                                &display,
                                view,
                                derived,
                                &marks,
                                &data.primers,
                                &data.reaction,
                            );
                        }
                    }

                    DocTab::Sequence => {
                        command = sequence_page::show(ui, data, view, derived, &marks, None, 0.0);
                    }

                    DocTab::Features => {
                        features_page::show(ui, data, view);
                    }

                    DocTab::Enzymes => {
                        digest_ui::enzymes_page(ui, &data.sequence, view, derived);
                    }

                    DocTab::Digest => {
                        digest_ui::digest_page(ui, &data.sequence, view, derived);
                    }

                    DocTab::Primers => {
                        primers_page::show(ui, data, view, &mut derived.primer_sites);
                    }
                }
            });

        feature_menu::show(ui.ctx(), data, &display, view);

        if let Some(requested) = view.request_tab.take() {
            view.tab = requested;
            ui.ctx().request_repaint();
        }

        primers_page::show_editor(ui.ctx(), data, view);
    }

    if document.view.pcr_page_open {
        let ctx = ui.ctx().clone();
        let mut open = document.view.pcr_page_open;
        let width = overlay::dialog_width(&ctx, 960.0);
        let height = overlay::dialog_height(&ctx, 640.0);

        WindowFrame::show_window(
            &ctx,
            egui::Id::unique("pcr_page"),
            "PCR",
            width,
            Some(height),
            false,
            &mut open,
            |ui| {
                egui::ScrollArea::vertical()
                    .id_salt("pcr_page_body_scroll")
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        if let Some(document) = pcr_page::show(
                            ui,
                            &document.data,
                            &mut document.view,
                            &mut document.derived,
                            document.storage.source.clone(),
                        ) {
                            new_document = Some(document);
                        }
                    });
            },
        );

        document.view.pcr_page_open = open;
    }

    if let Some(edit) = document.view.feature_ui.take_feature_move() {
        document.apply_feature_move(edit);
        ui.ctx().request_repaint();
    }

    if let Some(edit) = document.view.feature_ui.take_feature_edit() {
        document.apply_feature_edit(edit);
        ui.ctx().request_repaint();
    }

    common_features::browser(ui.ctx(), &document.data.sequence, &mut document.view);

    if let Some(add) = document.view.feature_ui.common.take_add() {
        let library = crate::features::FeatureLibrary::shared();
        if let Some(entry) = library.entries().get(add.entry) {
            let warning = add.warning;
            let added = document.annotate_common_entry(entry, add.ranges, Strand::Forward);
            if added && let Some(warning) = warning {
                document.view.feature_ui.common.message = Some(warning);
            }
        }
        ui.ctx().request_repaint();
    }

    if let Some(hit) = document.view.feature_ui.common.take_annotate() {
        document.annotate_common_match(hit);
        ui.ctx().request_repaint();
    }

    search_bar::show(ui, document, view_rect);

    if let Some(command) = command {
        match command {
            EditCmd::Replace { start, end, text } => {
                document.replace(start, end, &text);
            }

            EditCmd::Undo => {
                document.undo();
            }

            EditCmd::Redo => {
                document.redo();
            }
        }

        ui.ctx().request_repaint();
    }

    new_document
}

fn map_placeholder(ui: &mut egui::Ui, sequence: &Sequence) {
    let rect = ui.available_rect_before_wrap();

    ui.allocate_rect(rect, Sense::hover());

    let painter = ui.painter();

    let color = ui.visuals().text_color();

    let weak = ui.visuals().weak_text_color();

    let center = rect.center();

    let radius = (rect.width().min(rect.height()) * 0.38).max(40.0);

    match sequence.topology {
        Topology::Circular => {
            painter.circle_stroke(center, radius, Stroke::new(3.0, color));
        }

        Topology::Linear => {
            painter.line_segment(
                [center - vec2(radius, 0.0), center + vec2(radius, 0.0)],
                Stroke::new(3.0, color),
            );
        }
    }

    painter.text(
        center - vec2(0.0, 8.0),
        Align2::CENTER_CENTER,
        &sequence.name,
        FontId::proportional(18.0),
        color,
    );

    painter.text(
        center + vec2(0.0, 14.0),
        Align2::CENTER_CENTER,
        format!("{} {}", sequence.len(), sequence.kind.unit(),),
        FontId::proportional(13.0),
        weak,
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::model::Strand;
    use crate::model::primer::Primer;

    fn sequence() -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.residues = "ATGAAACCCTAA".to_owned();

        sequence
    }

    #[test]
    fn new_document_needs_saving() {
        let document = Document::new(sequence());

        assert!(document.is_dirty());
    }

    #[test]
    fn imported_document_starts_clean() {
        let document = Document::from_import(sequence(), PathBuf::from("example.gb"));

        assert!(!document.is_dirty());
    }

    #[test]
    fn primer_change_marks_document_dirty() {
        let mut document = Document::new(sequence());

        document.mark_saved();

        document.data.primers.push(Primer {
            name: "P1".to_owned(),
            sequence: "ATGAAA".to_owned(),
            tail_len: 0,
            color: None,
        });

        assert!(document.is_dirty());
    }

    #[test]
    fn reaction_change_marks_document_dirty() {
        let mut document = Document::new(sequence());

        document.mark_saved();

        document.data.reaction.oligo_nm = 100.0;

        assert!(document.is_dirty());
    }

    #[test]
    fn feature_move_updates_feature_and_display() {
        let mut sequence = sequence();
        sequence.features.push(Feature {
            name: "gene".to_owned(),
            kind: "gene".to_owned(),
            strand: Strand::Forward,
            ranges: crate::model::single_range(0..3),
            qualifiers: Vec::new(),
        });

        let mut document = Document::new(sequence);
        document.mark_saved();
        document.apply_feature_move(crate::feature_menu::FeatureMove {
            index: 0,
            ranges: crate::model::single_range(2..5),
        });

        assert_eq!(
            document.data.sequence.features[0].ranges,
            crate::model::single_range(2..5)
        );
        assert_eq!(
            document.derived.display_sequence.features[0].ranges,
            crate::model::single_range(2..5)
        );
        assert!(document.is_dirty());
    }

    #[test]
    fn feature_move_is_undoable() {
        let mut sequence = sequence();
        sequence.features.push(Feature {
            name: "gene".to_owned(),
            kind: "gene".to_owned(),
            strand: Strand::Forward,
            ranges: crate::model::single_range(0..3),
            qualifiers: Vec::new(),
        });

        let mut document = Document::new(sequence);
        document.mark_saved();
        document.apply_feature_move(crate::feature_menu::FeatureMove {
            index: 0,
            ranges: crate::model::single_range(4..7),
        });

        assert!(document.is_dirty());
        assert_eq!(
            document.data.sequence.features[0].ranges,
            crate::model::single_range(4..7)
        );

        document.undo();

        assert_eq!(
            document.data.sequence.features[0].ranges,
            crate::model::single_range(0..3)
        );
        assert!(!document.is_dirty());

        document.redo();

        assert_eq!(
            document.data.sequence.features[0].ranges,
            crate::model::single_range(4..7)
        );
        assert!(document.is_dirty());
    }

    #[test]
    fn feature_edit_updates_annotation_and_is_undoable() {
        let mut sequence = sequence();
        let original = Feature {
            name: "gene".to_owned(),
            kind: "gene".to_owned(),
            strand: Strand::Forward,
            ranges: crate::model::single_range(0..3),
            qualifiers: Vec::new(),
        };
        sequence.features.push(original.clone());

        let mut document = Document::new(sequence);
        document.mark_saved();

        let mut updated = original.clone();
        updated.name = "renamed".to_owned();
        updated.ranges = crate::model::single_range(2..5);
        updated
            .qualifiers
            .push(("note".to_owned(), "edited".to_owned()));

        document.apply_feature_edit(crate::ui::feature_editor::FeatureEdit {
            index: Some(0),
            original,
            updated: updated.clone(),
        });

        assert_eq!(document.data.sequence.features[0], updated);
        assert!(document.is_dirty());

        document.undo();

        assert_eq!(document.data.sequence.features[0].name, "gene");
        assert_eq!(
            document.data.sequence.features[0].ranges,
            crate::model::single_range(0..3)
        );

        document.redo();

        assert_eq!(document.data.sequence.features[0], updated);
    }

    #[test]
    fn common_feature_scan_and_annotation_are_undoable() {
        let promoter = "TAATACGACTCACTATAGGG";
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = format!("{}{}{}", "G".repeat(80), promoter, "C".repeat(80));

        let mut document = Document::new(sequence);
        document.mark_saved();

        let count = document.scan_common_features(None);
        let hit = document
            .derived
            .common_feature_matches
            .iter()
            .find(|hit| hit.entry.name == "T7 promoter")
            .cloned()
            .expect("debe encontrar el promotor T7");

        assert!(count >= 1);
        assert_eq!(hit.ranges, crate::model::single_range(80..100));
        assert_eq!(hit.strand, Strand::Forward);

        document.annotate_common_match(hit);

        assert_eq!(document.data.sequence.features.len(), 1);
        assert_eq!(document.data.sequence.features[0].name, "T7 promoter");
        assert!(document.is_dirty());

        document.undo();

        assert!(document.data.sequence.features.is_empty());
        assert!(!document.is_dirty());
    }

    #[test]
    fn common_feature_scan_finds_short_features() {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "TTTTAGGAGGGGGGCCACCATGGAAAA".to_owned();

        let mut document = Document::new(sequence);
        document.scan_common_features(None);

        let names: Vec<&str> = document
            .derived
            .common_feature_matches
            .iter()
            .map(|hit| hit.entry.name.as_str())
            .collect();

        assert!(names.contains(&"Shine-Dalgarno RBS"), "{names:?}");
        assert!(names.contains(&"Kozak sequence"), "{names:?}");
    }

    #[test]
    fn library_annotation_rejects_length_mismatch() {
        let entry = crate::features::FeatureLibraryEntry {
            name: "test entry".to_owned(),
            feature_type: crate::features::FeatureType::Other("test".to_owned()),
            sequence: "ACGTACGTACGT".to_owned(),
            description: String::new(),
            source: String::new(),
            tags: Vec::new(),
        };

        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "A".repeat(40);
        let mut document = Document::new(sequence);
        document.mark_saved();

        assert!(!document.annotate_common_entry(
            &entry,
            crate::model::single_range(0..6),
            Strand::Forward
        ));
        assert!(document.data.sequence.features.is_empty());

        assert!(document.annotate_common_entry(
            &entry,
            crate::model::single_range(0..12),
            Strand::Forward
        ));
        assert_eq!(document.data.sequence.features[0].name, "test entry");
    }

    #[test]
    fn export_does_not_mark_document_saved() {
        let mut document = Document::new(sequence());

        document.record_export(PathBuf::from("example.gb"));

        assert!(document.is_dirty());

        assert!(document.storage.save_path.is_none());
    }

    #[test]
    fn duplicate_copies_data_without_storage_or_saved_state() {
        let mut document = Document::new(sequence());
        document.data.primers.push(Primer {
            name: "P1".to_owned(),
            sequence: "GGATGAAA".to_owned(),
            tail_len: 2,
            color: Some([10, 20, 30]),
        });
        document.mark_saved();
        document.storage.save_path = Some(PathBuf::from("source.grsx"));
        document.storage.export_path = Some(PathBuf::from("source.gb"));

        let mut duplicate = document.duplicate();
        assert!(duplicate.data.same_content(&document.data));
        assert!(duplicate.storage.save_path.is_none());
        assert!(duplicate.storage.export_path.is_none());
        assert!(duplicate.is_dirty());

        duplicate.data.sequence.residues.push('C');
        assert_ne!(
            duplicate.data.sequence.residues,
            document.data.sequence.residues
        );
    }

    #[test]
    fn selection_document_clips_features_and_is_independent() {
        let mut source = Document::new(sequence());
        source.data.sequence.features = vec![
            Feature {
                name: "inside".into(),
                kind: "misc".into(),
                strand: Strand::Forward,
                ranges: crate::model::single_range(2..6),
                qualifiers: Vec::new(),
            },
            Feature {
                name: "overlap".into(),
                kind: "misc".into(),
                strand: Strand::Forward,
                ranges: crate::model::single_range(0..3),
                qualifiers: Vec::new(),
            },
        ];
        source.view.anchor = Some(1);
        source.view.head = 5;

        let mut selected = source
            .selection_copy("Selection".into())
            .expect("valid selection");
        assert_eq!(selected.data.sequence.residues, "TGAAA");
        assert_eq!(selected.data.sequence.topology, Topology::Linear);
        assert_eq!(
            selected.data.sequence.features[0].ranges,
            crate::model::single_range(1..5)
        );
        assert_eq!(
            selected.data.sequence.features[1].ranges,
            crate::model::single_range(0..2)
        );
        assert!(selected.data.primers.is_empty());
        assert!(selected.is_dirty());

        selected.data.sequence.residues.replace_range(0..1, "C");
        assert_eq!(source.data.sequence.residues, "ATGAAACCCTAA");
    }

    #[test]
    fn selection_without_selection_creates_nothing() {
        let document = Document::new(sequence());
        assert!(document.selection_copy("Selection".into()).is_none());
    }

    #[test]
    fn imported_orf_annotation_is_not_deleted() {
        let mut sequence = sequence();

        sequence.features.push(Feature {
            name: "Imported ORF".to_owned(),
            kind: "ORF".to_owned(),
            strand: Strand::Forward,
            ranges: crate::model::single_range(0..9),
            qualifiers: Vec::new(),
        });

        let original = sequence.features.clone();

        let document = Document::new(sequence);

        assert_eq!(document.data.sequence.features, original,);
    }

    #[test]
    fn predictions_do_not_modify_source_sequence() {
        let mut document = Document::new(sequence());

        document.view.orf_min_aa = 1;
        document.view.layers.orfs = true;

        document.rebuild();

        assert!(document.data.sequence.features.is_empty());

        assert_eq!(
            document.derived.display_sequence.features.len(),
            document.derived.predicted_orfs.len(),
        );
    }

    #[test]
    fn reverting_primer_change_restores_clean_content() {
        let mut document = Document::new(sequence());

        document.mark_saved();

        document.data.primers.push(Primer {
            name: "P1".to_owned(),
            sequence: "ATGAAA".to_owned(),
            tail_len: 0,
            color: None,
        });

        assert!(document.is_dirty());

        document.data.primers.clear();

        assert!(!document.is_dirty());
    }

    #[test]
    fn insertion_features_can_be_saved_added_moved_and_copied() {
        let insertion = Feature {
            name: "ins".to_owned(),
            kind: "variation".to_owned(),
            strand: Strand::Forward,
            ranges: crate::model::single_range(2..2),
            qualifiers: Vec::new(),
        };
        let mut original = insertion.clone();
        original.ranges = crate::model::single_range(0..3);
        let mut sequence = sequence();
        sequence.features.push(original.clone());
        let mut document = Document::new(sequence);

        document.apply_feature_edit(crate::ui::feature_editor::FeatureEdit {
            index: Some(0),
            original,
            updated: insertion.clone(),
        });
        assert_eq!(document.data.sequence.features[0], insertion);

        let mut joined = insertion.clone();
        joined.ranges = vec![0..2, 4..4];
        assert!(document.add_annotation(joined));

        document.apply_feature_move(crate::feature_menu::FeatureMove {
            index: 1,
            ranges: vec![1..3, 5..5],
        });
        assert_eq!(document.data.sequence.features[1].ranges, vec![1..3, 5..5]);

        document.view.anchor = Some(1);
        document.view.head = 4;
        let copy = document.selection_copy("copy".to_owned()).unwrap();
        assert_eq!(
            copy.data.sequence.features[0].ranges,
            crate::model::single_range(1..1)
        );
        assert_eq!(copy.data.sequence.features[1].ranges, vec![0..2, 4..4]);
    }

    #[test]
    fn selection_copy_drops_features_left_with_only_insertions() {
        let mut sequence = sequence();
        sequence.features = vec![Feature {
            name: "lost".to_owned(),
            kind: "misc_feature".to_owned(),
            strand: Strand::Forward,
            ranges: vec![2..2, 5..7],
            qualifiers: Vec::new(),
        }];
        let mut document = Document::new(sequence);
        document.view.anchor = Some(1);
        document.view.head = 3;

        let copy = document.selection_copy("copy".to_owned()).unwrap();

        assert!(copy.data.sequence.features.is_empty());
    }
}
