use eframe::egui::{self, Align2, FontId, Sense, Stroke, vec2};
use std::ops::Range;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, Instant};

use crate::analysis::gel::{Agarose, Ladder};
use crate::analysis::genetic_code::CODES;
use crate::analysis::layout::{LaneFilter, compute_lanes_with_origin};
use crate::analysis::orf::{self, OrfOptions};
use crate::analysis::orf_score::{self, Organism};
use crate::analysis::restriction::{Digest, ENZYMES};
use crate::analysis::search::{Marks, SearchState};
use crate::model::edit::{self, History};
use crate::model::{
    DocumentData, Feature, SeqKind, Sequence, Span, Strand, Topology, keeps_feature,
};
use crate::session::grsx::StoredStorage;
use crate::session::{StoredDocument, WorkspaceState};
use crate::ui::common_features;
use crate::ui::digest_ui;
use crate::ui::doc_tabs::DocTab;
use crate::ui::edit_input::EditCmd;
use crate::ui::feature_menu::{self, FeatureUi};
use crate::ui::features_page;
use crate::ui::layout::DOC_HEADER_H;
use crate::ui::mapview;
use crate::ui::pcr_page::{self, PcrDerived, PcrState};
use crate::ui::primers_page::{self, PrimerDerived, PrimersState};
use crate::ui::sequence_page;
use crate::ui::settings;
use crate::ui::settings::EnzymeFilter;
use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame::WindowFrame;
use crate::ui::{display_panel, doc_tabs, overlay, search_bar, status_bar};

const ANALYSIS_DELAY: Duration = Duration::from_millis(400);

pub(crate) const AUTO_DIGEST_LIMIT: usize = 1_000_000;
/// Por encima de este tamaño el desplazamiento de la vista Secuencia avanza a saltos.
pub(crate) const SCROLL_COORD_LIMIT: usize = 50_000_000;

fn coord_warning_needed(len: usize) -> bool {
    len > SCROLL_COORD_LIMIT
}

pub(crate) const TM_MIN_LEN: usize = 6;
pub(crate) const TM_MAX_LEN: usize = 100;

// ---------- Filtro de enzimas ----------

/// Marcos de lectura que se dibujan bajo la secuencia; se guarda su índice en el espacio de trabajo.
#[derive(Clone, Copy, PartialEq, Eq, Default, Debug)]
pub enum FrameMode {
    #[default]
    Off,
    One,
    Three,
    Six,
}

impl FrameMode {
    pub const ALL: [FrameMode; 4] = [Self::Off, Self::One, Self::Three, Self::Six];

    pub fn to_index(self) -> u8 {
        Self::ALL.iter().position(|&m| m == self).unwrap_or(0) as u8
    }

    /// Índice desconocido: `Off`.
    pub fn from_index(index: u8) -> Self {
        Self::ALL.get(index as usize).copied().unwrap_or_default()
    }

    pub fn frames(self) -> &'static [i8] {
        match self {
            Self::Off => &[],
            Self::One => &[1],
            Self::Three => &[1, 2, 3],
            Self::Six => &[1, 2, 3, -1, -2, -3],
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::Off => tr!("Off", "Ninguno"),
            Self::One => tr!("Frame 1", "Marco 1"),
            Self::Three => tr!("3 forward frames", "3 marcos directos"),
            Self::Six => tr!("6 frames", "6 marcos"),
        }
    }
}

/// Colores de las letras de la secuencia; se guarda su índice en el espacio de trabajo.
#[derive(Clone, Copy, PartialEq, Eq, Default, Debug)]
pub enum BaseColors {
    #[default]
    Off,
    Nucleotide,
    Hydrophobicity,
    Charge,
}

impl BaseColors {
    pub fn label(self) -> &'static str {
        match self {
            Self::Off => tr!("Off", "Ninguno"),
            Self::Nucleotide => tr!("Nucleotides", "Nucleótidos"),
            Self::Hydrophobicity => tr!("Hydrophobicity", "Hidrofobicidad"),
            Self::Charge => tr!("Charge", "Carga"),
        }
    }

    const ALL: [BaseColors; 4] = [
        Self::Off,
        Self::Nucleotide,
        Self::Hydrophobicity,
        Self::Charge,
    ];

    pub fn to_index(self) -> u8 {
        Self::ALL.iter().position(|&c| c == self).unwrap_or(0) as u8
    }

    /// Índice desconocido: `Off`.
    pub fn from_index(index: u8) -> Self {
        Self::ALL.get(index as usize).copied().unwrap_or_default()
    }

    pub fn for_kind(kind: SeqKind) -> &'static [BaseColors] {
        match kind {
            SeqKind::Dna | SeqKind::Rna => &[Self::Off, Self::Nucleotide],
            SeqKind::Protein => &[Self::Off, Self::Hydrophobicity, Self::Charge],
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
    /// Colorea por ancestro (solo documentos con procedencia que cuadra).
    pub ancestry: bool,
}

impl Default for Layers {
    fn default() -> Self {
        Self {
            annotations: true,
            orfs: false,
            restriction: true,
            hide_unlikely: false,
            ancestry: false,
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

    /// Colecciones guardadas: pertenecer a una colección también es un cambio pendiente.
    pub(crate) saved_collections: Vec<String>,
}

// ---------- Datos derivados ----------

pub(crate) const MAX_COLLECTIONS: usize = 8;
pub(crate) const MAX_COLLECTION_NAME: usize = 40;

/// Recorta, descarta vacíos y repetidos y acota número y longitud.
pub(crate) fn clean_collections(names: &[String]) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for name in names {
        let name: String = name.trim().chars().take(MAX_COLLECTION_NAME).collect();
        let name = name.trim().to_owned();
        if !name.is_empty() && !out.contains(&name) && out.len() < MAX_COLLECTIONS {
            out.push(name);
        }
    }
    out
}

/// Todo lo contenido aquí es reconstruible.
///
/// display_sequence es una representación para las vistas:
/// anotaciones originales primero y predicciones después.
/// Nunca debe utilizarse como fuente del guardado completo.
pub(crate) struct DocumentDerived {
    pub digest: Digest,

    pub predicted_orfs: Vec<Feature>,

    /// Tramos de procedencia solo de visualización (capa `ancestry`).
    pub ancestry: Vec<Feature>,

    /// El documento tiene tramos de procedencia que mostrar.
    pub ancestry_available: bool,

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
            ancestry: Vec::new(),
            ancestry_available: false,

            lanes: Vec::new(),
            n_lanes: 0,

            display_sequence: Arc::new(sequence.clone()),

            content_revision: 0,

            annotation_count: sequence.features.len(),

            primer_sites: PrimerDerived::default(),

            pcr: PcrDerived::default(),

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
        display.features.extend(self.ancestry.iter().cloned());

        self.content_revision = self.content_revision.wrapping_add(1);
        self.display_sequence = Arc::new(display);
    }
}

// ---------- Documento ----------

/// Identidad de un documento abierto. Solo en memoria: no se guarda.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct DocId(pub(crate) u64);

static NEXT_DOC_ID: AtomicU64 = AtomicU64::new(1);

pub struct Document {
    pub id: DocId,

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
    pub fn from_data(mut data: DocumentData) -> Self {
        data.ensure_uid();

        let mut view = SeqViewState::new(&data.sequence);

        view.layers.orfs &= data.sequence.len() <= AUTO_DIGEST_LIMIT;

        let derived = DocumentDerived::new(&data.sequence);

        let mut document = Self {
            id: DocId(NEXT_DOC_ID.fetch_add(1, Ordering::Relaxed)),
            data,
            view,
            derived,

            history: History::default(),
            storage: DocumentStorage::default(),

            pending: None,
            search: SearchState::default(),
        };

        document.rebuild();
        // shortcut: el offset de ScrollArea de egui es f32: a unos 50 Mb avanza de 4 en 4 px; paginar por tramos si alguien trabaja con cromosomas
        if coord_warning_needed(document.data.sequence.len()) {
            document.derived.pending_message = Some(Ok(trf!(
                "This sequence has {} bases; above {} the Sequence view scrolls in jumps because egui's scroll offset is f32. The map and positions work normally.",
                "Esta secuencia tiene {} bases; por encima de {} la vista Secuencia se desplaza a saltos porque el offset de desplazamiento de egui es f32. El mapa y las posiciones funcionan con normalidad.",
                document.data.sequence.len(),
                SCROLL_COORD_LIMIT
            )));
        }

        document
    }

    /// Documento leído desde un formato de secuencia.
    ///
    /// Establece como referencia el contenido importado.
    /// Esto no lo convierte en un archivo nativo de GenoTools.
    pub fn from_import(imported: crate::formats::ImportedSequence, source: PathBuf) -> Self {
        let mut data = DocumentData::new(imported.sequence);
        data.reaction = settings::current().reaction;
        data.primers = imported.primers;

        let mut document = Self::from_data(data);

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
            Some(saved) => {
                !self.data.same_content(saved)
                    || self.view.collections != self.storage.saved_collections
            }
            None => true,
        }
    }

    /// Debe llamarse tras cargar una referencia guardada
    /// o después de completar un guardado íntegro.
    ///
    /// No debe llamarse tras exportar solo Sequence.
    pub fn mark_saved(&mut self) {
        self.storage.saved_content = Some(self.snapshot());
        self.storage.saved_collections = self.view.collections.clone();
    }

    /// Registra una exportación sin declarar guardados
    /// los datos que ese formato no representa.
    pub fn record_export(&mut self, path: PathBuf) {
        self.storage.export_path = Some(path);
    }

    pub fn duplicate(&self) -> Self {
        let mut data = self.data.clone();
        data.uid = None; // a duplicate is a new document: from_data gives it its own uid
        let mut duplicate = Self::from_data(data);
        duplicate.apply_workspace(&self.workspace());
        duplicate
    }

    pub fn selection_copy(&self, name: String) -> Option<Self> {
        let n = self.data.sequence.len();
        let span = self.view.selection(n)?;
        let residues = self.data.sequence.span_residues(span)?;
        let pieces = span.ranges(n);

        let features = self
            .data
            .sequence
            .features
            .iter()
            .filter_map(|feature| {
                let mut ranges: Vec<std::ops::Range<usize>> = Vec::new();
                let mut join = None;
                let mut offset = 0;
                for piece in &pieces {
                    let (lo, end) = (piece.start, piece.end);
                    if offset > 0 {
                        join = Some(ranges.len());
                    }
                    ranges.extend(feature.ranges.iter().filter_map(|range| {
                        let start = range.start.max(lo);
                        let end = range.end.min(end);
                        (start < end || (range.is_empty() && start == end))
                            .then(|| (start - lo + offset)..(end - lo + offset))
                    }));
                    offset += piece.len();
                }
                // Pieces of one feature that touch at the join become one range.
                if let Some(j) = join.filter(|j| *j > 0 && *j < ranges.len())
                    && ranges[j - 1].end == ranges[j].start
                    && !ranges[j - 1].is_empty()
                    && !ranges[j].is_empty()
                {
                    ranges[j - 1].end = ranges[j].end;
                    ranges.remove(j);
                }

                keeps_feature(&feature.ranges, &ranges).then(|| Feature {
                    ranges,
                    ..feature.clone()
                })
            })
            .collect();

        let sequence = Sequence {
            methylation: Default::default(),
            meta: Default::default(),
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

    fn apply_feature_move(&mut self, edit: crate::ui::feature_menu::FeatureMove) {
        if !Feature::ranges_fit(&edit.ranges, self.data.sequence.len()) {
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
        self.commit_features(before);

        if self.view.feature_ui.properties_index() == Some(edit.index)
            && let Some(feature) = self.data.sequence.features.get(edit.index)
        {
            self.view
                .feature_ui
                .set_properties(Some(edit.index), feature);
        }
    }

    fn apply_feature_delete(&mut self, feature: &Feature) {
        let Some(index) = self
            .data
            .sequence
            .features
            .iter()
            .position(|candidate| candidate == feature)
        else {
            return;
        };

        let before = self.data.sequence.features.clone();
        self.data.sequence.features.remove(index);
        self.commit_features(before);
        if self.view.feature_ui.properties_index() == Some(index) {
            self.view.feature_ui.close_properties();
        }
    }

    fn apply_feature_edit_or_create(&mut self, edit: crate::ui::feature_editor::FeatureEdit) {
        if edit.create {
            self.add_annotation(edit.updated);
        } else {
            self.apply_feature_edit(edit);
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

        if !Feature::ranges_fit(&edit.updated.ranges, self.data.sequence.len()) {
            return;
        }

        let before = self.data.sequence.features.clone();
        self.data.sequence.features[index] = edit.updated.clone();

        if !self.commit_features(before) {
            return;
        }

        self.view
            .feature_ui
            .set_properties(Some(index), &edit.updated);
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

    /// La feature tiene rangos y caben en la secuencia.
    fn can_hold(&self, f: &Feature) -> bool {
        !f.ranges.is_empty() && Feature::ranges_fit(&f.ranges, self.data.sequence.len())
    }

    /// Ya hay una feature con el mismo nombre, tipo, rangos y hebra.
    fn has_same_feature(&self, f: &Feature) -> bool {
        self.data.sequence.features.iter().any(|e| {
            e.name == f.name && e.kind == f.kind && e.ranges == f.ranges && e.strand == f.strand
        })
    }

    pub(crate) fn add_annotation(&mut self, feature: Feature) -> bool {
        if !self.can_hold(&feature) {
            return false;
        }

        if self.has_same_feature(&feature) {
            self.view.feature_ui.common.message = Some(trf!(
                "“{}” is already annotated.",
                "«{}» ya está anotada.",
                feature.name
            ));
            return false;
        }

        let before = self.data.sequence.features.clone();
        self.data.sequence.features.push(feature.clone());
        self.commit_features(before);
        self.view.feature_ui.common.message = Some(trf!(
            "“{}” added to the document.",
            "«{}» añadida al documento.",
            feature.name
        ));

        true
    }

    /// Añade varias features en un solo paso de deshacer; devuelve cuántas se añadieron.
    pub(crate) fn add_annotations(&mut self, features: Vec<Feature>) -> usize {
        let before = self.data.sequence.features.clone();
        let mut added = 0;
        for feature in features {
            if self.can_hold(&feature) && !self.has_same_feature(&feature) {
                self.data.sequence.features.push(feature);
                added += 1;
            }
        }
        if added > 0 {
            self.commit_features(before);
        }
        added
    }

    /// Registra el cambio de features respecto de `before` y, si cambió algo,
    /// reconstruye la vista. Devuelve si hubo cambio.
    fn commit_features(&mut self, before: Vec<Feature>) -> bool {
        let after = self.data.sequence.features.clone();
        if !self.history.record_feature_change(before, after) {
            return false;
        }
        self.derived.rebuild_display(&self.data.sequence);
        relayout(&self.view, &mut self.derived);
        self.search.dirty = true;
        true
    }

    fn rebuild(&mut self) {
        self.derived.digest = analyse_digest(&self.data.sequence);

        let segments = crate::analysis::ancestry::segments(&self.data);
        self.derived.ancestry_available = !segments.is_empty();
        self.view.layers.ancestry &= self.derived.ancestry_available;
        self.derived.ancestry = if self.view.layers.ancestry {
            segments.into_iter().map(ancestry_feature).collect()
        } else {
            Vec::new()
        };

        refresh_orfs(&self.data.sequence, &self.view, &mut self.derived);

        self.search.dirty = true;
    }

    /// Descarta inmediatamente resultados que han
    /// quedado obsoletos y retrasa el recálculo caro.
    fn schedule_analysis(&mut self) {
        self.view.feature_ui.invalidate_alignments();

        self.derived.digest = empty_digest();

        self.derived.predicted_orfs.clear();
        // Tras editar, los tramos de procedencia ya no coincidirían con las bases.
        self.derived.ancestry.clear();
        self.derived.ancestry_available = false;
        self.view.layers.ancestry = false;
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
            EditCmd::ReplaceSpan { span, text } => self.replace_span(span, &text),
            EditCmd::Undo => self.undo(),
            EditCmd::Redo => self.redo(),
        }
    }

    /// Sustituye una selección circular que cruza el origen (una sola entrada de deshacer).
    fn replace_span(&mut self, span: Span, text: &str) {
        let seq = &self.data.sequence;
        if seq.topology != Topology::Circular || !span.wraps(seq.len()) || span.len > seq.len() {
            return;
        }

        let clean = edit::sanitize(seq.kind, text).to_ascii_lowercase();

        if clean.is_empty() && !text.is_empty() {
            return;
        }

        let (residues, features) = edit::replaced_across_origin(seq, span, &clean);

        if self
            .history
            .replace_all(&mut self.data.sequence, residues, features)
        {
            self.view.clear_selection();
            self.view.caret = Some(clean.len());
            self.view.scroll_to = Some(clean.len());
            self.schedule_analysis();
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
            self.view.clear_selection();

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

            gel_documents: self.view.gel_documents.clone(),

            collections: self.view.collections.clone(),

            annotations: self.view.layers.annotations,

            orfs: self.view.layers.orfs,

            restriction: self.view.layers.restriction,

            hide_unlikely: self.view.layers.hide_unlikely,

            ancestry: self.view.layers.ancestry,

            orf_min_aa: self.view.orf_min_aa,

            code_idx: self.view.code_idx,

            alt_starts: self.view.alt_starts,

            show_truncated: self.view.show_truncated,

            pcr_panel_open: self.view.pcr_panel_open,

            gel_panel_open: self.view.gel_panel_open,

            info_panel_open: self.view.info_panel_open,

            common_features_panel_open: self.view.feature_ui.common.panel_open,

            common_features_on_map: self.view.feature_ui.common.show_on_map,

            enzyme_set: self.view.enzyme_set.clone(),

            frames: self.view.frames.to_index(),

            base_colors: self.view.base_colors.to_index(),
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

        self.view.gel_documents = workspace.gel_documents.clone();

        self.view.collections = clean_collections(&workspace.collections);

        self.view.layers.annotations = workspace.annotations;

        self.view.layers.orfs = workspace.orfs;

        self.view.layers.restriction = workspace.restriction;

        self.view.layers.hide_unlikely = workspace.hide_unlikely;

        self.view.layers.ancestry = workspace.ancestry;

        self.view.orf_min_aa = workspace.orf_min_aa.max(1);

        self.view.code_idx = workspace.code_idx.min(CODES.len() - 1);

        self.view.alt_starts = workspace.alt_starts;

        self.view.show_truncated = workspace.show_truncated;

        self.view.pcr_panel_open = workspace.pcr_panel_open;
        self.view.gel_panel_open = workspace.gel_panel_open;
        self.view.info_panel_open = workspace.info_panel_open;
        self.view.feature_ui.common.panel_open = workspace.common_features_panel_open;
        self.view.feature_ui.common.show_on_map = workspace.common_features_on_map;
        self.view.enzyme_set = workspace.enzyme_set.clone();
        self.view.frames = FrameMode::from_index(workspace.frames);
        let colors = BaseColors::from_index(workspace.base_colors);
        self.view.base_colors = if BaseColors::for_kind(self.data.sequence.kind).contains(&colors) {
            colors
        } else {
            BaseColors::Off
        };

        self.rebuild();
    }

    fn select_after(&mut self, range: Range<usize>) {
        self.view.scroll_to = Some(range.start);

        if range.is_empty() {
            self.view.clear_selection();
            self.view.caret = Some(range.start);
        } else {
            self.view.select(range.start, range.end - 1);

            self.view.caret = None;
        }

        self.schedule_analysis();
    }

    /// Reemplaza todo el documento como una edición deshacer-able.
    fn replace_document(&mut self, (residues, features): (String, Vec<Feature>)) -> bool {
        if !self
            .history
            .replace_all(&mut self.data.sequence, residues, features)
        {
            return false;
        }
        self.view.clear_selection();
        self.view.caret = None;
        self.view.feature_ui.close_properties();
        self.schedule_analysis();
        true
    }

    /// Aplica cambios de codones sinónimos (la longitud no cambia). Un tramo contiguo pasa por
    /// `History::apply`; si están dispersos, `replace_all` con las anotaciones sin tocar.
    pub fn apply_codon_changes(
        &mut self,
        changes: &[crate::analysis::silent::CodonChange],
    ) -> bool {
        let rna = self.data.sequence.kind == SeqKind::Rna;
        let mut changes: Vec<_> = changes
            .iter()
            .cloned()
            .map(|mut c| {
                if rna {
                    c.to = c.to.replace('T', "U");
                }
                c
            })
            .collect();
        changes.sort_by_key(|c| c.at);
        let (Some(first), Some(last)) = (changes.first(), changes.last()) else {
            return false;
        };
        let (start, end) = (first.at, last.at + last.to.len());
        let residues = &self.data.sequence.residues;
        let new = crate::analysis::silent::apply_changes(residues, &changes);
        let contiguous = changes
            .windows(2)
            .all(|w| w[0].at + w[0].to.len() == w[1].at);
        let applied = if contiguous && end <= residues.len() {
            let text = new[start..end].to_owned();
            self.history
                .apply(&mut self.data.sequence, start, end, &text)
        } else {
            let features = self.data.sequence.features.clone();
            self.history
                .replace_all(&mut self.data.sequence, new, features)
        };
        if applied {
            self.schedule_analysis();
        }
        applied
    }

    /// Posición para "fijar origen": el cursor o el inicio de la selección.
    pub fn origin_target(&self) -> Option<usize> {
        let n = self.data.sequence.len();
        self.view
            .caret
            .or_else(|| self.view.selection(n).map(|span| span.start))
    }

    /// Hace que la base `k` pase a ser la primera (solo secuencias circulares).
    pub fn set_origin(&mut self, k: usize) -> bool {
        let seq = &self.data.sequence;
        if seq.topology != Topology::Circular || seq.is_empty() || k.is_multiple_of(seq.len()) {
            return false;
        }
        let rotated = edit::rotated(seq, k % seq.len());
        self.replace_document(rotated)
    }

    /// Sustituye el documento por su complemento inverso (solo ácidos nucleicos).
    pub fn reverse_complement_document(&mut self) -> bool {
        if self.data.sequence.kind == SeqKind::Protein {
            return false;
        }
        let rc = edit::reverse_complemented(&self.data.sequence);
        self.replace_document(rc)
    }

    pub fn undo(&mut self) {
        let result = self.history.undo(&mut self.data);
        if result.is_some() {
            self.view.primers.reset_edit_state();
        }
        match result {
            Some(Some(range)) => self.select_after(range),
            Some(None) => self.schedule_analysis(),
            None => {}
        }
    }

    pub fn redo(&mut self) {
        let result = self.history.redo(&mut self.data);
        if result.is_some() {
            self.view.primers.reset_edit_state();
        }
        match result {
            Some(Some(range)) => self.select_after(range),
            Some(None) => self.schedule_analysis(),
            None => {}
        }
    }

    pub fn copy_selection(&self, ctx: &egui::Context) {
        let Some(span) = self.view.selection(self.data.sequence.len()) else {
            return;
        };

        let Some(selected) = self.data.sequence.span_residues(span) else {
            return;
        };

        ctx.copy_text(selected);
    }

    /// Copia la selección al portapapeles y la borra (deshacible).
    pub fn cut_selection(&mut self, ctx: &egui::Context) {
        let n = self.data.sequence.len();
        let Some(span) = self.view.selection(n) else {
            return;
        };
        let Some(text) = self.data.sequence.span_residues(span) else {
            return;
        };
        ctx.copy_text(text);
        self.apply_edit(if span.wraps(n) {
            EditCmd::ReplaceSpan {
                span,
                text: String::new(),
            }
        } else {
            EditCmd::Replace {
                start: span.start,
                end: span.start + span.len,
                text: String::new(),
            }
        });
    }

    /// Pega sobre la selección o en el cursor (como `edit_input`, sin cursor no hace nada).
    pub fn paste_text(&mut self, text: &str) {
        let n = self.data.sequence.len();
        let command = match self.view.selection(n) {
            Some(span) if span.wraps(n) => EditCmd::ReplaceSpan {
                span,
                text: text.to_owned(),
            },
            Some(span) => EditCmd::Replace {
                start: span.start,
                end: span.start + span.len,
                text: text.to_owned(),
            },
            None => {
                let Some(at) = self.view.caret.map(|c| c.min(n)).or((n == 0).then_some(0)) else {
                    return;
                };
                EditCmd::Replace {
                    start: at,
                    end: at,
                    text: text.to_owned(),
                }
            }
        };
        self.apply_edit(command);
    }

    pub fn select_all(&mut self) {
        if !self.data.sequence.is_empty() {
            self.view.select(0, self.data.sequence.len() - 1);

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

        self.view.select(start, end.saturating_sub(1).max(start));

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
                start as f64 + len as f64 / 2.0 - n as f64 / self.view.zoom as f64 / 2.0;
        }
    }
}

// ---------- Estado de vista ----------

pub struct SeqViewState {
    pub(crate) tab: DocTab,

    pub(crate) anchor: Option<usize>,
    pub(crate) head: usize,
    /// La selección cruza el origen (solo circular): va de `head` a `anchor` por el origen.
    pub(crate) wraps: bool,

    pub(crate) filter: EnzymeFilter,

    /// Índices de enzimas elegidas para la digestión.
    pub(crate) selected: Vec<usize>,

    pub(crate) enzyme_query: String,
    pub(crate) show_all_enzymes: bool,
    /// Conjunto que filtra la tabla de enzimas: id integrado o nombre de usuario.
    pub(crate) enzyme_set: Option<String>,

    pub(crate) ladder: Ladder,
    pub(crate) agarose: Agarose,
    pub(crate) show_uncut: bool,

    /// Uids de los otros documentos abiertos cuyo carril se ve en el gel.
    pub(crate) gel_documents: Vec<String>,

    /// Colecciones del documento: la lista global se deriva de los abiertos.
    pub(crate) collections: Vec<String>,

    pub(crate) layers: Layers,

    pub(crate) orf_min_aa: usize,
    pub(crate) code_idx: usize,
    pub(crate) alt_starts: bool,
    pub(crate) show_truncated: bool,
    pub(crate) organism: Organism,
    /// No se guarda en el `.grsx`.
    pub(crate) frames: FrameMode,
    /// No se guarda en el `.grsx`.
    pub(crate) base_colors: BaseColors,

    pub(crate) display_open: bool,

    /// Panel toggles for SnapGene-style layout
    pub(crate) pcr_panel_open: bool,
    pub(crate) pcr_page_open: bool,
    pub(crate) gel_panel_open: bool,
    /// Feature (índice en `seq.features`) enfocada con el teclado en el mapa; transitorio, no se guarda.
    pub(crate) focus_feature: Option<usize>,
    pub(crate) info_panel_open: bool,
    /// No se guarda en el `.grsx`.
    pub(crate) gc_panel_open: bool,

    pub zoom: f32,
    pub view_start: f64,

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

    /// Diálogo de mutagénesis abierto; no se guarda.
    pub(crate) mutagenesis: Option<crate::ui::mutagenesis::MutagenesisState>,

    /// Diálogo de herramientas de codones abierto; no se guarda.
    pub(crate) codon_tools: Option<crate::ui::codon_tools::CodonToolsState>,

    pub request_tab: Option<DocTab>,

    /// Árbol de linaje; la aplicación lo rellena solo con la pestaña History visible. No se guarda.
    pub(crate) history: Vec<crate::ui::history_page::HistoryNode>,
    pub(crate) history_action: Option<crate::ui::history_page::HistoryAction>,

    /// Plegamiento de la pestaña Structure; no se guarda.
    pub(crate) structure: crate::ui::structure_page::StructureState,

    /// Estado del panel de PCR (primers elegidos, opciones, carriles del gel).
    pub(crate) pcr_state: PcrState,
}

impl SeqViewState {
    pub fn new(sequence: &Sequence) -> Self {
        let settings = settings::current();
        let code_idx = sequence
            .features
            .iter()
            .filter(|feature| feature.kind == "CDS")
            .find_map(|feature| feature.qualifier("transl_table"))
            .and_then(crate::analysis::genetic_code::position_of_table)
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
            wraps: false,

            filter: settings.enzyme_filter,

            selected: Vec::new(),

            enzyme_query: String::new(),
            show_all_enzymes: false,
            enzyme_set: None,

            ladder: Ladder::default(),
            agarose: Agarose::default(),
            show_uncut: false,
            gel_documents: Vec::new(),
            collections: Vec::new(),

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
            frames: FrameMode::Off,
            base_colors: BaseColors::Off,

            display_open: false,

            // Panel toggles for SnapGene-style layout
            pcr_panel_open: false,
            pcr_page_open: false,
            gel_panel_open: false,
            focus_feature: None,
            info_panel_open: false,
            gc_panel_open: false,

            zoom: 1.0,
            view_start: 0.0,

            caret: None,
            scroll_to: None,
            scroll_center: false,
            visible_bases: (0, 0),

            feature_ui: FeatureUi::default(),

            primers: PrimersState::default(),

            mutagenesis: None,
            codon_tools: None,

            request_tab: None,
            history: Vec::new(),
            history_action: None,
            structure: Default::default(),
            pcr_state: PcrState::default(),
        }
    }

    /// Selects the bases a feature covers. An insertion site leaves neither a
    /// selection nor a caret, so Delete cannot touch the bases around it.
    pub fn select_feature(&mut self, feature: &Feature, len: usize) {
        match (feature.selectable_span(len), feature.wrapping_span(len)) {
            (Some((start, end)), _) => self.select(start, end),
            (None, Some(span)) => self.select_span(span, len),
            _ => self.clear_selection(),
        }
        self.caret = None;
    }

    /// Multiplies the map zoom, keeping the centre of the view in place.
    pub(crate) fn zoom_by(&mut self, factor: f32, len: usize) {
        let centre = self.view_start + len as f64 / self.zoom as f64 / 2.0;
        self.zoom = (self.zoom * factor).clamp(1.0, mapview::max_zoom(len));
        self.view_start = (centre - len as f64 / self.zoom as f64 / 2.0).max(0.0);
    }

    pub(crate) fn select(&mut self, anchor: usize, head: usize) {
        self.anchor = Some(anchor);
        self.head = head;
        self.wraps = false;
    }

    /// Moves the drag head to `base`; on a circular map crossing base 0 toggles the wrap.
    pub(crate) fn drag_head_to(&mut self, base: usize, n: usize, circular: bool) {
        if circular && self.head.abs_diff(base) > n / 2 {
            self.wraps = !self.wraps;
        }
        self.head = base;
        if self.wraps && Some(base) == self.anchor {
            self.wraps = false;
        }
    }

    pub(crate) fn clear_selection(&mut self) {
        self.anchor = None;
        self.wraps = false;
    }

    /// Selects a span of a sequence of `n` bases, possibly across the origin.
    pub(crate) fn select_span(&mut self, span: Span, n: usize) {
        self.anchor = Some(span.start);
        self.head = (span.start + span.len.saturating_sub(1)) % n.max(1);
        self.wraps = span.wraps(n);
    }

    /// Accessible summary of a canvas: its name, the length and the selection.
    // shortcut: solo resumen y cursor, añadir navegación por features si hay usuarios de lector de pantalla
    pub(crate) fn canvas_summary(&self, name: &str, seq: &Sequence) -> String {
        let n = seq.len();
        let mut text = trf!("{}: {} {}", "{}: {} {}", name, n, seq.kind.unit());
        match self.selection(n) {
            Some(span) if span.len > 0 => text.push_str(&trf!(
                ", selection {}–{} ({})",
                ", selección {}–{} ({})",
                span.start + 1,
                (span.start + span.len - 1) % n.max(1) + 1,
                span.len
            )),
            _ => {}
        }
        text
    }

    /// Selected bases of a sequence of `n` bases (inclusive interval of the drag).
    pub(crate) fn selection(&self, n: usize) -> Option<Span> {
        let anchor = self.anchor?;
        let (lo, hi) = (anchor.min(self.head), anchor.max(self.head));
        Some(if self.wraps {
            Span {
                start: hi,
                len: (n + lo + 1).saturating_sub(hi),
            }
        } else {
            Span {
                start: lo,
                len: hi - lo + 1,
            }
        })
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

impl Document {
    /// Recalcula las coincidencias de la búsqueda si quedaron obsoletas y salta a la pedida.
    pub(crate) fn refresh_search(&mut self) {
        if !self.search.dirty || self.pending.is_some() {
            return;
        }

        let from = self
            .view
            .selection(self.data.sequence.len())
            .map(|span| span.start)
            .or(self.view.caret)
            .unwrap_or(0);

        self.search.refresh(
            &self.derived.display_sequence,
            &self.derived.digest,
            &self.data.primers,
            from,
        );

        if self.search.jump {
            self.search.jump = false;

            if let Some(index) = self.search.current {
                self.goto_hit(index);
            }
        }
    }

    /// Cambia a la vista de mapa, donde se ven los paneles y resultados que abren los menús.
    pub fn show_on_map(&mut self) {
        self.view.tab = DocTab::Map;
    }

    /// Builds a document from an already validated stored document.
    pub fn from_stored(stored: StoredDocument) -> Self {
        let mut document = Document::from_data(stored.data);

        if let Some(workspace) = &stored.workspace {
            document.apply_workspace(workspace);
        }

        document.storage.source = stored.storage.source;

        document.storage.save_path = stored.storage.save_path;

        document.storage.export_path = stored.storage.export_path;

        // Una sesión cargada es una referencia guardada.
        document.mark_saved();

        document
    }
}

impl StoredDocument {
    pub fn from_document(document: &Document) -> Self {
        let mut data = document.data.clone();

        data.sequence.warnings.clear();

        Self {
            data,

            storage: StoredStorage {
                source: document.storage.source.clone(),

                save_path: document.storage.save_path.clone(),

                export_path: document.storage.export_path.clone(),
            },

            workspace: Some(document.workspace()),
        }
    }

    #[cfg(test)]
    pub fn to_document(&self) -> Result<Document, String> {
        let mut stored = self.clone();
        stored.data = self.validated_data()?;
        Ok(Document::from_stored(stored))
    }
}

/// Saves documents as a `.grsx` session.
pub fn save_documents(
    path: impl Into<PathBuf>,
    documents: &[&Document],
    active_document: Option<usize>,
    ancestors: &[crate::session::AncestorBlob],
) -> Result<(), crate::session::SessionSaveError> {
    let snapshots: Vec<StoredDocument> = documents
        .iter()
        .map(|document| StoredDocument::from_document(document))
        .collect();

    crate::session::save_session(path, &snapshots, active_document, ancestors)
}

// ---------- Reconstrucción de análisis ----------

fn empty_digest() -> Digest {
    Digest {
        sites: Vec::new(),
        counts: vec![0; ENZYMES.len()],
        methyl: Vec::new(),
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

/// Feature de visualización de un tramo de procedencia; nunca entra en el documento.
fn ancestry_feature(segment: crate::analysis::ancestry::Segment) -> Feature {
    Feature {
        name: segment.source.clone(),
        kind: "ancestry".to_owned(),
        strand: Strand::Forward,
        ranges: vec![segment.range],
        qualifiers: vec![("ancestor".to_owned(), segment.source)],
    }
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

    if view.layers.orfs
        && sequence.kind != SeqKind::Protein
        && !sequence.is_empty()
        && sequence.len() <= AUTO_DIGEST_LIMIT
    {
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

/// Documento que una vista pide abrir en una pestaña nueva, con su aviso.
pub struct NewDocument {
    pub document: Document,
    pub notice: String,
    /// El producto de PCR siempre es una «copia»; los demás traen su nombre.
    pub as_copy: bool,
}

pub fn show(
    ui: &mut egui::Ui,
    document: &mut Document,
    extra_lanes: &[crate::analysis::gel::GelSource],
) -> Option<NewDocument> {
    // shortcut: per-frame primer clone, fine below ~1k primers; route through Document methods if it ever profiles
    let primers_before = document.data.primers.clone();
    let topology_before = document.data.sequence.topology;
    let meta_before = document.data.sequence.meta.clone();
    let title_before = (
        document.data.sequence.name.clone(),
        document.data.sequence.description.clone(),
    );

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
        &document.derived.digest.counts,
    );

    let with_history = !document.data.parents.is_empty();
    let with_structure = document.view.structure.result.is_some();
    doc_tabs::view_tabs(ui, &mut document.view.tab, with_history, with_structure);

    if matches!(document.view.tab, DocTab::Map | DocTab::Sequence) {
        let strip = display_panel::side_strip(ui, &document.data.sequence, &mut document.view);
        changes.analysis |= strip.analysis;
        changes.layout |= strip.layout;
        if strip.save_map {
            let rect = ui.data(|data| data.get_temp(crate::ui::mapview::map_rect_id()));
            crate::ui::map_export::save_map_dialog(
                ui.ctx(),
                &document.view,
                &mut document.derived,
                rect,
            );
        }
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
    let mut host_changed = false;
    let revision = document.history.version;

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
                            // Antes que los paneles del mapa: el panel Info queda en el borde derecho.
                            if view.info_panel_open {
                                let created = data
                                    .provenance
                                    .as_ref()
                                    .map(crate::model::provenance::created_at);
                                crate::ui::info_panel::show(ui, &mut data.sequence, view, created);
                            }
                            mapview::show(
                                ui,
                                &display,
                                view,
                                derived,
                                &marks,
                                &data.primers,
                                &data.reaction,
                                extra_lanes,
                            );
                        }
                    }

                    DocTab::Sequence => {
                        command = sequence_page::show(ui, data, view, derived, &marks, None);
                    }

                    DocTab::Features => {
                        features_page::show(ui, data, view);
                    }

                    DocTab::Enzymes => {
                        host_changed =
                            digest_ui::enzymes_page(ui, &mut data.sequence, view, derived);
                    }

                    DocTab::Digest => {
                        digest_ui::digest_page(ui, &data.sequence, view, derived, extra_lanes);
                    }

                    DocTab::Primers => {
                        primers_page::show(ui, data, view, &mut derived.primer_sites);
                    }

                    DocTab::History => {
                        view.history_action = crate::ui::history_page::show(ui, &view.history);
                    }

                    DocTab::Structure => {
                        crate::ui::structure_page::show(ui, &data.sequence, view, revision);
                    }
                }
            });

        feature_menu::show(ui.ctx(), data, &display, view);

        if let Some(requested) = view.request_tab.take() {
            view.tab = requested;
            ui.ctx().request_repaint();
        }

        primers_page::show_editor(ui.ctx(), data, view);

        if let Some(mut state) = view.mutagenesis.take() {
            use crate::ui::mutagenesis::{self, Outcome};
            match mutagenesis::show(ui.ctx(), &mut state, data, view.code_idx) {
                None => view.mutagenesis = Some(state),
                Some(Outcome::Cancel) => ui.ctx().request_repaint(),
                Some(Outcome::PrimersOnly(edit)) => {
                    data.primers.extend(mutagenesis::primers_for(
                        data,
                        |taken, suffix| view.primers.next_name(taken, suffix),
                        &edit,
                        state.flank,
                    ));
                    ui.ctx().request_repaint();
                    derived.pending_message = Some(Ok(tr!(
                        "Mutagenesis primers added.",
                        "Primers de mutagénesis añadidos."
                    )
                    .to_owned()));
                }
                Some(Outcome::Create(edit)) => {
                    let (document, name) =
                        mutagenesis::mutated_document(data, &edit, &state.original);
                    new_document = Some(NewDocument {
                        document,
                        notice: trf!(
                            "Mutated document created: {}",
                            "Documento mutado creado: {}",
                            name
                        ),
                        as_copy: false,
                    });
                    ui.ctx().request_repaint();
                }
            }
        }
    }

    if let Some(mut state) = document.view.codon_tools.take() {
        use crate::ui::codon_tools::{self, CodonOutcome};
        match codon_tools::show(
            ui.ctx(),
            &mut state,
            &document.data,
            document.view.code_idx,
            document.history.version,
        ) {
            None => document.view.codon_tools = Some(state),
            Some(CodonOutcome::Cancel) => ui.ctx().request_repaint(),
            Some(CodonOutcome::Apply(changes)) => {
                if document.apply_codon_changes(&changes) {
                    document.derived.pending_message = Some(Ok(trn!(
                        changes.len(),
                        "{} codon changed",
                        "{} codons changed",
                        "{} codón cambiado",
                        "{} codones cambiados",
                        changes.len()
                    )));
                }
                ui.ctx().request_repaint();
            }
            Some(CodonOutcome::NewDocument(sequence)) => {
                new_document = Some(NewDocument {
                    notice: trf!(
                        "Document created: {}",
                        "Documento creado: {}",
                        sequence.name
                    ),
                    document: Document::new(sequence),
                    as_copy: false,
                });
                ui.ctx().request_repaint();
            }
        }
    }

    if host_changed {
        document.pending = None;
        document.rebuild();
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
                if let Some(document) = pcr_page::show(
                    ui,
                    &document.data,
                    &mut document.view,
                    &mut document.derived,
                    document.storage.source.clone(),
                ) {
                    new_document = Some(NewDocument {
                        document,
                        notice: tr!(
                            "PCR product opened in a new tab.",
                            "Producto de PCR abierto en una pestaña nueva."
                        )
                        .to_owned(),
                        as_copy: true,
                    });
                }
            },
        );

        document.view.pcr_page_open = open;
    }

    if let Some(edit) = document.view.feature_ui.take_feature_move() {
        document.apply_feature_move(edit);
        ui.ctx().request_repaint();
    }

    if let Some(edit) = document.view.feature_ui.take_feature_edit() {
        document.apply_feature_edit_or_create(edit);
        ui.ctx().request_repaint();
    }

    if let Some(feature) = document.view.feature_ui.take_feature_delete() {
        document.apply_feature_delete(&feature);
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

    // Antes del undo/redo: si no, el deshacer se registraría como edición nueva.
    document.history.record_meta_change(
        &document.data,
        primers_before,
        topology_before,
        meta_before,
    );
    document
        .history
        .record_title_change(&document.data, title_before);

    if let Some(command) = command {
        document.apply_edit(command);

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
    #[test]
    fn zoom_by_keeps_the_centre_above_f32_limit() {
        let len = 250_000_000;
        let mut view = SeqViewState::new(&sequence());
        view.zoom = 100.0;
        view.view_start = 200_000_001.0;
        let centre = view.view_start + len as f64 / 100.0 / 2.0;
        view.zoom_by(2.0, len);
        let after = view.view_start + len as f64 / view.zoom as f64 / 2.0;
        assert!((after - centre).abs() < 1.0);
    }

    use super::*;

    use crate::model::Strand;
    use crate::model::primer::Primer;

    fn sequence() -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);

        sequence.residues = "ATGAAACCCTAA".to_owned();

        sequence
    }

    #[test]
    fn the_scroll_warning_triggers_only_above_the_limit() {
        assert!(!coord_warning_needed(SCROLL_COORD_LIMIT));
        assert!(coord_warning_needed(SCROLL_COORD_LIMIT + 1));
    }

    #[test]
    fn a_small_sequence_opens_without_a_warning() {
        assert!(Document::new(sequence()).derived.pending_message.is_none());
    }

    #[test]
    fn info_panel_is_closed_by_default() {
        assert!(!Document::new(sequence()).view.info_panel_open);
    }

    #[test]
    fn editing_the_accession_marks_the_document_dirty() {
        let mut document = Document::new(sequence());
        document.mark_saved();
        assert!(!document.is_dirty());
        document.data.sequence.meta.accession = "X1".into();
        assert!(document.is_dirty());
    }

    #[test]
    fn the_info_panel_edits_the_description_and_the_comment() {
        let mut document = Document::new(sequence());
        document.view.info_panel_open = true;
        let mut harness = egui_kittest::Harness::builder()
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui_state(
                |ui, document: &mut Document| {
                    crate::ui::info_panel::show(
                        ui,
                        &mut document.data.sequence,
                        &mut document.view,
                        None,
                    );
                },
                document,
            );
        harness.run();
        use egui_kittest::kittest::Queryable;
        let role = egui::accesskit::Role::MultilineTextInput;
        harness.get_by_role_and_label(role, "Comment").focus();
        harness.run();
        harness
            .get_by_role_and_label(role, "Comment")
            .type_text("hello");
        harness.run();
        assert_eq!(harness.state().data.sequence.meta.comment, "hello");
    }

    #[test]
    fn new_document_gets_a_uid() {
        let first = Document::new(sequence());
        let second = Document::new(sequence());

        assert!(first.data.uid.is_some());
        assert_ne!(first.data.uid, second.data.uid);
    }

    #[test]
    fn loading_a_document_without_uid_assigns_one_and_stays_clean() {
        let data = DocumentData::new(sequence());
        let saved = data.clone();
        assert!(saved.uid.is_none());

        let mut document = Document::from_data(data);
        document.storage.saved_content = Some(saved);

        assert!(document.data.uid.is_some());
        assert!(!document.is_dirty());
    }

    #[test]
    fn new_document_needs_saving() {
        let document = Document::new(sequence());

        assert!(document.is_dirty());
    }

    #[test]
    fn imported_document_starts_clean() {
        let imported = crate::formats::ImportedSequence {
            sequence: sequence(),
            primers: vec![Primer {
                name: "P1".to_owned(),
                sequence: "ATGAAA".to_owned(),
                tail_len: 0,
                color: None,
            }],
        };

        let document = Document::from_import(imported, PathBuf::from("example.gb"));

        assert!(!document.is_dirty());
        assert_eq!(document.data.primers.len(), 1);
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

    fn codon_change(at: usize, from: &str, to: &str) -> crate::analysis::silent::CodonChange {
        crate::analysis::silent::CodonChange {
            at,
            from: from.into(),
            to: to.into(),
        }
    }

    #[test]
    fn codon_changes_go_through_history_and_undo_restores_the_sequence() {
        let mut sequence = sequence();
        sequence.residues = "GAGTTCAAA".to_owned();
        let mut document = Document::new(sequence);
        assert!(document.apply_codon_changes(&[codon_change(0, "GAG", "GAA")]));
        assert_eq!(document.data.sequence.residues, "GAATTCAAA");
        document.undo();
        assert_eq!(document.data.sequence.residues, "GAGTTCAAA");
        document.redo();
        assert_eq!(document.data.sequence.residues, "GAATTCAAA");
    }

    #[test]
    fn scattered_codon_changes_keep_the_features() {
        let mut sequence = sequence();
        sequence.residues = "GAGTTCAAA".to_owned();
        sequence.features.push(Feature {
            name: "gene".to_owned(),
            kind: "gene".to_owned(),
            strand: Strand::Forward,
            ranges: crate::model::single_range(0..9),
            qualifiers: Vec::new(),
        });
        let features = sequence.features.clone();
        let mut document = Document::new(sequence);
        assert!(
            document.apply_codon_changes(&[
                codon_change(0, "GAG", "GAA"),
                codon_change(6, "AAA", "AAG"),
            ])
        );
        assert_eq!(document.data.sequence.residues, "GAATTCAAG");
        assert_eq!(document.data.sequence.features, features);
        document.undo();
        assert_eq!(document.data.sequence.residues, "GAGTTCAAA");
        assert_eq!(document.data.sequence.features, features);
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
        document.apply_feature_move(crate::ui::feature_menu::FeatureMove {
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
        document.apply_feature_move(crate::ui::feature_menu::FeatureMove {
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
    fn feature_delete_is_undoable() {
        let mut sequence = sequence();
        let feature = Feature {
            name: "gene".to_owned(),
            kind: "gene".to_owned(),
            strand: Strand::Forward,
            ranges: crate::model::single_range(0..3),
            qualifiers: Vec::new(),
        };
        sequence.features.push(feature.clone());
        let mut document = Document::new(sequence);
        document.mark_saved();

        document.apply_feature_delete(&feature);
        assert!(document.data.sequence.features.is_empty());
        assert!(document.is_dirty());

        document.undo();
        assert_eq!(document.data.sequence.features, vec![feature]);
    }

    #[test]
    fn delete_menu_item_removes_the_feature_and_undo_restores_it() {
        use egui_kittest::kittest::Queryable;

        let mut sequence = sequence();
        let feature = Feature {
            name: "gene".to_owned(),
            kind: "gene".to_owned(),
            strand: Strand::Forward,
            ranges: crate::model::single_range(0..3),
            qualifiers: Vec::new(),
        };
        sequence.features.push(feature.clone());
        let mut document = Document::new(sequence);
        document.mark_saved();
        document
            .view
            .feature_ui
            .open_menu(&feature, egui::pos2(20.0, 20.0));

        let mut harness = egui_kittest::Harness::builder()
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui_state(
                |ui, document: &mut Document| {
                    crate::ui::feature_menu::show(
                        ui.ctx(),
                        &document.data,
                        &document.data.sequence,
                        &mut document.view,
                    );
                },
                document,
            );
        harness.run();
        harness.get_by_label("Delete feature").click();
        harness.run();

        let document = harness.state_mut();
        let requested = document.view.feature_ui.take_feature_delete().unwrap();
        document.apply_feature_delete(&requested);
        assert!(document.data.sequence.features.is_empty());
        assert!(document.is_dirty());

        document.undo();
        assert_eq!(document.data.sequence.features, vec![feature]);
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
            create: false,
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
    fn annotating_slippage_rewrites_the_ranges_and_is_undoable() {
        let mut sequence = sequence();
        let cds = Feature {
            name: "frame".to_owned(),
            kind: "CDS".to_owned(),
            strand: Strand::Forward,
            ranges: crate::model::single_range(0..12),
            qualifiers: Vec::new(),
        };
        sequence.features.push(cds.clone());
        let mut document = Document::new(sequence);
        document.mark_saved();
        let n = document.data.sequence.len();
        let updated = crate::analysis::codons::annotate_slippage(&cds, 6, -1, n).unwrap();
        document.apply_feature_edit(crate::ui::feature_editor::FeatureEdit {
            index: None,
            original: cds.clone(),
            updated: updated.clone(),
            create: false,
        });
        assert_eq!(document.data.sequence.features[0].ranges, vec![0..6, 5..12]);
        document.undo();
        assert_eq!(document.data.sequence.features[0], cds);
        document.redo();
        assert_eq!(document.data.sequence.features[0], updated);
    }

    #[test]
    fn annotating_several_crispr_guides_undoes_in_one_step() {
        use crate::analysis::crispr::{find_guides, guide_feature};
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "TTACGTTGCAAGTACATGCAATTGGTTACGTTGCAAGTACATGCAATAGGTT".to_owned();
        let mut document = Document::new(sequence);
        document.mark_saved();
        let n = document.data.sequence.len();
        let features: Vec<_> = find_guides(&document.data.sequence)
            .iter()
            .enumerate()
            .map(|(i, g)| guide_feature(g, &format!("sgRNA {}", i + 1), n))
            .collect();
        assert!(features.len() >= 2, "{}", features.len());
        assert_eq!(document.add_annotations(features.clone()), features.len());
        document.undo();
        assert!(document.data.sequence.features.is_empty());
    }

    #[test]
    fn common_feature_scan_and_annotation_are_undoable() {
        let promoter = "TAATACGACTCACTATAGGG";
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = format!("{}{}{}", "G".repeat(80), promoter, "C".repeat(80));

        let mut document = Document::new(sequence);
        document.mark_saved();

        let hit = crate::features::scan(
            crate::features::FeatureLibrary::shared().entries(),
            &document.data.sequence.residues,
            &crate::features::MatchOptions::default(),
        )
        .into_iter()
        .find(|hit| hit.entry.name == "T7 promoter")
        .expect("debe encontrar el promotor T7");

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
        assert_ne!(duplicate.data.uid, document.data.uid);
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

    fn circular_ten() -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "ACGTACGTAC".to_owned();
        sequence.topology = Topology::Circular;
        sequence
    }

    #[test]
    fn typing_over_wrapping_selection_is_one_undo_step() {
        let mut document = Document::new(circular_ten());
        document.view.select_span(Span { start: 8, len: 4 }, 10);
        document.apply_edit(EditCmd::ReplaceSpan {
            span: Span { start: 8, len: 4 },
            text: "T".to_owned(),
        });
        assert_eq!(document.data.sequence.residues, "tGTACGT");
        assert_eq!(document.view.caret, Some(1));
        document.undo();
        assert_eq!(document.data.sequence.residues, "ACGTACGTAC");
        assert!(!document.history.can_undo());
    }

    #[test]
    fn wrapping_replace_ignored_on_linear_document() {
        let mut sequence = circular_ten();
        sequence.topology = Topology::Linear;
        let mut document = Document::new(sequence);
        document.apply_edit(EditCmd::ReplaceSpan {
            span: Span { start: 8, len: 4 },
            text: "T".to_owned(),
        });
        assert_eq!(document.data.sequence.residues, "ACGTACGTAC");
        assert!(!document.history.can_undo());
    }

    #[test]
    fn copy_selection_across_origin_yields_four_bases() {
        let sequence = circular_ten();
        let mut view = SeqViewState::new(&sequence);
        view.select_span(Span { start: 8, len: 4 }, 10);
        let span = view.selection(10).unwrap();
        assert_eq!(sequence.span_residues(span).as_deref(), Some("ACAC"));
    }

    fn create_edit(document: &mut Document) -> crate::ui::feature_editor::FeatureEdit {
        let n = document.data.sequence.len();
        let ranges = document.view.selection(n).unwrap().ranges(n);
        let feature = Feature {
            name: "New feature".to_owned(),
            kind: "misc_feature".to_owned(),
            strand: Strand::Forward,
            ranges,
            qualifiers: Vec::new(),
        };
        crate::ui::feature_editor::FeatureEdit {
            index: None,
            original: feature.clone(),
            updated: feature,
            create: true,
        }
    }

    #[test]
    fn create_feature_from_wrapping_selection_adds_two_range_feature() {
        let mut document = Document::new(circular_ten());
        document.view.select_span(Span { start: 8, len: 4 }, 10);
        let edit = create_edit(&mut document);
        document.apply_feature_edit_or_create(edit);
        let features = &document.data.sequence.features;
        assert_eq!(features.len(), 1);
        assert_eq!(features[0].ranges, vec![8..10, 0..2]);
        assert_eq!(features[0].kind, "misc_feature");
    }

    #[test]
    fn create_feature_is_undoable() {
        let mut document = Document::new(circular_ten());
        document.mark_saved();
        document.view.select_span(Span { start: 8, len: 4 }, 10);
        let edit = create_edit(&mut document);
        document.apply_feature_edit_or_create(edit);
        assert!(document.is_dirty());
        document.undo();
        assert!(document.data.sequence.features.is_empty());
        assert!(!document.is_dirty());
    }

    #[test]
    fn commit_features_skips_rebuild_when_nothing_changed() {
        let mut document = Document::new(sequence());
        document.search.dirty = false;
        let before = document.data.sequence.features.clone();
        assert!(!document.commit_features(before));
        assert!(!document.search.dirty);
    }

    #[test]
    fn undo_and_redo_to_the_saved_residues_are_clean() {
        let mut document = Document::new(sequence());
        document.mark_saved();

        document
            .history
            .apply(&mut document.data.sequence, 0, 0, "GG");
        assert!(document.is_dirty());

        document.undo();
        assert!(!document.is_dirty());

        document.redo();
        assert!(document.is_dirty());

        // Una rama nueva tras deshacer no se confunde con lo guardado.
        document.redo();
        document.mark_saved();
        document.undo();
        assert!(document.is_dirty());
        document
            .history
            .apply(&mut document.data.sequence, 0, 0, "TT");
        assert!(document.is_dirty());
    }

    #[test]
    fn selection_copy_across_origin_is_four_bp_linear() {
        let mut sequence = circular_ten();
        sequence.features = vec![Feature {
            name: "wrap".to_owned(),
            kind: "misc_feature".to_owned(),
            strand: Strand::Forward,
            ranges: vec![9..10, 0..1],
            qualifiers: Vec::new(),
        }];
        let mut document = Document::new(sequence);
        document.view.select_span(Span { start: 8, len: 4 }, 10);
        let copy = document.selection_copy("copy".to_owned()).unwrap();
        assert_eq!(copy.data.sequence.residues, "ACAC");
        assert_eq!(copy.data.sequence.topology, Topology::Linear);
        assert_eq!(copy.data.sequence.features[0].ranges, vec![1..3]);
    }

    #[test]
    fn select_feature_crossing_origin_selects_wrapping_span() {
        let sequence = circular_ten();
        let mut view = SeqViewState::new(&sequence);
        let feature = Feature {
            name: "wrap".to_owned(),
            kind: "misc_feature".to_owned(),
            strand: Strand::Forward,
            ranges: vec![8..10, 0..2],
            qualifiers: Vec::new(),
        };
        view.select_feature(&feature, 10);
        assert_eq!(view.selection(10), Some(Span { start: 8, len: 4 }));
    }

    fn dragging(anchor: usize, steps: &[usize], circular: bool) -> SeqViewState {
        let mut view = SeqViewState::new(&Sequence::new_empty(SeqKind::Dna));
        view.select(anchor, anchor);
        for &base in steps {
            view.drag_head_to(base, 10, circular);
        }
        view
    }

    #[test]
    fn drag_across_origin_on_circular_map_wraps() {
        let view = dragging(2, &[1, 0, 9, 8], true);
        assert!(view.wraps);
        assert_eq!(view.selection(10), Some(Span { start: 8, len: 5 }));
    }

    #[test]
    fn circular_drag_can_select_more_than_half() {
        let view = dragging(1, &[3, 5, 7, 9], true);
        assert!(!view.wraps);
        assert_eq!(view.selection(10), Some(Span { start: 1, len: 9 }));
    }

    #[test]
    fn linear_map_drag_never_wraps() {
        let view = dragging(2, &[0, 9], false);
        assert!(!view.wraps);
        assert_eq!(view.selection(10), Some(Span { start: 2, len: 8 }));
    }

    #[test]
    fn drag_back_through_origin_unwraps() {
        let view = dragging(2, &[1, 0, 9, 0], true);
        assert!(!view.wraps);
        assert_eq!(view.selection(10), Some(Span { start: 0, len: 3 }));
    }

    #[test]
    fn clicking_wrapping_site_selects_whole_site() {
        let site = crate::analysis::restriction::Site {
            enzyme: 0,
            start: 8,
            len: 6,
            forward: true,
            top_cut: 8,
            bottom_cut: 8,
        };
        let mut view = SeqViewState::new(&Sequence::new_empty(SeqKind::Dna));
        view.select_span(site.span(), 10);
        assert_eq!(view.selection(10), Some(Span { start: 8, len: 6 }));
        assert_eq!(view.selection(10), Some(site.span()));
    }

    #[test]
    fn select_resets_wrap() {
        let mut view = SeqViewState::new(&Sequence::new_empty(SeqKind::Dna));
        view.select_span(Span { start: 8, len: 4 }, 10);
        assert!(view.wraps);
        assert_eq!(view.selection(10), Some(Span { start: 8, len: 4 }));
        view.select(1, 3);
        assert!(!view.wraps);
        view.select_span(Span { start: 8, len: 4 }, 10);
        view.clear_selection();
        assert!(!view.wraps && view.selection(10).is_none());
    }

    #[test]
    fn selection_reversed_drag_is_same_span() {
        let mut view = SeqViewState::new(&Sequence::new_empty(SeqKind::Dna));
        view.select(5, 2);
        assert_eq!(view.selection(10), Some(Span { start: 2, len: 4 }));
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

    fn document_with_ancestry() -> Document {
        use crate::analysis::overlap::Orientation;
        use crate::model::provenance::{
            CloningPartRef, CloningProvenance, JunctionRef, Provenance,
        };
        let part = |name: &str, len: usize| CloningPartRef {
            name: name.to_owned(),
            topology: Topology::Linear,
            length: len,
            source: None,
            fingerprint: String::new(),
            enzymes: Vec::new(),
            fragment_start: 0,
            fragment_len: len,
            orientation: Orientation::Forward,
        };
        let junction = |position| JunctionRef {
            position,
            end: String::new(),
            enzymes: String::new(),
        };
        let mut data = DocumentData::new(sequence());
        data.provenance = Some(Provenance::Cloning(CloningProvenance {
            created_at: String::new(),
            application: String::new(),
            vector: part("vec", 8),
            inserts: vec![part("ins", 4)],
            junctions: vec![junction(8), junction(0)],
            product_len: 12,
            topology: Topology::Circular,
            dropped_features: Vec::new(),
            protocol: None,
        }));
        Document::from_data(data)
    }

    #[test]
    fn the_ancestry_layer_adds_display_only_features() {
        let mut document = document_with_ancestry();
        assert!(document.derived.ancestry_available);
        assert!(document.derived.display_sequence.features.is_empty());

        document.view.layers.ancestry = true;
        document.rebuild();

        let shown = &document.derived.display_sequence.features;
        assert_eq!(shown.len(), 2);
        assert!(shown.iter().all(|f| f.kind == "ancestry"));
        assert_eq!(shown[1].qualifier("ancestor"), Some("ins"));
        assert!(
            document
                .derived
                .lanes
                .iter()
                .all(|&lane| lane != crate::analysis::layout::HIDDEN)
        );

        // Tras una edición la capa se apaga: los tramos mentirían.
        document.apply_edit(EditCmd::Replace {
            start: 0,
            end: 0,
            text: "A".to_owned(),
        });
        assert!(!document.view.layers.ancestry);
        assert!(document.derived.ancestry.is_empty());
    }

    #[test]
    fn the_ancestry_layer_does_not_touch_the_document() {
        let mut document = document_with_ancestry();
        let before = document.data.clone();
        document.view.layers.ancestry = true;
        document.rebuild();
        assert!(document.data.same_content(&before));
        assert!(document.data.sequence.features.is_empty());
        assert!(!document.is_dirty() || document.storage.saved_content.is_none());
        // Sin procedencia que cuadre no hay capa que mostrar.
        let mut plain = Document::new(sequence());
        plain.view.layers.ancestry = true;
        plain.rebuild();
        assert!(!plain.derived.ancestry_available && !plain.view.layers.ancestry);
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
    fn set_origin_is_undoable_and_restores_clean_state() {
        let mut seq = sequence();
        seq.topology = Topology::Circular;
        let mut document = Document::new(seq);
        document.mark_saved();
        document.view.caret = Some(3);

        assert!(!document.set_origin(12), "k == n is the current origin");
        assert!(document.set_origin(3));
        assert_eq!(document.data.sequence.residues, "AAACCCTAAATG");
        assert!(document.is_dirty());
        assert_eq!(document.view.caret, None);

        document.undo();
        assert_eq!(document.data.sequence.residues, "ATGAAACCCTAA");
        assert!(!document.is_dirty());
    }

    #[test]
    fn set_origin_needs_circular() {
        let mut document = Document::new(sequence());
        assert!(!document.set_origin(3));
        assert_eq!(document.data.sequence.residues, "ATGAAACCCTAA");
    }

    #[test]
    fn reverse_complement_document_is_undoable() {
        let mut document = Document::new(sequence());
        document.mark_saved();
        assert!(document.reverse_complement_document());
        assert_eq!(document.data.sequence.residues, "TTAGGGTTTCAT");
        assert!(document.is_dirty());
        document.undo();
        assert_eq!(document.data.sequence.residues, "ATGAAACCCTAA");
        assert!(!document.is_dirty());
        document.redo();
        assert_eq!(document.data.sequence.residues, "TTAGGGTTTCAT");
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
            create: false,
        });
        assert_eq!(document.data.sequence.features[0], insertion);

        let mut joined = insertion.clone();
        joined.ranges = vec![0..2, 4..4];
        assert!(document.add_annotation(joined));

        document.apply_feature_move(crate::ui::feature_menu::FeatureMove {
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

    #[test]
    fn orfs_are_not_scanned_above_the_auto_limit() {
        let mut big = Sequence::new_empty(SeqKind::Dna);
        big.residues = "ATG".repeat(AUTO_DIGEST_LIMIT / 3 + 1);
        assert!(big.len() > AUTO_DIGEST_LIMIT);
        let mut view = SeqViewState::new(&big);
        view.layers.orfs = true;
        let mut derived = DocumentDerived::new(&big);
        refresh_orfs(&big, &view, &mut derived);
        assert!(derived.predicted_orfs.is_empty());
    }
}
