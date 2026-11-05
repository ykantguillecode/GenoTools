use eframe::egui::{self, Align2, FontId, Sense, Stroke, vec2};
use std::ops::Range;
use std::path::PathBuf;
use std::time::{Duration, Instant};

pub use crate::analysis::codons::{is_orf_kind, protein_kda, translation_of};
pub use crate::analysis::iupac::complement;
pub use crate::analysis::layout::HIDDEN;
pub use crate::ui::colors::display_color;
pub use crate::ui::doc_tabs::DocTab;
pub use crate::ui::feature_draw::{draw_codon_letters, feature_tip};

use crate::analysis::gel::{Agarose, Ladder};
use crate::analysis::layout::{LaneFilter, compute_lanes};
use crate::analysis::tm::TmParams;
use crate::feature_menu::{self, FeatureUi};
use crate::genetic_code::CODES;
use crate::mapview;
use crate::model::edit::{self, History};
use crate::model::{Feature, SeqKind, Sequence, Topology};
use crate::orf::{self, OrfOptions};
use crate::orf_score::{self, Organism};
use crate::restriction::{Digest, ENZYMES};
use crate::search::{Marks, SearchState};
use crate::ui::digest_ui;
use crate::ui::edit_input::EditCmd;
use crate::ui::primers_page;
use crate::ui::sequence_page;
use crate::ui::status_bar;
use crate::ui::{display_panel, doc_tabs, search_bar};

const ANALYSIS_DELAY: Duration = Duration::from_millis(400);
pub(crate) const AUTO_DIGEST_LIMIT: usize = 1_000_000;
/// Rango de longitudes de selección para el que se muestra la Tm en la barra de estado.
pub(crate) const TM_MIN_LEN: usize = 6;
pub(crate) const TM_MAX_LEN: usize = 100;

/// Espacio reservado arriba de cada página para el selector flotante.
pub const TOP_PAD: f32 = 48.0;

// ---------- Filtro de enzimas ----------

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum EnzymeFilter {
    Off,
    Unique6,
    Unique,
    UniqueDual,
    All,
}

impl EnzymeFilter {
    pub(crate) const MODES: [EnzymeFilter; 5] = [
        EnzymeFilter::Off,
        EnzymeFilter::Unique6,
        EnzymeFilter::Unique,
        EnzymeFilter::UniqueDual,
        EnzymeFilter::All,
    ];

    pub(crate) fn label(self) -> &'static str {
        match self {
            EnzymeFilter::Off => "None",
            EnzymeFilter::Unique6 => "Unique 6+ cutters",
            EnzymeFilter::Unique => "Unique cutters",
            EnzymeFilter::UniqueDual => "Unique & dual cutters",
            EnzymeFilter::All => "All cutters",
        }
    }

    pub(crate) fn accepts(self, count: usize, specific_len: usize) -> bool {
        match self {
            EnzymeFilter::Off => false,
            EnzymeFilter::Unique6 => count == 1 && specific_len >= 6,
            EnzymeFilter::Unique => count == 1,
            EnzymeFilter::UniqueDual => count == 1 || count == 2,
            EnzymeFilter::All => count >= 1,
        }
    }
}

// ---------- Capas de visualización ----------

/// Capas que se pueden mostrar u ocultar desde el menú Display.
/// Para añadir una nueva (primers, etc.): un campo aquí, su valor en `Default`,
/// su casilla en `display_contents` y su regla de visibilidad donde se dibuje.
#[derive(Clone, Copy)]
pub(crate) struct Layers {
    /// Features que vienen en el archivo (GenBank).
    pub annotations: bool,
    /// ORFs detectados por el programa.
    pub orfs: bool,
    /// Sitios de restricción.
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

// ---------- Documento y estado de vista ----------

pub struct Document {
    pub seq: Sequence,
    pub view: SeqViewState,
    pub history: History,
    /// Archivo del que se abrió.
    pub source: Option<PathBuf>,
    /// Archivo en el que se ha guardado desde la aplicación (Ctrl+S sobrescribe este).
    pub save_path: Option<PathBuf>,
    /// Momento del último cambio, mientras falte recalcular digestión y ORFs.
    pub(crate) pending: Option<Instant>,
    /// Estado de la búsqueda.
    pub(crate) search: SearchState,
}

impl Document {
    pub fn new(mut seq: Sequence) -> Self {
        let digest = if seq.len() <= AUTO_DIGEST_LIMIT {
            Digest::analyse(&seq)
        } else {
            seq.warnings
                .push("Secuencia muy larga: análisis de restricción desactivado".into());
            Digest::default()
        };
        let mut view = SeqViewState::new(&seq, digest);

        // ORFs activados por defecto, salvo en secuencias enormes.
        view.layers.orfs = seq.len() <= AUTO_DIGEST_LIMIT;
        refresh_orfs(&mut seq, &mut view);

        Self {
            seq,
            view,
            history: History::default(),
            source: None,
            save_path: None,
            pending: None,
            search: SearchState::default(),
        }
    }

    /// Recalcula todo lo que depende de la secuencia tras un cambio.
    fn rebuild(&mut self) {
        let Document { seq, view, .. } = self;
        view.digest = if seq.len() <= AUTO_DIGEST_LIMIT {
            Digest::analyse(seq)
        } else {
            Digest::default()
        };
        refresh_orfs(seq, view);
        self.search.dirty = true;
    }

    /// Tras un cambio: lo barato ahora; lo caro cuando se deje de teclear.
    fn schedule_analysis(&mut self) {
        let Document {
            seq, view, pending, ..
        } = self;
        view.digest = empty_digest();
        relayout(seq, view);
        *pending = Some(Instant::now());
    }

    /// Se llama cada fotograma: recalcula si ha pasado el retardo, o pide otro repintado.
    fn flush_analysis(&mut self, ctx: &egui::Context) {
        if let Some(t) = self.pending {
            let elapsed = t.elapsed();
            if elapsed >= ANALYSIS_DELAY {
                self.pending = None;
                self.rebuild();
            } else {
                ctx.request_repaint_after(ANALYSIS_DELAY - elapsed);
            }
        }
    }

    fn replace(&mut self, start: usize, end: usize, text: &str) {
        let clean = edit::sanitize(self.seq.kind, text).to_ascii_lowercase();
        if clean.is_empty() && !text.is_empty() {
            return; // se ha tecleado algo no válido: se ignora
        }
        let lo = start.min(end).min(self.seq.len());
        if self.history.apply(&mut self.seq, start, end, &clean) {
            self.view.anchor = None;
            self.view.caret = Some(lo + clean.len());
            self.view.scroll_to = Some(lo + clean.len());
            self.schedule_analysis();
        }
    }

    fn select_after(&mut self, r: Range<usize>) {
        self.view.scroll_to = Some(r.start);
        if r.is_empty() {
            self.view.anchor = None;
            self.view.caret = Some(r.start);
        } else {
            self.view.anchor = Some(r.start);
            self.view.head = r.end - 1;
            self.view.caret = None;
        }
        self.schedule_analysis();
    }

    pub fn undo(&mut self) {
        if let Some(r) = self.history.undo(&mut self.seq) {
            self.select_after(r);
        }
    }

    pub fn redo(&mut self) {
        if let Some(r) = self.history.redo(&mut self.seq) {
            self.select_after(r);
        }
    }

    pub fn copy_selection(&self, ctx: &egui::Context) {
        if let Some((lo, hi)) = self.view.selection() {
            ctx.copy_text(self.seq.residues[lo..=hi].to_owned());
        }
    }

    pub fn select_all(&mut self) {
        if !self.seq.is_empty() {
            self.view.anchor = Some(0);
            self.view.head = self.seq.len() - 1;
            self.view.caret = None;
        }
    }

    pub fn open_search(&mut self) {
        self.search.open = true;
        self.search.focus = true;
    }

    /// Selecciona el resultado `i` de la búsqueda y lleva la vista hasta él.
    pub(crate) fn goto_hit(&mut self, i: usize) {
        let n = self.seq.len();
        let Some(h) = self.search.hits.get(i) else {
            return;
        };
        let (start, len) = (h.start, h.len);
        let end = (start + len).min(n);

        self.view.anchor = Some(start);
        self.view.head = end.saturating_sub(1).max(start);
        self.view.caret = None;
        self.view.scroll_to = Some(start);
        if matches!(self.view.tab, DocTab::Enzymes | DocTab::Digest) {
            self.view.tab = DocTab::Sequence;
        }
        if self.view.zoom > 1.0 {
            self.view.view_start =
                start as f32 + len as f32 / 2.0 - n as f32 / self.view.zoom / 2.0;
        }
    }
}

pub struct SeqViewState {
    pub(crate) tab: DocTab,
    pub(crate) anchor: Option<usize>,
    pub(crate) head: usize,
    pub(crate) lanes: Vec<usize>,
    pub(crate) n_lanes: usize,
    pub(crate) digest: Digest,
    pub(crate) filter: EnzymeFilter,
    pub(crate) selected: Vec<usize>, // índices de enzimas elegidos para la digestión
    pub(crate) enzyme_query: String,
    pub(crate) show_all_enzymes: bool,
    pub(crate) ladder: Ladder,
    pub(crate) layers: Layers,
    pub(crate) orf_min_aa: usize,
    pub(crate) code_idx: usize,
    pub(crate) alt_starts: bool,
    pub(crate) show_truncated: bool,
    pub(crate) display_open: bool,
    pub zoom: f32,
    pub view_start: f32,
    pub(crate) caret: Option<usize>,
    pub(crate) scroll_to: Option<usize>, // posición a la que desplazar la vista en el siguiente fotograma
    pub(crate) agarose: Agarose,
    pub(crate) show_uncut: bool,
    pub(crate) organism: Organism,
    pub(crate) feature_ui: FeatureUi,
    pub(crate) reaction: TmParams,
    pub(crate) primers: crate::ui::primers_page::PrimersState,
    /// Pestaña solicitada por otra vista; se consume en el selector de pestañas.
    pub request_tab: Option<crate::ui::doc_tabs::DocTab>,
}

impl SeqViewState {
    fn new(seq: &Sequence, digest: Digest) -> Self {
        let layers = Layers::default();
        let (lanes, n_lanes) = compute_lanes(seq, layers.lane_filter());

        // Si el archivo declara /transl_table en alguna CDS, se usa ese código genético.
        let code_idx = seq
            .features
            .iter()
            .filter(|f| f.kind == "CDS")
            .find_map(|f| f.qualifier("transl_table"))
            .and_then(|v| v.trim().parse::<u8>().ok())
            .and_then(|id| CODES.iter().position(|c| c.id == id))
            .unwrap_or(0);

        Self {
            // Cambiar a DocTab::Map si prefieres abrir en el mapa.
            tab: DocTab::Sequence,
            anchor: None,
            head: 0,
            lanes,
            n_lanes,
            digest,
            filter: EnzymeFilter::Unique6,
            selected: Vec::new(),
            enzyme_query: String::new(),
            show_all_enzymes: false,
            ladder: Ladder::default(),
            layers,
            orf_min_aa: 100,
            code_idx,
            alt_starts: false,
            show_truncated: false,
            display_open: false,
            zoom: 1.0,
            view_start: 0.0,
            caret: None,
            scroll_to: None,
            agarose: Agarose::default(),
            show_uncut: false,
            organism: Organism::default(),
            feature_ui: FeatureUi::default(),
            reaction: TmParams::default(),
            primers: crate::ui::primers_page::PrimersState::default(),
            request_tab: None,
        }
    }

    pub(crate) fn selection(&self) -> Option<(usize, usize)> {
        self.anchor.map(|a| (a.min(self.head), a.max(self.head)))
    }

    /// ¿Se dibuja este sitio de restricción? Respeta la capa, el filtro y los enzimas elegidos.
    pub(crate) fn site_visible(&self, enzyme: usize, specific_len: usize) -> bool {
        self.layers.restriction
            && (self
                .filter
                .accepts(self.digest.counts[enzyme], specific_len)
                || self.selected.contains(&enzyme))
    }
}

/// Digestión vacía pero válida (con el contador por enzima a cero).
fn empty_digest() -> Digest {
    Digest {
        sites: Vec::new(),
        counts: vec![0; ENZYMES.len()],
    }
}

pub(crate) fn relayout(seq: &Sequence, view: &mut SeqViewState) {
    let (lanes, n_lanes) = compute_lanes(seq, view.layers.lane_filter());
    view.lanes = lanes;
    view.n_lanes = n_lanes;
}

/// Quita los ORFs anteriores, detecta los nuevos si la capa está activa y reasigna carriles.
/// Los ORFs que ya están anotados como CDS en el archivo no se duplican.
pub(crate) fn refresh_orfs(seq: &mut Sequence, view: &mut SeqViewState) {
    seq.features.retain(|f| !is_orf_kind(&f.kind));

    if view.layers.orfs && seq.kind != SeqKind::Protein && !seq.is_empty() {
        let opts = OrfOptions {
            min_aa: view.orf_min_aa,
            code: &CODES[view.code_idx],
            alt_starts: view.alt_starts,
            truncated: view.show_truncated,
        };
        let had_lower = seq.residues.bytes().any(|b| b.is_ascii_lowercase());
        let original = had_lower.then(|| seq.residues.clone());
        if had_lower {
            seq.residues.make_ascii_uppercase();
        }
        let found = orf::find_orfs(seq, &opts);
        if let Some(o) = original {
            seq.residues = o;
        }
        let found = orf::drop_annotated(found, &seq.features, seq.len());
        let comp = orf_score::Composition::of(seq);
        let code = &CODES[view.code_idx];
        let organism = view.organism;
        let new: Vec<Feature> = found
            .into_iter()
            .enumerate()
            .map(|(i, o)| {
                let sc = orf_score::score(seq, &o, &comp, code, organism);
                let mut f = o.into_feature(i + 1);
                sc.add_qualifiers(&mut f);
                f
            })
            .collect();
        seq.features.extend(new);
    }
    relayout(seq, view);
}

// ---------- Punto de entrada ----------

pub fn show(ui: &mut egui::Ui, doc: &mut Document) {
    doc.flush_analysis(ui.ctx());
    let mut cmd = None;
    let origin;
    {
        let Document {
            seq,
            view,
            search,
            pending,
            ..
        } = doc;
        let marks = if pending.is_some() {
            Marks::empty()
        } else {
            search.marks()
        };
        display_panel::header(ui, seq, view);
        status_bar::show(ui, seq, view);
        // El selector flotante se ancla aquí, donde empieza el visor.
        origin = ui.next_widget_position();
        match view.tab {
            DocTab::Map => {
                ui.add_space(TOP_PAD);
                if seq.is_empty() {
                    map_placeholder(ui, seq);
                } else {
                    mapview::show(ui, seq, view, &marks);
                }
            }
            DocTab::Sequence => cmd = sequence_page::show(ui, seq, view, &marks),
            DocTab::Enzymes => digest_ui::enzymes_page(ui, seq, view),
            DocTab::Digest => digest_ui::digest_page(ui, seq, view),
            DocTab::Primers => primers_page::show(ui, seq, view),
        }
        feature_menu::show(ui.ctx(), seq, view);

        if let Some(requested) = view.request_tab.take() {
            view.tab = requested;
            ui.ctx().request_repaint();
        }

        doc_tabs::selector(ui, origin, &mut view.tab);

        // Ventana compartida: puede abrirse desde cualquier pestaña.
        primers_page::show_editor(ui.ctx(), seq, view);
    }

    search_bar::show(ui, doc, origin);

    if let Some(cmd) = cmd {
        match cmd {
            EditCmd::Replace { start, end, text } => doc.replace(start, end, &text),
            EditCmd::Undo => doc.undo(),
            EditCmd::Redo => doc.redo(),
        }
        ui.ctx().request_repaint();
    }
}

/// Marcador del mapa para secuencias vacías.
fn map_placeholder(ui: &mut egui::Ui, seq: &Sequence) {
    let rect = ui.available_rect_before_wrap();
    ui.allocate_rect(rect, Sense::hover());

    let p = ui.painter();
    let color = ui.visuals().text_color();
    let weak = ui.visuals().weak_text_color();
    let center = rect.center();
    let r = (rect.width().min(rect.height()) * 0.38).max(40.0);

    match seq.topology {
        Topology::Circular => p.circle_stroke(center, r, Stroke::new(3.0, color)),
        Topology::Linear => p.line_segment(
            [center - vec2(r, 0.0), center + vec2(r, 0.0)],
            Stroke::new(3.0, color),
        ),
    };
    p.text(
        center - vec2(0.0, 8.0),
        Align2::CENTER_CENTER,
        &seq.name,
        FontId::proportional(18.0),
        color,
    );
    p.text(
        center + vec2(0.0, 14.0),
        Align2::CENTER_CENTER,
        format!("{} {}", seq.len(), seq.kind.unit()),
        FontId::proportional(13.0),
        weak,
    );
}
