use eframe::egui::{self, Align, Align2, Color32, FontId, Layout, Pos2, Rect, Sense, Shape, Stroke, StrokeKind, vec2};
use crate::search::{Marks, Mode, SearchState};
use crate::genetic_code::CODES;
use crate::mapview;
use crate::model::{Feature, SeqKind, Sequence, Strand, Topology};
use crate::orf::{self, OrfOptions};
use crate::restriction::{Digest, ENZYMES};
use crate::model::edit::{self, History};
use std::ops::Range;
use std::path::PathBuf;
use crate::feature_menu::{self, FeatureUi};
use crate::analysis::gel::{Agarose, Ladder};
use crate::ui::digest_ui;
use std::time::{Duration, Instant};
use crate::orf_score::{Organism, self};
const ANALYSIS_DELAY: Duration = Duration::from_millis(400);
const MAX_LANES: usize = 8;
pub(crate) const HIDDEN: usize = usize::MAX;
const AUTO_DIGEST_LIMIT: usize = 1_000_000;
const ORF_PRESETS: [usize; 7] = [30, 50, 75, 100, 150, 200, 300];

/// Espacio reservado arriba de cada página para el selector flotante.
pub const TOP_PAD: f32 = 48.0;

// ---------- Pestañas del documento ----------

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum DocTab {
    Map,
    Sequence,
    Enzymes,
    Digest,
}

impl DocTab {
    const ALL: [DocTab; 4] = [
        DocTab::Map,
        DocTab::Sequence,
        DocTab::Enzymes,
        DocTab::Digest,
    ];

    fn label(self) -> &'static str {
        match self {
            DocTab::Map => "Map",
            DocTab::Sequence => "Sequence",
            DocTab::Enzymes => "Enzymes",
            DocTab::Digest => "Digest",
        }
    }
}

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
    const MODES: [EnzymeFilter; 5] = [
        EnzymeFilter::Off,
        EnzymeFilter::Unique6,
        EnzymeFilter::Unique,
        EnzymeFilter::UniqueDual,
        EnzymeFilter::All,
    ];

    fn label(self) -> &'static str {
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
/// su casilla en `display_menu` y su regla de visibilidad donde se dibuje.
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
        Self { annotations: true, orfs: false, restriction: true, hide_unlikely: false }
    }
}

fn is_orf_kind(kind: &str) -> bool {
    kind.starts_with("ORF")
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
    pending: Option<Instant>,
    /// Estado de la búsqueda.
    search: SearchState,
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

        Self { seq, view, history: History::default(), source: None, save_path: None, pending: None, search: SearchState::default() }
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
        let Document { seq, view, pending, .. } = self;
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
    fn goto_hit(&mut self, i: usize) {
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
            self.view.view_start = start as f32 + len as f32 / 2.0 - n as f32 / self.view.zoom / 2.0;
        }
    }
}

pub struct SeqViewState {
    pub(crate) tab: DocTab,
    pub(crate) anchor: Option<usize>,
    pub(crate) head: usize,
    pub(crate) lanes: Vec<usize>,
    n_lanes: usize,
    pub(crate) digest: Digest,
    pub(crate) filter: EnzymeFilter,
    pub(crate) selected: Vec<usize>, // índices de enzimas elegidos para la digestión
    pub(crate) enzyme_query: String,
    pub(crate) show_all_enzymes: bool,
    pub(crate) ladder: Ladder,
    pub(crate) layers: Layers,
    orf_min_aa: usize,
    code_idx: usize,
    alt_starts: bool,
    show_truncated: bool,
    display_open: bool,
    pub zoom: f32,
    pub view_start: f32,
    pub(crate) caret: Option<usize>,
    pub(crate) scroll_to: Option<usize>, // posición a la que desplazar la vista en el siguiente fotograma
    pub(crate) agarose: Agarose,
    pub(crate) show_uncut: bool,
    organism: Organism,
    pub(crate) feature_ui: FeatureUi,
}

impl SeqViewState {
    fn new(seq: &Sequence, digest: Digest) -> Self {
        let layers = Layers::default();
        let (lanes, n_lanes) = compute_lanes(seq, &layers);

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
        }
    }

    pub(crate) fn selection(&self) -> Option<(usize, usize)> {
        self.anchor.map(|a| (a.min(self.head), a.max(self.head)))
    }

    /// ¿Se dibuja este sitio de restricción? Respeta la capa, el filtro y los enzimas elegidos.
    pub(crate) fn site_visible(&self, enzyme: usize, specific_len: usize) -> bool {
        self.layers.restriction
            && (self.filter.accepts(self.digest.counts[enzyme], specific_len)
                || self.selected.contains(&enzyme))
    }
}

/// Digestión vacía pero válida (con el contador por enzima a cero).
fn empty_digest() -> Digest {
    Digest { sites: Vec::new(), counts: vec![0; ENZYMES.len()] }
}

/// Reparte las features visibles en carriles sin solapes. Las anotaciones tienen prioridad
/// (por posición) y los ORFs entran después, de mayor a menor. Las capas ocultas quedan en HIDDEN.
fn frame_of(f: &Feature) -> i32 {
    f.qualifier("frame")
        .and_then(|v| v.trim().parse::<i32>().ok())
        .unwrap_or(0)
}

fn lane_is_free(lane: &[(usize, usize)], ranges: &[(usize, usize)]) -> bool {
    ranges
        .iter()
        .all(|&(s, e)| lane.iter().all(|&(os, oe)| e <= os || s >= oe))
}

/// Reparte las features visibles en carriles sin solapes. Las anotaciones van primero
/// (por posición) y los ORFs después, con una fila por marco de lectura.
/// Las capas ocultas quedan en HIDDEN.
fn compute_lanes(seq: &Sequence, layers: &Layers) -> (Vec<usize>, usize) {
    let visible = |f: &Feature| {
        f.kind != "source"
            && if is_orf_kind(&f.kind) {
                layers.orfs
                    && !(layers.hide_unlikely && f.qualifier("orf_verdict") == Some("unlikely"))
            } else {
                layers.annotations
            }
    };
    let ranges_of = |i: usize| -> Vec<(usize, usize)> {
        seq.features[i].ranges.iter().map(|r| (r.start, r.end)).collect()
    };

    let mut lanes = vec![HIDDEN; seq.features.len()];
    let mut occupied: Vec<Vec<(usize, usize)>> = Vec::new();

    let mut annots: Vec<usize> = (0..seq.features.len())
        .filter(|&i| visible(&seq.features[i]) && !is_orf_kind(&seq.features[i].kind))
        .collect();
    annots.sort_by_key(|&i| seq.features[i].start());

    for i in annots {
        let ranges = ranges_of(i);
        match occupied.iter().position(|lane| lane_is_free(lane, &ranges)) {
            Some(l) => {
                occupied[l].extend(ranges);
                lanes[i] = l;
            }
            None if occupied.len() < MAX_LANES => {
                occupied.push(ranges);
                lanes[i] = occupied.len() - 1;
            }
            None => {}
        }
    }

    let mut orfs: Vec<usize> = (0..seq.features.len())
        .filter(|&i| visible(&seq.features[i]) && is_orf_kind(&seq.features[i].kind))
        .collect();
    orfs.sort_by_key(|&i| {
        let f = &seq.features[i];
        let fr = frame_of(f);
        (fr < 0, fr.abs(), f.start())
    });

    let mut frame_lane: Vec<(i32, usize)> = Vec::new();
    for i in orfs {
        let fr = frame_of(&seq.features[i]);
        let ranges = ranges_of(i);
        let known = frame_lane.iter().find(|(f, _)| *f == fr).map(|&(_, l)| l);
        let lane = match known {
            Some(l) if lane_is_free(&occupied[l], &ranges) => Some(l),
            _ if occupied.len() < MAX_LANES => {
                occupied.push(Vec::new());
                Some(occupied.len() - 1)
            }
            _ => None,
        };
        if let Some(l) = lane {
            occupied[l].extend(ranges);
            lanes[i] = l;
            if known.is_none() {
                frame_lane.push((fr, l));
            }
        }
    }
    (lanes, occupied.len())
}

fn relayout(seq: &Sequence, view: &mut SeqViewState) {
    let (lanes, n_lanes) = compute_lanes(seq, &view.layers);
    view.lanes = lanes;
    view.n_lanes = n_lanes;
}

/// Quita los ORFs anteriores, detecta los nuevos si la capa está activa y reasigna carriles.
/// Los ORFs que ya están anotados como CDS en el archivo no se duplican.
fn refresh_orfs(seq: &mut Sequence, view: &mut SeqViewState) {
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

// ---------- Geometría de la vista de secuencia ----------

struct Metrics {
    cw: f32,
    row_h: f32,
    lane_h: f32,
    block_h: f32,
    gutter: f32,
    enz_h: f32,
    bpl: usize,
    n_rows: usize,
    n_lanes: usize,
    len: usize,
}

impl Metrics {
    fn n_blocks(&self) -> usize {
        self.len.div_ceil(self.bpl)
    }

    fn lanes_top(&self) -> f32 {
        self.enz_h + self.n_rows as f32 * self.row_h + 2.0
    }

    fn x_of(&self, left: f32, i: usize) -> f32 {
        left + (i + i / 10) as f32 * self.cw
    }

    fn x_end(&self, left: f32, e: usize) -> f32 {
        self.x_of(left, e - 1) + self.cw
    }

    fn hit(&self, origin: Pos2, pos: Pos2) -> (usize, Option<usize>) {
        let rel = pos - origin;
        let b = ((rel.y.max(0.0) / self.block_h) as usize).min(self.n_blocks() - 1);
        let in_y = rel.y - b as f32 * self.block_h;
        let lane = if self.n_lanes > 0 && in_y >= self.lanes_top() {
            let l = ((in_y - self.lanes_top()) / self.lane_h) as usize;
            (l < self.n_lanes).then_some(l)
        } else {
            None
        };
        let ux = ((rel.x - self.gutter) / self.cw).max(0.0) as usize;
        let idx = ((ux / 11) * 10 + (ux % 11).min(9)).min(self.bpl - 1);
        ((b * self.bpl + idx).min(self.len - 1), lane)
    }
        /// Posición del cursor (límite entre bases) más cercana al puntero.
    fn boundary(&self, origin: Pos2, pos: Pos2) -> usize {
        let rel = pos - origin;
        let b = ((rel.y.max(0.0) / self.block_h) as usize).min(self.n_blocks() - 1);
        let ux = ((rel.x - self.gutter) / self.cw).max(0.0);
        let g = (ux / 11.0).floor();
        let within = (ux - g * 11.0).min(10.0);
        let col = (g * 10.0 + within).round() as usize;
        (b * self.bpl + col.min(self.bpl)).min(self.len)
    }
}

enum EditCmd {
    Replace { start: usize, end: usize, text: String },
    Undo,
    Redo,
}

#[derive(Default)]
struct Keys {
    undo: bool,
    redo: bool,
    cut: bool,
    back: bool,
    del: bool,
    left: bool,
    right: bool,
    home: bool,
    end: bool,
    text: String,
}

/// Teclado del editor. Mueve el cursor directamente y devuelve, como mucho, una edición por fotograma.
fn edit_input(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState) -> Option<EditCmd> {
    if ui.ctx().egui_wants_keyboard_input() {
        return None;
    }
    let len = seq.len();

    let k = ui.input(|i| {
        let cmd = i.modifiers.command;
        let mut k = Keys::default();
        k.undo = cmd && !i.modifiers.shift && i.key_pressed(egui::Key::Z);
        k.redo = cmd && (i.key_pressed(egui::Key::Y) || (i.modifiers.shift && i.key_pressed(egui::Key::Z)));
        for e in &i.events {
            match e {
                egui::Event::Text(t) | egui::Event::Paste(t) => k.text.push_str(t),
                egui::Event::Cut => k.cut = true,
                _ => {}
            }
        }
        k.back = i.key_pressed(egui::Key::Backspace);
        k.del = i.key_pressed(egui::Key::Delete);
        k.left = i.key_pressed(egui::Key::ArrowLeft);
        k.right = i.key_pressed(egui::Key::ArrowRight);
        k.home = i.key_pressed(egui::Key::Home);
        k.end = i.key_pressed(egui::Key::End);
        k
    });

    if k.undo {
        return Some(EditCmd::Undo);
    }
    if k.redo {
        return Some(EditCmd::Redo);
    }

    let sel = view.selection();
    // Zona sobre la que actuar: la selección o, si no hay, el cursor.
    let target: Option<(usize, usize)> = match sel {
        Some((lo, hi)) => Some((lo, (hi + 1).min(len))),
        None => match view.caret {
            Some(c) => Some((c.min(len), c.min(len))),
            None if len == 0 => Some((0, 0)),
            None => None,
        },
    };

    if k.cut {
        if let Some((a, b)) = target {
            if a < b {
                ui.ctx().copy_text(seq.residues[a..b].to_owned());
                return Some(EditCmd::Replace { start: a, end: b, text: String::new() });
            }
        }
    }
    if !k.text.is_empty() {
        if let Some((a, b)) = target {
            return Some(EditCmd::Replace { start: a, end: b, text: k.text });
        }
    }
    if k.back || k.del {
        if sel.is_some() {
            if let Some((a, b)) = target {
                return Some(EditCmd::Replace { start: a, end: b, text: String::new() });
            }
        } else if let Some(c) = view.caret {
            let c = c.min(len);
            if k.back && c > 0 {
                return Some(EditCmd::Replace { start: c - 1, end: c, text: String::new() });
            }
            if k.del && c < len {
                return Some(EditCmd::Replace { start: c, end: c + 1, text: String::new() });
            }
        }
    }

    if k.left || k.right || k.home || k.end {
        let new = if k.home {
            0
        } else if k.end {
            len
        } else if k.left {
            match sel {
                Some((lo, _)) => lo,
                None => view.caret.unwrap_or(0).saturating_sub(1),
            }
        } else {
            match sel {
                Some((_, hi)) => (hi + 1).min(len),
                None => (view.caret.unwrap_or(0) + 1).min(len),
            }
        };
        view.anchor = None;
        view.caret = Some(new);
        view.caret = Some(new);
        view.scroll_to = Some(new);
    }
    None
}

// ---------- Punto de entrada ----------

pub fn show(ui: &mut egui::Ui, doc: &mut Document) {
    doc.flush_analysis(ui.ctx());
    let mut cmd = None;
    let origin;
    {
        let Document { seq, view, search, pending, .. } = doc;
        let marks = if pending.is_some() { Marks::empty() } else { search.marks() };
        header(ui, seq, view);
        status_bar(ui, seq, view);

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
            DocTab::Sequence => cmd = sequence_page(ui, seq, view, &marks),
            DocTab::Enzymes => digest_ui::enzymes_page(ui, seq, view),
            DocTab::Digest => digest_ui::digest_page(ui, seq, view),
        }
        feature_menu::show(ui.ctx(), seq, view);
        tab_selector(ui, origin, &mut view.tab);
    }

    search_bar(ui, doc, origin);

    if let Some(cmd) = cmd {
        match cmd {
            EditCmd::Replace { start, end, text } => doc.replace(start, end, &text),
            EditCmd::Undo => doc.undo(),
            EditCmd::Redo => doc.redo(),
        }
        ui.ctx().request_repaint();
    }
}

/// Barra de búsqueda flotante (Ctrl+F), junto al selector de pestañas.
fn search_bar(ui: &mut egui::Ui, doc: &mut Document, origin: Pos2) {
    if ui.input(|i| i.modifiers.command && i.key_pressed(egui::Key::F)) {
        doc.search.open = true;
        doc.search.focus = true;
    }
    if !doc.search.open {
        return;
    }

    // Recalcular resultados cuando hace falta (y no hay un análisis pendiente).
    if doc.search.dirty && doc.pending.is_none() {
        let from = doc
            .view
            .selection()
            .map(|s| s.0)
            .or(doc.view.caret)
            .unwrap_or(0);
        doc.search.refresh(&doc.seq, &doc.view.digest, from);
        if doc.search.jump {
            doc.search.jump = false;
            if let Some(i) = doc.search.current {
                doc.goto_hit(i);
            }
        }
    }

    let ctx = ui.ctx().clone();
    let id = ui.make_persistent_id("search_bar");
    let (mut close, mut changed) = (false, false);
    let mut step: Option<bool> = None;

    egui::Area::new(id)
        .order(egui::Order::Foreground)
        .fixed_pos(origin + vec2(320.0, 10.0))
        .show(&ctx, |ui| {
            egui::Frame::popup(ui.style()).show(ui, |ui| {
                ui.horizontal(|ui| {
                    for (m, label) in [
                        (Mode::Sequence, "Sequence"),
                        (Mode::Enzyme, "Enzyme"),
                        (Mode::Feature, "Feature"),
                    ] {
                        if ui.selectable_value(&mut doc.search.mode, m, label).changed() {
                            changed = true;
                        }
                    }
                });
                ui.horizontal(|ui| {
                    let te = ui.add(
                        egui::TextEdit::singleline(&mut doc.search.query)
                            .hint_text("Search…")
                            .desired_width(190.0),
                    );
                    if doc.search.focus {
                        te.request_focus();
                        doc.search.focus = false;
                    }
                    if te.changed() {
                        changed = true;
                    }
                    if te.lost_focus() {
                        let (enter, esc, shift) = ui.input(|i| {
                            (
                                i.key_pressed(egui::Key::Enter),
                                i.key_pressed(egui::Key::Escape),
                                i.modifiers.shift,
                            )
                        });
                        if enter {
                            step = Some(!shift);
                            te.request_focus();
                        }
                        if esc {
                            close = true;
                        }
                    }

                    if ui.small_button("↑").clicked() {
                        step = Some(false);
                    }
                    if ui.small_button("↓").clicked() {
                        step = Some(true);
                    }
                    let info = match doc.search.current {
                        Some(i) => format!("{}/{}", i + 1, doc.search.hits.len()),
                        None if doc.search.query.trim().is_empty() => String::new(),
                        None => "No matches".to_owned(),
                    };
                    ui.weak(info);
                    if ui.small_button("×").clicked() {
                        close = true;
                    }
                });
            });
        });

    if changed {
        doc.search.dirty = true;
        doc.search.jump = true;
        ui.ctx().request_repaint();
    }
    if let Some(forward) = step {
        if let Some(i) = doc.search.step(forward) {
            doc.goto_hit(i);
        }
    }
    if close {
        doc.search.open = false;
    }
}

/// Píldora flotante con las pestañas, arriba a la izquierda del visor.
fn tab_selector(ui: &mut egui::Ui, origin: Pos2, current: &mut DocTab) {
    let font = FontId::proportional(13.0);
    let (h, pad) = (30.0, 12.0);

    let v = ui.visuals();
    let bg = v.window_fill;
    let border = v.widgets.noninteractive.bg_stroke.color;
    let strong = v.strong_text_color();
    let weak = v.weak_text_color();
    let text = v.text_color();
    let accent = v.selection.stroke.color;

    let widths: Vec<f32> = DocTab::ALL
        .iter()
        .map(|t| {
            ui.painter()
                .layout_no_wrap(t.label().to_owned(), font.clone(), text)
                .size()
                .x
                + 2.0 * pad
        })
        .collect();
    let total: f32 = widths.iter().sum();

    let rect = Rect::from_min_size(origin + vec2(12.0, 10.0), vec2(total, h));
    let radius = egui::CornerRadius::same(9);
    let painter = ui.painter();
    painter.rect_filled(
        rect.translate(vec2(0.0, 2.0)).expand(1.0),
        radius,
        Color32::from_black_alpha(50),
    );
    painter.rect_filled(rect, radius, bg);
    painter.rect_stroke(rect, radius, Stroke::new(1.0, border), StrokeKind::Inside);

    let mut x = rect.left();
    for (t, w) in DocTab::ALL.into_iter().zip(widths) {
        let item = Rect::from_min_size(Pos2::new(x, rect.top()), vec2(w, h));
        let resp = ui.interact(item, ui.make_persistent_id(("doc_tab", t.label())), Sense::click());
        if resp.hovered() {
            ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
        }
        let active = *current == t;
        if resp.clicked() {
            *current = t;
        }

        let color = if active {
            strong
        } else if resp.hovered() {
            text
        } else {
            weak
        };
        let painter = ui.painter();
        painter.text(item.center(), Align2::CENTER_CENTER, t.label(), font.clone(), color);
        if active {
            painter.line_segment(
                [
                    Pos2::new(item.left() + pad * 0.6, rect.bottom() - 3.0),
                    Pos2::new(item.right() - pad * 0.6, rect.bottom() - 3.0),
                ],
                Stroke::new(2.0, accent),
            );
        }
        x += w;
    }
}

fn header(ui: &mut egui::Ui, seq: &mut Sequence, view: &mut SeqViewState) {
    let topology_before = seq.topology;
    let mut relayout_needed = false;
    let mut orf_dirty = false;
    let mut anchor: Option<Pos2> = None;

    ui.add_space(6.0);
    ui.horizontal(|ui| {
        ui.heading(&seq.name);
        ui.weak(format!("{} · {} {}", seq.kind.label(), seq.len(), seq.kind.unit()));

        if seq.kind != SeqKind::Protein {
            ui.separator();
            ui.selectable_value(&mut seq.topology, Topology::Linear, "Linear");
            ui.selectable_value(&mut seq.topology, Topology::Circular, "Circular");
        }

        ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
            let resp = ui.selectable_label(view.display_open, "Display");
            if resp.clicked() {
                view.display_open = !view.display_open;
            }
            anchor = Some(resp.rect.right_bottom());
        });
    });

    // Panel flotante anclado bajo el botón. Se cierra con el botón Display o con la ×;
    // no se cierra al hacer clic fuera, porque los desplegables de dentro cuentan como "fuera".
    if view.display_open {
        if let Some(a) = anchor {
            let ctx = ui.ctx().clone();
            let id = ui.make_persistent_id("display_panel");
            let mut close = false;

            egui::Area::new(id)
                .order(egui::Order::Foreground)
                .pivot(Align2::RIGHT_TOP)
                .fixed_pos(a + vec2(0.0, 4.0))
                .show(&ctx, |ui| {
                    egui::Frame::popup(ui.style()).show(ui, |ui| {
                        ui.set_min_width(230.0);
                        ui.horizontal(|ui| {
                            ui.strong("Display");
                            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                                if ui.small_button("×").clicked() {
                                    close = true;
                                }
                            });
                        });
                        ui.separator();
                        display_contents(ui, seq, view, &mut relayout_needed, &mut orf_dirty);
                    });
                });

            if close {
                view.display_open = false;
            }
        }
    }

    if !seq.description.is_empty() {
        ui.weak(&seq.description);
    }
    for w in &seq.warnings {
        ui.colored_label(Color32::YELLOW, format!("⚠ {w}"));
    }
    ui.separator();

    // Al cambiar la topología cambian los sitios y los ORFs que cruzan el origen.
    let topology_changed = seq.topology != topology_before;
    if topology_changed {
        view.digest = if seq.len() <= AUTO_DIGEST_LIMIT {
            Digest::analyse(seq)
        } else {
            Digest::default()
        };
    }
    if orf_dirty || topology_changed {
        refresh_orfs(seq, view);
    } else if relayout_needed {
        relayout(seq, view);
    }
}

/// Contenido del panel Display: una columna estrecha con una sección por capa.
fn display_contents(
    ui: &mut egui::Ui,
    seq: &Sequence,
    view: &mut SeqViewState,
    relayout_needed: &mut bool,
    orf_dirty: &mut bool,
) {
    let nucleotide = seq.kind != SeqKind::Protein;
    let n_annot = seq
        .features
        .iter()
        .filter(|f| f.kind != "source" && !is_orf_kind(&f.kind))
        .count();
    let n_orf = seq.features.iter().filter(|f| is_orf_kind(&f.kind)).count();

    if ui
        .checkbox(&mut view.layers.annotations, format!("Annotations ({n_annot})"))
        .changed()
    {
        *relayout_needed = true;
    }

    if !nucleotide {
        return;
    }

    ui.separator();
    ui.checkbox(&mut view.layers.restriction, "Restriction sites");
    ui.add_enabled_ui(view.layers.restriction, |ui| {
        egui::ComboBox::from_id_salt("enz_filter")
            .width(190.0)
            .selected_text(view.filter.label())
            .show_ui(ui, |ui| {
                for mode in EnzymeFilter::MODES {
                    ui.selectable_value(&mut view.filter, mode, mode.label());
                }
                    ui.label("Start signal");
        egui::ComboBox::from_id_salt("orf_organism")
            .width(190.0)
            .selected_text(view.organism.label())
            .show_ui(ui, |ui| {
                for o in Organism::ALL {
                    if ui.selectable_value(&mut view.organism, o, o.label()).changed() {
                        *orf_dirty = true;
                    }
                }
            });
        if ui.checkbox(&mut view.layers.hide_unlikely, "Hide unlikely ORFs").changed() {
            *relayout_needed = true;
        }
            });
    });

    ui.separator();
    let label = if view.layers.orfs {
        format!("ORFs ({n_orf})")
    } else {
        "ORFs".to_owned()
    };
    if ui.checkbox(&mut view.layers.orfs, label).changed() {
        *orf_dirty = true;
    }

    ui.add_enabled_ui(view.layers.orfs, |ui| {
        ui.horizontal(|ui| {
            ui.label("Min. length");
            egui::ComboBox::from_id_salt("orf_min")
                .selected_text(format!("≥ {} aa", view.orf_min_aa))
                .show_ui(ui, |ui| {
                    for m in ORF_PRESETS {
                        if ui
                            .selectable_value(&mut view.orf_min_aa, m, format!("≥ {m} aa"))
                            .changed()
                        {
                            *orf_dirty = true;
                        }
                    }
                });
        });

        ui.label("Genetic code");
        let current = &CODES[view.code_idx];
        egui::ComboBox::from_id_salt("orf_code")
            .width(190.0)
            .selected_text(format!("{} · {}", current.id, current.name))
            .show_ui(ui, |ui| {
                for (i, c) in CODES.iter().enumerate() {
                    if ui
                        .selectable_value(&mut view.code_idx, i, format!("{} · {}", c.id, c.name))
                        .changed()
                    {
                        *orf_dirty = true;
                    }
                }
            });

        if ui
            .checkbox(&mut view.alt_starts, "Alternative start codons")
            .changed()
        {
            *orf_dirty = true;
        }
        if ui
            .checkbox(&mut view.show_truncated, "Truncated ORFs")
            .changed()
        {
            *orf_dirty = true;
        }
    });
}

fn status_bar(ui: &mut egui::Ui, seq: &Sequence, view: &SeqViewState) {
    egui::Panel::bottom("seq_status")
        .frame(egui::Frame::side_top_panel(ui.style()).fill(Color32::TRANSPARENT))
        .show(ui, |ui| {
        
        ui.add_space(2.0);
        match view.selection() {
            Some((lo, hi)) => {
                let n = hi - lo + 1;
                let mut text =
                    format!("Selected: {}..{} ({} {})", lo + 1, hi + 1, n, seq.kind.unit());
                if seq.kind != SeqKind::Protein {
                    let gc = seq.residues.as_bytes()[lo..=hi]
                        .iter()
                        .filter(|&&c| matches!(c, b'G' | b'C' | b'g' | b'c'))                        .count();
                    text.push_str(&format!(" · GC {:.1}%", gc as f32 * 100.0 / n as f32));
                }
                ui.label(text);
            }
            None => {
                ui.weak("Clic o arrastra para seleccionar · Ctrl+A todo · Ctrl+C copiar · Esc quitar");
            }
        }
        ui.add_space(2.0);
    });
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

// ---------- Pestaña Sequence ----------

fn sequence_page(
    ui: &mut egui::Ui,
    seq: &Sequence,
    view: &mut SeqViewState,
    marks: &Marks,
) -> Option<EditCmd> {
    ui.add_space(TOP_PAD);

    let cmd = edit_input(ui, seq, view);

    if seq.is_empty() {
        ui.weak("Secuencia vacía · escribe bases o pega una secuencia (Ctrl+V).");
        return cmd;
    }

    let typing = ui.ctx().egui_wants_keyboard_input();
    let (copy, select_all, esc) = if typing {
        (false, false, false)
    } else {
        ui.input(|i| {
            (
                i.events.iter().any(|e| matches!(e, egui::Event::Copy)),
                i.modifiers.command && i.key_pressed(egui::Key::A),
                i.key_pressed(egui::Key::Escape),
            )
        })
    };
        if select_all {
        view.anchor = Some(0);
        view.head = seq.len() - 1;
        view.caret = None;
    }
    if esc {
        view.anchor = None;
        view.caret = None;
    }
    if copy {
        if let Some((lo, hi)) = view.selection() {
            ui.ctx().copy_text(seq.residues[lo..=hi].to_owned());
        }
    }

    let font = FontId::monospace(14.0);
    let small = FontId::monospace(11.0);
    let probe = ui
        .painter()
        .layout_no_wrap("0000000000".to_owned(), font.clone(), Color32::WHITE);
    let cw = probe.size().x / 10.0;
    let row_h = probe.size().y;
    let probe_small = ui
        .painter()
        .layout_no_wrap("0000000000".to_owned(), small.clone(), Color32::WHITE);
    let small_cw = probe_small.size().x / 10.0;

    let double = seq.kind != SeqKind::Protein;
    let n_rows = if double { 2 } else { 1 };
    let lane_h = (row_h * 0.95).ceil();
    let gutter = (seq.len().to_string().len() + 2) as f32 * cw;
    let width = ui.available_width();
    let groups = (((width - gutter - cw) / cw + 1.0) / 11.0).floor().max(1.0) as usize;

    // Cortes visibles según la capa, el filtro y los enzimas elegidos para digerir.
    let enzymes = &*ENZYMES;
    let mut top_cuts: Vec<(usize, String)> = Vec::new();
    let mut bottom_cuts: Vec<usize> = Vec::new();
    for s in &view.digest.sites {
        let e = &enzymes[s.enzyme];
        if !view.site_visible(s.enzyme, e.specific_len()) {
            continue;
        }
        let pos = if s.top_cut == 0 { seq.len() } else { s.top_cut };
        top_cuts.push((s.top_cut, format!("{} ({})", e.name, pos)));
        bottom_cuts.push(s.bottom_cut);
    }
    top_cuts.sort_by_key(|c| c.0);
    bottom_cuts.sort_unstable();

    let enz_on = !top_cuts.is_empty();
    let enz_row_h = (row_h * 0.85).ceil();
    let enz_h = if enz_on { 2.0 * enz_row_h + 2.0 } else { 0.0 };

    let m = Metrics {
        cw,
        row_h,
        lane_h,
        block_h: enz_h + n_rows as f32 * row_h + 2.0 + view.n_lanes as f32 * lane_h + 14.0,
        gutter,
        enz_h,
        bpl: groups * 10,
        n_rows,
        n_lanes: view.n_lanes,
        len: seq.len(),
    };
    let total_h = m.n_blocks() as f32 * m.block_h;
    let tick_color = Color32::from_rgb(220, 70, 60);

    egui::ScrollArea::vertical()
        .auto_shrink([false, false])
        .show_viewport(ui, |ui, viewport| {
            let (rect, resp) =
                ui.allocate_exact_size(vec2(width, total_h), Sense::click_and_drag());
            
            if let Some(pos) = view.scroll_to.take() {
                let b = pos.min(m.len - 1) / m.bpl;
                let target = Rect::from_min_size(
                    Pos2::new(rect.min.x, rect.min.y + b as f32 * m.block_h),
                    vec2(width, m.block_h),
                );
                ui.scroll_to_rect(target, None);
                ui.ctx().request_repaint();
            }

            if resp.hovered() {
                ui.ctx().set_cursor_icon(egui::CursorIcon::Text);
            }

            if let Some(pos) = resp.interact_pointer_pos() {
                let (base, lane) = m.hit(rect.min, pos);
                if resp.drag_started() {
                    view.anchor = Some(base);
                    view.head = base;
                    view.caret = None;
                } else if resp.dragged() {
                    view.head = base;
                } else if resp.clicked() {
                    let feat = lane.and_then(|l| {
                        seq.features
                            .iter()
                            .enumerate()
                            .find(|(i, f)| {
                                view.lanes[*i] == l && f.ranges.iter().any(|r| r.contains(&base))
                            })
                            .map(|(_, f)| f)
                    });
                    match feat {
                        Some(f) => {
                            view.anchor = Some(f.start());
                            view.head = f.end().saturating_sub(1).max(f.start());
                            view.caret = None;
                        }
                        None => {
                            view.anchor = None;
                            view.caret = Some(m.boundary(rect.min, pos));
                        }
                    }
                }
            }
            if let Some(h) = resp.hover_pos() {
                let (base, lane) = m.hit(rect.min, h);
                if let Some(l) = lane {
                    let hovered = seq.features.iter().enumerate().find(|(i, f)| {
                        view.lanes[*i] == l && f.ranges.iter().any(|r| r.contains(&base))
                    });
                    if let Some((_, f)) = hovered {
                        let _ = resp.clone().on_hover_text(feature_tip(f));
                    }
                }
            }
            if resp.secondary_clicked() {
                if let Some(h) = resp.interact_pointer_pos().or(resp.hover_pos()) {
                    let (base, lane) = m.hit(rect.min, h);
                    let on_feature = lane.and_then(|l| {
                        seq.features
                            .iter()
                            .enumerate()
                            .find(|(i, f)| {
                                view.lanes[*i] == l && f.ranges.iter().any(|r| r.contains(&base))
                            })
                            .map(|(_, f)| f)
                    });
                    if let Some(f) = on_feature {
                        view.feature_ui.open_menu(f, h);
                    } else if let Some((lo, hi)) = view.selection() {
                        if (lo..=hi).contains(&base) {
                            view.feature_ui
                                .open_menu(&feature_menu::selection_feature(lo, hi), h);
                        }
                    }
                }
            }
            let painter = ui.painter();
            let text_left = rect.min.x + m.gutter;
            let sel = view.selection();
            let weak = ui.visuals().weak_text_color();
            let text_color = ui.visuals().text_color();
            let sel_bg = ui.visuals().selection.bg_fill;
            let rna = seq.kind == SeqKind::Rna;
            let hit_bg = Color32::from_rgba_unmultiplied(255, 200, 0, 70);
            let first = (viewport.min.y / m.block_h).floor().max(0.0) as usize;
            let last = ((viewport.max.y / m.block_h).ceil() as usize).min(m.n_blocks());

            for b in first..last {
                let bs = b * m.bpl;
                let be = (bs + m.bpl).min(m.len);
                let top = rect.min.y + b as f32 * m.block_h;
                let y_seq = top + m.enz_h;
                for (s, e) in marks.overlapping(bs, be) {
                    let (s, e) = (s.max(bs), e.min(be));
                    if s >= e {
                        continue;
                    }
                    painter.rect_filled(
                        Rect::from_min_max(
                            Pos2::new(m.x_of(text_left, s - bs), y_seq),
                            Pos2::new(m.x_end(text_left, e - bs), y_seq + m.n_rows as f32 * m.row_h),
                        ),
                        egui::CornerRadius::ZERO,
                        hit_bg,
                    );
                }
                if let Some((lo, hi)) = sel {
                    let s = lo.max(bs);
                    let e = (hi + 1).min(be);
                    if s < e {
                        let r = Rect::from_min_max(
                            Pos2::new(m.x_of(text_left, s - bs), y_seq),
                            Pos2::new(
                                m.x_end(text_left, e - bs),
                                y_seq + m.n_rows as f32 * m.row_h,
                            ),
                        );
                        painter.rect_filled(r, egui::CornerRadius::ZERO, sel_bg);
                    }
                }

                if let Some(c) = view.caret {
                    if (c >= bs && c < be) || (be == m.len && c == be) {
                        let x = if c < be {
                            m.x_of(text_left, c - bs)
                        } else {
                            m.x_end(text_left, c - bs)
                        };
                        painter.line_segment(
                            [
                                Pos2::new(x, y_seq),
                                Pos2::new(x, y_seq + m.n_rows as f32 * m.row_h),
                            ],
                            Stroke::new(1.5, text_color),
                        );
                    }
                }

                painter.text(
                    Pos2::new(rect.min.x + m.gutter - m.cw, y_seq),
                    Align2::RIGHT_TOP,
                    (bs + 1).to_string(),
                    small.clone(),
                    weak,
                );

                let slice = &seq.residues[bs..be];
                painter.text(
                    Pos2::new(text_left, y_seq),
                    Align2::LEFT_TOP,
                    grouped(slice.chars()),
                    font.clone(),
                    text_color,
                );
                if double {
                    painter.text(
                        Pos2::new(text_left, y_seq + m.row_h),
                        Align2::LEFT_TOP,
                        grouped(slice.chars().map(|c| complement(c, rna))),
                        font.clone(),
                        weak,
                    );
                }

                if enz_on {
                    let x_at = |c: usize| {
                        if c == bs { text_left } else { m.x_end(text_left, c - bs) }
                    };
                    let hi_bound = if be == m.len { m.len + 1 } else { be };

                    let lo = top_cuts.partition_point(|c| c.0 < bs);
                    let hi = top_cuts.partition_point(|c| c.0 < hi_bound);
                    let mut row_end = [f32::MIN; 2];
                    for (c, label) in &top_cuts[lo..hi] {
                        let x = x_at(*c);
                        let w = label.chars().count() as f32 * small_cw + 6.0;
                        let mut y_start = y_seq;
                        let slot = (0..2).find(|&r| x >= row_end[r]);
                        if let Some(r) = slot {
                            row_end[r] = x + w;
                            let y = top + r as f32 * enz_row_h;
                            painter.text(
                                Pos2::new(x + 2.0, y),
                                Align2::LEFT_TOP,
                                label,
                                small.clone(),
                                tick_color,
                            );
                            y_start = y + 2.0;
                        }
                        painter.line_segment(
                            [Pos2::new(x, y_start), Pos2::new(x, y_seq + m.row_h)],
                            Stroke::new(1.5, tick_color),
                        );
                    }

                    if double {
                        let lo = bottom_cuts.partition_point(|&c| c < bs);
                        let hi = bottom_cuts.partition_point(|&c| c < hi_bound);
                        for &c in &bottom_cuts[lo..hi] {
                            let x = x_at(c);
                            painter.line_segment(
                                [
                                    Pos2::new(x, y_seq + m.row_h),
                                    Pos2::new(x, y_seq + 2.0 * m.row_h),
                                ],
                                Stroke::new(1.5, tick_color),
                            );
                        }
                    }
                }

                for (i, f) in seq.features.iter().enumerate() {
                    let lane = view.lanes[i];
                    if lane == HIDDEN || f.end() <= bs || f.start() >= be {
                        continue;
                    }
                    let y0 = top + m.lanes_top() + lane as f32 * m.lane_h + 1.0;
                    let y1 = y0 + m.lane_h - 2.0;
                    let ym = (y0 + y1) / 2.0;
                    let color = if is_orf_kind(&f.kind) { orf_color(f) } else { feature_color(&f.kind) };
                    let prot = translation_of(f);
                    for r in &f.ranges {
                        let s = r.start.max(bs);
                        let e = r.end.min(be);
                        if s >= e {
                            continue;
                        }
                        let x0 = m.x_of(text_left, s - bs);
                        let x1 = m.x_end(text_left, e - bs);
                        let tip = ((y1 - y0) / 2.0).min(x1 - x0);
                        let p = Pos2::new;

                        let pts = match f.strand {
                            Strand::Forward if e == f.end() => vec![
                                p(x0, y0), p(x1 - tip, y0), p(x1, ym), p(x1 - tip, y1), p(x0, y1),
                            ],
                            Strand::Reverse if s == f.start() => vec![
                                p(x0 + tip, y0), p(x1, y0), p(x1, y1), p(x0 + tip, y1), p(x0, ym),
                            ],
                            _ => vec![p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)],
                        };
                        painter.add(Shape::convex_polygon(pts, color, Stroke::NONE));

                        let label =
                            painter.layout_no_wrap(f.name.clone(), small.clone(), Color32::BLACK);
                        if prot.is_none() && label.size().x + 6.0 < (x1 - x0) - tip {                            painter.text(
                                Pos2::new(x0 + 3.0, ym),
                                Align2::LEFT_CENTER,
                                &f.name,
                                small.clone(),
                                Color32::from_black_alpha(220),
                            );
                        }
                    }
                                        if let Some(p) = prot {
                        let skip = codon_skip(f);
                        let ink = Color32::from_black_alpha(230);
                        for (pos, k) in codon_marks(f, bs, be, skip) {
                            let cx = m.x_of(text_left, pos - bs) + m.cw / 2.0;
                            match p.as_bytes().get(k) {
                                Some(&a) => {
                                    painter.text(
                                        Pos2::new(cx, ym),
                                        Align2::CENTER_CENTER,
                                        (a as char).to_string(),
                                        small.clone(),
                                        ink,
                                    );
                                }
                                None if k == p.len() => {
                                    let r = Rect::from_center_size(
                                        Pos2::new(cx, ym),
                                        vec2(m.cw * 1.4, (y1 - y0) - 2.0),
                                    );
                                    painter.rect_filled(
                                        r,
                                        egui::CornerRadius::same(2),
                                        Color32::from_rgb(214, 56, 50),
                                    );
                                    painter.text(
                                        r.center(),
                                        Align2::CENTER_CENTER,
                                        "*",
                                        small.clone(),
                                        Color32::WHITE,
                                    );
                                }
                                None => {}
                            }
                        }
                    }
                }
            }
        });

        cmd
}

fn grouped(chars: impl Iterator<Item = char>) -> String {
    let mut s = String::new();
    for (i, c) in chars.enumerate() {
        if i > 0 && i % 10 == 0 {
            s.push(' ');
        }
        s.push(c);
    }
    s
}

pub fn complement(base: char, rna: bool) -> char {
    let c = match base.to_ascii_uppercase() {
        'A' => {
            if rna { 'U' } else { 'T' }
        }
        'T' | 'U' => 'A',
        'C' => 'G',
        'G' => 'C',
        'R' => 'Y',
        'Y' => 'R',
        'K' => 'M',
        'M' => 'K',
        'B' => 'V',
        'V' => 'B',
        'D' => 'H',
        'H' => 'D',
        c => c,
    };
    if base.is_ascii_lowercase() { c.to_ascii_lowercase() } else { c }
}

pub(crate) fn feature_color(kind: &str) -> Color32 {
    match kind {
        "CDS" => Color32::from_rgb(120, 190, 120),
        "gene" => Color32::from_rgb(140, 170, 220),
        "promoter" => Color32::from_rgb(240, 170, 80),
        "terminator" => Color32::from_rgb(220, 110, 110),
        "rep_origin" => Color32::from_rgb(170, 140, 210),
        "primer_bind" => Color32::from_rgb(110, 200, 200),
        "misc_feature" => Color32::from_rgb(190, 190, 190),
        "ORF" => Color32::from_rgb(200, 185, 235),
        "ORF_partial" => Color32::from_rgb(225, 215, 245),
        _ => {
            const P: [(u8, u8, u8); 5] = [
                (200, 160, 120),
                (150, 200, 170),
                (210, 150, 190),
                (170, 180, 120),
                (140, 190, 220),
            ];
            let h = kind
                .bytes()
                .fold(7u32, |a, b| a.wrapping_mul(31).wrapping_add(b as u32));
            let (r, g, b) = P[(h % 5) as usize];
            Color32::from_rgb(r, g, b)
        }
    }
}

/// Traducción guardada en el feature (ORFs detectados y CDS anotadas).
pub fn translation_of(f: &Feature) -> Option<&str> {
    if is_orf_kind(&f.kind) || f.kind == "CDS" {
        f.qualifier("translation").filter(|t| !t.is_empty())
    } else {
        None
    }
}

/// Bases que se saltan al principio de la lectura (codon_start de una CDS).
pub(crate) fn codon_skip(f: &Feature) -> usize {
    if f.kind == "CDS" {
        f.qualifier("codon_start")
            .and_then(|v| v.trim().parse::<usize>().ok())
            .map_or(0, |c| c.clamp(1, 3) - 1)
    } else {
        0
    }
}

/// Codones cuya base central cae en [bs, be): (posición de esa base, índice de codón).
/// El índice cuenta en orden de lectura, también en la hebra reversa.
pub(crate) fn codon_marks(f: &Feature, bs: usize, be: usize, skip: usize) -> Vec<(usize, usize)> {
    let total: usize = f.ranges.iter().map(|r| r.end - r.start).sum();
    let mut out = Vec::new();
    let mut off = 0;
    for r in &f.ranges {
        for pos in r.start.max(bs)..r.end.min(be) {
            let j = off + pos - r.start;
            let i = if f.strand == Strand::Reverse { total - 1 - j } else { j };
            if i >= skip && (i - skip) % 3 == 1 {
                out.push((pos, (i - skip) / 3));
            }
        }
        off += r.end - r.start;
    }
    out
}

/// Color de un ORF según hebra y marco (+1..+3 / −1..−3), pensado para tema oscuro.
fn orf_color(f: &Feature) -> Color32 {
    const FWD: [(u8, u8, u8); 3] = [(240, 170, 80), (236, 198, 96), (226, 146, 98)];
    const REV: [(u8, u8, u8); 3] = [(120, 192, 120), (104, 202, 162), (152, 196, 100)];
    let frame = f
        .qualifier("frame")
        .and_then(|v| v.trim().parse::<i32>().ok())
        .unwrap_or(1);
    let k = (frame.unsigned_abs() as usize).clamp(1, 3) - 1;
    let (r, g, b) = if f.strand == Strand::Reverse { REV[k] } else { FWD[k] };
    let c = Color32::from_rgb(r, g, b);
    if f.qualifier("orf_verdict") == Some("unlikely") {
        return c.gamma_multiply(0.55);
    }
    Color32::from_rgb(r, g, b)
}

/// Color de un feature en cualquier vista: los ORFs usan hebra, marco y veredicto.
pub(crate) fn display_color(f: &Feature) -> Color32 {
    if is_orf_kind(&f.kind) { orf_color(f) } else { feature_color(&f.kind) }
}

/// Letras de aminoácidos (y cuadro rojo de parada) de un feature con traducción.
/// `cx_of` da la x del centro de la base `pos`; [lo, hi) es el tramo visible.
pub(crate) fn draw_codon_letters(
    p: &egui::Painter,
    f: &Feature,
    lo: usize,
    hi: usize,
    cx_of: &dyn Fn(usize) -> f32,
    ym: f32,
    half_h: f32,
    font: &FontId,
    cw: f32,
) {
    let Some(prot) = translation_of(f) else { return };
    let ink = Color32::from_black_alpha(230);
    for (pos, k) in codon_marks(f, lo, hi, codon_skip(f)) {
        let cx = cx_of(pos);
        match prot.as_bytes().get(k) {
            Some(&a) => {
                p.text(Pos2::new(cx, ym), Align2::CENTER_CENTER, (a as char).to_string(), font.clone(), ink);
            }
            None if k == prot.len() => {
                let r = Rect::from_center_size(Pos2::new(cx, ym), vec2(cw * 0.9, half_h * 2.0 - 2.0));
                p.rect_filled(r, egui::CornerRadius::same(2), Color32::from_rgb(214, 56, 50));
                p.text(r.center(), Align2::CENTER_CENTER, "*", font.clone(), Color32::WHITE);
            }
            None => {}
        }
    }
}

/// Masa molecular media en kDa (residuos + agua).
pub fn protein_kda(p: &str) -> f32 {
    let da: f32 = p
        .chars()
        .map(|c| match c {
            'A' => 71.079, 'R' => 156.188, 'N' => 114.104, 'D' => 115.089,
            'C' => 103.139, 'E' => 129.116, 'Q' => 128.131, 'G' => 57.052,
            'H' => 137.141, 'I' | 'L' => 113.159, 'K' => 128.174, 'M' => 131.193,
            'F' => 147.177, 'P' => 97.117, 'S' => 87.078, 'T' => 101.105,
            'W' => 186.213, 'Y' => 163.176, 'V' => 99.133,
            _ => 0.0,
        })
        .sum::<f32>()
        + 18.015;
    da / 1000.0
}

pub fn feature_tip(f: &Feature) -> String {
    let bp: usize = f.ranges.iter().map(|r| r.end - r.start).sum();
    let ranges = f
        .ranges
        .iter()
        .map(|r| format!("{}..{}", r.start + 1, r.end))
        .collect::<Vec<_>>()
        .join(", ");
    let mut s = format!("{} ({})\n{} = {} bp", f.name, f.strand.symbol(), ranges, bp);
    if let Some(fr) = f.qualifier("frame") {
        s.push_str(&format!(" · frame {fr}"));
    }
    if let Some(p) = translation_of(f) {
        s.push_str(&format!("\n{} amino acids = {:.1} kDa", p.len(), protein_kda(p)));
    }
        for (key, label) in [("start_signal", "Start"), ("chance_e", "Chance E"), ("orf_verdict", "Verdict")] {
        if let Some(v) = f.qualifier(key) {
            s.push_str(&format!("\n{label}: {v}"));
        }
    }
    s.push_str("\nClick to select the whole feature");
    s
}