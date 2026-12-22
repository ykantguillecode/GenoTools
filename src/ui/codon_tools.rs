//! Herramientas de codones: traducción inversa y (T68) modificar codones y sitios silenciosos.

use std::ops::Range;
use std::path::Path;

use eframe::egui::{self, RichText};

use crate::analysis::codon_usage::{self, CodonWeights};
use crate::analysis::genetic_code::CODES;
use crate::analysis::restriction::ENZYMES;
use crate::analysis::restriction::{alphabetical_enzyme_indices, filtered_enzyme_indices};
use crate::analysis::reverse_translate::{RtMode, RtResult, reverse_translate};
use crate::analysis::silent::{
    CodonChange, CodonMode, RangeError, SilentHit, SiteGoal, check_range, modify_codons,
    silent_site,
};
use crate::model::{DocumentData, SeqKind, Sequence};
use crate::ui::settings::{self, CodonTable, MAX_CODON_TABLES};
use crate::ui::theme::{palette, spacing};
use crate::ui::window_frame::{self, WindowFrame};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum CodonToolsKind {
    ReverseTranslate,
    ModifyCodons,
    SilentSite,
}

pub(crate) enum CodonOutcome {
    NewDocument(Sequence),
    Apply(Vec<CodonChange>),
    Cancel,
}

/// Por qué no se abre la herramienta.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum OpenError {
    /// El tipo de documento no encaja con la herramienta (proteína vs ADN/ARN).
    WrongDocument,
    Range(RangeError),
}

/// Qué hace falta para reutilizar el resultado de `modify_codons`.
type ModifyKey = (CodonMode, usize, u64, CodonWeights);
type SilentKey = (usize, SiteGoal, usize, u64);

pub(crate) struct CodonToolsState {
    pub kind: CodonToolsKind,
    range: Range<usize>,
    source_name: String,
    protein: String,
    mode: RtMode,
    table: usize,
    seed: u64,
    message: Option<String>,
    cmode: CodonMode,
    goal: SiteGoal,
    enzyme_idx: usize,
    enzyme_order: Vec<usize>,
    enzyme_query: String,
    hit: usize,
    /// Resultado de `silent_site` para (enzima, objetivo, código): evita recalcularlo en cada fotograma.
    /// La clave incluye la revisión del documento: un cambio de secuencia lo invalida.
    hits: Option<(SilentKey, Result<Vec<SilentHit>, RangeError>)>,
    /// Resultado de `modify_codons` para (modo, código, revisión, tabla de uso).
    modify: Option<(ModifyKey, Result<Vec<CodonChange>, RangeError>)>,
    /// Lo que hará "Aplicar".
    changes: Vec<CodonChange>,
}

impl CodonToolsState {
    /// Abre la herramienta sobre la selección del documento (la traducción inversa, sobre toda la
    /// proteína si no hay selección). El error ya está traducido y listo para mostrar.
    pub fn open_for(
        kind: CodonToolsKind,
        document: &crate::ui::seqview::Document,
    ) -> Result<Self, String> {
        use crate::ui::commands::Command;
        let n = document.data.sequence.len();
        let span = document.view.selection(n);
        let selection = span.and_then(|span| span.linear(n));
        if kind == CodonToolsKind::ReverseTranslate {
            return Self::new(kind, &document.data.sequence, selection.unwrap_or(0..n)).map_err(
                |_| {
                    trf!(
                        "{} needs a non-empty protein document.",
                        "{} necesita un documento de proteína no vacío.",
                        Command::OpenReverseTranslate.label()
                    )
                },
            );
        }
        if selection.is_none() && span.is_some() {
            return Err(tr!(
                "The selection crosses the origin; select a linear region.",
                "La selección cruza el origen; selecciona una región lineal."
            )
            .to_owned());
        }
        let result = selection.map_or(Err(OpenError::WrongDocument), |range| {
            Self::new(kind, &document.data.sequence, range)
        });
        result.map_err(|error| match error {
            OpenError::WrongDocument => trf!(
                "{} needs a selection in a DNA or RNA document.",
                "{} necesita una selección en un documento de ADN o ARN.",
                Command::OpenCodonTools.label()
            ),
            OpenError::Range(range_error) => range_error.message(),
        })
    }

    /// Error si el tipo no encaja con el documento (la traducción inversa pide una proteína; las
    /// otras dos, ADN o ARN) o si el rango no sirve (vacío, fuera, no múltiplo de 3, demasiado largo).
    fn new(
        kind: CodonToolsKind,
        sequence: &Sequence,
        range: Range<usize>,
    ) -> Result<Self, OpenError> {
        let protein = sequence.kind == SeqKind::Protein;
        if (kind == CodonToolsKind::ReverseTranslate) != protein {
            return Err(OpenError::WrongDocument);
        }
        if protein {
            if range.is_empty() {
                return Err(OpenError::Range(RangeError::Empty));
            }
        } else {
            check_range(sequence.residues.len(), &range).map_err(OpenError::Range)?;
        }
        let protein_text = sequence
            .residues
            .get(range.clone())
            .ok_or(OpenError::Range(RangeError::OutOfBounds))?
            .to_owned();
        let enzyme_order = alphabetical_enzyme_indices();
        Ok(Self {
            cmode: CodonMode::RareOnly,
            goal: SiteGoal::Add,
            enzyme_idx: enzyme_order.first().copied().unwrap_or(0),
            enzyme_order,
            enzyme_query: String::new(),
            hit: 0,
            hits: None,
            modify: None,
            changes: Vec::new(),
            kind,
            protein: protein_text,
            range,
            source_name: sequence.name.clone(),
            mode: RtMode::MostFrequent,
            table: 0,
            seed: 1,
            message: None,
        })
    }

    fn weights(&self) -> Option<CodonWeights> {
        let tables = settings::current().codon_tables;
        let table = tables.get(self.table.min(tables.len().saturating_sub(1)))?;
        Some(CodonWeights(table.weights.as_slice().try_into().ok()?))
    }

    fn translation(&self, code_idx: usize) -> Result<RtResult, String> {
        let weights = self.weights();
        let weights = (self.mode != RtMode::Degenerate)
            .then_some(weights.as_ref())
            .flatten();
        reverse_translate(
            &self.protein,
            &CODES[code_idx],
            self.mode,
            weights,
            self.seed,
        )
    }

    fn new_document(&self, code_idx: usize) -> Result<Sequence, String> {
        let result = self.translation(code_idx)?;
        let mut dna = Sequence::new_empty(SeqKind::Dna);
        dna.name = trf!(
            "{} (reverse translated)",
            "{} (traducción inversa)",
            self.source_name
        );
        dna.residues = result.dna;
        Ok(dna)
    }
}

/// Lee una tabla de uso, la guarda en los ajustes y devuelve el nombre con que quedó.
pub(crate) fn import_table(path: &Path) -> Result<String, String> {
    let text = std::fs::read_to_string(path).map_err(|error| error.to_string())?;
    let weights = codon_usage::parse(&text)?;
    let stem = path
        .file_stem()
        .map_or_else(|| "table".into(), |s| s.to_string_lossy().into_owned());
    store_table(&stem, weights)
}

/// Guarda `weights` en los ajustes con un nombre libre derivado de `stem`.
fn store_table(stem: &str, weights: CodonWeights) -> Result<String, String> {
    let mut current = settings::current();
    if current.codon_tables.len() >= MAX_CODON_TABLES {
        return Err(trf!(
            "At most {} tables can be stored. Remove one first.",
            "Se pueden guardar como mucho {} tablas. Quita una antes.",
            MAX_CODON_TABLES
        ));
    }
    let mut name = stem.to_owned();
    let mut n = 2;
    while current.codon_tables.iter().any(|t| t.name == name) {
        name = format!("{stem} ({n})");
        n += 1;
    }
    current.codon_tables.push(CodonTable {
        name: name.clone(),
        weights: weights.0.to_vec(),
    });
    settings::save(&current)?;
    settings::set_current(current);
    Ok(name)
}

fn remove_table(index: usize) -> Result<(), String> {
    let mut current = settings::current();
    if index < current.codon_tables.len() {
        current.codon_tables.remove(index);
        settings::save(&current)?;
        settings::set_current(current);
    }
    Ok(())
}

pub(crate) fn show(
    ctx: &egui::Context,
    state: &mut CodonToolsState,
    data: &DocumentData,
    code_idx: usize,
    revision: u64,
) -> Option<CodonOutcome> {
    let available = ctx.content_rect().size();
    let width = (available.x - 40.0).clamp(360.0, 540.0);
    let content_height = (available.y - 130.0).clamp(100.0, 460.0);
    let enter = window_frame::enter_is_free(ctx);
    let mut outcome = None;

    let title = match state.kind {
        CodonToolsKind::ReverseTranslate => tr!("Reverse translate", "Traducción inversa"),
        _ => tr!("Codon tools", "Herramientas de codones"),
    };
    let response = WindowFrame::show_modal(
        ctx,
        egui::Id::NULL.with("codon_tools"),
        title,
        width,
        |ui| {
            let result = (state.kind == CodonToolsKind::ReverseTranslate)
                .then(|| state.translation(code_idx));
            egui::ScrollArea::vertical()
                .max_height(content_height)
                .auto_shrink([false, true])
                .show(ui, |ui| {
                    body(ui, state, result.as_ref(), data, code_idx, revision)
                });

            ui.add_space(spacing::SP_MD);
            ui.separator();
            ui.add_space(spacing::SP_SM);

            let rt = state.kind == CodonToolsKind::ReverseTranslate;
            let reason = match &result {
                Some(Err(reason)) => Some(reason.as_str()),
                Some(Ok(_)) => None,
                None => state.changes.is_empty().then_some(tr!(
                    "There are no changes to apply.",
                    "No hay cambios que aplicar."
                )),
            };
            let (go, secondary) = crate::ui::layout::action_bar(
                ui,
                if rt {
                    tr!("Create DNA document", "Crear documento de ADN")
                } else {
                    tr!("Apply", "Aplicar")
                },
                reason,
                &[tr!("Cancel", "Cancelar")],
            );
            if reason.is_none() && (go || enter) {
                if rt {
                    match state.new_document(code_idx) {
                        Ok(sequence) => outcome = Some(CodonOutcome::NewDocument(sequence)),
                        Err(error) => state.message = Some(error),
                    }
                } else {
                    outcome = Some(CodonOutcome::Apply(state.changes.clone()));
                }
            }
            if secondary[0] {
                outcome = Some(CodonOutcome::Cancel);
            }
        },
    );

    if outcome.is_none() && response.close_requested {
        outcome = Some(CodonOutcome::Cancel);
    }
    outcome
}

fn body(
    ui: &mut egui::Ui,
    state: &mut CodonToolsState,
    result: Option<&Result<RtResult, String>>,
    data: &DocumentData,
    code_idx: usize,
    revision: u64,
) {
    let colors = palette(ui);
    let tables = settings::current().codon_tables;
    state.table = state.table.min(tables.len().saturating_sub(1));

    if state.kind != CodonToolsKind::ReverseTranslate {
        ui.horizontal(|ui| {
            for (kind, label) in [
                (
                    CodonToolsKind::ModifyCodons,
                    tr!("Modify codons", "Modificar codones"),
                ),
                (
                    CodonToolsKind::SilentSite,
                    tr!("Silent site", "Sitio silencioso"),
                ),
            ] {
                ui.selectable_value(&mut state.kind, kind, label);
            }
        });
        ui.add_space(spacing::SP_SM);
    }

    ui.horizontal_wrapped(|ui| {
        ui.label(tr!("Codon usage table:", "Tabla de uso de codones:"));
        match tables.get(state.table) {
            Some(table) => {
                egui::ComboBox::from_id_salt("codon_table")
                    .selected_text(&table.name)
                    .show_ui(ui, |ui| {
                        for (i, t) in tables.iter().enumerate() {
                            ui.selectable_value(&mut state.table, i, &t.name);
                        }
                    })
                    .response
            }
            None => ui.label(RichText::new(tr!("none imported", "ninguna importada")).italics()),
        };
        if ui.button(tr!("Import table…", "Importar tabla…")).clicked()
            && let Some(path) = rfd::FileDialog::new()
                .add_filter(
                    tr!("Codon usage table", "Tabla de uso de codones"),
                    &["txt", "tsv", "csv", "json"],
                )
                .pick_file()
        {
            state.message = match import_table(&path) {
                Ok(name) => {
                    state.table = tables.len();
                    Some(trf!("Imported table: {}", "Tabla importada: {}", name))
                }
                Err(error) => Some(error),
            };
        }
        let remove = ui.add_enabled(
            !tables.is_empty(),
            egui::Button::new(tr!("Remove table", "Quitar tabla")),
        );
        if remove.clicked()
            && let Err(error) = remove_table(state.table)
        {
            state.message = Some(error);
        }
    });
    if ui
        .button(tr!(
            "Build from this document's CDS…",
            "Calcular desde los CDS de este documento…"
        ))
        .clicked()
    {
        let code = &CODES[code_idx.min(CODES.len() - 1)];
        state.message = Some(
            match codon_usage::weights_from_cds(&data.sequence, code)
                .and_then(|(weights, n)| Ok((store_table(&data.sequence.name, weights)?, n)))
            {
                Ok((name, n)) => {
                    state.table = tables.len();
                    trf!(
                        "Built table “{}” from {} codons.",
                        "Tabla «{}» calculada con {} codones.",
                        name,
                        n
                    )
                }
                Err(error) => error,
            },
        );
    }
    ui.add_space(spacing::SP_SM);
    ui.label(
        RichText::new(tr!(
            "Codon usage tables are reference data: most published tables are unsuitable for optimisation. Check the source before trusting the result.",
            "Las tablas de uso de codones son datos de referencia: la mayoría de las publicadas no sirven para optimizar. Comprueba la fuente antes de fiarte del resultado."
        ))
        .color(colors.fg_muted),
    );
    if let Some(message) = &state.message {
        ui.label(message);
    }
    ui.add_space(spacing::SP_MD);

    let Some(result) = result else {
        if state.kind == CodonToolsKind::ModifyCodons {
            modify_body(ui, state, data, code_idx, revision, !tables.is_empty());
        } else {
            state.changes.clear();
            state.modify = None;
            silent_body(ui, state, data, code_idx, revision);
        }
        return;
    };

    ui.horizontal_wrapped(|ui| {
        for (mode, label, needs_table) in [
            (
                RtMode::MostFrequent,
                tr!("Most frequent codon", "Codón más frecuente"),
                true,
            ),
            (
                RtMode::Random,
                tr!("Weighted random", "Aleatorio ponderado"),
                true,
            ),
            (
                RtMode::Degenerate,
                tr!("Degenerate (IUPAC)", "Degenerado (IUPAC)"),
                false,
            ),
        ] {
            let enabled = !needs_table || !tables.is_empty();
            ui.add_enabled_ui(enabled, |ui| {
                ui.selectable_value(&mut state.mode, mode, label)
            })
            .response
            .on_disabled_hover_text(tr!(
                "Import a codon usage table first.",
                "Importa antes una tabla de uso de codones."
            ));
        }
    });
    if tables.is_empty() && state.mode != RtMode::Degenerate {
        state.mode = RtMode::Degenerate;
    }
    if state.mode == RtMode::Random && ui.button(tr!("Reshuffle", "Volver a sortear")).clicked() {
        state.seed = state.seed.wrapping_mul(6364136223846793005).wrapping_add(1);
    }
    ui.add_space(spacing::SP_SM);

    match result {
        Ok(result) => {
            for warning in &result.warnings {
                ui.colored_label(colors.warning, warning);
            }
            ui.label(trf!(
                "{} residues, {} bases",
                "{} residuos, {} bases",
                state.protein.len(),
                result.dna.len()
            ));
        }
        Err(error) => {
            ui.colored_label(colors.warning, error);
        }
    }
}

fn modify_body(
    ui: &mut egui::Ui,
    state: &mut CodonToolsState,
    data: &DocumentData,
    code_idx: usize,
    revision: u64,
    has_table: bool,
) {
    ui.horizontal_wrapped(|ui| {
        ui.selectable_value(
            &mut state.cmode,
            CodonMode::RareOnly,
            tr!("Rare codons only", "Solo codones raros"),
        );
        ui.selectable_value(
            &mut state.cmode,
            CodonMode::AllToTop,
            tr!("All to the most frequent", "Todos al más frecuente"),
        );
    });
    ui.add_space(spacing::SP_SM);
    let Some(weights) = state.weights().filter(|_| has_table) else {
        state.changes.clear();
        state.modify = None;
        ui.label(tr!(
            "Import a codon usage table first.",
            "Importa antes una tabla de uso de codones."
        ));
        return;
    };
    let key = (state.cmode, code_idx, revision, weights);
    if state.modify.as_ref().is_none_or(|(k, _)| *k != key) {
        let result = modify_codons(
            &data.sequence.residues,
            state.range.clone(),
            &CODES[code_idx],
            &key.3,
            state.cmode,
        );
        state.changes = result.clone().unwrap_or_default();
        state.modify = Some((key, result));
    }
    let Some((_, Ok(_))) = &state.modify else {
        if let Some((_, Err(error))) = &state.modify {
            ui.colored_label(palette(ui).warning, error.message());
        }
        return;
    };
    ui.label(trn!(
        state.changes.len(),
        "{} codon will change (the protein stays the same)",
        "{} codons will change (the protein stays the same)",
        "Cambiará {} codón (la proteína no cambia)",
        "Cambiarán {} codones (la proteína no cambia)",
        state.changes.len()
    ));
    egui::ScrollArea::vertical()
        .id_salt("codon_changes")
        .max_height(200.0)
        .show(ui, |ui| {
            for c in state.changes.iter().take(200) {
                ui.label(format!("{}: {} → {}", c.at + 1, c.from, c.to));
            }
        });
}

fn silent_body(
    ui: &mut egui::Ui,
    state: &mut CodonToolsState,
    data: &DocumentData,
    code_idx: usize,
    revision: u64,
) {
    let colors = palette(ui);
    ui.horizontal_wrapped(|ui| {
        ui.label(tr!("Enzyme:", "Enzima:"));
        enzyme_picker(ui, state);
        ui.selectable_value(
            &mut state.goal,
            SiteGoal::Add,
            tr!("Add site", "Añadir sitio"),
        );
        ui.selectable_value(
            &mut state.goal,
            SiteGoal::Remove,
            tr!("Remove site", "Quitar sitio"),
        );
    });
    ui.label(
        RichText::new(tr!(
            "Only the local window of up to 3 codons is checked: a change can create a site outside it. Check the Enzymes tab afterwards.",
            "Solo se mira una ventana local de hasta 3 codones: un cambio puede crear un sitio fuera de ella. Comprueba la pestaña Enzimas después."
        ))
        .color(colors.warning),
    );
    ui.add_space(spacing::SP_SM);
    let Some(enzyme) = ENZYMES.get(state.enzyme_idx) else {
        return;
    };
    let key = (state.enzyme_idx, state.goal, code_idx, revision);
    if state.hits.as_ref().is_none_or(|(k, _)| *k != key) {
        let hits = silent_site(
            &data.sequence.residues,
            state.range.clone(),
            &CODES[code_idx],
            enzyme,
            state.goal,
        );
        state.hits = Some((key, hits));
        state.hit = 0;
    }
    let hits = match state.hits.as_ref().map(|(_, h)| h) {
        Some(Ok(hits)) => hits.as_slice(),
        Some(Err(error)) => {
            ui.colored_label(colors.warning, error.message());
            return;
        }
        None => &[],
    };
    if hits.is_empty() {
        ui.label(tr!(
            "No silent change reaches this site in the selection.",
            "Ningún cambio silencioso alcanza este sitio en la selección."
        ));
        return;
    }
    state.hit = state.hit.min(hits.len() - 1);
    egui::ScrollArea::vertical()
        .id_salt("silent_hits")
        .max_height(220.0)
        .show(ui, |ui| {
            for (i, hit) in hits.iter().enumerate() {
                let edits: Vec<String> = hit
                    .changes
                    .iter()
                    .map(|c| format!("{} {}→{}", c.at + 1, c.from, c.to))
                    .collect();
                let bases = trn!(
                    hit.changed_bases,
                    "{} base",
                    "{} bases",
                    "{} base",
                    "{} bases",
                    hit.changed_bases
                );
                let label = trf!("Site at {}", "Sitio en {}", hit.at + 1);
                ui.selectable_value(
                    &mut state.hit,
                    i,
                    format!("{label} · {bases} · {}", edits.join(", ")),
                );
            }
        });
    state.changes = hits[state.hit].changes.clone();
}

/// Selector con búsqueda; mismo patrón que el de `primer_insert`.
fn enzyme_picker(ui: &mut egui::Ui, state: &mut CodonToolsState) {
    let current = ENZYMES.get(state.enzyme_idx).map_or("", |e| e.name);
    egui::ComboBox::from_id_salt("silent_enzyme")
        .height(320.0)
        .selected_text(current)
        .show_ui(ui, |ui| {
            ui.add(
                egui::TextEdit::singleline(&mut state.enzyme_query)
                    .id_salt("silent_enzyme_search")
                    .hint_text(tr!("Search enzyme…", "Buscar enzima…")),
            );
            ui.separator();
            let filtered = filtered_enzyme_indices(&state.enzyme_order, &state.enzyme_query);
            if filtered.is_empty() {
                ui.weak(tr!(
                    "No enzymes with that name.",
                    "No hay enzimas con ese nombre."
                ));
            }
            egui::ScrollArea::vertical()
                .id_salt("silent_enzyme_results")
                .max_height(220.0)
                .show(ui, |ui| {
                    for index in filtered {
                        let enzyme = &ENZYMES[index];
                        let label = format!("{} · {}", enzyme.name, enzyme.site);
                        if ui
                            .selectable_label(state.enzyme_idx == index, label)
                            .clicked()
                        {
                            state.enzyme_idx = index;
                            state.enzyme_query.clear();
                            ui.close();
                        }
                    }
                });
        });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::codon_usage::codon_text;
    use egui_kittest::kittest::Queryable;

    fn protein(residues: &str) -> Sequence {
        let mut s = Sequence::new_empty(SeqKind::Protein);
        s.residues = residues.to_owned();
        s
    }

    /// Tabla de 64 filas "CODON peso" con los codones de `top` muy por encima del resto.
    fn table_file(name: &str, top: &[&str]) -> std::path::PathBuf {
        let text: String = (0..64)
            .map(|i| {
                let codon = codon_text(i);
                let w = if top.contains(&codon.as_str()) { 50 } else { 1 };
                format!("{codon} {w}\n")
            })
            .collect();
        let path = std::env::temp_dir().join(format!(
            "genotools-codon-tools-{}-{name}.txt",
            std::process::id()
        ));
        std::fs::write(&path, text).expect("write table");
        path
    }

    fn reset_settings() {
        settings::set_current(Default::default());
    }

    #[test]
    fn import_table_reports_the_name_and_saves_it() {
        reset_settings();
        let path = table_file("import", &["ATG"]);
        let name = import_table(&path).expect("import");
        assert_eq!(name, path.file_stem().unwrap().to_string_lossy());
        assert_eq!(settings::current().codon_tables[0].name, name);
        assert_eq!(settings::load().0.codon_tables[0].name, name);
        remove_table(0).expect("remove");
        assert!(settings::load().0.codon_tables.is_empty());
        std::fs::remove_file(path).ok();
    }

    #[test]
    fn import_rejects_an_unreadable_file() {
        reset_settings();
        let missing = std::env::temp_dir().join("genotools-no-such-table.txt");
        assert!(import_table(&missing).is_err());
        let junk = std::env::temp_dir().join(format!("genotools-junk-{}.txt", std::process::id()));
        std::fs::write(&junk, "not a table").unwrap();
        assert!(import_table(&junk).is_err());
        std::fs::remove_file(junk).ok();
        assert!(settings::current().codon_tables.is_empty());
    }

    #[test]
    fn reverse_translate_outcome_builds_a_dna_document() {
        reset_settings();
        let path = table_file("outcome", &["ATG", "TGG"]);
        import_table(&path).expect("import");
        let state =
            CodonToolsState::new(CodonToolsKind::ReverseTranslate, &protein("MW"), 0..2).unwrap();
        let dna = state.new_document(0).expect("document");
        assert_eq!(dna.kind, SeqKind::Dna);
        assert_eq!(dna.residues, "ATGTGG");
        remove_table(0).ok();
        std::fs::remove_file(path).ok();
        reset_settings();
    }

    #[test]
    fn selection_across_the_origin_gets_its_own_message() {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "ATGATGATGA".to_owned();
        sequence.topology = crate::model::Topology::Circular;
        let mut document = crate::ui::seqview::Document::new(sequence);
        document.view.select(2, 2);
        for base in [1, 0, 9, 8] {
            document.view.drag_head_to(base, 10, true);
        }
        let message = CodonToolsState::open_for(CodonToolsKind::ModifyCodons, &document)
            .err()
            .expect("error");
        assert!(message.contains("origin") || message.contains("origen"));
        assert!(!message.contains("necesita") && !message.contains("needs"));
    }

    #[test]
    fn reverse_translate_needs_a_protein_document() {
        let mut dna = Sequence::new_empty(SeqKind::Dna);
        dna.residues = "ATGATG".to_owned();
        let new = |kind, sequence: &Sequence, range| CodonToolsState::new(kind, sequence, range);
        assert_eq!(
            new(CodonToolsKind::ReverseTranslate, &dna, 0..6).err(),
            Some(OpenError::WrongDocument)
        );
        assert!(new(CodonToolsKind::ModifyCodons, &dna, 0..6).is_ok());
        assert_eq!(
            new(CodonToolsKind::ModifyCodons, &protein("M"), 0..1).err(),
            Some(OpenError::WrongDocument)
        );
        assert_eq!(
            new(CodonToolsKind::ReverseTranslate, &protein("M"), 0..0).err(),
            Some(OpenError::Range(RangeError::Empty))
        );
    }

    #[test]
    fn reverse_translate_dialog_shows_the_table_warning() {
        reset_settings();
        let data = DocumentData::new(protein("MLS"));
        let state =
            CodonToolsState::new(CodonToolsKind::ReverseTranslate, &data.sequence, 0..3).unwrap();
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(700.0, 600.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, (state, data): &mut (CodonToolsState, DocumentData)| {
                    show(ui.ctx(), state, data, 0, 0);
                },
                (state, data),
            );
        harness.run();
        harness.get_by_label_contains("Codon usage tables are reference data");
        harness.get_by_label("none imported");
        // L y S no tienen codón degenerado único: el aviso es visible.
        assert!(
            harness
                .query_all_by_label_contains("no single degenerate codon")
                .count()
                >= 2
        );

        crate::i18n::set_lang(crate::i18n::Lang::Es);
        harness.run();
        harness.get_by_label_contains("Las tablas de uso de codones son datos de referencia");
        harness.get_by_label("ninguna importada");
        crate::i18n::set_lang(crate::i18n::Lang::En);
    }

    #[test]
    fn codon_tools_needs_a_selection_that_is_a_multiple_of_three() {
        let mut dna = Sequence::new_empty(SeqKind::Dna);
        dna.residues = "ATGATGATG".to_owned();
        for kind in [CodonToolsKind::ModifyCodons, CodonToolsKind::SilentSite] {
            let err = |range| CodonToolsState::new(kind, &dna, range).err();
            assert_eq!(err(0..4), Some(OpenError::Range(RangeError::NotInFrame)));
            assert_eq!(err(3..3), Some(OpenError::Range(RangeError::Empty)));
            assert_eq!(err(0..12), Some(OpenError::Range(RangeError::OutOfBounds)));
            assert!(CodonToolsState::new(kind, &dna, 0..6).is_ok());
        }
    }

    #[test]
    fn codon_tools_dialog_lists_hits() {
        reset_settings();
        let mut dna = Sequence::new_empty(SeqKind::Dna);
        dna.residues = "GAGTTC".to_owned();
        let data = DocumentData::new(dna);
        let mut state =
            CodonToolsState::new(CodonToolsKind::SilentSite, &data.sequence, 0..6).unwrap();
        state.enzyme_idx = ENZYMES.iter().position(|e| e.name == "EcoRI").unwrap();
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(700.0, 600.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, (state, data): &mut (CodonToolsState, DocumentData)| {
                    show(ui.ctx(), state, data, 0, 0);
                },
                (state, data),
            );
        harness.run();
        harness.get_by_label_contains("Site at 1");
        harness.get_by_label_contains("GAG→GAA");
        harness.get_by_label_contains("Only the local window");

        crate::i18n::set_lang(crate::i18n::Lang::Es);
        harness.run();
        harness.get_by_label_contains("Sitio en 1");
        harness.get_by_label_contains("Solo se mira una ventana local");
        crate::i18n::set_lang(crate::i18n::Lang::En);
    }

    type Dialog = (CodonToolsState, DocumentData, u64);

    fn dialog(
        state: CodonToolsState,
        data: DocumentData,
    ) -> egui_kittest::Harness<'static, Dialog> {
        egui_kittest::Harness::builder()
            .with_size(egui::vec2(700.0, 600.0))
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                |ui, (state, data, revision): &mut Dialog| {
                    show(ui.ctx(), state, data, 0, *revision);
                },
                (state, data, 0),
            )
    }

    fn dna_data(residues: &str) -> DocumentData {
        let mut dna = Sequence::new_empty(SeqKind::Dna);
        dna.residues = residues.to_owned();
        DocumentData::new(dna)
    }

    #[test]
    fn silent_hits_are_recomputed_when_the_document_revision_changes() {
        reset_settings();
        let data = dna_data("GAGTTC");
        let mut state =
            CodonToolsState::new(CodonToolsKind::SilentSite, &data.sequence, 0..6).unwrap();
        state.enzyme_idx = ENZYMES.iter().position(|e| e.name == "EcoRI").unwrap();
        let mut harness = dialog(state, data);
        harness.run();
        harness.get_by_label_contains("Site at 1");

        // Sin nueva revisión el resultado se reutiliza aunque el texto haya cambiado.
        harness.state_mut().1.sequence.residues = "ATGTGG".to_owned();
        harness.run();
        harness.get_by_label_contains("Site at 1");

        harness.state_mut().2 = 1;
        harness.run();
        harness.get_by_label_contains("No silent change reaches this site");
    }

    #[test]
    fn modify_codons_is_cached_until_the_revision_changes() {
        reset_settings();
        let mut current = settings::current();
        let mut weights = vec![1.0f32; 64];
        weights[crate::analysis::translate::codon_index(b'C', b'T', b'G').unwrap()] = 50.0;
        current.codon_tables.push(CodonTable {
            name: "t".into(),
            weights,
        });
        settings::set_current(current);

        let data = dna_data("CTTCTT");
        let mut state =
            CodonToolsState::new(CodonToolsKind::ModifyCodons, &data.sequence, 0..6).unwrap();
        state.cmode = CodonMode::AllToTop;
        let mut harness = dialog(state, data);
        harness.run();
        harness.get_by_label_contains("2 codons will change");

        harness.state_mut().1.sequence.residues = "CTGCTG".to_owned();
        harness.run();
        harness.get_by_label_contains("2 codons will change");

        harness.state_mut().2 = 1;
        harness.run();
        harness.get_by_label_contains("0 codons will change");
        reset_settings();
    }

    #[test]
    fn a_document_that_shrinks_shows_the_range_error() {
        reset_settings();
        let data = dna_data("GAGTTC");
        let state = CodonToolsState::new(CodonToolsKind::SilentSite, &data.sequence, 0..6).unwrap();
        let mut harness = dialog(state, data);
        harness.run();
        harness.state_mut().1.sequence.residues = "GAG".to_owned();
        harness.state_mut().2 = 1;
        harness.run();
        harness.get_by_label_contains("outside the sequence");
    }

    #[test]
    fn the_codon_tool_offers_building_a_table_from_the_document() {
        use egui_kittest::kittest::Queryable;
        reset_settings();
        let mut data = dna_data(&"GCT".repeat(120));
        data.sequence.features.push(crate::model::Feature {
            name: "cds".into(),
            kind: "CDS".into(),
            strand: crate::model::Strand::Forward,
            ranges: crate::model::single_range(0..360),
            qualifiers: Vec::new(),
        });
        let state =
            CodonToolsState::new(CodonToolsKind::ModifyCodons, &data.sequence, 0..6).unwrap();
        let mut harness = dialog(state, data);
        harness.run();
        harness
            .get_by_label("Build from this document's CDS…")
            .click();
        harness.run();
        harness.get_by_label_contains("from 120 codons");
        assert_eq!(settings::current().codon_tables.len(), 1);
        reset_settings();
    }
}
