//! Menú contextual y ventana de propiedades de un feature. Compartido por Sequence y Map.

use eframe::egui::{self, Align2, Pos2, RichText};
use crate::blast::{self, BlastJob, BlastKind};
use std::sync::mpsc::TryRecvError;
use std::time::{Duration, Instant};

use crate::genetic_code::CODES;
use crate::model::{Feature, SeqKind, Sequence, Strand};
use crate::seqview::{complement, protein_kda, translation_of, SeqViewState};
use crate::model::primer::Primer;

/// Si es true, el texto copiado lleva los extremos: 5'-ATG…-3'.
const COPY_WITH_ENDS: bool = false;

#[derive(Default)]
pub struct FeatureUi {
    menu: Option<MenuTarget>,
    props: Option<Feature>,
    blast: Option<BlastJob>,
    blast_msg: Option<String>,
    last_blast: Option<Instant>,
}

struct MenuTarget {
    feature: Feature,
    pos: Pos2,
    /// Primer fotograma tras abrir: el clic que lo abrió no debe cerrarlo.
    fresh: bool,
}

impl FeatureUi {
    pub fn open_menu(&mut self, f: &Feature, pos: Pos2) {
        self.menu = Some(MenuTarget {
            feature: f.clone(),
            pos,
            fresh: true,
        });
    }
}

#[derive(Clone, Copy)]
enum Action {
    CopyDna,
    CopyComplement,
    CopyReverseComplement,
    CopyAminoAcids,
    Select,
    Properties,
    BlastDna,
    BlastProtein,
    AddPrimerForward,
    AddPrimerReverse,
}

pub fn show(ctx: &egui::Context, seq: &Sequence, view: &mut SeqViewState) {
    menu(ctx, seq, view);
    properties(ctx, seq, view);
    blast_status(ctx, view);
}

// ---------- Menú ----------

fn menu(ctx: &egui::Context, seq: &Sequence, view: &mut SeqViewState) {
    let Some(t) = view.feature_ui.menu.as_ref() else {
        return;
    };

    let (f, pos, fresh) = (t.feature.clone(), t.pos, t.fresh);
    let has_aa = amino_acids(seq, &f).is_some();
    let mut chosen: Option<Action> = None;
    let is_selection = f.kind == "selection";
    let is_dna = seq.kind == SeqKind::Dna;
    let aa_label = if is_selection {
        "Copy translation (frame +1)"
    } else {
        "Copy amino acids"
    };

    let area = egui::Area::new(egui::Id::unique("feature_menu"))
        .order(egui::Order::Foreground)
        .fixed_pos(pos)
        .show(ctx, |ui| {
            egui::Frame::popup(ui.style()).show(ui, |ui| {
                ui.label(RichText::new(&f.name).strong());

                if is_selection {
                    let bp: usize =
                        f.ranges.iter().map(|r| r.end - r.start).sum();
                    ui.weak(format!("{bp} bp"));
                } else {
                    ui.weak(format!("{} · {}", f.kind, f.strand.symbol()));
                }

                ui.separator();

                let mut item = |ui: &mut egui::Ui,
                                enabled: bool,
                                text: &str,
                                a: Action| {
                    if ui
                        .add_enabled(
                            enabled,
                            egui::Button::new(text).frame(false),
                        )
                        .clicked()
                    {
                        chosen = Some(a);
                    }
                };

                item(ui, true, "Copy DNA (5'→3')", Action::CopyDna);
                item(
                    ui,
                    true,
                    "Copy complement (3'→5')",
                    Action::CopyComplement,
                );
                item(
                    ui,
                    true,
                    "Copy reverse complement (5'→3')",
                    Action::CopyReverseComplement,
                );
                item(ui, has_aa, aa_label, Action::CopyAminoAcids);

                ui.separator();

                if !is_selection {
                    item(ui, true, "Select feature", Action::Select);
                }

                item(ui, true, "Properties…", Action::Properties);

                ui.separator();

                item(ui, true, "BLAST sequence (blastn)", Action::BlastDna);
                item(ui, has_aa, "BLAST protein (blastp)", Action::BlastProtein);

                // Primers: solo para selecciones de ADN.
                if is_selection && is_dna {
                    ui.separator();

                    item(
                        ui,
                        true,
                        "Añadir primer forward",
                        Action::AddPrimerForward,
                    );

                    item(
                        ui,
                        true,
                        "Añadir primer reverse",
                        Action::AddPrimerReverse,
                    );
                }
            });
        });

    let pressed_outside = ctx.input(|i| {
        i.pointer.any_pressed()
            && i.pointer
                .interact_pos()
                .is_some_and(|p| !area.response.rect.contains(p))
    });

    let esc = ctx.input(|i| i.key_pressed(egui::Key::Escape));

    if let Some(a) = chosen {
        perform(a, &f, seq, view, ctx);
        view.feature_ui.menu = None;
    } else if esc || (pressed_outside && !fresh) {
        view.feature_ui.menu = None;
    } else if let Some(t) = view.feature_ui.menu.as_mut() {
        t.fresh = false;
    }
}

fn perform(
    a: Action,
    f: &Feature,
    seq: &Sequence,
    view: &mut SeqViewState,
    ctx: &egui::Context,
) {
    match a {
        Action::CopyDna => ctx.copy_text(tagged(top_strand(seq, f), "5'", "3'")),

        Action::CopyComplement => {
            let rna = seq.kind == SeqKind::Rna;
            let s: String = top_strand(seq, f)
                .chars()
                .map(|c| complement(c, rna))
                .collect();

            ctx.copy_text(tagged(s, "3'", "5'"));
        }

        Action::CopyReverseComplement => {
            let rna = seq.kind == SeqKind::Rna;
            let s: String = top_strand(seq, f)
                .chars()
                .rev()
                .map(|c| complement(c, rna))
                .collect();

            ctx.copy_text(tagged(s, "5'", "3'"));
        }

        Action::CopyAminoAcids => {
            if let Some(p) = amino_acids(seq, f) {
                ctx.copy_text(p);
            }
        }

        Action::Select => {
            view.anchor = Some(f.start());
            view.head = f.end().saturating_sub(1).max(f.start());
            view.caret = None;
            view.scroll_to = Some(f.start());
        }

        Action::Properties => view.feature_ui.props = Some(f.clone()),

        Action::BlastDna | Action::BlastProtein => start_blast(a, f, seq, view),

        Action::AddPrimerForward => add_primer(view, seq, f, true),
        Action::AddPrimerReverse => add_primer(view, seq, f, false),
    }
}

/// Añade un primer a partir de una selección representada como feature temporal.
/// Prepara el primer y abre el editor; no lo añade hasta confirmar.
fn add_primer(
    view: &mut SeqViewState,
    seq: &Sequence,
    f: &Feature,
    forward: bool,
) {
    if seq.kind != SeqKind::Dna || f.kind != "selection" {
        return;
    }

    let Some(range) = f.ranges.first() else {
        return;
    };

    let Some(selected) = seq.residues.get(range.clone()) else {
        return;
    };

    let selected = selected.to_ascii_uppercase();

    let sequence = if forward {
        selected
    } else {
        crate::restriction::revcomp(&selected)
    };

    let suffix = if forward { "F" } else { "R" };

    let primer = Primer {
        name: view.primers.next_name(suffix),
        sequence,
        tail_len: 0,
    };

    view.primers.begin_new(primer, view.code_idx);
}

fn next_primer_name(view: &SeqViewState, suffix: &str) -> String {
    let mut n = 1;

    loop {
        let name = format!("P{n}_{suffix}");

        if !view.primers.items.iter().any(|p| p.name == name) {
            return name;
        }

        n += 1;
    }
}

/// Complemento inverso de ADN, en 5′→3′.
fn reverse_complement(sequence: &str) -> String {
    sequence
        .bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'T' => 'A',
            b'C' => 'G',
            b'G' => 'C',
            _ => 'N',
        })
        .collect()
}

fn tagged(s: String, left: &str, right: &str) -> String {
    if COPY_WITH_ENDS {
        format!("{left}-{s}-{right}")
    } else {
        s
    }
}

/// Hebra superior del feature, en el orden de sus rangos.
fn top_strand(seq: &Sequence, f: &Feature) -> String {
    let res = seq.residues.as_bytes();

    f.ranges
        .iter()
        .flat_map(|r| res.get(r.clone()).unwrap_or(&[]).iter())
        .map(|&b| (b as char).to_ascii_uppercase())
        .collect()
}

/// Proteína del feature: la guardada o, para una CDS sin traducción, la calculada.
fn amino_acids(seq: &Sequence, f: &Feature) -> Option<String> {
    if let Some(p) = translation_of(f) {
        return Some(p.to_owned());
    }

    if f.kind != "CDS" && f.kind != "selection" {
        return None;
    }

    let mut nt: Vec<char> = top_strand(seq, f).chars().collect();

    if f.strand == Strand::Reverse {
        let rna = seq.kind == SeqKind::Rna;
        nt = nt.iter().rev().map(|&c| complement(c, rna)).collect();
    }

    let skip = f
        .qualifier("codon_start")
        .and_then(|v| v.trim().parse::<usize>().ok())
        .map_or(0, |c| c.clamp(1, 3) - 1);

    let code = f
        .qualifier("transl_table")
        .and_then(|v| v.trim().parse::<u8>().ok())
        .and_then(|id| CODES.iter().find(|c| c.id == id))
        .unwrap_or(&CODES[0]);

    let idx = |c: char| match c.to_ascii_uppercase() {
        'T' | 'U' => Some(0),
        'C' => Some(1),
        'A' => Some(2),
        'G' => Some(3),
        _ => None,
    };

    let mut out = String::new();

    for c in nt.get(skip..)?.chunks_exact(3) {
        match (idx(c[0]), idx(c[1]), idx(c[2])) {
            (Some(a), Some(b), Some(d)) => out.push(code.aa(16 * a + 4 * b + d)),
            _ => out.push('X'),
        }
    }

    Some(out.trim_end_matches('*').to_owned())
}

// ---------- Propiedades ----------

fn properties(ctx: &egui::Context, seq: &Sequence, view: &mut SeqViewState) {
    let Some(f) = view.feature_ui.props.clone() else {
        return;
    };

    let mut open = true;

    egui::Window::new(format!("Properties · {}", f.name))
        .id(egui::Id::unique("feature_props"))
        .open(&mut open)
        .collapsible(false)
        .default_width(400.0)
        .pivot(Align2::CENTER_CENTER)
        .default_pos(ctx.content_rect().center())
        .show(ctx, |ui| {
            let bp: usize = f.ranges.iter().map(|r| r.end - r.start).sum();

            let location = f
                .ranges
                .iter()
                .map(|r| format!("{}..{}", r.start + 1, r.end))
                .collect::<Vec<_>>()
                .join(", ");

            egui::Grid::new("props_grid")
                .num_columns(2)
                .spacing([14.0, 4.0])
                .show(ui, |ui| {
                    let row = |ui: &mut egui::Ui, k: &str, v: String| {
                        ui.label(RichText::new(k).weak());
                        ui.label(v);
                        ui.end_row();
                    };

                    row(ui, "Name", f.name.clone());
                    row(ui, "Type", f.kind.clone());
                    row(ui, "Strand", f.strand.symbol().to_owned());
                    row(ui, "Location", location);
                    row(ui, "Length", format!("{bp} bp"));

                    let top = top_strand(seq, &f);

                    if !top.is_empty() {
                        let gc = top
                            .chars()
                            .filter(|c| matches!(c, 'G' | 'C'))
                            .count();

                        row(
                            ui,
                            "GC",
                            format!(
                                "{:.1} %",
                                gc as f32 * 100.0 / top.len() as f32
                            ),
                        );
                    }

                    if let Some(p) = translation_of(&f) {
                        row(ui, "Amino acids", format!("{} aa", p.len()));
                        row(ui, "Mass", format!("{:.1} kDa", protein_kda(p)));
                    }

                    for (key, label) in [
                        ("frame", "Frame"),
                        ("start_signal", "Start signal"),
                        ("chance_e", "Chance E"),
                        ("orf_verdict", "Verdict"),
                    ] {
                        if let Some(v) = f.qualifier(key) {
                            row(ui, label, v.to_owned());
                        }
                    }

                    for (k, v) in &f.qualifiers {
                        let shown = [
                            "translation",
                            "frame",
                            "start_signal",
                            "chance_e",
                            "orf_verdict",
                        ];

                        if !shown.contains(&k.as_str()) {
                            row(ui, k, v.clone());
                        }
                    }
                });

            if let Some(p) = translation_of(&f) {
                ui.separator();

                ui.horizontal(|ui| {
                    ui.strong("Translation");

                    if ui.small_button("Copy").clicked() {
                        ui.ctx().copy_text(p.to_owned());
                    }
                });

                egui::ScrollArea::vertical().max_height(120.0).show(ui, |ui| {
                    ui.label(RichText::new(p).monospace());
                });
            }
        });

    if !open {
        view.feature_ui.props = None;
    }
}

/// Secuencia del feature en su sentido de lectura, en ADN (U→T).
fn reading_dna(seq: &Sequence, f: &Feature) -> String {
    let top = top_strand(seq, f);

    let s: String = if f.strand == Strand::Reverse {
        let rna = seq.kind == SeqKind::Rna;
        top.chars().rev().map(|c| complement(c, rna)).collect()
    } else {
        top
    };

    s.replace('U', "T")
}

fn start_blast(a: Action, f: &Feature, seq: &Sequence, view: &mut SeqViewState) {
    let st = &mut view.feature_ui;

    if st.blast.is_some() {
        st.blast_msg = Some("Ya hay un envío en curso".to_owned());
        return;
    }

    if st.last_blast.is_some_and(|t| t.elapsed() < Duration::from_secs(10)) {
        st.blast_msg = Some(
            "El NCBI pide esperar 10 s entre envíos; inténtalo de nuevo en unos segundos"
                .to_owned(),
        );
        return;
    }

    let (kind, query) = match a {
        Action::BlastProtein => (
            BlastKind::Protein,
            amino_acids(seq, f).unwrap_or_default(),
        ),
        _ => (BlastKind::Nucleotide, reading_dna(seq, f)),
    };

    if query.is_empty() {
        return;
    }

    st.last_blast = Some(Instant::now());
    st.blast = Some(blast::submit(kind, &f.name, &query));
    st.blast_msg = Some("Enviando a NCBI BLAST…".to_owned());
}

/// Recoge la respuesta del hilo y muestra un aviso abajo a la derecha.
fn blast_status(ctx: &egui::Context, view: &mut SeqViewState) {
    let st = &mut view.feature_ui;

    if let Some(job) = st.blast.as_ref() {
        match job.rx.try_recv() {
            Ok(Ok(s)) => {
                let _ = open::that(blast::results_url(&s.rid));
                st.blast_msg = Some(format!(
                    "BLAST enviado (RID {}). Resultados en el navegador; estimado: ~{} s.",
                    s.rid, s.rtoe
                ));
                st.blast = None;
            }
            Ok(Err(e)) => {
                st.blast_msg = Some(format!("BLAST falló: {e}"));
                st.blast = None;
            }
            Err(TryRecvError::Empty) => {
                ctx.request_repaint_after(Duration::from_millis(300));
            }
            Err(TryRecvError::Disconnected) => {
                st.blast_msg = Some("BLAST: el envío se interrumpió".to_owned());
                st.blast = None;
            }
        }
    }

    if let Some(msg) = st.blast_msg.clone() {
        let mut close = false;

        egui::Area::new(egui::Id::unique("blast_toast"))
            .order(egui::Order::Foreground)
            .anchor(Align2::RIGHT_BOTTOM, egui::vec2(-16.0, -48.0))
            .show(ctx, |ui| {
                egui::Frame::popup(ui.style()).show(ui, |ui| {
                    ui.set_max_width(340.0);

                    ui.horizontal(|ui| {
                        ui.label(msg);

                        if ui.small_button("×").clicked() {
                            close = true;
                        }
                    });
                });
            });

        if close {
            st.blast_msg = None;
        }
    }
}

/// Feature temporal que representa un tramo seleccionado (lo, hi inclusivos).
pub fn selection_feature(lo: usize, hi: usize) -> Feature {
    Feature {
        name: format!("Selection {}..{}", lo + 1, hi + 1),
        kind: "selection".to_owned(),
        strand: Strand::Forward,
        ranges: vec![lo..hi + 1],
        qualifiers: Vec::new(),
    }
}