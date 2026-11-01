use eframe::egui::{self, RichText};

use crate::genetic_code::CODES;
use crate::model::{Feature, SeqKind, Sequence};
use crate::seqview::{SeqViewState, TOP_PAD};
use crate::translate::{
    reverse_complement, six_frames, transcribe_coding, transcribe_template, translate,
    translate_feature,
};

/// Máximo de bases que se procesan y de caracteres que se dibujan.
const MAX_NT: usize = 90_000;
const MAX_SHOW: usize = 30_000;

#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub enum TrMode {
    #[default]
    Frames,
    Selection,
    Feature,
    Rna,
}

pub struct TranslateState {
    mode: TrMode,
    frame: usize,
    reverse: bool,
    three: bool,
    stop_first: bool,
    code_idx: usize,
    feature: usize,
}

impl TranslateState {
    pub fn new(code_idx: usize) -> Self {
        Self {
            mode: TrMode::default(),
            frame: 0,
            reverse: false,
            three: false,
            stop_first: false,
            code_idx: code_idx.min(CODES.len() - 1),
            feature: 0,
        }
    }
}

fn aa3(c: char) -> &'static str {
    match c {
        'A' => "Ala", 'R' => "Arg", 'N' => "Asn", 'D' => "Asp", 'C' => "Cys",
        'Q' => "Gln", 'E' => "Glu", 'G' => "Gly", 'H' => "His", 'I' => "Ile",
        'L' => "Leu", 'K' => "Lys", 'M' => "Met", 'F' => "Phe", 'P' => "Pro",
        'S' => "Ser", 'T' => "Thr", 'W' => "Trp", 'Y' => "Tyr", 'V' => "Val",
        '*' => "Stp",
        _ => "Xaa",
    }
}

fn save_fasta(name: &str, prot: &str) {
    if let Some(path) = rfd::FileDialog::new()
        .add_filter("FASTA", &["fasta", "fa"])
        .set_file_name(format!("{name}.fasta"))
        .save_file()
    {
        let mut s = format!(">{name}\n");
        for c in prot.as_bytes().chunks(60) {
            s.push_str(std::str::from_utf8(c).unwrap_or(""));
            s.push('\n');
        }
        let _ = std::fs::write(path, s);
    }
}

fn show_block(ui: &mut egui::Ui, title: &str, one: &str, three: bool, fasta: Option<&str>) {
    ui.horizontal(|ui| {
        ui.strong(title);
        if ui.small_button("Copy").clicked() {
            ui.ctx().copy_text(one.to_owned());
        }
        if let Some(name) = fasta {
            if ui.small_button("Save FASTA…").clicked() {
                save_fasta(name, one);
            }
        }
    });
    let full: String = if three {
        one.chars().map(aa3).collect::<Vec<_>>().join(" ")
    } else {
        one.to_owned()
    };
    let shown: String = full.chars().take(MAX_SHOW).collect();
    ui.label(RichText::new(shown).monospace());
    if full.chars().count() > MAX_SHOW {
        ui.weak("… recortado en pantalla; Copy copia todo");
    }
    ui.add_space(8.0);
}

pub fn translate_page(ui: &mut egui::Ui, seq: &Sequence, view: &mut SeqViewState) {
    ui.add_space(TOP_PAD);
    if seq.kind == SeqKind::Protein || seq.is_empty() {
        ui.weak("La traducción necesita una secuencia de ADN o ARN.");
        return;
    }

    let bytes = seq.residues.as_bytes();
    let len = bytes.len();
    let sel = view.selection().map(|(lo, hi)| (lo.min(len - 1), hi.min(len - 1)));
    let mut select_range: Option<(usize, usize)> = None;
    let st = &mut view.translate;

    ui.horizontal_wrapped(|ui| {
        for (m, l) in [
            (TrMode::Frames, "6 frames"),
            (TrMode::Selection, "Selection"),
            (TrMode::Feature, "Feature"),
            (TrMode::Rna, "RNA"),
        ] {
            ui.selectable_value(&mut st.mode, m, l);
        }
    });

    if st.mode != TrMode::Rna {
        ui.horizontal_wrapped(|ui| {
            ui.label("Genetic code:");
            let cur = &CODES[st.code_idx];
            egui::ComboBox::from_id_salt("tr_code")
                .width(280.0)
                .selected_text(format!("{} · {}", cur.id, cur.name))
                .show_ui(ui, |ui| {
                    for (i, c) in CODES.iter().enumerate() {
                        ui.selectable_value(&mut st.code_idx, i, format!("{} · {}", c.id, c.name));
                    }
                });
            ui.checkbox(&mut st.three, "3-letter");
        });
    }
    ui.separator();

    let code = &CODES[st.code_idx];

    egui::ScrollArea::vertical()
        .id_salt("translate_scroll")
        .auto_shrink([false, false])
        .show(ui, |ui| match st.mode {
            TrMode::Frames => {
                let n = len.min(MAX_NT);
                if len > MAX_NT {
                    ui.colored_label(
                        egui::Color32::YELLOW,
                        format!("⚠ Secuencia larga: solo se traducen las primeras {MAX_NT} pb"),
                    );
                }
                for (strand, off, prot) in six_frames(&bytes[..n], code) {
                    let title = format!("Frame {}{}", strand.symbol(), off + 1);
                    show_block(ui, &title, &prot, st.three, None);
                }
            }
            TrMode::Selection => match sel {
                None => {
                    ui.weak("Selecciona un tramo en la pestaña Sequence.");
                }
                Some((lo, hi)) => {
                    ui.horizontal_wrapped(|ui| {
                        ui.label("Offset:");
                        egui::ComboBox::from_id_salt("tr_frame")
                            .width(60.0)
                            .selected_text(format!("+{}", st.frame + 1))
                            .show_ui(ui, |ui| {
                                for f in 0..3 {
                                    ui.selectable_value(&mut st.frame, f, format!("+{}", f + 1));
                                }
                            });
                        ui.checkbox(&mut st.reverse, "Reverse strand");
                        ui.checkbox(&mut st.stop_first, "Stop at first stop");
                    });
                    let slice = &bytes[lo..=hi];
                    let nt = if st.reverse { reverse_complement(slice) } else { slice.to_vec() };
                    let prot = translate(&nt, st.frame, code, st.stop_first);
                    ui.weak(format!("{}..{} · {} bp · {} aa", lo + 1, hi + 1, hi - lo + 1, prot.len()));
                    let name = format!("{}_{}-{}", seq.name, lo + 1, hi + 1);
                    show_block(ui, "Protein", &prot, st.three, Some(&name));
                }
            },
            TrMode::Feature => {
                let feats: Vec<&Feature> = seq
                    .features
                    .iter()
                    .filter(|f| f.kind == "CDS" || f.kind.starts_with("ORF"))
                    .collect();
                if feats.is_empty() {
                    ui.weak("No hay features CDS ni ORFs.");
                    return;
                }
                st.feature = st.feature.min(feats.len() - 1);
                let label = |f: &Feature| {
                    format!("{} ({}..{}, {})", f.name, f.start() + 1, f.end(), f.strand.symbol())
                };
                egui::ComboBox::from_id_salt("tr_feature")
                    .width(320.0)
                    .selected_text(label(feats[st.feature]))
                    .show_ui(ui, |ui| {
                        for (i, f) in feats.iter().enumerate() {
                            ui.selectable_value(&mut st.feature, i, label(f));
                        }
                    });
                let f = feats[st.feature];
                if ui.small_button("Select in sequence").clicked() {
                    select_range = Some((f.start(), f.end().saturating_sub(1).max(f.start())));
                }
                match translate_feature(seq, f, code) {
                    Ok(t) => {
                        if t.partial_codon {
                            ui.colored_label(egui::Color32::YELLOW, "⚠ La longitud no es múltiplo de 3");
                        }
                        if t.internal_stop {
                            ui.colored_label(egui::Color32::YELLOW, "⚠ Hay una parada antes del final");
                        }
                        ui.weak(format!(
                            "{} aa · {} · {}",
                            t.protein.trim_end_matches('*').len(),
                            if t.starts_with_atg { "ATG" } else { "sin ATG" },
                            if t.ends_with_stop { "con parada" } else { "sin parada" },
                        ));
                        show_block(ui, "Protein", &t.protein, st.three, Some(&f.name));
                    }
                    Err(e) => {
                        ui.weak(format!("No se pudo extraer el feature: {e:?}"));
                    }
                }
            }
            TrMode::Rna => {
                let (lo, hi) = sel.unwrap_or((0, len - 1));
                let hi = hi.min(lo + MAX_NT - 1);
                let slice = &bytes[lo..=hi];
                ui.weak(format!(
                    "{}..{} · {} {}",
                    lo + 1,
                    hi + 1,
                    hi - lo + 1,
                    if sel.is_some() { "(selección)" } else { "(secuencia completa)" }
                ));
                show_block(ui, "RNA, coding strand 5'→3'", &transcribe_coding(slice), false, None);
                show_block(ui, "RNA, opposite strand 5'→3'", &transcribe_template(slice), false, None);
            }
        });

    if let Some((a, b)) = select_range {
        view.anchor = Some(a);
        view.head = b;
        view.caret = None;
    }
}