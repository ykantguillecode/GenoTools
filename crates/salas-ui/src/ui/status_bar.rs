//! Barra de estado: selección, GC y Tm.

use eframe::egui::{self, Align, FontId, Layout};

use crate::analysis::tm::{self, TmParams};
use crate::model::format_location;
use crate::model::{SeqKind, Sequence, Span};
use crate::ui::layout::INFO_BAR_H;
use crate::ui::seqview::{SeqViewState, TM_MAX_LEN, TM_MIN_LEN};
use crate::ui::shortcuts;
use crate::ui::theme::{palette, spacing};

/// Selection or caret and selected feature on the left, length on the right.
pub fn show_contents(
    ui: &mut egui::Ui,
    sequence: &Sequence,
    view: &SeqViewState,
    reaction: &TmParams,
    counts: &[usize],
) {
    let mut total = format!("{} {}", sequence.len(), sequence.kind.unit());
    if sequence.kind != SeqKind::Protein {
        total = format!("{total} · {}", sequence.topology.label());
    }
    if let Some(set) = view.enzyme_set.as_deref() {
        let (cut, all) = crate::ui::digest_ui::set_counts(
            Some(set),
            &crate::ui::settings::current().enzyme_sets,
            counts,
        );
        total = format!(
            "{total} · {}",
            trf!(
                "{} · {}/{}",
                "{} · {}/{}",
                crate::ui::digest_ui::set_label(set),
                cut,
                all
            )
        );
    }

    let selection = view.selection(sequence.len());
    let text = match (&selection, view.caret) {
        (Some(span), _) => Some(selection_text(sequence, *span, reaction)),
        (None, Some(caret)) => Some(trf!("Position {}", "Posición {}", caret + 1)),
        (None, None) => None,
    };
    let feature = selection.as_ref().and_then(|span| {
        sequence
            .features
            .iter()
            .find(|f| f.kind != "source" && f.selection_span(sequence.len()) == Some(*span))
    });

    ui.style_mut().override_font_id = Some(FontId::proportional(12.0));

    ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
        ui.weak(total);
        ui.separator();
        ui.with_layout(Layout::left_to_right(Align::Center), |ui| {
            let Some(text) = text else {
                ui.add(
                    egui::Label::new(egui::RichText::new(selection_hint(ui.ctx())).weak())
                        .truncate(),
                );
                return;
            };
            ui.add(egui::Label::new(text).truncate());
            if let Some(feature) = feature {
                ui.separator();
                let info = format!(
                    "{} · {} · {}",
                    feature.name,
                    feature.kind,
                    format_location(&feature.ranges, sequence.len(), sequence.topology),
                );
                ui.add(egui::Label::new(info).truncate());
            }
        });
    });
}

/// G+C del tramo sin copiarlo (con todo seleccionado, copiar N bytes por frame era el coste).
fn gc_count(sequence: &Sequence, span: Span) -> usize {
    let bytes = sequence.residues.as_bytes();
    span.ranges(bytes.len())
        .into_iter()
        .map(|r| {
            bytes[r]
                .iter()
                .filter(|base| matches!(base, b'G' | b'C' | b'g' | b'c'))
                .count()
        })
        .sum()
}

fn selection_text(sequence: &Sequence, span: Span, reaction: &TmParams) -> String {
    let length = span.len;
    let n = sequence.len();
    let location = if span.wraps(n) {
        format!("{}..{n} + 1..{}", span.start + 1, span.start + length - n)
    } else {
        format!("{}..{}", span.start + 1, span.start + length)
    };
    let mut text = format!("{location} ({} {})", length, sequence.kind.unit());

    if sequence.kind == SeqKind::Protein {
        let selected = sequence.span_residues(span).unwrap_or_default();
        text.push_str(&format!(
            " · {:.1} kDa",
            crate::analysis::codons::protein_kda(&selected)
        ));
        if let Some(pi) = crate::analysis::codons::isoelectric_point(&selected) {
            text.push_str(&format!(" · pI {pi:.2}"));
        }
    } else {
        let gc = gc_count(sequence, span);

        text.push_str(&format!(" · GC {:.1}%", gc as f64 * 100.0 / length as f64));

        if sequence.kind == SeqKind::Dna
            && (TM_MIN_LEN..=TM_MAX_LEN).contains(&length)
            && let Some(selected) = sequence.span_residues(span)
            && let Some(thermo) =
                tm::thermo(&selected, reaction).filter(|value| value.tm.is_finite())
        {
            text.push_str(&format!(" · Tm {:.1} °C", thermo.tm));
            if thermo.self_complementary {
                text.push_str(tr!(" · self-complementary", " · autocomplementaria"));
            }
        }
    }

    text
}

/// Panel inferior del documento; debe llamarse antes de la vista central.
pub fn show(
    ui: &mut egui::Ui,
    sequence: &Sequence,
    view: &SeqViewState,
    reaction: &TmParams,
    counts: &[usize],
) {
    let p = palette(ui);
    egui::Panel::bottom("seq_status")
        .exact_size(INFO_BAR_H)
        .resizable(false)
        .frame(
            egui::Frame::new()
                .fill(p.bg)
                .inner_margin(egui::Margin::symmetric(spacing::SP_SM as i8, 0)),
        )
        .show(ui, |ui| {
            show_contents(ui, sequence, view, reaction, counts);
        });
}

fn selection_hint(ctx: &egui::Context) -> String {
    trf!(
        "Click or drag to select · {} all · {} copy · Esc clear",
        "Clic o arrastra para seleccionar · {} todo · {} copiar · Esc quitar",
        ctx.format_shortcut(&shortcuts::SELECT_ALL),
        ctx.format_shortcut(&shortcuts::COPY),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use eframe::egui::os::OperatingSystem;
    use egui_kittest::{Harness, kittest::Queryable};

    #[test]
    fn hint_uses_the_shortcuts_of_the_operating_system() {
        let hint = |os| {
            let mut harness = Harness::builder()
                .with_size(egui::vec2(800.0, 100.0))
                .with_os(os)
                .with_context_setup(crate::ui::fonts::setup)
                .build_ui(|ui| {
                    show_contents(
                        ui,
                        &Sequence::new_empty(SeqKind::Dna),
                        &SeqViewState::new(&Sequence::new_empty(SeqKind::Dna)),
                        &TmParams::default(),
                        &[],
                    );
                });
            harness.run();
            harness
        };

        let nix = hint(OperatingSystem::Nix);
        nix.get_by_label_contains("Ctrl+A all · Ctrl+C copy");

        let mac = hint(OperatingSystem::Mac);
        mac.get_by_label_contains("⌘A all · ⌘C copy");
        assert!(mac.query_by_label_contains("Ctrl").is_none());
    }

    #[test]
    fn status_bar_switches_to_spanish() {
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        let ctx = egui::Context::default();
        // En macOS `format_shortcut` consulta las fuentes: hace falta un fotograma.
        ctx.run_ui(Default::default(), |_| {})
            .textures_delta
            .clear();
        assert!(selection_hint(&ctx).starts_with("Clic o arrastra"));
        assert_eq!(crate::ui::display_panel::display_label(), "Visualización");
    }

    fn dna(residues: &str, topology: crate::model::Topology) -> Sequence {
        let mut sequence = Sequence::new_empty(SeqKind::Dna);
        sequence.residues = residues.to_owned();
        sequence.topology = topology;
        sequence
    }

    #[test]
    fn gc_count_matches_the_copied_span() {
        let sequence = dna("ACGTGGCCaattgcGCAT", crate::model::Topology::Circular);
        for (start, len) in [(0, 18), (3, 6), (14, 8), (17, 18), (10, 1)] {
            let span = Span { start, len };
            let copied = sequence.span_residues(span).unwrap();
            let expected = copied
                .bytes()
                .filter(|b| matches!(b, b'G' | b'C' | b'g' | b'c'))
                .count();
            assert_eq!(gc_count(&sequence, span), expected, "{start}+{len}");
        }
    }

    #[test]
    fn selection_text_still_reports_tm_for_primers() {
        let sequence = dna("ATGCGTACGTTAGCCTAGGCATCAAA", crate::model::Topology::Linear);
        let text = selection_text(&sequence, Span { start: 0, len: 22 }, &TmParams::default());
        assert!(text.contains("GC ") && text.contains("Tm "), "{text}");
        let long = dna(&"ACGT".repeat(40), crate::model::Topology::Linear);
        let text = selection_text(&long, Span { start: 0, len: 160 }, &TmParams::default());
        assert!(text.contains("GC 50.0%") && !text.contains("Tm "), "{text}");
    }

    fn status_text(set: Option<&str>) -> Harness<'static> {
        let sequence = dna("ACGT", crate::model::Topology::Linear);
        let set = set.map(str::to_owned);
        let mut harness = Harness::builder()
            .with_size(egui::vec2(800.0, 100.0))
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui(move |ui| {
                let mut view = SeqViewState::new(&sequence);
                view.enzyme_set = set.clone();
                show_contents(ui, &sequence, &view, &TmParams::default(), &[]);
            });
        harness.run();
        harness
    }

    #[test]
    fn the_status_bar_names_the_chosen_enzyme_set() {
        crate::i18n::set_lang(crate::i18n::Lang::En);
        let label = crate::ui::digest_ui::set_label("builtin:single").to_owned();
        status_text(Some("builtin:single"))
            .get_by_label_contains(&format!("4 bp · linear · {label}"));
        status_text(Some("mine")).get_by_label_contains("4 bp · linear · mine");
    }

    #[test]
    fn the_status_bar_shows_the_set_count() {
        crate::i18n::set_lang(crate::i18n::Lang::En);
        let label = crate::ui::digest_ui::set_label("builtin:single").to_owned();
        status_text(Some("builtin:single")).get_by_label(&format!("4 bp · linear · {label} · 0/0"));
    }

    #[test]
    fn without_a_set_the_status_bar_text_does_not_change() {
        crate::i18n::set_lang(crate::i18n::Lang::En);
        status_text(None).get_by_label("4 bp · linear");
    }
}
