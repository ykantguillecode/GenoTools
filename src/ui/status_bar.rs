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
) {
    let mut total = format!("{} {}", sequence.len(), sequence.kind.unit());
    if sequence.kind != SeqKind::Protein {
        total = format!("{total} · {}", sequence.topology.label());
    }

    let selection = view.selection(sequence.len()).and_then(|span| {
        sequence
            .span_residues(span)
            .map(|selected| (span, selected))
    });
    let text = match (&selection, view.caret) {
        (Some((span, selected)), _) => Some(selection_text(sequence, *span, selected, reaction)),
        (None, Some(caret)) => Some(trf!("Position {}", "Posición {}", caret + 1)),
        (None, None) => None,
    };
    let feature = selection.as_ref().and_then(|(span, _)| {
        let n = sequence.len();
        let range = span.linear(n)?;
        let (lo, hi) = (range.start, range.end - 1);
        sequence
            .features
            .iter()
            .find(|f| f.kind != "source" && f.selectable_span(sequence.len()) == Some((lo, hi)))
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

fn selection_text(sequence: &Sequence, span: Span, selected: &str, reaction: &TmParams) -> String {
    let length = span.len;
    let n = sequence.len();
    let location = if span.wraps(n) {
        format!("{}..{n} + 1..{}", span.start + 1, span.start + length - n)
    } else {
        format!("{}..{}", span.start + 1, span.start + length)
    };
    let mut text = format!("{location} ({} {})", length, sequence.kind.unit());

    if sequence.kind == SeqKind::Protein {
        text.push_str(&format!(
            " · {:.1} kDa",
            crate::analysis::codons::protein_kda(selected)
        ));
        if let Some(pi) = crate::analysis::codons::isoelectric_point(selected) {
            text.push_str(&format!(" · pI {pi:.2}"));
        }
    } else {
        let gc = selected
            .bytes()
            .filter(|base| matches!(base, b'G' | b'C' | b'g' | b'c'))
            .count();

        text.push_str(&format!(" · GC {:.1}%", gc as f64 * 100.0 / length as f64));

        if sequence.kind == SeqKind::Dna
            && (TM_MIN_LEN..=TM_MAX_LEN).contains(&length)
            && let Some(thermo) =
                tm::thermo(selected, reaction).filter(|value| value.tm.is_finite())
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
pub fn show(ui: &mut egui::Ui, sequence: &Sequence, view: &SeqViewState, reaction: &TmParams) {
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
            show_contents(ui, sequence, view, reaction);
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
        assert!(selection_hint(&ctx).starts_with("Clic o arrastra"));
        assert_eq!(crate::ui::display_panel::display_label(), "Visualización");
    }
}
