//! "De novo assembly" section of the shotgun results: summary, contig table and actions.

use crate::analysis::sequencing::report::{AssemblyReport, ShotgunReport};
use crate::analysis::sequencing::{contigs_note, contigs_to_fasta};
use crate::ui::charts::grouped;
use crate::ui::layout::section_header;
use crate::ui::theme::spacing;
use egui::{Button, RichText, Ui};

const TABLE_HEIGHT: f32 = 220.0;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AssemblyAction {
    /// Contig index, 0-based.
    Open(usize),
    /// Show this contig's sequence on the page.
    Show(usize),
    ExportFasta,
}

fn cell(ui: &mut Ui, width: f32, text: impl Into<RichText>) {
    ui.add_sized(
        [width, ui.spacing().interact_size.y],
        egui::Label::new(text.into()),
    );
}

/// Draws the section; returns what the user asked for.
pub fn show(ui: &mut Ui, shotgun: &ShotgunReport, selected: usize) -> Option<AssemblyAction> {
    let a: &AssemblyReport = shotgun.assembly.as_ref()?;
    let mut action = None;
    section_header(ui, tr!("De novo assembly", "Ensamblado de novo"));
    ui.add_space(spacing::SP_XS);
    ui.label(trf!(
        "Contigs: {} · Total length: {} bp · N50: {} bp",
        "Contigs: {} · Longitud total: {} pb · N50: {} pb",
        grouped(a.contig_count as u64),
        grouped(a.total_len as u64),
        grouped(a.n50 as u64)
    ));
    ui.label(trf!(
        "k = {} · minimum k-mer count: {}",
        "k = {} · recuento mínimo de k-meros: {}",
        a.k,
        a.min_count
    ));
    ui.weak(contigs_note());
    if a.contigs.len() < a.contig_count {
        ui.weak(trf!(
            "Only the first {} contigs are listed.",
            "Solo se listan los primeros {} contigs.",
            a.contigs.len()
        ));
    }
    if a.contigs.is_empty() {
        ui.weak(tr!(
            "No contigs were assembled.",
            "No se ensambló ningún contig."
        ));
        return None;
    }
    ui.add_space(spacing::SP_SM);
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = spacing::SP_SM;
        for (w, name) in [
            (80.0, tr!("Contig", "Contig")),
            (110.0, tr!("Length", "Longitud")),
            (80.0, tr!("Depth", "Prof.")),
            (90.0, tr!("Topology", "Topología")),
        ] {
            cell(ui, w, RichText::new(name).weak());
        }
    });
    let row = ui.spacing().interact_size.y;
    egui::ScrollArea::vertical()
        .id_salt("assembly_contigs")
        .max_height(TABLE_HEIGHT)
        .auto_shrink([false, true])
        .show_rows(ui, row, a.contigs.len(), |ui, rows| {
            for i in rows {
                let c = &a.contigs[i];
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = spacing::SP_SM;
                    let name = Button::selectable(i == selected, format!("contig_{}", i + 1));
                    if ui
                        .add_sized([80.0, ui.spacing().interact_size.y], name)
                        .on_hover_text(tr!("Show its sequence", "Ver su secuencia"))
                        .clicked()
                    {
                        action = Some(AssemblyAction::Show(i));
                    }
                    cell(
                        ui,
                        110.0,
                        format!("{} {}", grouped(c.sequence.len() as u64), tr!("bp", "pb")),
                    );
                    cell(
                        ui,
                        80.0,
                        format!("{:.1}×", c.depth).replace('.', tr!(".", ",")),
                    );
                    cell(
                        ui,
                        90.0,
                        if c.circular {
                            tr!("circular", "circular")
                        } else {
                            tr!("linear", "lineal")
                        },
                    );
                    if ui
                        .add(Button::new(tr!("Open", "Abrir")))
                        .on_hover_text(tr!(
                            "Open this contig as a new document",
                            "Abrir este contig como documento nuevo"
                        ))
                        .clicked()
                    {
                        action = Some(AssemblyAction::Open(i));
                    }
                });
            }
        });
    ui.add_space(spacing::SP_SM);
    if ui
        .button(tr!("Export contigs (FASTA)", "Exportar contigs (FASTA)"))
        .clicked()
    {
        action = Some(AssemblyAction::ExportFasta);
    }
    action
}

/// FASTA text of every listed contig (re-exported for the page).
pub fn fasta(shotgun: &ShotgunReport) -> Option<String> {
    shotgun.assembly.as_ref().map(contigs_to_fasta)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::analysis::sequencing::report::{AssembledContig, FilterStats, ReadTech};
    use egui_kittest::kittest::Queryable as _;

    pub(crate) fn shotgun_with_assembly() -> ShotgunReport {
        let contigs = vec![
            AssembledContig {
                sequence: "ACGT".repeat(500),
                depth: 42.0,
                circular: true,
            },
            AssembledContig {
                sequence: "TTGCA".repeat(60),
                depth: 12.5,
                circular: false,
            },
        ];
        ShotgunReport {
            tech: ReadTech::Short,
            filter: FilterStats::default(),
            mapping: None,
            assembly: Some(AssemblyReport {
                k: 31,
                min_count: 8,
                contig_count: 2,
                total_len: 2300,
                n50: 2000,
                contigs,
            }),
        }
    }

    #[test]
    fn assembly_section_shows_n50() {
        crate::i18n::set_lang(crate::i18n::Lang::En);
        let mut harness = egui_kittest::Harness::builder()
            .with_size(egui::vec2(900.0, 600.0))
            .with_accessibility_check(false)
            .with_context_setup(crate::ui::fonts::setup)
            .build_ui_state(
                |ui, (s, a): &mut (ShotgunReport, Option<AssemblyAction>)| {
                    if let Some(x) = show(ui, s, 0) {
                        *a = Some(x);
                    }
                },
                (shotgun_with_assembly(), None),
            );
        harness.run_steps(3);
        assert!(harness.query_by_label_contains("N50: 2,000").is_some());
        harness.get_by_label_contains("k = 31");
        harness.get_by_label("Contigs are not ordered or checked against a reference.");
        harness.get_by_label("contig_2");
        harness.get_all_by_label("Open").nth(1).unwrap().click();
        harness.run_steps(2);
        assert_eq!(harness.state().1, Some(AssemblyAction::Open(1)));
    }

    #[test]
    fn contigs_fasta_has_every_listed_contig() {
        use crate::analysis::sequencing::export::contigs_to_fasta;
        let a = shotgun_with_assembly().assembly.unwrap();
        let fasta = contigs_to_fasta(&a);
        assert_eq!(fasta.matches('>').count(), 2);
        assert!(fasta.starts_with(">contig_1\nACGT"));
        assert!(fasta.contains(">contig_2\nTTGCA"));
    }
}
