//! Editable sequence view with an optional chromatogram track (SnapGene-style).

use crate::analysis::search::Marks;
use crate::formats::abi::ChromatogramData;
use crate::model::{SeqKind, Sequence};
use crate::ui::chromatogram_viewer::{ChromatogramConfig, ChromatogramViewer};
use crate::ui::sequence_page;
use crate::ui::seqview::Document;
use eframe::egui::{self, FontId};

/// State for the sequence editor tab.
pub struct SequenceEditorState {
    /// The document being edited.
    pub document: Box<Document>,
    /// Chromatogram viewer for rendering.
    chromatogram_viewer: Option<ChromatogramViewer>,
    /// Search marks (empty for sequencing reads).
    marks: Marks<'static>,
    /// Whether to show chromatogram track.
    pub show_chromatogram: bool,
}

impl SequenceEditorState {
    /// Selected base range in the read, inclusive.
    pub fn selection(&self) -> Option<(usize, usize)> {
        self.document.view.selection()
    }

    /// Create an editor for a sequence without a chromatogram.
    pub fn from_sequence(sequence: String, name: String) -> Self {
        Self::from_parts(None, sequence, Vec::new(), name)
    }

    /// Create an editor from a single ABI read.
    pub fn from_read(
        chromatogram: ChromatogramData,
        sequence: String,
        quality: Vec<u8>,
        name: String,
    ) -> Self {
        Self::from_parts(Some(chromatogram), sequence, quality, name)
    }

    fn from_parts(
        chromatogram: Option<ChromatogramData>,
        sequence: String,
        quality: Vec<u8>,
        name: String,
    ) -> Self {
        let mut model = Sequence::new_empty(SeqKind::Dna);
        model.name = name;
        model.residues = sequence.clone();

        let mut document = Document::new(model);
        // Referencia para detectar ediciones: sin cambios no hay nada que perder.
        document.mark_saved();

        let chromatogram = chromatogram.filter(|chrom| {
            !chrom.base_positions.is_empty()
                && (!chrom.a.is_empty()
                    || !chrom.c.is_empty()
                    || !chrom.g.is_empty()
                    || !chrom.t.is_empty())
        });
        let chromatogram_viewer = chromatogram.map(|chromatogram| {
            ChromatogramViewer::with_config(
                chromatogram,
                sequence,
                quality,
                ChromatogramConfig {
                    trace_height: 25.0,
                    trace_gap: 2.0,
                    show_base_calls: true,
                    show_quality: true,
                    base_font: FontId::monospace(9.0),
                    quality_font: FontId::monospace(8.0),
                    max_trace_value: 0,
                },
            )
        });

        Self {
            show_chromatogram: chromatogram_viewer.is_some(),
            chromatogram_viewer,
            document: Box::new(document),
            marks: Marks::empty(),
        }
    }
}

/// Show the sequence editor tab.
pub fn show(ui: &mut egui::Ui, state: &mut SequenceEditorState) {
    state.document.flush_analysis(ui.ctx());

    ui.horizontal(|ui| {
        ui.label(
            egui::RichText::new(&state.document.data.sequence.name)
                .size(16.0)
                .family(crate::ui::fonts::bold()),
        );
        ui.add_space(10.0);

        if state.chromatogram_viewer.is_some() {
            ui.checkbox(
                &mut state.show_chromatogram,
                tr!("Show chromatogram", "Mostrar cromatograma"),
            );
        } else {
            ui.weak(tr!("No electropherogram", "Sin electroferograma"));
        }

        if state.show_chromatogram && state.chromatogram_viewer.is_some() {
            ui.separator();
            ui.weak(tr!(
                "Traces: A=Green, C=Blue, G=Black, T=Red",
                "Traces: A=Verde, C=Azul, G=Negro, T=Rojo"
            ));
        }
    });

    ui.add_space(6.0);

    // Keep the traces in sync even while the chromatogram is hidden, so edits
    // made with the track collapsed are reflected when it is shown again.
    if let Some(viewer) = state.chromatogram_viewer.as_mut() {
        viewer.set_called_sequence(&state.document.data.sequence.residues);
    }

    let chromatogram = if state.show_chromatogram {
        state.chromatogram_viewer.as_mut()
    } else {
        None
    };

    let command = sequence_page::show(
        ui,
        &mut state.document.data,
        &mut state.document.view,
        &mut state.document.derived,
        &state.marks,
        chromatogram,
        0.0,
    );

    if let Some(command) = command {
        state.document.apply_edit(command);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn consensus_without_traces_opens_in_sequence_view() {
        let state = SequenceEditorState::from_sequence("ACGT".to_owned(), "demo".to_owned());

        assert_eq!(state.document.data.sequence.residues, "ACGT");
        assert!(state.chromatogram_viewer.is_none());
        assert!(!state.show_chromatogram);
    }

    #[test]
    fn read_with_traces_builds_the_chromatogram_view() {
        let state = SequenceEditorState::from_read(
            ChromatogramData {
                a: vec![1; 20],
                c: vec![1; 20],
                g: vec![1; 20],
                t: vec![1; 20],
                base_positions: vec![0.0, 5.0, 10.0, 15.0],
            },
            "ACGT".to_owned(),
            vec![30; 4],
            "read".to_owned(),
        );

        assert!(state.chromatogram_viewer.is_some());
        assert!(state.show_chromatogram);
    }
}
