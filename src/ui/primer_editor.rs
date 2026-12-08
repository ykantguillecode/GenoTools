//! Editor compacto de primers en diálogo modal.

use crate::ui::theme::{palette, spacing};
use std::ops::Range;

use eframe::egui;

use crate::analysis::tm::TmParams;
use crate::model::Sequence;
use crate::model::primer::Primer;
use crate::ui::layout;
use crate::ui::overlay;
use crate::ui::primer_insert::{self, InsertState};
use crate::ui::primer_preview::PrimerPreview;
use crate::ui::window_frame::{self, WindowFrame};

/// Separador, línea de error y botones, fuera del scroll.
const FOOTER_HEIGHT: f32 = 64.0;
const INITIAL_CUSTOM_COLOR: [u8; 3] = [85, 180, 235];

pub struct PrimerEditor {
    index: Option<usize>,
    name: String,
    color: Option<[u8; 3]>,
    tail: String,
    binding: String,
    tail_selection: Range<usize>,
    pending_tail_cursor: Option<usize>,
    inserts: InsertState,
    /// El error en línea no se muestra hasta que el usuario toca algo.
    touched: bool,
}

pub enum EditorResult {
    Save {
        index: Option<usize>,
        primer: Primer,
    },
    Cancel,
}

impl PrimerEditor {
    pub fn new(primer: Primer, index: Option<usize>, code_idx: usize) -> Self {
        let tail = primer.tail().to_owned();
        let binding = primer.binding_region().to_owned();
        let cursor = tail.chars().count();

        Self {
            index,
            name: primer.name,
            color: primer.color,
            tail,
            binding,
            tail_selection: cursor..cursor,
            pending_tail_cursor: Some(cursor),
            inserts: InsertState::with_code(code_idx),
            touched: false,
        }
    }

    pub fn editing_index(&self) -> Option<usize> {
        self.index
    }

    pub fn removed_before(&mut self, index: usize) {
        if let Some(current) = self.index
            && index < current
        {
            self.index = Some(current - 1);
        }
    }

    pub fn show(
        &mut self,
        ctx: &egui::Context,
        items: &[Primer],
        seq: &Sequence,
        reaction: &TmParams,
    ) -> Option<EditorResult> {
        let title = if self.index.is_some() {
            tr!("Edit primer", "Editar primer")
        } else {
            add_primer_label()
        };

        let mut enter = false;

        let max_height = (overlay::body_max_height(ctx) - FOOTER_HEIGHT).max(120.0);

        let free_enter = window_frame::enter_is_free(ctx);

        let response = WindowFrame::show_modal(
            ctx,
            egui::Id::unique("primer_editor"),
            title,
            overlay::dialog_width(ctx, 1040.0),
            |ui| {
                egui::ScrollArea::vertical()
                    .max_height(max_height)
                    .auto_shrink([false, true])
                    .show(ui, |ui| {
                        enter = self.contents(ui, seq, reaction);
                    });

                self.footer(ui, items, enter || free_enter)
            },
        );

        let (save, cancel) = response.inner;

        if cancel || (response.close_requested && !response.backdrop_clicked) {
            ctx.request_repaint();
            return Some(EditorResult::Cancel);
        }

        let primer = save?;
        ctx.request_repaint();

        Some(EditorResult::Save {
            index: self.index,
            primer,
        })
    }

    /// Devuelve `(primer a guardar, cancelar)`.
    fn footer(
        &mut self,
        ui: &mut egui::Ui,
        items: &[Primer],
        enter: bool,
    ) -> (Option<Primer>, bool) {
        ui.separator();

        // Se valida después de los campos para usar lo escrito en este frame.
        let validation = self.build(items);
        let error = validation.as_ref().err().map(String::as_str);
        self.touched |= enter;

        match error {
            Some(error) if self.touched => {
                let p = palette(ui);
                ui.add(egui::Label::new(egui::RichText::new(error).color(p.warning)).truncate())
                    .on_hover_text(error);
            }
            _ => {
                ui.label(" ");
            }
        }

        let label = if self.index.is_some() {
            tr!("Save changes", "Guardar cambios")
        } else {
            add_primer_label()
        };

        let (clicked, secondary) = layout::action_bar(ui, label, error, &[cancel_label()]);
        let cancel = secondary.first().copied().unwrap_or(false);

        (validation.ok().filter(|_| clicked || enter), cancel)
    }

    /// Devuelve true si se pulsó Enter en Nombre, Cola o Región de unión.
    fn contents(&mut self, ui: &mut egui::Ui, seq: &Sequence, reaction: &TmParams) -> bool {
        let mut enter = false;

        ui.spacing_mut().item_spacing.y = spacing::SP_XS;

        ui.horizontal_wrapped(|ui| {
            let label = ui.label(name_label());

            let name = ui
                .add(
                    egui::TextEdit::singleline(&mut self.name)
                        .id_salt("primer_editor_name")
                        .desired_width(300.0),
                )
                .labelled_by(label.id);
            self.touched |= name.changed();
            enter |= submitted(&name);

            ui.add_space(spacing::SP_MD);
            self.color_control(ui);
        });

        ui.add_space(spacing::SP_XS);

        ui.columns(2, |columns| {
            let tail_label = columns[0].label(tr!("5′ tail (optional)", "Cola 5′ — opcional")).on_hover_text(
                tr!("The panels insert at the cursor or replace the selected tail bases.", "Los paneles insertan en el cursor o sustituyen las bases seleccionadas de la cola."),
            );

            enter |= self.tail_field(&mut columns[0], tail_label.id);

            let binding_label = columns[1].label(binding_label_text()).on_hover_text(
                tr!("Region used to calculate Tm and find binding sites.", "Región utilizada para calcular la Tm y buscar los sitios de unión."),
            );

            let binding = columns[1]
                .add(
                    egui::TextEdit::singleline(&mut self.binding)
                        .id_salt("primer_editor_binding")
                        .font(egui::TextStyle::Monospace)
                        .desired_width(f32::INFINITY)
                        .hint_text(tr!("A, C, G and T", "A, C, G y T")),
                )
                .labelled_by(binding_label.id);
            self.touched |= binding.changed();
            enter |= submitted(&binding);
        });

        ui.separator();

        if let Some(fragment) = primer_insert::show(ui, &mut self.inserts) {
            self.insert_tail(&fragment);
            self.touched = true;
        }

        ui.separator();
        ui.add_space(spacing::SP_XS);

        let tail = normalize(&self.tail);
        let binding = normalize(&self.binding);

        PrimerPreview::new(&tail, &binding)
            .with_color(self.color)
            .show(ui, seq, reaction);

        ui.add_space(spacing::SP_SM);

        enter
    }

    fn color_control(&mut self, ui: &mut egui::Ui) {
        let before = self.color;
        let mut custom = self.color.is_some();

        if ui.checkbox(&mut custom, custom_color_label()).changed() {
            self.color = if custom {
                Some(INITIAL_CUSTOM_COLOR)
            } else {
                None
            };
        }

        if let Some(color) = self.color.as_mut() {
            ui.color_edit_button_srgb(color).on_hover_text(tr!(
                "Color of the name, bases and outline.",
                "Color del nombre, las bases y el contorno."
            ));
        }

        if self.color.is_some() {
            if ui.small_button(tr!("Reset", "Restablecer")).clicked() {
                self.color = None;
            }
        } else {
            ui.weak(tr!("Automatic", "Automático")).on_hover_text(tr!(
                "Blue for forward, pink for reverse.",
                "Azul para el directo y rosa para el inverso."
            ));
        }

        self.touched |= self.color != before;
    }

    fn tail_field(&mut self, ui: &mut egui::Ui, label: egui::Id) -> bool {
        let mut output = egui::TextEdit::singleline(&mut self.tail)
            .id_salt("primer_editor_tail")
            .font(egui::TextStyle::Monospace)
            .desired_width(f32::INFINITY)
            .hint_text(tr!(
                "Restriction sites, tags, adapters…",
                "Sitios de restricción, tags, adaptadores…"
            ))
            .show(ui);

        let response = output.response.response.clone().labelled_by(label);
        self.touched |= response.changed();
        let enter = submitted(&response);

        if let Some(position) = self.pending_tail_cursor.take() {
            let position = position.min(self.tail.chars().count());

            output
                .state
                .cursor
                .set_char_range(Some(egui::text::CCursorRange::one(
                    egui::text::CCursor::new(position),
                )));

            output.state.clone().store(ui.ctx(), output.response.id);

            output.response.request_focus();
            self.tail_selection = position..position;
        } else if let Some(range) = output.cursor_range {
            let first: usize = range.primary.index.into();
            let second: usize = range.secondary.index.into();
            self.tail_selection = first.min(second)..first.max(second);
        }

        enter
    }

    fn insert_tail(&mut self, fragment: &str) {
        let mut chars: Vec<char> = self.tail.chars().collect();
        let start = self.tail_selection.start.min(chars.len());
        let end = self.tail_selection.end.min(chars.len()).max(start);
        let added = fragment.chars().count();

        chars.splice(start..end, fragment.chars());
        self.tail = chars.into_iter().collect();

        let position = start + added;
        self.tail_selection = position..position;
        self.pending_tail_cursor = Some(position);
    }

    fn build(&self, items: &[Primer]) -> Result<Primer, String> {
        let name = self.name.trim();

        if name.is_empty() {
            return Err(missing_name_error().to_owned());
        }

        if self.index.is_some_and(|index| index >= items.len()) {
            return Err(tr!(
                "The primer you were editing no longer exists.",
                "El primer que estabas editando ya no existe."
            )
            .to_owned());
        }

        if items
            .iter()
            .enumerate()
            .any(|(index, primer)| Some(index) != self.index && primer.name == name)
        {
            return Err(tr!(
                "Another primer already has that name.",
                "Ya existe otro primer con ese nombre."
            )
            .to_owned());
        }

        let tail = normalize(&self.tail);
        let binding = normalize(&self.binding);

        if !valid_dna(&tail) {
            return Err(tr!(
                "The tail only accepts A, C, G and T. Resolve ambiguous bases before saving.",
                "La cola solo admite A, C, G y T. Concreta las bases ambiguas antes de guardar."
            )
            .to_owned());
        }

        if !valid_dna(&binding) {
            return Err(binding_bases_error().to_owned());
        }

        if binding.len() < 2 {
            return Err(tr!(
                "The binding region must have at least 2 bases.",
                "La región de unión debe tener al menos 2 bases."
            )
            .to_owned());
        }

        Ok(Primer {
            name: name.to_owned(),
            sequence: format!("{tail}{binding}"),
            tail_len: tail.len(),
            color: self.color,
        })
    }
}

fn name_label() -> &'static str {
    tr!("Name", "Nombre")
}

pub(crate) fn binding_label_text() -> &'static str {
    tr!("Binding region 5′→3′", "Región de unión 5′→3′")
}

fn add_primer_label() -> &'static str {
    tr!("Add primer", "Añadir primer")
}

fn custom_color_label() -> &'static str {
    tr!("Custom color", "Color personalizado")
}

fn cancel_label() -> &'static str {
    tr!("Cancel", "Cancelar")
}

fn missing_name_error() -> &'static str {
    tr!(
        "Enter a name for the primer.",
        "Escribe un nombre para el primer."
    )
}

fn binding_bases_error() -> &'static str {
    tr!(
        "The binding region only accepts A, C, G and T.",
        "La región de unión solo admite A, C, G y T."
    )
}

fn submitted(response: &egui::Response) -> bool {
    response.lost_focus()
        && response
            .ctx
            .input(|input| input.key_pressed(egui::Key::Enter))
}

fn normalize(sequence: &str) -> String {
    sequence
        .chars()
        .filter(|base| !base.is_whitespace())
        .map(|base| base.to_ascii_uppercase())
        .collect()
}

fn valid_dna(sequence: &str) -> bool {
    sequence
        .bytes()
        .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::accesskit::Role;
    use egui_kittest::Harness;
    use egui_kittest::kittest::{NodeT, Queryable};

    type State = (PrimerEditor, Option<EditorResult>);

    const SCREEN: egui::Vec2 = egui::vec2(600.0, 400.0);

    fn harness() -> Harness<'static, State> {
        let sequence = Sequence::new_empty(crate::model::SeqKind::Dna);
        let empty = Primer {
            name: String::new(),
            sequence: String::new(),
            tail_len: 0,
            color: None,
        };

        let mut harness = Harness::builder()
            .with_size(SCREEN)
            .with_context_setup(crate::ui::fonts::setup)
            .with_accessibility_check(false)
            .build_ui_state(
                move |ui, (editor, result): &mut State| {
                    if let Some(new) = editor.show(ui.ctx(), &[], &sequence, &TmParams::default()) {
                        *result = Some(new);
                    }
                },
                (PrimerEditor::new(empty, None, 0), None),
            );

        // El primer frame lleva el foco a la cola.
        harness.run();
        harness
    }

    fn type_into(harness: &mut Harness<'static, State>, field: &str, text: &str) {
        harness
            .get_by_role_and_label(Role::TextInput, field)
            .focus();
        harness.run();
        harness
            .get_by_role_and_label(Role::TextInput, field)
            .type_text(text);
        harness.run();
    }

    fn add_is_disabled(harness: &Harness<'static, State>) -> bool {
        harness
            .get_by_label(add_primer_label())
            .accesskit_node()
            .is_disabled()
    }

    #[test]
    fn invalid_binding_is_reported_and_enter_does_not_save() {
        let mut harness = harness();
        type_into(&mut harness, name_label(), "F1");
        type_into(&mut harness, binding_label_text(), "ACGX");

        harness.get_by_label(binding_bases_error());
        assert!(add_is_disabled(&harness));

        harness.key_press(egui::Key::Enter);
        harness.run();

        assert!(harness.state().1.is_none());
    }

    #[test]
    fn enter_in_binding_saves() {
        let mut harness = harness();
        type_into(&mut harness, name_label(), "F1");
        type_into(&mut harness, binding_label_text(), "ACGTACGT");

        harness.key_press(egui::Key::Enter);
        harness.run();

        assert!(matches!(
            &harness.state().1,
            Some(EditorResult::Save { index: None, primer }) if primer.sequence == "ACGTACGT"
        ));
    }

    #[test]
    fn escape_with_a_focused_field_cancels() {
        let mut harness = harness();
        harness
            .get_by_role_and_label(Role::TextInput, name_label())
            .focus();
        harness.run();

        harness.key_press(egui::Key::Escape);
        harness.run();

        assert!(matches!(harness.state().1, Some(EditorResult::Cancel)));
    }

    fn click_at(harness: &mut Harness<'static, State>, pos: egui::Pos2) {
        harness.hover_at(pos);
        harness.run();
        harness.drag_at(pos);
        harness.run();
        harness.drop_at(pos);
        harness.run();
    }

    #[test]
    fn backdrop_click_does_not_discard_the_editor() {
        let mut harness = harness();
        // El selector de color usa un emoji que Inter no tiene.
        harness
            .ctx
            .set_missing_glyph_policy(egui::MissingGlyphPolicy::Tofu);
        let backdrop = egui::pos2(3.0, 200.0);

        click_at(&mut harness, backdrop);
        assert!(harness.state().1.is_none());

        // El clic que cierra el selector de color tampoco.
        harness.get_by_label(custom_color_label()).click();
        harness.run();
        harness.get_by_role(Role::ColorWell).click();
        harness.run();
        assert!(egui::Popup::is_any_open(&harness.ctx));
        click_at(&mut harness, backdrop);
        assert!(!egui::Popup::is_any_open(&harness.ctx));
        assert!(harness.state().1.is_none());

        harness.get_by_label(cancel_label()).click();
        harness.run();
        assert!(matches!(harness.state().1, Some(EditorResult::Cancel)));
    }

    #[test]
    fn opens_without_an_error_message_and_with_the_button_disabled() {
        let harness = harness();

        assert!(add_is_disabled(&harness));
        assert!(harness.query_by_label(missing_name_error()).is_none());
    }

    #[test]
    fn modal_and_primary_button_fit_in_a_600x400_window() {
        let mut harness = harness();
        harness.run();

        let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, SCREEN);
        let modal = harness
            .ctx
            .memory(|memory| memory.area_rect(egui::Id::unique("primer_editor")))
            .expect("modal area");
        let button = harness.get_by_label(add_primer_label()).rect();

        assert!(screen.contains_rect(modal), "{modal:?}");
        assert!(screen.contains_rect(button), "{button:?}");
    }

    fn existing_primer() -> Primer {
        Primer {
            name: "P1_F".to_owned(),
            sequence: "GGGGACGTACGT".to_owned(),
            tail_len: 4,
            color: None,
        }
    }

    #[test]
    fn primer_dialogs_switch_to_spanish() {
        crate::i18n::set_lang(crate::i18n::Lang::Es);
        let harness = harness();
        harness.get_by_label("Añadir primer");
        harness.get_by_label("Color personalizado");
    }

    #[test]
    fn preserves_existing_tail_and_binding() {
        let original = existing_primer();
        let editor = PrimerEditor::new(original.clone(), Some(0), 0);
        let saved = editor.build(std::slice::from_ref(&original)).unwrap();
        assert_eq!(saved, original);
    }

    #[test]
    fn inserts_only_in_tail() {
        let mut editor = PrimerEditor::new(existing_primer(), Some(0), 0);

        editor.tail_selection = 4..4;
        editor.insert_tail("GAATTC");

        assert_eq!(editor.tail, "GGGGGAATTC");
        assert_eq!(editor.binding, "ACGTACGT");
    }

    #[test]
    fn replaces_selected_tail_bases() {
        let mut editor = PrimerEditor::new(existing_primer(), Some(0), 0);

        editor.tail_selection = 1..3;
        editor.insert_tail("AA");

        assert_eq!(editor.tail, "GAAG");
        assert_eq!(editor.binding, "ACGTACGT");
    }

    #[test]
    fn saves_without_tail() {
        let mut editor = PrimerEditor::new(existing_primer(), Some(0), 0);

        editor.tail.clear();

        let saved = editor.build(&[existing_primer()]).unwrap();

        assert_eq!(saved.sequence, "ACGTACGT");
        assert_eq!(saved.tail_len, 0);
    }

    #[test]
    fn rejects_duplicate_name() {
        let editor = PrimerEditor::new(existing_primer(), None, 0);
        assert!(editor.build(&[existing_primer()]).is_err());
    }

    #[test]
    fn preserves_existing_custom_color() {
        let mut original = existing_primer();
        original.color = Some([190, 100, 220]);

        let editor = PrimerEditor::new(original.clone(), Some(0), 0);
        let saved = editor.build(&[original.clone()]).unwrap();

        assert_eq!(saved, original);
    }

    #[test]
    fn saves_and_restores_custom_color() {
        let mut editor = PrimerEditor::new(existing_primer(), Some(0), 0);

        editor.color = Some([60, 200, 140]);

        let saved = editor.build(&[existing_primer()]).unwrap();

        assert_eq!(saved.color, Some([60, 200, 140]));

        editor.color = None;

        let saved = editor.build(&[existing_primer()]).unwrap();

        assert_eq!(saved.color, None);
    }
}
