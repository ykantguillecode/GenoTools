//! Editor modal de anotaciones tipo SnapGene.

use crate::ui::layout;
use crate::ui::overlay;
use crate::ui::theme::palette;
use crate::ui::window_frame::{self, WindowFrame};
use eframe::egui::{self, Align, Layout, RichText, TextEdit};

use crate::formats::genbank::{location_string, parse_location};
use crate::model::{Feature, Strand};

const COMMON_KINDS: &[&str] = &[
    "CDS",
    "gene",
    "mRNA",
    "tRNA",
    "rRNA",
    "ncRNA",
    "promoter",
    "terminator",
    "regulatory",
    "enhancer",
    "silencer",
    "rep_origin",
    "primer_bind",
    "protein_bind",
    "misc_feature",
    "misc_binding",
    "source",
    "5'UTR",
    "3'UTR",
];

/// Tipos habituales seguidos de los propios del usuario.
fn preset_kinds() -> Vec<String> {
    let mut kinds: Vec<String> = COMMON_KINDS.iter().map(|k| (*k).to_owned()).collect();
    for name in crate::ui::settings::custom_kind_names() {
        if !kinds.contains(&name) {
            kinds.push(name);
        }
    }
    kinds
}

const COMMON_QUALIFIERS: &[&str] = &[
    "label",
    "note",
    "gene",
    "product",
    "function",
    "db_xref",
    "citation",
    "evidence",
    "locus_tag",
    "old_locus_tag",
    "standard_name",
    "pseudo",
    "partial",
    "regulatory",
    "bound_moiety",
    "artificial_location",
];

const CDS_QUALIFIERS: &[&str] = &[
    "codon_start",
    "transl_table",
    "translation",
    "protein_id",
    "EC_number",
    "exception",
    "frameshift",
    "number_from",
    "ribosomal_slippage",
    "function",
];

const SOURCE_QUALIFIERS: &[&str] = &[
    "organism",
    "strain",
    "isolate",
    "chromosome",
    "plasmid",
    "country",
    "collection_date",
    "collected_by",
    "identified_by",
    "culture_collection",
    "specimen_voucher",
    "mol_type",
];

const RNA_QUALIFIERS: &[&str] = &["anticodon", "product"];

const REGULATORY_QUALIFIERS: &[&str] = &["regulatory", "bound_moiety"];

#[derive(Clone, Debug)]
pub(crate) struct FeatureEdit {
    pub index: Option<usize>,
    pub original: Feature,
    pub updated: Feature,
    pub create: bool,
}

pub(crate) struct FeatureEditor {
    index: Option<usize>,
    creating: bool,
    original: Feature,
    name: String,
    kind: String,
    strand: Strand,
    location: String,
    qualifiers: Vec<(String, String)>,
}

pub(crate) enum EditorOutcome {
    None,
    Cancel,
    Save(Box<FeatureEdit>),
}

impl FeatureEditor {
    pub(crate) fn new(index: Option<usize>, feature: &Feature) -> Self {
        Self {
            index,
            creating: false,
            original: feature.clone(),
            name: feature.name.clone(),
            kind: feature.kind.clone(),
            strand: feature.strand,
            location: location_string(&feature.ranges, feature.strand, None),
            qualifiers: feature.qualifiers.clone(),
        }
    }

    pub(crate) fn create(feature: &Feature) -> Self {
        Self {
            creating: true,
            ..Self::new(None, feature)
        }
    }

    pub(crate) fn show(&mut self, ctx: &egui::Context, sequence_len: usize) -> EditorOutcome {
        let mut open = true;
        let mut cancel = false;
        let mut save = false;
        let mut location_changed = false;

        let validation = self.build(sequence_len);
        let width = overlay::dialog_width(ctx, 600.0);
        let body_height = (overlay::window_body_height(ctx, 560.0) - 72.0).max(120.0);

        WindowFrame::show_window(
            ctx,
            egui::Id::unique("feature_editor"),
            if self.creating {
                tr!("New feature", "Nueva feature")
            } else {
                tr!("Edit feature", "Editar feature")
            },
            width,
            Some(overlay::dialog_height(ctx, 560.0)),
            true,
            &mut open,
            |ui| {
                let enter =
                    window_frame::is_front_window(ui) && window_frame::enter_is_free(ui.ctx());
                egui::ScrollArea::vertical()
                    .id_salt("feature_editor_scroll")
                    .max_height(body_height)
                    .auto_shrink([false, true])
                    .scroll_bar_visibility(egui::scroll_area::ScrollBarVisibility::AlwaysVisible)
                    .show(ui, |ui| {
                        ui.label(
                            RichText::new(tr!(
                                "Coordinates use the GenBank location format.",
                                "Las coordenadas usan el formato de localización GenBank."
                            ))
                            .weak(),
                        );
                        ui.separator();

                        egui::Grid::new("feature_editor_fields")
                            .num_columns(2)
                            .spacing([12.0, 6.0])
                            .show(ui, |ui| {
                                ui.label(tr!("Name", "Nombre"));
                                ui.add(
                                    TextEdit::singleline(&mut self.name)
                                        .desired_width(f32::INFINITY),
                                );
                                ui.end_row();

                                ui.label(tr!("Type", "Tipo"));
                                ui.horizontal(|ui| {
                                    ui.add(
                                        TextEdit::singleline(&mut self.kind).desired_width(160.0),
                                    );

                                    egui::ComboBox::from_id_salt("feature_kind_preset")
                                        .selected_text(tr!("Common…", "Comunes…"))
                                        .show_ui(ui, |ui| {
                                            for kind in preset_kinds() {
                                                if ui
                                                    .selectable_label(self.kind == kind, &kind)
                                                    .clicked()
                                                {
                                                    self.kind = kind;
                                                }
                                            }
                                        });
                                });
                                ui.end_row();

                                ui.label(tr!("Strand", "Hebra"));
                                let previous_strand = self.strand;
                                egui::ComboBox::from_id_salt("feature_strand")
                                    .selected_text(match self.strand {
                                        Strand::Forward => tr!("Forward (+)", "Directa (+)"),
                                        Strand::Reverse => tr!("Reverse (−)", "Inversa (−)"),
                                    })
                                    .show_ui(ui, |ui| {
                                        ui.selectable_value(
                                            &mut self.strand,
                                            Strand::Forward,
                                            tr!("Forward (+)", "Directa (+)"),
                                        );
                                        ui.selectable_value(
                                            &mut self.strand,
                                            Strand::Reverse,
                                            tr!("Reverse (−)", "Inversa (−)"),
                                        );
                                    });
                                if self.strand != previous_strand {
                                    self.location = with_strand(&self.location, self.strand);
                                }
                                ui.end_row();

                                ui.label(tr!("Location", "Localización"));
                                location_changed = ui
                                    .add(
                                        TextEdit::singleline(&mut self.location)
                                            .font(egui::TextStyle::Monospace)
                                            .desired_width(f32::INFINITY)
                                            .hint_text(
                                                "1..100, join(1..10,20..30), complement(...)",
                                            ),
                                    )
                                    .changed();
                                ui.end_row();
                            });

                        if location_changed && let Ok((_, strand)) = parse_location(&self.location)
                        {
                            self.strand = strand;
                        }

                        ui.label(tr!("Qualifiers", "Calificadores"));

                        let qualifier_width = (ui.available_width() - 40.0).max(160.0);
                        let key_width = (qualifier_width * 0.32).max(70.0);
                        let value_width = (qualifier_width * 0.58).max(90.0);
                        let mut remove = None;
                        egui::ScrollArea::vertical()
                            .id_salt("feature_qualifier_scroll")
                            .max_height(180.0)
                            .show(ui, |ui| {
                                egui::Grid::new("feature_qualifier_grid")
                                    .num_columns(3)
                                    .spacing([6.0, 4.0])
                                    .show(ui, |ui| {
                                        ui.label(RichText::new(tr!("Key", "Clave")).weak());
                                        ui.label(RichText::new(tr!("Value", "Valor")).weak());
                                        ui.label("");
                                        ui.end_row();

                                        for (index, (key, value)) in
                                            self.qualifiers.iter_mut().enumerate()
                                        {
                                            ui.add(
                                                TextEdit::singleline(key).desired_width(key_width),
                                            );
                                            ui.add(
                                                TextEdit::singleline(value)
                                                    .desired_width(value_width),
                                            );
                                            if ui
                                                .small_button("−")
                                                .on_hover_text(tr!(
                                                    "Remove qualifier",
                                                    "Quitar calificador"
                                                ))
                                                .clicked()
                                            {
                                                remove = Some(index);
                                            }
                                            ui.end_row();
                                        }
                                    });
                            });

                        if let Some(index) = remove
                            && index < self.qualifiers.len()
                        {
                            self.qualifiers.remove(index);
                        }

                        let mut add = None;
                        ui.horizontal(|ui| {
                            egui::ComboBox::from_id_salt("feature_add_qualifier")
                                .selected_text(tr!("Add qualifier…", "Añadir calificador…"))
                                .show_ui(ui, |ui| {
                                    for key in COMMON_QUALIFIERS {
                                        if ui.selectable_label(false, *key).clicked() {
                                            add = Some((*key).to_owned());
                                        }
                                    }
                                });

                            if ui
                                .button(tr!("Custom qualifier", "Calificador personalizado"))
                                .clicked()
                            {
                                add = Some(String::new());
                            }
                        });

                        if let Some(key) = add {
                            self.qualifiers.push((key, String::new()));
                        }
                    });

                ui.separator();

                match &validation {
                    Ok((_, warning)) => {
                        if let Some(warning) = warning {
                            let p = palette(ui);
                            ui.colored_label(p.warning, warning);
                        }
                    }
                    Err(error) => {
                        let p = palette(ui);
                        ui.colored_label(p.danger, error);
                    }
                }

                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    if layout::action_button(
                        ui,
                        tr!("Save", "Guardar"),
                        layout::ActionKind::Primary,
                        validation.is_ok(),
                    )
                    .clicked()
                        || (enter && validation.is_ok())
                    {
                        save = true;
                    }

                    if layout::action_button(
                        ui,
                        tr!("Cancel", "Cancelar"),
                        layout::ActionKind::Secondary,
                        true,
                    )
                    .clicked()
                    {
                        cancel = true;
                    }
                });
            },
        );

        if save {
            return match self.build(sequence_len) {
                Ok((updated, _)) => EditorOutcome::Save(Box::new(FeatureEdit {
                    index: self.index,
                    original: self.original.clone(),
                    updated,
                    create: self.creating,
                })),
                Err(_) => EditorOutcome::None,
            };
        }

        if cancel || !open {
            return EditorOutcome::Cancel;
        }

        EditorOutcome::None
    }

    fn build(&self, sequence_len: usize) -> Result<(Feature, Option<String>), String> {
        let name = self.name.trim();
        if name.is_empty() {
            return Err(
                tr!("The name cannot be empty", "El nombre no puede estar vacío").to_owned(),
            );
        }

        let kind = self.kind.trim();
        if kind.is_empty() {
            return Err(tr!("The type cannot be empty", "El tipo no puede estar vacío").to_owned());
        }
        if kind.chars().any(char::is_whitespace) {
            return Err(tr!(
                "The type cannot contain spaces",
                "El tipo no puede contener espacios"
            )
            .to_owned());
        }

        // Un tipo importado más largo que la columna GenBank se puede editar si no se toca el tipo.
        if (self.creating || kind != self.original.kind)
            && !crate::ui::settings::valid_kind_name(kind)
        {
            return Err(trf!(
                "The type cannot be longer than {} characters",
                "El tipo no puede tener más de {} caracteres",
                crate::ui::settings::MAX_KIND_LEN
            ));
        }

        let (ranges, strand) = parse_location(&self.location)?;
        if ranges.is_empty() {
            return Err(tr!(
                "The location has no intervals",
                "La localización no contiene ningún intervalo"
            )
            .to_owned());
        }
        if ranges.iter().any(|range| range.end > sequence_len) {
            return Err(trf!(
                "The location is outside the sequence (length {sequence_len})",
                "La localización sale de la secuencia (longitud {sequence_len})"
            ));
        }

        let mut qualifiers = Vec::with_capacity(self.qualifiers.len());
        for (key, value) in &self.qualifiers {
            let key = key.trim().trim_start_matches('/').trim();
            if key.is_empty() {
                return Err(tr!(
                    "There is a qualifier without a name",
                    "Hay un qualifier sin nombre"
                )
                .to_owned());
            }
            let value = if name != self.original.name && key.eq_ignore_ascii_case("label") {
                name.to_owned()
            } else {
                value.trim().to_owned()
            };
            qualifiers.push((key.to_owned(), value));
        }

        let mut warnings = Vec::new();
        if !preset_kinds().iter().any(|k| k == kind) {
            warnings.push(trf!(
                "Type “{kind}” is not a common GenBank type",
                "El tipo «{kind}» no es un tipo GenBank habitual"
            ));
        }

        let unknown: Vec<&str> = qualifiers
            .iter()
            .map(|(key, _)| key.as_str())
            .filter(|key| !qualifier_allowed(kind, key))
            .collect();
        if !unknown.is_empty() {
            warnings.push(trf!(
                "Unusual qualifiers for {kind}: {}",
                "Qualifiers no habituales para {kind}: {}",
                unknown.join(", ")
            ));
        }

        Ok((
            Feature {
                name: name.to_owned(),
                kind: kind.to_owned(),
                strand,
                ranges,
                qualifiers,
            },
            (!warnings.is_empty()).then(|| warnings.join(". ")),
        ))
    }
}

fn qualifier_allowed(kind: &str, key: &str) -> bool {
    if COMMON_QUALIFIERS.contains(&key) {
        return true;
    }

    match kind {
        "CDS" => CDS_QUALIFIERS.contains(&key),
        "source" => SOURCE_QUALIFIERS.contains(&key),
        "tRNA" | "rRNA" | "mRNA" | "ncRNA" => RNA_QUALIFIERS.contains(&key),
        "promoter" | "regulatory" | "enhancer" | "silencer" | "terminator" => {
            REGULATORY_QUALIFIERS.contains(&key)
        }
        _ => true,
    }
}

fn with_strand(location: &str, strand: Strand) -> String {
    let location = location.trim();

    if strand == Strand::Reverse {
        if strip_complement(location).is_some() {
            location.to_owned()
        } else {
            format!("complement({location})")
        }
    } else {
        strip_complement(location).unwrap_or(location).to_owned()
    }
}

fn strip_complement(location: &str) -> Option<&str> {
    let inner = location.strip_prefix("complement(")?;

    inner.strip_suffix(')')
}

#[cfg(test)]
mod tests {
    use super::*;

    fn feature() -> Feature {
        Feature {
            name: "lacZ".to_owned(),
            kind: "CDS".to_owned(),
            strand: Strand::Reverse,
            ranges: vec![10..20, 30..40],
            qualifiers: vec![("gene".to_owned(), "lacZ".to_owned())],
        }
    }

    #[test]
    fn a_type_longer_than_the_genbank_column_is_rejected() {
        let mut editor = FeatureEditor::new(Some(2), &feature());
        editor.kind = "x".repeat(crate::ui::settings::MAX_KIND_LEN + 1);
        assert!(editor.build(100).is_err());
        editor.kind = "x".repeat(crate::ui::settings::MAX_KIND_LEN);
        assert!(editor.build(100).is_ok());
    }

    #[test]
    fn an_imported_long_type_can_be_saved_unchanged() {
        let long = Feature {
            kind: "transcriptional_cis_regulatory_region".to_owned(),
            ..feature()
        };
        let mut editor = FeatureEditor::new(Some(2), &long);
        assert!(editor.build(100).is_ok());
        editor.kind = "y".repeat(crate::ui::settings::MAX_KIND_LEN + 1);
        assert!(editor.build(100).is_err());
    }

    #[test]
    fn editor_round_trips_location_and_qualifiers() {
        let editor = FeatureEditor::new(Some(2), &feature());
        let (updated, warning) = editor.build(100).unwrap();

        assert_eq!(updated.ranges, vec![10..20, 30..40]);
        assert_eq!(updated.strand, Strand::Reverse);
        assert_eq!(
            updated.qualifiers,
            vec![("gene".to_owned(), "lacZ".to_owned())]
        );
        assert!(warning.is_none());
    }

    #[test]
    fn create_editor_round_trips_wrapping_join() {
        let mut wrapping = feature();
        wrapping.strand = Strand::Forward;
        wrapping.ranges = vec![9..10, 1..2];
        let editor = FeatureEditor::create(&wrapping);
        assert!(editor.creating);
        assert_eq!(editor.location, "join(10..10,2..2)");
        let (updated, _) = editor.build(10).unwrap();
        assert_eq!(updated.ranges, vec![9..10, 1..2]);
        assert_eq!(
            parse_location(&editor.location).unwrap().0,
            vec![9..10, 1..2]
        );
    }

    #[test]
    fn editor_rejects_out_of_bounds_and_accepts_insertions() {
        let mut editor = FeatureEditor::new(None, &feature());
        editor.location = "1..101".to_owned();
        assert!(editor.build(100).is_err());

        editor.location = "50^51".to_owned();
        let (updated, _) = editor.build(100).unwrap();
        assert_eq!(updated.ranges, crate::model::single_range(50..50));
    }

    #[test]
    fn editor_errors_follow_language() {
        let mut editor = FeatureEditor::new(None, &feature());
        editor.name.clear();
        assert_eq!(editor.build(100).unwrap_err(), "The name cannot be empty");

        crate::i18n::set_lang(crate::i18n::Lang::Es);
        assert_eq!(
            editor.build(100).unwrap_err(),
            "El nombre no puede estar vacío"
        );
    }

    #[test]
    fn strand_toggle_updates_complement() {
        let wrapped = with_strand("join(1..5,10..15)", Strand::Reverse);
        assert_eq!(wrapped, "complement(join(1..5,10..15))");
        assert_eq!(with_strand(&wrapped, Strand::Forward), "join(1..5,10..15)");
    }

    #[test]
    fn renaming_updates_existing_label_qualifier() {
        let mut source = feature();
        source.qualifiers = vec![("label".to_owned(), "lacZ".to_owned())];
        let mut editor = FeatureEditor::new(None, &source);
        editor.name = "beta-gal".to_owned();

        let (updated, _) = editor.build(100).unwrap();

        assert_eq!(
            updated.qualifier("label"),
            Some("beta-gal"),
            "el label debe seguir al nombre editado"
        );
    }

    #[test]
    fn feature_editor_offers_custom_kinds() {
        crate::ui::settings::set_current(crate::ui::settings::Settings {
            feature_kinds: vec![crate::ui::settings::FeatureKind {
                name: "my_part".into(),
                color: [1, 2, 3],
            }],
            ..Default::default()
        });
        assert!(preset_kinds().contains(&"my_part".to_owned()));
        assert_eq!(preset_kinds()[0], "CDS");
        let mut editor = FeatureEditor::new(None, &feature());
        editor.kind = "my_part".to_owned();
        assert!(editor.build(100).unwrap().1.is_none());
        editor.kind = "other_part".to_owned();
        assert!(editor.build(100).unwrap().1.is_some());
    }
}
