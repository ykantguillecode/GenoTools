use super::*;
use crate::i18n::Lang;
use crate::ui::commands::Command;
use crate::ui::doc_tabs::DocTab;
use crate::ui::seqview::StoredDocumentExt;
use crate::ui::settings::{self, ThemeChoice};
use crate::ui::settings_window::Section;
use crate::ui::titlebar::{self, Menu};

use crate::analysis::alignment::{AlignmentConfig, align_pairwise};
use crate::analysis::msa::{MsaInput, progressive};
use crate::analysis::sequencing::{
    CycleMetrics, FileSummary, Histogram, SequencingReport, SequencingTotals,
};
use crate::model::Span;
use crate::model::primer::Primer;
use crate::model::{DocumentData, SeqKind, Strand, Topology, single_range};
use crate::ui::commands;
use crate::ui::msa_results_page::MsaResultsState;
use crate::ui::sequencing_dialog::SequencingFilePair;
use crate::ui::sequencing_results_page::SequencingResultsState;
use crate::ui::{fonts, theme};
use eframe::egui;
use egui_kittest::Harness;
use egui_kittest::kittest::{NodeT, Queryable};
use std::path::PathBuf;

const WINDOW_SIZE: egui::Vec2 = egui::vec2(900.0, 600.0);

fn snapshot_harness(app: Salas, mode: egui::Theme) -> Harness<'static, Salas> {
    snapshot_harness_with(app, mode, WINDOW_SIZE, 1.0)
}

fn snapshot_harness_with(
    app: Salas,
    mode: egui::Theme,
    size: egui::Vec2,
    pixels_per_point: f32,
) -> Harness<'static, Salas> {
    snapshot_harness_zoomed(app, mode, size, pixels_per_point, 1.0)
}

fn snapshot_harness_zoomed(
    app: Salas,
    mode: egui::Theme,
    size: egui::Vec2,
    pixels_per_point: f32,
    zoom_factor: f32,
) -> Harness<'static, Salas> {
    Harness::builder()
        .with_size(size)
        .with_pixels_per_point(pixels_per_point)
        .with_theme(mode)
        .with_os(egui::os::OperatingSystem::Nix)
        .with_accessibility_check(false)
        .with_max_steps(64)
        .with_context_setup(move |ctx| {
            fonts::setup(ctx);
            theme::setup_text_styles(ctx);
            ctx.set_zoom_factor(zoom_factor);
            ctx.set_visuals_of(
                egui::Theme::Dark,
                theme::visuals_for_theme(theme::Theme::Dark),
            );
            ctx.set_visuals_of(
                egui::Theme::Light,
                theme::visuals_for_theme(theme::Theme::Light),
            );
            egui_extras::install_image_loaders(ctx);
        })
        .wgpu()
        .build_eframe(move |_cc| app)
}

fn demo_document(tab: DocTab) -> Document {
    let mut sequence = Sequence::new_empty(SeqKind::Dna);
    sequence.name = "GFP demo".to_owned();
    sequence.description = "Secuencia de demostración para snapshots".to_owned();
    sequence.topology = Topology::Circular;
    sequence.residues = concat!(
        "ATGGCTAGCAAAGGAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGGTGATGTTAATGGGCAC",
        "AAATTTTCTGTCAGTGGAGAGGGTGAAGGTGATGCAACATACGGAAAACTTACCCTTAAATTTATTTGCACTACTGGA",
        "AAACTACCTGTTCCATGGCCAACACTTGTCACTACTTTCGGTTATGGTGTTCAATGCTTTGCGAGATACCCAGATCAT",
        "ATGAAACAGCATGACTTTTTCAAGAGTGCCATGCCCGAAGGTTATGTACAGGAAAGAACTATATTTTTCAAAGATGAC",
        "GGGAACTACAAGACACGTGCTGAAGTCAAGTTTGAAGGTGATACCCTTGTTAATAGAATCGAGTTAAAAGGTATTGAT",
        "TTTAAAGAAGATGGAAACATTCTTGGACACAAATTGGAATACAACTATAACTCACACAATGTATACATCATGGCAGAC",
        "AAACAAAAGAATGGAATCAAAGTTAACTTCAAAATTAGACACAACATTGAAGATGGAAGCGTTCAACTAGCAGACCAT",
        "TATCAACAAAATACTCCAATTGGCGATGGCCCTGTCCTTTTACCAGACAACCATTACCTGTCCACACAATCTGCCCTT",
        "TCGAAAGATCCCAACGAAAAGAGAGACCACATGGTCCTTCTTGAGTTTGTAACAGCTGCTGGGATTACACATGGCATG",
        "GATGAACTATACAAATAA"
    )
    .to_owned();
    sequence.features = vec![
        Feature {
            name: "GFP".to_owned(),
            kind: "CDS".to_owned(),
            strand: Strand::Forward,
            ranges: single_range(0..720),
            qualifiers: vec![
                ("gene".to_owned(), "GFP".to_owned()),
                ("product".to_owned(), "Green fluorescent protein".to_owned()),
            ],
        },
        Feature {
            name: "ori".to_owned(),
            kind: "rep_origin".to_owned(),
            strand: Strand::Forward,
            ranges: single_range(40..140),
            qualifiers: Vec::new(),
        },
    ];

    let mut document = Document::from_data(DocumentData::new(sequence));
    document.view.tab = tab;
    // Evita que el autoguardado programado compita con el frame del snapshot.
    document.mark_saved();
    document
}

fn app_with_document(tab: DocTab) -> Salas {
    let mut app = Salas::for_tests();
    app.tabs = vec![Tab::sequence(demo_document(tab))];
    app.active = 0;
    app
}

#[test]
fn demo_document_round_trips_through_session_format() {
    let document = demo_document(DocTab::Map);
    let stored = crate::session::StoredDocument::from_document(&document);

    let restored = stored
        .to_document()
        .expect("el documento de demostración debe ser una sesión válida");

    assert_eq!(
        restored.data.sequence.residues,
        document.data.sequence.residues
    );
}

#[test]
fn home_snapshot_light() {
    let mut harness = snapshot_harness(Salas::for_tests(), egui::Theme::Light);
    harness.run();
    harness.snapshot("home_empty_light");
}

#[test]
fn new_sequence_snapshot_dark() {
    let mut app = Salas::for_tests();
    app.tabs = vec![Tab::NewSequence];
    let mut harness = snapshot_harness(app, egui::Theme::Dark);
    harness.run();
    harness.snapshot("new_sequence_dark");
}

#[test]
fn sequence_map_snapshot_dark() {
    let mut harness = snapshot_harness(app_with_document(DocTab::Map), egui::Theme::Dark);
    harness.run();
    harness.snapshot("sequence_map_dark");
}

#[test]
fn sequence_text_snapshot_light() {
    let mut harness = snapshot_harness(app_with_document(DocTab::Sequence), egui::Theme::Light);
    harness.run();
    harness.snapshot("sequence_text_light");
}

#[test]
fn alignment_dialog_snapshot_light() {
    let mut app = app_with_document(DocTab::Map);
    let mut second = demo_document(DocTab::Map);
    second.data.sequence.name = "GFP variante".to_owned();
    app.tabs.push(Tab::sequence(second));
    app.alignment_dialog.open();

    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();
    harness.snapshot("alignment_dialog_light");
}

#[test]
fn home_compact_snapshot_light() {
    let mut harness = snapshot_harness_with(
        Salas::for_tests(),
        egui::Theme::Light,
        egui::vec2(600.0, 400.0),
        1.0,
    );
    harness.run();
    harness.snapshot("home_compact_light_600x400");
}

#[test]
fn home_theme_size_scale_matrix() {
    let cases = [
        (
            egui::Theme::Light,
            WINDOW_SIZE,
            1.5,
            "home_light_900x600_150pct",
        ),
        (
            egui::Theme::Light,
            egui::vec2(600.0, 400.0),
            1.5,
            "home_light_600x400_150pct",
        ),
        (egui::Theme::Dark, WINDOW_SIZE, 1.0, "home_dark_900x600"),
        (
            egui::Theme::Dark,
            egui::vec2(600.0, 400.0),
            1.0,
            "home_dark_600x400",
        ),
        (
            egui::Theme::Dark,
            egui::vec2(600.0, 400.0),
            1.5,
            "home_dark_600x400_150pct",
        ),
    ];

    let mut snapshot_results = egui_kittest::SnapshotResults::new();

    for (theme, size, pixels_per_point, name) in cases {
        let mut harness = snapshot_harness_with(Salas::for_tests(), theme, size, pixels_per_point);
        harness.run();
        harness.snapshot(name);
        snapshot_results.extend_harness(&mut harness);
    }

    drop(snapshot_results);
}

#[test]
fn home_folder_compact_snapshot_light() {
    let mut app = Salas::for_tests();
    app.project_folder = Some(PathBuf::from("/tmp/genoma"));
    app.project_files = vec![
        (PathBuf::from("/tmp/genoma/plasmido.gb"), false),
        (PathBuf::from("/tmp/genoma/lecturas.fa"), false),
        (PathBuf::from("/tmp/genoma/sesion.grsx"), false),
    ];

    let mut harness = snapshot_harness_with(app, egui::Theme::Light, egui::vec2(600.0, 400.0), 1.0);
    harness.run();
    harness.snapshot("home_folder_compact_light_600x400");
}

#[test]
fn home_hidpi_snapshot_dark() {
    let mut harness =
        snapshot_harness_with(Salas::for_tests(), egui::Theme::Dark, WINDOW_SIZE, 1.5);
    harness.run();
    harness.snapshot("home_hidpi_dark_900x600_150pct");
}

#[test]
fn sequence_map_compact_snapshot_dark() {
    let mut harness = snapshot_harness_with(
        app_with_document(DocTab::Map),
        egui::Theme::Dark,
        egui::vec2(600.0, 400.0),
        1.0,
    );
    harness.run();
    harness.snapshot("sequence_map_compact_dark_600x400");
}

#[test]
fn alignment_dialog_compact_snapshot_light() {
    let mut app = app_with_document(DocTab::Map);
    app.alignment_dialog.open();

    let mut harness = snapshot_harness_with(app, egui::Theme::Light, egui::vec2(600.0, 400.0), 1.0);
    harness.run();
    harness.snapshot("alignment_dialog_compact_light_600x400");
}

fn snapshot_compact(app: Salas, mode: egui::Theme, name: &str) {
    let mut harness = snapshot_harness_with(app, mode, egui::vec2(600.0, 400.0), 1.0);
    harness.run();
    harness.snapshot(name);
}

fn app_with_library_open() -> Salas {
    let mut app = app_with_document(DocTab::Map);

    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document.view.feature_ui.common.browser_open = true;
    }

    app
}

fn app_with_feature_editor() -> Salas {
    let mut app = app_with_document(DocTab::Map);

    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        let feature = document.data.sequence.features[0].clone();
        document.view.feature_ui.start_editor(0, &feature);
    }

    app
}

fn app_with_pcr_open() -> Salas {
    let mut app = app_with_document(DocTab::Map);

    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document.data.primers = vec![
            Primer {
                name: "GFP-F".to_owned(),
                sequence: "ATGGCTAGCAAAGGAGAAGA".to_owned(),
                tail_len: 0,
                color: None,
            },
            Primer {
                name: "GFP-R".to_owned(),
                sequence: "TTATTTGTATAGTTCATCC".to_owned(),
                tail_len: 0,
                color: None,
            },
        ];
        document.view.pcr_page_open = true;
    }

    app
}

#[test]
fn home_zoom150_snapshot_light() {
    let mut harness = snapshot_harness_zoomed(
        Salas::for_tests(),
        egui::Theme::Light,
        egui::vec2(400.0, 266.6667),
        1.0,
        1.5,
    );
    harness.run();
    harness.snapshot("home_zoom150_light_600x400");
}

#[test]
fn home_zoom150_menu_snapshot_light() {
    let mut harness = snapshot_harness_zoomed(
        Salas::for_tests(),
        egui::Theme::Light,
        egui::vec2(400.0, 266.6667),
        1.0,
        1.5,
    );
    harness.run();
    harness.get_by_label(titlebar::compact_menu_label()).click();
    harness.run();
    harness.run();

    for label in titlebar::MENUS.map(titlebar::menu_title) {
        assert!(
            harness.query_by_label(label).is_some(),
            "el menú compacto debe contener {label}"
        );
    }

    harness.snapshot("home_zoom150_menu_light_600x400");
}

#[test]
fn common_features_compact_snapshot_light() {
    snapshot_compact(
        app_with_library_open(),
        egui::Theme::Light,
        "common_features_compact_light_600x400",
    );
}

#[test]
fn common_features_compact_snapshot_dark() {
    snapshot_compact(
        app_with_library_open(),
        egui::Theme::Dark,
        "common_features_compact_dark_600x400",
    );
}

#[test]
fn feature_editor_compact_snapshot_light() {
    snapshot_compact(
        app_with_feature_editor(),
        egui::Theme::Light,
        "feature_editor_compact_light_600x400",
    );
}

#[test]
fn feature_editor_compact_snapshot_dark() {
    snapshot_compact(
        app_with_feature_editor(),
        egui::Theme::Dark,
        "feature_editor_compact_dark_600x400",
    );
}

#[test]
fn pcr_compact_snapshot_light() {
    snapshot_compact(
        app_with_pcr_open(),
        egui::Theme::Light,
        "pcr_compact_light_600x400",
    );
}

#[test]
fn pcr_compact_snapshot_dark() {
    snapshot_compact(
        app_with_pcr_open(),
        egui::Theme::Dark,
        "pcr_compact_dark_600x400",
    );
}

#[test]
fn display_panel_compact_snapshot_light() {
    let mut app = app_with_document(DocTab::Sequence);
    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document.view.display_open = true;
    }

    snapshot_compact(
        app,
        egui::Theme::Light,
        "display_panel_compact_light_600x400",
    );
}

#[test]
fn search_compact_snapshot_light() {
    let mut app = app_with_document(DocTab::Sequence);
    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document.search.open = true;
        document.search.focus = false;
        document.search.query = "GFP".to_owned();
        document.search.dirty = true;
    }

    snapshot_compact(app, egui::Theme::Light, "search_compact_light_600x400");
}

#[test]
fn export_warning_compact_snapshot_light() {
    let mut app = app_with_document(DocTab::Sequence);
    app.pending_export = Some((0, PathBuf::from("/tmp/export.gb"), "aviso".to_owned()));

    snapshot_compact(
        app,
        egui::Theme::Light,
        "export_warning_compact_light_600x400",
    );
}

#[test]
fn feature_menu_compact_snapshot_light() {
    let mut app = app_with_document(DocTab::Map);
    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        let feature = document.data.sequence.features[0].clone();
        document
            .view
            .feature_ui
            .open_menu(&feature, egui::pos2(260.0, 140.0));
    }

    snapshot_compact(
        app,
        egui::Theme::Light,
        "feature_menu_compact_light_600x400",
    );
}

fn app_with_protein_properties() -> Salas {
    let mut app = app_with_document(DocTab::Map);
    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document.data.sequence.features[0]
            .qualifiers
            .push(("translation".to_owned(), "MASWYCCK".to_owned()));
        let feature = document.data.sequence.features[0].clone();
        document.view.feature_ui.open_properties(&feature);
    }
    app
}

#[test]
fn feature_properties_protein_snapshot_light() {
    snapshot_compact(
        app_with_protein_properties(),
        egui::Theme::Light,
        "feature_properties_protein_light_600x400",
    );
}

#[test]
fn feature_properties_protein_snapshot_dark() {
    snapshot_compact(
        app_with_protein_properties(),
        egui::Theme::Dark,
        "feature_properties_protein_dark_600x400",
    );
}

#[test]
fn common_features_zoom150_snapshot_light() {
    let mut harness = snapshot_harness_zoomed(
        app_with_library_open(),
        egui::Theme::Light,
        egui::vec2(400.0, 266.6667),
        1.0,
        1.5,
    );
    harness.run();
    harness.snapshot("common_features_zoom150_light_600x400");
}

#[test]
fn feature_editor_zoom150_snapshot_light() {
    let mut harness = snapshot_harness_zoomed(
        app_with_feature_editor(),
        egui::Theme::Light,
        egui::vec2(400.0, 266.6667),
        1.0,
        1.5,
    );
    harness.run();
    harness.snapshot("feature_editor_zoom150_light_600x400");
}

#[test]
fn pcr_zoom150_snapshot_light() {
    let mut harness = snapshot_harness_zoomed(
        app_with_pcr_open(),
        egui::Theme::Light,
        egui::vec2(400.0, 266.6667),
        1.0,
        1.5,
    );
    harness.run();
    harness.snapshot("pcr_zoom150_light_600x400");
}

#[test]
fn display_panel_closes_with_escape() {
    let mut app = app_with_document(DocTab::Map);
    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document.view.display_open = true;
    }

    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();
    assert!(matches!(
        harness.state().tabs.first(),
        Some(Tab::Sequence(document)) if document.view.display_open
    ));

    harness.key_press(egui::Key::Escape);
    harness.run();
    assert!(matches!(
        harness.state().tabs.first(),
        Some(Tab::Sequence(document)) if !document.view.display_open
    ));
}

#[test]
fn menus_are_grouped_by_task_without_duplicate_actions() {
    let mut harness = snapshot_harness(app_with_document(DocTab::Map), egui::Theme::Light);
    harness.run();

    assert!(harness.query_by_label("Document").is_none());
    assert!(harness.query_by_label("Analysis").is_none());
    for menu in [Menu::Features, Menu::Actions, Menu::Tools] {
        // "Features" también puede ser otro control: basta con que exista.
        let title = titlebar::menu_title(menu);
        assert!(harness.get_all_by_label(title).count() >= 1, "{title}");
    }

    harness
        .get_by_label(titlebar::menu_title(Menu::File))
        .click();
    harness.run();
    harness.run();

    assert!(
        harness
            .get_all_by_label_contains(Command::NewSequence.label())
            .count()
            >= 1
    );
    assert!(
        harness
            .get_all_by_label_contains(Command::SaveSession.label())
            .count()
            >= 1
    );
    assert!(harness.query_by_label("Save").is_none());
    assert!(
        harness
            .get_all_by_label_contains(Command::SaveSessionAs.label())
            .count()
            >= 1
    );
}

#[test]
fn home_toolbar_and_new_sequence_cards_activate_with_keyboard() {
    let mut harness = snapshot_harness(Salas::for_tests(), egui::Theme::Light);
    harness.run();

    // La barra superior va antes que el "+" de las pestañas, con el mismo nombre.
    harness
        .get_all_by_role_and_label(egui::accesskit::Role::Button, Command::NewSequence.label())
        .next()
        .expect("la barra superior tiene Nueva secuencia")
        .focus();
    harness.run();
    harness.key_press(egui::Key::Enter);
    harness.run();

    assert!(
        matches!(harness.state().tabs.last(), Some(Tab::NewSequence)),
        "Enter debe activar el botón Nueva"
    );

    harness
        .get_by_role_and_label(
            egui::accesskit::Role::Button,
            crate::ui::newseq::dna_card_label(),
        )
        .focus();
    harness.run();
    harness.key_press(egui::Key::Enter);
    harness.run();

    assert!(
        matches!(harness.state().tabs.last(), Some(Tab::Sequence(_))),
        "Enter debe activar la tarjeta de ADN"
    );
}

#[test]
fn project_file_row_activates_with_keyboard() {
    let mut app = Salas::for_tests();
    app.project_folder = Some(PathBuf::from("/tmp/salas-keyboard-project"));
    app.project_files = vec![(
        PathBuf::from("/tmp/salas-keyboard-project/missing.fa"),
        false,
    )];

    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();

    harness.get_by_label("missing.fa").focus();
    harness.run();
    harness.key_press(egui::Key::Enter);
    harness.run();

    assert!(
        harness.state().error.is_some(),
        "Enter debe abrir el archivo y reportar el error de lectura"
    );
}

#[test]
fn gff3_export_warning_is_visible() {
    let mut app = app_with_document(DocTab::Sequence);
    let path = PathBuf::from("/tmp/x.gff3");
    let warning = Salas::export_warning(app.tabs.first(), &path).unwrap();
    app.pending_export = Some((0, path, warning));

    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();

    harness.get_by_label_contains("GFF3");
}

#[test]
fn export_warning_closes_with_escape() {
    let mut app = app_with_document(DocTab::Sequence);
    app.pending_export = Some((0, PathBuf::from("/tmp/export.gb"), "aviso".to_owned()));

    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();
    assert!(harness.state().pending_export.is_some());

    harness.key_press(egui::Key::Escape);
    harness.run();

    assert!(harness.state().pending_export.is_none());
}

#[test]
fn modal_keeps_the_keyboard_away_from_the_document_behind() {
    let mut app = app_with_document(DocTab::Sequence);
    if let Some(Tab::Sequence(document)) = app.tabs.first_mut() {
        document.apply_edit(crate::ui::edit_input::EditCmd::Replace {
            start: 0,
            end: 0,
            text: "GG".to_owned(),
        });
        document.view.caret = Some(5);
        let primer = Primer {
            name: String::new(),
            sequence: String::new(),
            tail_len: 0,
            color: None,
        };
        document.view.primers.begin_new(primer, 0);
    }
    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();

    fn state(harness: &Harness<'static, Salas>) -> (String, Option<usize>, usize) {
        let Some(Tab::Sequence(document)) = harness.state().tabs.first() else {
            panic!("la pestaña de secuencia debe seguir abierta");
        };
        let residues = document.data.sequence.residues.clone();
        (residues, document.view.caret, harness.state().tabs.len())
    }
    let before = state(&harness);

    harness.ctx.memory_mut(|memory| {
        if let Some(id) = memory.focused() {
            memory.surrender_focus(id);
        }
    });
    harness.run();
    assert!(harness.ctx.memory(|memory| memory.focused()).is_none());

    harness.key_press(egui::Key::Backspace);
    harness.run();
    harness.event(egui::Event::Text("A".to_owned()));
    harness.run();
    harness.key_press_modifiers(egui::Modifiers::COMMAND, egui::Key::Z);
    harness.run();
    harness.key_press_modifiers(egui::Modifiers::COMMAND, egui::Key::N);
    harness.run();
    assert_eq!(state(&harness), before);

    // Escape cierra el modal sin llegar al editor (que borraría el cursor).
    harness.key_press(egui::Key::Escape);
    harness.run();
    assert!(
        harness
            .query_by_label(crate::ui::primer_editor::binding_label_text())
            .is_none()
    );
    assert_eq!(state(&harness), before);

    harness.key_press(egui::Key::Backspace);
    harness.run();
    assert_eq!(state(&harness).0.len(), before.0.len() - 1);

    // El diálogo que abre un atajo bloquea ya el frame siguiente.
    let before = state(&harness);
    // Un evento por frame: Backspace llega justo detrás del atajo.
    harness.event(egui::Event::Key {
        key: egui::Key::Q,
        physical_key: None,
        pressed: true,
        repeat: false,
        modifiers: egui::Modifiers::COMMAND,
    });
    harness.key_down(egui::Key::Backspace);
    harness.run();
    assert!(harness.state().quit_pending);
    assert_eq!(state(&harness), before);
}

#[test]
fn keyboard_new_and_close_tab_shortcuts() {
    let mut harness = snapshot_harness(Salas::for_tests(), egui::Theme::Light);
    harness.run();

    harness.key_press_modifiers(egui::Modifiers::COMMAND, egui::Key::N);
    harness.run();
    assert!(matches!(
        harness.state().tabs.last(),
        Some(Tab::NewSequence)
    ));

    harness.key_press_modifiers(egui::Modifiers::COMMAND, egui::Key::W);
    harness.run();
    assert_eq!(harness.state().tabs.len(), 1);
}

#[test]
fn keyboard_selects_all_and_opens_then_closes_search() {
    let mut harness = snapshot_harness(app_with_document(DocTab::Sequence), egui::Theme::Light);
    harness.run();

    harness.key_press_modifiers(egui::Modifiers::COMMAND, egui::Key::A);
    harness.run();

    {
        let Some(Tab::Sequence(document)) = harness.state().tabs.first() else {
            panic!("la pestaña de secuencia debe seguir abierta");
        };
        assert_eq!(
            document.view.selection(document.data.sequence.len()),
            Some(Span {
                start: 0,
                len: document.data.sequence.len()
            })
        );
    }

    harness.key_press_modifiers(egui::Modifiers::COMMAND, egui::Key::F);
    harness.run();
    {
        let Some(Tab::Sequence(document)) = harness.state().tabs.first() else {
            panic!("la pestaña de secuencia debe seguir abierta");
        };
        assert!(document.search.open, "Ctrl+F debe abrir la búsqueda");
    }

    harness.key_press(egui::Key::Escape);
    harness.run();
    {
        let Some(Tab::Sequence(document)) = harness.state().tabs.first() else {
            panic!("la pestaña de secuencia debe seguir abierta");
        };
        assert!(!document.search.open, "Escape debe cerrar la búsqueda");
    }
}

#[test]
fn startup_window_uses_ninety_percent_of_monitor() {
    let size = super::layout::startup_window_size(egui::vec2(1920.0, 1080.0));

    assert_eq!(size, egui::vec2(1728.0, 972.0));
    assert!(size.x < 1920.0 && size.y < 1080.0);
}

#[test]
fn project_panel_is_visible_without_folder() {
    let mut harness = snapshot_harness(Salas::for_tests(), egui::Theme::Light);
    harness.run();

    assert!(harness.state().project_panel_open);
    assert!(
        harness
            .query_by_label(crate::ui::home::no_folder_label())
            .is_some(),
        "el panel lateral debe seguir visible aunque no haya carpeta"
    );
    assert_eq!(
        harness
            .get_all_by_label_contains(Command::OpenFolder.label())
            .count(),
        2,
        "Home y el panel vacío ofrecen Abrir carpeta"
    );
}

#[test]
fn home_follows_language() {
    crate::i18n::set_lang(crate::i18n::Lang::Es);
    let mut harness = snapshot_harness(Salas::for_tests(), egui::Theme::Light);
    harness.run();

    assert_eq!(crate::ui::home::no_folder_label(), "Sin carpeta abierta");
    assert!(
        harness
            .query_by_label(crate::ui::home::no_folder_label())
            .is_some()
    );
}

#[test]
fn home_without_project_shows_logo_title_and_version() {
    let mut harness = snapshot_harness(Salas::for_tests(), egui::Theme::Light);
    harness.run();

    assert!(
        harness
            .query_by_label(tr!("Salas logo", "Logotipo de Salas"))
            .is_some()
    );
    assert!(harness.query_by_label("Salas").is_some());
    let version = env!("CARGO_PKG_VERSION");
    let label = trf!("Version {version}", "Versión {version}");
    assert!(harness.query_by_label(&label).is_some());
}

#[test]
fn project_panel_can_be_dragged_narrower_and_stays_there() {
    const LONG: &str = "un_nombre_extraordinariamente_largo_sin_espacios_para_comprobar_el_ancho";
    for (folder, collection) in [(false, false), (true, false), (false, true), (true, true)] {
        let mut app = app_with_document(DocTab::Map);
        if folder {
            app.project_folder = Some(PathBuf::from("/tmp").join(LONG));
            app.project_files = vec![(PathBuf::from("/tmp").join(LONG).join(LONG), true)];
        }
        if collection {
            let Some(Tab::Sequence(document)) = app.tabs.first_mut() else {
                panic!("se esperaba un documento");
            };
            document.view.collections = vec![LONG.to_owned()];
        }
        let mut harness = snapshot_harness(app, egui::Theme::Light);
        harness.run();

        // Borde derecho del panel: el asa de redimensionado más a la izquierda.
        let width = |harness: &Harness<'static, Salas>| {
            harness
                .get_all_by_label("Resize panel")
                .map(|handle| handle.rect().center().x)
                .fold(f32::INFINITY, f32::min)
        };
        // Estrechar, ensanchar y sin arrastre: el ancho es el que se eligió.
        assert!((width(&harness) - 207.0).abs() < 4.0, "{}", width(&harness));
        for target in [170.0, 330.0, 170.0] {
            let start = egui::pos2(width(&harness), 400.0);
            harness.drag_at(start);
            harness.run_steps(2);
            harness.hover_at(egui::pos2(target, 400.0));
            harness.run_steps(2);
            harness.drop_at(egui::pos2(target, 400.0));
            harness.run_steps(5);

            assert!(
                (width(&harness) - target).abs() < 4.0,
                "carpeta={folder} colecciones={collection}: {} en vez de {target}",
                width(&harness)
            );
        }
    }
}

#[test]
fn project_panel_auto_collapses_below_760_points() {
    let mut app = Salas::for_tests();
    app.project_folder = Some(PathBuf::from("/tmp/genoma"));
    app.project_files = vec![(PathBuf::from("/tmp/genoma/plasmido.gb"), false)];

    let mut harness = snapshot_harness_with(app, egui::Theme::Light, egui::vec2(600.0, 400.0), 1.0);
    harness.run();

    assert!(
        !harness.state().project_panel_open,
        "el panel debe auto-colapsarse por debajo de 760 pt"
    );
    assert!(
        harness.query_by_label("plasmido.gb").is_none(),
        "el panel colapsado no debe pintar sus filas"
    );
}

#[test]
fn project_panel_can_reopen_manually_on_compact_window() {
    let mut app = Salas::for_tests();
    app.project_folder = Some(PathBuf::from("/tmp/genoma"));
    app.project_files = vec![(PathBuf::from("/tmp/genoma/plasmido.gb"), false)];
    app.project_panel_open = true;
    app.project_panel_manual_override = true;

    let mut harness = snapshot_harness_with(app, egui::Theme::Light, egui::vec2(600.0, 400.0), 1.0);
    harness.run();

    assert!(
        harness.state().project_panel_open,
        "la elección manual debe prevalecer sobre el auto-colapso"
    );
    assert!(
        harness.query_by_label("plasmido.gb").is_some(),
        "el panel reabierto debe mostrar sus archivos"
    );
}

#[test]
fn window_title_tracks_active_document() {
    let mut harness = snapshot_harness(app_with_document(DocTab::Map), egui::Theme::Light);
    harness.run();

    assert_eq!(harness.state().window_title, "GFP demo — Salas");
}

#[test]
fn project_home_is_a_dashboard_without_duplicate_open_folder_action() {
    let mut app = Salas::for_tests();
    app.project_folder = Some(PathBuf::from("/tmp/genoma"));

    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();

    assert!(
        harness
            .query_by_label(crate::ui::home::project_label())
            .is_some()
    );
    assert!(
        harness
            .query_by_label(Command::OpenFolder.label())
            .is_none(),
        "Home no debe repetir Abrir carpeta cuando el proyecto ya está abierto"
    );
}

#[test]
fn project_panel_long_name_snapshot_light() {
    let mut app = Salas::for_tests();
    app.project_folder = Some(PathBuf::from("/tmp/genoma"));
    app.project_files = vec![
        (
            PathBuf::from(
                "/tmp/genoma/plasmido_con_un_nombre_extraordinariamente_largo_para_comprobar_el_truncado_con_ellipsis.gb",
            ),
            false,
        ),
        (PathBuf::from("/tmp/genoma/carpeta_de_lecturas"), false),
    ];

    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();
    harness.snapshot("project_panel_long_name_light_900x600");
}

fn make_test_sequencing_report() -> SequencingReport {
    SequencingReport {
        dataset_name: "test_sequencing".to_string(),
        files: vec![FileSummary {
            path: PathBuf::from("test.fastq"),
            reads: 100,
            bases: 10000,
            mean_length: 100.0,
            gc_fraction: 0.5,
            q30_fraction: 0.9,
            ..Default::default()
        }],
        totals: SequencingTotals {
            reads: 100,
            bases: 10000,
            min_length: 50,
            max_length: 150,
            mean_length: 100.0,
            gc_fraction: 0.5,
            n_fraction: 0.01,
            q20_fraction: 0.95,
            q30_fraction: 0.9,
            mean_q: 35.0,
            mean_fidelity: 0.999,
            estimated_errors: 10.0,
        },
        cycles: vec![
            CycleMetrics {
                cycle: 1,
                reads: 100,
                a: 25,
                c: 25,
                g: 25,
                t: 25,
                n: 0,
                other: 0,
                mean_q: 35.0,
                fidelity: 0.999,
                q_quantiles: None,
            },
            CycleMetrics {
                cycle: 2,
                reads: 100,
                a: 26,
                c: 24,
                g: 25,
                t: 25,
                n: 0,
                other: 0,
                mean_q: 34.0,
                fidelity: 0.998,
                q_quantiles: None,
            },
        ],
        quality_histogram: Histogram {
            bins: vec![0; 94],
            count: 0,
        },
        length_histogram: Histogram {
            bins: vec![0; 101],
            count: 100,
        },
        gc_histogram: Histogram {
            bins: vec![0; 101],
            count: 100,
        },
        warnings: vec![],
        consensus: None,
        file_consensuses: Vec::new(),
        reads: Vec::new(),
        paired_consensuses: Vec::new(),
        shotgun: None,
    }
}

fn make_test_sequencing_report_with_consensus() -> SequencingReport {
    let mut report = make_test_sequencing_report();
    report.consensus = Some(crate::analysis::sequencing::report::ConsensusSequence {
        sequence: "ATGGCTAGCAAAGGAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGGTGATGTTAATGGGCAC"
            .to_string(),
        length: 100,
        quality: vec![35.0; 100],
        confidence: vec![0.999; 100],
        coverage: vec![100; 100],
        ambiguities: vec!['N'; 100],
        reads_used: 0,
        reads_sampled: 0,
        kit_trim: None,
        kit_removed: false,
    });
    report
}

fn app_with_sequencing_results() -> Salas {
    let mut app = Salas::for_tests();
    app.tabs = vec![Tab::SequencingResults(Box::new(
        SequencingResultsState::new(make_test_sequencing_report()),
    ))];
    app.active = 0;
    app
}

fn app_with_sequencing_results_consensus() -> Salas {
    let mut app = Salas::for_tests();
    app.tabs = vec![Tab::SequencingResults(Box::new(
        SequencingResultsState::new(make_test_sequencing_report_with_consensus()),
    ))];
    app.active = 0;
    app
}

fn app_with_sequencing_dialog() -> Salas {
    let mut app = Salas::for_tests();
    app.sequencing_dialog.open();
    app
}

fn app_with_sequencing_dialog_files() -> Salas {
    let mut app = Salas::for_tests();
    app.sequencing_dialog.open();
    app.sequencing_dialog.pairs = vec![
        SequencingFilePair::single(PathBuf::from("sample1.fastq")),
        SequencingFilePair::single(PathBuf::from("sample2.fastq")),
    ];
    app
}

fn app_with_sequencing_dialog_abi() -> Salas {
    let mut app = Salas::for_tests();
    app.sequencing_dialog.open();
    app.sequencing_dialog.pairs = vec![SequencingFilePair::single(PathBuf::from("sanger.ab1"))];
    app
}

fn app_with_assembly_dialog() -> Salas {
    let mut app = app_with_document(DocTab::Map);
    let mut second = demo_document(DocTab::Map);
    second.data.sequence.name = "Fragmento B".to_owned();
    second.mark_saved();
    app.tabs.push(Tab::sequence(second));

    let mut third = demo_document(DocTab::Map);
    third.data.sequence.name = "Fragmento C".to_owned();
    third.mark_saved();
    app.tabs.push(Tab::sequence(third));

    app.assembly.open();
    app
}

fn app_with_assembly_dialog_with_primers() -> Salas {
    let mut app = app_with_assembly_dialog();

    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document.data.primers = vec![
            Primer {
                name: "Fwd-Ext".to_owned(),
                sequence: "ATGGCTAGCAAAGGAGAAGA".to_owned(),
                tail_len: 0,
                color: None,
            },
            Primer {
                name: "Rev-Ext".to_owned(),
                sequence: "TTATTTGTATAGTTCATCC".to_owned(),
                tail_len: 0,
                color: None,
            },
        ];
        document.mark_saved();
    }
    app
}

fn app_with_primer_designer() -> Salas {
    let mut app = app_with_document(DocTab::Map);
    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document.data.sequence.residues = "ATGGCTAGCAAAGGAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGGTGATGTTAATGGGCACAAATTTTCTGTCAGTGGAGAGGGTGAAGGTGATGCAACATACGGAAAACTTACCCTTAAATTTATTTGCACTACTGGAAACTACCTGTTCCATGGCCAACACTTGTCACTACTTTCGGTTATGGTGTTCAATGCTTTGCGAGATACCCAGATCAT".to_owned();
        document
            .view
            .primers
            .begin_design(20..60, &document.data.primers);
    }
    app
}

fn app_with_alignment() -> Salas {
    let query = concat!(
        "ATGGCTAGCAAAGGAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGGTGATGTTAATGGGCAC",
        "AAATTTTCTGTCAGTGGAGAGGGTGAAGGTGATGCAACATACGGAAAACTTACCCTTAAATTTATTTGCACTACTGGA",
        "AAACTACCTGTTCCATGGCCAACACTTGTCACTACTTTCGGTTATGGTGTTCAATGCTTTGCGAGATACCCAGATCAT"
    )
    .repeat(6);
    let mut target = query.clone();
    target.replace_range(80..90, "TTTTTTTTTT");
    target.insert_str(240, "GGGGGG");

    let alignment = align_pairwise(&query, &target, &AlignmentConfig::dna_global());
    let mut app = Salas::for_tests();
    app.tabs = vec![Tab::AlignmentResults(Box::new(AlignmentResultsState::new(
        alignment,
        "GFP demo".to_owned(),
        Some(DocId(0)),
        0,
        "Target".to_owned(),
    )))];
    app.active = 0;
    app
}

#[test]
fn alignment_results_snapshot_light() {
    let mut harness = snapshot_harness_with(
        app_with_alignment(),
        egui::Theme::Light,
        egui::vec2(1280.0, 720.0),
        1.0,
    );
    harness.run();
    harness.snapshot("alignment_results_light_1280x720");
}

fn app_with_msa() -> Salas {
    let base: String = concat!(
        "ATGGCTAGCAAAGGAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGGTGATGTTAATGGGCAC",
        "AAATTTTCTGTCAGTGGAGAGGGTGAAGGTGATGCAACATACGGAAAACTTACCCTTAAATTTATTTGCACTACTGGA",
        "AAACTACCTGTTCCATGGCCAACACTTGTCACTACTTTCGGTTATGGTGTTCAATGCTTTGCGAGATACCCAGATCAT",
        "ATGAAACAGCATGACTTTTTCAAGAGTGCCATGCCCGAAGGTTATGTACAGGAAAGAACTATATTTTTCAAAGATGAC",
    )
    .chars()
    .take(300)
    .collect();

    let mut variant_b = base.clone();
    variant_b.replace_range(84..94, "TTTTTTTTTT");
    variant_b.insert_str(180, "GGGGGG");

    let mut variant_c = base.clone();
    variant_c.replace_range(132..142, "CCCCCCCCCC");
    variant_c.replace_range(240..246, "");

    let result = progressive(
        &[
            MsaInput {
                name: "amplicón de Untitled (copia)".to_owned(),
                sequence: base,
                kind: SeqKind::Dna,
            },
            MsaInput {
                name: "amplicón de Untitled (copia) · variante B".to_owned(),
                sequence: variant_b,
                kind: SeqKind::Dna,
            },
            MsaInput {
                name: "amplicón de Untitled (copia) · variante C".to_owned(),
                sequence: variant_c,
                kind: SeqKind::Dna,
            },
        ],
        AlignmentConfig::dna_global(),
    )
    .expect("MSA de prueba");

    let mut app = Salas::for_tests();
    app.tabs = vec![Tab::MsaResults(Box::new(MsaResultsState::new(result)))];
    app.active = 0;
    app
}

#[test]
fn msa_results_snapshot_dark() {
    let mut harness = snapshot_harness_with(
        app_with_msa(),
        egui::Theme::Dark,
        egui::vec2(1280.0, 720.0),
        1.0,
    );
    harness.run();
    harness.snapshot("msa_results_dark_1280x720");
}

#[test]
fn msa_results_snapshot_light() {
    let mut harness = snapshot_harness_with(
        app_with_msa(),
        egui::Theme::Light,
        egui::vec2(1280.0, 720.0),
        1.0,
    );
    harness.run();
    harness.snapshot("msa_results_light_1280x720");
}

fn msa_identity_snapshot(mode: egui::Theme, size: egui::Vec2, name: &str) {
    let mut harness = snapshot_harness_with(app_with_msa(), mode, size, 1.0);
    harness.run();
    harness.get_by_label("Identity matrix (%)").click();
    harness.run();
    harness.snapshot(name);
}

#[test]
fn msa_identity_matrix_snapshot_light() {
    msa_identity_snapshot(
        egui::Theme::Light,
        egui::vec2(1280.0, 720.0),
        "msa_identity_matrix_light_1280x720",
    );
}

#[test]
fn msa_identity_matrix_snapshot_dark() {
    msa_identity_snapshot(
        egui::Theme::Dark,
        egui::vec2(1280.0, 720.0),
        "msa_identity_matrix_dark_1280x720",
    );
}

#[test]
fn background_job_card_snapshot_light() {
    let mut app = app_with_document(DocTab::Map);
    app.background_job = Some(BackgroundJob::for_ui_test("Alineando «GFP demo»…"));

    let mut harness = snapshot_harness_with(app, egui::Theme::Light, egui::vec2(600.0, 400.0), 1.0);
    // El spinner solicita repintados continuos; no intentamos asentarlo.
    harness.run_steps(3);
    harness.snapshot("background_job_card_light_600x400");

    assert!(
        harness.query_by_label("Cancel").is_some(),
        "la tarjeta no modal debe ofrecer Cancelar"
    );
}

#[test]
fn cancelling_the_job_card_stops_a_running_fold() {
    let mut app = app_with_document(DocTab::Map);
    let Some(Tab::Sequence(document)) = app.tabs.first_mut() else {
        panic!("sin documento");
    };
    document.view.structure.running = true;
    app.background_job = Some(BackgroundJob::for_ui_test("Plegando…"));

    let mut harness = snapshot_harness_with(app, egui::Theme::Light, egui::vec2(600.0, 400.0), 1.0);
    harness.run_steps(2);
    harness.get_by_label("Cancel").click();
    harness.run_steps(2);

    let app = harness.state();
    assert!(app.background_job.is_none());
    let Some(Tab::Sequence(document)) = app.tabs.first() else {
        panic!("sin documento");
    };
    assert!(!document.view.structure.running, "Fold debe quedar libre");
}

#[test]
fn ui_frame_does_not_rescan_project_or_rebuild_sequence_cache() {
    let mut app = app_with_document(DocTab::Map);
    app.project_folder = Some(PathBuf::from("/salas-missing-project-folder"));
    app.project_files = vec![(PathBuf::from("kept.fa"), false)];
    app.refresh_sequence_doc_infos();
    let cache = Arc::clone(&app.sequence_doc_infos);

    let mut harness = snapshot_harness(app, egui::Theme::Dark);
    harness.run();

    let state = harness.state();
    assert_eq!(state.project_files, vec![(PathBuf::from("kept.fa"), false)]);
    assert!(
        Arc::ptr_eq(&cache, &state.sequence_doc_infos),
        "el frame no debe reconstruir la cache de secuencias"
    );
}

// Sequencing dialog snapshots
#[test]
fn pcr_header_close_button_closes_window() {
    let mut harness = snapshot_harness(app_with_pcr_open(), egui::Theme::Light);
    harness.run();

    assert_eq!(
        harness.get_all_by_label(titlebar::close_label()).count(),
        2,
        "la ventana principal y el PCR deben tener Cerrar"
    );
    assert_eq!(
        harness.get_all_by_label(titlebar::maximize_label()).count(),
        1,
        "el PCR no debe ofrecer Maximizar/restaurar"
    );

    harness
        .get_all_by_label(titlebar::close_label())
        .last()
        .expect("el PCR debe exponer un botón Cerrar")
        .click();
    harness.run();

    let Tab::Sequence(document) = &harness.state().tabs[0] else {
        panic!("la primera pestaña debe ser una secuencia");
    };
    assert!(!document.view.pcr_page_open);
}

#[test]
fn sequencing_dialog_header_close_button_closes_dialog() {
    let mut harness = snapshot_harness(app_with_sequencing_dialog(), egui::Theme::Light);
    harness.run();

    assert_eq!(
        harness.get_all_by_label(titlebar::close_label()).count(),
        2,
        "la ventana principal y el diálogo deben tener Cerrar"
    );
    assert_eq!(
        harness.get_all_by_label(titlebar::minimize_label()).count(),
        1,
        "el diálogo solo ofrece Cerrar"
    );
    assert_eq!(
        harness.get_all_by_label(titlebar::maximize_label()).count(),
        1,
        "el diálogo no debe ofrecer Maximizar/restaurar"
    );

    let close = harness
        .get_all_by_label(titlebar::close_label())
        .last()
        .expect("el diálogo debe exponer un botón Cerrar");
    close.click();
    harness.run();

    assert!(!harness.state().sequencing_dialog.open);
}

#[test]
fn sequencing_dialog_empty_snapshot_light() {
    let mut harness = snapshot_harness(app_with_sequencing_dialog(), egui::Theme::Light);
    harness.run();
    harness.snapshot("sequencing_dialog_empty_light");
}

#[test]
fn sequencing_dialog_empty_snapshot_dark() {
    let mut harness = snapshot_harness(app_with_sequencing_dialog(), egui::Theme::Dark);
    harness.run();
    harness.snapshot("sequencing_dialog_empty_dark");
}

#[test]
fn sequencing_dialog_with_files_snapshot_light() {
    let mut harness = snapshot_harness(app_with_sequencing_dialog_files(), egui::Theme::Light);
    harness.run();
    harness.snapshot("sequencing_dialog_with_files_light");
}

#[test]
fn sequencing_dialog_with_files_snapshot_dark() {
    let mut harness = snapshot_harness(app_with_sequencing_dialog_files(), egui::Theme::Dark);
    harness.run();
    harness.snapshot("sequencing_dialog_with_files_dark");
}

#[test]
fn sequencing_dialog_abi_only_snapshot_light() {
    let mut harness = snapshot_harness(app_with_sequencing_dialog_abi(), egui::Theme::Light);
    harness.run();
    harness.snapshot("sequencing_dialog_abi_only_light");
}

#[test]
fn sequencing_dialog_abi_only_snapshot_dark() {
    let mut harness = snapshot_harness(app_with_sequencing_dialog_abi(), egui::Theme::Dark);
    harness.run();
    harness.snapshot("sequencing_dialog_abi_only_dark");
}

// Sequencing results page snapshots
#[test]
fn sequencing_results_snapshot_light() {
    let mut harness = snapshot_harness(app_with_sequencing_results(), egui::Theme::Light);
    harness.run();
    harness.snapshot("sequencing_results_light_1280x720");
}

#[test]
fn sequencing_results_snapshot_dark() {
    let mut harness = snapshot_harness(app_with_sequencing_results(), egui::Theme::Dark);
    harness.run();
    harness.snapshot("sequencing_results_dark_1280x720");
}

#[test]
fn sequencing_results_with_consensus_snapshot_light() {
    let mut harness = snapshot_harness(app_with_sequencing_results_consensus(), egui::Theme::Light);
    harness.run();
    harness.snapshot("sequencing_results_consensus_light_1280x720");
}

#[test]
fn sequencing_results_with_consensus_snapshot_dark() {
    let mut harness = snapshot_harness(app_with_sequencing_results_consensus(), egui::Theme::Dark);
    harness.run();
    harness.snapshot("sequencing_results_consensus_dark_1280x720");
}

#[test]
fn sequencing_results_compact_snapshot_light() {
    let mut harness = snapshot_harness_with(
        app_with_sequencing_results(),
        egui::Theme::Light,
        egui::vec2(600.0, 400.0),
        1.0,
    );
    harness.run();
    harness.snapshot("sequencing_results_compact_light_600x400");
}

#[test]
fn sequencing_results_compact_snapshot_dark() {
    let mut harness = snapshot_harness_with(
        app_with_sequencing_results(),
        egui::Theme::Dark,
        egui::vec2(600.0, 400.0),
        1.0,
    );
    harness.run();
    harness.snapshot("sequencing_results_compact_dark_600x400");
}

#[test]
fn sequencing_results_hidpi_snapshot_dark() {
    let mut harness = snapshot_harness_with(
        app_with_sequencing_results(),
        egui::Theme::Dark,
        egui::vec2(1280.0, 720.0),
        1.5,
    );
    harness.run();
    harness.snapshot("sequencing_results_hidpi_dark_1280x720_150pct");
}

// Assembly dialog snapshots
#[test]
fn assembly_dialog_snapshot_light() {
    let app = app_with_assembly_dialog();
    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();
    harness.snapshot("assembly_dialog_light_600x400");
}

#[test]
fn assembly_dialog_snapshot_dark() {
    let app = app_with_assembly_dialog();
    let mut harness = snapshot_harness(app, egui::Theme::Dark);
    harness.run();
    harness.snapshot("assembly_dialog_dark_600x400");
}

#[test]
fn assembly_dialog_with_primers_snapshot_light() {
    let app = app_with_assembly_dialog_with_primers();
    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();
    harness.snapshot("assembly_dialog_primers_light_600x400");
}

#[test]
fn assembly_dialog_with_primers_snapshot_dark() {
    let app = app_with_assembly_dialog_with_primers();
    let mut harness = snapshot_harness(app, egui::Theme::Dark);
    harness.run();
    harness.snapshot("assembly_dialog_primers_dark_600x400");
}

// Primer designer snapshots
#[test]
fn primer_designer_cancel_closes_the_dialog() {
    let mut harness = snapshot_harness(app_with_primer_designer(), egui::Theme::Light);
    harness.run();

    harness
        .get_all_by_label(crate::ui::primer_designer::cancel_label())
        .last()
        .expect("el diálogo debe exponer Cancelar")
        .click();
    harness.run();

    assert_eq!(
        harness.get_all_by_label(titlebar::close_label()).count(),
        1,
        "solo debe quedar el botón Cerrar de la ventana principal"
    );
}

#[test]
fn primer_designer_keeps_its_header_controls_on_screen() {
    let mut harness = snapshot_harness(app_with_primer_designer(), egui::Theme::Light);
    harness.run();

    for label in [titlebar::close_label(), titlebar::minimize_label()] {
        let control = harness
            .get_all_by_label(label)
            .last()
            .expect("el diálogo debe exponer sus controles");
        let rect = control.rect();
        assert!(
            rect.left() >= 0.0 && rect.right() <= WINDOW_SIZE.x,
            "{label} fuera de la ventana: {rect:?}"
        );
    }
}

#[test]
fn primer_designer_snapshot_light() {
    let app = app_with_primer_designer();
    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();
    harness.snapshot("primer_designer_light_800x600");
}

#[test]
fn primer_designer_snapshot_dark() {
    let app = app_with_primer_designer();
    let mut harness = snapshot_harness(app, egui::Theme::Dark);
    harness.run();
    harness.snapshot("primer_designer_dark_800x600");
}

fn primer_designer_with_pairs(theme: egui::Theme) -> Harness<'static, Salas> {
    let mut harness = snapshot_harness(app_with_primer_designer(), theme);
    harness.run();
    harness.get_by_label("Generate pairs").click();
    harness.run();
    harness
}

#[test]
fn primer_designer_pair_shows_worst_dg_light() {
    let mut harness = primer_designer_with_pairs(egui::Theme::Light);
    assert!(harness.query_by_label_contains("ΔG ").is_some());
    harness.snapshot("primer_designer_pairs_light_800x600");
}

#[test]
fn primer_designer_pair_shows_worst_dg_dark() {
    let mut harness = primer_designer_with_pairs(egui::Theme::Dark);
    harness.snapshot("primer_designer_pairs_dark_800x600");
}

/// Dos documentos sin guardar, con el diálogo de salida abierto y «Exportar» ya pulsado.
fn quit_export_harness(directory: &std::path::Path) -> Harness<'static, Salas> {
    std::fs::create_dir_all(directory).expect("temporary test directory");
    let mut app = Salas::for_tests();
    app.tabs = vec![Tab::Home];
    for (name, file) in [("AlfaDoc", "A.gb"), ("BetaDoc", "B.gb")] {
        let mut document = demo_document(DocTab::Sequence);
        document.data.sequence.name = name.to_owned();
        document.storage.saved_content = None;
        document.storage.export_path = Some(directory.join(file));
        app.tabs.push(Tab::sequence(document));
    }
    app.active = 2;
    app.quit_pending = true;

    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();
    harness
        .get_by_label(super::documents::export_sequences_label())
        .click();
    harness.run();
    harness
}

fn confirm_export_warning(harness: &mut Harness<'static, Salas>) {
    harness
        .get_by_label(super::documents::continue_label())
        .click();
    harness.run();
}

#[test]
fn quit_export_writes_every_unsaved_document_then_quits() {
    let directory =
        std::env::temp_dir().join(format!("salas-test-quit-export-{}", std::process::id()));
    let mut harness = quit_export_harness(&directory);

    confirm_export_warning(&mut harness);
    assert!(!harness.state().allow_close);
    confirm_export_warning(&mut harness);

    for (file, name) in [("A.gb", "AlfaDoc"), ("B.gb", "BetaDoc")] {
        let text = std::fs::read_to_string(directory.join(file)).expect("exported file");
        assert!(text.contains(name), "{text}");
    }
    assert!(harness.state().allow_close);

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn quit_export_does_not_reuse_a_shared_export_path() {
    let directory = std::env::temp_dir().join(format!(
        "salas-test-quit-export-shared-{}",
        std::process::id()
    ));
    let mut harness = quit_export_harness(&directory);
    let app = harness.state_mut();
    let paths = |app: &Salas| -> Vec<Option<std::path::PathBuf>> {
        app.tabs
            .iter()
            .filter_map(|tab| match tab {
                Tab::Sequence(d) => Some(d.storage.export_path.clone()),
                _ => None,
            })
            .collect()
    };
    let shared = Some(directory.join("A.gb"));
    for tab in &mut app.tabs {
        if let Tab::Sequence(d) = tab {
            d.storage.export_path = shared.clone();
        }
    }
    let first = app
        .tabs
        .iter()
        .position(|tab| matches!(tab, Tab::Sequence(_)))
        .expect("a document tab");

    app.forget_shared_export_path(first);

    assert_eq!(paths(app), vec![None, shared]);

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn cancelling_a_quit_export_keeps_the_app_open() {
    let directory = std::env::temp_dir().join(format!(
        "salas-test-quit-export-cancel-{}",
        std::process::id()
    ));
    let mut harness = quit_export_harness(&directory);

    confirm_export_warning(&mut harness);
    harness.key_press(egui::Key::Escape);
    harness.run();

    assert!(harness.state().pending_export.is_none());
    assert!(harness.state().quit_exports.is_none());
    assert!(!harness.state().allow_close);
    assert!(!harness.state().quit_pending);
    assert!(directory.join("A.gb").exists());
    assert!(!directory.join("B.gb").exists());

    std::fs::remove_dir_all(directory).expect("temporary test directory cleanup");
}

#[test]
fn tab_title_follows_edits_made_with_input() {
    let mut app = app_with_document(DocTab::Sequence);
    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document.view.caret = Some(0);
    }
    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();
    assert!(harness.query_all_by_label("GFP demo •").next().is_none());

    harness
        .input_mut()
        .events
        .push(egui::Event::Text("A".to_owned()));
    harness.step();
    // El autoguardado ve la edición en el mismo frame en que se hace.
    assert!(harness.state().autosave_build.is_some());
    harness.run();
    assert!(harness.query_all_by_label("GFP demo •").next().is_some());

    harness
        .get_by_label(titlebar::menu_title(Menu::Edit))
        .click();
    harness.run();
    harness
        .get_all_by_label_contains(Command::Undo.label())
        .last()
        .expect("entrada del menú")
        .click();
    harness.run();
    assert!(harness.query_all_by_label("GFP demo •").next().is_none());
    assert_eq!(harness.state().tab_titles, ["GFP demo"]);

    let _ = std::fs::remove_file(harness.state().autosave_path().expect("ruta de test"));
}

#[test]
fn document_created_during_a_frame_is_autosaved_in_that_frame() {
    let mut harness = snapshot_harness(app_with_document(DocTab::Map), egui::Theme::Light);
    harness.run();
    assert!(harness.state().autosave_build.is_none());

    harness
        .get_by_label(titlebar::menu_title(Menu::Edit))
        .click();
    harness.run();
    harness
        .get_by_label(Command::DuplicateDocument.label())
        .click();
    harness.step();

    assert_eq!(harness.state().tabs.len(), 2);
    assert!(harness.state().autosave_build.is_some());
}

#[test]
fn sequencing_results_close_button_requests_tab_close() {
    let mut harness = Harness::builder()
        .with_context_setup(|ctx| {
            fonts::setup(ctx);
            theme::setup_text_styles(ctx);
        })
        .build_ui_state(
            |ui, s: &mut (SequencingResultsState, bool)| {
                s.1 |= crate::ui::sequencing_results_page::show(ui, &mut s.0, true)
            },
            (
                SequencingResultsState::new(make_test_sequencing_report()),
                false,
            ),
        );
    harness.run();
    harness.get_by_label(Command::CloseTab.label()).click();
    harness.run();

    assert!(harness.state().1);
}

#[test]
fn closing_a_tab_keeps_the_remaining_titles_in_place() {
    let mut app = app_with_document(DocTab::Map);
    app.tabs = ["Uno", "Dos", "Tres"]
        .map(|name| {
            let mut document = demo_document(DocTab::Map);
            document.data.sequence.name = name.to_owned();
            document.mark_saved();
            Tab::sequence(document)
        })
        .into();
    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();

    harness
        .get_all_by_label(Command::CloseTab.label())
        .nth(1)
        .expect("botón de la segunda pestaña")
        .click();
    harness.run();

    assert_eq!(harness.state().tab_titles, ["Uno", "Tres"]);
    assert!(harness.query_all_by_label("Dos").next().is_none());
    assert!(harness.query_all_by_label("Tres").next().is_some());
}

#[test]
fn menus_switch_to_spanish() {
    crate::i18n::set_lang(crate::i18n::Lang::Es);
    let mut harness = snapshot_harness_with(
        Salas::for_tests(),
        egui::Theme::Light,
        egui::vec2(500.0, 400.0),
        1.0,
    );
    harness.run();
    harness.get_by_label("Menú").click();
    harness.run();
    harness.run();

    harness.get_by_label("Archivo");
    assert_eq!(Command::Undo.label(), "Deshacer");
}

fn settings_harness() -> Harness<'static, Salas> {
    let mut harness = snapshot_harness(Salas::for_tests(), egui::Theme::Light);
    harness.run();
    harness.key_press_modifiers(egui::Modifiers::COMMAND, egui::Key::Comma);
    harness.run();
    harness
}

fn draft<'a>(harness: &'a mut Harness<'static, Salas>) -> &'a mut SettingsDraft {
    harness
        .state_mut()
        .settings_window
        .as_mut()
        .expect("settings window open")
}

fn click(harness: &mut Harness<'static, Salas>, label: &str) {
    harness.get_by_label(label).click();
    harness.run();
}

#[test]
fn settings_open_with_the_shortcut_and_the_file_menu() {
    let mut harness = settings_harness();
    for section in Section::ALL {
        // La sección activa repite su nombre como título.
        assert!(harness.query_all_by_label(section.label()).next().is_some());
    }
    click(&mut harness, "Cancel");
    assert!(harness.state().settings_window.is_none());

    click(&mut harness, titlebar::menu_title(Menu::File));
    // El menú emergente va después de la barra superior.
    harness
        .get_all_by_label_contains(Command::OpenSettings.label())
        .last()
        .expect("entrada del menú")
        .click();
    harness.run();
    assert!(harness.state().settings_window.is_some());
}

#[test]
fn settings_ok_applies_and_saves_the_theme() {
    let mut harness = settings_harness();
    click(&mut harness, "Dark");
    assert_eq!(harness.ctx.theme(), egui::Theme::Light, "no live preview");
    click(&mut harness, "OK");

    assert!(harness.state().settings_window.is_none());
    assert_eq!(harness.ctx.theme(), egui::Theme::Dark);
    assert_eq!(settings::current().theme, ThemeChoice::Dark);
    assert_eq!(settings::load().0.theme, ThemeChoice::Dark);
}

#[test]
fn settings_cancel_and_escape_discard_and_enter_accepts() {
    let mut harness = settings_harness();
    click(&mut harness, "Dark");
    click(&mut harness, "Cancel");
    assert_eq!(settings::current(), settings::Settings::default());

    harness.key_press_modifiers(egui::Modifiers::COMMAND, egui::Key::Comma);
    harness.run();
    draft(&mut harness).settings.recent_limit = 5;
    harness.key_press(egui::Key::Escape);
    harness.run();
    assert!(harness.state().settings_window.is_none());
    assert_eq!(settings::current(), settings::Settings::default());

    harness.key_press_modifiers(egui::Modifiers::COMMAND, egui::Key::Comma);
    harness.run();
    draft(&mut harness).settings.recent_limit = 5;
    harness.key_press(egui::Key::Enter);
    harness.run();
    assert!(harness.state().settings_window.is_none());
    assert_eq!(settings::current().recent_limit, 5);

    // Tras elegir con el ratón, Enter sigue aceptando.
    harness.key_press_modifiers(egui::Modifiers::COMMAND, egui::Key::Comma);
    harness.run();
    assert!(crate::ui::shortcuts::modal_open(&harness.ctx));
    click(&mut harness, "Dark");
    harness.key_press(egui::Key::Enter);
    harness.run();
    assert!(harness.state().settings_window.is_none());
    assert_eq!(settings::current().theme, ThemeChoice::Dark);
}

#[test]
fn settings_invalid_primer_range_blocks_ok_and_defaults_restore_it() {
    let mut harness = settings_harness();
    draft(&mut harness).settings.primer_design.min_len = 40;
    click(&mut harness, Section::Primers.label());

    assert!(harness.query_by_label("Use min ≤ optimal ≤ max.").is_some());
    click(&mut harness, "OK");
    harness.key_press(egui::Key::Enter);
    harness.run();
    assert!(harness.state().settings_window.is_some());
    assert_eq!(settings::current(), settings::Settings::default());

    click(&mut harness, "Restore defaults");
    assert_eq!(draft(&mut harness).settings, settings::Settings::default());
}

#[test]
fn settings_save_failure_keeps_the_window_and_the_old_values() {
    // Una carpeta en el destino hace fallar el renombrado.
    let name = format!("{:?}-settings.json", std::thread::current().id());
    std::fs::create_dir_all(config_path(&name).unwrap()).unwrap();

    let mut harness = settings_harness();
    click(&mut harness, "Dark");
    click(&mut harness, "OK");

    assert!(draft(&mut harness).error.is_some());
    assert_eq!(settings::current().theme, ThemeChoice::System);
}

#[test]
fn settings_switch_the_menus_to_spanish() {
    let mut harness = settings_harness();
    click(&mut harness, "Language");
    click(&mut harness, Lang::Es.native_name());
    click(&mut harness, "OK");

    assert_eq!(crate::i18n::lang(), Lang::Es);
    assert!(harness.query_by_label("Archivo").is_some());
}

#[test]
fn settings_reach_new_documents_autosave_and_recent_lists() {
    let defaults = Document::new(Sequence::new_empty(SeqKind::Dna));
    assert!(defaults.view.layers.orfs);
    assert_eq!(
        session_actions::autosave_interval(),
        Duration::from_secs(120)
    );

    let mut custom = settings::Settings {
        autosave_minutes: 10,
        recent_limit: 5,
        new_topology: Topology::Circular,
        show_features: false,
        show_enzymes: false,
        show_orfs: false,
        enzyme_filter: crate::ui::settings::EnzymeFilter::All,
        orf_min_aa: 30,
        genetic_code: 11,
        ..Default::default()
    };
    custom.reaction.oligo_nm = 250.0;
    settings::set_current(custom.clone());

    let document = Document::new(Sequence::new_empty(SeqKind::Dna));
    let view = &document.view;
    assert!(!view.layers.annotations && !view.layers.restriction && !view.layers.orfs);
    assert_eq!(view.filter, crate::ui::settings::EnzymeFilter::All);
    assert_eq!(view.orf_min_aa, 30);
    assert_eq!(crate::analysis::genetic_code::CODES[view.code_idx].id, 11);
    assert_eq!(document.data.reaction, custom.reaction);
    // Los datos ya existentes conservan su reacción.
    let kept = Document::from_data(defaults.data.clone());
    assert_eq!(kept.data.reaction, defaults.data.reaction);
    assert_eq!(
        session_actions::autosave_interval(),
        Duration::from_secs(600)
    );

    let mut app = Salas::for_tests();
    for (kind, topology) in [
        (SeqKind::Dna, Topology::Circular),
        (SeqKind::Rna, Topology::Circular),
        (SeqKind::Protein, Topology::Linear),
    ] {
        app.create_sequence(kind);
        let Tab::Sequence(document) = &app.tabs[app.active] else {
            panic!("sequence tab");
        };
        assert_eq!(document.data.sequence.topology, topology);
    }

    for index in 0..7 {
        let path = config_path(&format!("recent-limit-{index}.grsx")).unwrap();
        std::fs::write(&path, "").unwrap();
        app.remember_session(&path);
    }
    assert_eq!(app.recent_sessions.len(), 5);
}

#[test]
fn settings_general_snapshot_light() {
    let mut harness = settings_harness();
    harness.snapshot("settings_general_light_900x600");
}

#[test]
fn settings_primers_snapshot_dark() {
    let mut app = Salas::for_tests();
    let mut draft = SettingsDraft::new(settings::current());
    draft.section = Section::Primers;
    app.settings_window = Some(draft);
    let mut harness = snapshot_harness(app, egui::Theme::Dark);
    harness.run();
    harness.snapshot("settings_primers_dark_900x600");
}

#[test]
fn settings_window_fits_at_600x400() {
    use crate::ui::settings_window::Section;

    for lang in [crate::i18n::Lang::En, crate::i18n::Lang::Es] {
        for section in Section::ALL {
            crate::i18n::set_lang(lang);
            let mut app = Salas::for_tests();
            let mut settings = crate::ui::settings::current();
            settings.language = lang;
            let mut draft = crate::ui::settings_window::SettingsDraft::new(settings.clone());
            crate::ui::settings::set_current(settings);
            draft.section = section;
            app.settings_window = Some(draft);
            let size = egui::vec2(600.0, 400.0);
            let mut harness = snapshot_harness_with(app, egui::Theme::Light, size, 1.0);
            harness.run();

            let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, size);
            let mut labels = vec![
                tr!("OK", "Aceptar"),
                tr!("Cancel", "Cancelar"),
                tr!("Restore defaults", "Restaurar predeterminados"),
            ];
            labels.extend(Section::ALL.map(Section::label));
            // The title is painted; its close button shows the header fits.
            labels.push(crate::ui::titlebar::close_label());
            for label in labels {
                for node in harness.get_all_by_label(label) {
                    let rect = node.rect();
                    assert!(
                        screen.contains_rect(rect),
                        "{lang:?} {} {label}: {rect}",
                        section.label()
                    );
                }
            }
            if lang == crate::i18n::Lang::Es && section == Section::Primers {
                harness.snapshot("settings_primers_es_light_600x400");
            }
        }
    }
}

#[test]
fn toolbar_buttons_follow_command_state_and_open_settings() {
    let mut harness = snapshot_harness(Salas::for_tests(), egui::Theme::Light);
    harness.run();

    for entry in commands::TOOLBAR {
        if let commands::MenuEntry::Command(command) = entry {
            assert!(
                harness
                    .get_all_by_role_and_label(egui::accesskit::Role::Button, command.label())
                    .count()
                    >= 1,
                "{command:?}"
            );
        }
    }
    let undo = harness.get_by_role_and_label(egui::accesskit::Role::Button, Command::Undo.label());
    assert!(undo.accesskit_node().is_disabled());

    harness
        .get_by_role_and_label(egui::accesskit::Role::Button, Command::OpenSettings.label())
        .click();
    harness.run();
    assert!(harness.state().settings_window.is_some());
}

#[test]
fn overflow_menu_selects_a_hidden_tab() {
    let mut app = Salas::for_tests();
    app.tabs = vec![Tab::Home];
    for i in 0..12 {
        let mut document = demo_document(DocTab::Map);
        document.data.sequence.name = format!("plasmid {i}");
        app.tabs.push(Tab::sequence(document));
    }
    app.active = 0;

    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();
    harness
        .get_by_label(crate::ui::tabs::all_tabs_label())
        .click();
    harness.run();
    // El primer nodo con ese nombre es el del menú, no el de la barra.
    harness
        .get_all_by_label("plasmid 11 •")
        .next()
        .expect("el menú lista todas las pestañas")
        .click();
    harness.run();

    assert_eq!(harness.state().active, 12);
}

#[test]
fn project_filter_hides_other_files_and_double_click_is_needed_to_open() {
    let mut app = Salas::for_tests();
    app.project_folder = Some(PathBuf::from("/tmp/genoma"));
    app.project_files = vec![
        (PathBuf::from("/tmp/genoma/gfp.gb"), false),
        (PathBuf::from("/tmp/genoma/puc19.dna"), false),
    ];
    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();

    harness.get_by_label("gfp.gb").click();
    harness.run();
    assert_eq!(
        harness.state().tabs.len(),
        1,
        "un clic solo selecciona la fila"
    );
    assert!(harness.state().error.is_none());

    harness
        .get_by_role(egui::accesskit::Role::TextInput)
        .focus();
    harness.run();
    harness
        .get_by_role(egui::accesskit::Role::TextInput)
        .type_text("puc");
    harness.run();

    assert!(harness.query_by_label("gfp.gb").is_none());
    assert!(harness.query_by_label("puc19.dna").is_some());
}

#[test]
fn home_recent_two_columns_snapshot_light() {
    let mut app = Salas::for_tests();
    app.recent_files = vec![
        PathBuf::from("/tmp/genoma/gfp.gb"),
        PathBuf::from("/tmp/genoma/puc19.dna"),
    ];
    app.recent_sessions = vec![PathBuf::from("/tmp/genoma/cloning.grsx")];
    app.recent_projects = vec![PathBuf::from("/tmp/genoma")];
    let mut harness =
        snapshot_harness_with(app, egui::Theme::Light, egui::vec2(1280.0, 720.0), 1.0);
    harness.run();
    harness.snapshot("home_recent_light_1280x720");
}

#[test]
fn shell_spanish_snapshot_light() {
    crate::i18n::set_lang(crate::i18n::Lang::Es);
    let mut harness = snapshot_harness(app_with_document(DocTab::Map), egui::Theme::Light);
    harness.run();
    harness.snapshot("shell_es_light_900x600");

    // Justo por encima y por debajo del colapso, la barra no recorta menús.
    for width in [600.0, 610.0, 620.0, 630.0, 640.0, 660.0] {
        harness.set_size(egui::vec2(width, 400.0));
        harness.run();
        if let Some(help) = harness.query_by_label(titlebar::menu_title(Menu::Help)) {
            assert!(
                help.rect().right() <= width - 8.0,
                "Ayuda recortado a {width}"
            );
        } else {
            assert!(
                harness
                    .query_by_label(titlebar::compact_menu_label())
                    .is_some()
            );
        }
    }
}

fn first_view<'a>(harness: &'a Harness<'static, Salas>) -> &'a crate::ui::seqview::SeqViewState {
    match harness.state().tabs.first() {
        Some(Tab::Sequence(document)) => &document.view,
        _ => panic!("the sequence tab must stay open"),
    }
}

#[test]
fn view_tabs_strip_and_info_bar_drive_the_document() {
    let mut harness = snapshot_harness(app_with_document(DocTab::Map), egui::Theme::Light);
    harness.run();
    harness.get_by_label_contains("720 bp · circular");

    harness.get_by_label("Zoom in").click();
    harness.run();
    assert!(first_view(&harness).zoom > 1.0);
    harness.get_by_label("Reset zoom").click();
    harness.run();
    assert_eq!(first_view(&harness).zoom, 1.0);

    harness
        .get_by_role_and_label(egui::Role::Tab, "Sequence")
        .click();
    harness.run();
    assert!(first_view(&harness).tab == DocTab::Sequence);
    assert!(harness.query_by_label("Zoom in").is_none());

    // The view tabs also work from the keyboard.
    harness
        .get_by_role_and_label(egui::Role::Tab, "Map")
        .focus();
    harness.run();
    harness.key_press(egui::Key::Enter);
    harness.run();
    assert!(first_view(&harness).tab == DocTab::Map);
    harness
        .get_by_role_and_label(egui::Role::Tab, "Sequence")
        .click();
    harness.run();

    let before = first_view(&harness).layers.restriction;
    harness.get_by_label("Show enzymes").click();
    harness.run();
    assert_eq!(first_view(&harness).layers.restriction, !before);

    harness.get_by_label("Show ORFs").click();
    harness.run();
    assert!(first_view(&harness).layers.orfs != crate::ui::settings::current().show_orfs);

    if let Some(Tab::Sequence(document)) = harness.state_mut().tabs.get_mut(0) {
        document.view.anchor = Some(40);
        document.view.head = 139;
    }
    harness.run();
    harness.get_by_label_contains("41..140 (100 bp) · GC");
    harness.get_by_label_contains("ori · rep_origin · 41..140");
}

#[test]
fn document_zones_spanish_snapshot_light() {
    crate::i18n::set_lang(crate::i18n::Lang::Es);
    let mut app = app_with_document(DocTab::Map);
    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document.view.anchor = Some(40);
        document.view.head = 139;
    }
    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();
    harness.snapshot("sequence_es_light_900x600");
}

#[test]
fn sequence_text_compact_snapshot_light() {
    snapshot_compact(
        app_with_document(DocTab::Sequence),
        egui::Theme::Light,
        "sequence_text_compact_light_600x400",
    );
}

fn active_document(app: &Salas) -> &Document {
    match &app.tabs[app.active] {
        Tab::Sequence(document) => document,
        _ => panic!("the active tab is not a sequence"),
    }
}

#[test]
fn features_table_lists_features_and_row_click_selects_range() {
    let mut harness = snapshot_harness(app_with_document(DocTab::Features), egui::Theme::Light);
    harness.run();

    assert!(harness.query_by_label("41..140").is_some());
    assert!(harness.query_by_label("1..720").is_some());

    // The location cell is plain text: the click lands on the row itself.
    harness.get_by_label("41..140").click();
    harness.run();

    let document = active_document(harness.state());
    assert_eq!(
        document.view.selection(document.data.sequence.len()),
        Some(Span {
            start: 40,
            len: 100
        })
    );
    assert_eq!(document.view.scroll_to, Some(40));
}

#[test]
fn features_snapshot_light() {
    let mut harness = snapshot_harness(app_with_document(DocTab::Features), egui::Theme::Light);
    harness.run();
    harness.snapshot("features_light_900x600");
}

#[test]
fn features_compact_snapshot_dark() {
    snapshot_compact(
        app_with_document(DocTab::Features),
        egui::Theme::Dark,
        "features_compact_dark_600x400",
    );
}

#[test]
fn dragging_the_empty_linear_map_selects_a_range() {
    let mut app = app_with_document(DocTab::Map);
    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document.data.sequence.topology = Topology::Linear;
        document.view.zoom = 4.0;
        document.mark_saved();
    }
    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();

    let map = harness
        .get_by_label_contains("Sequence map (drag to pan, scroll to zoom)")
        .rect();
    let from = egui::pos2(map.center().x - 100.0, map.top() + 20.0);
    harness.drag_at(from);
    harness.run();
    // The first move starts the drag; the second one extends it.
    harness.hover_at(from + egui::vec2(100.0, 0.0));
    harness.run();
    harness.hover_at(from + egui::vec2(200.0, 0.0));
    harness.run();
    harness.drop_at(from + egui::vec2(200.0, 0.0));
    harness.run();

    let document = active_document(harness.state());
    let selection = document.view.selection(document.data.sequence.len());
    assert!(selection.is_some_and(|span| span.len > 1), "{selection:?}");
}

#[test]
fn clicking_a_circular_map_band_opens_its_properties() {
    let mut harness = snapshot_harness(app_with_document(DocTab::Map), egui::Theme::Light);
    harness.run();

    let map = harness
        .get_by_label_contains("Sequence map (drag to pan, scroll to zoom)")
        .rect();
    // Same radius as `show_circular`; the outer band (GFP) is centred 19 px inside.
    let radius = (map.width() * 0.5 - 170.0)
        .min(map.height() * 0.5 - 50.0)
        .max(60.0)
        .min((map.size().min_elem() * 0.5 - 30.0).max(20.0));
    let on_band = map.center() + egui::vec2(0.0, radius - 19.0);
    harness.hover_at(on_band);
    harness.drag_at(on_band);
    harness.drop_at(on_band);
    harness.run();

    let view = &active_document(harness.state()).view;
    assert_eq!(view.feature_ui.properties_index(), Some(0));
}

#[test]
fn minimap_click_scrolls_the_sequence_view() {
    let mut app = app_with_document(DocTab::Sequence);
    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        let mut sequence = document.data.sequence.clone();
        sequence.residues = sequence.residues.repeat(40);
        **document = Document::from_data(DocumentData::new(sequence));
        document.view.tab = DocTab::Sequence;
        document.mark_saved();
    }
    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();
    assert_eq!(active_document(harness.state()).view.visible_bases.0, 0);

    // `click` targets the centre of the bar: the middle of the sequence.
    harness.get_by_label("Sequence minimap").click();
    harness.run();

    let document = active_document(harness.state());
    let middle = document.data.sequence.len() / 2;
    let (first, end) = document.view.visible_bases;
    assert!((first..end).contains(&middle), "{first}..{end}");
}

#[test]
fn map_with_pcr_and_gel_panels_compact_snapshot_light() {
    let mut app = app_with_pcr_open();
    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document.view.pcr_page_open = false;
        document.view.pcr_panel_open = true;
        document.view.gel_panel_open = true;
    }

    snapshot_compact(app, egui::Theme::Light, "map_panels_compact_light_600x400");
}

fn app_with_gc_panel() -> Salas {
    let mut app = app_with_document(DocTab::Map);
    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document.view.gc_panel_open = true;
        document.view.anchor = Some(100);
        document.view.head = 220;
    }
    app
}

#[test]
fn gc_panel_snapshot_light() {
    let mut harness = snapshot_harness(app_with_gc_panel(), egui::Theme::Light);
    harness.run();
    harness.snapshot("gc_panel_light_900x600");
}

#[test]
fn gc_panel_snapshot_dark() {
    let mut harness = snapshot_harness(app_with_gc_panel(), egui::Theme::Dark);
    harness.run();
    harness.snapshot("gc_panel_dark_900x600");
}

fn app_with_primers_tab() -> Salas {
    let mut app = app_with_document(DocTab::Primers);
    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document.data.primers = vec![
            Primer {
                name: "P1".to_owned(),
                sequence: "ATGGCTAGCAAAGGAGAAGA".to_owned(),
                tail_len: 0,
                color: None,
            },
            Primer {
                name: "P2".to_owned(),
                sequence: "GGATCCTTATTTGTATAGTTCATCCATG".to_owned(),
                tail_len: 6,
                color: None,
            },
        ];
    }
    app
}

#[test]
fn primers_tab_snapshot_light() {
    let mut harness = snapshot_harness(app_with_primers_tab(), egui::Theme::Light);
    harness.run();
    harness.get_by_label("Export primers (CSV)…");
    harness.snapshot("primers_tab_light_900x600");
}

#[test]
fn primers_tab_snapshot_dark() {
    let mut harness = snapshot_harness(app_with_primers_tab(), egui::Theme::Dark);
    harness.run();
    harness.snapshot("primers_tab_dark_900x600");
}

#[test]
fn enter_opens_the_pcr_product_and_escape_closes_the_window() {
    let pcr = || {
        let mut harness = snapshot_harness_with(
            app_with_pcr_open(),
            egui::Theme::Light,
            // Wide enough to click the view beside the window.
            egui::vec2(1600.0, 900.0),
            1.0,
        );
        harness.run();
        harness
    };
    let is_open = |app: &Salas| {
        matches!(
            app.tabs.first(),
            Some(Tab::Sequence(document)) if document.view.pcr_page_open
        )
    };

    // Keyboard only: the pointer never enters the window.
    let mut harness = pcr();
    harness.key_press(egui::Key::Enter);
    harness.run();
    assert_eq!(harness.state().tabs.len(), 2);

    // The Escape that closes the window leaves the selection behind it alone.
    let mut harness = pcr();
    if let Some(Tab::Sequence(document)) = harness.state_mut().tabs.get_mut(0) {
        document.view.tab = DocTab::Sequence;
        document.view.anchor = Some(2);
        document.view.head = 8;
    }
    harness.run();
    harness.key_press(egui::Key::Escape);
    harness.run();
    assert!(!is_open(harness.state()));
    assert_eq!(
        active_document(harness.state()).view.selection(1000),
        Some(Span { start: 2, len: 7 })
    );

    // After a click on the view behind, its keys do not reach the window.
    let mut harness = pcr();
    harness.get_by_label("No folder open").click();
    harness.run();
    harness.remove_cursor();
    harness.key_press(egui::Key::Enter);
    harness.run();
    harness.key_press(egui::Key::Escape);
    harness.run();
    assert_eq!(harness.state().tabs.len(), 1);
    assert!(is_open(harness.state()));
}

#[test]
fn escape_closes_the_assembly_dialog() {
    let mut harness = snapshot_harness_with(
        app_with_assembly_dialog(),
        egui::Theme::Light,
        egui::vec2(900.0, 600.0),
        1.0,
    );
    harness.run();
    harness.key_press(egui::Key::Escape);
    harness.run();
    assert!(!harness.state().assembly.open);
}

#[test]
fn empty_project_panel_offers_to_open_a_folder() {
    use crate::ui::commands::HomeAction;
    use crate::ui::home::project_panel;

    let app = Salas::for_tests();
    let opened = std::cell::Cell::new(false);
    let mut harness = Harness::builder()
        .with_context_setup(|ctx| {
            fonts::setup(ctx);
            theme::setup_text_styles(ctx);
        })
        .build_ui(|ui| {
            let mut action = HomeAction::None;
            project_panel(ui, &app, &mut action);
            if action == HomeAction::Command(Command::OpenFolder) {
                opened.set(true);
            }
        });
    harness.run();

    harness.get_by_label(Command::OpenFolder.label()).click();
    harness.run();
    drop(harness);

    assert!(opened.get());
}

fn app_with_mutagenesis() -> Salas {
    let mut app = app_with_document(DocTab::Map);
    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document.view.anchor = Some(60);
        document.view.head = 62;
        let mut state =
            crate::ui::mutagenesis::MutagenesisState::new(&document.data.sequence, 60..63)
                .expect("DNA selection of 3 bases");
        state.text = "GCT".to_owned();
        document.view.mutagenesis = Some(state);
    }
    app
}

#[test]
fn mutagenesis_snapshot_light() {
    snapshot_compact(
        app_with_mutagenesis(),
        egui::Theme::Light,
        "mutagenesis_light_600x400",
    );
}

#[test]
fn mutagenesis_snapshot_dark() {
    snapshot_compact(
        app_with_mutagenesis(),
        egui::Theme::Dark,
        "mutagenesis_dark_600x400",
    );
}

#[test]
fn mutagenesis_command_opens_the_dialog_and_primers_only_adds_two() {
    let mut app = app_with_document(DocTab::Map);
    if let Some(Tab::Sequence(document)) = app.tabs.get_mut(0) {
        document.view.anchor = Some(60);
        document.view.head = 62;
    }
    let mut harness = snapshot_harness(app, egui::Theme::Light);
    harness.run();
    harness
        .get_by_label(titlebar::menu_title(Menu::Actions))
        .click();
    harness.run();
    harness
        .get_by_label(Command::OpenMutagenesis.label())
        .click();
    harness.run();
    harness
        .get_by_label(tr!("Replace codon", "Sustituir codón"))
        .click();
    harness.run();
    harness
        .get_by_label(tr!("Add primers only", "Añadir solo los primers"))
        .click();
    harness.run();
    harness.run();

    let Some(Tab::Sequence(document)) = harness.state().tabs.first() else {
        panic!("falta el documento");
    };
    assert!(document.view.mutagenesis.is_none());
    let names: Vec<_> = document.data.primers.iter().map(|p| &p.name[..]).collect();
    assert_eq!(names, ["P1_mutF", "P1_mutR"]);
}

#[test]
fn mutagenesis_create_opens_a_mutated_document_with_its_notice() {
    let mut harness = snapshot_harness(app_with_mutagenesis(), egui::Theme::Light);
    harness.run();
    harness
        .get_by_label(tr!("Create mutated document", "Crear documento mutado"))
        .click();
    harness.run();
    harness.run();

    let app = harness.state();
    assert_eq!(app.tabs.len(), 2);
    let Some(Tab::Sequence(document)) = app.tabs.get(app.active) else {
        panic!("falta el documento mutado");
    };
    assert_eq!(document.data.sequence.name, "GFP demo (61GGT>GCT)");
    assert_eq!(&document.data.sequence.residues[60..63], "GCT");
    assert_eq!(document.data.sequence.len(), 720);
    assert_eq!(
        app.notice.as_deref(),
        Some("Mutated document created: GFP demo (61GGT>GCT)")
    );
}

const COMPARISON_REFERENCE: &str = "ATGGCTAGCAAAGGAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGG";

/// Lectura con dos sustituciones y una deleción respecto a la referencia, con trazas sintéticas.
fn comparison_read() -> crate::analysis::sequencing::report::SequencingReadView {
    let mut bases: Vec<u8> = COMPARISON_REFERENCE.as_bytes()[8..56].to_vec();
    bases[10] = if bases[10] == b'A' { b'C' } else { b'A' };
    bases[30] = if bases[30] == b'G' { b'T' } else { b'G' };
    bases.remove(20);
    let (mut a, mut c, mut g, mut t) = (vec![20; bases.len() * 10], vec![], vec![], vec![]);
    c.clone_from(&a);
    g.clone_from(&a);
    t.clone_from(&a);
    let mut positions = Vec::new();
    for (i, base) in bases.iter().enumerate() {
        let centre = i * 10 + 5;
        positions.push(centre as f32);
        let channel = match base {
            b'A' => &mut a,
            b'C' => &mut c,
            b'G' => &mut g,
            _ => &mut t,
        };
        for (offset, height) in [(0, 900), (1, 600), (2, 250)] {
            channel[centre + offset] = height;
            channel[centre - offset] = height;
        }
    }
    crate::analysis::sequencing::report::SequencingReadView {
        name: "sanger_fwd".to_owned(),
        path: PathBuf::new(),
        sequence: String::from_utf8(bases.clone()).expect("ASCII"),
        quality: (0..bases.len()).map(|i| 20 + (i % 20) as u8).collect(),
        chromatogram: Some(crate::formats::abi::ChromatogramData {
            a,
            c,
            g,
            t,
            base_positions: positions,
        }),
    }
}

fn reference_document() -> Document {
    let mut sequence = crate::model::Sequence::new_empty(SeqKind::Dna);
    sequence.name = "GFP reference".to_owned();
    sequence.residues = COMPARISON_REFERENCE.to_owned();
    let mut document = Document::new(sequence);
    document.mark_saved();
    document
}

fn app_with_read_comparison() -> Salas {
    let read = comparison_read();
    let alignment = crate::analysis::sequencing::reference::align_read(
        &read.name,
        COMPARISON_REFERENCE,
        false,
        &read.sequence,
        &read.quality,
        true,
    );
    let reference = reference_document();
    let state = crate::ui::read_comparison_page::ReadComparisonState::new(
        reference.id,
        "GFP reference".to_owned(),
        vec![read],
        vec![alignment],
    );
    let mut app = Salas::for_tests();
    app.tabs = vec![
        Tab::sequence(reference),
        Tab::ReadComparison(Box::new(state)),
    ];
    app.active = 1;
    app
}

fn app_with_read_compare_dialog() -> Salas {
    let mut report = make_test_sequencing_report();
    report.reads = vec![comparison_read()];
    let mut app = Salas::for_tests();
    app.tabs = vec![
        Tab::sequence(reference_document()),
        Tab::SequencingResults(Box::new(SequencingResultsState::new(report))),
    ];
    app.active = 1;
    app.read_compare_dialog.open_for(1);
    app
}

#[test]
fn read_comparison_snapshot_light() {
    let mut harness = snapshot_harness_with(
        app_with_read_comparison(),
        egui::Theme::Light,
        egui::vec2(1280.0, 720.0),
        1.0,
    );
    harness.run();
    harness.snapshot("read_comparison_light_1280x720");
}

#[test]
fn read_comparison_snapshot_dark() {
    let mut harness = snapshot_harness_with(
        app_with_read_comparison(),
        egui::Theme::Dark,
        egui::vec2(1280.0, 720.0),
        1.0,
    );
    harness.run();
    harness.snapshot("read_comparison_dark_1280x720");
}

#[test]
fn read_compare_dialog_snapshot_light() {
    snapshot_compact(
        app_with_read_compare_dialog(),
        egui::Theme::Light,
        "read_compare_dialog_light_600x400",
    );
}

#[test]
fn read_compare_dialog_snapshot_dark() {
    snapshot_compact(
        app_with_read_compare_dialog(),
        egui::Theme::Dark,
        "read_compare_dialog_dark_600x400",
    );
}

#[test]
fn read_comparison_next_button_moves_the_selection() {
    let mut harness = snapshot_harness(app_with_read_comparison(), egui::Theme::Light);
    harness.run();
    let selected = |h: &Harness<'_, Salas>| match h.state().tabs.get(1) {
        Some(Tab::ReadComparison(state)) => (state.selected, state.reads[0].diffs.len()),
        _ => panic!("falta la comparación"),
    };
    assert_eq!(selected(&harness), (Some(0), 3));

    harness.get_by_label(tr!("Next", "Siguiente")).click();
    harness.run();
    assert_eq!(selected(&harness).0, Some(1));
}

#[test]
fn read_comparison_select_in_reference_activates_the_reference_base() {
    let mut harness = snapshot_harness(app_with_read_comparison(), egui::Theme::Light);
    harness.run();
    harness
        .get_by_label(tr!("Select in reference", "Seleccionar en la referencia"))
        .click();
    harness.run();
    harness.run();

    let app = harness.state();
    assert_eq!(app.active, 0);
    let Some(Tab::Sequence(document)) = app.tabs.first() else {
        panic!("falta la referencia");
    };
    assert_eq!(
        document.view.selection(document.data.sequence.len()),
        Some(Span { start: 18, len: 1 })
    );
}

#[test]
fn compare_dialog_starts_a_comparison_job_that_opens_a_tab() {
    let mut harness = snapshot_harness(app_with_read_compare_dialog(), egui::Theme::Light);
    harness.run();
    let label = trf!(
        "{} ({} bp)",
        "{} ({} pb)",
        "GFP reference",
        COMPARISON_REFERENCE.len()
    );
    harness.get_by_label(&label).click();
    harness.run();
    harness.get_by_label(tr!("Compare", "Comparar")).click();
    harness.run();

    super::tests::wait_until("la comparación no terminó", || {
        let done = harness
            .state()
            .tabs
            .iter()
            .any(|tab| matches!(tab, Tab::ReadComparison(_)));
        if !done {
            harness.step();
        }
        done
    });
    assert!(
        harness
            .state()
            .tabs
            .iter()
            .any(|tab| matches!(tab, Tab::ReadComparison(_)))
    );
}

fn contig_test_dna(len: usize, seed: u64) -> String {
    let mut s = seed;
    (0..len)
        .map(|_| {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(s >> 33) as usize % 4] as char
        })
        .collect()
}

/// Aplicación con una pestaña de secuenciación cuyas lecturas son `(nombre, secuencia)`.
fn app_with_reads(reads: &[(&str, String)]) -> Salas {
    let mut report = make_test_sequencing_report();
    report.reads = reads
        .iter()
        .map(
            |(name, sequence)| crate::analysis::sequencing::report::SequencingReadView {
                name: (*name).to_owned(),
                path: PathBuf::new(),
                sequence: sequence.clone(),
                quality: Vec::new(),
                chromatogram: None,
            },
        )
        .collect();
    let mut app = Salas::for_tests();
    app.tabs = vec![Tab::SequencingResults(Box::new(
        SequencingResultsState::new(report),
    ))];
    app.active = 0;
    app
}

fn overlapping_reads() -> Vec<(&'static str, String)> {
    let genome = contig_test_dna(200, 7);
    vec![
        ("a", genome[0..100].to_owned()),
        ("b", genome[50..150].to_owned()),
        ("c", genome[100..200].to_owned()),
    ]
}

#[test]
fn assembling_reads_opens_a_contig_document() {
    let mut app = app_with_reads(&overlapping_reads());
    app.open_contigs(0).expect("assembles");
    assert_eq!(app.tabs.len(), 2);
    assert_eq!(app.active, 1);
    let Tab::Sequence(document) = &app.tabs[1] else {
        panic!("se esperaba un documento");
    };
    assert_eq!(document.data.sequence.name, "Contig 1");
    assert_eq!(document.data.sequence.len(), 200);
    assert_eq!(document.data.sequence.topology, Topology::Linear);
}

#[test]
fn each_read_becomes_a_feature_of_the_contig() {
    let mut app = app_with_reads(&overlapping_reads());
    app.open_contigs(0).expect("assembles");
    let Tab::Sequence(document) = &app.tabs[1] else {
        panic!("se esperaba un documento");
    };
    let features = &document.data.sequence.features;
    let spans: Vec<_> = features
        .iter()
        .map(|f| (f.name.as_str(), f.kind.as_str(), f.ranges[0].clone()))
        .collect();
    assert_eq!(
        spans,
        [
            ("a", "misc_feature", 0..100),
            ("b", "misc_feature", 50..150),
            ("c", "misc_feature", 100..200)
        ]
    );
}

#[test]
fn reads_that_do_not_overlap_are_reported_in_the_notice() {
    let mut reads = overlapping_reads();
    reads.push(("lonely", contig_test_dna(100, 99)));
    let mut app = app_with_reads(&reads);
    app.open_contigs(0).expect("assembles");
    assert_eq!(app.tabs.len(), 2, "la lectura suelta no abre documento");
    let notice = app.notice.expect("aviso");
    assert!(notice.contains("1 contig opened"), "{notice}");
    assert!(notice.contains("1 read does not overlap"), "{notice}");
}

#[test]
fn assembling_without_overlaps_reports_the_error_and_opens_nothing() {
    let mut app = app_with_reads(&[
        ("a", contig_test_dna(100, 1)),
        ("b", contig_test_dna(100, 2)),
        ("c", contig_test_dna(100, 3)),
    ]);
    assert!(app.open_contigs(0).is_err());
    assert_eq!(app.tabs.len(), 1);
}

#[test]
fn the_panel_lists_each_collection_once() {
    use crate::ui::commands::HomeAction;
    let mut app = Salas::for_tests();
    for name in ["Alpha", "Beta"] {
        let mut document = Document::new(crate::model::Sequence::new_empty(SeqKind::Dna));
        document.data.sequence.name = name.to_owned();
        document.view.collections = vec!["Shared".to_owned()];
        app.tabs.push(Tab::sequence(document));
    }
    app.active = 1;
    let mut harness = Harness::builder()
        .with_context_setup(|ctx| {
            fonts::setup(ctx);
            theme::setup_text_styles(ctx);
        })
        .build_ui(|ui| {
            let mut action = HomeAction::None;
            crate::ui::home::collections_section(ui, &app, &mut action);
        });
    harness.run();
    assert_eq!(harness.query_all_by_label_contains("Shared (2)").count(), 1);
}

mod project_tree_tests {
    use super::*;
    use crate::ui::commands::HomeAction;
    use crate::ui::home::{FileKind, file_look, project_panel};
    use std::cell::RefCell;

    fn tree_dir(label: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!(
            "salas-tree-{label}-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.as_nanos())
                .unwrap_or(0)
        ));
        std::fs::create_dir_all(dir.join("sub")).unwrap();
        std::fs::write(dir.join("sub").join("inner.fa"), ">x\nACGT\n").unwrap();
        std::fs::write(dir.join("top.gb"), "").unwrap();
        dir
    }

    fn app_for(dir: &std::path::Path) -> RefCell<Salas> {
        let mut app = Salas::for_tests();
        app.project_folder = Some(dir.to_path_buf());
        app.project_files = read_project_files(dir).unwrap();
        RefCell::new(app)
    }

    /// Dibuja el panel; aplica `LoadFolder` como lo hace la app y guarda las demás acciones.
    fn make_harness<'a>(
        app: &'a RefCell<Salas>,
        seen: &'a RefCell<Vec<HomeAction>>,
    ) -> Harness<'a> {
        Harness::builder()
            .with_context_setup(|ctx| {
                fonts::setup(ctx);
                theme::setup_text_styles(ctx);
            })
            .build_ui(move |ui| {
                let mut action = HomeAction::None;
                project_panel(ui, &app.borrow(), &mut action);
                match action {
                    HomeAction::None => {}
                    HomeAction::LoadFolder(path) => {
                        let files = read_project_files(&path).unwrap();
                        app.borrow_mut().project_tree.insert(path, files);
                    }
                    other => seen.borrow_mut().push(other),
                }
            })
    }

    #[test]
    fn file_look_covers_known_extensions() {
        let kind = |name: &str| file_look(std::path::Path::new(name), false).1;
        assert_eq!(kind("a.GB"), FileKind::Annotated);
        assert_eq!(kind("a.dna"), FileKind::Annotated);
        assert_eq!(kind("a.embl"), FileKind::Annotated);
        assert_eq!(kind("a.fasta"), FileKind::Sequence);
        assert_eq!(kind("reads.fastq.gz"), FileKind::Sequence);
        assert_eq!(kind("a.gff3"), FileKind::Track);
        assert_eq!(kind("trace.AB1"), FileKind::Track);
        assert_eq!(kind("s.grsx"), FileKind::Session);
        assert_eq!(kind("notes.txt"), FileKind::Other);
        assert_eq!(kind("noext"), FileKind::Other);
        assert_eq!(kind("x.gz"), FileKind::Other);
        assert_eq!(
            file_look(std::path::Path::new("d"), true).1,
            FileKind::Folder
        );
    }

    #[test]
    fn folder_tree_expands_lazily() {
        let dir = tree_dir("lazy");
        let app = app_for(&dir);
        let seen = RefCell::new(Vec::new());
        let mut harness = make_harness(&app, &seen);
        harness.run();
        assert!(app.borrow().project_tree.is_empty());
        assert!(harness.query_by_label("inner.fa").is_none());

        harness.get_by_label("sub, folder, collapsed").click();
        harness.run();
        harness.run();
        assert!(harness.query_by_label("inner.fa").is_some());
        assert!(harness.query_by_label("sub, folder, expanded").is_some());
        drop(harness);
        assert!(app.borrow().project_tree.contains_key(&dir.join("sub")));
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn folder_click_toggles_and_double_click_sets_root() {
        let dir = tree_dir("click");
        let app = app_for(&dir);
        let seen = RefCell::new(Vec::new());
        let mut harness = make_harness(&app, &seen);
        harness.run();

        harness.get_by_label("sub, folder, collapsed").click();
        harness.run();
        harness.run();
        harness.get_by_label("sub, folder, expanded").click();
        harness.run();
        assert!(harness.query_by_label("sub, folder, collapsed").is_some());
        assert!(seen.borrow().is_empty());

        drop(harness);

        // Harness nuevo: sin clics previos que cuenten para el doble clic. Los
        // pasos del harness duran más que el umbral real, así que se amplía.
        let mut harness = make_harness(&app, &seen);
        harness
            .ctx
            .options_mut(|o| o.input_options.max_double_click_delay = 10.0);
        harness.run();
        harness.get_by_label("sub, folder, collapsed").click();
        harness.step();
        harness
            .query_by_label("sub, folder, collapsed")
            .or_else(|| harness.query_by_label("sub, folder, expanded"))
            .unwrap()
            .click();
        harness.run();
        assert_eq!(
            *seen.borrow(),
            vec![HomeAction::OpenRecentProject(dir.join("sub"))]
        );
        drop(harness);

        seen.borrow_mut().clear();
        let mut harness = make_harness(&app, &seen);
        harness
            .ctx
            .options_mut(|o| o.input_options.max_double_click_delay = 10.0);
        harness.run();
        harness.get_by_label("top.gb").click();
        harness.step();
        harness.get_by_label("top.gb").click();
        harness.run();
        assert_eq!(
            *seen.borrow(),
            vec![HomeAction::OpenRecentFile(dir.join("top.gb"))]
        );
        drop(harness);
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn filter_matches_loaded_entries() {
        let dir = tree_dir("filter");
        let app = app_for(&dir);
        let seen = RefCell::new(Vec::new());
        let mut harness = make_harness(&app, &seen);
        harness.run();

        // Sin cargar `sub`, el filtro no ve `inner.fa`.
        harness
            .get_by_role(egui::accesskit::Role::TextInput)
            .click();
        harness
            .get_by_role(egui::accesskit::Role::TextInput)
            .type_text("inner");
        harness.run();
        assert!(harness.query_by_label("inner.fa").is_none());

        // Cargada la carpeta, aparece aunque esté plegada.
        let sub = dir.join("sub");
        let files = read_project_files(&sub).unwrap();
        app.borrow_mut().project_tree.insert(sub, files);
        harness.run();
        assert!(harness.query_by_label("inner.fa").is_some());
        assert!(harness.query_by_label("top.gb").is_none());
        drop(harness);
        std::fs::remove_dir_all(dir).unwrap();
    }
}
