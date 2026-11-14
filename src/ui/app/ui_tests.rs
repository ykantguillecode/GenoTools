use super::*;

use crate::model::{DocumentData, Strand, Topology, single_range};
use crate::ui::{fonts, theme};
use eframe::egui;
use egui_kittest::Harness;

const WINDOW_SIZE: egui::Vec2 = egui::vec2(900.0, 600.0);

fn snapshot_harness(app: GeneRs, mode: egui::Theme) -> Harness<'static, GeneRs> {
    snapshot_harness_with(app, mode, WINDOW_SIZE, 1.0)
}

fn snapshot_harness_with(
    app: GeneRs,
    mode: egui::Theme,
    size: egui::Vec2,
    pixels_per_point: f32,
) -> Harness<'static, GeneRs> {
    Harness::builder()
        .with_size(size)
        .with_pixels_per_point(pixels_per_point)
        .with_theme(mode)
        .with_os(egui::os::OperatingSystem::Nix)
        .with_accessibility_check(false)
        .with_max_steps(64)
        .with_context_setup(|ctx| {
            fonts::setup(ctx);
            theme::setup_text_styles(ctx);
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
            ranges: single_range(760..860),
            qualifiers: Vec::new(),
        },
    ];

    let mut document = Document::from_data(DocumentData::new(sequence));
    document.view.tab = tab;
    // Evita que el autoguardado programado compita con el frame del snapshot.
    document.mark_saved();
    document
}

fn app_with_document(tab: DocTab) -> GeneRs {
    let mut app = GeneRs::for_tests();
    app.tabs = vec![Tab::sequence(demo_document(tab))];
    app.active = 0;
    app
}

#[test]
fn home_snapshot_light() {
    let mut harness = snapshot_harness(GeneRs::for_tests(), egui::Theme::Light);
    harness.run();
    harness.snapshot("home_empty_light");
}

#[test]
fn new_sequence_snapshot_dark() {
    let mut app = GeneRs::for_tests();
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
        GeneRs::for_tests(),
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
        let mut harness = snapshot_harness_with(GeneRs::for_tests(), theme, size, pixels_per_point);
        harness.run();
        harness.snapshot(name);
        snapshot_results.extend_harness(&mut harness);
    }

    drop(snapshot_results);
}

#[test]
fn home_folder_compact_snapshot_light() {
    let mut app = GeneRs::for_tests();
    app.project_folder = Some(PathBuf::from("/tmp/genoma"));
    app.project_files = vec![
        PathBuf::from("/tmp/genoma/plasmido.gb"),
        PathBuf::from("/tmp/genoma/lecturas.fa"),
        PathBuf::from("/tmp/genoma/sesion.grsx"),
    ];

    let mut harness = snapshot_harness_with(app, egui::Theme::Light, egui::vec2(600.0, 400.0), 1.0);
    harness.run();
    harness.snapshot("home_folder_compact_light_600x400");
}

#[test]
fn home_hidpi_snapshot_dark() {
    let mut harness =
        snapshot_harness_with(GeneRs::for_tests(), egui::Theme::Dark, WINDOW_SIZE, 1.5);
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
            document.view.selection(),
            Some((0, document.data.sequence.len() - 1))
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
fn ui_frame_does_not_rescan_project_or_rebuild_sequence_cache() {
    let mut app = app_with_document(DocTab::Map);
    app.project_folder = Some(PathBuf::from("/gene-rs-missing-project-folder"));
    app.project_files = vec![PathBuf::from("kept.fa")];
    app.refresh_sequence_doc_infos();
    let cache = Arc::clone(&app.sequence_doc_infos);

    let mut harness = snapshot_harness(app, egui::Theme::Dark);
    harness.run();

    let state = harness.state();
    assert_eq!(state.project_files, vec![PathBuf::from("kept.fa")]);
    assert!(
        Arc::ptr_eq(&cache, &state.sequence_doc_infos),
        "el frame no debe reconstruir la cache de secuencias"
    );
}
