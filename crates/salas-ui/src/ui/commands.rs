//! Registro único de comandos de menú y atajos globales.
//!
//! Cada comando declara su etiqueta, atajo, condición de habilitado, estado
//! de check y acción. Así el menú, el título de la acción y el manejador de
//! teclado no pueden divergir.

use eframe::egui::{Context, ImageSource, KeyboardShortcut};

use crate::model::SeqKind;
use crate::ui::doc_tabs::DocTab;
use crate::ui::help_window::HelpPage;
use crate::ui::icons;
use crate::ui::shortcuts;
use crate::ui::titlebar::Menu;
use std::path::PathBuf;

/// Lo que los menús necesitan saber del estado de la aplicación.
#[derive(Default)]
pub struct MenuState<'a> {
    pub has_doc: bool,
    pub can_undo: bool,
    pub can_redo: bool,
    pub has_selection: bool,
    pub tab: Option<DocTab>,
    pub tabs: &'a [String],
    pub active: usize,
    pub has_session_path: bool,
    pub sequence_docs: usize,
    /// Pestañas de análisis de secuenciación abiertas.
    pub read_tabs: usize,
    /// Otros documentos nucleotídicos abiertos además del activo.
    pub other_nucleotide_docs: usize,
    pub pcr_panel_open: bool,
    pub gel_panel_open: bool,
    pub info_panel_open: bool,
    pub common_features_open: bool,
    pub project_panel_open: bool,
    pub circular: bool,
    pub nucleotide: bool,
    /// Hay cursor o selección desde donde fijar el origen.
    pub has_origin_target: bool,
}

/// Lo que una pulsación, un menú o un atajo pide a la aplicación: un comando
/// del registro o una acción con datos.
#[derive(Debug, PartialEq)]
pub enum HomeAction {
    None,
    Command(Command),
    OpenHelp(HelpPage),
    CreateSequence(SeqKind),
    OpenRecentFile(PathBuf),
    OpenRecentProject(PathBuf),
    OpenRecentSession(PathBuf),
    RemoveRecentSession(PathBuf),
    RefreshProjectFiles,
    /// Lee el contenido de una subcarpeta recién desplegada en el explorador.
    LoadFolder(PathBuf),
    SelectTab(usize),
    CloseTab(usize),
    /// El documento activo entra en la colección (se crea si no existe).
    AddToCollection(String),
    RemoveFromCollection(String),
    /// Texto pegado fuera de la vista Secuencia (allí lo lee `edit_input`).
    Paste(String),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Command {
    // Archivo
    NewSequence,
    OpenFile,
    OpenFolder,
    OpenSession,
    SaveSession,
    SaveSessionAs,
    SaveAll,
    Export,
    OpenSettings,
    CloseTab,
    Quit,

    // Editar
    Undo,
    Redo,
    Cut,
    Copy,
    Paste,
    SelectAll,
    Find,

    // Documento
    DuplicateDocument,
    OpenSelection,
    CreateVersionedCopy,
    SaveVersionedCopy,
    GenerateReport,
    Print,

    // Ver
    ShowMap,
    ShowSequence,
    ShowFeatures,
    ShowEnzymes,
    ShowPrimers,
    ShowStructure,
    TogglePcrPanel,
    ToggleGelPanel,
    ToggleInfoPanel,
    ToggleCommonFeatures,
    ToggleProjectPanel,
    ResetZoom,

    // Análisis
    OpenAssembly,
    OpenRestrictionCloning,
    OpenGoldenGate,
    OpenRecombination,
    OpenMutagenesis,
    MakeProteinDocument,
    MakeProteinDocumentReverse,
    CheckReadingFrames,
    OpenReverseTranslate,
    OpenCodonTools,
    SetOrigin,
    ReverseComplementDocument,
    CreateFeature,
    OpenAlignmentDialog,
    AnnealOligos,
    OpenCrispr,
    ScanCommonFeatures,
    OpenFeatureLibrary,
    OpenSequencingDialog,
    OpenContigAssembly,
    OpenAlignmentFile,
    AlignCdna,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MenuEntry {
    Command(Command),
    Separator,
}

use Command::*;
use MenuEntry::{Command as Cmd, Separator};

pub const FILE_MENU: &[MenuEntry] = &[
    Cmd(NewSequence),
    Cmd(OpenFile),
    Cmd(OpenFolder),
    Cmd(OpenSession),
    Separator,
    Cmd(SaveSession),
    Cmd(SaveSessionAs),
    Cmd(SaveAll),
    Separator,
    Cmd(Export),
    Cmd(CreateVersionedCopy),
    Cmd(SaveVersionedCopy),
    Cmd(GenerateReport),
    Cmd(Print),
    Separator,
    Cmd(OpenSettings),
    Separator,
    Cmd(CloseTab),
    Cmd(Quit),
];

pub const EDIT_MENU: &[MenuEntry] = &[
    Cmd(Undo),
    Cmd(Redo),
    Separator,
    Cmd(Cut),
    Cmd(Copy),
    Cmd(Paste),
    Cmd(SelectAll),
    Separator,
    Cmd(Find),
    Separator,
    Cmd(DuplicateDocument),
    Cmd(OpenSelection),
];

pub const VIEW_MENU: &[MenuEntry] = &[
    Cmd(ShowMap),
    Cmd(ShowSequence),
    Cmd(ShowFeatures),
    Cmd(ShowEnzymes),
    Cmd(ShowPrimers),
    Cmd(ShowStructure),
    Separator,
    Cmd(ToggleProjectPanel),
    Cmd(TogglePcrPanel),
    Cmd(ToggleGelPanel),
    Cmd(ToggleInfoPanel),
    Separator,
    Cmd(ResetZoom),
];

pub const FEATURES_MENU: &[MenuEntry] = &[
    Cmd(ScanCommonFeatures),
    Cmd(OpenFeatureLibrary),
    Cmd(ToggleCommonFeatures),
    Separator,
    Cmd(CreateFeature),
];

pub const ACTIONS_MENU: &[MenuEntry] = &[
    Cmd(OpenAssembly),
    Cmd(OpenRestrictionCloning),
    Cmd(OpenGoldenGate),
    Cmd(OpenRecombination),
    Cmd(AnnealOligos),
    Separator,
    Cmd(OpenMutagenesis),
    Cmd(SetOrigin),
    Cmd(ReverseComplementDocument),
    Separator,
    Cmd(MakeProteinDocument),
    Cmd(MakeProteinDocumentReverse),
    Cmd(CheckReadingFrames),
    Cmd(OpenReverseTranslate),
    Cmd(OpenCodonTools),
    Separator,
    Cmd(OpenCrispr),
    Cmd(AlignCdna),
];

pub const TOOLS_MENU: &[MenuEntry] = &[
    Cmd(OpenAlignmentDialog),
    Cmd(OpenAlignmentFile),
    Separator,
    Cmd(OpenSequencingDialog),
    Cmd(OpenContigAssembly),
];

/// Menús que se rellenan desde el registro, en el orden de la barra de título.
pub(crate) const MENU_ENTRIES: [(Menu, &[MenuEntry]); 6] = [
    (Menu::File, FILE_MENU),
    (Menu::Edit, EDIT_MENU),
    (Menu::View, VIEW_MENU),
    (Menu::Features, FEATURES_MENU),
    (Menu::Actions, ACTIONS_MENU),
    (Menu::Tools, TOOLS_MENU),
];

/// Todos los comandos de los menús, en orden.
pub fn menu_commands() -> impl Iterator<Item = Command> {
    MENU_ENTRIES
        .into_iter()
        .flat_map(|(_, entries)| entries.iter())
        .filter_map(|entry| match entry {
            MenuEntry::Command(command) => Some(*command),
            MenuEntry::Separator => None,
        })
}

/// Iconos de la barra superior; Ajustes va aparte, a la derecha.
pub const TOOLBAR: &[MenuEntry] = &[
    Cmd(NewSequence),
    Cmd(OpenFile),
    Cmd(SaveSession),
    Separator,
    Cmd(Undo),
    Cmd(Redo),
    Separator,
    Cmd(Find),
    Separator,
    Cmd(ShowEnzymes),
    Cmd(TogglePcrPanel),
    Cmd(ShowPrimers),
    Cmd(OpenAlignmentDialog),
    Cmd(OpenAssembly),
    Cmd(OpenSequencingDialog),
];

impl Command {
    pub fn label(self) -> &'static str {
        match self {
            NewSequence => tr!("New sequence", "Nueva secuencia"),
            OpenFile => tr!("Open file…", "Abrir archivo…"),
            OpenFolder => tr!("Open folder…", "Abrir carpeta…"),
            OpenSession => tr!("Open session…", "Abrir sesión…"),
            SaveSession => tr!("Save session", "Guardar sesión"),
            SaveSessionAs => tr!("Save session as…", "Guardar sesión como…"),
            SaveAll => tr!("Save all", "Guardar todo"),
            Export => tr!("Export sequence…", "Exportar secuencia…"),
            OpenSettings => tr!("Settings…", "Ajustes…"),
            CloseTab => tr!("Close tab", "Cerrar pestaña"),
            Quit => tr!("Quit", "Salir"),
            Undo => tr!("Undo", "Deshacer"),
            Redo => tr!("Redo", "Rehacer"),
            Cut => tr!("Cut", "Cortar"),
            Copy => tr!("Copy", "Copiar"),
            Paste => tr!("Paste", "Pegar"),
            SelectAll => tr!("Select all", "Seleccionar todo"),
            Find => tr!("Find…", "Buscar…"),
            DuplicateDocument => tr!("Duplicate document", "Duplicar documento"),
            OpenSelection => tr!(
                "Open selection in new tab",
                "Abrir selección en pestaña nueva"
            ),
            CreateVersionedCopy => tr!("Create versioned copy", "Crear copia versionada"),
            SaveVersionedCopy => tr!("Save versioned copy…", "Guardar copia versionada…"),
            GenerateReport => tr!("Generate report…", "Generar informe…"),
            Print => tr!("Print…", "Imprimir…"),
            ShowMap => tr!("Map", "Mapa"),
            ShowSequence => tr!("Sequence", "Secuencia"),
            ShowFeatures => tr!("Features", "Features"),
            ShowEnzymes => tr!("Enzymes", "Enzimas"),
            ShowPrimers => tr!("Primers", "Primers"),
            ShowStructure => tr!("Secondary structure", "Estructura secundaria"),
            TogglePcrPanel => tr!("PCR panel", "Panel de PCR"),
            ToggleGelPanel => tr!("Gel panel", "Panel de gel"),
            ToggleInfoPanel => tr!("Info panel", "Panel de información"),
            ToggleCommonFeatures => tr!("Common features panel", "Features comunes"),
            ToggleProjectPanel => tr!("Project panel", "Panel de proyecto"),
            ResetZoom => tr!("Reset zoom", "Restablecer zoom"),
            OpenAssembly => tr!("Overlap PCR assembly…", "PCR por solapamiento…"),
            OpenRestrictionCloning => tr!("Restriction cloning…", "Clonación por restricción…"),
            OpenGoldenGate => tr!("Golden Gate…", "Golden Gate…"),
            OpenRecombination => tr!("Gateway, TA/GC, TOPO…", "Gateway, TA/GC, TOPO…"),
            OpenMutagenesis => tr!("Site-directed mutagenesis…", "Mutagénesis dirigida…"),
            MakeProteinDocument => tr!("Make protein document", "Crear documento de proteína"),
            MakeProteinDocumentReverse => tr!(
                "Make protein document (reverse strand)",
                "Crear documento de proteína (hebra inversa)"
            ),
            CheckReadingFrames => tr!("Check reading frames…", "Comprobar marcos de lectura…"),
            OpenReverseTranslate => tr!("Reverse translate…", "Traducción inversa…"),
            OpenCodonTools => tr!("Codon tools…", "Herramientas de codones…"),
            CreateFeature => tr!("Create feature here…", "Crear feature aquí…"),
            SetOrigin => tr!("Set origin here", "Fijar origen aquí"),
            ReverseComplementDocument => tr!(
                "Reverse complement document",
                "Complemento inverso del documento"
            ),
            OpenAlignmentDialog => tr!("Align sequences…", "Alinear secuencias…"),
            AnnealOligos => tr!("Anneal two oligos…", "Anillar dos oligos…"),
            OpenCrispr => tr!("CRISPR guides…", "Guías CRISPR…"),
            ScanCommonFeatures => tr!("Detect common features", "Buscar features comunes"),
            OpenFeatureLibrary => tr!("Feature library…", "Biblioteca de features…"),
            OpenAlignmentFile => tr!("Open alignment file…", "Abrir archivo de alineamiento…"),
            OpenSequencingDialog => tr!(
                "Analyze sequencing (FASTQ/ABI)…",
                "Analizar secuenciación (FASTQ/ABI)…"
            ),
            OpenContigAssembly => tr!("Assemble contigs…", "Ensamblar contigs…"),
            AlignCdna => tr!("Align cDNA to genomic…", "Alinear cDNA a genómico…"),
        }
    }

    /// Icono de los comandos que aparecen en la barra superior.
    pub fn icon(self) -> Option<ImageSource<'static>> {
        Some(match self {
            NewSequence => icons::new(),
            OpenFile => icons::open(),
            SaveSession => icons::save(),
            Undo => icons::undo(),
            Redo => icons::redo(),
            Find => icons::search(),
            ShowEnzymes => icons::enzymes(),
            TogglePcrPanel => icons::pcr(),
            ShowPrimers => icons::primer(),
            OpenAlignmentDialog => icons::align(),
            OpenAssembly => icons::assembly(),
            OpenSequencingDialog => icons::sequencing(),
            OpenSettings => icons::settings(),
            _ => return None,
        })
    }

    pub fn shortcut(self) -> Option<KeyboardShortcut> {
        match self {
            NewSequence => Some(shortcuts::NEW),
            OpenFile => Some(shortcuts::OPEN),
            SaveSession => Some(shortcuts::SAVE),
            SaveSessionAs => Some(shortcuts::SAVE_AS),
            Export => Some(shortcuts::EXPORT),
            Print => Some(shortcuts::PRINT),
            OpenSettings => Some(shortcuts::SETTINGS),
            CloseTab => Some(shortcuts::CLOSE_TAB),
            Quit => Some(shortcuts::QUIT),
            Undo => Some(shortcuts::UNDO),
            Redo => Some(shortcuts::REDO),
            Cut => Some(shortcuts::CUT),
            Copy => Some(shortcuts::COPY),
            Paste => Some(shortcuts::PASTE),
            SelectAll => Some(shortcuts::SELECT_ALL),
            Find => Some(shortcuts::FIND),
            ShowMap => Some(shortcuts::VIEW_MAP),
            ShowSequence => Some(shortcuts::VIEW_SEQUENCE),
            ShowFeatures => Some(shortcuts::VIEW_FEATURES),
            ShowEnzymes => Some(shortcuts::VIEW_ENZYMES),
            ShowPrimers => Some(shortcuts::VIEW_PRIMERS),
            ShowStructure => Some(shortcuts::VIEW_STRUCTURE),
            _ => None,
        }
    }

    /// Segundo atajo que también muestra el menú.
    pub fn alt_shortcut(self) -> Option<KeyboardShortcut> {
        match self {
            Redo => Some(shortcuts::REDO_ALT),
            _ => None,
        }
    }

    pub fn enabled(self, st: &MenuState<'_>) -> bool {
        let can_save = st.sequence_docs >= 1;

        match self {
            NewSequence | OpenFile | OpenFolder | OpenSession | OpenSettings | Quit => true,
            SaveSession | SaveSessionAs | SaveAll => can_save,
            Export | ResetZoom => st.has_doc,
            CloseTab => st.active != 0,
            Undo => st.can_undo,
            Redo => st.can_redo,
            Cut | Copy => st.has_selection,
            Paste => st.has_doc,
            SelectAll | Find => st.has_doc,
            DuplicateDocument | CreateVersionedCopy | GenerateReport | ShowMap | ShowSequence
            | ShowFeatures | ShowEnzymes | ShowPrimers | TogglePcrPanel | ToggleGelPanel
            | ToggleInfoPanel => st.has_doc,
            OpenSelection | OpenMutagenesis | CreateFeature => st.has_selection,
            OpenReverseTranslate => st.has_doc && !st.nucleotide,
            OpenCodonTools => st.has_selection && st.nucleotide,
            SetOrigin => st.circular && st.nucleotide && st.has_origin_target,
            Print
            | ReverseComplementDocument
            | MakeProteinDocument
            | MakeProteinDocumentReverse
            | CheckReadingFrames
            | OpenCrispr
            | ShowStructure => st.has_doc && st.nucleotide,
            SaveVersionedCopy => st.has_session_path,
            ToggleCommonFeatures | ScanCommonFeatures | OpenFeatureLibrary => st.has_doc,
            ToggleProjectPanel => true,
            OpenAssembly | OpenRestrictionCloning | OpenGoldenGate | OpenRecombination => {
                st.sequence_docs >= 2
            }
            OpenAlignmentDialog => st.sequence_docs >= 1,
            OpenContigAssembly => st.read_tabs >= 1,
            AlignCdna => st.has_doc && st.nucleotide && st.other_nucleotide_docs >= 1,
            OpenSequencingDialog | OpenAlignmentFile | AnnealOligos => true,
        }
    }

    /// Pestaña del documento que abre un comando `Show*`.
    pub fn doc_tab(self) -> Option<DocTab> {
        match self {
            ShowMap => Some(DocTab::Map),
            ShowSequence => Some(DocTab::Sequence),
            ShowFeatures => Some(DocTab::Features),
            ShowEnzymes => Some(DocTab::Enzymes),
            ShowPrimers => Some(DocTab::Primers),
            ShowStructure => Some(DocTab::Structure),
            _ => None,
        }
    }

    /// Estado de check para comandos conmutables o de pestaña.
    pub fn selected(self, st: &MenuState<'_>) -> Option<bool> {
        match self {
            ShowMap | ShowSequence | ShowFeatures | ShowEnzymes | ShowPrimers | ShowStructure => {
                Some(st.tab.is_some() && st.tab == self.doc_tab())
            }
            TogglePcrPanel => Some(st.pcr_panel_open),
            ToggleGelPanel => Some(st.gel_panel_open),
            ToggleInfoPanel => Some(st.info_panel_open),
            ToggleCommonFeatures => Some(st.common_features_open),
            ToggleProjectPanel => Some(st.project_panel_open),
            _ => None,
        }
    }

    /// `CloseTab` fija la pestaña al pulsar: el panel puede cambiar la activa antes de ejecutarse.
    pub fn action(self, st: &MenuState<'_>) -> HomeAction {
        match self {
            CloseTab => HomeAction::CloseTab(st.active),
            command => HomeAction::Command(command),
        }
    }
}

/// Atajos globales, resueltos desde el mismo registro que los menús.
///
/// Los alias con Alt de versiones anteriores se comprueban antes que sus
/// equivalentes genéricos porque `consume_shortcut` ignora modificadores
/// sobrantes.
pub fn shortcut_action(ctx: &Context, st: &MenuState<'_>, typing: bool) -> Option<HomeAction> {
    if shortcuts::modal_open(ctx) {
        return None;
    }

    let save_as = shortcuts::consume(ctx, shortcuts::SAVE_SESSION_AS)
        || shortcuts::consume(ctx, shortcuts::SAVE_AS);

    if save_as && SaveSessionAs.enabled(st) {
        return Some(SaveSessionAs.action(st));
    }

    let save = !save_as
        && (shortcuts::consume(ctx, shortcuts::SAVE_SESSION)
            || shortcuts::consume(ctx, shortcuts::SAVE));

    if save && SaveSession.enabled(st) {
        return Some(SaveSession.action(st));
    }

    // Los de edición se atienden más abajo, en su orden propio.
    for command in menu_commands() {
        if matches!(
            command,
            SaveSession | SaveSessionAs | Undo | Redo | Cut | Copy | Paste | SelectAll
        ) || !command.enabled(st)
            || (command == Find && typing)
        {
            continue;
        }

        if let Some(shortcut) = command.shortcut()
            && shortcuts::consume(ctx, shortcut)
        {
            return Some(command.action(st));
        }
    }

    // En la vista Secuencia, `edit_input` y `sequence_page` ya leen estas
    // teclas; aquí solo se atienden en las demás vistas para no duplicar.
    if typing || st.tab == Some(DocTab::Sequence) {
        return None;
    }

    // Rehacer (con Mayús) antes que Deshacer: `consume` ignora modificadores sobrantes.
    if (shortcuts::consume(ctx, shortcuts::REDO_ALT) || shortcuts::consume(ctx, shortcuts::REDO))
        && Redo.enabled(st)
    {
        return Some(Redo.action(st));
    }

    if shortcuts::consume(ctx, shortcuts::UNDO) && Undo.enabled(st) {
        return Some(Undo.action(st));
    }

    // En Linux/Windows Ctrl+C llega como `Event::Copy`, sin evento de tecla.
    let copy = shortcuts::consume(ctx, shortcuts::COPY)
        || ctx.input_mut(|input| {
            let before = input.events.len();
            input
                .events
                .retain(|event| !matches!(event, eframe::egui::Event::Copy));
            input.events.len() != before
        });

    if copy && Copy.enabled(st) {
        return Some(Copy.action(st));
    }

    let cut = shortcuts::consume(ctx, shortcuts::CUT)
        || ctx.input_mut(|input| {
            let before = input.events.len();
            input
                .events
                .retain(|event| !matches!(event, eframe::egui::Event::Cut));
            input.events.len() != before
        });

    if cut && Cut.enabled(st) {
        return Some(Cut.action(st));
    }

    // El texto llega solo como `Event::Paste`; el comando del menú lo pide con `RequestPaste`.
    let pasted = ctx.input_mut(|input| {
        let mut text = None;
        input.events.retain(|event| match event {
            eframe::egui::Event::Paste(t) => {
                text = Some(t.clone());
                false
            }
            _ => true,
        });
        text
    });

    if let Some(text) = pasted
        && Paste.enabled(st)
    {
        return Some(HomeAction::Paste(text));
    }

    if shortcuts::consume(ctx, shortcuts::SELECT_ALL) && SelectAll.enabled(st) {
        return Some(SelectAll.action(st));
    }

    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::i18n::{self, Lang};
    use std::collections::HashSet;

    fn all_entries() -> impl Iterator<Item = MenuEntry> {
        MENU_ENTRIES
            .into_iter()
            .flat_map(|(_, entries)| entries.iter().copied())
    }

    #[test]
    fn menu_labels_are_unique() {
        for lang in Lang::ALL {
            i18n::set_lang(lang);
            let mut labels = HashSet::new();

            for entry in all_entries() {
                if let MenuEntry::Command(command) = entry {
                    assert!(
                        labels.insert(command.label()),
                        "comando duplicado en los menús: {}",
                        command.label()
                    );
                }
            }
        }
    }

    #[test]
    fn toolbar_commands_have_icons_and_a_menu_entry() {
        for entry in TOOLBAR.iter().chain(&[Cmd(OpenSettings)]) {
            if let MenuEntry::Command(command) = entry {
                assert!(command.icon().is_some(), "{command:?} sin icono");
                assert!(all_entries().any(|e| e == *entry), "{command:?} sin menú");
            }
        }
    }

    #[test]
    fn menu_shortcuts_are_unique() {
        let mut shortcuts = HashSet::new();

        for entry in all_entries() {
            if let MenuEntry::Command(command) = entry
                && let Some(shortcut) = command.shortcut()
            {
                assert!(
                    shortcuts.insert(shortcut),
                    "atajo duplicado en los menús: {}",
                    command.label()
                );
            }
        }
    }

    #[test]
    fn contig_assembly_needs_a_sequencing_tab() {
        let mut st = state(false, None);
        assert!(!OpenContigAssembly.enabled(&st));
        st.read_tabs = 1;
        assert!(OpenContigAssembly.enabled(&st));
    }

    #[test]
    fn the_command_needs_a_second_document() {
        let mut st = MenuState {
            has_doc: true,
            sequence_docs: 1,
            nucleotide: true,
            ..Default::default()
        };
        assert!(!AlignCdna.enabled(&st));
        st.other_nucleotide_docs = 1;
        assert!(AlignCdna.enabled(&st));
        st.nucleotide = false;
        assert!(!AlignCdna.enabled(&st));
    }

    #[test]
    fn common_feature_commands_need_an_active_document() {
        let st = MenuState {
            sequence_docs: 1,
            ..Default::default()
        };

        for command in [ToggleCommonFeatures, ScanCommonFeatures, OpenFeatureLibrary] {
            assert!(!command.enabled(&st), "{command:?}");
        }
        assert!(OpenAlignmentDialog.enabled(&st));
    }

    #[test]
    fn print_is_disabled_without_a_document() {
        let mut st = MenuState {
            has_doc: true,
            nucleotide: true,
            ..Default::default()
        };
        assert!(Print.enabled(&st));
        st.has_doc = false;
        assert!(!Print.enabled(&st));
    }

    #[test]
    fn document_commands_need_a_suitable_document() {
        let mut st = MenuState {
            has_doc: true,
            sequence_docs: 1,
            circular: true,
            nucleotide: true,
            has_origin_target: true,
            ..Default::default()
        };
        assert!(SetOrigin.enabled(&st) && ReverseComplementDocument.enabled(&st));
        st.has_origin_target = false;
        assert!(!SetOrigin.enabled(&st));
        st.has_origin_target = true;
        st.circular = false;
        assert!(!SetOrigin.enabled(&st) && ReverseComplementDocument.enabled(&st));
        st.circular = true;
        st.nucleotide = false;
        assert!(!SetOrigin.enabled(&st) && !ReverseComplementDocument.enabled(&st));
    }

    #[test]
    fn create_feature_needs_a_selection() {
        let mut st = MenuState {
            has_doc: true,
            sequence_docs: 1,
            nucleotide: true,
            ..Default::default()
        };
        assert!(!CreateFeature.enabled(&st));
        st.has_selection = true;
        assert!(CreateFeature.enabled(&st));
    }

    #[test]
    fn show_structure_needs_a_nucleotide_document() {
        let mut st = MenuState {
            has_doc: true,
            tab: Some(DocTab::Structure),
            sequence_docs: 1,
            nucleotide: true,
            ..Default::default()
        };
        assert!(ShowStructure.enabled(&st));
        assert_eq!(ShowStructure.selected(&st), Some(true));
        st.nucleotide = false;
        assert!(!ShowStructure.enabled(&st));
        st.has_doc = false;
        st.nucleotide = true;
        assert!(!ShowStructure.enabled(&st));
    }

    #[test]
    fn protein_command_needs_a_nucleotide_document() {
        let mut st = MenuState {
            has_doc: true,
            sequence_docs: 1,
            nucleotide: true,
            ..Default::default()
        };
        assert!(MakeProteinDocument.enabled(&st));
        st.nucleotide = false;
        assert!(!MakeProteinDocument.enabled(&st));
    }

    fn press(ctx: &Context, shortcut: KeyboardShortcut, st: &MenuState<'_>) -> Option<HomeAction> {
        let mut found = None;
        let mut out = ctx.run_ui(
            eframe::egui::RawInput {
                events: vec![eframe::egui::Event::Key {
                    key: shortcut.logical_key,
                    physical_key: None,
                    pressed: true,
                    repeat: false,
                    modifiers: shortcut.modifiers,
                }],
                ..Default::default()
            },
            |ui| found = shortcut_action(ui.ctx(), st, false),
        );
        out.textures_delta.clear();
        found
    }

    fn state(has_doc: bool, tab: Option<DocTab>) -> MenuState<'static> {
        MenuState {
            has_doc,
            can_undo: true,
            can_redo: true,
            has_selection: true,
            tab,
            tabs: &[],
            active: 1,
            has_session_path: false,
            sequence_docs: 1,
            read_tabs: 0,
            other_nucleotide_docs: 0,
            pcr_panel_open: false,
            gel_panel_open: false,
            info_panel_open: false,
            common_features_open: false,
            project_panel_open: false,
            circular: false,
            nucleotide: true,
            has_origin_target: false,
        }
    }

    #[test]
    fn every_enabled_command_with_a_shortcut_returns_its_action() {
        let mut st = state(true, Some(DocTab::Map));
        st.sequence_docs = 2;
        st.has_session_path = true;
        st.circular = true;

        let mut checked = 0;
        for command in menu_commands() {
            // Pegar llega como `Event::Paste` con texto, no como tecla.
            if command == Paste {
                continue;
            }
            for shortcut in [command.shortcut(), command.alt_shortcut()]
                .into_iter()
                .flatten()
            {
                assert!(command.enabled(&st), "{command:?}");
                let ctx = Context::default();
                assert_eq!(
                    press(&ctx, shortcut, &st),
                    Some(command.action(&st)),
                    "{command:?}"
                );
                checked += 1;
            }
        }
        assert!(checked >= 20, "{checked}");
    }

    #[test]
    fn ctrl_1_selects_the_map_tab() {
        let ctx = Context::default();
        let st = state(true, Some(DocTab::Sequence));
        assert!(matches!(
            press(&ctx, shortcuts::VIEW_MAP, &st),
            Some(HomeAction::Command(ShowMap))
        ));
        assert!(matches!(
            press(&ctx, shortcuts::VIEW_STRUCTURE, &st),
            Some(HomeAction::Command(ShowStructure))
        ));
    }

    #[test]
    fn view_shortcuts_need_a_document() {
        let ctx = Context::default();
        let st = state(false, None);
        for shortcut in [shortcuts::VIEW_MAP, shortcuts::VIEW_PRIMERS] {
            assert!(press(&ctx, shortcut, &st).is_none());
        }
    }

    #[test]
    fn cut_and_paste_are_in_the_edit_menu() {
        for command in [Cut, Paste] {
            assert!(EDIT_MENU.contains(&Cmd(command)), "{command:?}");
        }
        let mut st = state(true, Some(DocTab::Map));
        st.has_selection = false;
        assert!(!Cut.enabled(&st) && Paste.enabled(&st));
    }

    #[test]
    fn paste_on_the_map_tab_inserts_once() {
        let ctx = Context::default();
        let run = |st: &MenuState<'_>| {
            let mut found = None;
            let mut out = ctx.run_ui(
                eframe::egui::RawInput {
                    events: vec![eframe::egui::Event::Paste("ACGT".to_owned())],
                    ..Default::default()
                },
                |ui| found = shortcut_action(ui.ctx(), st, false),
            );
            out.textures_delta.clear();
            found
        };
        assert_eq!(
            run(&state(true, Some(DocTab::Map))),
            Some(HomeAction::Paste("ACGT".to_owned()))
        );
        // En la vista Secuencia lo atiende `edit_input`: no se duplica.
        assert_eq!(run(&state(true, Some(DocTab::Sequence))), None);

        let mut document =
            crate::ui::seqview::Document::new(crate::model::Sequence::new_empty(SeqKind::Dna));
        document.paste_text("ACGT");
        assert!(document.data.sequence.residues.eq_ignore_ascii_case("ACGT"));
    }

    #[test]
    fn cut_outside_the_sequence_tab_is_undoable() {
        let mut sequence = crate::model::Sequence::new_empty(SeqKind::Dna);
        sequence.residues = "AACCGGTT".to_owned();
        let mut document = crate::ui::seqview::Document::new(sequence);
        document.view.tab = DocTab::Map;
        document
            .view
            .select_span(crate::model::Span { start: 2, len: 4 }, 8);
        document.cut_selection(&Context::default());
        assert_eq!(document.data.sequence.residues, "AATT");
        document.undo();
        assert_eq!(document.data.sequence.residues, "AACCGGTT");
    }
}
