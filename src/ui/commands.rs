//! Registro único de comandos de menú y atajos globales.
//!
//! Cada comando declara su etiqueta, atajo, condición de habilitado, estado
//! de check y acción. Así el menú, el título de la acción y el manejador de
//! teclado no pueden divergir.

use eframe::egui::{Context, ImageSource, KeyboardShortcut};

use crate::ui::doc_tabs::DocTab;
use crate::ui::home::HomeAction;
use crate::ui::icons;
use crate::ui::shortcuts;
use crate::ui::titlebar::MenuState;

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
    Copy,
    SelectAll,
    Find,

    // Documento
    DuplicateDocument,
    OpenSelection,
    CreateVersionedCopy,
    SaveVersionedCopy,
    GenerateReport,

    // Ver
    ShowMap,
    ShowSequence,
    ShowFeatures,
    ShowEnzymes,
    ShowPrimers,
    TogglePcrPanel,
    ToggleGelPanel,
    ToggleCommonFeatures,
    ToggleProjectPanel,
    ResetZoom,

    // Análisis
    OpenAssembly,
    OpenRestrictionCloning,
    OpenGoldenGate,
    OpenRecombination,
    OpenMutagenesis,
    SetOrigin,
    ReverseComplementDocument,
    CreateFeature,
    OpenAlignmentDialog,
    ScanCommonFeatures,
    OpenFeatureLibrary,
    OpenSequencingDialog,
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
    Cmd(Copy),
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
    Separator,
    Cmd(ToggleProjectPanel),
    Cmd(TogglePcrPanel),
    Cmd(ToggleGelPanel),
    Separator,
    Cmd(ResetZoom),
];

pub const FEATURES_MENU: &[MenuEntry] = &[
    Cmd(ScanCommonFeatures),
    Cmd(OpenFeatureLibrary),
    Cmd(ToggleCommonFeatures),
    Cmd(CreateFeature),
];

pub const ACTIONS_MENU: &[MenuEntry] = &[
    Cmd(OpenAssembly),
    Cmd(OpenRestrictionCloning),
    Cmd(OpenGoldenGate),
    Cmd(OpenRecombination),
    Cmd(OpenMutagenesis),
    Cmd(SetOrigin),
    Cmd(ReverseComplementDocument),
];

pub const TOOLS_MENU: &[MenuEntry] = &[Cmd(OpenAlignmentDialog), Cmd(OpenSequencingDialog)];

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
            Copy => tr!("Copy", "Copiar"),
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
            ShowMap => tr!("Map", "Mapa"),
            ShowSequence => tr!("Sequence", "Secuencia"),
            ShowFeatures => tr!("Features", "Features"),
            ShowEnzymes => tr!("Enzymes", "Enzimas"),
            ShowPrimers => tr!("Primers", "Primers"),
            TogglePcrPanel => tr!("PCR panel", "Panel de PCR"),
            ToggleGelPanel => tr!("Gel panel", "Panel de gel"),
            ToggleCommonFeatures => tr!("Common features panel", "Features comunes"),
            ToggleProjectPanel => tr!("Project panel", "Panel de proyecto"),
            ResetZoom => tr!("Reset zoom", "Restablecer zoom"),
            OpenAssembly => tr!("Overlap PCR assembly…", "PCR por solapamiento…"),
            OpenRestrictionCloning => tr!("Restriction cloning…", "Clonación por restricción…"),
            OpenGoldenGate => tr!("Golden Gate…", "Golden Gate…"),
            OpenRecombination => tr!("Gateway, TA/GC, TOPO…", "Gateway, TA/GC, TOPO…"),
            OpenMutagenesis => tr!("Site-directed mutagenesis…", "Mutagénesis dirigida…"),
            CreateFeature => tr!("Create feature here…", "Crear feature aquí…"),
            SetOrigin => tr!("Set origin here", "Fijar origen aquí"),
            ReverseComplementDocument => tr!(
                "Reverse complement document",
                "Complemento inverso del documento"
            ),
            OpenAlignmentDialog => tr!("Align sequences…", "Alinear secuencias…"),
            ScanCommonFeatures => tr!("Detect common features", "Buscar features comunes"),
            OpenFeatureLibrary => tr!("Feature library…", "Biblioteca de features…"),
            OpenSequencingDialog => tr!(
                "Analyze sequencing (FASTQ/ABI)…",
                "Analizar secuenciación (FASTQ)…"
            ),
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
            OpenRestrictionCloning | OpenGoldenGate | OpenRecombination => icons::enzymes(),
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
            OpenSettings => Some(shortcuts::SETTINGS),
            CloseTab => Some(shortcuts::CLOSE_TAB),
            Quit => Some(shortcuts::QUIT),
            Undo => Some(shortcuts::UNDO),
            Redo => Some(shortcuts::REDO),
            Copy => Some(shortcuts::COPY),
            SelectAll => Some(shortcuts::SELECT_ALL),
            Find => Some(shortcuts::FIND),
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
            Copy => st.has_selection,
            SelectAll | Find => st.has_doc,
            DuplicateDocument | CreateVersionedCopy | GenerateReport | ShowMap | ShowSequence
            | ShowFeatures | ShowEnzymes | ShowPrimers | TogglePcrPanel | ToggleGelPanel => {
                st.has_doc
            }
            OpenSelection | OpenMutagenesis | CreateFeature => st.has_selection,
            SetOrigin => st.circular && st.nucleotide && st.has_origin_target,
            ReverseComplementDocument => st.has_doc && st.nucleotide,
            SaveVersionedCopy => st.has_session_path,
            ToggleCommonFeatures | ScanCommonFeatures | OpenFeatureLibrary => st.has_doc,
            ToggleProjectPanel => true,
            OpenAssembly | OpenRestrictionCloning | OpenGoldenGate | OpenRecombination => {
                st.sequence_docs >= 2
            }
            OpenAlignmentDialog => st.sequence_docs >= 1,
            OpenSequencingDialog => true,
        }
    }

    /// Estado de check para comandos conmutables o de pestaña.
    pub fn selected(self, st: &MenuState<'_>) -> Option<bool> {
        match self {
            ShowMap => Some(st.tab == Some(DocTab::Map)),
            ShowSequence => Some(st.tab == Some(DocTab::Sequence)),
            ShowFeatures => Some(st.tab == Some(DocTab::Features)),
            ShowEnzymes => Some(st.tab == Some(DocTab::Enzymes)),
            ShowPrimers => Some(st.tab == Some(DocTab::Primers)),
            TogglePcrPanel => Some(st.pcr_panel_open),
            ToggleGelPanel => Some(st.gel_panel_open),
            ToggleCommonFeatures => Some(st.common_features_open),
            ToggleProjectPanel => Some(st.project_panel_open),
            _ => None,
        }
    }

    pub fn action(self, st: &MenuState<'_>) -> HomeAction {
        match self {
            NewSequence => HomeAction::NewSequence,
            OpenFile => HomeAction::OpenFile,
            OpenFolder => HomeAction::OpenFolder,
            OpenSession => HomeAction::OpenSession,
            SaveSession => HomeAction::SaveSession,
            SaveSessionAs => HomeAction::SaveSessionAs,
            SaveAll => HomeAction::SaveAll,
            Export => HomeAction::Export,
            OpenSettings => HomeAction::OpenSettings,
            CloseTab => HomeAction::CloseTab(st.active),
            Quit => HomeAction::Quit,
            Undo => HomeAction::Undo,
            Redo => HomeAction::Redo,
            Copy => HomeAction::Copy,
            SelectAll => HomeAction::SelectAll,
            Find => HomeAction::Find,
            DuplicateDocument => HomeAction::DuplicateDocument,
            OpenSelection => HomeAction::OpenSelection,
            CreateVersionedCopy => HomeAction::CreateVersionedCopy,
            SaveVersionedCopy => HomeAction::SaveVersionedCopy,
            GenerateReport => HomeAction::GenerateReport,
            ShowMap => HomeAction::SetDocTab(DocTab::Map),
            ShowSequence => HomeAction::SetDocTab(DocTab::Sequence),
            ShowFeatures => HomeAction::SetDocTab(DocTab::Features),
            ShowEnzymes => HomeAction::SetDocTab(DocTab::Enzymes),
            ShowPrimers => HomeAction::SetDocTab(DocTab::Primers),
            TogglePcrPanel => HomeAction::TogglePcrPanel,
            ToggleGelPanel => HomeAction::ToggleGelPanel,
            ToggleCommonFeatures => HomeAction::ToggleCommonFeaturesPanel,
            ToggleProjectPanel => HomeAction::ToggleProjectPanel,
            ResetZoom => HomeAction::ResetZoom,
            OpenAssembly => HomeAction::OpenAssembly,
            OpenRestrictionCloning => HomeAction::OpenRestrictionCloning,
            OpenGoldenGate => HomeAction::OpenGoldenGate,
            OpenRecombination => HomeAction::OpenRecombination,
            OpenMutagenesis => HomeAction::OpenMutagenesis,
            CreateFeature => HomeAction::CreateFeature,
            SetOrigin => HomeAction::SetOrigin,
            ReverseComplementDocument => HomeAction::ReverseComplementDocument,
            OpenAlignmentDialog => HomeAction::OpenAlignmentDialog,
            ScanCommonFeatures => HomeAction::ScanCommonFeatures,
            OpenFeatureLibrary => HomeAction::OpenFeatureLibrary,
            OpenSequencingDialog => HomeAction::OpenSequencingDialog,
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

    for command in [
        NewSequence,
        OpenFile,
        Find,
        Export,
        OpenSettings,
        CloseTab,
        Quit,
    ] {
        if !command.enabled(st) || (command == Find && typing) {
            continue;
        }

        if let Some(shortcut) = command.shortcut()
            && shortcuts::consume(ctx, shortcut)
        {
            return Some(command.action(st));
        }
    }

    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::i18n::{self, Lang};
    use std::collections::HashSet;

    fn all_entries() -> impl Iterator<Item = MenuEntry> {
        FILE_MENU
            .iter()
            .chain(EDIT_MENU)
            .chain(VIEW_MENU)
            .chain(FEATURES_MENU)
            .chain(ACTIONS_MENU)
            .chain(TOOLS_MENU)
            .copied()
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
    fn common_feature_commands_need_an_active_document() {
        let st = MenuState {
            has_doc: false,
            can_undo: false,
            can_redo: false,
            has_selection: false,
            tab: None,
            tabs: &[],
            active: 0,
            has_session_path: false,
            sequence_docs: 1,
            pcr_panel_open: false,
            gel_panel_open: false,
            common_features_open: false,
            project_panel_open: false,
            circular: false,
            nucleotide: false,
            has_origin_target: false,
        };

        for command in [ToggleCommonFeatures, ScanCommonFeatures, OpenFeatureLibrary] {
            assert!(!command.enabled(&st), "{command:?}");
        }
        assert!(OpenAlignmentDialog.enabled(&st));
    }

    #[test]
    fn document_commands_need_a_suitable_document() {
        let mut st = MenuState {
            has_doc: true,
            can_undo: false,
            can_redo: false,
            has_selection: false,
            tab: None,
            tabs: &[],
            active: 0,
            has_session_path: false,
            sequence_docs: 1,
            pcr_panel_open: false,
            gel_panel_open: false,
            common_features_open: false,
            project_panel_open: false,
            circular: true,
            nucleotide: true,
            has_origin_target: true,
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
            can_undo: false,
            can_redo: false,
            has_selection: false,
            tab: None,
            tabs: &[],
            active: 0,
            has_session_path: false,
            sequence_docs: 1,
            pcr_panel_open: false,
            gel_panel_open: false,
            common_features_open: false,
            project_panel_open: false,
            circular: false,
            nucleotide: true,
            has_origin_target: false,
        };
        assert!(!CreateFeature.enabled(&st));
        st.has_selection = true;
        assert!(CreateFeature.enabled(&st));
    }
}
