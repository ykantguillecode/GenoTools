//! Registro único de comandos de menú y atajos globales.
//!
//! Cada comando declara su etiqueta, atajo, condición de habilitado, estado
//! de check y acción. Así el menú, el título de la acción y el manejador de
//! teclado no pueden divergir.

use eframe::egui::{Context, KeyboardShortcut};

use crate::home::HomeAction;
use crate::seqview::DocTab;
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
    ShowEnzymes,
    ShowPrimers,
    TogglePcrPanel,
    ToggleGelPanel,
    ToggleCommonFeatures,
    ToggleProjectPanel,
    ResetZoom,

    // Análisis
    OpenAssembly,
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
    Cmd(Export),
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
];

pub const DOCUMENT_MENU: &[MenuEntry] = &[
    Cmd(DuplicateDocument),
    Cmd(OpenSelection),
    Separator,
    Cmd(CreateVersionedCopy),
    Cmd(SaveVersionedCopy),
    Cmd(GenerateReport),
];

pub const VIEW_MENU: &[MenuEntry] = &[
    Cmd(ShowMap),
    Cmd(ShowSequence),
    Cmd(ShowEnzymes),
    Cmd(ShowPrimers),
    Separator,
    Cmd(TogglePcrPanel),
    Cmd(ToggleGelPanel),
    Cmd(ToggleCommonFeatures),
    Cmd(ToggleProjectPanel),
    Separator,
    Cmd(ResetZoom),
];

pub const ANALYSIS_MENU: &[MenuEntry] = &[
    Cmd(OpenAssembly),
    Cmd(OpenAlignmentDialog),
    Separator,
    Cmd(ScanCommonFeatures),
    Cmd(OpenFeatureLibrary),
    Separator,
    Cmd(OpenSequencingDialog),
];

impl Command {
    pub fn label(self) -> &'static str {
        match self {
            NewSequence => "Nueva secuencia",
            OpenFile => "Abrir archivo…",
            OpenFolder => "Abrir carpeta…",
            OpenSession => "Abrir sesión…",
            SaveSession => "Guardar sesión",
            SaveSessionAs => "Guardar sesión como…",
            SaveAll => "Guardar todo",
            Export => "Exportar secuencia…",
            CloseTab => "Cerrar pestaña",
            Quit => "Salir",
            Undo => "Deshacer",
            Redo => "Rehacer",
            Copy => "Copiar",
            SelectAll => "Seleccionar todo",
            Find => "Buscar…",
            DuplicateDocument => "Duplicar documento",
            OpenSelection => "Abrir selección en pestaña nueva",
            CreateVersionedCopy => "Crear copia versionada",
            SaveVersionedCopy => "Guardar copia versionada…",
            GenerateReport => "Generar informe…",
            ShowMap => "Mapa",
            ShowSequence => "Secuencia",
            ShowEnzymes => "Enzimas",
            ShowPrimers => "Primers",
            TogglePcrPanel => "Panel de PCR",
            ToggleGelPanel => "Panel de gel",
            ToggleCommonFeatures => "Features comunes",
            ToggleProjectPanel => "Panel de proyecto",
            ResetZoom => "Restablecer zoom",
            OpenAssembly => "PCR por solapamiento…",
            OpenAlignmentDialog => "Alinear secuencias…",
            ScanCommonFeatures => "Buscar features comunes",
            OpenFeatureLibrary => "Biblioteca de features…",
            OpenSequencingDialog => "Analizar secuenciación (FASTQ)…",
        }
    }

    pub fn shortcut(self) -> Option<KeyboardShortcut> {
        match self {
            NewSequence => Some(shortcuts::NEW),
            OpenFile => Some(shortcuts::OPEN),
            SaveSession => Some(shortcuts::SAVE),
            SaveSessionAs => Some(shortcuts::SAVE_AS),
            Export => Some(shortcuts::EXPORT),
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
            NewSequence | OpenFile | OpenFolder | OpenSession | Quit => true,
            SaveSession | SaveSessionAs | SaveAll => can_save,
            Export | ResetZoom => st.has_doc,
            CloseTab => st.active != 0,
            Undo => st.can_undo,
            Redo => st.can_redo,
            Copy => st.has_selection,
            SelectAll | Find => st.has_doc,
            DuplicateDocument | CreateVersionedCopy | GenerateReport | ShowMap | ShowSequence
            | ShowEnzymes | ShowPrimers | TogglePcrPanel | ToggleGelPanel => st.has_doc,
            OpenSelection => st.has_selection,
            SaveVersionedCopy => st.has_session_path,
            ToggleCommonFeatures | ScanCommonFeatures | OpenFeatureLibrary => st.sequence_docs >= 1,
            ToggleProjectPanel => true,
            OpenAssembly => st.sequence_docs >= 2,
            OpenAlignmentDialog => st.sequence_docs >= 1,
            OpenSequencingDialog => true,
        }
    }

    /// Estado de check para comandos conmutables o de pestaña.
    pub fn selected(self, st: &MenuState<'_>) -> Option<bool> {
        match self {
            ShowMap => Some(st.tab == Some(DocTab::Map)),
            ShowSequence => Some(st.tab == Some(DocTab::Sequence)),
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
            ShowEnzymes => HomeAction::SetDocTab(DocTab::Enzymes),
            ShowPrimers => HomeAction::SetDocTab(DocTab::Primers),
            TogglePcrPanel => HomeAction::TogglePcrPanel,
            ToggleGelPanel => HomeAction::ToggleGelPanel,
            ToggleCommonFeatures => HomeAction::ToggleCommonFeaturesPanel,
            ToggleProjectPanel => HomeAction::ToggleProjectPanel,
            ResetZoom => HomeAction::ResetZoom,
            OpenAssembly => HomeAction::OpenAssembly,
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

    for command in [NewSequence, OpenFile, Find, Export, CloseTab, Quit] {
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
    use std::collections::HashSet;

    fn all_entries() -> impl Iterator<Item = MenuEntry> {
        FILE_MENU
            .iter()
            .chain(EDIT_MENU)
            .chain(DOCUMENT_MENU)
            .chain(VIEW_MENU)
            .chain(ANALYSIS_MENU)
            .copied()
    }

    #[test]
    fn menu_labels_are_unique() {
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
}
