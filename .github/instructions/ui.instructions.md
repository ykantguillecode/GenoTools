---
applyTo: "crates/salas-ui/src/ui/**"
---

# Instructions for `crates/salas-ui/src/ui`

## Responsibility

This module contains the UI, working state, and coordination of derived data.

It must not duplicate scientific logic from `crates/salas-core/src/analysis`.

## Main files

- `app.rs`: main window, tabs, actions, and application lifecycle.
- `seqview.rs`: `Document`, view state, derived data, and analysis reconstruction.
- `mapview.rs`: linear and circular map views.
- `sequence_page.rs`: sequence viewing and editing.
- `primers_page.rs`: primer management and visualization.
- `digest_ui.rs`: enzymes, digestion, and gel.
- `home.rs`: home screen, project panel, and global actions.
- `titlebar.rs`: title bar, menus, and application actions.
- `tabs.rs`: document tabs.
- `search_bar.rs`: document search.
- `feature_menu.rs`: annotation context menu.
- `window_frame.rs`: custom window frame.

## `Document`

`Document` combines:

```rust
pub data: DocumentData
pub view: SeqViewState
pub(crate) derived: DocumentDerived
pub history: History
pub storage: DocumentStorage
```

- `data` is the source of truth.
- `view` contains working state.
- `derived` is reconstructible.
- `history` contains edit history.
- `storage` contains provenance, save-path, and export-path metadata.

## Save All

- `Save All` saves every open document with unsaved changes.
- Skip documents without pending changes.
- Continue after an individual save failure.
- Collect and display all failures.
- Show clear success, partial-success, or failure feedback.
- Do not silently swallow errors.
- Do not treat FASTA or GenBank export as a save.
- Mark a document saved only after its complete `.grsx` write succeeds.

## Document creation actions

Provide these actions where appropriate:

```text
Duplicate Document
Open Selection in New Tab
Create Document from Selection
```

- Disable **Duplicate Document** when there is no active document.
- Disable selection-based actions when there is no active document or valid selection.
- Open the newly created document as the active tab.
- Do not modify the source document.
- Do not show confusing error dialogs for normally disabled states.
- A newly created document must not inherit save or export paths and must not be marked saved.

## Recent sessions and drag-and-drop

- Show recent sessions in the appropriate home screen, file menu, title bar, or project panel.
- Allow opening a recent session and removing an individual entry.
- Handle missing recent files clearly.
- Open dragged `.grsx` files through the existing session-loading flow.
- Import supported FASTA and GenBank files through the existing import flow.
- Show clear errors for unsupported, unreadable, or invalid files.
- Do not silently ignore dropped files.
- Open the resulting document as the active tab.

## Export warnings

- Before export, warn when primers, PCR conditions, working state, or provenance may be lost.
- Distinguish information that will be lost from information that will be preserved.
- Allow the user to continue after acknowledging the warning.
- Do not mark the document saved after export.
- Do not set `save_path` after export.
- Update `export_path` only after a successful export.

## Reports and versioned copies

Provide these actions where appropriate:

```text
Generate Report…
Create Versioned Copy
Save Versioned Copy…
```

- Disable actions when there is no active document or valid session context.
- Use existing dialog, menu, and keyboard-shortcut conventions.
- Report generation must not modify the document or change its save state.
- A versioned document copy must not inherit save or export paths.
- A versioned `.grsx` save must not modify the original session file.

## General rules

- User-visible text goes through `tr!`/`trf!`/`trn!` with English and es-ES; English is the default. Ids, persisted keys and machine-readable exports are never translated.
- `DocumentDerived` must be reconstructible from `DocumentData`.
- `display_sequence` is a visual representation: original annotations first, predictions afterward.
- Never use `display_sequence` as the source for saving or modifying the sequence.
- Do not persist derived data in `.grsx`.
- A FASTA/GenBank export must not mark the document as saved.
- An export must not set `DocumentStorage::save_path`.
- An export must update `DocumentStorage::export_path` only after a successful export.
- `Document::mark_saved()` must be called only after a complete, successful native save or after loading a valid saved reference.

## Mistakes to avoid

- Do not automatically implement `Debug` for types containing `Document`.
- Do not mix analysis logic with rendering logic.
- Do not use `unwrap()` in I/O or file-opening paths.
- Do not add persistent state to `SeqViewState` without deciding whether it should be restored in `.grsx`.