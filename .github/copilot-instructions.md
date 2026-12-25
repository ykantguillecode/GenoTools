# General instructions for GitHub Copilot

## Project

**Salas** is a Rust desktop application for editing and analyzing biological sequences.

It uses Rust, `eframe`/`egui`, `serde`/`serde_json`, `zip`, `rfd`, and `image`.

This is a native desktop application, not a web service.

## Required commands

Before considering any change complete, run:

```bash
cargo fmt --all
cargo check --workspace
cargo test --workspace
```

To run the application:

```bash
cargo run -p salas
```

To run session-related tests:

```bash
cargo test -p salas-session
```

## Core rules

- `DocumentData` is the single source of truth for scientific content.
- Analyses, digestions, ORFs, gel lanes, and `display_sequence` are derived and reconstructible data.
- Never persist derived data as original content.
- Annotation coordinates are zero-based, and ranges are half-open: `[start, end)`.
- `Primer.sequence` contains the full 5′→3′ sequence, including the 5′ tail.
- `Primer.tail_len` indicates how many initial bases are tail.
- Do not use `unwrap()` or `expect()` in I/O, serialization, ZIP, or file-opening code.
- Return errors with context: path, input, and cause.
- Preserve backward compatibility for `.grsx`; use `#[serde(default)]` for new optional fields.
- Do not expand scope unnecessarily.
- User-visible text goes through `tr!`/`trf!`/`trn!` with English and es-ES; English is the default. Ids, persisted keys and machine-readable exports are never translated.

## Save and export invariants

- Only a complete, successful native `.grsx` save may mark a document as saved.
- A failed save must leave the document unsaved.
- A failed save must not corrupt or partially replace the destination `.grsx`.
- `Save All` must continue after an individual save failure and report both successes and failures.
- Exporting to FASTA or GenBank must never mark a document as saved.
- Exporting must never set `DocumentStorage::save_path`.
- Exporting may update `DocumentStorage::export_path` only after a successful export.

## Document creation

- A duplicated or selection-derived document must be independent from its source.
- It must have its own history, view state, derived data, and storage metadata.
- It must not inherit `save_path` or `export_path`.
- It must not be marked as saved.
- Creating a duplicate or selection-derived document must not modify the source document’s save state.
- For selection-based documents, retain only annotations fully contained within the selection and discard partial overlaps.

## Recent sessions and drag-and-drop

- Maintain a bounded list of recent `.grsx` paths.
- Add a recent-session entry only after a successful open or save.
- Move an existing path to the most recent position.
- Do not add failed, temporary, or nonexistent paths.
- Open dragged `.grsx` files through the existing session-loading flow.
- Import dragged FASTA or GenBank files through the existing import flow.
- Imported sequences are unsaved and have no `save_path`.
- Do not silently accept unsupported file types.

## Export warnings

- Before export, warn when primers, PCR conditions, working state, or provenance may be lost.
- Clearly distinguish information that will be lost from information that will be preserved.
- Exporting must never mark a document as saved or set `save_path`.
- Update `export_path` only after a successful export.

## Reports and versioned copies

- Generate reports from `DocumentData` and deterministic derived analysis.
- Report generation must not modify the document, mark it saved, or set `save_path`.
- A versioned document copy must be independent and must not inherit save or export paths.
- A versioned `.grsx` copy must not modify the original session file.
- A versioned save must be atomic and must not mark documents saved if it fails.
- Maintain regression tests for sessions, save failures, exports, duplication, selection-based creation, versioned copies, and report generation.

## Workspace layout

Cargo workspace in `crates/`: `salas-i18n` (tr! macros, config), `salas-core` (model, formats, analysis, export, report), `salas-session` (`.grsx`), `salas-ui` (egui UI, services) and `salas-app` (binary `salas`). Dependencies only go downward: app -> ui -> session -> core -> i18n.

## Module instructions

Module-specific instructions are located in:

```text
.github/instructions/
├── analysis.instructions.md
├── export.instructions.md
├── formats.instructions.md
├── model.instructions.md
├── services.instructions.md
├── session.instructions.md
└── ui.instructions.md
```

Each file is automatically applied to files matching its `applyTo` pattern.

## File creation policy

Create new files only when necessary.

Before creating a file:

1. Check whether an existing module already provides the required functionality.
2. Prefer extending an existing, cohesive module.
3. Use existing naming and module conventions.
4. Do not create duplicate implementations.
5. Do not create binary files, generated artifacts, or temporary files in the repository.
6. Do not add dependencies without explicit justification.
7. Do not modify the `.grsx` format unless the task explicitly requires it.

## Current priority

Milestones 1.2, 1.3, 1.4, and the extras are complete.

Before adding new functionality, prioritize:

1. Maintaining `.grsx` format stability.
2. Preserving compatibility with older sessions.
3. Improving regression coverage for critical workflows.
4. Reducing duplication between analysis, UI, and session code.
5. Improving error messages and failure recovery.