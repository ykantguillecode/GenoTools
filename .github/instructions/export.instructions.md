---
applyTo: "crates/salas-core/src/export.rs"
---

# Instructions for `crates/salas-core/src/export.rs`

## Responsibility

This module exports sequences to FASTA or GenBank.

An export is not a session save.

## Rules

- Do not mark the document as saved.
- Do not set `DocumentStorage::save_path`.
- Update `DocumentStorage::export_path` only after a successful export.
- Do not save a `.grsx` session.
- Do not turn an export into a complete save operation.
- Use atomic file writing where appropriate: write to a temporary file first, then replace the destination after success.

## Export warnings

- Before export, determine whether primers, primer colors, primer tails, PCR conditions, working state, or provenance will be lost.
- Show a clear warning that distinguishes lost information from preserved information.
- Do not claim that GenBank preserves primers or PCR conditions unless the implementation explicitly supports it.
- Allow the user to continue after acknowledging the warning.
- A failed export must not mark the document as saved.
- A failed export must not corrupt or partially replace the destination file.
- A failed export must not update `export_path`.

## Reports versus exports

- A report is not an export and must not update `export_path`.
- A report must not modify the document or change its save state.
- Keep report generation separate from FASTA and GenBank export logic.

## Mistakes to avoid

- Do not call `Document::mark_saved()` after an export.
- Do not confuse FASTA/GenBank export with native `.grsx` saving.
- Do not use `unwrap()` in I/O, serialization, or file-opening code.
- Return errors with context: path, format, and cause.