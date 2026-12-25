---
applyTo: "crates/salas-session/src/**"
---

# Instructions for `crates/salas-session/src`

## Responsibility

This module implements the native `.grsx` format.

A session is a self-contained ZIP archive:

```text
my-session.grsx
├── manifest.json
└── documents/
    ├── document-0000.json
    ├── document-0001.json
    └── document-0002.json
```

## Files

- `container.rs`: ZIP container, generic reading, and incremental writing.
- `grsx.rs`: serialized representation and per-document validation.
- `load.rs`: transactional session loading.
- `manifest.rs`: versioned manifest and document order.
- `save.rs`: atomic session writing.
- `tests.rs`: format integration tests.

## Rules

- Persist `DocumentData`, provenance metadata, and optional working state.
- Do not persist `DocumentDerived`, calculated ORFs, digestions, gel lanes, or search results.
- `Sequence.warnings` must not be serialized.
- Validate the complete session before returning documents.
- If a session is invalid, do not return partial documents.
- `SessionReader` must be generic over `Read + Seek`, not depend exclusively on `File`.
- Preserve compatibility with older sessions using `#[serde(default)]`.

## Atomic save requirements

- Write the session to a temporary file first.
- Replace the destination only after the temporary session has been written successfully.
- Clean up temporary files after a failed save.
- Never leave a partially written or corrupt `.grsx` at the destination.
- Mark a document saved only after the complete session write succeeds.
- When saving multiple documents, mark each document independently.
- A document whose save fails must remain unsaved.
- `Save All` must continue after an individual failure and collect all failures.

## New documents in sessions

- A newly created document must receive a valid unique document entry in the session.
- Preserve the session manifest order and active-document reference.
- Do not overwrite an existing document entry.
- Validate the complete session after adding or replacing documents.

## Recent sessions

- Add a session path to the recent list only after a successful open or save.
- Do not add failed, temporary, or nonexistent paths.
- Move an existing path to the most recent position.
- Keep the recent list bounded.
- Persist the list across application restarts.
- Opening a recent session must use the same validation and error handling as opening through the file dialog.

## Versioned session copies

- A versioned `.grsx` copy must preserve all documents, their order, active-document reference, and valid session metadata.
- It must not modify the original session file.
- It must use atomic writing.
- If the versioned save fails, do not corrupt or partially replace the destination file.
- If the versioned save fails, do not mark any document as saved.
- Do not overwrite an existing `.grsx` destination.

## Mistakes to avoid

- Do not re-export the same type twice from `crates/salas-session/src/lib.rs`.
- Do not assume the `zip` API: `ZipArchive::by_name` returns `Result`; `ZipWriter::finish` returns the underlying writer.
- Do not use `unwrap()` in I/O, ZIP, or serialization code.
- Do not confuse `super` inside `mod tests`: it refers to the immediate parent module.
- Do not use `unwrap_err()` on `Result<LoadedSession, _>` in tests: it requires `LoadedSession` to implement `Debug`.

## Required tests

- Complete round trip.
- Preservation of primers, colors, and tails.
- Preservation of annotations and topology.
- Exclusion of transient warnings.
- Rejection of invalid coordinates.
- Rejection of unsafe ZIP paths.
- Normalization of invalid PCR conditions.
- Atomic writing.
- Transactional loading.
- Failed save without corrupting the destination.
- Versioned copy without modifying the original session.