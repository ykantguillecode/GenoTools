---
applyTo: "crates/salas-core/src/model/**"
---

# Instructions for `crates/salas-core/src/model`

## Responsibility

This module defines the user’s persistent data.

It must not contain UI logic, file I/O, or derived analysis logic.

## Files

- `document.rs`: `DocumentData`, sequence, primers, and PCR conditions.
- `edit.rs`: history and editing operations.
- `primer.rs`: `Primer`, 5′ tails, and colors.
- `sequence.rs`: `Sequence`, `Feature`, `Strand`, and `Topology`.
- `mod.rs`: shared types, including `SeqKind`.

## Rules

- `DocumentData` is the single source of truth for scientific content.
- `DocumentData` contains the sequence, primers, and PCR conditions.
- `Sequence.residues` preserves uppercase and lowercase characters.
- Algorithms may normalize internally, but must not modify `residues` as a side effect.
- `Sequence.warnings` uses `#[serde(skip)]`; it is not persistent content.
- `Feature` coordinates are zero-based.
- Ranges are half-open: `[start, end)`.
- `Primer.sequence` contains the full 5′→3′ sequence, including the tail.
- `Primer.tail_len` indicates how many initial bases are tail.
- The primer binding region is `&primer.sequence[primer.tail_len..]`.
- Do not store the tail and binding region as separate fields.

## Save-state semantics

- `DocumentData` is the source of truth; save state is separate from scientific content.
- A document must be marked saved only after a complete, successful native `.grsx` save.
- A failed save must leave the document unsaved.
- Export operations must not change save state or set `save_path`.
- Use the existing save-state API; do not invent parallel state fields or methods.

## Duplication and selection

- A duplicated or selection-derived document must contain an independent deep copy of persistent scientific content.
- Do not share mutable state between source and derived documents.
- A new document must have its own history, view state, derived data, and storage metadata.
- A new document must not inherit `save_path` or `export_path`.
- A new document must not be marked as saved.
- Creating a duplicate or selection-derived document must not modify the source document’s save state.
- For selection-based documents, retain only annotations fully contained within the selected range.
- Discard annotations that only partially overlap the selection.
- Never produce invalid annotation ranges: `start` must be less than `end`, coordinates must remain within the new sequence, and ranges must remain zero-based and half-open.

## Imported documents

- A document imported from FASTA or GenBank is unsaved.
- An imported document must not have a `save_path`.
- An imported document may have an `export_path` only after a successful export.

## Versioned copies

- A versioned document copy is an independent document.
- It must contain a deep copy of persistent scientific content.
- It must not inherit `save_path` or `export_path`.
- It must not be marked as saved.
- Creating a versioned copy must not modify the source document.

## Schema changes

- Do not add fields to `DocumentData` without reviewing `.grsx`, `same_content()`, and pending-change detection.
- Use `#[serde(default)]` for new optional fields.
- Preserve compatibility with older sessions.
- Add round-trip tests for any serialization change.

## Mistakes to avoid

- Do not introduce dependencies on `egui`, `eframe`, `zip`, or `std::fs` in this module.
- Do not confuse a FASTA/GenBank export with a complete save.
- Do not use `unwrap()` in production code.