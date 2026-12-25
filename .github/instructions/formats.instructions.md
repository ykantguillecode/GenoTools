---
applyTo: "crates/salas-core/src/formats/**"
---

# Instructions for `crates/salas-core/src/formats`

## Responsibility

This module reads external sequences in FASTA and GenBank formats.

It does not save `.grsx` sessions or perform exports.

## Files

- `fasta.rs`: FASTA reading.
- `genbank.rs`: GenBank reading.
- `mod.rs`: shared types and utilities.

## Rules

- Convert external files into types from `crates/salas-core/src/model`.
- Preserve information that the format can represent.
- Do not invent annotations, primers, or PCR conditions.
- Return clear errors when the format is invalid.
- Do not use `unwrap()` in I/O or parsing.
- Do not treat an import as a complete save.

## Drag-and-drop imports

- Accept supported FASTA and GenBank files through the existing import flow.
- Validate the file extension and, where practical, the file content before import.
- Do not create partial documents for invalid files.
- Return clear errors for unsupported, unreadable, or malformed files.
- An imported document is unsaved and must not have a `save_path`.
- Do not mark an imported document as saved.

## Import provenance

- Preserve import provenance only when the existing document model supports it.
- Do not invent provenance metadata that the source format does not provide.

## Mistakes to avoid

- Do not depend on `crates/salas-ui/src/ui` or `eframe`.
- Do not modify `DocumentData` as a side effect of reading a file.
- Do not assume that a FASTA file contains annotations or primers.