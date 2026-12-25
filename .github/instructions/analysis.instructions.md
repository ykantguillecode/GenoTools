---
applyTo: "crates/salas-core/src/analysis/**"
---

# Instructions for `crates/salas-core/src/analysis`

## Responsibility

This module contains algorithms and derived analyses.

All results must be reconstructible from `DocumentData`.

## Files

- `anneal.rs`: primer annealing.
- `codons.rs`: codons, translation, and related utilities.
- `digest.rs`: digestion and fragments.
- `gel.rs`: ladders, agarose, lanes, and bands.
- `genetic_code.rs`: genetic-code tables.
- `iupac.rs`: IUPAC complements and symbols.
- `layout.rs`: lane and annotation layout.
- `orf.rs`: ORF detection.
- `orf_score.rs`: ORF scoring and composition.
- `primer_design.rs`: primer design.
- `restriction.rs`: enzymes, sites, and restriction analysis.
- `search.rs`: search and marks.
- `tails.rs`: primer tails.
- `tm.rs`: melting temperature and PCR conditions.

## Rules

- Analyses are derived: they must not alter `DocumentData`.
- Do not persist analysis results in `.grsx`.
- Do not use `display_sequence` as the source for modifying the sequence.
- Normalize sequences internally when an algorithm requires it.
- Preserve the original uppercase and lowercase characters in `Sequence.residues`.
- Use zero-based coordinates and half-open ranges: `[start, end)`.
- Return explicit errors; do not use `unwrap()` or `expect()`.

## Selection-based analysis

- Analysis must operate on the actual `DocumentData` of the newly created document.
- Do not use `display_sequence` as the source for creating or modifying a document.
- Recompute all derived data after creating a selection-based document.
- Preserve zero-based, half-open coordinate semantics when adjusting annotation ranges.

## Export impact analysis

- Determine export information loss from `DocumentData` and the target format.
- Do not treat derived analysis results as persistent document content.
- Do not modify `DocumentData` to prepare an export.

## Reports

- Generate reports from `DocumentData` and deterministic derived analysis.
- Reports must not modify the document.
- Do not persist transient UI state, search results, selection state, or zoom level.
- Include scientific information only when available and meaningful.

## Tests

Every new or modified algorithm must include unit tests.

Cover at least:

- A basic valid case.
- An empty sequence.
- Circular versus linear sequences where applicable.
- Forward and reverse strands where applicable.
- Coordinate boundaries.
- Invalid input.
- Idempotency: repeating the analysis produces the same result.