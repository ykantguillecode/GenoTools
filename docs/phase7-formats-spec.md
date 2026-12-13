# Phase 7 — Formats spec (EMBL, GFF3, GenBank fidelity)

Architect's plan (Opus). Tasks T49-T53 run in order; each ends with `nice cargo test -j2 -- --test-threads=2`
green apart from the 9 known wgpu snapshot failures. Builds `-j2`; `rustfmt --edition 2024 <file>` on edited
files only. All visible text via `tr!`/`trf!`. Fixtures are written in code; no vendor sample files.

## Decisions
- SHIP: EMBL read+write, GFF3 read+write (with embedded ##FASTA), GenBank location fixes, `.ape` opened as
  GenBank (ApE's native file is a GenBank flat file).
- DEFER SnapGene .dna WRITE. `dna.rs` checks only the `SnapGene` magic and a cookie of at least 14 bytes; it
  never decodes the cookie fields (type/version), the flag bits beyond bit 0, the Features XML root
  attributes, or the other packets SnapGene writes. A read-back through our own reader would only prove we
  agree with ourselves; no tracked sample and no way to check SnapGene accepts the file. Too risky.
- DEFER: SBOL (RDF/XML, large), Geneious (proprietary), Swiss-Prot (protein, different FT layout), Clone
  Manager / Vector NTI / MacVector (binary, no samples), and merging GFF3 features into the active document
  (needs a History-based UI flow; separate task if wanted).
- Data model: no change. Every importer produces `Vec<ImportedSequence>`; losses go to `Sequence.warnings`.
  No new dependencies.
- One feature mapping only. EMBL `FT` lines are turned into GenBank-layout lines and fed to
  `genbank::parse_features`. The EMBL writer reuses `export::feature_annotation` with `"FT"` replacing the
  first two spaces of each line. GFF3 maps the same `Feature { name, kind, strand, ranges, qualifiers }`.

## Sources and edge cases NOT supported
- GenBank/EMBL locations: INSDC Feature Table Definition (shared grammar). EMBL line layout: ENA/EMBL User
  Manual: ID/AC/DE/FH/FT/SQ/`//`, sequence lines of 6x10 bases with the count right-aligned at col 80.
  - Not supported: remote locations (rejected -> warning), fuzzy `<`/`>` markers (dropped), `order()` (read
    as join, written as join), `CO`/CON contig records, RN/RA references, OS/OC, multiple AC values,
    `COMMENT`/`CC` (dropped; `Sequence` has no field for it).
  - Residues are uppercased on import (existing behaviour) and written lowercase. IUPAC passes through.
- GFF3: Sequence Ontology "GFF3 specification v1.26". Supported: 9 tab-separated columns; percent-escaping
  (column 9 also escapes `; = & ,`); multi-line features sharing an `ID` -> one Feature with several ranges;
  `Is_circular=true` on a `region` landmark; origin-crossing features with `end > landmark length` (VERIFY
  the exact wording against the spec before coding; the spec text was not available to the planner);
  `##FASTA` or a bare `>` starts the sequence section.
  - Not supported: files without FASTA (named error); GFF2/GTF (no `##gff-version 3` -> named error);
    Parent/child hierarchy (kept as a flat `Parent` qualifier); score/source columns (dropped; written as
    `.`/`GenoTools`); SO term mapping (column 3 = GenBank key, verbatim); zero-length insertion sites
    (skipped on export, listed as lost in the export warning); the phase column on import (ignored);
    qualifiers literally named `ID`/`Name` (clash with reserved tags).
- Exports remain single-record. Multi-record files open as one tab per record (existing behaviour).

## Types and signatures
- `formats/genbank.rs`:
  - `pub(super) struct Builder` with the existing fields `pub(super)`; `pub(super) fn new(line: usize, name:
    String) -> Builder` (defaults; `parse_locus` uses it); `pub(super) fn finish(b: Builder) ->
    Result<Sequence, ParseError>`.
  - `parse_location` fix: an all-`complement` join (`join(complement(a),complement(b))`) -> reverse strand
    with ranges reversed, so they are stored in the order used by `complement(join(b,a))`. Mixed strands ->
    `Err("mixed-strand location")`, which skips the feature with a warning instead of silently loading wrong.
    (Existing bug: parts were stored in an order that reverses reading order, so `feature_sequence` returned
    wrong bases and a mixed-strand location was silently made fully reverse.)
- `formats/embl.rs`: `pub fn parse(text: &str) -> Result<Vec<Sequence>, ParseError>`.
  - ID: name = first token before `;`/whitespace. Circular if the lowercased ID line contains `circular`.
    RNA if the ID line contains `RNA`. Declared length = the token before `BP`.
  - DE -> description (continuation lines joined with spaces, trailing `.` trimmed). FT ->
    `b.feature_lines.push((n, format!("  {rest}")))` via `strip_prefix("FT")`. SQ -> residues (alphabetic
    only). `//` ends the record. No `ID` line -> `Format` error. Never slice by byte index.
- `formats/gff3.rs`: `pub fn parse(text: &str) -> Result<Vec<Sequence>, ParseError>`, `pub(crate) fn
  escape(s: &str, attribute: bool) -> String`, `pub(crate) fn unescape(s: &str) -> String` (bytes then
  `from_utf8_lossy`; a stray `%` is kept).
  - Group features by (seqid, ID) in first-seen order. A full-length `region` line sets topology and is not
    imported as a feature. Bad coordinates or an unknown seqid -> warning and skip. Wrong column count ->
    `Format { line }`. FASTA errors get their line number shifted by the section offset.
- `formats/mod.rs`: `EMBL_EXTENSIONS = &["embl"]`, `GFF3_EXTENSIONS = &["gff3", "gff"]`, add `"ape"` to
  `GENBANK_EXTENSIONS`; dispatch arms; `openable_extensions()` includes them (Open dialog + drag-and-drop).
- `export.rs`:
  - `pub fn to_embl(&Sequence) -> io::Result<String>`: protein -> `InvalidInput`. Writes `ID   {name}; SV 1;
    {topology}; unassigned DNA|RNA; STD; SYN; {n} BP.`, AC, DE (via `wrap_words`), FH, FT lines, `SQ
    Sequence {n} BP; {a} A; {c} C; {g} G; {t} T; {o} other;`, data lines `format!("{:<70}{:>10}", ...)`, `//`.
  - `pub fn to_gff3(&Sequence) -> String`: `##gff-version 3`, `##sequence-region`, a `region ...
    Is_circular=true` line if circular, one line per non-empty range. Consecutive `[a..len, 0..b]` on a
    circular sequence -> one line `a+1 .. len+b`. `ID=f{i}`, `Name=`, qualifiers with repeated keys joined by
    `,`. CDS phase = `(3 - (cum + 3 - c) % 3) % 3` in reading order (reverse strand iterates ranges
    backwards), `c = codon_start - 1`. Then `##FASTA` plus `to_fasta` of a clone named after the seqid.
  - `fn record_name(&Sequence) -> String` (whitespace -> `_`, `;` -> `_`, empty -> `unnamed`), shared by
    GenBank (still truncated to 16), EMBL and GFF3.
  - `pub(crate) const EXPORT_FILTERS: &[(&str, &[&str])] = &[("GenBank", &["gb","gbk"]), ("EMBL",
    &["embl"]), ("GFF3", &["gff3","gff"]), ("FASTA", &["fa","fasta"])];`
  - `write_path`: new arms; the error text lists all four formats.
- `ui/app/documents.rs`: `export_dialog` builds its filters from `EXPORT_FILTERS`; `perform_export` adds
  `with_primer_features` for every non-FASTA format and the notice branches the same way; `export_warning`
  names EMBL/GFF3 (GFF3 also lists `tr!("insertion-site annotations","anotaciones de sitio de inserción")`).
  Keep the GenBank and FASTA warning text BYTE-IDENTICAL (snapshot `export_warning_compact_light`).

## Tasks
- **T49 GenBank fidelity + test hygiene** (genbank.rs, formats/mod.rs). Builder refactor (no behaviour
  change), the location fix, and rewrite `formats::tests::dna_import_uses_file_stem_as_name` (it reads a
  vendor `.dna` file that is gitignored, so it fails on a clean clone) to write packet bytes (as `dna.rs`
  tests build them) to a temp `"my construct.dna"`. Tests: `genbank::tests::join_of_complements_keeps_reading_order`
  (the `feature_sequence` result equals the `complement(join())` form), `mixed_strand_join_is_skipped_with_warning`,
  `truncated_genbank_never_panics` (every char-boundary prefix of SAMPLE), `ape_extension_opens_as_genbank`.
- **T50 EMBL reader** (embl.rs, mod.rs). Tests: `embl::tests::parses_embl_sample` (in-code fixture: circular,
  DE over 2 lines, CDS `complement(join(1..6,10..15))` with a multi-line `/note`, origin-crossing
  `join(28..30,1..3)`, exact ranges/strand/qualifiers), `declared_length_mismatch_warns`, `multi_record_embl`,
  `embl_errors` (empty, no ID, empty SQ, garbage as lossy text), `truncated_embl_never_panics`,
  `large_embl_record` (2 Mbp + 5,000 features generated in code; assert length and count only, no timing).
- **T51 EMBL writer + round trip** (export.rs). Tests: `export::tests::genbank_embl_genbank_round_trip`
  (parse an in-code GenBank fixture: circular; forward and reverse join; origin-crossing join on both
  strands; `20^1` insertion; qualifiers with quotes, a long value, a valueless `/pseudo`; then `to_embl` ->
  `embl::parse` -> `to_genbank` -> `genbank::parse`; assert residues, topology and `features` equal to the
  first parse; compare name only after `record_name`), `embl_sequence_lines_have_counts`,
  `embl_rejects_protein`, `embl_ft_lines_start_at_column_22`.
- **T52 GFF3 reader + writer** (gff3.rs, export.rs, mod.rs). Check the circular/zero-length wording against
  the spec text first. Tests: `gff3::tests::gff3_round_trip_preserves_features` (`to_gff3` -> `parse`: same
  residues, topology, name, strand, ranges; qualifiers compared sorted), `origin_crossing_feature_uses_end_past_length`,
  `cds_phase_follows_reading_order`, `escapes_round_trip` (`;=&,%`, tab, `é`), `without_fasta_is_an_error`,
  `gff2_is_an_error`, `wrong_column_count_reports_line`, `bad_coordinates_warn_and_skip`,
  `multiple_sequences_by_seqid`, `truncated_gff3_never_panics`, `large_gff3` (20,000 feature lines, count only).
- **T53 UI wiring** (documents.rs, export.rs, ui/app/tests.rs, ui_tests.rs). Tests:
  `export::tests::every_export_filter_extension_is_writable` (`write_path` succeeds for each extension in
  `EXPORT_FILTERS`, temp dir), `ui::app::tests::open_accepts_embl_and_gff3` (write temp files, `open_sequence`,
  a tab opens with features), `export_warning_names_embl_and_gff3`, `embl_export_writes_primer_bind_features`,
  `ui_tests::gff3_export_warning_is_visible` (Harness, `pending_export` with the real `export_warning` text
  for `x.gff3`, `get_by_label_contains("GFF3")`, NO snapshot). Then update `docs/snapgene-parity-plan.md`
  (Phase 7 status) and the CLAUDE.md next-phase line.

## Risks
- GFF3 has no exact representation for insertion sites, the phase column, or SO types: lossy by design; the
  export warning says so.
- Some EMBL/GFF readers (Biopython, SnapGene, Benchling) may be stricter about the ID line. Check by hand.
- T49 changes behaviour of `join(complement())` and mixed-strand features: previously loaded wrong; now one
  order is corrected and the other is skipped with a warning.
- Large files: whole-file `read_to_string`, linear parsers. A size cap is left to Phase 11.

## Manual verification
1. Open an NCBI GenBank plasmid and export it as EMBL and GFF3. Reopen both and compare map and Features tab.
2. Load the `.embl` and `.gff3` in Biopython (`SeqIO.read(..., "embl")`, `gffutils` or `BCBio.GFF`), and in
   IGV or Benchling if available.
3. An origin-crossing feature in a circular plasmid stays a single arc after EMBL->GB and GFF3 round trips.
4. The Export dialog lists 4 filters; the Open dialog accepts `.embl`, `.gff3` and `.ape`; dropping a `.gff`
   without FASTA shows a named error.
5. Run with Spanish selected: errors and warnings are translated.
