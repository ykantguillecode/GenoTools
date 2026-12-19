# Phase 9 spec: translation, reverse translation and codon tools

Plan by Opus (2026-12-18). Tasks T60-T69 in three blocks (9a, 9b, 9c). Each task ends with
`nice cargo test -j2 -- --test-threads=2` green except the 9 known wgpu snapshot failures. Builds `-j2`;
`rustfmt --edition 2024 <file>` only on touched files. All visible text via `tr!`/`trf!`. No snapshots
regenerated or added. No new dependencies. `.grsx` unchanged.

## Decisions

- **One new translator.** `analysis/translate.rs`; `ui/feature_menu.rs::amino_acids` (l.875-930) is refactored to use it.
  `analysis/orf.rs::translate` is not touched (forced M, circular ORFs).
- **Frames are drawn, not cached.** ~20 codons per frame per block; no new cache, so no `Lang` key.
- **Frames live in the sequence view** (`Metrics` gains a frames lane), not a separate window.
- **Frame mode is not persisted** (`SeqViewState` only, starts Off). Genetic code already persists (`code_idx`).
- **Codon tables go in `settings.json`** (`Settings.codon_tables`), not `codon_usage/<name>.json` (deliberate
  deviation from the roadmap: reuses `merge_valid`, `sanitized()`, atomic save, test round-trip). Max 8 tables.
  `assets/` ships none (GPL). Add `shortcut: tablas en settings.json, pasar a codon_usage/ si el archivo supera ~100 KB`.
- **One tolerant parser** for Kazusa / TSV / CSV / JSON: scan for ACGTU triplets and take the first number after
  each; require >= 32 distinct codons.
- **Edits go through `History`**: contiguous -> `History::apply`; scattered -> `History::replace_all` (as `set_origin`).
  Length never changes, features stay valid.
- **Out of scope:** bundled tables; whole-gene optimisation; computing a table from user CDS (deferred); protein
  document from reverse-strand selection; frames on protein documents.

## Types and signatures

### `src/analysis/translate.rs` (new)
```rust
pub fn codon_index(a: u8, b: u8, c: u8) -> Option<usize>;            // NCBI 16*b1+4*b2+b3, None if not ACGTU
pub fn translate_bases(bases: &str, code: &GeneticCode, skip: usize) -> String; // X ambiguous, * stop, no trim
/// frame 1..=3 forward, -1..=-3 reverse (read 5'->3'). (middle-base position in forward coords, aa)
/// for codons whose middle base is in [from, to). Wraps only if `circular`.
pub fn frame_letters(residues: &str, circular: bool, code: &GeneticCode, frame: i8, from: usize, to: usize) -> Vec<(usize, char)>;
```
Middle-base convention = `analysis/codons.rs::codon_marks` (l.32), so frames align with ORF letters.

### `src/ui/sequence_viewer.rs`
`Metrics` gains `frames: Vec<i8>`, `frames_h: f32`; `frames_top(block) = sequence_top(block) + n_rows*row_h + 2.0`;
`reverse_top` = `frames_top + frames_h + 2.0` (today `sequence_top + n_rows*row_h + 4.0`, l.84-86; with
`frames_h = 0` the value MUST equal today's). `draw_frames(painter, seq, block, code, frames, top, row_h, font, color_normal, color_stop)`.

### `src/ui/seqview.rs`
`enum FrameMode { Off, One, Three, Six }` with `frames() -> &'static [i8]` and `label()`; field `SeqViewState.frames`
(not in `workspace()`/`apply_workspace()`).

### `src/ui/display_panel.rs`
Genetic-code combo leaves the ORF `add_enabled_ui` block (l.354-445) (still `changes.analysis = true`). New
"Reading frames / Marcos de lectura" selector, nucleotide only, `changes.layout = true`.

### `src/ui/commands.rs`
`MakeProteinDocument` (has_doc && nucleotide), `OpenReverseTranslate` (has_doc && !nucleotide),
`OpenCodonTools` (has_selection && nucleotide); in `ACTIONS_MENU` after `OpenMutagenesis`; no shortcut/icon.
`HomeAction` gains the three (home.rs l.22).

### `src/ui/app/documents.rs`
`create_protein_document(&mut self)`: selection (span, may wrap) or whole sequence; `translate_bases(.., &CODES[code_idx], 0)`,
trim final `*`; empty -> `self.error`; else `Sequence { kind: Protein, topology: Linear, features: [], .. }`
named `unique_document_name(trf!("{} (protein)","{} (proteína)"))`.

### `src/analysis/codon_usage.rs` (new)
```rust
pub const TABLE_LEN: usize = 64;
pub struct CodonWeights(pub [f32; 64]);
pub fn parse(text: &str) -> Result<CodonWeights, String>;
impl CodonWeights { rscu(&self, code) -> [f32;64]; best(&self, code, aa: char) -> Option<usize>;
                    pick(&self, code, aa: char, seed: &mut u64) -> Option<usize> /* SplitMix64 */ }
pub fn codon_text(index: usize) -> String;
```

### `src/ui/settings.rs`
`CodonTable { name: String, weights: Vec<f32> }`, `MAX_CODON_TABLES = 8`, `Settings.codon_tables`;
`sanitized()` drops empty/duplicate names, len != 64, non-finite/negative, sum 0; truncate to 8 (pattern of `enzyme_sets`, l.159-169).

### `src/analysis/reverse_translate.rs` (new)
```rust
pub enum RtMode { MostFrequent, Random, Degenerate }
pub struct RtResult { pub dna: String, pub warnings: Vec<String> }
pub fn reverse_translate(protein: &str, code: &GeneticCode, mode: RtMode, weights: Option<&CodonWeights>, seed: u64) -> Result<RtResult, String>;
```
Degenerate: minimal IUPAC codon covering exactly the synonyms. L, R, S have none in the standard code: emit the
4-codon block (`CTN`,`CGN`,`TCN`) plus a per-residue warning (do not pick). Unknown residues -> `NNN` + warning.
Stop translates to the preferred stop; none added if the protein has none.

### `src/analysis/silent.rs` (new)
```rust
pub struct CodonChange { pub at: usize, pub from: String, pub to: String }
pub enum CodonMode { RareOnly, AllToTop }
pub const MAX_REGION: usize = 10_000;  pub const RARE_RSCU: f32 = 0.3;  const MAX_HITS: usize = 50;
pub fn modify_codons(residues: &str, range: Range<usize>, code: &GeneticCode, weights: &CodonWeights, mode: CodonMode) -> Vec<CodonChange>;
pub enum SiteGoal { Add, Remove }
pub struct SilentHit { pub changes: Vec<CodonChange>, pub at: usize, pub changed_bases: usize }
pub fn silent_site(residues: &str, range: Range<usize>, code: &GeneticCode, enzyme: &Enzyme, goal: SiteGoal) -> Vec<SilentHit>;
pub fn apply_changes(residues: &str, changes: &[CodonChange]) -> String;
```
Windows of up to 3 consecutive codons; site match via `iupac::mask` both orientations on <=30 bases (as
`ui/primer_insert.rs::matches_selected_site`, l.500-520); rank by `changed_bases` then `at`. Local window only:
warn in dialog and `shortcut:` comment.

### `src/ui/codon_tools.rs` (new, modal like `ui/mutagenesis.rs::show` l.246)
`CodonToolsKind { ReverseTranslate, ModifyCodons, SilentSite }`, `CodonToolsState::new(kind, &Sequence, range) -> Option<Self>`,
`CodonOutcome { NewDocument(Sequence), Apply(Vec<CodonChange>), Cancel }`, `show(ctx, state, data, code_idx)`,
`import_table(path) -> Result<String, String>`. Always show the active table name and the warning
`tr!("Codon usage tables are reference data: most published tables are unsuitable for optimisation. Check the source before trusting the result.", "Las tablas de uso de codones son datos de referencia: la mayoría de las publicadas no sirven para optimizar. Comprueba la fuente antes de fiarte del resultado.")`.
Import button (rfd, txt/tsv/csv/json), remove button; with no tables, table-based modes disabled with hover text.

### Wiring
`ui/mod.rs` (mod), `analysis/mod.rs` (4 mods), `ui/app/layout.rs` ~l.856 handlers (set `self.error` when `new` is None),
`ui/seqview.rs` ~l.1475 modal block; `Document::apply_codon_changes(&mut self, &[CodonChange]) -> bool` next to
`replace_document` (l.810), then `schedule_analysis()`.

## Tasks (sequential, one Sonnet session each)

### 9a
- **T60 translate.rs + amino_acids refactor.** Tests: `six_frames_of_a_30bp_sequence_match_hand_computed_strings`,
  `reverse_frames_read_from_the_other_end`, `frame_letters_land_on_the_middle_base`, `ambiguous_codons_become_x`,
  `circular_frames_wrap_the_origin`, `linear_frames_stop_before_the_end`, `amino_acids_still_matches_the_stored_translation`
  (check existing amino_acids tests first; check `transl_table` tests).
- **T61 frames in the sequence view.** Tests: `frames_shift_the_reverse_lanes` (frames_h=0 gives today's geometry),
  `insertion_sites_are_hit_on_their_row` (update Metrics literal; `grep -rn "Metrics {" src` first),
  `display_panel_offers_reading_frames` (Harness, EN/ES, no snapshot), `genetic_code_is_selectable_without_orfs`.
  No snapshot may move; if one does, stop and report.
- **T62 make protein document.** Tests: `protein_document_translates_the_selection`,
  `protein_document_without_selection_uses_the_whole_sequence`, `protein_document_is_refused_on_a_protein_document`,
  `protein_command_needs_a_nucleotide_document`.

### 9b
- **T63 codon_usage.rs.** Tests: `parses_kazusa_style_lines`, `parses_json_and_tsv`, `rejects_a_text_with_too_few_codons`,
  `rscu_of_a_flat_table_is_one`, `best_codon_follows_the_weights`, `weighted_pick_is_deterministic_for_a_seed`.
- **T64 Settings.codon_tables.** Tests: `codon_tables_round_trip_through_the_file`, `malformed_codon_tables_are_dropped`
  (63 weights, NaN, negative, repeated name), `codon_tables_are_capped`.
- **T65 reverse_translate.rs.** Tests: `most_frequent_mode_uses_the_top_codon` (MW with ATG/TGG on top -> ATGTGG),
  `random_mode_is_deterministic_for_a_seed`, `degenerate_mode_reports_leucine_arginine_and_serine`,
  `degenerate_mode_is_exact_for_alanine_and_glycine`, `unknown_residues_become_nnn_with_a_warning`, `warnings_follow_the_language`.
- **T66 codon_tools.rs reverse-translate tab + import + wiring.** Tests: `import_table_reports_the_name_and_saves_it`,
  `import_rejects_an_unreadable_file`, `reverse_translate_dialog_shows_the_table_warning` (Harness EN/ES),
  `reverse_translate_outcome_builds_a_dna_document`, `reverse_translate_needs_a_protein_document`.
  Tests must not touch the real user config (per-thread settings file).

### 9c
- **T67 silent.rs.** Tests: `modify_codons_replaces_only_rare_codons`, `modify_codons_all_to_top_keeps_the_translation`,
  `modify_codons_refuses_a_range_that_is_not_a_multiple_of_three`, `silent_insertion_of_an_ecori_site_keeps_the_translation`,
  `silent_removal_of_an_ecori_site_removes_every_occurrence_in_the_window`, `silent_site_returns_nothing_when_unreachable`,
  `silent_hits_are_ranked_by_changed_bases`, `apply_changes_keeps_the_length`. Time `silent_site` on 10 kb in debug (< 1 s, else lower MAX_REGION).
- **T68 Modify codons + Silent site tabs, History application.** Tests: `codon_changes_go_through_history_and_undo_restores_the_sequence`,
  `scattered_codon_changes_keep_the_features`, `codon_tools_dialog_lists_hits` (Harness EN/ES),
  `codon_tools_needs_a_selection_that_is_a_multiple_of_three`.
- **T69 docs.** Phase 9 done in reduced form in `docs/snapgene-parity-plan.md` (tables in settings.json, CDS-derived table deferred,
  frames not persisted) + parity matrix rows; CLAUDE.md: specs `phase{1..9}`, "Siguiente" -> fase 10.

## Risks
- Frames lane touches geometry shared with wgpu snapshots: `frames_h` must be exactly 0 when Off. Verify in T61.
- Codon-usage advice is easy to over-trust: table name + warning visible in the dialog, not a tooltip.
- L, R, S have no single degenerate codon: warn per residue, never "fix" by picking.
- Silent-site combinatorics bounded by MAX_REGION, 3-codon windows, MAX_HITS. Local window only (may create a site outside it).
- Circular frames: a codon crossing the origin has its middle base at 0 or 1; make sure it is drawn once.

## Not verified by the planner
Existing `tests` modules in `ui::app` and `ui::sequence_viewer`; count of `Metrics {` literals; `MenuState.nucleotide` with no
document; real cost of `silent_site`; existing `amino_acids` tests with non-standard codes.

## Manual verification
1. Real plasmid, 3 frames: letters centred on each codon's middle base, matching ORF letters. 2. 6 frames: reverse frames read
the complement right to left; check a known stop. 3. Genetic code table 11 changes letters. 4. With frames on, select, copy,
search and click features still hit the right place. 5. Protein document from a CDS: protein, linear, mass equals the feature
menu's. 6. Import a Kazusa `.txt` and a `.json` table. 7. Reverse translate in all three modes; degenerate warns for L, R, S.
8. Modify codons on a CDS: protein identical, undo restores, features intact. 9. Silent EcoRI added inside a CDS: Enzymes tab
shows it, translation unchanged. 10. Repeat 6-9 in Spanish. 11. Restart: tables persist, frames back to Off.
