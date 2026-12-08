# Untangle log: behaviour-preserving refactor plan

Baseline: `cargo test` = 682 passed, 0 failed, 2 ignored; `cargo clippy --all-targets -- -D warnings` clean.
Six reader reports were checked against the code. This plan uses only claims verified in the source; wrong or unverifiable claims are in section E.
Line numbers refer to `dev` at 4415559.

---

## A. Decision log

- **F1. Delete dead code and no-op plumbing.**
  - `primer_designer.rs:149-156`: `is_open()` always returns true and `close()` is empty, so the guard at `:93-95` never fires.
  - `ui/layout.rs:30-39`: `centered_column` has no callers. `ui/layout.rs:348` has a stale `#[allow(dead_code)]` on `empty_state`, which `features_page.rs:26` uses.
  - `theme.rs:44-45`: `SP_2XL` is unused.
  - `feature_menu.rs:22, 758-764`: `COPY_WITH_ENDS = false` turns `tagged()` into the identity function.
  - `sequence_viewer.rs:511-517`: the `draw_primers` wrapper has one caller, `primer_designer.rs:890`, which discards the result.
  - `sequence_page::show` takes `top_pad`, which is always `0.0` (`seqview.rs:1287`, `sequence_editor.rs:142`).
  - `alignment_dialog.rs:45`: field `result` is never read and never set to `Some`. `alignment_dialog.rs:517`: `let _p = palette(ui)` is unused.
  - `accumulator.rs:26, 75, 344`: `other_count` is incremented and never read.
  - `formats/dna.rs:157-165`: the empty-ranges check cannot fire. `parse_range` never returns an empty vec, and `:253-259` already skips empty features.
  - `services/blast.rs:8-9, 78-80`: the `EMAIL` constant is always `None`.
  - `formats/abi.rs:164-167`: `_path` and `_expected_bases` are unused.
  - `formats/dna.rs:299`: `residues: Option<&str>` is always `Some` (`:147`).
  - `export.rs:7`: duplicated `//! //!` header line.
  - `fonts.rs:73-80`: the `italic()`/`bold_italic()` families are registered but never used.
  - `seqview.rs:176`: `pending_pcr_document` is written only by a test (`ui_tests.rs:1566`). Its production read at `app/layout.rs:597-603` always yields `None`.
  - `sequencing_results_page.rs:129`: the `_on_close` callback is never called, and the caller (`app/layout.rs:579-583`) discards the `bool` return. This is bug C1.
- **F2. Store the `.grsx` format in `session`, not in the UI.** One move fixes the inverted layer.
  - `session/grsx.rs:12`, `load.rs:5` and `save.rs:8` import `ui::seqview` through the `main.rs` alias.
  - The persisted `WorkspaceState` is defined in the UI (`seqview.rs:1025-1075`). Renaming a UI field silently changes the file format.
  - `session::save_session(&[&Document])` (`save.rs:78-89`) and `LoadedSession.documents: Vec<Document>` (`load.rs:16`) make session depend on the UI aggregate.
- **F3. Remove the legacy crate-root aliases and re-export hubs.** Each item then has one path.
  - `main.rs:15-22` aliases are used in 26 files. Example: `crate::restriction` vs `crate::analysis::restriction` (`map_panels.rs:9` vs `mapview.rs:16`).
  - `seqview.rs:8-13` re-exports analysis and ui items, which `feature_menu.rs:19`, `mapview.rs:21` and `digest_ui.rs:11` import through seqview.
  - `restriction.rs:6` re-exports `iupac::revcomp` (`search.rs:3`, `primer_insert.rs:12`, `feature_menu.rs:739`).
  - `job.rs:21` re-exports `MAX_DP_CELLS`.
- **F4. Give each value one table in core.**
  - The FASTA/GenBank extension lists appear 5 times: `formats/mod.rs:83, 95`, `export.rs:30, 32`, `app.rs:390`, `app/documents.rs:476, 507`.
  - The civil-calendar algorithm is copied: `time.rs:25-49` and `export.rs:278-312`.
  - Sequence normalisation is identical in `features/library.rs:266-273` and `features/matcher.rs:168-175`.
  - The restriction-site selection formula `(site.start + site.len - 1).min(n - 1)` appears 5 times: `digest_ui.rs:174`, `mapview.rs:793, 924, 1411, 1520`.
  - `analysis/sequencing/export.rs:8-16` is a pass-through wrapper for `export::write_atomically`, and pulls analysis up to the export layer.
  - Seed search is duplicated in `alignment.rs:858-900` and `:991-1033`. Only the cap differs (12 vs 32).
- **F5. Share the UI helpers that are copied verbatim.**
  - `normalize`: `primer_editor.rs:418-424` and `primer_insert.rs:538-544`.
  - ACGT check: `primer_editor.rs:426-430`, `primer_insert.rs:546-550`, `primer_preview.rs:669-673`, and in analysis `anneal.rs:273-275`.
  - Recent-list idiom (retain, insert, truncate, save): `documents.rs:179-186`, `session_actions.rs:31-37`, `session_actions.rs:108-116`.
  - Gel renderer copied: `map_panels.rs:269-447` vs `digest_ui.rs:529-722`. Lane building is copied too: `map_panels.rs:221-256` vs `digest_ui.rs:375-405`.
  - Alignment export dialog plus write copied: `alignment_results_page.rs:588-623` vs `msa_results_page.rs:1105-1142`.
  - Line chart copied: `charts.rs:72-320` vs `:356-613`. They differ only in tick format, X tick count and `fill`.
  - Query and target selectors copied: `alignment_dialog.rs:550-625` vs `:652-724`.
- **F6. Remove app-shell special cases.**
  - Menu Quit bypasses the command registry: `titlebar.rs:212-289` returns a `quit` bool instead of `HomeAction::Quit`, which `commands.rs:299` already provides.
  - `JobResult::Failed` and `JobResult::Cancelled` (`app/jobs.rs:688-700`) and the cancel button (`app/jobs.rs:791-796`) reset the alignment spinner on the *active* tab. That is not necessarily the tab whose job ran. This is bug C4.
  - Save cancellation is encoded as `SessionSaveError::InvalidSession` (`session_actions.rs:518-521`). `try_save_native` (`:589`) and `resolve_pending_open_session` (`:409`) then swallow every `InvalidSession`. That includes real internal errors from `session/save.rs:103-122, 204`.
- **F7. Use one pointer state machine for both maps.** `mapview.rs:870-977` (linear) and `:1467-1565` (circular) repeat the same drag, click, hover and context-menu logic. Only the geometry differs.
- **F8. Identify documents by a runtime `DocId`, not by tab index.** One fix removes several problems.
  - `AssemblyState.parts` and `PrimerChoice` (`assembly_page.rs:77-89`) persist after the dialog closes. `retain_candidates` (`:225-242`) drops only indices that are out of range. This is bug C2.
  - `CommonScanJob.doc_tab` with a `history.version` check (`app/jobs.rs:561-573`). Every fresh document has version 0 (`model/edit.rs:131`). This is bug C3.
  - `close_tab` hand-remaps `AlignmentResults.query_doc_tab` (`documents.rs:308-316`). Running jobs are not remapped.
  - `save_alignment_feature` guards a stale index by comparing names (`documents.rs:251-253`).
  - `alignment_dialog.query_doc`/`target_doc` and `SequenceDocInfo.0` are tab indices. The lookup `find(|(i,..)| *i == idx)` is repeated about 12 times in `alignment_dialog.rs`.
  - `feature_alignment_cache` is keyed by `doc_tab`.

---

## B. Execution batches

Rules for every batch:
- Run the batches sequentially in the same tree.
- Gate before finishing: `cargo build`, then `cargo clippy --all-targets -- -D warnings`, then `cargo test`.
- The expected test count is 682 plus the tests added so far, minus any test this plan explicitly deletes. The ignored count stays 2.
- If a deletion makes something else dead, delete it in the same batch.
- Do not edit snapshot PNGs. A failing snapshot means the step changed pixels: revert that step and report it.

### B1. Dead code. Risk: low.
**Goal:** delete F1 items without changing behaviour, except step 10, which is a labelled bug fix.
**Files:**
- `src/ui/primer_designer.rs`
- `src/ui/layout.rs`
- `src/ui/theme.rs`
- `src/ui/feature_menu.rs`
- `src/ui/sequence_viewer.rs`
- `src/ui/sequence_page.rs`
- `src/ui/seqview.rs`
- `src/ui/sequence_editor.rs`
- `src/ui/alignment_dialog.rs`
- `src/ui/fonts.rs`
- `src/ui/sequencing_results_page.rs`
- `src/ui/app/layout.rs`
- `src/ui/app/ui_tests.rs`
- `src/analysis/sequencing/accumulator.rs`
- `src/formats/dna.rs`
- `src/formats/abi.rs`
- `src/services/blast.rs`
- `src/export.rs`

That is 18 files, but every edit is a deletion.

**Steps:**
1. In `primer_designer.rs`:
   - Delete `is_open`, `close` and the `if !self.is_open() { return None; }` guard in `show`.
   - Replace the `let _ = draw_primers(` call at `:890` with `draw_primers_with_mismatches(painter, marks, &[], layout);`. Keep the same arguments in place and drop the `let _`.
   - Delete `draw_primers` from `sequence_viewer.rs`, and remove it from the `use` list at `primer_designer.rs:15`.
2. In `ui/layout.rs`, delete `centered_column`, and delete the `#[allow(dead_code)]` line above `empty_state`. In `theme.rs`, delete `SP_2XL` and its allow.
3. In `feature_menu.rs`, delete `COPY_WITH_ENDS` and `tagged()`. At each call site (`:588, :599, :611`), replace `tagged(x, ..)` with `x`.
4. Remove the `top_pad: f32` parameter and `ui.add_space(top_pad)` from `sequence_page::show`. Update the two callers. This is pixel-identical: `add_space(0.0)` advances the cursor by 0.
5. In `alignment_dialog.rs`, delete the `result` field, its init in `open()` (`:170`), its `Default` entry, and `let _p = palette(ui);` at `:517`.
6. In `accumulator.rs`, delete `other_count`. The match arm at `:344` becomes `_ => {}`.
7. Delete the unreachable block in `dna.rs:157-165`.
   - Change `parse_primers(xml, residues: Option<&str>, ..)` to take `residues: &str`, and pass `&residues` at `:147`.
   - Replace each `residues?` with `residues`. Keep the surrounding `Option` returns.
8. In `abi.rs`, drop the `_path` and `_expected_bases` parameters of `extract_chromatogram` and update its caller at `:158`. In `blast.rs`, delete `EMAIL` and the `if let Some(e) = EMAIL` block; `form` can then lose `mut`. In `export.rs:7`, delete the duplicated `//! //! ...` line.
9. In `fonts.rs`:
   - Delete the `italic()` and `bold_italic()` functions and the two `fonts.families.insert(italic()/bold_italic(), ..)` calls.
   - **Keep** the four `font_data` entries and the Proportional fallback list unchanged, so glyph fallback stays the same.
10. **Bug fix C1, as its own step.** Sequencing results tab:
    - Remove the `_on_close: &mut dyn FnMut()` parameter from `sequencing_results_page::show`.
    - In `app/layout.rs:575-584`, write `close_tab = sequencing_results_page::show(ui, state);`.
    - Also move the egui-memory signal into the state:
      - Add `pending_editor: Option<crate::analysis::sequencing::PairedConsensus>` to `SequencingResultsState`, initialised to `None` in `new`.
      - Add `pub fn take_editor_request(&mut self) -> Option<PairedConsensus>`.
      - In `show`, replace the `insert_temp(Id::unique("open_sequencing_editor"), ..)` at `:488-494` with `state.pending_editor = Some(paired.clone());`.
      - In `app/layout.rs`, take it right after `take_open_request` (`:582`) into a local, and call `self.open_sequence_editor(paired)` after the panel closure.
      - Delete the `editor_signal` block at `:907-919`.
    - **Test to add** (`ui_tests.rs`):
      - In the app the label "Close tab" is **not unique**: the tab strip uses the same text for every close button (`tabs.rs:106`, `layout.rs:72-75`). So test the page on its own:
        ```rust
        egui_kittest::Harness::new_ui_state(
            |ui, s: &mut (SequencingResultsState, bool)| s.1 |= sequencing_results_page::show(ui, &mut s.0),
            (SequencingResultsState::new(<report fixture used by the sequencing_results_* snapshot tests>), false))
        ```
      - Then `get_by_label(Command::CloseTab.label()).click()`, `run()`, and assert that `state().1` is `true`.
      - The app wiring is the one-line `close_tab = show(..)`.
11. Delete `DocumentDerived::pending_pcr_document` and the block that reads it at `app/layout.rs:597-603`, keeping `new_document` without `.or(pcr_document)`.
    - Rewrite test `document_created_during_a_frame_is_autosaved_in_that_frame` (`ui_tests.rs:1560`). Instead of setting the field, open the Edit menu (`titlebar::menu_title(Menu::Edit)`) and click `Command::DuplicateDocument.label()`, then `harness.step()`. Keep the assertions.
    - If that test cannot pass unchanged, revert this step only and report it.

**Must not change:**
- All snapshots.
- Copy actions copy the bare sequence.
- `.dna` import errors and warnings, byte for byte.
- BLAST form fields.

**Tests:** +1 (step 10).

### B2. `session` owns the `.grsx` format. Risk: medium.
**Goal:** session no longer depends on `ui`, except in test modules. The file format stays byte-identical.
**Files:**
- `src/session/{grsx.rs, load.rs, save.rs, mod.rs, tests.rs}`
- `src/ui/seqview.rs`
- `src/ui/app.rs`
- `src/ui/app/{documents.rs, session_actions.rs, tests.rs, ui_tests.rs}`
- `src/ui/job.rs`

**Steps:**
1. Move `pub struct WorkspaceState` **verbatim** from `seqview.rs:1025-1075` into `session/grsx.rs`.
   - Keep the derives, field order, doc comments and every `#[serde(default)]`.
   - Re-export it from `session/mod.rs` (`pub use grsx::{StoredDocument, WorkspaceState};`).
   - In `seqview.rs`, `use crate::session::{StoredDocument, WorkspaceState};`.
2. In `grsx.rs`:
   - Delete `use crate::seqview::...`.
   - Make `fn validated_data` `pub(crate)`.
   - Move the whole `from_document` / `to_document` pair out, as follows.
3. In `seqview.rs`, add the following. Inherent impls may live in any module of the crate.
   ```rust
   impl Document {
       /// Builds a document from an already validated stored document.
       pub fn from_stored(stored: StoredDocument) -> Self { /* body of old to_document after validation:
          from_data(stored.data), apply_workspace, copy the 3 storage paths, mark_saved */ }
   }
   impl StoredDocument {
       pub fn from_document(document: &Document) -> Self { /* moved verbatim */ }
       #[cfg(test)]
       pub fn to_document(&self) -> Result<Document, String> {
           let mut stored = self.clone();
           stored.data = self.validated_data()?;
           Ok(Document::from_stored(stored))
       }
   }
   /// Saves documents as a `.grsx` session (moved from `session::save_session`).
   pub fn save_documents(path: impl Into<PathBuf>, documents: &[&Document], active: Option<usize>)
       -> Result<(), crate::session::SessionSaveError>
   ```
4. In `session/save.rs`:
   - Delete the `&[&Document]` `save_session` and rename `save_session_snapshots` to `save_session(path, documents: &[StoredDocument], active_document)`.
   - `job.rs:18` and its call site use the new name.
   - The production callers that pass `&[&Document]` (`documents.rs:164`, `session_actions.rs:555, 697`) call `crate::ui::seqview::save_documents` instead.
   - `app.rs:290` calls `StoredDocument::from_document` as before.
5. In `session/load.rs`:
   - Change `LoadedSession.documents` to `Vec<StoredDocument>`.
   - In the loop at `:132-143`, replace `stored.to_document()` with:
     ```rust
     let mut stored = read_document(..)?;
     stored.data = stored.validated_data().map_err(|message| SessionLoadError::Invalid { path: path.to_path_buf(), message })?;
     ```
     The error variant and message stay identical.
   - The UI callers (`session_actions.rs:277, :339`) map with `Document::from_stored`.
6. In test modules only (`session/*` tests, `ui/app/tests.rs`, `ui_tests.rs`):
   - Replace `crate::seqview::Document` with `crate::ui::seqview::Document`.
   - Replace `session::save_session(&path, &docs, ..)` with `crate::ui::seqview::save_documents(..)`.
   - Replace `loaded.documents[i]` uses that need a `Document` with `Document::from_stored(..)`.
   - Upward imports in tests are accepted.
7. **Test to add** in `grsx.rs`: assert that `serde_json::to_value(WorkspaceState::default())` equals the literal JSON object with all current keys and their default values. This pins the format.

**Must not change:**
- `.grsx` bytes.
- Load error variants and messages.
- Saved and dirty state after load.
- Autosave.

**Tests:** +1.

### B3. Remove analysis/services aliases and the `revcomp` re-export. Risk: low (mechanical).
**Files:**
- `src/main.rs`
- `src/analysis/{orf.rs, orf_score.rs, search.rs, restriction.rs}`
- `src/ui/{display_panel.rs, primer_insert.rs, search_bar.rs, sequence_page.rs, seqview.rs, feature_menu.rs, mapview.rs, digest_ui.rs}`

**Steps:**
1. In `main.rs`, delete `use analysis::{genetic_code, orf, orf_score, restriction, search};` and `use services::blast;`.
2. Rewrite `crate::{genetic_code,orf,orf_score,restriction,search}::` as `crate::analysis::<same>::`. Rewrite `crate::blast` as `crate::services::blast`. Find them with:
   ```
   grep -rnE "crate::(genetic_code|orf|orf_score|restriction|search|blast)\b" src
   ```
3. Delete `pub use crate::analysis::iupac::revcomp;` from `restriction.rs:6`.
   - Callers import `crate::analysis::iupac::revcomp`: `search.rs:3`, `primer_insert.rs:12`, `feature_menu.rs:739`, `digest_ui.rs`.
   - `restriction.rs`'s own uses need `use crate::analysis::iupac::revcomp;`.

**Must not change:** anything. This batch only moves import paths.

### B4. Remove ui aliases and the seqview re-export hub. Risk: low (mechanical).
**Files:**
- `src/main.rs`
- `src/ui/{commands.rs, home.rs, newseq.rs, settings_window.rs, settings.rs, pcr_page.rs, app.rs, tabs.rs, toolbar.rs, seqview.rs, sequence_page.rs, feature_menu.rs, feature_draw.rs, mapview.rs, titlebar.rs, digest_ui.rs, job.rs}`
- `src/ui/app/ui_tests.rs`

That is about 19 files, with one-line edits.

**Steps:**
1. Delete the `use ui::{app, ...};` block in `main.rs`. In `main()`, write `ui::fonts::setup`, `ui::theme::...`, `ui::settings::...`, and `ui::app::GenoTools`.
2. Rewrite `crate::(app|feature_menu|home|icons|mapview|newseq|seqview|tabs|titlebar)` as `crate::ui::<same>`. In `app.rs:33`, `use crate::{export, formats, newseq, tabs, titlebar}` becomes `use crate::{export, formats}; use crate::ui::{newseq, tabs, titlebar};`.
3. Delete `seqview.rs:8-13` (`pub use` lines). Every importer then uses the home module:
   - `analysis::codons::{protein_kda, translation_of}`
   - `analysis::iupac::complement`
   - `analysis::layout::HIDDEN`
   - `ui::colors::display_color`
   - `ui::doc_tabs::DocTab`
   - `ui::feature_draw::{CodonStyle, draw_codon_letters, feature_tip}`

   seqview keeps private `use` lines for the items it needs itself.
4. Delete `pub(crate) use crate::analysis::alignment::MAX_DP_CELLS;` in `job.rs:21`. Importers use `crate::analysis::alignment::MAX_DP_CELLS`.

**Must not change:** anything.

### B5. One table per value in core. Risk: low.
**Files:**
- `src/formats/mod.rs`
- `src/export.rs`
- `src/time.rs`
- `src/features/{library.rs, matcher.rs}`
- `src/analysis/{restriction.rs, alignment.rs, sequencing/export.rs, sequencing/mod.rs}`
- `src/ui/{app.rs, app/documents.rs, digest_ui.rs, mapview.rs, sequencing_results_page.rs}`

**Steps:**
1. Extension tables. In `formats/mod.rs`, add:
   ```rust
   pub(crate) const FASTA_EXTENSIONS: &[&str] = &["fa", "fasta", "fna", "faa", "fas"];
   pub(crate) const GENBANK_EXTENSIONS: &[&str] = &["gb", "gbk", "genbank", "gbff"];
   /// Extensions accepted by Open and drag-and-drop.
   pub(crate) fn openable_extensions() -> Vec<&'static str> { [FASTA_EXTENSIONS, GENBANK_EXTENSIONS, &["dna"]].concat() }
   pub(crate) fn lowercase_extension(path: &Path) -> String
   ```
   - `lowercase_extension` returns `""` when there is no extension.
   - Use guards such as `e if FASTA_EXTENSIONS.contains(&e)` in `read_imported_path`, `export::write_path`, `documents.rs:476` (`grsx` stays its own arm) and `documents.rs:507`.
   - `app.rs:390` passes `&formats::openable_extensions()`.
   - Do **not** add `ab1`/`abi` to the openable list (see C12).
2. Calendar. In `time.rs`:
   - Add `pub fn utc_date() -> (i64, u32, u32)`. It returns `civil_from_days(now_seconds.div_euclid(86_400))`, using the same `unwrap_or(0)` on clock errors.
   - `export::today()` becomes `let (year, month, day) = crate::time::utc_date(); format!("{:02}-{}-{}", day, MONTHS[(month - 1) as usize], year)`.
3. In `features/matcher.rs`, delete `normalize`. Make `library::normalize_sequence` `pub(super)` and call it.
4. In `restriction.rs`, add `impl Site { pub fn selection(&self, n: usize) -> (usize, usize) { (self.start, (self.start + self.len - 1).min(n - 1)) } }`. Use it at the 5 sites listed in F4.
5. In `alignment.rs`, extract the duplicated seed search into one function:
   ```rust
   fn seed_windows(query: &[u8], target: &[u8], k: usize, cap: usize, cancel: Option<&AtomicBool>)
       -> Option<std::collections::HashSet<(usize, usize)>>
   ```
   - The body is `:858-900` with `12` replaced by `cap`. `margin` is computed inside from `query.len()`.
   - `find_best_local_match_impl` calls it with `cap = 12`; `find_local_matches_impl` with `cap = 32`.
   - **Keep `HashSet`.** Switching to `BTreeSet` is decision C8.
6. In `analysis/sequencing/export.rs`, delete `write_atomically` and drop it from `sequencing/mod.rs:12`. In `sequencing_results_page.rs`, `export_error` becomes:
   ```rust
   crate::export::write_atomically(path, contents.as_bytes()).err().map(|error| trf!("Could not write {}: {error}", "No se pudo escribir {}: {error}", path.display()))
   ```
   This is the same message.

**Must not change:**
- The set of accepted, openable and exportable extensions.
- GenBank `DD-MON-YYYY` dates.
- Local-match results.
- Restriction selection.
- Messages.

**Tests:** none new. The existing export and alignment tests cover these.

### B6. Shared UI helpers and app special cases. Risk: medium.
**Files:**
- `src/analysis/iupac.rs`
- `src/analysis/anneal.rs`
- `src/ui/{primer_editor.rs, primer_insert.rs, primer_preview.rs, titlebar.rs}`
- `src/ui/app/{storage.rs, documents.rs, session_actions.rs, jobs.rs}`
- `src/ui/app/tests.rs`

**Steps:**
1. In `iupac.rs`, add:
   - `pub fn is_acgt(sequence: &str) -> bool`, which checks that every byte is one of `A`, `C`, `G`, `T`.
   - `pub fn strip_whitespace_upper(sequence: &str) -> String`, with the body of `primer_editor.rs:418-424`.

   Then:
   - Delete `normalize`, `valid_dna` and `is_dna` in `primer_editor.rs`, `primer_insert.rs` and `primer_preview.rs`, and call these instead.
   - `anneal::is_concrete_dna(base: u8)` stays (it works per byte).
2. In `storage.rs`, add:
   ```rust
   pub(super) fn remember(list: &mut Vec<PathBuf>, path: &Path, file: &str)
   ```
   It does `retain(!= path)`, `insert(0, path.to_owned())`, `truncate(settings::current().recent_limit)` and `save_list(file, list)`.
   - Use it at `documents.rs:179-186`, `session_actions.rs:31-37` and `:111-115`.
   - Keep the `!path.exists()` early return in `remember_session`.
3. Route Menu Quit through `HomeAction::Quit`.
   - In `titlebar.rs`, `menu_entries` and `menus` return `()`. `menu_entries` always does `*action = command.action(st)`.
   - Delete the two `if menus(..) { close = true; }` branches (`:172-180`) and call `menus(ui, st, action);`.
   - The `HomeAction::Quit` arm (`app/layout.rs:804-810`) already shows the same unsaved prompt or quits.
4. **Bug fix C4, as its own step.** In `app/jobs.rs`, the `Failed` and `Cancelled` arms (`:688-700`) and the cancel button (`:791-796`) loop over all tabs:
   ```rust
   for tab in &mut self.tabs { if let Tab::Sequence(d) = tab { d.view.feature_ui.cancel_alignments(); } }
   ```
   - `cancel_alignments` only acts on a panel that is computing (`feature_menu.rs:211-221`).
   - Only one job runs at a time, so this hits exactly the originating document.
   - Add a getter to `FeatureUi` (mandatory, because `has_alignments_for_test` reads a field that cancel never touches):
     ```rust
     #[cfg(test)] pub(crate) fn alignments_computing_for_test(&self) -> bool
     ```
   - **Test to add** (`app/tests.rs`):
     1. Create two documents with one feature each.
     2. On tab 1, call `feature_ui.open_properties_at(Some(0), &feature)` and then `begin_alignments(&feature)`.
     3. Precondition: assert that the getter is `true`.
     4. Set `active = 2` and call `handle_job_result(JobResult::Cancelled)`.
     5. Assert that tab 1's getter is `false`. This fails before the fix.
5. Treat save cancellation as a result, not an error.
   - `save_session_active` returns `Result<bool, SessionSaveError>`:
     - `Ok(false)` when there are no documents (`:486-495`), with the message dropped. It was never shown, because `try_save_native` swallowed it.
     - `Ok(false)` when the dialog returns `None` (`:517-522`).
     - `Ok(true)` on success.
   - `try_save_native` becomes `self.save_session_active(choose_new_path)` with no `InvalidSession` arm.
   - `resolve_pending_open_session` matches `Ok(true)`, `Ok(false)` and `Err(e)`.
   - Behaviour changes only for internal `InvalidSession` errors from `session/save.rs`, which are now shown instead of ignored. List this in the PR.

**Must not change:**
- Quit prompts.
- The recent lists' order and limit.
- Primer validation messages.
- Cancel and no-document save stays silent.

**Tests:** +1.

### B7. Deduplicate gel, alignment export and chart rendering. Risk: medium (pixel-sensitive).
**Files:**
- `src/ui/{digest_ui.rs, map_panels.rs, alignment_results_page.rs, msa_results_page.rs, charts.rs, alignment_dialog.rs}`

**Steps:**
1. Gel renderer.
   - In `digest_ui.rs`, change `fn gel(..)` to `pub(crate) fn gel(ui, lanes, ladder, agarose, n, max_width: f32) -> (Option<(usize, usize)>, Rect)`.
   - The allocated width is `width.min(max_width)`. `digest_page` passes `f32::INFINITY`, which is identical to today.
   - In `map_panels.rs`, delete `render_gel` and call `digest_ui::gel(ui, &lanes, view.ladder, view.agarose, n, ui.available_width());`, ignoring the return.
   - Delete the literal colours there.
   - Accessibility change: the map-panel gel gains the "Electrophoresis gel" widget info. It is not a pixel change. Snapshot `map_with_pcr_and_gel_panels_compact` must stay identical.
2. Lane building.
   - Add `pub(crate) fn gel_lanes(sequence: &Sequence, view: &SeqViewState, derived: &DocumentDerived) -> Vec<Lane>` to `digest_ui.rs`, with the body of `digest_ui.rs:375-405`.
   - Use it in both pages. `map_panels.rs` keeps its `if lanes.is_empty()` message.
3. Alignment export.
   - Add to `alignment_results_page.rs`:
     ```rust
     pub(crate) fn export_text(title: &str, stem: &str, fallback_stem: &str, extension: &str, filter_name: &str, filters: &[&str], contents: &str, status: &mut Option<String>, error: &mut Option<String>)
     ```
     It holds the sanitiser, the `rfd` dialog, `write_atomically` and the two messages from `:588-623`.
   - Both `export_alignment` functions call it. The fallback stems stay `"alignment"` and `"msa"`, and the titles stay unchanged.
4. Line charts.
   - In `charts.rs`, rename the body of `multi_line_chart` to a private `fn draw_lines(ui, series, x_label, y_label, y_range, reference_lines, height, highlight, y_decimals: usize, x_ticks: usize, fill: bool) -> Rect`.
     - The tick label is `format!("{:.*}", y_decimals, value)`.
     - `num_x_ticks = x_ticks`.
   - `line_chart(..)` becomes `draw_lines(.., 1, 6, false)`.
   - `multi_line_chart(.., fill, ..)` becomes `draw_lines(.., 0, 10, fill)`.
   - Delete the old `line_chart` body. Keep the public signatures, so no caller changes.
5. Query and target selectors.
   - The two blocks are `if state.use_manual_query { .. } else { .. }` at `alignment_dialog.rs:544-624` and `if state.use_manual_target { .. } else { .. }` at `:647-723`.
   - Both manual `TextEdit`s are monospace 12. The blocks differ only in:
     - the state fields,
     - the hint text,
     - the egui id strings.
   - Extract `fn document_input(ui, which: &str, hint: &str, use_manual: bool, manual: &mut String, doc: &mut Option<usize>, range: &mut (usize, usize), seq_doc_infos: &[(usize, String, String, SeqKind)]) -> bool`. It returns whether the document selection changed, and the caller keeps any `matrix_choice` reset that follows.
   - Build ids with `format!("alignment_{which}_grid")` and `format!("alignment_{which}_doc")`, where `which` is `"query"` or `"target"`, so the egui ids stay identical.
   - Keep the spacing calls before and after each block in the caller, exactly as they are today.

**Must not change:** all snapshots, notably:
- `map_with_pcr_and_gel_panels_compact`
- `sequencing_results_*`
- `alignment_results_light_1280x720`
- `msa_results_*`
- `alignment_dialog_*`

**Tests:** none new.

### B8. One pointer state machine for the linear and circular maps. Risk: medium.
**Files:** `src/ui/mapview.rs`.

**Steps:**
1. Add a private function:
   ```rust
   fn map_pointer(
       response: &egui::Response, view: &mut SeqViewState, seq: &Sequence, derived: &DocumentDerived, n: usize,
       base_at: impl Fn(Pos2) -> usize,
       in_lane: impl Fn(Pos2, usize) -> bool,            // lane != HIDDEN && pointer inside that feature's band
       near_insertion: impl Fn(Pos2, usize) -> bool,     // pointer near insertion site `at`
       label_at: impl Fn(Pos2) -> Option<(usize, usize)>,
       sequence_at: impl Fn(Pos2, usize) -> Option<(usize, usize)>, // linear sequence rows; circular returns None
   )
   ```
   Its body is the linear block `:870-977`, with:
   - `linear_hit` replaced by `feature_hit(&seq.features, |i| in_lane(pos, i), base, |at| near_insertion(pos, at))`;
   - `feature_to_drag` using `in_lane(position, index)`;
   - the click priority kept as label, then feature, then sequence, then clear.
2. Replace `:870-977` with a call that passes:
   - `base_at = |p| base_at(p.x).min(n - 1)`;
   - the lane-band predicate;
   - the `shifts`/`INSERTION_REACH` test;
   - `label_rects` mapped through `Site::selection` (from B5);
   - the `show_bases` sequence-row test.
3. Replace `:1467-1565` with a call that passes:
   - `base_at = |p| pos_of(center, p, n)`;
   - the radius predicate `(distance - lane_radius(lane)).abs() <= BAND_W / 2.0 + 3.0`;
   - `near_angle`;
   - the label lookup;
   - `|_, _| None`.

**Must not change:**
- Drag, click, double-click, right-click and hover behaviour on both maps.
- Predicted ORFs stay non-draggable (`index < derived.annotation_count`).

**Tests:** coverage of map pointer handling is thin; only `mapview.rs:1579` and the minimap test exist. Add these before refactoring, and keep them green after:
- (a) Linear map: with `zoom = 4.0` on a linear demo document, drag horizontally across the empty map area with `harness`. Assert that `view.selection()` is `Some`.
- (b) Circular map: click on an annotated feature's band. Assert that the properties panel opens for that feature (`feature_ui` props are `Some`).

That is +2.

### B9. Runtime `DocId` instead of tab indices. Risk: high.
**Goal:** document identity survives tab closes. This fixes C2 and C3, and deletes the remap and name guards. Runtime only: never serialized, `.grsx` untouched.

**Files:**
- `src/ui/seqview.rs`
- `src/ui/app.rs`
- `src/ui/app/{layout.rs, jobs.rs, documents.rs}`
- `src/ui/job.rs`
- `src/ui/alignment_dialog.rs`
- `src/ui/alignment_results_page.rs`
- `src/ui/assembly_page.rs`
- `src/ui/feature_menu.rs` (`compute_feature_alignments_*` spell the tuple type `(usize, String, String, SeqKind)` at `:1219` and `:1228`; change `usize` to `DocId`)
- `src/ui/app/tests.rs`
- `src/ui/app/ui_tests.rs`

**Steps:**
1. In `seqview.rs`:
   - Add `#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)] pub struct DocId(pub(crate) u64);` and `static NEXT_DOC_ID: AtomicU64 = AtomicU64::new(1);`.
   - Add a `pub id: DocId` field to `Document`, set in `from_data` with `DocId(NEXT_DOC_ID.fetch_add(1, Ordering::Relaxed))`.
   - `duplicate`/`selection_copy` go through `from_data`, so they get fresh ids.
2. In `app.rs`, add:
   ```rust
   pub(crate) fn document_index(&self, id: DocId) -> Option<usize>
   ```
   It returns the position of the `Tab::Sequence` with that id.
3. Replace each tab-index identity with `DocId`:
   - `SequenceDocInfo.0` (`app/layout.rs:156-216` builds it from `document.id`; the `same_structure` check compares ids);
   - `AlignmentDialogState::{query_doc, target_doc}`;
   - `PairwiseJob::query_doc_tab` and `JobResult::Pairwise::query_doc_tab`, renamed `query_doc`;
   - `AlignmentResultsState::query_doc_tab`, renamed `query_doc`;
   - `CommonScanJob::doc_tab`, `FeatureAlignmentsJob::doc_tab` and their `JobResult` fields, renamed `doc`;
   - `CachedFeatureAlignments::doc_tab`;
   - assembly `Candidate::tab`, `Part::tab` and `PrimerChoice::tab`, renamed `doc`.

   Every `self.tabs.get_mut(doc_tab)` becomes `self.document_index(doc).and_then(|i| self.tabs.get_mut(i))`.
4. `start_pending_common_scan(tab_index)` and `start_pending_feature_alignments(tab_index)` keep their index parameter and read the id from the document.
5. In `close_tab`, replace the index-remap loop (`documents.rs:308-316`) with an id clear. Do this **before** `self.tabs.remove(index)`, reading the closed tab's id when it is `Tab::Sequence`:
   ```rust
   for each Tab::AlignmentResults(state): if state.query_doc == Some(closed_id) { state.query_doc = None }
   ```
   This keeps today's behaviour: closing the query document disables "Save as feature" (`alignment_results_page.rs:152`).
6. In `save_alignment_feature`, resolve `query_doc` through `document_index`. **Keep** the `doc.data.sequence.name == query_name` guard. Dropping it would let features land on a renamed document, which is a separate user decision.
7. Test updates:
   - Test tuples in `alignment_dialog.rs` use `DocId(n)`.
   - Rewrite `closing_tabs_keeps_alignment_results_on_their_query_document` (`app/tests.rs:1025`) to assert that the `query_doc` id still resolves to the "B" document after closing tab 1, and to `None` after closing B.
   - Rewrite `alignment_feature_is_not_added_to_another_document` (`:1050`): after `tabs.swap(1, 2)`, the feature now lands on the correct document (B), and `error` is `None`. **This is a deliberate behaviour change; list it in the PR.**
8. **Tests to add** (`app/tests.rs`):
   - (a) Assembly regression:
     1. Tabs Home, A, B, C. Put parts A and B in `assembly`.
     2. Set `open = false` and call `close_tab(1)`.
     3. Build candidates and call `retain_candidates`. Assert that the parts are exactly `[B]`.
     4. Expose a `#[cfg(test)] fn part_docs()` getter if needed.
   - (b) Common-scan regression:
     1. Tabs Home, A, B, C, all unedited.
     2. Build `JobResult::CommonScan { doc: B.id, revision: 0, .. }`.
     3. Call `close_tab(1)` and then `handle_job_result`.
     4. Assert that C has no `common_feature_matches` and B has them.

**Must not change:**
- `.grsx` output.
- Every UI flow where no tab is closed.

**Tests:** +2, plus the 2 rewritten.

---

## C. Real bugs found (verified)

Fixed as a side effect of a batch:

1. **The × button on the sequencing-results tab does nothing.**
   - Cause: `sequencing_results_page.rs:129` never calls `_on_close`, and `app/layout.rs:579-583` discards the returned `bool`.
   - Repro: run a sequencing analysis, then click × in the page header. The tab stays.
   - Fixed in B1, step 10.
2. **Assembly parts silently point at the wrong documents.**
   - Cause: parts are tab indices that persist after the modal closes (`assembly_page.rs:77-89, 144-151`), and `close_tab` does not remap them.
   - Repro:
     1. Open A, B, C, then open Assembly and add A and B.
     2. Close the dialog, close tab A, and reopen Assembly.
     3. The parts are now B and C.
   - Fixed in B9.
3. **Common-feature scan results applied to another document.**
   - Cause: the result is keyed by tab index plus `history.version`, and every unedited document has version 0 (`app/jobs.rs:561-573`, `model/edit.rs:131`).
   - Repro:
     1. Open unedited A, B, C (C large enough that the scan takes a moment). Start the scan on B.
     2. Close A before it finishes.
     3. B's matches land on C.
   - Fixed in B9.
4. **The alignment spinner stays stuck on the originating document.**
   - Cause: `Failed`/`Cancelled` (`app/jobs.rs:688-700`) and the cancel button (`:791-796`) reset the *active* tab.
   - Repro:
     1. Open feature properties on A so the alignments start.
     2. Switch to tab B and cancel the job card.
     3. A shows "computing" forever, because the request was already taken.
   - Fixed in B6, step 4.
5. Latent: internal save errors are swallowed as "cancelled" (`session_actions.rs:589, 409`). Fixed in B6, step 5.

Not part of the refactor. These need your decision:

6. **Quit → "Export sequences" exports at most the first dirty document, then cancels the quit.**
   - Cause: `export_warning` always returns `Some` for a sequence tab (`documents.rs:498-540`). So `export_active` always defers to the warning dialog and returns `Cancelled` (`:365-368`), and the loop at `:656-675` breaks after the first document.
   - Decision needed: queue one export per dirty document, or rename the button to "Export this sequence".
7. **`.dna` import opens as modified; FASTA/GenBank open clean.**
   - Cause: `session_actions.rs:41-52` uses `Document::from_data` and never calls `mark_saved`, unlike `Document::from_import` (`seqview.rs:296-306`).
   - Decision needed: is this intended because primers live only in sessions? If not, the fix is `Document::from_import(imported: ImportedSequence, source)` plus deleting the extension branch.
8. **Local-match ties are non-deterministic.**
   - Cause: candidate windows are iterated from a `HashSet` (`alignment.rs:873/903`, `:1006/1049`). Ties in rank and score (`:919-922`) and the overlap collapse (`:1061-1074`) depend on hash order.
   - Repro: run Find similar or feature alignments on a sequence with an exact repeat. Results can differ between runs.
   - Fix: `BTreeSet` (one word, two places). It prefers the leftmost window, so results change on ties.
9. **MSA ignores the full BLOSUM62 matrix when merging profiles.**
   - Cause: `msa.rs:655` uses `matrix.score()`, while pairwise uses `score_full()` (`alignment.rs:474`), even though the dialog offers "BLOSUM62 full" for MSA.
   - Impact: the simple and full choices give the same column scores.
   - Fixing it changes MSA output.
10. **"Save as feature" from pairwise results names the feature with the whole target sequence.**
    - Cause: `documents.rs:270` uses `alignment.target`, which is the full target residues (`alignment.rs:241, 757`). The `target` qualifier gets the full sequence too.
    - Repro: align document A against a 3 kb document B and click "Save as feature". A gets a feature named "Alignment: ACGT…(3000 bases)".
    - Fixing it needs the target's name in `AlignmentResultsState`.
11. **SnapGene single-base features make a `.dna` import fail.**
    - Cause: `dna.rs:449-454` rejects `start == end`. SnapGene ranges are 1-based and inclusive, so `range="5-5"` is one base and maps to `4..5`. `parse_primer_range` (`:482-489`) already accepts it.
    - Repro: import a `.dna` file with a one-base feature. The whole file fails with "has an empty range".
    - Check against a real SnapGene file before changing it.
12. **The open dialog and drag-and-drop cannot open `.ab1`/`.abi`, although `read_imported_path` supports them** (`formats/mod.rs:111-130` vs `app.rs:390`, `documents.rs:476`).
    - Today that branch is reachable only through a hand-edited recent-files list.
    - Decision needed: add the extensions, or delete the branch.
13. **GenBank export writes a non-standard location for an insertion site at the origin.**
    - Cause: `genbank.rs:311` prints `0^1`; GenBank positions are 1-based. For a circular sequence it should be `{len}^1`, which is what the on-screen `format_location` (`model/sequence.rs:22-23`) shows.
    - Internal round-trips still work.
14. **Errors in the user feature library are invisible.** `FeatureLibrary.warnings` is written (`features/library.rs:164, 223`) but never read, so a broken JSON file in the config dir is silently ignored.
    - Decision needed: surface the warnings, or delete the field.

---

## D. Proposed optimizations (not in the batches; ranked by payoff/effort)

1. **The alignment results page clones the whole `Alignment` every frame** (`alignment_results_page.rs:57`). `Alignment.query`/`target` hold full sequences (`alignment.rs:239-242`).
   - Fix: borrow instead, by splitting state and alignment into disjoint borrows.
   - Effort: S.
2. **Local-match search clones the full target string into every candidate alignment** (`alignment.rs:913, 1059`), up to 32 times per feature-vs-document job.
   - Fix: set `target` once on the chosen hits after the loop.
   - Effort: S.
3. **The project panel calls `path.is_dir()` for every visible row on every frame** (`home.rs:180`).
   - Fix: cache the flag next to `project_files` when the folder is read (`app/storage.rs:3-30`).
   - Effort: S.
4. **Paired sequencing reads and parses every paired file twice** (`accumulator.rs:696` then `:731-740`). Progress also stalls during the second pass.
   - Fix: keep the per-file accumulators from the first pass.
   - Effort: M.
5. **The assembly dialog runs `assemble()` and external-primer validation every frame** (`assembly_page.rs:765, 909`).
   - Fix: cache them keyed by (parts, orientations, options, residue lengths and revision), as `pcr_page` already does.
   - Effort: M.
6. **Every edit clones the full feature vector twice** (`model/edit.rs:196, 203`), and up to 200 edits are kept (`MAX_UNDO`).
   - Fix: store features only when they actually change.
   - Effort: M.
7. **Binary size: about 820 KB** for the unused `Inter-Italic` and `Inter-BoldItalic` TTFs (`fonts.rs:19-30`).
   - Fix: drop them from `font_data` and the fallback list.
   - Caveat: glyph fallback is unchanged only if Regular and Bold cover the same glyphs. Check the snapshots.
   - Effort: S.
8. **The MSA viewer formats a `trf!` hover string per row per frame** (`msa_results_page.rs:749`).
   - Fix: use a lazy `on_hover_ui`.
   - Effort: S.
9. The FASTQ reader allocates a new `String` per sequence line (`fastq.rs:252`), although the module doc says it reuses buffers. Effort: S.
10. The sequencing results page rebuilds several `Vec<f32>` per frame (`sequencing_results_page.rs:411, 456, 472, 538-587`). They could be cached in the state at construction. Effort: S.

---

## E. Considered and rejected

- Moving `TmParams` and the provenance constructors out of `analysis` to break the model↔analysis cycle: the `Pcr/OverlapParameters` mirrors already decouple the persisted format, and 16+ files would move for no single-place gain.
- Merging `session/save.rs`'s atomic write into `export::write_atomically`: the session writes a streaming ZIP with fsync, while export writes bytes. They have different contracts.
- Merging `draw_colored_bar_chart` into `charts::bar_chart`: margin, corner radius, value labels and the "No data" text differ, so merging changes pixels.
- Unifying the four byte-level complement functions (`tm.rs:51`, `anneal.rs:278`, `orf_score.rs:106`, `iupac.rs:27`): each handles unknown bases differently on validated hot paths. Small gain, and each site would need its own proof.
- A `SeqViewState` selection setter for the ~74 `anchor/head/caret` writes: most are drag-state transitions with different semantics, so a setter would not make a typical change land in one place.
- Copy and Select All are handled in both `sequence_page.rs:202-235` and `seqview.rs:797-817`: different input routes (an egui `Event::Copy` vs a menu action). Merging them needs the `Document` inside `sequence_page`, which is not worth the plumbing.
- Haiku claim "PCR search silently caps mismatches at 3": the UI range is `0..=3` (`pcr_page.rs:792`). Not a bug.
- Haiku claim "`ExportOutcome::Exported` is dead": `perform_export` returns it, and `app/tests.rs:476` asserts it.
- Haiku claim "`egui::Id::unique` per call is non-deterministic": it is a hash of its argument, so the sequencing signal worked. B1 removes it for clarity, not as a fix.
- Haiku UTF-8 slicing panic claims (`alignment.rs:721`, `alignment_dialog.rs:495`): unverified, and `.grsx` and imports keep residues ASCII.
- Splitting `app/layout.rs::ui` (~590 lines) or `feature_menu.rs::FeatureUi`: cosmetic file shuffling with no single-place payoff identified.
- Deleting the `#[cfg(test)]` duplicates in analysis (`tails.rs:95-134`, `seqview.rs:471-533`, `anneal.rs:124-136`): that is test-suite pruning, which is out of scope for this phase.

---

## F. Second pass (after B1-B9)

### F.1 Review of the applied diff

No unintended behaviour change found in the areas tests cover thinly:
- **B9 DocId.** `Document` is not `Clone`; every id comes from `from_data`, so duplicates and session loads get fresh ids. `editor_to_document` moves the `Document`, so its id survives the conversion. `close_tab` clears `query_doc` before `remove`, which keeps "Save as feature" disabled. The feature-alignment cache is cleared on every structure change (`app/layout.rs:189`), so stale ids never match.
- **B7.** `document_input` keeps the order: range reset, then the `range.0 > range.1` fix-up, then the caller's `seq_type`/`matrix_choice` reset (independent fields). The egui ids are unchanged. `export_text` keeps the sanitiser, the fallback stems, the titles and both messages.
- **B8.** `map_pointer` is the old linear block. The circular map passes `|_, _| None`, so its click order (label, feature, clear) is unchanged. Double-click, right-click and the `annotation_count` drag filter are unchanged.
- **B2.** `load_session` validates with the same error, and `Document::from_stored` replays the old `to_document` (workspace, three paths, `mark_saved`). The callers build documents after `retain`, but this cannot fail.
- **B6.** Only the planned change: internal `InvalidSession` errors are now shown. Titlebar Quit goes through `HomeAction::Quit` (it also sets `allow_close`, which is harmless because the window closes).

Leftovers checked:
- `pending_close`/`pending_export.0` (tab indices behind a modal). Shortcuts and pointer input are blocked by the modal, and jobs only `push`. However, `handle_dropped_files` (`app/layout.rs:648`) has no modal guard. Dropping a `.grsx` file replaces every tab (`open_session_now`, `session_actions.rs:353`):
  - When all documents are clean, this happens immediately: "Continue" in the export warning then writes **another document** to the user's chosen path.
  - With `pending_close` (the tab is dirty), it happens after the open-session prompt. The unsaved dialog then offers to save or discard a freshly loaded, clean tab.
  - Fix: B10.1.
- `AutosaveBuild` compares only the count (`app.rs:276-278`). `open_session_now` with the same number of documents in the middle of a build mixes old and new documents in the recovery copy (for example A then Y, with X missing). Fix: B10.2.

### F.2 Batches

#### B10. Identity and leftovers from B9. Risk: low.
1. **`session_actions.rs:353` (`open_session_now`) and `:273` (`restore_recovery`).**
   - Change: right after each `self.tabs.retain(|tab| matches!(tab, Tab::Home));`, add `self.pending_close = None; self.pending_export = None;`.
   - Must stay: the unsaved dialog and the export warning behave the same when no session is opened behind them.
   - Test (`app/tests.rs`):
     1. Set `pending_export = Some((1, path, "w".into()))`.
     2. Call `open_session_now` on a saved 1-document session.
     3. Assert that `pending_export.is_none()`.
2. **`app.rs:257-296` `AutosaveBuild`.**
   - Replace `document_count: usize` with `ids: Vec<DocId>` (`documents.iter().map(|d| d.id).collect()` in `new`).
   - `matches_session` becomes `documents.iter().map(|d| d.id).eq(self.ids.iter().copied())`.
   - `is_complete` becomes `self.next == self.ids.len()`.
   - Also delete the write-only field `active_index`: its param in `new`, the assignment at `session_actions.rs:160`, and the local at `:188`. The write already uses the fresh `active_session_index()` at `:169`.
   - Must stay: a mismatch falls through to a fresh build, as today. Edits do not restart a build.
3. **`app/layout.rs:278-280`.**
   - Delete the `Arc::as_ptr(&self.sequence_doc_infos)` hash and its comment. The `document.id` hash below it now distinguishes replaced documents, and a structure change clears the cache anyway.
   - Must stay: the hash still covers `sequence_doc_revisions` and the ids.
4. Stale comments:
   - `alignment_dialog.rs:16, 18` "Índice de la pestaña…" becomes "Documento para query/target (None = secuencia manual)."
   - `alignment_results_page.rs:22` becomes "Documento query (para "Save as Feature")."
   - Delete the orphan comment `alignment_dialog.rs:140` "// Lista de documentos de secuencia (identidad, nombre)".

**Tests:** +1.

#### B11. Pass-throughs left by B6. Risk: low.
1. **`session_actions.rs:559-566`.**
   - Delete `try_save_native`, which is now a pure pass-through.
   - Callers `session_actions.rs:554`, `app/jobs.rs:109` and `app/documents.rs:677` call `self.save_session_active(..)` with the same argument.
   - Must stay: the `Ok(true)`/`Ok(false)`/`Err` handling at each caller.
2. **Window × button: second Quit path.**
   - `titlebar::show` (`titlebar.rs:105-182`) returns `()`. At `:157` write `if traffic_lights(ui, rect, maximized) { *action = HomeAction::Quit; }`, and fix the doc comment.
   - In `app/layout.rs:380-407`, drop `close_clicked`. The guard becomes `if os_close && !self.allow_close { if self.has_unsaved() { send CancelClose; self.quit_pending = true; } else { self.remove_stale_recovery(); } }`.
   - Must stay: the × button shows the unsaved prompt when there are dirty tabs, otherwise it removes the stale recovery and closes. The OS close keeps `CancelClose`.

**Tests:** none new. Existing quit and close tests must stay green.

Not proposed: a modal guard in `handle_dropped_files`. It would silently drop files dropped onto the alignment, assembly and sequencing dialogs; B10.1 fixes the only index hazard. `pending_close` as `DocId`: SequenceEditor tabs make it larger than B10.1 for the same effect.

## G. Test pruning

Baseline: 690 pass, 2 ignored. Three `cargo test` runs and one `--test-threads=1` run: all green, nothing flaky observed. `cargo test -- --ignored`: both benchmarks pass. `i18n::lang` and `settings::current` are thread-local under `cfg(test)`, so the `set_lang`/`set_current` calls do not leak between tests. Binary-only crate (no `lib.rs`), so tests run in one process.

### G.1 Test-only copies of production logic

1. **`analysis/tails.rs:95-133` `apply_tail` + `normalize` (`#[cfg(test)]`).** No production caller; the app only uses `catalog()` and `TailKind::tail_sequence()` (`primer_insert.rs:448`).
   - `applies_tag_tail` (`tails.rs:156`): remove. It only checks the test-only copy, so no shipped code can regress under it.
   - `rejects_invalid_binding` (`tails.rs:169`): remove. Same reason; the binding validation it checks exists only in the copy.
   - `applies_restriction_tail` (`tails.rs:140`): rewrite to `assert_eq!(tail.tail_sequence(), "GGGGAATTC")` (spacer before site, the shipped behaviour).
   - Then delete `apply_tail`, `normalize` and the `#[cfg(test)] use Primer`.
2. **`ui/seqview.rs:471-532` `scan_common_features` (`#[cfg(test)]`).** This copies `start_pending_common_scan` (`app/jobs.rs:380`), `run_common_scan` (`job.rs:329`) and the apply step (`jobs.rs:571-596`).
   - `common_feature_scan_and_annotation_are_undoable` (`seqview.rs:1617`): rewrite. Get the T7 hit from `crate::features::scan(FeatureLibrary::shared().entries(), &residues, &MatchOptions::default())`, then keep the `annotate_common_match` / undo / dirty asserts.
   - `common_feature_scan_finds_short_features` (`seqview.rs:1651`): move it into the `job.rs` tests. Run `BackgroundJob::start(JobRequest::CommonScan(CommonScanJob { start: 2, end: len, .. }))` and wait with `wait_for_result`. Assert that both names are found and that the ranges are shifted by `start`; nothing tests this offset today.
   - Then delete `scan_common_features`.
3. **`ui/sequence_viewer.rs:165-225` `primer_marks` (`#[cfg(test)]`).** This copies the lane packing in `primers_page::build_search_results` (`primers_page.rs:225`).
   - `circular_primer_is_split_into_two_ranges` (`sequence_viewer.rs:1090`): remove. `circular_hit_uses_two_ranges`, `tail_is_excluded_from_search` and `changing_color_refreshes_marks` (`primers_page.rs:952/922/905`) already guard the same behaviour through the real path.
   - `circular_directions_have_independent_lanes` (`sequence_viewer.rs:1110`): move it to the `primers_page.rs` tests. Use a `Fixture` with two primers `ACGA`, `TCGT` on circular `GAAAC`, then `assert_eq!(primer_lane_counts(&results.marks), (1, 1))`.
   - `primer_bases_follow_both_directions` (`:1120`) and `circular_bases_continue_across_origin` (`:1141`): keep the `primer_base_at` asserts. Build each `PrimerMark` as a literal with its known `site`/`ranges`, as `primer_preview.rs:435` does, instead of calling `primer_marks`.
   - Then delete `primer_marks` and its `#[cfg(test)]` imports (`sequence_viewer.rs:5-12`).
4. Kept, because each is a thin wrapper over production code:
   - `anneal::find_exact` (`find_matches` with zero mismatches).
   - `alignment::{dna_global, protein_global, align_global_dna, align_local_dna, align_global_protein}`.
   - `msa::progressive` (`progressive_impl` with no cancel token) and `MsaTree::leaves`.
   - `seqview::Document::to_document` (`validated_data` + `from_stored`, the same pieces `load.rs:135` and `session_actions.rs:275` use).

### G.2 Tests that cannot fail or duplicate another

5. `seq_colors_defined` (`ui/charts.rs:718`): remove. It asserts that two constants are not `TRANSPARENT`; only a deliberate edit to a constant could fail it, and no behaviour depends on that check.
6. `selected_row_text_has_adequate_contrast_in_both_themes` (`ui/layout.rs:459`, plus its `blend`/`luminance`/`contrast` helpers): remove. `text_tokens_meet_wcag_aa_on_both_surfaces` (`theme_contrast_tests.rs:35`) already asserts `fg` ≥ 4.5:1 over `selection` on `surface`.
7. `search_ignores_case_and_surrounding_spaces` (`ui/primer_insert.rs:623`): rewrite. It compares two filter results with each other, so a filter that matches nothing still passes, and the `else { return; }` skips every assert on an empty catalogue. Use `let index = order[0];` and assert that both the lowercase and the padded uppercase queries `.contains(&index)`.
8. `search_preserves_original_indices` (`ui/primer_insert.rs:643`): drop the `else { return; }`; use `order[0]`.

### G.3 Tests that can fail without a bug

9. `autosave_failure_is_reported_without_setting_an_error` (`ui/app/tests.rs:313`): fix the timing. It gives the worker thread 100×5 ms = 0.5 s, which a loaded machine can exceed. Poll until an `Instant` deadline of 10 s, as `job.rs` `wait_for_result` does.
10. `genbank_round_trip` / `fasta_round_trip` (`export.rs:321/382`): fix the temp paths. They use the fixed names `genotools_roundtrip.{gb,fasta}`, so two concurrent `cargo test` processes (two worktrees, CI matrix) overwrite each other's file. Add `std::process::id()` to the name, as the other temp paths do.
11. Lower risk, optional: `job.rs` `wait_for_result` (3 s) and `finished_job_does_not_end_with_a_false_error` (`app/tests.rs:816`, 4 s cap). These only bound a hang; raising them to 10 s costs nothing.

### G.4 Ignored tests

- `benchmark_sequence_info_cache_1mb_and_10mb` (`app/tests.rs:745`) has no assert, and `benchmark_project_folder_5000_files` (`:774`) asserts a count. Both are manual benchmarks behind `#[ignore]` and never give false safety in the normal run. Keep both.

**Counts:** remove 5 tests (`applies_tag_tail`, `rejects_invalid_binding`, `circular_primer_is_split_into_two_ranges`, `seq_colors_defined`, `selected_row_text_has_adequate_contrast_in_both_themes`). Rewrite or retarget 8 (`applies_restriction_tail`, 2 common-scan, 3 primer-mark, 2 enzyme search). Fix 3 flaky (`autosave_failure…`, `genbank_round_trip`, `fasta_round_trip`). Delete 3 test-only production copies (`apply_tail`+`normalize`, `scan_common_features`, `primer_marks`). Net test count: 690 → 685.

## H. Reconciliation

Every finding in the six reader reports that sections A-G do not already decide is listed below, checked against the current tree (685 pass, 2 ignored). Each one is either fixed in B12, put on the user-decision list, or rejected in one line.

### H.1 B12. Small fixes. Risk: low.

Rules: the same as section B. Run the gate after each step. Expected count at the end: 685 + 3 = 688 passed, 2 ignored. Snapshots must not change. If one does change, revert that step and report it.

1. **Settings bounds in one place** (`ui/settings.rs`, `ui/settings_window.rs`). The two files do not disagree today: `invalid_ranges` checks order only, `drag` clamps, and GC/product `>=` is the same as `!(<)`. But the literals are copied in both files, so a drifted edit would silently reset saved settings on load.
   - In `settings.rs`, add `pub const PRIMER_LEN: RangeInclusive<usize> = 10..=60;`, `PRIMER_TM: RangeInclusive<f64> = 40.0..=80.0`, `TM_DIFFERENCE: RangeInclusive<f64> = 0.5..=10.0`, `GC_PERCENT: RangeInclusive<f64> = 0.0..=100.0`, `PRODUCT_LEN: RangeInclusive<usize> = 20..=20_000`.
   - In `sanitized`, replace the literals 10, 60, 40.0, 80.0, (0.5..=10.0), 0.0, 100.0, 20, 20_000 with `*CONST.start()` / `*CONST.end()` / `CONST.contains(..)`. The boolean expressions stay otherwise identical.
   - In `settings_window.rs:312-348`, pass the consts to `drag` (consts are inlined, so no clone is needed). At `:331`, use `.range(TM_DIFFERENCE)`. The reaction range `0.001..=100_000.0` stays.
   - Must stay: the same accepted and reset values.
2. **Home "Open" rows** (`ui/home.rs:262-281`). Replace the array and the `match` with its catch-all `_ => HomeAction::OpenSession` by an array of pairs: `[(Command::NewSequence, HomeAction::NewSequence), (Command::OpenFile, HomeAction::OpenFile), (Command::OpenFolder, HomeAction::OpenFolder), (Command::OpenSession, HomeAction::OpenSession)]`. Iterate it by value, keep the `OpenFolder` skip, and on activation do `*action = home_action`. Must stay: the same rows, order and actions.
3. **One recovery path** (`ui/app/session_actions.rs:244`, `ui/app/storage.rs:107-112`). The Discard branch calls `discard_recovery()`, which uses `recovery_path()`, while the writer and `remove_recovery_copy` use `self.autosave_path()`. They are equal in production and different under `cfg(test)`.
   - Replace the call with `if let Some(path) = self.autosave_path() { let _ = std::fs::remove_file(path); }`.
   - Do not call `remove_recovery_copy`: its `recovery_available` guard would skip the delete.
   - Delete `discard_recovery` and its import.
   - Must stay: production deletes the same file.
4. **Common-feature commands enabled only when they can act** (`ui/commands.rs:263`). Today `ToggleCommonFeatures | ScanCommonFeatures | OpenFeatureLibrary => st.sequence_docs >= 1` is true on a Home or results tab, but the actions (`app/layout.rs:837-872`) act only on an active `Tab::Sequence`, so the item does nothing.
   - Change the arm to `=> st.has_doc`.
   - None of these three is in `TOOLBAR`, so no snapshot changes.
   - **Test to add** in the `commands.rs` tests: build a `MenuState` with `has_doc: false, sequence_docs: 1`, and assert that all three are disabled and that `OpenAlignmentDialog` is enabled.
5. **ORF verdict string from one source** (`analysis/layout.rs:65`, `ui/colors.rs:51`). Replace `Some("unlikely")` with `Some(Verdict::Unlikely.label())`, importing `crate::analysis::orf_score::Verdict`. The writer is `orf_score.rs:61`.
6. **One 3′ window constant** (`ui/primers_page.rs:24`, `ui/primer_preview.rs:23`). Make `primers_page::THREE_PRIME_WINDOW` `pub(crate)` and delete the copy in `primer_preview.rs`; import it there. Above the const, add `// The "last five" help texts (primers_page.rs:201, primer_preview.rs:278) spell this value.` Leave the texts unchanged.
7. **Block width from `GROUP_SIZE`** (`ui/sequence_viewer.rs:118, 130, 132`, `ui/sequence_page.rs:280`). Replace `11` with `(GROUP_SIZE + 1)`, `10` with `GROUP_SIZE`, and `9` with `(GROUP_SIZE - 1)`. Use `as f32` in the float lines (`11.0`, `10.0`, and `10.0` in `.min(10.0)`). Import `GROUP_SIZE` in `sequence_page.rs`. The values are identical.
8. **One primer penalty** (`analysis/primer_design.rs:237-238`, `analysis/assembly_primers.rs:477-478`). Add `impl DesignOptions { pub(crate) fn penalty(&self, tm: f64, len: usize) -> f64 { (tm - self.preferred_tm).abs() + 0.1 * len.abs_diff(self.preferred_len) as f64 } }` and call it at both sites. The expression and its evaluation order are unchanged, so the floats are bit-identical.
9. **Test name** (`report.rs:389`). Rename `report_contains_persistent_content_but_not_runtime_warnings` to `report_contains_document_content_and_warnings`. It asserts `contains("temporary")`, and `markdown` renders warnings. See decision H.2-5.
10. **Empty `if` bodies** (`ui/display_panel.rs:443-465`). Make both blocks plain statements: `ui.checkbox(..).on_hover_text(..);`. Keep the labels and hover texts.
11. **Dead field** (`ui/sequence_editor.rs:17-18, 86, 140`). `marks` is always `Marks::empty()`. Delete the field and its init, and pass `&Marks::empty()` at the call.
12. **Wrong comments.**
    - `analysis/anneal.rs:122`: delete "Conserva la API que utiliza actualmente la interfaz." (`find_exact` is `cfg(test)`).
    - `model/sequence.rs:124-125`: delete the two "En la migración de Document…" lines.
    - `ui/alignment_dialog.rs:376`: move the doc line "Accepts FASTA or a whitespace-separated list…" to just above `fn parse_manual_sequences` (`:383`), which has no doc comment.
13. **One-value flag** (`ui/app/documents.rs:340`). Remove `choose_new_path` from `export_active`. Use `let target = document.storage.export_path.clone().or_else(|| self.export_dialog(document));`, keeping the borrow scope. Update the callers `documents.rs:659`, `jobs.rs:89` and `layout.rs:720`.
14. **Project listing read once** (`ui/app/documents.rs:187-196`, `ui/app/layout.rs:670-679`). Add `pub(super) fn load_project_files(&mut self, folder: &Path)` to `documents.rs`, holding the `match read_project_files` block. `open_project` calls it with `&path`; `RefreshProjectFiles` calls it with `&folder`.
15. **One `.grsx` extension rule** (`ui/app/session_actions.rs:505-513, 613-621`). Add `fn with_session_extension(path: &mut PathBuf)` in `storage.rs`, holding the `extension … eq_ignore_ascii_case("grsx") … set_extension("grsx")` block, and call it at both sites.
16. **Recent-list file names** (`app.rs:417-418`, `app/layout.rs:255-257, 665`, `app/storage.rs:59`, `app/documents.rs:183`, `app/session_actions.rs:31, 105`). Add `pub(super) const RECENT_FILES: &str = "recent_files.txt";` and the same for `RECENT_PROJECTS` and `RECENT_SESSIONS` in `storage.rs`, and use them. Tests (`app/tests.rs:797-802`) may keep their literals.
17. **Consensus FASTA export** (`ui/sequencing_results_page.rs:402-410` and `:766-780`). Extract `fn export_consensus(state: &mut SequencingResultsState, consensus: &Consensus)`, holding the `FileDialog` (same filter and file name), `to_fasta` and `export_error`. Use the consensus type the two blocks already use. The second site keeps its `consensus.is_some()` gate. Button labels stay at each site.
18. **Inline matrix copy** (`ui/alignment_dialog.rs:779-783`). Use `let selected_matrix = effective_matrix_choice(state);`.
19. **Bug: stale internal primers after a source edit** (`ui/assembly_page.rs`). `retain_candidates` (`:237-254`) invalidates only when the part count changes. Edit a part's sequence after "Design internal primers" and the old primers stay, and they are used on Create.
    - Add `pub revision: u64` to `Candidate`. Fill it with `revision: document.history.version` at `app/jobs.rs:217`, and with `revision: 0` in the test constructors (`assembly_page.rs` tests).
    - Add `internal_for: Vec<(DocId, u64)>` to `AssemblyState` (`Default`/`new`: empty).
    - Add a private `fn part_revisions(&self, candidates) -> Vec<(DocId, u64)>`, mapping each part to its candidate's `(doc, revision)`.
    - On success at `:965`, set `state.internal_for = state.part_revisions(candidates)`.
    - At the end of `retain_candidates`: `if !self.internal_primers.is_empty() && self.internal_for != self.part_revisions(candidates) { self.invalidate_internal_primers(); }`.
    - Must stay: every existing invalidation, and no redesign without the button.
    - Limit: reaction-only changes do not bump `history.version`, so they are not detected (same as today).
    - **Test to add**: design internal primers for two candidates with `revision: 0`, then call `retain_candidates` with the same docs at `revision: 1`. Assert that `internal_primers` is empty. Also assert that the same call with `revision: 0` keeps them.

Final sweep after B12: no further item clears the bar. Every remaining duplicate is either pixel-sensitive (see E) or would change text or messages.

### H.2 Needs user decision (not in B12)

1. **Assembly internal primers ignore the user's primer settings.** `assembly_page.rs:962` uses `DesignOptions::default()`, while the designer uses `settings::current().primer_design` (`primer_designer.rs:75`). Recommended: use `settings::current().primer_design`. Sanitized settings always pass `validate_design_options`.
2. **Opening a session drops alignment, MSA and sequencing result tabs without a prompt** (`session_actions.rs` `tabs.retain(Home)`; `has_unsaved` covers documents only). Recommended: keep as is, since results are re-computable.
3. **Sequencing dialog silently ignores files after 16 pairs** (`sequencing_dialog.rs:66, 74`). Recommended: show a notice naming the skipped count.
4. **`.dna` with an out-of-range feature fails the whole import, while GenBank warns and skips** (`dna.rs` parse_features vs `genbank.rs:242-250`). Recommended: warn and skip, as GenBank does (check together with C11).
5. **The report renders runtime warnings** (`report.rs:113-120`). The old test name said it should not. Recommended: keep rendering them (B12.9 renames the test).
6. **The primer preview defaults to 1 mismatch and the primers list to 0** (`primer_preview.rs:155` vs `PrimersState::default`). Recommended: keep. They answer different questions.

### H.3 Rejected (one line each; "done" = already handled in A-G)

**core.md**
- D1/D2/D4/S1-S4/S6/H1/H5/H12/H13/N1/N7/N9/S8/SC5 fastq/edit clones: done (F1-F4, C7, C14, D6, D9, E).
- D3 three atomic writes: E.
- D5 FeatureType's four tables: each maps a different vocabulary (GenBank, label, serde).
- D6 BOM strip ×3: one call per format reader, nothing shared to break.
- D7 matcher fwd/rev: strand-specific coordinates, and merging needs a closure for 15 lines.
- D8 GC/Q30 counting: per-read vs per-record paths with different inputs.
- D10 abi lookup ×2: two 5-line reads in one file.
- D11 range grammars: different formats.
- D12: C13.
- D13 field mirrors: they decouple the file format (E).
- D14 error types: per-format variants.
- D15 identical `tr!` arms: same word in both languages.
- H2/H3/H4/H6-H11/H14/H15: documented design, not defects.
- N2: E.
- N3-N6/N8: one-call imports or visibility nits.
- S5 test-only APIs: G.
- S7 accumulator "dna_global" comment: true (`dna_global() == default()`).
- SC1 silent clamps and defaults: input sanitising of external formats. Changing them changes import results.
- SC2: no finding.
- SC4 `LengthHistogram::new(10000)`: a bin ceiling, not the cycle cap. `is_multiple_of(10000)`: a progress cadence.

**analysis.md**
- 1: C9. 2/X2: C8.
- 3/X3/H13: a documented cell budget. The UI enforces it before the call.
- 4/X6: E.
- 5/S1/S2: G, and B12.12 fixes the comment.
- 6/D10: different budgets for different searches.
- D5 validation copies: different messages and checks (assembly has no product or flank).
- D4: B12.8.
- 7: "unlikely" is B12.5. "source" is the INSDC keyword, like "CDS", which is also literal.
- 8: done (B3, E). 9/D1/D2: E, B3.
- 10/X9/X10: lane cap and table parse are by design; the enzyme table is static.
- D3: B6 for the UI. Analysis copies validate different inputs.
- D6: `primer_design.rs:360` builds a user message, so it is not a recomputation.
- D7-D9/D11-D13/D15-D17/D20/D22: per-algorithm code. Merging DP or remap changes hot paths for no single-place gain.
- D14: B5. D18/D19: B12.5 and above. D21: B7.
- H1-H12/H14/H15: documented contracts.
- N4-N8: B3 or design.
- S3: allows on functions that really take many parameters. S4: a duplicate doc line is cosmetic.
- X4/X7/X8/X11-X20: heuristics or documented caps. Changing them changes results.
- X5: E. X21/X22: no finding.

**ui_primers.md**
- GC/Tm in UI: `thermo` returns `None` for <2 nt or non-ACGT, while the UI shows GC independently of Tm, so swapping changes the display.
- Tm/GC formats and ΔTm: display-only. Unifying changes text.
- Primer construction vs tails: G removed the copy.
- normalize/valid_dna: B6.
- Sort key, wrap split and unique-name loops: 2-5 lines each, with different name schemes.
- Cancel label ×3, label wrappers, PCR index defaults: one-liners.
- 3′ window: B12.6.
- Export dialogs: B7.
- egui ids, footer height, call order, Enter guards, cross-page state, pending_message: by design.
- Assembly per-frame `assemble`: D5.
- Internal-primer cache: B12.19.
- Tab index: B9.
- Domain logic in UI (codon table, preview geometry, designed-mode mapping): one consumer each.
- Settings bypass: H.2-1.
- `jobs.rs` building `Candidate`: needs a new layer for one call.
- `template_source` clone, digest reading PCR lanes: by design.
- `pending_pcr_document`, no-op methods, `draw_primers`: B1.
- Silent clamps (`pcr_page:424`, `assembly:728`): they keep min ≤ max and are visible in the field.
- PCR `selected` survives option changes: filtered `< len`, and the product list reorders only on new results. Minor.
- Magic widths, "—" for no Tm, touched-validation, per-frame compare: UX or design.

**ui_results.md**
- Alignment export, `write_atomically`, line charts, selectors, `result` field, `_p`, `SP_2XL`, italic fonts, `_on_close`, the egui signal, the `Alignment` clone, per-frame Vecs, the MSA hover string: done (B1, B5, B7, D).
- Consensus FASTA ×2: B12.17. Effective matrix copy: B12.18. Misplaced doc comment: B12.12.
- Viewer colours, `flush_run`, stat chips, chart margins, "No data", axis code, `draw_colored_bar_chart`, dialog width, viewer constants, scrollbar allowance, chart height 180, card width 110: pixel-sensitive (E).
- `format_size` vs `base_count`: different units.
- SeqType↔SeqKind map, type validation ×2, manual parse filters: 3-line matches inside one file.
- Doc lookup ×12: B9 kept the tuple. A map gains little at ≤ a few documents.
- Settings bounds: B12.1.
- `text_button`/`text_action`, `primary_action`: different return types; 6 callers.
- Request→job copies, busy gate ×3, modal plumbing: small, with differing messages.
- Path filters, 16 literal: H.2-3.
- Ruler separators, name ellipsis, leaf lookup, residue counting, conservation 0.8 vs 0.7 (Clustal symbols follow Clustal's own thresholds): display rules.
- Chromatogram vs chart palettes: deliberate per-view colours.
- `Id` styles: E.
- Hidden links (settings and language globals, theme watcher, chromatogram cache and undo, job language, dialog `open`): by design.
- Chromatogram→sequence_viewer, job→feature_menu: a move with no single-place gain.
- Domain logic in pages, internals read, `pub` Settings fields: E-style shuffles.
- `both_documents_have_types` and `cfg(test)` in `BackgroundJob`: test scaffolding.
- `SequencingDialogState::new`, the "Manual {}" placeholder, `result.take()`, `unpaired` copy: cosmetic.
- Thread panic lost: needs `catch_unwind`; rare.
- Fixed progress steps, cancel drops a finished result: by design.
- Size guards in UI text: informational.
- Swallowed metadata "?", MSA `unwrap_or`, chromatogram fallbacks: harmless display fallbacks.
- `alignment_dialog:258` None: the button is enabled only when `can_run_alignment` holds.
- Slicing: E (ASCII invariant, `MsaResult` lengths equal by construction).
- Integer mode, page-base limits, untranslated domain terms (Gaps, Bases, GC, Q30, Newick, Phred are the same in Spanish), number separators, unsanitised default file names (the OS dialog edits them), blocking `rfd`: out of scope or by design.

**ui_shell.md**
- 2.1 Home mapping: B12.2. The tab "+" and the newseq link are direct, single actions.
- 2.2 close rules: equivalent (Home is index 0).
- 2.3: B12.4.
- 2.4 Undo/Redo/Copy/Select All outside the registry: these keys are view-local and also serve `SequenceEditor` tabs, which `HomeAction::Undo` (`layout.rs:727`) does not reach. Routing them through the registry would drop editor undo. Copy and Select All: E.
- 2.5 label formats: deliberate (menu vs tooltip).
- 2.6/2.7 modal plumbing and the save-choice trio: B6/B11 already unified the result. Each remaining dialog has different follow-ups.
- 2.8: normalisation is B12.15. Mark-saved loops: different tab sets. Save dialogs: different titles and filters.
- 2.9: B6 and B12.16. 2.10: B12.14. 2.11/2.12/2.13: 2-3 line idioms with different notices.
- 2.14/2.15/2.16/2.17/2.18/2.19/2.22: strings and pixels.
- 2.20: B6/B11. 2.21: B12.3.
- 3.x hidden links: by design. 3.5: C4. 3.9: B4.
- 4.1: B4. 4.2-4.4/4.6: naming and layering, no single-place gain.
- 4.5: B12.13.
- 5.1/6.1: C6.
- 5.2 dead `Choice` arms: exhaustive-match filler.
- 5.3: B1. 5.4/5.5: test scaffolding.
- 5.6: `ExportOutcome` is read where it matters.
- 6.2: commented and intended.
- 6.3: B6.
- 6.4 silent autosave without error: no error to show.
- 6.5: one dialog per unsaved document is the intended "save all".
- 6.6: H.2-2.
- 6.7 ignored I/O on recent lists: best-effort by design.
- 6.8/6.10/6.12: by design.
- 6.9: D3. 6.11: B10.3.

**ui_views.md**
- D1/D2/D4/D5/D7/D20/D21/S1/S2/S4/S5/S6/N3/C2: done (B1, B3-B5, B7, B8, G).
- D3 enzyme index filter: one-line guard per input source.
- D6 context-menu rule ×3: B8 merged the two maps; `sequence_page` has a different hit test.
- D8/D9: E. D10 edit dispatch ×2: an 8-line match; merging needs `&mut Document` plumbing.
- D11: E/B3. D12 feature length: `range.len()` is the same value; cosmetic.
- D13: B12.7. D14 zoom ×4: different gestures.
- D15/D16: pixel constants.
- D17: six resets of four fields inside one struct; could be a method, but none is wrong.
- D18/H8: identity by value is the edit precondition (by design).
- D19: G. H1-H7/H10/H13/H14: by design.
- H9: `apply_feature_move` ignoring the bool is harmless; a false means nothing changed.
- H11 draw mutates PCR defaults: idempotent.
- H12: zooming in on the circular map switches to linear by design.
- N1: E. N2/N4-N6: E or by design. N7: B12.11. S3: above. S7: B12.10. S8: not a claim.
- C1 `open::that` ignored: best effort, and a failure is rare.
- C3: unreachable (Save is disabled).
- C4-C11: by design or documented limits.
