# Follow-up plan: approved behaviour fixes and optimizations

Source: `docs/untangle-log.md` sections C, D and H.2. Line numbers there are old. Every location below was re-checked against the current tree (688 passed, 2 ignored).

## Rules for every batch

- Batches run in order F1 → F5 on the same working tree. Each one ends green:
  `cargo fmt --check && cargo clippy --all-targets -- -D warnings && cargo test --quiet`.
- Never run with `UPDATE_SNAPSHOTS`. No snapshot is expected to change in any batch. If one changes, stop and report it. Do not accept it.
- No new dependencies. No new modules. Every new user-facing string goes through `tr!`/`trf!`/`trn!` with English and Spanish.
- `.grsx` and settings formats stay untouched. No serialized struct changes in this plan.
- Expected test counts are given per batch. "+N" means new `#[test]` functions.
- Do not copy anything from `construct 273 HA-NLS-control DARPin-SPOP.dna` (repo root, private) into code, tests or docs.

---

## F1. Import and export formats (items 2, 6, 7, 8, 12)

Files: `src/formats/dna.rs`, `src/formats/genbank.rs`, `src/export.rs`, `src/ui/feature_menu.rs`, `src/ui/feature_editor.rs`, `src/ui/seqview.rs`, `src/ui/app/session_actions.rs`, `src/formats/mod.rs`, `src/ui/app/tests.rs`.

### F1.1 `.dna` opens unmodified (item 2)
- `src/ui/seqview.rs:296`: change the signature to `pub fn from_import(imported: crate::formats::ImportedSequence, source: PathBuf) -> Self`. Use this body, in this order: the data is complete before `from_data` builds the derived state, exactly as the old `.dna` branch did.
  ```rust
  let mut data = DocumentData::new(imported.sequence);
  data.reaction = settings::current().reaction;
  data.primers = imported.primers;
  let mut document = Self::from_data(data);
  document.storage.source = Some(source);
  document.mark_saved();
  document
  ```
- `src/ui/app/session_actions.rs:35-49`: delete the `if path.extension() … "dna"` branch. The loop body becomes `import_warnings.extend(imported.sequence.warnings.iter().cloned()); let document = Document::from_import(imported, path.clone());`.
- Test: in `seqview.rs`, extend `imported_document_starts_clean` (`:1404`). Build `ImportedSequence { sequence: sequence(), primers: vec![<a Primer like the one in primer_change_marks_document_dirty>] }`. Assert `!document.is_dirty()` and `document.data.primers.len() == 1`.

### F1.2 One-base and out-of-range `.dna` features (items 6, 12)
Range convention, checked locally on the real SnapGene file: ranges are 1-based and inclusive. A forward CDS starts on ATG and ends on a stop codon. The two segments of a split CDS abut (`a-b`, `b+1-c`). The file has no one-base and no out-of-range features, so it imports the same before and after.
- `parse_range` (`dna.rs:395`): change the return type to `Result<Vec<Range<usize>>, String>`. Return the existing `trf!` messages as plain `String`s, without `format_error`. Delete the `if start == end { … "has an empty range" … }` block, so `5-5` gives `single_range(4..5)`.
- `parse_features` (`dna.rs:193`): return `Vec<Feature>`, not `Result`. Label the outer loop `'features: for block in blocks(xml, "Feature")`. Replace `ranges.extend(parse_range(..)?)` and the two comment lines above it with:
  ```rust
  match parse_range(&raw_range, length, topology, &name) {
      Ok(segment) => ranges.extend(segment),
      Err(reason) => {
          warnings.push(trf!("{reason}; skipped.", "{reason}; se omitió."));
          continue 'features;
      }
  }
  ```
  This skips the whole feature, as GenBank does (`genbank.rs:240-269`). Every `parse_range` error (bad syntax, out of bounds, reversed range on a linear sequence) becomes a skip, which matches GenBank.
- Call site (`dna.rs:138`): `features.extend(parse_features(xml, sequence_length, topology, &mut warnings));`.
- Tests in `dna.rs`:
  - Rewrite `rejects_feature_outside_sequence` (`:664`) as `feature_outside_sequence_is_skipped_with_a_warning`: `parse` is `Ok`, `features` is empty, and a warning contains `"outside"`.
  - +1 `single_base_feature_imports_as_one_base`: `range="2-2"` on `ACGT` gives `ranges == single_range(1..2)`.

### F1.3 `.ab1`/`.abi` from Open and drag-and-drop (item 7)
End to end today: `read_imported_path` (`formats/mod.rs:126`) reads the base calls only. It returns one linear DNA `Sequence` named after the file stem, with no features, no warnings and no primers. Quality and traces are dropped. `open_sequence` then opens it as a clean document through `from_import`, and it goes into the recent files list. The Open filter (`app.rs:395`) and drag-and-drop (`documents.rs:472`) both use `openable_extensions`.
- `formats/mod.rs:72`: `[FASTA_EXTENSIONS, GENBANK_EXTENSIONS, &["dna", "ab1", "abi"]].concat()`.
- Test (+1) in `src/ui/app/tests.rs`: `ab1_files_open_as_clean_sequence_documents`. Assert `formats::openable_extensions().contains(&"ab1")`. Then call `app.open_sequence(<CARGO_MANIFEST_DIR>/tests/fixtures/ab1/A_forward.ab1)` on `GenoTools::for_tests()`. The last tab is `Tab::Sequence` named `"A_forward"`, with non-empty residues and `!is_dirty()`.

### F1.4 GenBank origin insertion (item 8)
- `genbank.rs:306`: `pub(crate) fn location_string(ranges: &[Range<usize>], strand: Strand, circular_len: Option<usize>) -> String`. In the empty-range arm:
  ```rust
  match circular_len {
      Some(len) if range.start == 0 || range.start == len => format!("{len}^1"),
      _ => format!("{}^{}", range.start, range.start + 1),
  }
  ```
  This is the same rule as `model::format_location`.
- `genbank.rs:200` `parse_features`: add the parameter `circular: bool` after `seq_len`. In the `Ok((ranges, strand))` arm, make `ranges` `mut`. After the `r.end > seq_len` check, add:
  ```rust
  // `{len}^1` is the insertion site at the origin of a circular sequence.
  if circular {
      for range in &mut ranges {
          if range.start == seq_len && range.end == seq_len {
              *range = 0..0;
          }
      }
  }
  ```
  At the call (`:180`), pass `b.topology == Topology::Circular`.
- `export.rs:166`: `pub fn feature_annotation(feature: &Feature, sequence: &Sequence) -> String`. Pass `(sequence.topology == Topology::Circular).then_some(sequence.len())` to `location_string`. Callers:
  - `export.rs:141`: `feature_annotation(feature, sequence)`.
  - `feature_menu.rs:626`: `feature_annotation(feature, sequence)`.
  - The test at `export.rs:422`: `feature_annotation(&sequence.features[0], &sequence)`.
- `feature_editor.rs:114` and the test `insertion_location_round_trips`: pass `None`. The editor keeps showing its own `0^1`, which `parse_location` reads back.
- Linear sequences keep `0^1`. GenBank has no standard form for a site before base 1 of a linear molecule.
- Test (+1) in `export.rs`: `origin_insertion_uses_the_standard_location_and_round_trips`. Use a circular 20-nt DNA sequence with one `misc_feature` whose ranges are `single_range(0..0)`. Then `to_genbank` contains `" 20^1"` and not `" 0^1"`, and `crate::formats::genbank::parse(&text)` gives `features[0].ranges == single_range(0..0)`.

Must not change: GenBank output for any non-empty range or for linear sequences, FASTA/GenBank import results, and `.dna` primer parsing.
Count: 688 + 3 = **691 passed, 2 ignored**.

---

## F2. Analysis core (items 3, 4; D2, D6, D9)

Files: `src/analysis/alignment.rs`, `src/analysis/msa.rs`, `src/model/edit.rs`, `src/formats/fastq.rs`.

### F2.1 Deterministic local-match ties (item 3)
- `alignment.rs:896`: `seed_windows` returns `Option<std::collections::BTreeSet<(usize, usize)>>`. At `:911`, use `std::collections::BTreeSet::new()`. The seeds `HashMap` stays: it is only looked up. Both callers iterate in ascending `(start, end)` order now, so a tie keeps the leftmost window.
- If an existing test pinned a tie winner, update it to the leftmost hit and say so in the batch report.

### F2.2 Full target once, not per candidate (D2)
- `alignment.rs:872`: delete `alignment.target = target.clone();`. Replace the return at `:885` with `Some(best.map(|(_, _, mut alignment)| { alignment.target = target; alignment }))`.
- `alignment.rs:1030`: delete the same line. After `hits.truncate(20);` add `for hit in &mut hits { hit.target.clone_from(&target); }`.
- Inside the loops nothing reads `alignment.target`. `local_match_rank` and the overlap test use only coordinates and identity.
- Test (+1) for F2.1 and F2.2: `tied_local_matches_pick_the_leftmost_window_and_keep_the_full_target`.
  - Query: `"ACGGCAGCCAGGACGACCAGCAAGCGGACCAGGACGCAGGCAACGACGCA"` (50 nt, no T).
  - Target: `"T".repeat(100_000)` with the query written at `10_000..10_050` and at `70_000..70_050`.
  - Call `find_best_local_match(query, &target, &AlignmentConfig::default())`.
  - Assert `target_start == 10_000` and `best.target == target`.
  - 50 × 100 000 cells is above the 4 M cell direct path, so the seeds are used. With `HashSet`, this test fails about half the time.

### F2.3 MSA uses the full BLOSUM62 (item 4)
- `msa.rs:655`: `matrix.score(left_residue, right_residue)` → `matrix.score_full(left_residue, right_residue)`. DNA matrices have `full: None`, so DNA MSA output, the MSA snapshots included, is unchanged.
- Test (+1) in `msa.rs` tests: `profile_merge_uses_the_full_blosum62`. Build two `Profile { names: Vec::new(), indices: vec![0], rows: vec![b"I".to_vec()] }` and the same with `b"V"`. Then `column_score(&a, 0, &b, 0, &SubstitutionMatrix::BLOSUM62_FULL) == 3`. The old code gives −3.

### F2.4 No feature copies an edit can replay (D6)
Precondition, checked: every UI write to `sequence.features` goes through `record_feature_change` (`seqview.rs:411`, `:455`, `:526`). Residue edits go through `apply`. Nothing else mutates a document's features. A pure insertion (`start == end`) is exactly undone by deleting the inserted bases: `adjust_features` shifts and shrinks back, and no feature can lie wholly inside the inserted text before the later edits on the undo stack are undone. Redo replays the same forward edit from the same state, so it never needs the after-copy for a residue edit.
- `edit.rs:94` `Edit`:
  ```rust
  /// Features before the edit; `None` for a pure insertion, which undo replays exactly.
  features_before: Option<Vec<Feature>>,
  /// Features after a feature-only edit; residue edits are replayed on redo.
  features_after: Option<Vec<Feature>>,
  ```
- `apply` (`:196`, `:203`): `let features_before = (start != end).then(|| seq.features.clone());`. Delete `features_after = seq.features.clone()` and store `features_after: None`.
- `record_feature_change`: store `Some(features_before)` and `Some(features_after)`.
- `undo` (`:274`): `if let Some(features) = &edit.features_before { seq.features = features.clone(); }`.
- `redo` (`:302`): `if let Some(features) = &edit.features_after { seq.features = features.clone(); }`.
- Test (+1) in `edit.rs`: `insertions_replay_features_and_deletions_restore_them`. Use `seq()`, which has feature `c` at `4..8`.
  1. `apply(2, 2, "TT")`. The last undo entry has both copies `None`. Undo gives the original features. Redo gives the shifted ones.
  2. Undo again. `apply(3, 9, "")` removes the feature. Undo restores it. Redo removes it again.

### F2.5 FASTQ buffers reused (D9)
- `fastq.rs:250-279`, the sequence loop: delete `let mut line_buf = String::new();` and `valid_chars`. Use `self.quality_buf` as the line buffer: `self.quality_buf.clear(); let bytes_read = self.reader.read_line(&mut self.quality_buf)?;`. Take `line` from `self.quality_buf` and push each valid `c.to_ascii_uppercase()` straight into `self.sequence_buf`. Keep the same error on an invalid character. The quality loop already clears `quality_buf` before use.
- `:288`: replace `record.sequence = std::mem::take(&mut self.sequence_buf);` with `std::mem::swap(&mut record.sequence, &mut self.sequence_buf);`. Both buffers then keep their capacity across records.
- No new test. The existing `fastq.rs` and sequencing tests cover the parsed output.

Must not change: alignment scores and coordinates except tie order, DNA MSA output, undo/redo results, and FASTQ records and errors.
Count: 691 + 3 = **694 passed, 2 ignored**.

---

## F3. Quit export and alignment results (items 1, 5; D1)

Files: `src/ui/app.rs`, `src/ui/app/documents.rs`, `src/ui/app/session_actions.rs`, `src/ui/app/ui_tests.rs`, `src/ui/app/jobs.rs`, `src/ui/job.rs`, `src/ui/alignment_results_page.rs`, `src/ui/app/tests.rs`.

### F3.1 Quit → "Export sequences" exports every unsaved document (item 1)
Cause: `export_warning` is always `Some` for a sequence tab, so `export_active` always defers to the warning dialog and returns `Cancelled`, and the loop at `documents.rs:646-665` stops after the first document.
- `app.rs`: add a field after `pending_export`: `/// Tabs still to export before quitting; `Some` while Quit → Export runs. quit_exports: Option<Vec<usize>>,`. Initialise it to `None` in `blank()`. Tab indices stay valid because only modals run during the sequence, the same assumption `pending_export` already makes.
- `documents.rs`: add next to `quit_dialog`:
  ```rust
  /// Exports the queued documents one by one, then quits. A cancelled dialog
  /// or a failed export ends the queue and keeps the app open.
  fn continue_quit_export(&mut self, ctx: &egui::Context) {
      while let Some(index) = self.quit_exports.as_mut().and_then(Vec::pop) {
          self.active = index;
          match self.export_active() {
              ExportOutcome::Exported => {}
              // The warning dialog calls back here when it is answered.
              ExportOutcome::Cancelled if self.pending_export.is_some() => return,
              ExportOutcome::Cancelled | ExportOutcome::Failed => {
                  self.quit_exports = None;
                  return;
              }
          }
      }
      if self.quit_exports.take().is_some() {
          self.quit(ctx);
      }
  }
  ```
- In the `Some(Choice::Export)` arm (`:642-672`), replace the whole body with:
  ```rust
  self.convert_dirty_editors();
  self.quit_pending = false;
  // Popped from the end, so the leftmost tab is exported first.
  self.quit_exports = Some(
      (0..self.tabs.len())
          .rev()
          .filter(|&i| matches!(self.tabs.get(i), Some(Tab::Sequence(d)) if d.is_dirty()))
          .collect(),
  );
  self.continue_quit_export(ctx);
  ```
- `export_warning_dialog` (`:445-450`) becomes:
  ```rust
  if let Some(continue_export) = choice {
      self.pending_export = None;
      if continue_export && matches!(self.perform_export(index, path), ExportOutcome::Exported) {
          self.continue_quit_export(ctx);
      } else {
          self.quit_exports = None;
      }
  }
  ```
  Outside a quit, `quit_exports` is `None`, so `continue_quit_export` does nothing.
- `session_actions.rs:275` and `:357`: next to `self.pending_export = None;`, add `self.quit_exports = None;`.
- Behaviour: each document shows its save dialog (only if it has no `export_path`) and the warning. Cancelling any of them, or a failed export (its error is shown), aborts the quit. When all succeed, the app quits. The recovery copy is kept, because `remove_stale_recovery` still sees the documents as unsaved. The active tab is left on the last document handled.
- Tests in `ui_tests.rs`:
  - Rewrite `quit_export_writes_the_document_it_was_asked_for` (`:1486`) as `quit_export_writes_every_unsaved_document_then_quits`. Give B `export_path = Some(directory.join("B.gb"))`. Click Export, `run`, click `continue_label()`, `run`, click `continue_label()`, `run`. Then `A.gb` contains `AlfaDoc`, `B.gb` contains `BetaDoc`, and `harness.state().allow_close` is true.
  - +1 `cancelling_a_quit_export_keeps_the_app_open`. Same setup, then: Export, continue (A is written), then `harness.key_press(egui::Key::Escape)` on B's warning, `run`. `allow_close` and `quit_pending` are false, `A.gb` exists and `B.gb` does not.

### F3.2 "Save as feature" uses the target's name (item 5)
- `job.rs`:
  - `PairwiseJob` gets `pub target_name: String`.
  - `JobResult::Pairwise` gets `target_name: String`.
  - `run_pairwise` (`:300`) passes `target_name: job.target_name`.
  - The test constructor at `:520` adds `target_name: "large".to_owned()`.
- `jobs.rs` `start_pairwise_job` (`:325`): add a closure `let doc_name = |doc: Option<DocId>| doc.and_then(|doc| self.document_index(doc)).and_then(|i| self.tabs.get(i)).and_then(|tab| match tab { Tab::Sequence(doc) => Some(doc.data.sequence.name.clone()), _ => None }).unwrap_or_else(|| tr!("Unknown", "Desconocido").to_string());`.
  - Query: keep the manual branch, otherwise `doc_name(self.alignment_dialog.query_doc)`. The result is the same as today.
  - `let target_name = if self.alignment_dialog.use_manual_target { tr!("Manual sequence", "Secuencia manual").to_string() } else { doc_name(self.alignment_dialog.target_doc) };`. Put it in the job.
- `alignment_results_page.rs`: add a field `/// Name of the target document or sequence (for "Save as feature"). pub target_name: String,`.
  - The signature becomes `pub fn new(alignment: Alignment, query_doc_name: String, query_doc: Option<DocId>, query_offset: usize, target_name: String) -> Self`.
  - Callers: `jobs.rs:539` passes `target_name`, `jobs.rs:690` passes `target_name.clone()`, `tests.rs:1067` passes `"TargetDoc".to_owned()`, and `ui_tests.rs:1101` passes `"Target".to_owned()`. The target name is not displayed, so no snapshot changes.
- `documents.rs` `save_alignment_feature`: next to `query_name`, add `let target_name = state.target_name.clone();`. Use `trf!("Alignment: {}", "Alineamiento: {}", target_name)` and `("target".to_owned(), target_name.clone())`.
- Test (+1) in `tests.rs`: `alignment_feature_is_named_after_the_target_document`. Call `save_alignment_feature(3, &alignment)` on `app_with_alignment_of_b()`. The new feature's name ends with `"TargetDoc"`, and its qualifiers contain `("target", "TargetDoc")`.

### F3.3 No per-frame `Alignment` clone (D1)
- `alignment_results_page.rs:57-61`: replace the clone with
  ```rust
  if let Some(alignment) = state.alignment.take() {
      show_alignment_result(ui, &alignment, state, on_save_feature, on_close);
      state.alignment = Some(alignment);
  } else { … unchanged empty state … }
  ```
  Delete the "Clone alignment to avoid borrow issues" comment. Nothing in `show_alignment_result` reads `state.alignment`.

Must not change: the quit dialog's look, single-document Export (menu, `jobs.rs:89`, `layout.rs:720`), the alignment results pixels, and the query-name behaviour.
Count: 694 + 2 = **696 passed, 2 ignored**.

---

## F4. Notices, assembly settings and caches (items 9, 10, 11; D5, D8)

Files: `src/features/library.rs`, `src/ui/common_features.rs`, `src/ui/assembly_page.rs`, `src/ui/sequencing_dialog.rs`, `src/ui/msa_results_page.rs`.

### F4.1 Feature library errors are shown (item 9)
- `library.rs`: add `pub fn warnings(&self) -> &[String] { &self.warnings }`.
- `common_features.rs:353`: after the `notice` label in `browser`, add `for warning in library.warnings() { ui.colored_label(ui.visuals().warn_fg_color, warning); }`. This is the pattern on the line above.
- The warnings keep the language active at first load (`OnceLock`), as today.
- Accepted limit: they show only in the library browser, not after a common-feature scan. The browser is where the library's contents are listed, and the scan uses the same entries.
- Test (+1) in `library.rs`: `unreadable_user_files_become_visible_warnings`. Make a temp dir holding `broken.json` = `"{"`. Run `let mut library = FeatureLibrary { entries: Vec::new(), warnings: Vec::new() }; library.load_directory(&dir);`. `library.warnings()[0]` contains `"broken.json"`. Remove the dir.

### F4.2 Assembly internal primers use the saved settings (item 10)
- `assembly_page.rs:985`: `&DesignOptions::default()` → `&crate::ui::settings::current().primer_design`. This is what `primer_designer.rs:75` uses. Sanitised settings always pass `validate_design_options`.
- Delete `use crate::analysis::primer_design::DesignOptions;` (`:20`). Add the same `use` inside `mod tests` (`:1219`), which still builds `DesignOptions`.
- No test: it swaps one argument, and test settings are per-thread defaults.

### F4.3 Sequencing dialog limit notice (item 11)
- `sequencing_dialog.rs`: add `const MAX_PAIRS: usize = 16;` and use it at `:66` and `:74`.
- `add_single_files`:
  ```rust
  let mut skipped = 0;
  for path in paths {
      if self.all_paths().contains(&path) { continue; }
      if self.pairs.len() < MAX_PAIRS { self.pairs.push(SequencingFilePair::single(path)); } else { skipped += 1; }
  }
  self.error = (skipped > 0).then(|| limit_notice(skipped));
  ```
- `add_pair`: on a full list, set `self.error = Some(limit_notice(2));` instead of returning silently.
- New private function:
  ```rust
  fn limit_notice(skipped: usize) -> String {
      trn!(skipped,
          "{skipped} file was not added: the list holds at most {MAX_PAIRS} entries.",
          "{skipped} files were not added: the list holds at most {MAX_PAIRS} entries.",
          "No se añadió {skipped} archivo: la lista admite como máximo {MAX_PAIRS} entradas.",
          "No se añadieron {skipped} archivos: la lista admite como máximo {MAX_PAIRS} entradas.")
  }
  ```
  It is shown by the existing `state.error` label (`:396`). Nothing else sets `error`, and `open()` clears it.
- Test (+1): `files_beyond_the_limit_are_reported`. `add_single_files` with 17 distinct paths gives `pairs.len() == 16` and an `error` containing `"1 file"`.

### F4.4 Assembly computed once per change (D5)
- `assembly_page.rs`: add, following the `PcrCache` pattern (`pcr_page.rs:149`):
  ```rust
  /// Everything `assemble` reads; an unchanged frame reuses the result.
  #[derive(PartialEq)]
  struct AssemblyKey {
      // doc, orientation, revision, residue length, and the kind and topology `overlap.rs:364-368` validates
      parts: Vec<(DocId, Orientation, u64, usize, SeqKind, Topology)>,
      mode: AssemblyMode,
      options: AssemblyOptions,
      designed_overlap: usize,
  }
  ```
  - Add the field `assembly_cache: Option<(AssemblyKey, Arc<Result<Assembly, AssemblyError>>)>` to `AssemblyState`, with `None` in `Default`.
  - Add the method `fn cached_assembly(&mut self, candidates: &[Candidate<'_>]) -> Arc<Result<Assembly, AssemblyError>>`. It builds the key from `self.parts` and the matching candidates (skip parts with no candidate, as `fragments` does). It returns the cached `Arc` when the key is equal, otherwise it calls `self.assemble(candidates)`, stores the result and returns it.
- `:800`: `let result = state.cached_assembly(candidates);`. Use `&*result` where the code now uses `&result` (`:806`, `:944`, `:977`, `:1099`, `:1130`). `assemble` stays for the tests.
- The cache relies on `history.version` for residues and features, the same limit that B12.19 accepts. `assemble` reads no sequence name and no reaction. It does read kind and topology, which may change without a version bump, so both are in the key.
- External-primer validation is not cached: it is a linear scan of the product, and a correct key would need the primers' contents. That half of D5 is dropped as not worth it.
- Test (+1): `assembly_is_reused_until_a_part_changes`. Use the two-candidate setup of the existing designed-assembly tests. Two calls return `Arc::ptr_eq` results. After `candidates[0].revision = 1`, the next call does not.

### F4.5 Lazy MSA row tooltip (D8)
- `msa_results_page.rs:744-755`: replace the `residues` count and `on_hover_text` with:
  ```rust
  response.on_hover_ui(|ui| {
      let residues = row.sequence.bytes().filter(|base| *base != b'-' && *base != b'.').count();
      // Same width rule as `on_hover_text`.
      ui.set_max_width(ui.spacing().tooltip_width);
      ui.label(trf!(… same strings and arguments …));
  });
  ```
- This is safe: in egui 0.37 the only other thing `on_hover_text` does is `describe_for_accessibility` (`response.rs:799-801`), which skips hover-only rects like this `Sense::hover()` row.

Must not change: the assembly result and blockers shown, the internal-primer invalidation rules, the sequencing dialog snapshots (which have fewer than 16 files), and the MSA pixels.
Count: 696 + 3 = **699 passed, 2 ignored**.

---

## F5. Disk reads and binary size (D3, D4, D7)

Files: `src/ui/app/storage.rs`, `src/ui/app.rs`, `src/ui/home.rs`, `src/ui/app/tests.rs`, `src/ui/app/ui_tests.rs`, `src/analysis/sequencing/accumulator.rs`, `src/ui/fonts.rs`, plus deleting `assets/fonts/Inter-Italic.ttf` and `assets/fonts/Inter-BoldItalic.ttf`.

### F5.1 Project rows do not stat the disk every frame (D3)
- `storage.rs:7`: `read_project_files` returns `Result<Vec<(PathBuf, bool)>, String>`. In the loop: `let is_dir = path.is_dir(); if (is_dir || path.is_file()) && !hidden { files.push((path, is_dir)); }`. Sort with `files.sort_by_key(|(path, is_dir)| (!*is_dir, home::file_name(path).to_lowercase()));`. Same order, same filter.
- `app.rs:169`: `/// Project folder entries and whether each is a folder, read when the folder is opened or refreshed. pub project_files: Vec<(PathBuf, bool)>,`.
- `home.rs:173-180`: `for (path, is_dir) in files { let is_dir = *is_dir; …`. Delete `let is_dir = path.is_dir();`.
- Tests update mechanically:
  - `tests.rs:708`: `files.iter().map(|(path, _)| home::file_name(path))`.
  - In `ui_tests.rs` (`:241`, `:622`, `:832`, `:851`, `:901`, `:1215`, `:1223`, `:1955`), every `PathBuf::from(..)` in `project_files` becomes `(PathBuf::from(..), false)`.
  - None of those paths exists on disk, so `false` is what `is_dir()` returned and the `home_folder_*`/`project_panel_*` snapshots stay the same. If `project_panel_long_name_light_900x600` changes, the developer's machine has `/tmp/genoma/carpeta_de_lecturas`: use `true` for that row and report it.

### F5.2 Paired sequencing reads each file once (D4)
- `accumulator.rs`:
  - `process_any`, `process_file` and `process_abi_file` take a new second parameter `mut own: Option<&mut SequencingAccumulator>`. Right after each `self.process_record(&record);` (`:158`, `:259`), add `if let Some(own) = own.as_deref_mut() { own.process_record(&record); }`. `process_any` forwards `own`.
  - `analyze_paths` becomes `fn analyze_paths(paths: &[PathBuf], keep: &[PathBuf], options: &SequencingOptions, cancel: &AtomicBool, progress: &mut dyn FnMut(SequencingProgress)) -> Result<(SequencingReport, Vec<(PathBuf, Option<ConsensusSequence>)>), String>`. In the loop: `let mut own = keep.contains(path).then(|| SequencingAccumulator::new(options.clone(), &[]));`, then `accumulator.process_any(path, own.as_mut(), cancel, progress)?;`, then `if let Some(own) = own { kept.push((path.clone(), own.finalize().consensus)); }`. Return `(accumulator.finalize(), kept)`.
  - `process_paired_files` becomes `fn paired_consensus(forward: Option<ConsensusSequence>, reverse: Option<ConsensusSequence>, cancel: &AtomicBool) -> Result<PairedConsensus, String>`. Delete the reading block (`:728-742`). `forward.ok_or(tr!("No forward consensus", …))?` and the reverse one replace the `report.consensus.ok_or` lines. The rest is unchanged.
  - `analyze_paired_paths`: `keep` = the forward and reverse paths of every pair with `is_paired` and a reverse. `let (mut report, kept) = analyze_paths(&all_paths, &keep, options, cancel, progress)?;`. Per pair, `paired_consensus(consensus_of(&pair.forward), consensus_of(reverse_path), cancel)`, where `consensus_of = |path: &Path| kept.iter().find(|(kept, _)| kept == path).and_then(|(_, consensus)| consensus.clone())`. Keep the same match arms (cancel → `Err`, other error → `PairFailed`).
- Exactness: the global accumulator sees the same records in the same order. The per-file consensus comes from `process_record` on the same records in a fresh accumulator, which is what the second pass did. The old second-pass I/O errors were unreachable in practice, since the first pass fails on them first. The progress stall disappears.
- Update the callers: test helper `analyze_one` (`:966`) uses `analyze_paths(&paths, &[], …).map(|(report, _)| report)`. The `process_any` loop at `:1030` passes `None`.
- Test (+1): `paired_consensus_matches_single_file_analysis`. With the A fixtures, compare `analyze_paired_paths(..).paired_consensuses[0]` with `paired_consensus(analyze_one(forward)?.consensus, analyze_one(reverse)?.consensus, &cancel)`. `sequence`, `quality`, `confidence` and `coverage` must be equal.

### F5.3 Drop the unused italic fonts (D7, about 820 KB)
- `fonts.rs`: delete the two `font_data.insert` blocks for `Inter-Italic` and `Inter-BoldItalic`, and the two names in the `Proportional` list. Delete both `.ttf` files from `assets/fonts/`. Nothing else references them.
- Why pixels cannot change: an italic face is reached only as a glyph fallback after Regular and Bold. I compared the cmaps locally. Regular and Bold cover 2852 code points each. The only code point in Italic or BoldItalic but not in Regular or Bold is U+EED7, a private-use character that appears nowhere in `src/`.
- Verify:
  1. `cargo test --quiet` with all 64 kittest snapshots unchanged. The snapshot harness calls `fonts::setup` (`ui_tests.rs:54-55`), so the snapshots render the real fonts and fail on any pixel difference.
  2. `ls -l target/release/genotools` before and after `cargo build --release`: about 0.8 MB smaller.

Must not change: the project list order and the folder/file actions, sequencing report numbers, paired consensus results, warnings, and every snapshot.
Count: 699 + 1 = **700 passed, 2 ignored**.

---

## Dropped

- **D10** (cache the sequencing chart vectors): each vector is one O(cycles) map, and the chart that consumes it does the same O(cycles) work plus tessellation every frame. Caching would save a minor share of the frame and add about 8 derived fields to keep in sync.
- **D5, external-primer half**: see F4.4. Only `assemble` is cached.

## Snapshots that may legitimately change

None. Ties in F2.1 could only show in a snapshot built from seed-based local matches, and none is (`alignment_results` uses a global alignment, and `msa_results` is DNA). Any snapshot diff is a bug in the batch.

---

## Amendments (advisor review; these override the batches above)

- **F1.3:** before adding `ab1`/`abi`, check drag-and-drop routing. With the sequencing dialog open, dropping `A_forward.ab1` must add it to the dialog and open **no** tab. Fix if needed and cover it with a test.
- **F2.1 test:** run the call 20 times in a loop and assert the leftmost window every time.
- **F2.4:** do only the safe half. Always store `features_before`; drop only the `features_after` copy for residue edits. Test: undo/redo restores features exactly for an insertion at a feature's start, at its end and at a zero-length site.
- **F2.5:** confirm `sequence_buf` is cleared before each record is read (`swap` leaves old bases in it). If the caller does not reuse the record, keep `take`.
- **F3.1:** queue `Vec<DocId>`, resolved with `document_index`; skip documents that are gone. Not tab indices.
- **F4 (before F4.4):** verify `history.version` only ever increases across `apply`, `undo`, `redo` and `record_feature_change`. If not, fix it, with a test for edit -> undo -> different same-length edit. The committed assembly internal-primer cache relies on it too.
- **F4.1:** if `FeatureLibrary::shared()` reads the real user config directory under `cfg(test)`, skip that directory in tests so snapshots cannot depend on the developer's machine.
