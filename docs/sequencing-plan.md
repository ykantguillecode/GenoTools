# Sequencing analysis: review and plan

Scope: the sequencing analysis (ABI/FASTQ → results tab). Mode: ponytail, meaning the smallest complete change.
Each batch below stands on its own and runs in order. Line numbers refer to `dev` at 02fd6d9.

## Rules for every batch

- Gate after every batch, all green: `cargo build`, `cargo clippy --all-targets -- -D warnings`, `cargo test`.
- Never run `git commit`, `stash`, `restore`, `reset`, `clean` or `checkout`. The deleted root files `plan_secuenciacion.md`, `planoptimizacion.md` and `ui redesign.md` belong to the user. Leave them alone.
- Never edit snapshot PNGs. A snapshot that changes outside the list in "Expected snapshot changes" is a bug in the batch.
- Keep the existing Spanish comments. Add new comments in Spanish, one line, and only for a *why*.
- Every UI or error string uses `tr!` / `trf!` / `trn!` with the English and Spanish given here. Spanish uses "pb" for bp and the terms already in the file ("lectura", "consenso", "visor normal").
- Never open or copy the `*.dna` file in the repo root.
- Do not add dependencies.

---

## Findings (evidence)

### 1. Only the first read is viewable
`SequencingResultsState::new` (src/ui/sequencing_results_page.rs:67-81) runs `report.reads.iter().find_map(...)`, so it builds **one** `SequenceEditorState` from the first read that has traces. Every other `SequencingReadView` in `report.reads` (one per .ab1, pushed at accumulator.rs:270) is never shown. Four files auto-paired as A_F/A_R/B_F/B_R produce 4 reads, and only `A_forward` can be viewed.

### 2. Data handling
- **ABI parsing** is delegated to `openreadout-ce` 0.4 (src/formats/abi.rs), which is correct:
  - Base calls come from **PBAS2/PCON2/PLOC2**, the basecaller's calls. Edited PBAS1 appears as a second table only when it differs (openreadout build.rs:478-490). GenoTools takes table 0, so user edits stored in the file are ignored. In all four fixtures PBAS1 equals PBAS2, so this is only reported.
  - Traces are the analysed **DATA9-12**, re-ordered to A, C, G, T from `FWO_` (build.rs:62-90, 155-166). The fixtures have `FWO_=GATC`, so the reorder matters and is handled.
  - Quality values pass through unchanged as Phred 0-93.
- **IUPAC calls become N (bug).** The KB basecaller writes mixed bases: A_forward.ab1 has 14 calls among M/W/R/Y/K. `process_record` counts them as `cycle_other` (accumulator.rs:371-378). The consensus vote only looks at A/C/G/T/N (accumulator.rs:524-535), so `top_count == 0` gives `N`. The per-file "consensus" of a single ABI read feeds the paired consensus (accumulator.rs:671-677, 740-744), so every ambiguity code is lost there.
- **The run-level consensus is wrong for Sanger (bug, confirmed on user data).** It takes a per-position majority over all reads (accumulator.rs:497-584) without reverse-complementing reverse reads and across different samples. The user's root `A_forward_consensus.fasta` is exactly that vote over A_forward + A_reverse, unoriented, with 0 mismatches against a Python re-implementation. It differs from A_forward's own PBAS at 285 of 809 positions. Ties go to A because the sort is stable.
- **No quality trimming.** Sanger ends are bad: A_forward is Q≤10 for bases 1-15 and mostly Q<15 in the last ~80. F and RC(R) are staggered by about 254 bp (A) and 266 bp (B), so both bad tails fall in coverage-1 regions. `build_paired_consensus` copies them verbatim (accumulator.rs:876-953).
  - The standard fix is modified Mott trimming. Phred's `-trim_alt` defaults to an error-probability cutoff of 0.05 and drops reads shorter than 20 bases after trimming (https://www.codoncode.com/support/faqs/trimming.htm). sangeranalyseR uses a stricter 0.0001.
  - On the fixtures it keeps A_F 24..727, A_R 25..743, B_F 31..753 and B_R 26..726.
- **Paired alignment** uses `AlignmentConfig::default()`: global NW, NUC4.4 (+5/-4), gaps 10/1 (alignment.rs:317-326). End gaps are penalised, but the overlap of about 450-540 bp dominates the score, so the alignment is fine. **Keep Global.** `build_paired_consensus` only appends bases *after* the aligned region, so Local would silently drop the prefix.
- **Paired base rule**: the higher Phred wins (accumulator.rs:862-867). This matches phrap-style practice. On a mismatch, confidence stays at the winner's 1.0, which is overconfident and gets a small fix in Batch 3.
- **Reverse complement**: `iupac::reverse_complement` swaps R↔Y, K↔M, B↔V and so on (iupac.rs:40-60). Quality and confidence are reversed (accumulator.rs:775-779), which is correct. Traces are never reverse-complemented, and that is fine: the consensus carries no trace by design (report.rs:166-168), and reads are shown as recorded, as in SnapGene.
- **Formulas**:
  - Totals `mean_q` and per-cycle `mean_q` average **error probabilities**, then convert back to Phred (accumulator.rs:448-452, 408-412). This is the NanoPlot convention and is correct.
  - The consensus "mean quality" averages Phred arithmetically (accumulator.rs:543-548), which is the FastQC convention. The two are inconsistent, and the test `consensus_quality_is_the_mean_per_cycle` locks the arithmetic form in.
  - For A_forward the two give 43.3 (arithmetic) and 15.6 (error-prob), a large difference. Totals are right. This goes to Reported only.
  - Q20 and Q30 are fractions of bases at or above 20/30, which is correct.
  - There is **no N50** anywhere (grep). Only an approximate binned median exists (report.rs:207), and it is correct and tested.
  - GC: the FASTQ parser uppercases (fastq.rs:273), so the uppercase-only matching at accumulator.rs:168 is fine.
- **Per-cycle charts that mix ABI and FASTQ or several samples** are read-position QC, like FastQC. They are valid as QC and need no change. Only the *consensus* built from them is invalid.
- **Auto-pair (bugs)**, in `is_pair` (sequencing_dialog.rs:161-183):
  - *False positives*: it only checks that one name contains a forward token and the other a reverse token. Nothing checks that the rest of the name matches, so `A_forward` and `B_reverse` become a pair. The check is symmetric, so the reverse file can land in the `forward` slot (accumulator orientation then flips).
  - *False negatives*: `_1.` and `_f.` / `_r.` never match a `file_stem` (for example `x_1`), and `_r1_` misses `s_R1.fastq`.
  - `sample_10` and `sample_20` are not paired today, and must stay unpaired after the fix.
- **"Unpair" loses the reverse file (bug)**: sequencing_dialog.rs:318-323 sets `reverse = None`, and the reverse file disappears from the list.
- **"Pair N" label**: `paired_consensuses` skips failed pairs (accumulator.rs:745-755), so "Pair 2" may be the third pair, and `PairedConsensus` has no file names. "Open in editor" names the tab after the first 20 bases (session_actions.rs:65-69).
- **Reports**: the Markdown and CSV exports (export.rs) are correct for what they contain. Markdown omits the consensuses (Reported only). `SequencingWarning::EmptyFile` is never emitted, because an empty file aborts the run (fastq.rs:210). This is dead but harmless (Reported only).

### 3. FASTQ consensus
It is a per-position majority with no alignment (accumulator.rs:497-584). Validity depends on the data:
- **(a) Amplicon reads with the same start, same strand and no indels** (for example Illumina amplicons trimmed to the primer): valid.
- **(b) Nanopore/long reads**: invalid. Indels shift every downstream position, and both strands are mixed.
  - Root FASTQ (4,437 reads, 115-438 bp, median 199): k-mer orientation against the median read gives 2,049 forward, 1,672 reverse and 716 unclassified.
  - Median per-position top-base fraction is **0.379** (range 0.28-0.58) over the 199 positions covered by at least 50% of reads. Identical reads give 1.0.
  - The user's `1_control_psbA3_2019_minq7_consensus.fasta` starts `GTTTTTCTTTTTTTTTTTTTTGGGGGGG…`, which is garbage.
- **(c) Shotgun/Illumina WGS**: meaningless, because reads come from different loci.

**Decision (Do now)**: show the per-position consensus only when it is meaningful. That means FASTQ-only input and a median top-base fraction of at least 0.8 over positions covered by at least half of the reads. Otherwise there is no consensus and a warning explains why.
- The 0.8 threshold sits far from both measured cases (0.38 garbage, about 0.99 or more for clean amplicons).
- A real reference-free consensus is Reported only (see below).

### 4. "Open consensus in a new tab"
All three entry points exist but are hidden in right-click menus: the run-level consensus (sequencing_results_page.rs:959-970), the paired consensus (520-531) and the read (229-245). They all go through `OpenSequenceRequest` → `App::open_sequence_in_viewer` (session_actions.rs:79). The pair card also has "Open in editor (Pair n)", which opens a plain `SequenceEditor` tab named after the bases.

The run-level consensus is the only one with no visible button. It gets one that reuses the existing request. The pair keeps its visible button, which already opens a new tab, but gets a clearer label and tab name.

### 5. External crates
- **ABI**: `openreadout-ce` is already used and is correct. Keep it.
- **FASTQ**: the native parser handles multi-line records, CRLF, BOM, gzip, Phred33/64 and range checks, and is well tested (fastq.rs:358-495). Keep it. `noodles` adds nothing.
- **Alignment**: the native NW is enough for F/R pairs. Keep it.
- **rust-bio** only if the user picks POA in Reported only item R1. Not now.

---

## Do now

### Batch 1: auto-pair and unpair (src/ui/sequencing_dialog.rs)
1. Replace `is_pair(a, b) -> bool` with a `fn pair_order(a: &Path, b: &Path) -> Option<bool>`. `Some(true)` means a is forward and b is reverse. `Some(false)` means the opposite. `None` means not a pair. Rules:
   - Name = lowercased file name. Strip a trailing `.gz`, then one of `.fastq`, `.fq`, `.ab1`, `.abi`.
   - Split the name on `_`, `.` and `-` into tokens. Both names need the same token count and must differ in **exactly one** token.
   - That token pair, in either order, must be one of `(f,r)`, `(fwd,rev)`, `(forward,reverse)`, or, **only when both files are FASTQ**, `(r1,r2)` and `(1,2)`. Sanger samples are often numbered `sample_1.ab1` and `sample_2.ab1`, which are not a pair. The first member of the token pair marks the forward file.
2. `auto_pair`: for i<j, when `pair_order` is `Some(o)`, push `SequencingFilePair::paired(forward, reverse)` in the right orientation. Otherwise the file stays single. Keep the existing sort.
3. Move the unpair code (sequencing_dialog.rs:318-323) into `pub fn unpair(&mut self, idx: usize)`. It must insert the former reverse at `idx + 1` as `SequencingFilePair::single`. Call it from the UI.
4. Tests (unit, in the same file):
   - `A_forward.ab1, B_reverse.ab1` → 2 singles.
   - `B_reverse.ab1, A_forward.ab1, A_reverse.ab1, B_forward.ab1` → 2 pairs, each with the `_forward` file in `forward`.
   - `s_R2_001.fastq.gz, s_R1_001.fastq.gz` → 1 pair with forward = R1.
   - `x_1.fastq, x_2.fastq` → a pair.
   - `A_F.ab1, A_R.ab1` → a pair.
   - `sample_10.fastq, sample_20.fastq` → 2 singles.
   - `sample_1.ab1, sample_2.ab1` → 2 singles.
   - `unpair` keeps both files: `all_paths().len()` stays at 2.

No snapshot changes, because the dialog fixtures set `pairs` directly.

### Batch 2: Sanger pairs from the reads themselves, trimmed (src/analysis/sequencing/{accumulator,report}.rs)
1. `report.rs`:
   - Add `#[serde(default)] pub path: PathBuf` to `SequencingReadView`.
   - Add `pub name: String` to `PairedConsensus`, set to `"{forward stem} / {reverse stem}"`.
   - Fill `path` at accumulator.rs:270. Grep for other `SequencingReadView {` literals (sequencing_results_page.rs:1215) and add the field there.
2. Add to accumulator.rs:
   ```rust
   /// Tramo [inicio, fin) que conserva el recorte de Mott modificado (límite de error 0,05, como phred -trim_alt).
   fn mott_trim(quality: &[u8], cutoff: f64) -> (usize, usize)
   ```
   It is Kadane over `cutoff - phred_to_error_prob(q)`. On all-bad input it returns `(0, 0)`. Use `const MOTT_CUTOFF: f64 = 0.05` and `const MIN_TRIMMED_LEN: usize = 20`.
3. Change `paired_consensus` to take `(&SequencingReadView, &SequencingReadView, cancel)`:
   - Trim each read with `mott_trim`. If either read ends up shorter than `MIN_TRIMMED_LEN`, return `Err`: `"{name}: fewer than 20 bases left after quality trimming"` / `"{name}: quedan menos de 20 bases tras el recorte por calidad"`.
   - Reverse-complement the trimmed reverse sequence and reverse its quality.
   - Pass quality as `f32`. Confidence is `1.0` per base.
   - Keep the Global alignment and `build_paired_consensus`. In the both-bases branch, when the two bases differ, push `conf * 0.5` instead of `conf`.
   - IUPAC letters now pass through unchanged, because the read is used directly with no per-cycle vote.
4. `analyze_paired_paths`:
   - Run the plain analysis, then for each `is_paired` pair whose two paths are both found in `report.reads` (match on `read.path`), call `paired_consensus`.
   - When a pair has no reads (a FASTQ pair), push `PairFailed` with reason `"paired consensus is only built for Sanger (.ab1/.abi) pairs"` / `"el consenso pareado solo se calcula para parejas Sanger (.ab1/.abi)"`.
   - **Delete** the `keep`/`own` plumbing: the `own` parameter of `process_any`, `process_file`, `process_abi_file`, the `FileConsensus` type, the `keep` argument and the `kept` return of `analyze_paths`. Update `analyze_one` and `processed_bytes_match_the_file_size_on_disk` to the new signatures.
5. Tests:
   - `mott_trim(&[5,5,40,40,…(30×40),5,5], 0.05) == (2, 32)` and `mott_trim(&[0;10], 0.05) == (0, 0)`.
   - A synthetic pair (forward 60 bases at Q40 with an `M` at index 5; reverse = the reverse complement of the forward's last 40 bases, Q40) gives a consensus that contains `M` and has coverage 2 over the overlap.
   - Replace `paired_consensus_matches_single_file_analysis` (it no longer holds by design) with `paired_fixture_consensus_is_trimmed`. The untrimmed A contig is about 1063 bp (254 bp stagger + 809). Assert `800 < len < 1063` and `paired_consensuses[0].name == "A_forward / A_reverse"`.
   - Keep `paired_ab1_reads_give_a_consensus`.

### Batch 3: gate the run-level consensus (accumulator.rs `finalize`, report.rs, export.rs, results page)
1. In `finalize`, after building `consensus`, set it to `None` when either of these holds:
   - `!self.read_views.is_empty()`, i.e. any ABI read. The pairs and single reads replace it.
   - The median of `top_count / reads` over cycles with `reads * 2 >= self.reads` is below `const MIN_CONSENSUS_AGREEMENT: f32 = 0.8`. In that case, also push a new warning `SequencingWarning::ConsensusSkipped { agreement: f32 }`.
   
   Reuse `confidence[i]` to get the agreement. The comment should explain the why: without alignment, indels or mixed strands make the per-position vote meaningless.
2. Add the `ConsensusSkipped` arm to the two warning `match`es (sequencing_results_page.rs:283, export.rs:19):
   - EN: `"⚠ No consensus: only {:.0}% of reads agree per position (needs 80%). Reads with indels, both strands or several loci cannot be merged position by position."`
   - ES: `"⚠ Sin consenso: solo el {:.0}% de las lecturas coincide por posición (hace falta el 80%). Lecturas con indels, de ambas hebras o de varios loci no se pueden combinar posición a posición."`
   - The Markdown version drops the leading `⚠ ` and starts with `- `.
3. Tests:
   - The existing `consensus_quality_is_the_mean_per_cycle` (agreement 1.0) still passes.
   - New `shifted_reads_give_no_consensus`: take a fixed 50-mer with no two adjacent equal bases, for example `"ACGT".repeat(13)[..50]`. Make 5 copies of it and 5 copies of `&s[1..]`, so agreement is 0.5 at every position. Expect `consensus.is_none()` plus a `ConsensusSkipped` warning. The warning text formats `agreement * 100.0` with `{:.0}`.
   - New `abi_run_has_no_run_level_consensus`: `analyze_one(A_forward.ab1).consensus.is_none()`, with `reads.len() == 1`.
   - Optional manual check: the root FASTQ now yields no consensus plus the warning (agreement about 38%).

### Batch 4: results page, read selector and open buttons (src/ui/sequencing_results_page.rs, src/ui/app/{layout,session_actions}.rs)
1. `SequencingResultsState`:
   - Replace `editor: Option<SequenceEditorState>` with `editors: Vec<SequenceEditorState>`, built from **every** read that has traces (same filter as today), plus `selected_read: usize`.
   - Use a Vec rather than rebuilding on change, so edits survive switching reads.
   - Update the uses at lines 202 and 545, and the tests at 1209 and 1229 (`editors.is_empty()`, `editors.len() == 1`).
2. In the "Sequence and chromatogram" block, when `editors.len() > 1`, draw a horizontal row before the frame:
   - `ui.label(tr!("Read", "Lectura"))`, then `egui::ComboBox::from_id_salt("sequencing_read")` with `selected_text` = the selected read name and one `selectable_value` per editor (house style: pcr_page.rs:372).
   - The block then shows `editors[selected_read]`.
3. Run-level consensus card: after the "Export consensus (FASTA)" button (line 416), add `primary_action(ui, open_consensus_label())`. It sets `open_request = Some(OpenSequenceRequest { name: consensus_name.clone(), sequence: consensus.sequence.clone() })`.
4. Pair card:
   - Heading: replace `trf!("Pair {}", …)` with `paired.name`.
   - Add `ui.weak(tr!("Low-quality ends trimmed (Mott, error limit 0.05).", "Extremos de baja calidad recortados (Mott, límite de error 0,05)."))`.
   - Keep the visible pair button, which already opens a new tab. Change its label from `trf!("Open in editor (Pair {})", …)` to `tr!("Open consensus in a new tab", "Abrir consenso en una pestaña nueva")`.
   - In `App::open_sequence_editor` (session_actions.rs:65-69), name the tab `trf!("{} (consensus)", "{} (consenso)", paired.name)` instead of the first 20 bases.
   - Do **not** delete `open_sequence_editor`. It is the only non-test constructor of `Tab::SequenceEditor`, so removing it would make clippy `-D warnings` fail on a never-constructed variant.
   - In the context menu (line 514), use `paired.name` in `paired_name` instead of "dataset (paired consensus n)".
5. Tests (egui_kittest, in sequencing_results_page tests):
   - `read_selector_switches_reads`: a report with 2 reads that have traces (names `A_forward`, `A_reverse`) → `editors.len() == 2`. Click the combo, click `A_reverse`, and assert `selected_read == 1`.
   - `consensus_button_requests_open`: a report with a consensus → click `open_consensus_label()` → `take_open_request()` has the consensus sequence.
   - `paired_button_requests_editor`: a report with one `PairedConsensus { name: "A_forward / A_reverse", … }` → click "Open consensus in a new tab" → `take_editor_request()` returns that pair.
   - In src/ui/app/tests.rs: `open_sequence_editor` with that pair → the active tab title is `"A_forward / A_reverse (consensus)"`.

## Expected snapshot changes
- `sequencing_results_consensus_light_1280x720.png` and `sequencing_results_consensus_dark_1280x720.png` change because of the new "Open consensus in sequence viewer" button below "Export consensus (FASTA)". The fixture sets `report.consensus` directly, so the Batch 3 gate does not hide it.
- No others. The results fixtures without a consensus have no reads, so they get no selector, and no fixture has paired consensuses. The dialog fixtures set `pairs` directly.
- If any other PNG fails, stop and report it. Do not regenerate it.

---

## Reported only (user decides)
- **R1. Real FASTQ consensus** for amplicon reads with nanopore-like indels.
  - Option A, star alignment with the existing aligner, no new dependency (about 120 lines):
    - Choose a seed: the read closest to the median length with the best mean Q.
    - Orient every read by shared 13-mers with the seed vs its reverse complement.
    - Subsample to at most 500 reads, then globally align each read to the seed.
    - Take a majority vote per seed column (base or deletion), plus single-base insertions seen in more than 50% of reads. Optionally run a second round using the consensus as the seed.
    - Cost: 500 × 200² ≈ 20 M DP cells, under a second in release. The crate itself is not optimised in dev (`profile.dev.package."*"` only covers dependencies), so tests must use small inputs.
  - Option B, POA with `rust-bio` `bio::alignment::poa`: a large dependency tree. It also needs subsampling, because the graph grows with nanopore errors, and it needs the same orientation step.
  - Recommendation: A, only if the user needs FASTQ consensus. Otherwise the gate is the honest state.
- **R2. Edited base calls**: use the openreadout "edited base calls" table (PBAS1) when present, so a user's edits in the instrument software win.
- **R3. Consensus quality** is an arithmetic Phred mean while totals average error probability. Pick one convention and relabel. This only matters for FASTQ amplicon consensuses that pass the gate.
- **R4. Markdown report** omits the consensus and the paired consensuses. Append them as FASTA blocks.
- **R5. Dead warning** `SequencingWarning::EmptyFile`: one empty FASTQ aborts the whole run. Either skip that file with this warning, or delete the variant.
- **R6. Paired base choice on disagreement** keeps the winner's Phred. phrap-style tools lower it (for example q_hi − q_lo). Small, but it changes displayed values.
- **R7. Behaviour removed by Batch 2:** FASTQ R1/R2 pairs no longer get a "paired consensus". Today's version merges two per-position file consensuses, which is invalid for the same reasons as section 3. They get a `PairFailed` note instead. Read-pair merging (FLASH/PEAR-style) is a separate feature.
- **R8. N50** is not computed. The median is shown. Add N50 only if the user wants it for long-read runs.

## Amendments (override the batches above)

- **A1 (Batch 4, item 4).** The pair button must open a normal document tab directly: send the same `OpenSequenceRequest` as the context-menu `paired_request`, with name `trf!("{} (consensus)", "{} (consenso)", paired.name)`.
  Then delete the now unused intermediate tab: `Tab::SequenceEditor` and all its match arms, `open_sequence_editor`, `editor_to_document`, `convert_dirty_editors`, `pending_editor`/`take_editor_request`, `SequenceEditorState::from_sequence` if only tests use it, and the tests that only cover the removed tab (report each). `SequenceEditorState` itself stays: the results page uses it for chromatograms.
  This replaces "Do not delete open_sequence_editor" and the tests `paired_button_requests_editor` / `open_sequence_editor` title: test instead that clicking the button yields an `OpenSequenceRequest` with the pair's sequence (including an IUPAC letter) and that name.
  Check that a document opened this way counts as unsaved, so closing it warns the user.
- **A2 (Batch 4, tests).** In the read selector test "A_reverse" can match twice (combo text and popup item): use `get_all_by_label` and pick the popup item.
- **A3 (snapshots).** The new run-level button uses the existing `open_consensus_label()` ("Open consensus in sequence viewer").

---

## Phase 2: aligner audit and FASTQ consensus

Supersedes Reported-only item R1 and the per-position vote plus 80% gate from Batch 3. The rules for every batch above still apply.
Gate after each batch: `cargo build`, `cargo clippy --all-targets -- -D warnings`, `cargo test` (708 passed / 2 ignored before Phase 2; each batch lists the tests it adds or removes). Never set `UPDATE_SNAPSHOTS`.
The evidence below comes from a throwaway crate that copied `alignment.rs` and `msa.rs` verbatim. No project data left the machine.

### Audit of src/analysis/alignment.rs (evidence)

- **DP core is correct.** I ran a differential fuzz against an exhaustive enumeration of every alignment for lengths ≤ 6, and against an independent i64 Gotoh for lengths ≤ 60, over 5 seeds × 70,000 cases:
  - Alphabets: IUPAC DNA and protein incl. B/Z/X/\*.
  - Matrices: NUC_4_4, DNA_SIMPLE, BLOSUM62_SIMPLE and BLOSUM62_FULL.
  - Gap pairs: 10/1, 11/1, 5/2, 1/1, 0/0, 2/3, 3/0 and 8/8. Modes: Global and Local.
  - Result: 0 failures in score equality, in rescoring the returned strings with the affine model, in ungapped strings equal to `query[query_start..query_end]` / `target[target_start..target_end]`, in local coordinates, and in midline length.
  - The MSA profile merge (`merge_profiles`, its own DP) of two single sequences also matched the optimum in 14,000 cases.
- **Gap convention:** a gap of length L costs `gap_open + (L-1)·gap_extend`, the EMBOSS convention. Three states without X↔Y transitions (Durbin). This means a gap in one sequence directly followed by a gap in the other is never produced. It only changes the optimum when `2·gap_open < -mismatch`, which the dialog can reach with gap open = 1 (range 1..=50). This is a convention, not a bug.
- **Bug 1, real: `find_best_local_match` misses the true hit when early decoys exist.** `seed_windows` keeps the first `cap` (12) candidate windows *in target order*, so any 12 earlier partial k-mer hits evict the real one. The same applies to `find_local_matches` with cap 32. Users: Find similar (job.rs:419/430), the feature menu (feature_menu.rs:1239/1267) and the feature matcher (matcher.rs:92/118).
  - Repro: random 400-mer query; the target is 13 × (`query[..11]` + 300 random bases), then the query, then 5,900 random bases (q·t = 4.14 M, so the seeded path is taken). Today the result is `target_start = 311` with about 49% identity. Expected: 4043 with 100% identity.
  - Fix (Batch 1): vote per diagonal, keep the `cap` diagonals with the most votes, and merge neighbouring diagonals.
- **Bug 2, real: no memory bound on the seeded local search.**
  - Find similar sends the *whole document* as the query (jobs.rs:871), and `run_find_similar` (job.rs:407) has no `MAX_DP_CELLS` check, unlike `run_pairwise`.
  - When q·t > 4 M, each candidate window costs q·(q + 2·margin) cells at 12 B each. Anything over about 6.3 kb exceeds `MAX_DP_CELLS`.
  - Measured in release: a 10 kb query against a 50 kb target peaks at 1.18 GB RSS and takes 21 s, because up to 12 windows include spurious 11-mer hits. A 20 kb query would need about 4.8 GB per window.
  - The feature-alignment path (feature_menu.rs:1239/1267) has the same exposure for long features.
  - Fix in Batch P1, item 6.
- **Not reachable (report only):** `align_pairwise("", "ACGT")` returns score 0 and aligned strings of different length. The dialog rejects empty input (alignment_dialog.rs:335), MSA rejects empty input, and the paired path needs at least 20 bases. Lower case is scored as a mismatch against upper case, and every caller uppercases first. `NUC_4_4` is plain +5/−4, so N or R vs A is a full mismatch, unlike the real NUC.4.4.
- **Performance** (3 × `Vec<Vec<i32>>`, 12 B/cell; 6000×6000 peaks at 425 MB RSS):

  | Build | Mode | Speed |
  |---|---|---|
  | Release | Global | 61-70 Mcells/s |
  | Release | Local | 56-62 Mcells/s |
  | Dev (this crate is not optimised) | Global | 7.3 Mcells/s |
  | Dev | Local | 5.1 Mcells/s |

### Real data (1_control_psbA3_2019_minq7.fastq)

- **Reads:** 4,437 ONT reads (runid/ch headers). Length 115-438, p10/median/p90 = 189/199/209, and 95% fall in 180-220. The median per-read mean Phred is 13.5.
- **One locus:**
  - There are only 211 canonical 13-mers present in ≥ 5% of reads, about one 150-200 bp amplicon.
  - In the whole file, 4,425 of 4,437 reads (99.7%) align to the 146 bp consensus at ≥ 70% identity and ≥ 30% span:
    - 2,426 forward and 1,999 reverse;
    - median identity 88.8%, p10 81.5%;
    - 12 rejected for low identity.
    - This replaces Phase 1's "716 unclassified by k-mer". In the 300-read sample, 298 are used.
  - The ONT ligation-adapter fragment `TTGTACTTCGTTC` sits within the first 60 bases of 702 reads exactly, and approximately on most of them. Its reverse complement never occurs at read ends.
- **Read structure:** about 50 bases of adapter/barcode, then a 146 bp amplicon. The amplicon starts `GACAAGAAAGTTGTCGGTGTCTTTGTG…` and ends with exactly its reverse complement (`…CACAAAGACACCGACAACTTTCTTGTC`), an inverted terminal tag.
- **Consensus:** the aligned consensus is **146 bp**. It is shorter than the 199 bp reads by design: the one-strand 5′ adapter prefix is trimmed (see the strand trim below).

### Algorithm (prototype measured; the code below is the prototype adapted)

1. **Sampling while streaming.** A deterministic reservoir of `SAMPLE_READS = 300` reads (xorshift64, fixed seed) only stores reads of 1..=`MAX_READ_LEN = 3000` bp. Memory stays ≤ 2 MB whatever the file size.
2. **Budget.** Keep `min(sample, 100_000_000 / median²)` reads, so every pass is ≤ 1e8 DP cells: about 1.5 s in release, and 300 reads at 200 bp.
3. **Seed.** Among reads within ±15% of the median length, take the one sharing the most canonical 11-mers with all others. Ties go to the lowest index.
   - The length filter is needed. Without it, a concatemer (amplicon + its reverse complement) wins the seed and the consensus doubles (measured: 600 bp instead of 300).
4. **Orientation.** Align each read and its reverse complement to the seed. Keep the strand with the higher score (forward on ties), and remember the strand.
5. **Alignment.** Semi-global (new `AlignmentMode::SemiGlobal`): end gaps free in both sequences, with ONT-like scoring match 2, mismatch −4, gap open 4, extend 2.
   - A read is used when score > 0, identity ≥ 70% and it spans ≥ 30% of the template.
   - This also removes contaminants: with a 15% contaminant, 253 of 300 reads are used; with a 40% second locus, 182 of 300.
6. **Pileup.** Before counting, move every gap to the right end of its homopolymer (`shift_gaps_right`), so reads vote in the same column. Count per template column: A/C/G/T/deletion, plus the quality sum and depth per strand. Insertions are counted per offset after a column.
7. **Call.** Each column gets the plurality of A/C/G/T/deletion; on a tie, the base beats the deletion and the lowest index wins. An inserted base at offset k is emitted when the reads with an insertion of length > k are more than half of the reads spanning both neighbours.
8. **Polish.** Repeat 5-7 with the new template, up to `MAX_ROUNDS = 4`. The real file converges in 3. The values returned always come from a pileup of the returned sequence.
9. **Trim ends covered by one strand only** (adapters and barcodes): keep the span where each strand's depth is ≥ 0.2 × that strand's maximum.
   - A strand with < 10% of the total depth is ignored, so single-strand libraries still work.
   - If no column passes, keep everything.
10. **Orientation of the output:** the strand most used reads came from, so the result does not depend on the seed.
11. **Per position:**
    - quality = mean Phred of the supporting read bases (the same arithmetic convention as before);
    - confidence = support / depth;
    - coverage = depth;
    - ambiguity = IUPAC of the top two bases when the second is > 20% of the top (unchanged rule).
12. **Gate.** `used * 2 < sampled` gives no consensus and `ConsensusSkipped { reason }`. `used * 10 < sampled * 9` gives a consensus plus `ConsensusPartial`.

**Measured results.** Release unless noted; the dev time is the test-relevant one.

| Case | Result |
|---|---|
| Real file, 300 reads | 146 bp, 298/300 used, median read identity 85.9%, 3 rounds, 0.65 s release / 8.2 s dev |
| Two disjoint halves (even/odd reads, 300 each) | 0 edits between them (cap 100: 0; cap 500: 1). Without the strand trim the halves gave 146 vs 194 bp |
| Synthetic, 300 bp template, 300 reads (3% sub, 3% del with 8% in homopolymers, 2% ins, 45% RC, 20% partial, 30 bp adapter on 80%), 10 seeds | 4.8-5.1 edits / 300 bp, all ±1 homopolymer lengths (runs ≥ 5); 1.1 s per run |
| + 15% same-length contaminant | 4.9 edits, 253/300 used |
| + 40% second locus | 6.3 edits, 182/300 used (→ `ConsensusPartial`) |
| 20 reads only | 5.1-7.8 edits |
| Shotgun (all reads from different templates) | 1/300 used (→ no consensus) |
| + 3 concatemer reads | 4.5-6.2 edits with the length filter; 600 bp consensus without it |

Half-vs-half agreement shows reproducibility, not accuracy. The synthetic runs are the accuracy evidence.

---

### Batch P1: aligner fixes and semi-global mode (src/analysis/alignment.rs, src/ui/alignment_dialog.rs, src/ui/job.rs, src/ui/feature_menu.rs)

1. **Add the variant** `/// Semi-global: end gaps are free in both sequences (reads against a template).` `SemiGlobal,` to `AlignmentMode`.
2. **In `align_pairwise_impl`:**
   - **Init:** `AlignmentMode::Local | AlignmentMode::SemiGlobal => { …existing local init… }`. M borders are 0 and gap borders stay MIN.
   - **Fill:** unchanged. Only Local clamps to 0.
   - **Traceback start:** add this arm:
     ```rust
     AlignmentMode::SemiGlobal => {
         // Los huecos finales son gratis: se termina en la mejor celda de la última fila o columna.
         let mut best = (i32::MIN, n, m, TraceState::Match);
         let cells = (1..=m).map(|jj| (n, jj)).chain((1..n).map(|ii| (ii, m)));
         for (ii, jj) in cells {
             for (score, state) in [
                 (m_score[ii][jj], TraceState::Match),
                 (ix_score[ii][jj], TraceState::GapY),
                 (iy_score[ii][jj], TraceState::GapX),
             ] {
                 if score > best.0 {
                     best = (score, ii, jj, state);
                 }
             }
         }
         (best.1, best.2, best.3)
     }
     ```
     Gap states must be included. Ending on a trailing gap in the *other* sequence beats a mismatch (fuzz counterexample: `CTC`/`CTG` with NUC 2/3 gives 8, not 6).
   - **Traceback:** in the `GapX` and `GapY` arms, replace `config.mode == AlignmentMode::Local` with `config.mode != AlignmentMode::Global`. The Match arm already stops at i == 0 or j == 0. The "stop at 0" block stays Local-only.
   - **Global coordinates:** the `if config.mode == AlignmentMode::Global { query_start = 0 … }` block stays Global-only. SemiGlobal reports coordinates like Local.
   - **`final_score`:** add `AlignmentMode::SemiGlobal => m_score[query_end][target_end].max(ix_score[query_end][target_end]).max(iy_score[query_end][target_end]),`.
3. **alignment_dialog.rs:759:** add the label arm `AlignmentMode::SemiGlobal => tr!("Semi-global (free end gaps)", "Semiglobal (extremos libres)"),`. Do **not** add it to the combo: nobody asked for it, and the combo would change UI tests.
4. **`seed_windows` (Bug 1).** Replace the body after the query k-mer map with:
   - Votes per diagonal: `HashMap<isize, u32>`, keyed by `target_position - query_position`.
   - A budget `const MAX_SEED_VOTES: usize = 200_000;`, which breaks out of the scan when spent. Comment: "Tope para secuencias repetitivas, donde cada posición acierta en cientos de diagonales." Without it, `"ACGT"×125` against a 1 Mb `"ACGT"` repeat took 28 s in dev; with it, 0.76 s (today: 0.63 s).
   - Sort `(diagonal, count)` by `(Reverse(count), diagonal)`.
   - Walk the sorted list. Skip a diagonal within `margin` of one already chosen ("Las diagonales vecinas (indels) caen en la misma ventana.").
   - Insert the window `(max(d - margin, 0), min(d + query_len + margin, target_len))` exactly as today, and stop at `cap`. Keep the existing cancel checks every 4096 target positions.
   - Comment the why above the votes: "Votos por diagonal: el tope se queda con las diagonales con más semillas, no con las primeras del objetivo."
6. **Bug 2 (memory bound).** Add this to alignment.rs:
   ```rust
   /// Whether the seeded local search stays within `MAX_DP_CELLS` for each window.
   pub(crate) fn local_search_fits(query_len: usize, target_len: usize) -> bool {
       query_len.saturating_mul(target_len) <= 4_000_000
           || query_len.saturating_mul(query_len + 64) <= MAX_DP_CELLS
   }
   ```
   Lift the literal `4_000_000`, used twice today, into `const FULL_LOCAL_LIMIT: usize = 4_000_000;` and use it here too. `64` is `2 × max margin`.
   - In `run_find_similar` (job.rs:407), first: `if !alignment::local_search_fits(job.query.len(), job.target.len()) { return JobResult::Failed(trf!("The query is too long to search for similar regions ({} residues; each candidate window would exceed {} cells). Select a shorter region and use pairwise alignment.", "La consulta es demasiado larga para buscar regiones similares ({} residuos; cada ventana candidata superaría {} celdas). Selecciona una región más corta y usa el alineamiento por pares.", job.query.len(), MAX_DP_CELLS)); }`
   - In `compute_feature_alignments_impl` (feature_menu.rs), when `!local_search_fits(query.len(), sequence.residues.len())`, return `Some(FeatureAlignments::default())` with the comment `// shortcut: features too long for the local search show no matches; add a message if users hit it.`
7. **Tests** (in `alignment.rs` tests; all are dev-fast):
   - `best_local_match_ignores_earlier_partial_seeds`: the Bug 1 repro with xorshift64 seed `0x9E37_79B9_7F4A_7C15`, `b"ACGT"[(x % 4)]`, query `dna(400)`, then the target built as above. Assert `target_start == true_start` and `identity == 100.0`. It runs 0.9 s in dev and fails before the fix (returns 311).
   - `semiglobal_matches_exhaustive_search`: 300 cases.
     - Inputs: xorshift, lengths 1..=5 over `b"ACGT"`, configs `(NUC_4_4,10,1)`, `(DNA_SIMPLE,1,1)` and `(NUC_4_4,2,3)`.
     - Reference: a recursive exhaustive `global(q, t, prev)` with the same gap rules. `prev` is 0 for match, 1 for a gap in the target (consumes q) and 2 for a gap in the query. The 1→2 and 2→1 transitions are forbidden. A run costs `gap_open` to open and `gap_extend` to continue.
     - The semi-global optimum is the max over `q[i1..i2]`, `t[j1..j2]` with `(i1 == 0 || j1 == 0) && (i2 == n || j2 == m)` and not both empty, where an empty side costs `-(open + (len-1)·extend)`.
     - Assert:
       - the score equals the reference;
       - rescoring the returned aligned strings with the same affine rules gives the score;
       - the ungapped aligned strings equal `q[query_start..query_end]` and `t[target_start..target_end]`;
       - `query_start == 0 || target_start == 0`;
       - `query_end == n || target_end == m`.
   - `semiglobal_aligns_a_partial_read_without_end_penalties`: `align_pairwise("CCCCACGTACGTAC", "ACGTACGTACGGGG", semi)` with NUC 10/1 gives score 50 (ten matches), `query_start == 4` and `target_end == 10`.
   - `local_search_fits_rejects_long_queries`: `local_search_fits(6000, 50_000)` is true, `local_search_fits(7000, 50_000)` is false and `local_search_fits(7000, 500)` is true (small-product path).
   - Expected: 708 + 4 = 712 passed.

No snapshot changes.

### Batch P2: aligned FASTQ consensus (new src/analysis/sequencing/consensus.rs; accumulator.rs, report.rs, mod.rs, export.rs, sequencing_results_page.rs warning arms)

1. **report.rs:**
   - Replace `ConsensusSkipped { agreement: f32 }` with `ConsensusSkipped { reason: String }`. This is safe: the variant is new in the uncommitted Phase 1.
   - Add `ConsensusPartial { used: usize, sampled: usize }`.
   - Add `#[serde(default)] pub reads_used: usize` and `#[serde(default)] pub reads_sampled: usize` to `ConsensusSequence`, with doc comments "Reads aligned into the consensus" / "Reads sampled for the consensus (0 = not an aligned consensus)".
   - Add `reads_used: 0, reads_sampled: 0` to the two literals (sequencing_results_page.rs:1372, ui_tests.rs:991).
2. **mod.rs:** `mod consensus;` (private).
3. **consensus.rs**, with Spanish one-line *why* comments. Adapted from the measured prototype:
   ```rust
   //! Consenso de amplicones FASTQ: alinea una muestra de lecturas contra una semilla y pule.
   use std::sync::atomic::AtomicBool;

   use crate::analysis::alignment::{self, AlignmentConfig, AlignmentMode, SubstitutionMatrix};
   use crate::analysis::iupac::reverse_complement;
   use crate::analysis::sequencing::report::ConsensusSequence;

   const SAMPLE_READS: usize = 300;
   pub(super) const MAX_READ_LEN: usize = 3000;
   const CELLS_PER_PASS: usize = 100_000_000;
   const MIN_IDENTITY: f32 = 70.0;
   const MIN_SPAN: f32 = 0.3;
   const MAX_ROUNDS: usize = 4;
   const STRAND_TRIM: f32 = 0.2;
   const SEED_K: usize = 11;
   // Puntuación tipo nanopore (minimap2 map-ont): los indels de 1 pb son el error más común.
   const CONFIG: AlignmentConfig = AlignmentConfig {
       matrix: SubstitutionMatrix { match_score: 2, mismatch_score: -4, full: None },
       gap_open: 4,
       gap_extend: 2,
       mode: AlignmentMode::SemiGlobal,
   };
   const BASES: [u8; 4] = *b"ACGT";
   ```
   - **`#[derive(Default)] pub(super) struct ReadSample { reads: Vec<(String, Vec<u8>)>, seen: u64, state: u64 }`** with `pub(super) fn offer(&mut self, sequence: &str, quality: &[u8])`:
     - Skip `len == 0 || len > MAX_READ_LEN`, then `seen += 1`.
     - Push while `< SAMPLE_READS`. Otherwise, set `state = 0x2545_F491_4F6C_DD1D` if it is 0, run xorshift64 (`^= <<13; ^= >>7; ^= <<17`), take `slot = state % seen`, and replace when `slot < SAMPLE_READS`.
   - **`pub(super) fn aligned_consensus(sample: ReadSample, cancel: &AtomicBool) -> Option<Result<ConsensusSequence, String>>`.** `None` means cancelled.
     - **Empty sample:** `Err(trf!("no read is {} bp or shorter; the aligned consensus is meant for amplicons.", "ninguna lectura mide {} pb o menos; el consenso alineado está pensado para amplicones.", MAX_READ_LEN))`.
     - **Budget:** `median` = sorted lengths at `len/2`. Truncate the reads to `(CELLS_PER_PASS / (median * median)).clamp(1, len)`, and set `sampled = reads.len()`.
     - **Seed:** `seed_index`, as described below.
     - **Orientation:** for each read, `f = align(read, seed).score`, `r = align(rc(read), seed).score`, and keep `(seq, qual, strand)` with strand 1 when `r > f`. Use `reverse_complement(seq, false)` and reverse the quality.
     - **Loop:** `pile = pileup(template)`, then `next = call(&pile).sequence`, and break on `next == template` or `rounds == MAX_ROUNDS`. On the cap, re-pile `next` when it differs, so the values describe the returned sequence.
     - **Gate:** `used * 2 < sampled` → `Err(trf!("only {} of {} sampled reads ({:.0}%) align to a common sequence (needs 50%). The reads may come from several loci or a shotgun library.", "solo {} de {} lecturas muestreadas ({:.0}%) se alinean con una secuencia común (hace falta el 50%). Las lecturas pueden venir de varios loci o de una librería shotgun.", used, sampled, pct))`.
     - **Finish:** strand trim. Then, when `strand_used[1] > strand_used[0]`, reverse-complement the sequence and reverse `quality`, `confidence` and `coverage`. Reverse-complement `ambiguities` too, by collecting it into a `String`, applying `reverse_complement(…, false)` and collecting the chars back, because it holds bases and IUPAC codes. Return `ConsensusSequence { length, reads_used: used, reads_sampled: sampled, … }`.
     - Every alignment goes through `alignment::align_pairwise_cancellable(…, cancel)?`, which gives a cancel check per read.
   - **`fn seed_index(reads) -> usize`:**
     - Canonical 2-bit k-mers (k = 11, `min(fwd, rc)`, non-ACGT → 0), sorted and deduped per read.
     - Score = Σ over others of the shared count (merge of two sorted vecs).
     - Candidates are reads with `len.abs_diff(median) * 100 <= median * 15`. Take `max_by_key((score, Reverse(i)))`.
     - Comment: "Solo longitudes cercanas a la mediana: un concatémero (amplicón + su complementaria inversa) ganaría."
   - **`fn shift_gaps_right(q: &mut [u8], t: &mut [u8])`.** Comment: "Lleva cada hueco al final de su homopolímero para que todas las lecturas voten en la misma columna."
     ```rust
     fn pass(a: &mut [u8], b: &[u8]) -> bool {
         let mut moved = false;
         for i in 0..a.len().saturating_sub(1) {
             if a[i] == b'-' && a[i + 1] != b'-' && b[i + 1] != b'-' && a[i + 1] == b[i] && b[i] == b[i + 1] {
                 a.swap(i, i + 1);
                 moved = true;
             }
         }
         moved
     }
     while pass(q, t) | pass(t, q) {}
     ```
   - **`struct Column { counts: [u32; 5], qual: [u32; 4], depth: u32, strand_depth: [u32; 2], ins: Vec<([u32; 4], [u32; 4])> }`** (Clone, Default) and **`fn pileup(template, reads, cancel) -> Option<Pile { cols, used, strand_used: [usize; 2] }>`**:
     - Align each read and skip it unless `score > 0 && identity >= MIN_IDENTITY && (target_end - target_start) as f32 >= MIN_SPAN * template.len() as f32`.
     - Skip a read when `seq.len() * template.len() > alignment::MAX_DP_CELLS`. This is a guard only: both are ≤ about 3000.
     - Call `shift_gaps_right` on the aligned bytes, then walk the columns from `(query_start, target_start)`:
       - Target `-`: an insertion after `tj - 1`. Only when `tj > 0` and the base is ACGT, add the count and quality at `ins[offset]`, growing `ins` as needed. Then **always** increment `offset` and `qi`, even when nothing was counted; otherwise the read qualities shift.
       - Otherwise: reset `offset`, `depth += 1`, `strand_depth[strand] += 1`. Count a deletion for query `-`; otherwise count the base (ACGT only) and its quality, then `qi += 1`. Finally `tj += 1`.
   - **`fn call(pile) -> Called { sequence, quality, confidence, coverage, ambiguities, strands }`:**
     - Skip depth-0 columns.
     - `k = argmax(counts)` (lowest index wins). When `k < 4`, emit the base with `quality = qual[k] / counts[k]`, `confidence = counts[k] / depth`, `coverage = depth`, its strand depth, and its ambiguity.
     - Ambiguity: the second-best base among the 4. When it is > 0 and `second * 5 > top`, use `iupac_ambiguity(top, second)`; otherwise the base.
     - Then the insertion slot: `span = min(depth, next column's depth)`. For each offset, `total = Σ counts`; stop when `total * 2 <= span`. Otherwise emit the argmax base and push **all** per-position values for it: quality `quals[k] / counts[k]`, confidence `counts[k] / span`, coverage `span`, ambiguity = the base itself, and strands = this column's `strand_depth`. Every emitted base pushes to every vector, so they stay the same length.
   - **Move `iupac_ambiguity`** here from accumulator.rs (its only user).
   - **Strand trim:**
     - `maxs[k] = max strand_depth[k]` and `total = maxs[0] + maxs[1]`.
     - `keep(s) = (0..2).all(|k| maxs[k] * 10 < total || s[k] as f32 >= STRAND_TRIM * maxs[k] as f32)`.
     - The span runs from the first to the last kept index. If none is kept, keep all.
     - Comment: "Los extremos que solo cubre una hebra son adaptadores o códigos de barras."
4. **accumulator.rs:**
   - Add the field `consensus_sample: consensus::ReadSample` (Default). In `process_file`, after `self.process_record(&record)`, call `self.consensus_sample.offer(&record.sequence, &record.qualities)`. FASTQ only.
   - **Delete:** the whole per-position consensus block in `finalize` (`// Compute consensus sequence` through the gate filter); `cycle_quality_sum` (field, init and update); `MIN_CONSENSUS_AGREEMENT`; and `iupac_ambiguity`, now moved. `finalize` sets `consensus: None`.
   - **`analyze_paths`:** before `finalize`, `let sample = std::mem::take(&mut accumulator.consensus_sample);`. After it:
     ```rust
     let mut report = accumulator.finalize();
     // Solo FASTQ: en ABI las lecturas y las parejas sustituyen al consenso global.
     if report.reads.is_empty() {
         match consensus::aligned_consensus(sample, cancel) {
             None => return Err(tr!("Cancelled", "Cancelado").to_string()),
             Some(Ok(consensus)) => {
                 if consensus.reads_used * 10 < consensus.reads_sampled * 9 {
                     report.warnings.push(SequencingWarning::ConsensusPartial { used: consensus.reads_used, sampled: consensus.reads_sampled });
                 }
                 report.consensus = Some(consensus);
             }
             Some(Err(reason)) => report.warnings.push(SequencingWarning::ConsensusSkipped { reason }),
         }
     }
     Ok(report)
     ```
     job.rs:464 discards progress, so do not add a progress phase. Cancellation is the per-read check.
5. **Warning text:**
   - Results page (sequencing_results_page.rs:344):
     - `ConsensusSkipped { reason }` → `trf!("⚠ No consensus: {reason}", "⚠ Sin consenso: {reason}")`.
     - `ConsensusPartial { used, sampled }` → `trf!("⚠ The consensus matches {} of {} sampled reads ({:.0}%); the rest may be another locus, contamination or failed reads.", "⚠ El consenso coincide con {} de {} lecturas muestreadas ({:.0}%); el resto puede ser otro locus, contaminación o lecturas fallidas.", …)` with the same label/wrap/colour as the neighbouring arms.
   - export.rs:45: the same texts without `⚠ `, starting with `- ` and ending with `\n`.
6. **Tests:**
   - Write FASTQ temp files and use `analyze_one`. Use a deterministic xorshift `random_dna`, Q15 = `'0'` in Phred+33.
   - **Remove** `shifted_reads_give_no_consensus`: aligned reads now merge, which is the point.
   - **Keep** `consensus_quality_is_the_mean_per_cycle`, unchanged. Verified on the prototype: `ACGT`@Q40 + `AC`@Q20 → `[30, 30, 40, 40]`, 2 of 2 reads used.
   - **Keep** `abi_run_has_no_run_level_consensus`.
   - **`aligned_consensus_recovers_the_template`:**
     - template = `random_dna(120)` (seed `0x9E37_79B9_7F4A_7C15`).
     - 22 reads: read i = the template with base `(i*13+5)%120` substituted (A→C, otherwise →A), base `(i*7+3)%120` removed, and a `G` inserted at `(i*11+1)%119`.
     - Reads with `i%5==4` cut to `[10..90]`; reads with `i%3==2` reverse-complemented.
     - Plus 1 concatemer `template + rc(template)` and 2 unrelated `random_dna(120)`.
     - Expect `consensus.sequence == template`, `reads_used == 23`, `reads_sampled == 25` and no `ConsensusPartial`. Also assert that `quality`, `confidence`, `coverage` and `ambiguities` all have length `sequence.len()`. Prototype: exact match, 0.20 s in dev.
   - **`unrelated_reads_give_no_consensus`:** 8 × `random_dna(80)` → `consensus.is_none()` and a `ConsensusSkipped` warning whose reason contains `"8"` (prototype: 1/8 used).
   - **`reads_longer_than_the_limit_are_not_sampled`:** 2 reads of 3001 bp → `consensus.is_none()` and a `ConsensusSkipped` warning.
   - **`shift_gaps_right_moves_gaps_to_the_end_of_the_homopolymer`:** query `A-AAC`, target `AAAAC` → query `AAA-C`.
   - Do **not** add a test on the root FASTQ. It is local data and takes 8 s in dev. Check it manually: 146 bp, about 298/300 used, no warning.
   - Expected: 712 − 1 + 4 = 715 passed.

No snapshot changes: the fixtures set `report.consensus` directly and contain no consensus warning.

### Batch P3: show the support on the consensus card (src/ui/sequencing_results_page.rs)

1. After the `Length` label (line 426), when `consensus.reads_sampled > 0`, show `ui.weak(trf!("Aligned from {} of {} sampled reads. Ends covered by one strand only (adapters, barcodes) are trimmed.", "Alineado a partir de {} de {} lecturas muestreadas. Se recortan los extremos que cubre una sola hebra (adaptadores, códigos de barras).", consensus.reads_used, consensus.reads_sampled))`.
2. Test `consensus_card_shows_read_support`: the `consensus_button_requests_open` report with `reads_used: 23, reads_sampled: 25` → `harness.get_by_label_contains("23 of 25")`.
3. No snapshot changes: the two consensus fixtures keep `reads_sampled: 0`, so the line does not render. Expected: 716 passed.

### Limits to tell the user

- Homopolymers longer than about 5 can come out ±1 base. The column vote calls the median run length; fixing that needs signal-level polishing (medaka), which is out of scope. This accounts for all 5 edits per 300 bp in the synthetic runs.
- The consensus cannot extend past the seed read's ends, and ends covered by one strand only are trimmed. On the real file, the 199 bp reads give a 146 bp consensus.
- Only FASTQ-only runs, reads ≤ 3000 bp and the 300-read sample are used. Long amplicons use fewer reads (about 100 at 1 kb, 11 at 3 kb). The worst-case runtime is about 6 × 1e8 cells: roughly 10 s in release, minutes in a dev build.
- Several loci: only the majority locus is built, with `ConsensusPartial` when < 90% of reads match it. Below 50% there is no consensus.
- No minimum read count. A 1- or 2-read FASTQ returns those reads as the consensus, with `ConsensusPartial` when they disagree. This keeps `consensus_quality_is_the_mean_per_cycle` valid.
- The 200,000 seed-vote budget (Batch P1) can bring back the leftmost bias on very large, low-complexity targets.
- Find similar refuses whole-document queries above about 6.3 kb (Bug 2), where today it can use gigabytes.
- Two-halves agreement (0 edits) shows reproducibility, not accuracy.
- The adjacent-gap convention and the `NUC_4_4` IUPAC scoring above are unchanged.

---

## Phase 3: kit trimming and sequencing UI

The "Rules for every batch" at the top still apply. Baseline before Phase 3: **716 passed / 3 ignored** (the third ignored test is the temporary `sequencing_design_shots` in `src/ui/app/shots_tmp.rs`; leave that file alone, it builds no `ConsensusSequence`).
Gate after every batch: `cargo build`, `cargo clippy --all-targets -- -D warnings`, `cargo test`. Snapshot PNGs may change **only** where a batch lists them. Regenerate exactly those with `UPDATE_SNAPSHOTS=1 cargo test <test name>` per listed test, look at the new PNG, and report it. Any other failing snapshot: undo the step and report.
Batches T1-T3 are blocking (the user asked for them). U1-U3 are improvements, in priority order.

### Correction to Phase 2

"Read structure … an inverted terminal tag" is wrong. The 146 bp root consensus is `GAC` + **BC01** + **ONT tail F** (`TTTCTGTTGGTGCTGATATTGC`) + 48 bp insert + RC(**tail R** `ACTTGCCTGTCGCTCTATCTTC`) + RC(BC01) + `GTC`. BC01 is at offset 3 and RC(BC01) at offset 119. These are the ONT PCR-barcoding tails, kept because both strands cover them. The strand trim cannot remove them, which is why T1 exists.

### Evidence

**Kit sequences.** They come from public primary sources, fetched raw from GitHub. No project data was sent.
- **Porechop.** `porechop/adapters.py` at commit `109e437280436d1ec27e5a5b7a34ffb752176390`, https://github.com/rrwick/Porechop/blob/master/porechop/adapters.py. It is GPL-3, like this repo. It has BC01-BC96 (`Adapter('Barcode N (forward)', start_sequence=('BCnn', …))`) and the PCR adapters `PCR_2_start TTTCTGTTGGTGCTGATATTGC` and `PCR_1_start ACTTGCCTGTCGCTCTATCTTC`. **Copy from here.**
- **Dorado (ONT).** `dorado/utils/barcode_kits.cpp` at commit `651980f48c21eb93a5c46c65e1f004136f02c07a`, https://github.com/nanoporetech/dorado/blob/master/dorado/utils/barcode_kits.cpp. Use it only as a cross-check: it is under the ONT Public License, so do not copy from it.
  - Its `BC01`-`BC96` equal Porechop's, all 96 checked by script.
  - Every `NB01`-`NB96` equals a BC or its reverse complement. For example, NB01 = RC(BC01) and NB13 = BC13.
  - The PCR kits (`EXP-PBC001/096`) use `BC_1st_REAR = "TTAACC" + "TTTCTGTTGGTGCTGATATTGC"` and `BC_2nd_REAR = "TTAACC" + "ACTTGCCTGTCGCTCTATCTTC"`.
  - The native kits use the rear flank `NB_1st_REAR = "CAGCACCT"`.
- **Scope.** One table, BC01-BC96 plus the two tails, searched in both orientations. It covers the native (NB), rapid (RB/RBK), PCR (PBC/PCB), 16S (RAB) and LWB barcodes.
  - Excluded: gene-specific primers such as the 16S 27F/1492R in `RAB_*_REAR`, which are target sequence.
  - Ligation and rapid adapters are excluded too: they sit on one strand only, so the Phase 2 strand trim already removes them.

**Matching prototype.** `kitproto.py` in the scratchpad, local only:
- **Method.** Element = full barcode or tail, either orientation, at ≤ 2 edits. It starts ≤ 16 bp after the current cut, and the cut is chained from the outside in. On the opposite end, the same routine runs on the reverse complement.
- **Root consensus.** It removes 49 bp at the start (BC01 + tail F) and 49 bp at the end (BC01 + tail R), and leaves the 48 bp insert.
- **Random 150-mers.** 0 false positives in 300.
- **Why chained.** A "last hit within 120 bp of the end" rule fails on short inserts. On this 146 bp consensus, the window from one end reaches the far tail, so the two ends cross and nothing gets trimmed.

**Where the user chooses.** On the result card, with a checkbox that switches without re-running. It is on by default ("remove"), because a lab user wants the insert.
- A dialog option would change 4 dialog PNGs and would need a re-run to compare.
- The card checkbox only renders when kit ends were found, so no committed PNG changes.

**Dashed lines (confirmed root cause).** `draw_lines` paints one `line_segment` per data point. When the step is < 1 px, horizontal runs of exactly equal values are rounded to pixels and whole stretches vanish periodically.
- Repro: a scratch kittest with a constant 937-point series over 960 px. It renders 14 dashes with per-segment drawing, and one continuous line with a single `egui::Shape::line`.
- Fidelity curves look fine only because their values are never exactly equal.

**Screenshots reviewed.** 136 PNGs, every case at least once in each theme it was shot in.

| Defect | Status |
|---|---|
| Long file names push the dialog off-screen | Confirmed, U3 |
| One empty or corrupt file aborts the run, and the error line runs off-screen (the banner is a non-wrapping `ui.horizontal`) | Confirmed, T3 |
| Mixed ab1+FASTQ gives no consensus and no message (`report.reads.is_empty()` gate) | Confirmed, T3 |
| Dashed lines | Confirmed, U1 |
| 1-2 letter orphan lines in the paired text (`sequence_text` gets the outer `content_width` inside a frame with SP_MD margins) | Confirmed, U2 |
| Legends over the data | Confirmed, U1 |
| Bar value labels collide (101 bins) | Confirmed, U1 |
| "Frecuencia" over the bars (`draw_colored_bar_chart` puts the y label at mid-left inside the plot) | Confirmed, U1 |
| Last x tick overlaps (`407`/`438` print as "4438") | Confirmed, U1 |
| Coverage y ticks crammed (0.0-3.0 in 41 px) | Confirmed, U1 |
| The combo shows `Phred33` (`format!("{:?}")`, while its items read "Phred+33 (…)") | Confirmed, U3 |
| "Traces:" untranslated, and "G=Negro" while G is drawn light grey in dark mode | Confirmed, U2 |
| ES decimals use "." (`45.5%`). The project convention is localised: `base_count` writes `1,2 Mb`, `12.345 pb`, and "0,05" is in the strings | Confirmed, U2 |
| `883678` and `4437` without separators | Confirmed, U2 |
| "⟳" for "Unpair": not in the bundled Inter (the harness panics without system fonts), and a "refresh" glyph is the wrong meaning | Confirmed, U3 |

Own findings:
- **Warnings render below the 340-560 px chromatogram**, so on ABI runs they are off-screen. On Sanger pairs, the paired consensus (the result) comes after the chromatogram of a single read. Fixed in U2.
- **The consensus selection highlights the per-cycle charts.** Consensus positions are not read cycles: they are aligned and strand-trimmed, and now kit-trimmed. Fixed in U2.
- **Four primary buttons are visible at once** in the Export row, and "Export consensus (FASTA)" appears twice (card and Export row). Fixed in U2.
- **Auto y-range goes negative** on Phred: "-1.9" (mixed), "-1.8" (two pairs). The ticks are not round (`0.6, 6.8, 12.9`, `19.2 … 36.6`). Fixed in U1.
- **Duplicated x ticks on short data**: `1 1 1 1 2 2 2` in `sequencing_results_hidpi_dark_1280x720_150pct.png`. Fixed in U1.
- **Histograms have no y scale.** Fixed in U1.
- **The y label "Frequency" on count histograms is misleading.** Fixed in U1.
- **There is no way to copy a consensus.** The text is painted, so it cannot be selected and copied as text. Fixed in T2 (context menu).
- **The page order otherwise works:** summary → consensus → QC → files → export. It is kept.

### Batch T1: detect ONT kit ends on the aligned consensus (new src/analysis/sequencing/kit.rs; report.rs, consensus.rs, mod.rs, export.rs)

1. **report.rs.**
   - Add `KitTrim`:
     ```rust
     /// ONT kit sequences (barcodes, PCR tails) found at the consensus ends.
     #[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
     pub struct KitTrim {
         /// Bases from the 5′ end through the innermost kit element.
         pub start: usize,
         /// Bases from the 3′ end through the innermost kit element.
         pub end: usize,
         /// Elements found, outermost first, joined with " + " (e.g. "BC01 + forward tail").
         pub start_names: String,
         pub end_names: String,
     }
     ```
   - Add two fields to `ConsensusSequence`:
     - `#[serde(default)] pub kit_trim: Option<KitTrim>` with the doc comment "Kit ends detected (not removed) in this sequence".
     - `#[serde(default)] pub kit_removed: bool` with the doc comment "This copy is the consensus with `kit_trim` removed".
   - Add the two fields (`kit_trim: None, kit_removed: false`) to the three literals: sequencing_results_page.rs tests (two of them) and ui_tests.rs (~991).
   - In `impl ConsensusSequence`, add:
     ```rust
     /// The consensus without its kit ends, or `None` when none were found.
     pub fn without_kit(&self) -> Option<ConsensusSequence> {
         let kit = self.kit_trim.as_ref()?;
         let len = self.sequence.len();
         // Un informe de sesión es entrada externa: nada de cortes fuera de rango.
         if kit.start + kit.end > len
             || [self.quality.len(), self.confidence.len(), self.coverage.len(), self.ambiguities.len()]
                 .iter()
                 .any(|&l| l < len)
         {
             return None;
         }
         let range = kit.start..len - kit.end;
         Some(ConsensusSequence {
             sequence: self.sequence[range.clone()].to_owned(),
             length: range.len(),
             quality: self.quality[range.clone()].to_vec(),
             confidence: self.confidence[range.clone()].to_vec(),
             coverage: self.coverage[range.clone()].to_vec(),
             ambiguities: self.ambiguities[range].to_vec(),
             kit_removed: true,
             ..self.clone()
         })
     }
     ```
     It keeps `kit_trim` so that the copy can still say what was removed.
   - In `impl KitTrim`, add `pub fn summary(&self) -> String`. Use `"–"` for an empty names string.
     - EN: `trf!("ONT kit sequences at the ends: {} bp at the start ({}), {} bp at the end ({}).", …)`
     - ES: `"Secuencias del kit de ONT en los extremos: {} pb al inicio ({}), {} pb al final ({})."`
2. **kit.rs.** Add `mod kit;` to mod.rs (private). The module needs:
   - `//! Secuencias del kit de ONT en los extremos del consenso (códigos de barras y colas PCR).`
   - The table below, with a one-line source comment: `// Porechop adapters.py @109e437 (GPL-3); coinciden con Dorado barcode_kits.cpp @651980f.`
   - `const TAIL_F: &str = "TTTCTGTTGGTGCTGATATTGC";` and `const TAIL_R: &str = "ACTTGCCTGTCGCTCTATCTTC";`
   - `const NATIVE_FLANK: &str = "CAGCACCT";`, with the comment "Flanco interior de los códigos nativos (Dorado `NB_1st_REAR`); demasiado corto para buscarlo solo."
   - `const MAX_LEAD: usize = 16;` (bases allowed before each element), `const MIN_IDENTITY: f32 = 85.0;`, `const MIN_INSERT: usize = 20;`.
   - The alignment config: the same as consensus.rs `CONFIG` (SemiGlobal, 2/−4, gap 4/2). Make consensus.rs `CONFIG` `pub(super)` and reuse it; do not duplicate it.
   - **`fn elements() -> Vec<(String, String)>`.** It returns `(name, sequence)` for BC01..BC96, plus `(tr!("forward tail", "cola directa"), TAIL_F)` and `(tr!("reverse tail", "cola inversa"), TAIL_R)`. Each element appears twice: as is and as `reverse_complement(…, false)`, with the same name.
   - **`fn trim_start(sequence: &str, elements: &[(String, String)]) -> (usize, Vec<String>)`.**
     - Start with `pos = 0`. Up to 4 times:
       - For each element, align it (query) against `target = &sequence[pos..(pos + MAX_LEAD + element.len() + 4).min(len)]` with `alignment::align_pairwise`.
       - It is a hit when all of these hold:
         - `a.score > 0`
         - `a.identity >= MIN_IDENTITY`
         - `a.query_end - a.query_start + 2 >= element.len()`
         - `a.target_start <= MAX_LEAD`
       - Keep the hit with the smallest `target_start`, ties to the higher score. Advance `pos += a.target_end` and push the name. Stop when nothing hits.
     - Then, if `pos > 0` and `sequence[pos..].starts_with(NATIVE_FLANK)`, add `NATIVE_FLANK.len()`.
     - Comment: "Encadenado desde fuera: con insertos cortos, una ventana fija alcanzaría la cola del extremo opuesto."
   - **`pub(super) fn find(sequence: &str) -> Option<KitTrim>`.**
     - `start = trim_start(sequence)` and `end = trim_start(&reverse_complement(sequence, false))`.
     - Return `None` when both are 0, or when `start + end + MIN_INSERT > sequence.len()`.
     - Join the names with `" + "`.
   - Cost: about 1.6 M DP cells per consensus, about 0.25 s in dev.
3. **consensus.rs.** In the final `ConsensusSequence { … }`, set `kit_trim: kit::find(&sequence)` (computed after the orientation step) and `kit_removed: false`. Only the aligned FASTQ consensus gets it; Sanger pairs never do.
4. **export.rs `to_markdown`.** Close R4: after the files table, when `report.consensus` is `Some(c)`:
   ~~~text
   tr!("## Consensus sequence\n\n", "## Secuencia consenso\n\n")
   trf!("- **Length**: {} bp\n", "- **Longitud**: {} pb\n", c.length)
   if c.kit_removed, if let Some(kit): trf!("- **Removed**: {}\n", "- **Eliminado**: {}\n", kit.summary())
   "\n```\n" + c.to_fasta(&format!("{}_consensus", report.dataset_name)) + "```\n\n"
   ~~~
5. **Tests.**
   - **kit.rs.** Build the sequences from the public kit constants around `random_dna`; copy the xorshift helper from the accumulator tests. Never use the user's consensus.
     - `finds_pcr_barcodes_and_tails_on_both_ends`:
       - The sequence is `"GAC" + BC07 + TAIL_F + insert(60) + rc(TAIL_R) + rc(BC07) + "GTC"`.
       - Assert `find == Some(KitTrim { start: 49, end: 49, start_names: "BC07 + forward tail", end_names: "BC07 + reverse tail" })`.
       - The language is thread-local in tests (`i18n.rs`, `#[cfg(test)]`) and English by default, so exact English names are safe.
     - `tolerates_two_errors_in_a_barcode`: the same sequence with 2 substitutions inside the first BC07 → `start == 49`.
     - `native_flank_is_included`: `"AAGGTTAA" + rc(BC01) + "CAGCACCT" + insert(60) + "AGGTGCTG" + BC01 + "TTAACCTT"` → `start == 8 + 24 + 8` and `end == 8 + 24 + 8`.
     - `random_sequences_have_no_kit`: 50 × `random_dna(200)` → all `None`.
     - `a_partial_barcode_at_the_edge_is_ignored`: `&BC01[12..] + random_dna(100)` → `None`.
     - `short_insert_is_kept_whole`: barcode + tail on both ends around a 10 bp insert → `None`.
   - **report.rs.** `without_kit_slices_every_vector`: a 10-base consensus with `kit_trim` start 2 and end 3 → length 5, every vector length 5, `kit_removed`, and `sequence == original[2..7]`.
   - **export.rs.** `markdown_has_the_consensus`: a report whose consensus is `ACGT` contains `">{dataset}_consensus\nACGT"`.
   - Expected: 716 + 8 = 724 passed.

No snapshot changes. No committed fixture has kit ends, and the results snapshots stop above the Export section.

Table for kit.rs (item 2):

```rust
const BARCODES: [&str; 96] = [
    "AAGAAAGTTGTCGGTGTCTTTGTG", "TCGATTCCGTTTGTAGTCGTCTGT", "GAGTCTTGTGTCCCAGTTACCAGG", // BC01-BC03
    "TTCGGATTCTATCGTGTTTCCCTA", "CTTGTCCAGGGTTTGTGTAACCTT", "TTCTCGCAAAGGCAGAAAGTAGTC", // BC04-BC06
    "GTGTTACCGTGGGAATGAATCCTT", "TTCAGGGAACAAACCAAGTTACGT", "AACTAGGCACAGCGAGTCTTGGTT", // BC07-BC09
    "AAGCGTTGAAACCTTTGTCCTCTC", "GTTTCATCTATCGGAGGGAATGGA", "CAGGTAGAAAGAAGCAGAATCGGA", // BC10-BC12
    "AGAACGACTTCCATACTCGTGTGA", "AACGAGTCTCTTGGGACCCATAGA", "AGGTCTACCTCGCTAACACCACTG", // BC13-BC15
    "CGTCAACTGACAGTGGTTCGTACT", "ACCCTCCAGGAAAGTACCTCTGAT", "CCAAACCCAACAACCTAGATAGGC", // BC16-BC18
    "GTTCCTCGTGCAGTGTCAAGAGAT", "TTGCGTCCTGTTACGAGAACTCAT", "GAGCCTCTCATTGTCCGTTCTCTA", // BC19-BC21
    "ACCACTGCCATGTATCAAAGTACG", "CTTACTACCCAGTGAACCTCCTCG", "GCATAGTTCTGCATGATGGGTTAG", // BC22-BC24
    "GTAAGTTGGGTATGCAACGCAATG", "CATACAGCGACTACGCATTCTCAT", "CGACGGTTAGATTCACCTCTTACA", // BC25-BC27
    "TGAAACCTAAGAAGGCACCGTATC", "CTAGACACCTTGGGTTGACAGACC", "TCAGTGAGGATCTACTTCGACCCA", // BC28-BC30
    "TGCGTACAGCAATCAGTTACATTG", "CCAGTAGAAGTCCGACAACGTCAT", "CAGACTTGGTACGGTTGGGTAACT", // BC31-BC33
    "GGACGAAGAACTCAAGTCAAAGGC", "CTACTTACGAAGCTGAGGGACTGC", "ATGTCCCAGTTAGAGGAGGAAACA", // BC34-BC36
    "GCTTGCGATTGATGCTTAGTATCA", "ACCACAGGAGGACGATACAGAGAA", "CCACAGTGTCAACTAGAGCCTCTC", // BC37-BC39
    "TAGTTTGGATGACCAAGGATAGCC", "GGAGTTCGTCCAGAGAAGTACACG", "CTACGTGTAAGGCATACCTGCCAG", // BC40-BC42
    "CTTTCGTTGTTGACTCGACGGTAG", "AGTAGAAAGGGTTCCTTCCCACTC", "GATCCAACAGAGATGCCTTCAGTG", // BC43-BC45
    "GCTGTGTTCCACTTCATTCTCCTG", "GTGCAACTTTCCCACAGGTAGTTC", "CATCTGGAACGTGGTACACCTGTA", // BC46-BC48
    "ACTGGTGCAGCTTTGAACATCTAG", "ATGGACTTTGGTAACTTCCTGCGT", "GTTGAATGAGCCTACTGGGTCCTC", // BC49-BC51
    "TGAGAGACAAGATTGTTCGTGGAC", "AGATTCAGACCGTCTCATGCAAAG", "CAAGAGCTTTGACTAAGGAGCATG", // BC52-BC54
    "TGGAAGATGAGACCCTGATCTACG", "TCACTACTCAACAGGTGGCATGAA", "GCTAGGTCAATCTCCTTCGGAAGT", // BC55-BC57
    "CAGGTTACTCCTCCGTGAGTCTGA", "TCAATCAAGAAGGGAAAGCAAGGT", "CATGTTCAACCAAGGCTTCTATGG", // BC58-BC60
    "AGAGGGTACTATGTGCCTCAGCAC", "CACCCACACTTACTTCAGGACGTA", "TTCTGAAGTTCCTGGGTCTTGAAC", // BC61-BC63
    "GACAGACACCGTTCATCGACTTTC", "TTCTCAGTCTTCCTCCAGACAAGG", "CCGATCCTTGTGGCTTCTAACTTC", // BC64-BC66
    "GTTTGTCATACTCGTGTGCTCACC", "GAATCTAAGCAAACACGAAGGTGG", "TACAGTCCGAGCCTCATGTGATCT", // BC67-BC69
    "ACCGAGATCCTACGAATGGAGTGT", "CCTGGGAGCATCAGGTAGTAACAG", "TAGCTGACTGTCTTCCATACCGAC", // BC70-BC72
    "AAGAAACAGGATGACAGAACCCTC", "TACAAGCATCCCAACACTTCCACT", "GACCATTGTGATGAACCCTGTTGT", // BC73-BC75
    "ATGCTTGTTACATCAACCCTGGAC", "CGACCTGTTTCTCAGGGATACAAC", "AACAACCGAACCTTTGAATCAGAA", // BC76-BC78
    "TCTCGGAGATAGTTCTCACTGCTG", "CGGATGAACATAGGATAGCGATTC", "CCTCATCTTGTGAAGTTGTTTCGG", // BC79-BC81
    "ACGGTATGTCGAGTTCCAGGACTA", "TGGCTTGATCTAGGTAAGGTCGAA", "GTAGTGGACCTAGAACCTGTGCCA", // BC82-BC84
    "AACGGAGGAGTTAGTTGGATGATC", "AGGTGATCCCAACAAGCGTAAGTA", "TACATGCTCCTGTTGTTAGGGAGG", // BC85-BC87
    "TCTTCTACTACCGATCCGAAGCAG", "ACAGCATCAATGTTTGGCTAGTTG", "GATGTAGAGGGTACGGTTTGAGGC", // BC88-BC90
    "GGCTCCATAGGAACTCACGCTACT", "TTGTGAGTGGAAAGATACAGGACC", "AGTTTCCATCACTTCAGACTTGGG", // BC91-BC93
    "GATTGTCCTCAAACTGCCACCTAC", "CCTGTCTGGAAGAAGAATGGACTT", "CTGAACGGTCATAGAGTCCACCAT", // BC94-BC96
];
```

### Batch T2: kit toggle and copy on the consensus card (src/ui/sequencing_results_page.rs)

1. **State.** `SequencingResultsState` gets `consensus_without_kit: Option<ConsensusSequence>`, filled in `new` with `report.consensus.as_ref().and_then(ConsensusSequence::without_kit)`, and `pub keep_kit: bool` (default `false`, which means "remove").
2. **Free function** (not a `&self` method, so that the card can still borrow `&mut state.consensus_selection`):
   ```rust
   /// The consensus the user sees: without kit ends unless the user keeps them.
   fn shown_consensus<'a>(report: &'a SequencingReport, without_kit: &'a Option<ConsensusSequence>, keep_kit: bool) -> Option<&'a ConsensusSequence> {
       match without_kit { Some(trimmed) if !keep_kit => Some(trimmed), _ => report.consensus.as_ref() }
   }
   ```
   Every consumer reads it:
   - the length label;
   - `selectable_sequence_text`, including the context menu (open, open selection and the new copy items);
   - the "Open consensus in sequence viewer" button;
   - "Export consensus (FASTA)" on the card;
   - the quality/confidence chart;
   - the Markdown export (item 5).
   - The "Export consensus" button in the Export row is deleted in U2. If U2 is not done, it must also use `shown_consensus`.
3. **Card.** Below the support line, when `state.consensus_without_kit.is_some()`:
   - `let mut remove = !state.keep_kit;`, then `ui.checkbox(&mut remove, tr!("Remove ONT barcodes and tails", "Quitar códigos de barras y colas de ONT"))`. On `changed()`: set `state.keep_kit = !remove`, `state.consensus_selection = SequenceSelection::default()` (the indices belong to the other copy), and `ui.ctx().request_repaint()`.
   - Then `ui.weak(kit.summary())` with `kit` from the full `state.report.consensus`. Use `.on_hover_text(trf!("Start: {}\nEnd: {}", "Inicio: {}\nFinal: {}", &full.sequence[..kit.start], &full.sequence[full.sequence.len() - kit.end..]))`. The removed bases are visible on hover, and in full when the box is cleared.
   - Rewrite the support line, because "barcodes … are kept" is no longer true:
     - EN: `"Aligned from {} of {} sampled reads. Ends covered by one strand only (such as ligation adapters) are trimmed."`
     - ES: `"Alineado a partir de {} de {} lecturas muestreadas. Se recortan los extremos que cubre una sola hebra (como los adaptadores de ligación)."`
4. **Copy.** In the `selectable_sequence_text` context menu, after the open items:
   - `tr!("Copy sequence", "Copiar secuencia")` → `ui.ctx().copy_text(sequence.to_owned())`;
   - when a selection exists, `trf!("Copy selection {}–{}", "Copiar selección {}–{}", lo + 1, hi + 1)` → copies `sequence[lo..=hi]`.
   - Close the menu after each.
5. **Markdown.** In the Export row, build `let report = SequencingReport { consensus: shown_consensus(…).cloned(), ..state.report.clone() };` and pass `&report` to `to_markdown`. That way the report contains the shown copy, with its "Removed" line.
6. **Tests (egui_kittest).** Use the existing `results_harness`, with a report whose consensus is `"GAC" + BC07 + TAIL_F + 60 random + rc(TAIL_R) + rc(BC07) + "GTC"`, `reads_sampled: 25`, `reads_used: 23` and `kit_trim` set by hand (`start 49, end 49`). `quality`, `confidence`, `coverage` and `ambiguities` must all have the full sequence length, or `without_kit` returns `None` and the toggle does not show. Make `TAIL_F` etc. `pub(crate)` if needed, or write the literal.
   - `kit_toggle_switches_the_shown_consensus`:
     - Initially the "Open consensus in sequence viewer" button requests the 60-base insert.
     - Click "Remove ONT barcodes and tails", run, click the open button again → the request now has the full sequence.
   - `kit_toggle_hidden_without_kit_ends`: the `consensus_button_requests_open` report → `query_by_label("Remove ONT barcodes and tails").is_none()`.
   - `copy_sequence_copies_the_shown_consensus`: right-click the sequence, click "Copy sequence", run, then assert the copied text equals the insert. The insert is in the harness output's `platform_output.commands` (`OutputCommand::CopyText`). If kittest does not expose it in 0.37, skip this test and say so.
   - Expected: 724 + 3 = 727 passed (726 if the copy test is skipped).

No snapshot changes: the fixtures have `reads_sampled: 0` and no `kit_trim`.

### Batch T3: one bad file no longer aborts the run; mixed runs get their FASTQ consensus; wrapping error banner (accumulator.rs, report.rs, export.rs, sequencing_results_page.rs, src/ui/app/layout.rs)

1. **report.rs.** Replace the dead `SequencingWarning::EmptyFile { path }` (never emitted) with `FileSkipped { path: PathBuf, reason: String }`. This is serde-safe, because no saved report can contain it.
2. **`analyze_paths`.** Declare `let mut skipped: Vec<(PathBuf, String)> = Vec::new();` before the loop. Then, around `accumulator.process_any(path, cancel, progress)?`:
   ```rust
   let reads_before = accumulator.reads;
   if let Err(error) = accumulator.process_any(path, cancel, progress) {
       // Solo se omite un archivo que no aportó lecturas; uno roto a mitad ya cuenta en los totales.
       if cancel.load(Ordering::Relaxed) || accumulator.reads != reads_before {
           return Err(error);
       }
       skipped.push((path.clone(), error));
   }
   ```
   - After the loop: `if accumulator.reads == 0 && let Some((_, error)) = skipped.first() { return Err(error.clone()); }`, so a run where every file is bad still fails as today.
   - After `finalize`, push one `FileSkipped` per skipped file.
3. **Mixed runs.** Replace `report.reads.is_empty() && report.totals.reads > 0` with `report.totals.reads > report.reads.len() as u64` and the comment "Hay lecturas FASTQ: la muestra solo contiene esas, así que el consenso es válido también junto a archivos ABI." The sample only receives FASTQ reads (`process_file`), so the consensus is never mixed with ABI reads. `abi_run_has_no_run_level_consensus` still holds.
4. **Pairs.** In `analyze_paired_paths`, when either path of a pair is in a `FileSkipped` warning, the `PairFailed` reason becomes `tr!("one of the files was skipped", "se omitió uno de los dos archivos")` instead of the "only Sanger" text.
5. **Text.** Use the file name, not the full path.
   - Results page (warning arm): `trf!("⚠ Skipped {}: {reason}", "⚠ Se omitió {}: {reason}", name)`.
   - export.rs: `"- Skipped {}: {reason}\n"` / `"- Se omitió {}: {reason}\n"`.
6. **layout.rs (~438).** Change the error row from `ui.horizontal` to `ui.horizontal_wrapped`, the same as the notice row below it.
7. **Tests** (accumulator.rs):
   - `an_empty_file_is_skipped_with_a_warning`: an empty FASTQ plus the 2-read `FASTQ` → `totals.reads == 2` and one `FileSkipped`.
   - `a_corrupt_first_record_is_skipped`: `"not a fastq\n"` plus `FASTQ` → the same.
   - `only_bad_files_still_fail`: an empty FASTQ alone → `Err`.
   - `mixed_abi_and_fastq_runs_build_the_fastq_consensus`: `tests/fixtures/ab1/A_forward.ab1` plus 20 copies of one `random_dna(120)` → `consensus.is_some()` and `consensus.length == 120`.
   - Expected: +4.

No snapshot changes: no snapshot sets `App::error`, and no fixture has a skipped file.

### Batch U1: charts (src/ui/charts.rs, plus labels in sequencing_results_page.rs)

charts.rs is only used by the sequencing results page.
1. **Lines.** In `draw_lines`, replace the per-segment loop with `painter.add(egui::Shape::line(points, Stroke::new(2.0, *color)));` (after the fill). This is the confirmed fix for the dashed lines.
2. **Y axis.** Add:
   ```rust
   /// Paso redondo (1, 2 o 5 × 10^k) para unas 5 divisiones.
   fn nice_step(span: f32) -> f32 {
       let raw = (span.max(1e-6)) / 5.0;
       let magnitude = 10f32.powf(raw.log10().floor());
       [1.0, 2.0, 5.0, 10.0].into_iter().map(|m| m * magnitude).find(|&s| s >= raw).unwrap_or(raw)
   }
   ```
   In `draw_lines`:
   - Remember `data_min` before the reference lines are applied.
   - Replace the 5 % padding block. When the caller gave no range:
     - `step = nice_step((max_y - min_y).max(1.0))`;
     - `min_y = (min_y / step).floor() * step`, then `.max(0.0)` when `data_min >= 0.0` (comment: "Phred y porcentajes no bajan de 0");
     - `max_y = (max_y / step).ceil() * step`, and `min_y + step` if equal.
   - With an explicit range, `step = nice_step(max_y - min_y)`. For (0, 100) that gives 20, the same 6 ticks as today; for (0, 3) it gives ticks 0, 1, 2, 3.
   - Ticks at `min_y + k·step` for `k in 0..=((max_y - min_y) / step).round()`, with `decimals = if step >= 1.0 { 0 } else { 1 }`.
   - Delete the `y_decimals` parameter and its two arguments.
3. **X ticks.** `let num_x_ticks = x_ticks.min(max_data_index.max(1));`. This removes `1 1 1 1 2 2 2` on short data.
4. **Legend.** Add `fn paint_legend(painter: &egui::Painter, rect: Rect, items: &[(&str, Color32)], text: Color32)`. It paints right-aligned in the top margin, from `rect.max.x - 8`, at `rect.min.y + 6`: a 10 px swatch, then the name in proportional 10, 12 px between items. Comment: "En el margen superior: dentro del área tapaba los datos." Use it in `draw_lines` (only when `series.len() > 1`, as today) and in `stacked_bar_chart`, and delete both old in-plot legends.
5. **Bars.**
   - In `bar_chart`, draw the value labels only when `bar_width + gap >= 28.0`.
   - In `bar_chart` and `draw_colored_bar_chart` (results page), paint a y scale: the max count (localised grouping from U2's `grouped`, or `to_string()` if U2 is not done) right-aligned at `plot_rect.left_top() - vec2(6, 0)`, and `0` at `left_bottom`.
   - In `draw_colored_bar_chart`, use `margin_top = 24.0` and move the y label to `rect.min + vec2(8, 4)` with `LEFT_TOP`, as the other charts do. That stops it covering the bars.
6. **Stacked x labels.** Label the last cycle only when `cycle % label_step > label_step / 2`, so it cannot collide with the previous label.
7. **Results page labels.**
   - Length and GC histograms: y label `tr!("Reads", "Lecturas")`.
   - Quality histogram and base composition: `"Bases"`.
   - Consensus chart: y label `"Phred / %"`, replacing `tr!("Value", "Valor")`.
   - Coverage chart: height 100 → 120.
8. **Tests.**
   - `nice_step_rounds_to_1_2_5`: `nice_step(100.0) == 20.0`, `nice_step(3.0) == 1.0`, `nice_step(17.4) == 5.0`, `nice_step(0.5) == 0.1`.
   - Expected: +1.

**Expected snapshot changes** (charts are only on the results page):
- `sequencing_results_light_1280x720.png`, `sequencing_results_dark_1280x720.png`: the fidelity y ticks read `100 … 0` without ".0", and the line is one path.
- `sequencing_results_hidpi_dark_1280x720_150pct.png`: the same, plus x ticks `1 2` instead of `1 1 1 1 2 2 2`, and the mean-Q ticks become round (15/20/…/40, with the Q30 line).
- `sequencing_results_consensus_light_1280x720.png`, `sequencing_results_consensus_dark_1280x720.png`: the chart frame starts at y≈588 in the 600 px crop, and its y label (drawn at `rect.min.y + 4`) changes from "Value" to "Phred / %". The legend moves into that same top strip. Only the bottom ~12 px change.
- `sequencing_results_compact_*_600x400.png` must **not** change: there is no chart in the crop.

### Batch U2: results page order, numbers and small fixes (src/ui/sequencing_results_page.rs, src/ui/sequence_editor.rs)

1. **Order.**
   - Move the warnings block to directly after the header (before "Sequence and chromatogram").
   - Move the whole "Sequence and chromatogram" block to just after the paired-consensus section, before `let highlight = …`. It must stay before `highlight`, which reads the editor selection.
   - The result is: warnings → summary → consensus → paired consensuses → chromatogram → QC → files → export. The result comes before the evidence; no section is redesigned.
2. **Highlight.** `highlight` uses only `state.editors.get(state.selected_read).and_then(SequenceEditorState::selection)`. Drop the `consensus_selection.range().or_else`: consensus positions are not read cycles. The consensus chart keeps its own `consensus_highlight`.
3. **Paired text.** `sequence_text(ui, &paired.sequence, ui.available_width(), p.fg)` instead of `content_width`. This fixes the 1-2 letter orphan lines.
4. **Export row.**
   - Delete the duplicate "Export consensus (FASTA)" button; the card has it.
   - Make "Export report (Markdown)" and "Export metrics (CSV)" `action_button(…, ActionKind::Secondary, true).clicked()`, so the view has one primary (the card's open button).
   - If T2 is not done, the Markdown export keeps `&state.report`.
5. **Numbers.** Extract the grouping from `base_count` into `fn grouped(value: u64) -> String` (uses `tr!(",", ".")`), and add `fn percent(fraction: f64, decimals: usize) -> String` (`format!("{:.*}%", …)` with `.replace('.', tr!(".", ","))`).
   - Use them in the summary cards (reads, GC, Q30, fidelity) and in the files table (reads, bases, GC %, Q30 %).
   - CSV and Markdown keep ".", because they are data files.
   - Extend `base_count_follows_the_language`: `grouped(883_678)` is `"883,678"` in EN and `"883.678"` in ES; `percent(0.455, 1)` is `"45.5%"` in EN and `"45,5%"` in ES.
6. **sequence_editor.rs:98.** Change the legend.
   - EN: `"Traces: A=green, C=blue, G=black, T=red"` / ES: `"Trazas: A=verde, C=azul, G=negro, T=rojo"`.
   - When `ui.visuals().dark_mode`: EN `"Traces: A=green, C=blue, G=white, T=red"` / ES `"Trazas: A=verde, C=azul, G=blanco, T=rojo"`, because `TraceColors::dark().g` is grey 220.
7. **Tests.**
   - `warnings_come_before_the_chromatogram`: a report with one read with traces and one `ConsensusPartial` warning. The warning label's rect top is above the "Sequence and chromatogram" label's top (`harness.get_by_label_contains(…).rect()`).
   - Expected: +1.

No snapshot changes. Fixtures have no reads, no pairs and no warnings, so the order is the same; the numbers are English (`100`, `50.0%`); the Export row and files table are below every crop. If a results PNG changes, stop.

### Batch U3: sequencing dialog (src/ui/sequencing_dialog.rs)

1. **Names.** For each file name in the row (forward and reverse), compute `let budget = ((ui.available_width() - 150.0) / if pair.reverse.is_some() { 2.0 } else { 1.0 }).max(60.0);`. Draw inside `ui.scope(|ui| { ui.set_max_width(budget); ui.add(egui::Label::new(RichText::new(&name).size(13.0)).truncate()) })`, with `.on_hover_text(path.display().to_string())`. 150 px is the size, arrow and button allowance. Long names then end in "…" and the dialog keeps its width.
2. **Phred label.** `selected_text` uses the same label as the selected item: `match state.quality_encoding { Phred33 => "Phred+33 (Sanger/Illumina 1.8+)", Phred64 => "Phred+64 (Illumina 1.3–1.7)" }`. Put both strings in one local `fn encoding_label(e) -> &'static str` used by the three places.
3. **Unpair.** Replace `icon_button(ui, "⟳", tr!("Unpair", "Desemparejar"))` with `action_button(ui, tr!("Unpair", "Desemparejar"), ActionKind::Secondary, true)`. The accessible label stays the same, so the existing unpair tests still find it.
4. **Tests.**
   - `long_file_names_keep_the_dialog_width`: a dialog with two 90-character FASTQ names paired. After `run`, the dialog window's rect width is ≤ the width with `sample1.fastq`/`sample2.fastq`.
   - Expected: +1.

**Expected snapshot changes:**
- `sequencing_dialog_empty_light.png`, `sequencing_dialog_empty_dark.png`, `sequencing_dialog_with_files_light.png`, `sequencing_dialog_with_files_dark.png`: the combo reads "Phred+33 (Sanger/Illumina 1.8+)" instead of "Phred33".
- `sequencing_dialog_abi_only_*` must not change: it has no combo, and short names render the same in the scope.

### Not done (reported)

- **Kit choice is not persisted.** `keep_kit` resets to "remove" when a results tab is restored from a session. The stored report keeps the full consensus and `kit_trim`, so nothing is lost.
- **No kit trimming for Sanger pairs or single reads.** They have no ONT kit. Rapid and ligation adapters are handled by the existing strand trim. Custom barcodes and non-ONT kits (PacBio, Illumina adapters) are not detected.
- **Native barcoding.** Only the `CAGCACCT` inner flank is removed, and only right after a barcode. Partial outer adapter remnants longer than 16 bp before the first barcode stop the chain, so those ends stay untrimmed (safe direction).
- **Per-cycle QC charts still describe raw reads**, including the kit bases. That is correct for read QC.
- **Markdown keeps "." decimals** (data file). There are no ES decimals inside chart tick labels: after U1 they are integers except steps < 1.
- **Restriction sites drawn on Sanger reads.** BanII etc. come from the shared sequence view. They were left alone because the SequenceEditor is shared with documents.
- **"Dataset:" label, the summary-card size (110 px fixed), and the composition chart showing absolute counts** (long ONT tails look empty). Cosmetic; no change.
- **`0%` for 1 of 200 reads** (`{:.0}` rounding) in ConsensusSkipped. Cosmetic.
- **Progress `files_completed` does not count a skipped file**, so the bar can end one file short just before the results open.

**Expected final count:** 716 + 8 (T1) + 3 (T2) + 4 (T3) + 1 (U1) + 1 (U2) + 1 (U3) = **734 passed / 3 ignored**, or 733 if the T2 copy test is skipped.
