Optimization Plan for GenoTools

Context

The GenoTools codebase is a well-structured Rust GUI application for molecular biology sequence analysis (primers, alignments, assembly, sequencing). It uses egui/eframe 0.37 with a custom theming system and has extensive snapshot tests using egui_kittest. The user wants a fresh review for new optimizations and UI improvements, plus more snapshot tests.

Current State Summary

- Core modules: analysis/, formats/, model/, services/, session/, features/, ui/
- UI: 49 UI modules including tabs, dialogs, pages, components, layout, theme
- Testing: ~60 snapshot tests covering home, sequences, dialogs, results pages, keyboard accessibility
- Theming: Semantic palette (Dark/Light ~VS Code), spacing tokens, custom Visuals
- State: App-level (GenoTools), Document-level (Document), Dialog-level (separate state structs)

Recommended Optimizations

1. UI Performance — Sequence Viewer (High Impact)

File: src/ui/sequence_page.rs

Issues:
- Metrics struct recomputed every frame (font probing, layout calculations)
- primer_lane_counts, primer_results recalculated each frame
- SequenceBlock allocated per block in render loop
- Hit testing (hit, boundary) does math per interaction

Changes:
- Cache Metrics in SeqViewState or DocumentDerived, invalidate on zoom/font/sequence change
- Move primer search results to DocumentDerived (already computed in background job)
- Pre-allocate SequenceBlock array or reuse single struct
- Memoize base_x, range_right lookups with small array for visible blocks only

2. Dialog Consolidation — Primer Designer (Medium Impact)

File: src/ui/primer_designer.rs

Issue: Opens separate native viewport window (ctx.show_viewport_immediate) — inconsistent with other modals (alignment, assembly, sequencing use egui::Modal)

Changes:
- Convert to egui::Modal with same pattern as alignment_dialog.rs
- Remove WINDOW_WIDTH/HEIGHT constants, use responsive sizing
- Keep list/detail split but inside modal frame
- This reduces window management complexity and improves accessibility

3. Layout Helper Deduplication (Low Effort, Cleanup)

Files: src/ui/layout.rs, src/ui/home.rs, src/ui/alignment_dialog.rs, src/ui/primer_designer.rs

Issues:
- dialog_action_bar, action_bar, primary_action, action_button — overlapping APIs
- toolbar_button in home.rs duplicates icon+label button pattern
- CollapsingHeader usage inconsistent (some use .id_salt, some don't)

Changes:
- Standardize on dialog_action_bar for all dialogs
- Extract toolbar_button to layout.rs as icon_button_with_label
- Add collapsing_header helper with consistent id_salt pattern
- Update all call sites

4. Snapshot Test Expansion (High Value)

File: src/ui/app/ui_tests.rs

Missing coverage:
- Primer designer dialog (both empty and with results)
- Sequence page with primers/PCR panel open
- Assembly dialog with various fragment counts
- Feature editor with different feature types
- Alignment results page (pairwise)
- MSA results page at compact sizes
- Error/empty states for all dialogs
- HiDPI (1.5x, 2x) for all new snapshots
- Dark/Light theme matrix for all new snapshots

Pattern to follow: Existing snapshot_harness_with / snapshot_harness_zoomed helpers

5. Accessibility Improvements (Medium Value)

Files: Multiple UI modules

Issues:
- Some custom widgets lack widget_info() with proper Role
- Keyboard navigation: Tab order not explicitly managed in complex dialogs
- Focus management on modal open/close
- Screen reader labels for icon-only buttons (some use glyph only)

Changes:
- Audit all ui.allocate_exact_size + Sense::click widgets for widget_info()
- Add ui.memory_mut(|m| m.request_focus(id)) on modal open for first focusable
- Ensure icon_button always has accessible label (already mostly done)
- Add Role::Dialog to modal frames

6. Theme Consistency Audit (Low Effort)

Files: All UI modules using palette(ui)

Issues:
- Some hardcoded colors remain (e.g., Color32::WHITE, Color32::from_rgb(...))
- selection_bg uses ui.visuals().selection.bg_fill instead of palette(ui).selection
- hit_bg hardcoded in sequence_page.rs
- tick_color = p.danger — semantic mismatch (restriction sites ≠ danger)

Changes:
- Replace hardcoded colors with palette(ui).{semantic_name}
- Add restriction_site or annotation color to palette
- Use p.selection consistently for selections

7. Background Job UX (Medium Impact)

Files: src/ui/job.rs, src/ui/app/jobs.rs

Issues:
- Job progress shown as spinner card but no progress percentage for long ops
- No way to see job queue or history
- Autosave builds one document per frame — could show progress

Changes:
- Add progress field to BackgroundJob enum variants
- Show progress bar in job card for MsaJob, PairwiseJob
- Add "Jobs" panel to Home (collapsible) showing recent/active jobs

8. Sequence Page — Tab Switching Performance (Low Effort)

Files: src/ui/sequence_page.rs, src/ui/seqview.rs, src/ui/doc_tabs.rs

Issue: Switching between Map/Sequence/Primers/Digest tabs recomputes derived data

Changes:
- Ensure DocumentDerived caches restriction digest, primer sites, ORF results
- Only recompute when sequence/primers/features change (revision check)
- Tab switch should be instant — verify with profile

---

Verification Plan

1. Run existing tests: cargo test --lib ui_tests — all ~60 snapshots must pass
2. Add new snapshot tests: Run cargo test --lib ui_tests after adding tests — verify no regressions
3. Visual inspection: Run app (cargo run), manually verify:
   - Primer designer opens as modal (not separate window)
   - Sequence viewer smooth at 10kb+ sequences
   - Dialog keyboard navigation (Tab, Enter, Escape)
   - Theme switching (System → Dark → Light)
   - HiDPI scaling (set WINIT_UNIX_SCALE_FACTOR=1.5)
4. Performance: Open 50kb sequence, verify 60fps scrolling in Sequence tab
5. Accessibility: Run with accesskit inspector (or screen reader) — verify dialog labels, button roles
6. Build: cargo build --release — verify no new warnings, binary size reasonable

---

Priority Order

┌──────────┬─────────────────────────────────┬────────┬────────┐
│ Priority │              Task               │ Effort │  Risk  │
├──────────┼─────────────────────────────────┼────────┼────────┤
│ 1        │ Sequence viewer Metrics caching │ Medium │ Low    │
├──────────┼─────────────────────────────────┼────────┼────────┤
│ 2        │ Primer designer → Modal         │ Medium │ Low    │
├──────────┼─────────────────────────────────┼────────┼────────┤
│ 3        │ Snapshot test expansion         │ Low    │ None   │
├──────────┼─────────────────────────────────┼────────┼────────┤
│ 4        │ Layout helper deduplication     │ Low    │ Low    │
├──────────┼─────────────────────────────────┼────────┼────────┤
│ 5        │ Theme consistency audit         │ Low    │ Low    │
├──────────┼─────────────────────────────────┼────────┼────────┤
│ 6        │ Accessibility audit             │ Medium │ Low    │
├──────────┼─────────────────────────────────┼────────┼────────┤
│ 7        │ Background job progress UX      │ Medium │ Medium │
├──────────┼─────────────────────────────────┼────────┼────────┤
│ 8        │ Tab switching performance       │ Low    │ Low    │
└──────────┴─────────────────────────────────┴────────┴────────┘

---

Files to Modify (Representative)

┌─────────────────┬──────────────────────────────────────────────────────────────┐
│      Area       │                            Files                             │
├─────────────────┼──────────────────────────────────────────────────────────────┤
│ Sequence viewer │ src/ui/sequence_page.rs, src/ui/seqview.rs                   │
├─────────────────┼──────────────────────────────────────────────────────────────┤
│ Primer designer │ src/ui/primer_designer.rs                                    │
├─────────────────┼──────────────────────────────────────────────────────────────┤
│ Layout helpers  │ src/ui/layout.rs, src/ui/home.rs, src/ui/alignment_dialog.rs │
├─────────────────┼──────────────────────────────────────────────────────────────┤
│ Snapshots       │ src/ui/app/ui_tests.rs                                       │
├─────────────────┼──────────────────────────────────────────────────────────────┤
│ Theme           │ src/ui/theme.rs, all UI modules                              │
├─────────────────┼──────────────────────────────────────────────────────────────┤
│ Jobs            │ src/ui/job.rs, src/ui/app/jobs.rs, src/ui/home.rs            │
├─────────────────┼──────────────────────────────────────────────────────────────┤
│ Accessibility   │ All UI modules with custom widgets                           │
└─────────────────┴──────────────────────────────────────────────────────────────┘

---

Notes

- No new dependencies — all work within existing egui/eframe/egui_kittest
- No breaking changes — internal refactors only, public APIs unchanged
- Ponytail principle — smallest complete change per item, delete over add
- Snapshot tests are the safety net — every UI change adds/updates snapshots