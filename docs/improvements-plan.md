# Plan: defects (feature-gaps §6) and improvements (§5)

Source: `docs/feature-gaps.md`. Planned 2026-12-08 on `dev`. Read the batch you implement and nothing else.

## Rules for every batch

- Gate, in this order, all green: `cargo fmt --check`, `cargo clippy --all-targets -- -D warnings`, `cargo test`.
- Never update a snapshot without opening the `.new.png`, comparing it with the old one and confirming the change is the one this plan expects. An unexpected diff is a bug, not a snapshot to accept.
- No git commits, no git state changes. Another agent commits.
- Keep existing behaviour unless the batch says otherwise. No new dependencies. No options or settings that the batch does not list.
- Every user-visible string goes through `tr!`/`trf!`/`trn!` with es-ES. The strings below are final; use them verbatim.
- Expected test values in this plan were computed outside the code (scratch script). If your code disagrees, recheck your code first; tell the user if you believe the plan is wrong.
- When a batch passes the gate, tick it below and add one line: date, files touched, snapshots updated, anything left over.

## Progress

- [x] F: the six §6 defects
  - 2026-12-08: `analysis/gel.rs`, `ui/digest_ui.rs`, `ui/msa_results_page.rs`, `ui/search_bar.rs`; snapshots `msa_results_light_1280x720`, `msa_results_dark_1280x720`; left over: no F6 kittest, gel PNG save not clicked by hand.
- [x] G2: pI, ε280, average and monoisotopic mass
  - 2026-12-08: `analysis/codons.rs`, `ui/feature_menu.rs`, `ui/status_bar.rs`, `ui/app/ui_tests.rs`; new snapshots `feature_properties_protein_{light,dark}_600x400` (no existing snapshot changed); left over: status-bar protein text has no test.
- [x] G3: save the map as PNG
  - 2026-12-08: `ui/digest_ui.rs` (`save_png`, `gel_save_id` -> `png_save_id`), `ui/mapview.rs`, `ui/display_panel.rs`, `ui/app/{layout,tests}.rs`; snapshots updated (new strip button only): `alignment_dialog_compact_light_600x400`, `background_job_card_light_600x400`, `feature_menu_compact_light_600x400`, `map_panels_compact_light_600x400`, `sequence_es_light_900x600`, `sequence_map_dark`, `shell_es_light_900x600`; left over: NOT clicked by hand (needs a file dialog), so the plan's check that the strip tooltip is absent from the PNG is still pending.
- [x] G7: identity / p-distance matrix of the MSA
  - 2026-12-08: `analysis/msa.rs`, `ui/msa_results_page.rs`, `ui/app/ui_tests.rs`; snapshots `msa_results_{light,dark}_1280x720` (collapsed header line added), new `msa_identity_matrix_{light,dark}_1280x720` (expanded).
- [x] G9: %GC plot
  - 2026-12-08: `analysis/tm.rs`, `ui/map_panels.rs`, `ui/mapview.rs`, `ui/display_panel.rs`, `ui/seqview.rs`, `ui/app/ui_tests.rs`; new snapshots `gc_panel_{light,dark}_900x600` (panel open with a selection); no existing snapshot changed; left over: at 600x400 the open panel leaves the map very small (same as the PCR panel).
- [x] G8: primers in GenBank export and primer CSV
  - 2026-12-08: `export.rs`, `ui/app/documents.rs`, `ui/primers_page.rs`, `ui/app/{tests,ui_tests}.rs`; new snapshots `primers_tab_{light,dark}_900x600`; `export_warning_compact_light_600x400` did NOT change (it renders a literal "aviso", so the plan's expected diff was wrong; real warning text checked in a throwaway render); left over: GenBank export and CSV file dialogs not clicked by hand.
- [x] G1: primer dimers and hairpins
  - 2026-12-08: `analysis/{oligo,tm,mod}.rs`, `ui/primer_preview.rs`, `ui/primer_designer.rs`, `ui/app/ui_tests.rs`; snapshots `primer_designer_{light,dark}_800x600` (only the help text changed, still one line at 800x600, not two), new `primer_designer_pairs_{light,dark}_800x600` (pair selected, shows the ΔG label); left over: preview ΔG rows only checked in a throwaway render, no test.
- [x] G13: site-directed mutagenesis
  - 2026-12-08: new `ui/mutagenesis.rs`; `ui/{commands,home,feature_menu,seqview,primer_insert,mod}.rs`, `ui/app/{layout,ui_tests}.rs`; new snapshots `mutagenesis_{light,dark}_600x400`; no existing snapshot changed; deviations: no provenance variant (selection extracts record none), DragValue instead of Slider (flat theme hides the rail); left over: no Insert/Delete UI test, circular origin not wrapped in primers.
- [x] G4: align Sanger reads to a reference
  - analysis half done: 2026-12-08, new `analysis/sequencing/reference.rs` (+ `pub mod reference` with a scoped `#[allow(dead_code)]` in `analysis/sequencing/mod.rs`); 6 unit tests (substitution + 93.8 % identity, reverse, deletion, insertion, quality orientation, circular warning + CSV); the UI half must: add `JobRequest::ReadComparison` in `ui/job.rs` (check `fits_budget`, loop `align_read_cancellable` per read with progress), the button/modal, `Tab::ReadComparison` + `read_comparison_page.rs`, viewer, traces, snapshots, CSV save via `diffs_to_csv`, and remove the `allow(dead_code)`.
  - 2026-12-08: UI half: new `ui/read_comparison_page.rs` (modal + tab); `ui/{job,app,sequencing_results_page,alignment_results_page}.rs`, `ui/app/{jobs,layout,ui_tests}.rs`, `ui/mod.rs`, `analysis/sequencing/{mod,reference}.rs` (allow removed, `align_read` now `cfg(test)`); new snapshots `read_comparison_{light,dark}_1280x720`, `read_compare_dialog_{light,dark}_600x400`; no existing snapshot changed (their reads have no traces, so no button); left over: CSV save dialog and the real-file flow not clicked by hand.

---

## Batch F: §6 defects

All six were confirmed by reading the code. None is dropped. Do them as one batch; they are small.

### F1. Combined gel lane label is always "All"

- Where: `analysis/gel.rs`, `build_lanes`: `make_lane("All".to_owned(), …)`.
- Fix: `tr!("All", "Todos").to_owned()` (the code treats "enzima" as masculine: "Ningún enzima").
- Test (gel.rs tests): build a 100 bp linear `Sequence`, two fake `Site`s for enzyme indices 0 and 1, `build_lanes(&seq, &[0, 1], &sites)`; last lane label is `"All"`; after `crate::i18n::set_lang(Lang::Es)` it is `"Todos"`. Restore `Lang::En` at the end (lang is thread-local in tests, but keep it tidy).

### F2. Uncut circular plasmid drawn as a linear band of n bp

- Confirmed: `digest::fragments(n, true, &[])` returns the whole molecule; `make_lane` keeps it; `gel()` paints every lane with `y_of(size)`. The same happens for a digest lane whose enzyme does not cut a circular molecule (0 cuts, reachable with "Include non-cutting enzymes").
- Decision: do not draw a band for an intact circle. Supercoiled, nicked and linear forms of the same plasmid run at different, conditions-dependent positions (dye, voltage, agarose); there is no well-founded mobility model to put in the app. Being honest beats being pretty.
- Change:
  - `analysis/gel.rs`: add `pub intact_circle: bool` to `Lane`. `make_lane` sets it to `circular && cuts.is_empty()` (after dedup/retain). `product_lane` sets `false`.
  - `ui/digest_ui.rs`, `gel()`: in the per-lane loop, if `lane.intact_circle`, skip the bands (and the hover hit test for that lane; easiest: make `samples[index]` empty for it, i.e. `lanes.iter().map(|l| if l.intact_circle { Vec::new() } else { bands_of(l, n) })`). Draw instead, centred in the lane at the vertical middle of the gel, the text `tr!("circular", "circular")` in `small` font, colour `GEL_LABEL`.
  - Fragment table (`digest_page`): the note under the lane header becomes, when `lane.intact_circle`, `tr!("uncut circle: not drawn", "círculo intacto: no se dibuja")` for both `Uncut` and `Digest` kinds. The fragment row (n bp, clickable, selects the whole molecule) stays.
  - Hover on the lane label is not needed. No tooltip, no settings.
- Edge: linear sequence with "Uncut" still draws its single n bp band (correct for linear DNA). A circular molecule with 1 cut still gives one n bp linear band (correct: linearised).
- Tests:
  - gel.rs: `make_lane("x", 3000, true, vec![]).intact_circle == true`; `make_lane("x", 3000, true, vec![10]).intact_circle == false`; `make_lane("x", 3000, false, vec![]).intact_circle == false`.
  - digest_ui.rs: reuse `render`/`visible_text` with a circular `AAAACCCCGGGG…` document, `view.show_uncut = true`, no enzymes but one PCR lane (same as `pcr_only_document`, set topology Circular); assert visible text contains `"circular"` and `"uncut circle: not drawn"`.
- Snapshots: none expected (`show_uncut` defaults to false; no snapshot shows a gel). If one changes, inspect it.

### F3. "Save PNG…" of the gel writes a cropped image and reports success

- Confirmed: `digest_page` stores `gel_rect.intersect(ui.clip_rect())`, so a partly scrolled gel is saved cropped with "Gel saved to …".
- Decision: refuse partial captures instead of saving a cropped figure. Do not try to scroll programmatically.
- Change (`ui/digest_ui.rs`):
  - Store the unclipped rect, but only when it is wholly visible: `let visible = ui.clip_rect().contains_rect(gel_rect).then_some(gel_rect);` and `insert_temp(Id::NULL.with("gel_rect"), visible)` (type `Option<Rect>`).
  - In the button handler read `Option<Option<Rect>>`: if the inner value is `None` (gel partly hidden), do not open the file dialog; write `Some(gel_save_message::<std::io::Error>(Path::new(""), None))` into `gel_save_id()` directly. Otherwise as today.
  - In the screenshot callback also refuse when `!screen.contains_rect(rect)` (window smaller than the gel): `written = None`.
  - New text for the `None` branch of `gel_save_message`: `"The whole gel must be visible to save it. Scroll or enlarge the window and try again."` / `"El gel tiene que verse entero para guardarlo. Desplázate o amplía la ventana y vuelve a intentarlo."`
- Tests: update `gel_save_messages_follow_the_language` to the new `None` text (EN). Add the ES string assertion for `None`.
- Snapshots: none.
- Limit (write as `// shortcut:` comment next to the check): a gel wider than the window cannot be saved; upgrade to off-screen rendering if users hit it.

### F4. PHYLIP names collide after truncation to 10 characters

- Where: `ui/msa_results_page.rs`, `export_data`, `MsaExport::Phylip` arm.
- Fix: keep a `HashSet<String>` of used names. Name = first 10 chars (or `"sequence"` if empty). While taken, try `k = 2, 3, …`: candidate = first `10 - k.to_string().len()` chars of the original (or of `"sequence"`) followed by `k`. Insert and use. Pad with `{name:<10}` as today.
- Test (`msa_results_page` tests): MSA from inputs named `"sample_long_A"`, `"sample_long_B"`, `"sample_long_C"` (all `"ACGT"`). PHYLIP rows start, in input order, with `"sample_lon "`, `"sample_lo2 "`, `"sample_lo3 "`. Note `progressive` may reorder rows; assert on the set of the three 10-char prefixes, plus that they are pairwise distinct.
- Snapshots: none.

### F5. Newick export is the UPGMA guide tree but the file and button do not say so

- Fix (`ui/msa_results_page.rs`):
  - Button: `tr!("Export guide tree (Newick)…", "Exportar árbol guía (Newick)…")`.
  - `export_alignment`: for `MsaExport::Newick` use dialog title `tr!("Export UPGMA guide tree", "Exportar árbol guía UPGMA")` and file stem `guide_tree_upgma` (pass it as `stem`; fallback stem unchanged). Other formats unchanged.
- Judgement call: no `[comment]` inside the Newick file. Bracket comments are legal Newick but some readers choke on them; the file name and dialog carry the caveat instead.
- Test: none beyond existing (labels are constants). Optional: `newick_export_ends_with_semicolon` stays.
- Snapshots: `msa_results_light_1280x720.png`, `msa_results_dark_1280x720.png` change (wider last button). Only that button text should differ.

### F6. Protein search is exact text on one strand; the UI does not say so

- Fix (`ui/search_bar.rs`): hint text depends on mode and kind. When `document.search.mode == Mode::Sequence && document.derived.display_sequence.kind == SeqKind::Protein`, hint = `tr!("Exact residues…", "Residuos exactos…")`; otherwise unchanged `"Search…"`.
- Do not change the DNA hint (keeps `search_compact_light_600x400.png` stable).
- Test: none needed (a constant). If cheap, a kittest that opens search on a protein document and finds the hint by label.
- Snapshots: none expected.

---
## Batch G2: pI, ε280, average and monoisotopic mass

- UI:
  - Feature properties grid (`ui/feature_menu.rs`, the `if let Some(protein) = translation_of(&feature)` block): keep "Amino acids" and "Mass", then add rows:
    - `tr!("Monoisotopic mass", "Masa monoisotópica")`: `"{:.2} Da"`
    - `"pI"`: `"{:.2}"`
    - `tr!("ε280 (cystines)", "ε280 (cistinas)")`: `"{} M⁻¹ cm⁻¹"`; then `tr!("ε280 (reduced)", "ε280 (reducida)")` same format.
    - `tr!("A280 of 1 g/L", "A280 de 1 g/L")`: `"{:.3}"` (cystines value / average mass in Da). Show `"—"` when ε is 0.
    - Hover text on the pI row: `tr!("EMBOSS pKa set. Estimate; ignores neighbours and modifications.", "pKa de EMBOSS. Estimación; no considera vecinos ni modificaciones.")`
  - Status bar (`ui/status_bar.rs`, `selection_text`): for `SeqKind::Protein` append `" · {:.1} kDa · pI {:.2}"` of the selection. Nothing else changes there.
- Code: `analysis/codons.rs` next to `protein_kda` (same character handling: uppercase input; anything outside the 20 residues, including `*`, X, B, Z, U, O, is ignored):
  - `pub fn protein_mono_da(p: &str) -> f64`: sum of monoisotopic residue masses + water 18.01056. Masses (Unimod / NIST monoisotopic residue masses): G 57.02146, A 71.03711, S 87.03203, P 97.05276, V 99.06841, T 101.04768, C 103.00919, L/I 113.08406, N 114.04293, D 115.02694, Q 128.05858, K 128.09496, E 129.04259, M 131.04049, H 137.05891, F 147.06841, R 156.10111, Y 163.06333, W 186.07931.
  - `pub fn isoelectric_point(p: &str) -> Option<f64>`: `None` when no standard residue. Net charge(pH) = N-term/(1+10^(pH−7.5)) − C-term/(1+10^(3.6−pH)) + Σ K,R,H positive terms − Σ D,E,C,Y negative terms. pKa (EMBOSS `Epk.dat`, "Original EMBOSS values", https://raw.githubusercontent.com/kimrutherford/EMBOSS/master/emboss/data/Epk.dat): N-term 7.5, C-term 3.6, C 8.5, D 3.9, E 4.1, H 6.5, K 10.8, R 12.5, Y 10.1. Bisection on [0, 14], 60 iterations, return midpoint.
  - `pub fn extinction_280(p: &str) -> (u32, u32)`: (reduced, cystines). Pace et al. 1995, Protein Sci 4:2411 (as used by ExPASy ProtParam): W 5500, Y 1490, cystine 125 per pair: reduced = 5500·W + 1490·Y; cystines = reduced + 125·(C / 2) (integer division).
- Edge cases: empty translation (no rows beyond the existing ones; pI `None` shows "—"); trailing `*` ignored; lowercase accepted.
- Tests (`analysis/codons.rs`), tolerance 1e-3 for masses, 1e-2 for pI:
  - `protein_mono_da("ACDEFGHIKLMNPQRSTVWY") = 2394.12488`; `protein_mono_da("G") = 75.03202`; `protein_mono_da("") = 18.01056`.
  - pI: `"G"` → 5.55; `"ACDEFGHIKLMNPQRSTVWY"` → 6.97 (6.9681); `"KKKK"` → 11.28 (11.2772); `"DDDD"` → 3.23 (3.2280); `"MASWYCCK"` → 7.80 (7.7959); `""` → None; `"G*"` equals `"G"`.
  - ε: `"MASWYCCK"` → (6990, 7115); `"ACDEFGHIKLMNPQRSTVWY"` → (6990, 6990); `"G"` → (0, 0).
  - Average mass is already tested; A280 for `"MASWYCCK"`: 7115 / 991.206 = 7.178.
- Snapshots: `feature_editor_*`/`feature_menu_compact_light_600x400.png` only if they show a CDS with a translation; inspect. Status bar snapshots unaffected (no protein selection in them).
- Judgement call: EMBOSS pKa rather than Bjellqvist (ExPASy). Bjellqvist depends on terminal residue identity; EMBOSS is a flat, published, open table. pI values will differ from ExPASy by up to ~0.3.

---

## Batch G3: save the map as PNG

- UI: a new button at the end of the side strip on the Map tab (`ui/display_panel.rs`, `side_strip`, after "Reset zoom"), icon `icons::save()`, label/tooltip `tr!("Save map as PNG…", "Guardar mapa como PNG…")`. Disabled (same `blocked` pattern) when the sequence is empty.
- Reuse the gel mechanism; do not write a second screenshot path:
  - In `ui/digest_ui.rs`, extract the body of the gel "Save PNG…" handler (file dialog, extension fix, `ScreenshotCallback`, region crop, `image::save_buffer`, message into `gel_save_id()`) into `pub(crate) fn save_png(ctx: &egui::Context, rect: Rect, default_name: &str, message: fn(&Path, Option<Result<(), image::ImageError>>) -> Result<String, String>)`. The gel handler calls it with `"gel.png"` and `gel_save_message`. Keep F3's full-visibility checks inside it (`screen.contains_rect(rect)`).
  - Rename `gel_save_id` to `png_save_id` (callers: `ui/app/layout.rs`, `ui/app/tests.rs`). One result slot is enough: only one save runs at a time.
  - `mapview::show_circular` and `show_linear`: after `allocate_exact_size`, store `rect` in temp data `Id::NULL.with("map_rect")`. The map fills the central area, so it is always fully visible.
  - Strip button: read `map_rect`, call `save_png(ctx, rect, &format!("{}.png", sanitized doc name or "map"), map_save_message)`.
  - `map_save_message` in `mapview.rs`: `"Map saved to {}"` / `"Mapa guardado en {}"`; error `"Could not save the map: {error}"` / `"No se pudo guardar el mapa: {error}"`; `None`: `"The whole map must be visible to save it. Enlarge the window and try again."` / `"El mapa tiene que verse entero para guardarlo. Amplía la ventana y vuelve a intentarlo."`
- What is captured: exactly what is on screen (theme colours, selection, current zoom), at screen resolution. No SVG, no size option.
- Manual check required (write the result in the progress line): click the button and confirm the strip tooltip is not in the PNG. If it is, defer the capture one frame: store the path in a `map_png: Option<PathBuf>` field of `SeqViewState` and send the screenshot from `mapview` on the next frame.
- Tests: `map_save_message` EN and ES (same shape as `gel_save_messages_follow_the_language`); rename the existing `gel_save_result_is_consumed_into_the_notice` id use.
- Snapshots: every snapshot showing the Map side strip gains one button: `sequence_map_dark.png`, `sequence_map_compact_dark_600x400.png`, `map_panels_compact_light_600x400.png`, probably `features_*` and `sequence_*` if they show the strip on Map. Only the new icon may differ.
- Judgement calls: side-strip icon instead of a File-menu command (a menu would be captured in the screenshot of the same frame); reuse of the floppy `save` icon instead of a new SVG.

---

## Batch G7: identity / p-distance matrix of the MSA

- Data: computed from the final MSA rows, not from the guide-tree pairwise alignments, so the numbers match what the user sees. Pairwise deletion (MEGA's "pairwise deletion" option): a column counts for a pair only if neither row has `-` there. p = differences / compared columns; identity % = 100·(1 − p). Case-insensitive. `None` when a pair shares no compared column.
- Code: `analysis/msa.rs`: `pub fn identity_matrix(rows: &[MsaRow]) -> Vec<Vec<Option<f32>>>` (symmetric, diagonal `Some(100.0)`). No change to `MsaResult`.
- UI (`ui/msa_results_page.rs`): new `show_identity_matrix(ui, result)` called right after `show_guide_tree`, a `collapsing_header` titled `tr!("Identity matrix (%)", "Matriz de identidad (%)")`, id `"msa_identity_open"`, closed by default. Inside: `ScrollArea::both().max_height(220.0)`, an `egui::Grid` striped: header row `""` then `1..=n`; each row `"{i} {name}"` (name truncated with the existing `truncate_with_ellipsis` or 18 chars) then values `"{:.1}"`, `"—"` for `None`. Monospace 11.0. Under the grid a weak line: `tr!("Pairwise deletion: columns with a gap in either sequence are skipped. p-distance = 1 − identity.", "Eliminación por pares: se omiten las columnas con hueco en cualquiera de las dos. Distancia p = 1 − identidad.")`
- Edge: 2 rows works; long names truncated; large n scrolls.
- Tests (`analysis/msa.rs`): rows `ACGT-A`, `ACGTTA`, `AC-TTT` → m[0][1] = 100.0, m[0][2] = 75.0, m[1][2] = 80.0, symmetric, diagonal 100.0. Rows `--AA`, `CC--` → m[0][1] = None.
- Snapshots: `msa_results_light_1280x720.png`, `msa_results_dark_1280x720.png` gain one collapsed header line (plus the F5 button change if done together).

---

## Batch G9: %GC plot

- UI: on the Map tab, a bottom panel like the PCR panel. Toggle: checkbox in `display_panel::panel_toggles`, `tr!("GC plot", "Gráfico de GC")`, hover `tr!("Show or hide the GC content plot at the bottom", "Mostrar u ocultar el gráfico de contenido en GC en la parte inferior")`; only for DNA/RNA (pass `nucleotide` into `panel_toggles` or skip the checkbox in the protein branch).
- State: `gc_panel_open: bool` in `SeqViewState` (`ui/seqview.rs`), default false, not saved in `.grsx` (judgement call: fewer moving parts; the gel/PCR toggles are saved, this one is not).
- Code:
  - `analysis/tm.rs` (already owns GC): `pub fn gc_profile(residues: &str, window: usize, step: usize) -> Vec<f32>`: for `start in (0..).step_by(step)` while `start + window <= len`, value = 100 × count of G/C/S (case-insensitive) / window. Empty when `window == 0 || window > len`.
  - Window and step (in `ui/map_panels.rs`): `window = (n / 100).clamp(20, 1000).min(n)`, `step = (n / 500).max(1)`. Sequences shorter than 20 bp: window = n, one point.
  - `ui/map_panels.rs`: `pub(crate) fn show_gc_panel(ui, seq, view)` with `egui::Panel::bottom("gc_panel").resizable(false).show_collapsible(ui, &mut view.gc_panel_open, …)`. Header label bold `tr!("GC content", "Contenido en GC")` and weak `trf!("window {} bp", "ventana {} pb", window)`. Body: `charts::line_chart(ui, &[("GC %", &values, p.accent)], tr!("Window", "Ventana"), "GC %", Some((0.0, 100.0)), &[(whole_gc, p.fg_muted, tr!("mean", "media"))], 110.0, highlight)`. `highlight` = the selection mapped to window indices: `ChartHighlight::new(lo / step, hi / step)`. Use the palette colours the sequencing page uses for its GC chart.
  - `mapview::show`: call `show_gc_panel` next to `show_pcr_panel` when `view.gc_panel_open && seq.kind != Protein`.
  - Compute on demand each frame only if n ≤ 2 Mb; it is O(n). If profiling shows a cost, cache in `DocumentDerived` keyed by fingerprint (only then).
- Edge cases: circular sequences: windows do not wrap (`// shortcut: the last window stops at the end, no wrap across the origin; wrap if users ask`). N and other IUPAC codes count as non-GC except S.
- Tests (`analysis/tm.rs`): `gc_profile("GGGGAAAA", 4, 4) == [100.0, 0.0]`; `gc_profile("GCAT", 2, 1) == [100.0, 50.0, 0.0]`; `gc_profile("ACGT", 5, 1)` empty; `gc_profile("ssaa", 2, 2) == [100.0, 0.0]`.
- Snapshots: none (panel closed by default). Optionally add one kittest snapshot `gc_panel_light_900x600.png` with the panel open on a fixture plasmid.

---

## Batch G8: primers in GenBank export and primer CSV

- GenBank: primers become `primer_bind` features at their exact binding sites (binding region only, tail excluded), one feature per site, both directions.
  - `export.rs`: `pub fn with_primer_features(sequence: &Sequence, primers: &[Primer]) -> Sequence` (clone + push features). Sites from `anneal::find_matches(sequence, primer.binding_region(), &MatchOptions { max_mismatches: 0, three_prime_window: 0, max_three_prime_mismatches: None })` (make `find_exact` non-test or call `find_matches` the same way). Feature: `kind "primer_bind"`, `name = primer.name`, `strand = site.direction` (Forward/Reverse), ranges `site.start..site.start+len`, or `[start..n, 0..rest]` when `site.wraps_origin(n)`. Qualifier `("note", format!("sequence: {}", primer.sequence))` (full 5′→3′, tail in lowercase is not needed; the note carries tail + binding as stored).
  - `ui/app/documents.rs::perform_export`: for GenBank extensions call `export::write_path(&export::with_primer_features(&doc.data.sequence, &doc.data.primers), &path)`; FASTA unchanged.
  - `export_warning`: for GenBank the lost list replaces "primers, their colors and 5′ tails" with `tr!("primer colors, and primers without an exact site", "los colores de los primers y los primers sin sitio exacto")`. FASTA keeps the current text. Success notice text unchanged except GenBank: `"Sequence exported to {}. Primers are written as primer_bind features; PCR conditions and the working state are not saved."` / `"Secuencia exportada a {}. Los primers se escriben como features primer_bind; no se guardan las condiciones de PCR ni el estado de trabajo."`
- CSV: button `tr!("Export primers (CSV)…", "Exportar primers (CSV)…")` in `primers_page::show`, in the `horizontal_wrapped` row after "Design primer pair…", disabled when `data.primers` is empty. Uses `alignment_results_page::export_text` (title `tr!("Export primers", "Exportar primers")`, stem = sequence name, fallback `"primers"`, extension `"csv"`, filter `"CSV"`). Status/error: add `status`/`error` `Option<String>` to `PrimersState` and show them under the row like the MSA page does.
  - Content: header `name,sequence,length,binding_tm_c,binding_gc_percent`; one row per primer: name, full sequence 5′→3′ uppercase, total length, Tm of the binding region with `data.reaction` (`"{:.1}"`, empty when `tm` is None), GC % of the binding region (`"{:.1}"`). Quote a field with `"` and double inner quotes when it contains `,`, `"` or a newline. Header stays English (machine-readable, judgement call).
  - Put the CSV builder as `pub(crate) fn primers_csv(primers: &[Primer], reaction: &TmParams) -> String` in `primers_page.rs`.
- Reimport: GenBank import keeps `primer_bind` as features with their strand (location `complement(...)`). Converting them back into primers is out of scope (judgement call; the `.dna` importer already does it for SnapGene files).
- Tests:
  - `export.rs`: linear `AAAACCCCGGGGTTTT` + primer `{name: "P1", sequence: "ccCCGG", tail_len: 2}` (binding `CCGG`): GenBank text contains `primer_bind`; binding `CCGG` occurs at 0-based 6..10 → location `7..10`, `/label="P1"`, `/note="sequence: ccCCGG"`. `CCGG` is its own reverse complement, so a second feature `complement(7..10)` also appears; assert both. A primer with no site adds nothing.
  - Circular `GGAAAAAAAACC` (n = 12) + primer `CCGG` binding across the origin → location `join(11..12,1..2)`.
  - `primers_csv`: primer `"F,1"`/`"ACGTACGTACGTACGTACGT"` → row starts `"\"F,1\",ACGTACGTACGTACGTACGT,20,"` and ends `",50.0"`.
  - `export_warning` GenBank text no longer contains "5′ tails".
- Snapshots: `export_warning_compact_light_600x400.png` (new warning text); primers page snapshots if any (`pcr_*` no). Inspect.

---
## Batch G1: primer dimers and hairpins

Presented as a warning, never as a verdict. Sizeable but self-contained.

- Code: new `src/analysis/oligo.rs` (add `pub mod oligo;` to `analysis/mod.rs`). Reuses the SantaLucia 1998 nearest-neighbour table already in `analysis/tm.rs`: make `nn` and the terminal correction reachable (`pub(crate) fn nn`, `pub(crate) fn terminal(base: u8) -> (f64, f64)` returning `(0.1, -2.8)` for G/C and `(2.3, 4.1)` for A/T). Do not duplicate the numbers.
  - ΔG°37 of a stack: `ΔG = ΔH − 310.15·ΔS/1000` kcal/mol, with ΔH kcal/mol and ΔS cal/(mol·K) exactly as in `tm.rs`. No salt correction (`// shortcut: ΔG at 1 M NaCl, no salt correction; revisit if users compare with IDT`).
  - Hairpin loop ΔG°37 by loop size, SantaLucia & Hicks 2004 as distributed by Primer3 (`primer3_config/loops.dh` is 0 for every hairpin size, `loops.ds` gives ΔS; ΔG = −310.15·ΔS/1000): 3 → 3.50, 4 → 3.50, 5 → 3.30, 6 → 4.00, 7 → 4.20, 8 → 4.30, 9 → 4.50, 10 → 4.60. Above 10: `4.60 + 2.44·R·310.15·ln(n/10)` with R = 1.987e-3 (Jacobson–Stockmayer extrapolation, the same form Primer3 uses).
  - `pub struct Structure { pub dg: f64, pub three_prime: bool }`
  - `pub fn self_dimer(primer: &str) -> Option<Structure>`: align the oligo against its own reverse complement at every offset. For each maximal run of ≥ 2 consecutive complementary pairs, ΔG = Σ stacks of the run + terminal correction at both run ends. Keep the minimum ΔG; `three_prime` is true when the best structure includes the last base of either strand.
  - `pub fn cross_dimer(a: &str, b: &str) -> Option<Structure>`: same, `b` against `a`.
  - `pub fn hairpin(primer: &str) -> Option<Structure>`: for every pair of positions `(i, j)` with `j − i − 1 ≥ 3` (minimum loop 3) and complementary bases, extend the stem outwards while complementary; ΔG = Σ stem stacks + loop term for size `j − i − 1`. Keep the minimum; `three_prime` true when the stem reaches the 3′ base.
  - Non-ACGT input (after uppercasing and U→T) returns `None`. Oligos shorter than 4 nt return `None`.
- Thresholds (`pub fn severity(s: &Structure) -> Severity` with `Severity::{Ok, Watch, Bad}`): `Bad` when ΔG ≤ −6.0 kcal/mol, or ΔG ≤ −3.0 with `three_prime`; `Watch` when ΔG ≤ −3.0; else `Ok`. These are the commonly quoted IDT/Premier working rules (−6 kcal/mol internal, −3 kcal/mol at the 3′ end); they are conventions, not measurements, and the UI must say "estimate".
- UI:
  - `ui/primer_preview.rs::metrics`: three more grid rows, each `"{:.1} kcal/mol"` coloured `p.warning` for `Watch` and `p.danger` for `Bad`, plain otherwise, `"—"` for `None`: `tr!("Hairpin ΔG", "ΔG horquilla")`, `tr!("Self-dimer ΔG", "ΔG autodímero")`, and when `three_prime` append `tr!(" · 3′ end", " · zona 3′")` to the value. Hover on all three: `tr!("Estimate at 1 M salt, 37 °C. Nearest-neighbour stacks only; no salt or loop-geometry correction.", "Estimación a 1 M de sal y 37 °C. Solo apilamientos de vecino más próximo; sin corrección de sal ni de geometría del bucle.")`
  - `ui/primer_designer.rs::selected_pair_info`: after the ΔTm label add `format!("ΔG {:.1}", worst)` where `worst` is the minimum of hairpin/self-dimer of each primer and the cross-dimer of the pair, coloured by severity, hover `tr!("Worst hairpin, self-dimer or cross-dimer of the pair.", "Peor horquilla, autodímero o dímero cruzado de la pareja.")`. Replace the help text `"Does not check hairpins, dimers or pair specificity."` with `tr!("Does not check pair specificity. Hairpins and dimers are reported but do not change the ranking.", "No evalúa la especificidad de la pareja. Las horquillas y los dímeros se informan pero no cambian la ordenación.")`
  - Do not change `primer_design::score` or the candidate ordering. Structures are shown, not optimised against.
- Tests (`analysis/oligo.rs`), tolerance 0.05 kcal/mol — values computed independently with the `tm.rs` table and the loop table above:
  - `self_dimer("GAATTC")` → ΔG −3.59, `three_prime` true.
  - `self_dimer("ACGTACGT")` → −8.68, 3′ true.
  - `self_dimer("AAAAAAAAAA")` → `None` (A never pairs with A); `cross_dimer("AAAAAAAAAA", "TTTTTTTTTT")` → −7.08, 3′ true.
  - `cross_dimer("AAAAACCCCC", "AAAAAGGGGG")` → −5.38, 3′ true.
  - `self_dimer("ATGGTGAGCAAGGGCGAGGA")` → −0.30, 3′ false.
  - `hairpin("GCGCAAAAGCGC")` → −3.13, 3′ true; `hairpin("GGGGAAAACCCC")` → −1.98; `hairpin("CCCCTTTTTTGGGG")` → −1.48; `hairpin("ACGTACGTAC")` → +2.05 (positive: unstable, still reported); `hairpin("AAAAAAAAAA")` → `None`.
  - `severity`: ΔG −6.5 internal → `Bad`; −3.5 with `three_prime` → `Bad`; −3.5 internal → `Watch`; −1.0 → `Ok`.
  - Sanity: `self_dimer` of a non-ACGT oligo is `None`; results are unchanged by lowercase input.
- Snapshots: `primer_designer_light_800x600.png`, `primer_designer_dark_800x600.png` (new ΔG label and new help text; the help text is two lines instead of one, so the layout shifts).
- Risk/judgement calls: no multi-branch loops, no bulges, no dangling ends, no coaxial stacking, no salt correction, so values differ from IDT OligoAnalyzer by roughly 0.5–1.5 kcal/mol. The UI must therefore keep the "estimate" wording. If the user wants IDT-identical numbers this batch is not enough and the honest answer is to say so rather than tune constants.

---

## Batch G13: site-directed mutagenesis

Important correction to §3: the plan line "`pcr.rs:495-505` puts the primer bases into the product" is **wrong**. `build_product` builds the product from `span_sequence(&template.residues, …)` plus the two 5′ tails, so a mismatched primer base does **not** appear in the product. Do not build this batch on top of the PCR engine's substitution behaviour; there is none.

Minimal honest design: the mutated sequence is produced by editing the template directly (that is what the user actually gets after the reaction), and the primers are designed around the edit. No PCR simulation step.

- Entry point: `ui/feature_menu.rs` already owns the selection context menu; add there `tr!("Mutagenesis…", "Mutagénesis…")`, enabled when the selection is 1..=30 bases of a DNA document, which sets `view.mutagenesis = Some(MutagenesisState::new(range, &sequence))`. Also a command `OpenMutagenesis` in `ui/commands.rs` under `ACTIONS_MENU` with `tr!("Site-directed mutagenesis…", "Mutagénesis dirigida…")`, enabled when `st.has_selection`, action `HomeAction::OpenMutagenesis`.
- New file `src/ui/mutagenesis.rs`, a modal built with `WindowFrame::show_modal` like `alignment_dialog`, title `tr!("Site-directed mutagenesis", "Mutagénesis dirigida")`:
  - Row 1 (read-only): `trf!("Target {}–{} ({} bp)", "Objetivo {}–{} ({} pb)", …)` and the original bases monospace.
  - Row 2, mode selector: `tr!("Replace bases", "Sustituir bases")` / `tr!("Replace codon", "Sustituir codón")` / `tr!("Delete", "Eliminar")` / `tr!("Insert after", "Insertar después")`.
  - "Replace bases"/"Insert after": a monospace `TextEdit` for the new bases, hint `tr!("A, C, G and T", "A, C, G y T")`; reject anything else with `tr!("Only A, C, G and T.", "Solo A, C, G y T.")` in the action bar's disabled reason.
  - "Replace codon": enabled only when the selection is exactly 3 bases; a `ComboBox` of the 20 amino acids plus stop, labelled by one-letter + three-letter name; the replacement codon is the **first** codon of that amino acid in `genetic_code::CODES[view.code_idx]`. There is no codon-usage table in the repo (`orf_score::Composition` holds only single-base frequencies) and this batch must not invent one. Weak line under the combo: `tr!("First codon of the selected genetic code; no codon-usage optimisation.", "Primer codón del código genético elegido; sin optimización de uso de codones.")`
  - Primer preview block: the mutagenic forward primer = `flank` bases of template, the new bases, `flank` bases of template, with `flank` from a slider 10–25, default 15 (QuikChange practice: 10–15 bases of correct sequence each side). Reverse primer = reverse complement of the same window. Show for each: length, Tm via `tm::thermo` of the whole mutagenic primer, GC %, and — if G1 is already in — hairpin/self-dimer ΔG. Weak warning when Tm < 68 °C: `tr!("QuikChange-style protocols want Tm ≥ 78 °C for the mutagenic pair; this estimate is for the perfect duplex on the mutated template.", "Los protocolos tipo QuikChange piden Tm ≥ 78 °C para la pareja mutagénica; esta estimación corresponde al dúplex perfecto sobre la plantilla mutada.")`
  - Action bar: primary `tr!("Create mutated document", "Crear documento mutado")`, secondary `tr!("Add primers only", "Añadir solo los primers")` and `tr!("Cancel", "Cancelar")`.
- Result:
  - "Create mutated document" returns a request the app turns into a new document (same path as `new_document` in `ui/seqview.rs`/`app/layout.rs`): the template sequence with the edit applied, name `trf!("{} ({})", "{} ({})", original_name, change_label)` where `change_label` is e.g. `"c.123A>G"`-style short text built from the position and bases (`trf!("{}{}>{}", …)`), topology and features preserved. Build it by cloning the document's `Sequence` and calling `History::apply(&mut clone, start, end, new_bases)` on a fresh `History` (`model/edit.rs`; `replace_raw` inside it already remaps features). Do not write a second remapper. Then add qualifier `("note", "mutagenesis: <change_label>")` to every feature whose span contains the edit. Provenance: record the parent document as the existing provenance code does for extracted documents.
  - "Add primers only" pushes the two primers into `data.primers` with names from `PrimersState::next_name` and suffixes `"_mutF"` / `"_mutR"`.
  - Both paths set `derived.pending_message = Some(Ok(...))`: `trf!("Mutated document created: {}", "Documento mutado creado: {}", name)` / `tr!("Mutagenesis primers added.", "Primers de mutagénesis añadidos.")`
- Verification against the template (the §3 risk): before returning, assert in code that the new sequence differs from the template only inside the edited window — `debug_assert` plus a unit test, not a runtime dialog.
- Tests (`ui/mutagenesis.rs`):
  - Replace 1 base: template `AAAACCCCGGGGTTTT`, selection 4..5 (0-based), new base `T` → result `AAAATCCCGGGGTTTT`, change label `"5C>T"`.
  - Delete 4 bases 4..8 → `AAAAGGGGTTTT`, len 12.
  - Insert after base 4: `"GG"` → `AAAAGGCCCCGGGGTTTT`, len 18.
  - Mutagenic primer with flank 4 for the 1-base replacement: forward `AAAATCCC` (4 + 1 + ... adjust: flank bases before the window, the new bases, flank bases after) — compute the exact expected string in the test from the same inputs by hand and assert it; reverse is its reverse complement.
  - A feature covering 2..10 keeps length 8 after a substitution and shrinks to 4 after the 4-base deletion.
  - Codon mode rejects a selection that is not 3 bases.
- Snapshots: one new, `mutagenesis_light_600x400.png` plus a dark variant if the file's convention requires it. Menu snapshots showing ACTIONS_MENU change.
- Risk: medium-large; it is the first flow that creates a new document from an edit. If `History::apply` turns out not to be usable on a detached clone, stop and report rather than writing a second remapper.

---

## Batch G4: align Sanger reads to a reference

Largest and riskiest batch. Build it as a read-only comparison view; no editing of the reference, no contig assembly (that is G5).

- Entry point: in `ui/sequencing_results_page.rs`, in the read/consensus card header, a button `tr!("Compare to reference…", "Comparar con una referencia…")`, enabled when at least one sequence document is open. It opens a small modal listing the open DNA documents (same `seq_doc_infos` slice `alignment_dialog::show` already receives — pass it down from `app/layout.rs`) with a radio list, plus a checkbox `tr!("Also search the reverse complement", "Buscar también el complemento inverso")` (default on), and `tr!("Compare", "Comparar")`.
- Code, new `src/analysis/sequencing/reference.rs`:
  - `pub struct ReadAlignment { pub read_name: String, pub reverse: bool, pub alignment: Alignment, pub diffs: Vec<Diff> }`
  - `pub struct Diff { pub ref_pos: usize, pub read_pos: Option<usize>, pub ref_base: u8, pub read_base: Option<u8>, pub quality: Option<u8> }` (`read_base`/`read_pos` `None` for a deletion in the read, `ref_base` `0` for an insertion).
  - `pub fn align_read(reference: &str, read: &str, quality: &[u8], reverse_allowed: bool) -> ReadAlignment`: run `align_pairwise(read, reference, &AlignmentConfig { mode: AlignmentMode::SemiGlobal, ..AlignmentConfig::dna_global() })` on the read and, when `reverse_allowed`, on its reverse complement (`iupac::revcomp`); keep the higher `score`. Then walk `query_aligned`/`target_aligned` to produce `diffs` (skip leading/trailing gaps outside `query_start..query_end`). Quality comes from the read's `quality` vector at the read position, reversed when the reverse orientation won.
  - `pub fn trim_low_quality(…)` is **not** needed: the accumulator already Mott-trims; use the read as the results page shows it.
  - Circular reference (the §3 risk): `// shortcut: a read that crosses the origin of a circular reference aligns only to the linear form; the honest behaviour is a warning.` Set a `pub crosses_origin_possible: bool` on the result when the reference is circular and the alignment starts in the first 50 bp or ends in the last 50 bp, and show `tr!("The reference is circular; a read crossing the origin is not aligned across it.", "La referencia es circular; una lectura que cruce el origen no se alinea a través del origen.")`
- UI, new tab `Tab::ReadComparison(Box<ReadComparisonState>)` in `ui/app.rs`, page `src/ui/read_comparison_page.rs`:
  - Header: reference name and length, read name, orientation (`tr!("forward", "directa")` / `tr!("reverse complement", "complemento inverso")`), identity `"{:.1} %"`, covered reference range, counts `trn!`-pluralised for substitutions, insertions, deletions.
  - Discrepancy list: a `Grid` with reference position (1-based), reference base, read base, `trf!("Q{}", "Q{}", q)` when known, and a button that selects that base in the reference document (reuse the `OpenSequenceRequest`/`take_open_request` path the sequencing page already uses to jump into a document) — plus `tr!("Previous", "Anterior")` / `tr!("Next", "Siguiente")` buttons that move through the list and scroll it.
  - Alignment viewer: reuse `alignment_results_page::show_alignment_viewer` (make it `pub(crate)`). Do not write a second viewer.
  - Traces: under the selected discrepancy, if the read has a chromatogram, draw the existing `ui/chromatogram_viewer.rs` widget centred on the read position (it already takes a position/zoom; check its signature and pass through, do not fork it).
  - Export: `tr!("Export discrepancies (CSV)…", "Exportar discrepancias (CSV)…")` via `alignment_results_page::export_text`; header `ref_pos,ref_base,read_pos,read_base,quality,kind`.
- Performance: one read against a reference is O(len_read × len_ref) in the existing banded-free DP. A 1000 bp read against a 10 kb plasmid is 10⁷ cells — borderline. Run it in the existing `BackgroundJob` machinery (`ui/app/jobs.rs`, add a `JobRequest::ReadComparison` arm next to `Pairwise`), and refuse when `read_len × ref_len` exceeds the DP cell budget `alignment`/`msa` already defines, with the existing error wording. Multiple reads: one alignment per read, sequentially, inside the one job, with the existing progress reporting.
- Tests:
  - `analysis/sequencing/reference.rs`: reference `AAAACCCCGGGGTTTTAAAACCCC` (24 bp), read = bases 4..20 with position 10 (0-based) changed from `G` to `A` → exactly one `Diff` with `ref_pos == 10`, `ref_base == b'G'`, `read_base == Some(b'A')`; identity = 15/16 = 93.8 %.
  - Reverse: the reverse complement of that same read with `reverse_allowed: true` gives `reverse == true` and the same single diff at `ref_pos == 10`.
  - A read with a 1-base deletion gives one `Diff` with `read_base: None`.
  - A read whose quality vector is given returns the quality of the mismatching base.
  - UI: a kittest that builds a state with two diffs and checks "Next" moves the selection, and that the CSV export contains both rows.
- Snapshots: one new `read_comparison_light_1280x720.png` (and dark if the convention requires). Sequencing results snapshots change (new button): `sequencing_results_light_1280x720.png`, `sequencing_results_dark_1280x720.png`, `sequencing_results_consensus_*`, `sequencing_results_compact_*`, `sequencing_results_hidpi_*`.
- Risk: large. Split if needed: (a) the analysis module plus its tests and the CSV export, with the comparison shown inside the existing alignment results tab; (b) the dedicated tab with traces and discrepancy navigation. Ship (a) first and tick this box only when (b) also passes.
