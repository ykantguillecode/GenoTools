# Phase 1 spec: ends model + restriction-ligation cloning

Architect's plan (Opus), verified against the code on 2026-12-11. Tasks T10-T15 run strictly in order;
each ends with `nice cargo test -j2 -- --test-threads=2` green except the 9 known wgpu snapshot failures in
`ui::app::ui_tests` (common_features compact dark/light, zoom150 light, gc_panel dark/light, new_sequence
dark, primers_tab dark/light, search_compact light). Builds always `-j2`. Every user-visible string uses
`tr!("English","Español")` / `trf!` / `trn!` (including `Incompat::text()`, `End::label()`, warnings, the
command label); enzyme names, residues and fingerprints stay untranslated. A cache key that holds
pre-translated text must also hold `crate::i18n::Lang` (see `AssemblyKey::lang`).

## Decisions

- No `Sequence.top/bottom` yet. `DsFragment` is derived-only, never persisted. Linear input documents are
  assumed blunt-ended: `// shortcut: linear inputs are assumed blunt-ended; upgrade when Sequence stores strand extents (Phase 12 anneal-oligos needs it too).` Circular inputs need nothing (every end comes from a cut).
- `analysis/digest.rs::fragments` stays untouched; `ds_fragments` replaces it for cloning only.
- Vector orientation fixed forward; one insert only; enumeration = vector fragments x insert fragments x 2
  orientations (no DFS).
- Enzyme indices (`Vec<usize>` into `restriction::ENZYMES`) live only in UI state; provenance stores enzyme
  NAMES.

## Implemented deviations (after T14)

- Only the vector's LARGEST fragment (the backbone) is used as the vector side; smaller vector fragments
  (stuffers) are never enumerated. The UI must say so ("the largest vector fragment is used as the backbone").
- `cloning_provenance(vector, vector_enzymes, insert, insert_enzymes, c) -> CloningProvenance` builds the
  provenance; call it, then `product_document(vector, insert, c, provenance, name)`.
- `CloningProvenance` has no `method` field (serde tag).

## Types (analysis/cloning/)

```rust
// ends.rs
pub enum End { Blunt, Five(String), Three(String) }   // String = overhang 5'->3'
impl End { pub fn label(&self) -> String }            // "blunt" / "5' AATT"
pub struct DsFragment {
    pub residues: String,        // union of both strands, top-strand sense
    pub top: Range<usize>, pub bottom: Range<usize>,   // indices into residues
    pub parent: String, pub parent_start: usize,       // residues[0] == parent base parent_start (mod len)
    pub features: Vec<Feature>,  // remapped into `residues` coords
    pub left_enzyme: Option<&'static str>, pub right_enzyme: Option<&'static str>,
}
impl DsFragment {
    pub fn five_end(&self) -> End;  pub fn three_end(&self) -> End;
    pub fn reverse_complement(&self) -> DsFragment;    // mirrors + swaps top/bottom, flips features
    pub fn top_residues(&self) -> &str;                // residues[self.top]
}
pub fn junction_text(top: &str, bottom_offset: usize, at: usize, flank: usize) -> (String, String);
```
End geometry (checked against restriction.rs ~184-198): a site gives `top_cut`/`bottom_cut` in top-strand
coords; the fragment right of cut i has `top` starting at tc_i, `bottom` at bc_i.
Left end: `bottom.start > top.start` -> `Five(residues[top.start..bottom.start])`; `<` ->
`Three(revcomp(residues[bottom.start..top.start]))`; equal -> Blunt.
Right end: `bottom.end > top.end` -> `Five(revcomp(residues[top.end..bottom.end]))`; `<` ->
`Three(residues[bottom.end..top.end])`. EcoRI (tc=3,bc=7) -> 5' AATT; PstI (tc=5,bc=1) -> 3' ACGT.

```rust
// fragments.rs
pub fn ds_fragments(seq: &Sequence, enzymes: &[usize]) -> (Vec<DsFragment>, Vec<String>); // (fragments, warnings)
```
Uses `Digest::analyse(seq)` filtered to `enzymes`; collect `(top_cut, bottom_cut, enzyme)` sorted by
top_cut. Circular: k cuts -> k fragments, residues via `Span{start: min(tc,bc), len}` +
`Sequence::span_residues`; 0 cuts -> empty + "uncut" warning. Linear: k cuts -> k+1 fragments, outer ends
blunt. Normalise cuts mod n once (a cut at 0 and at n are the same boundary). A fragment whose top/bottom
inverts (cuts closer than the overhang) is dropped with a named warning. Cap: >16 fragments -> empty +
warning. Feature carry-over: keep a feature iff ALL its ranges lie inside the fragment's parent span; offset
into fragment coords; filtered through `model::keeps_feature`; partially-inside features dropped and named
in warnings. Do NOT reuse `overlap::mapped_features`.

```rust
// ligate.rs
pub enum Incompat { BluntVsOverhang, FiveVsThree, LengthDiffers(usize, usize), SequenceDiffers(String, String) }
impl Incompat { pub fn text(&self) -> String }
pub fn compatible(left: &End, right: &End) -> Result<(), Incompat>;
```
Rule: Blunt+Blunt ok; Five(a)+Five(b) or Three(a)+Three(b) ok iff `a.eq_ignore_ascii_case(&revcomp(b))`;
mixed kinds -> BluntVsOverhang / FiveVsThree. SmaI (blunt) vs XmaI (5' CCGG) -> BluntVsOverhang.

```rust
// restriction_clone.rs
pub struct Candidate { pub residues: String, pub features: Vec<Feature>, pub topology: Topology,
    pub vector_index: usize, pub insert_index: usize, pub insert_orientation: Orientation,
    pub junctions: Vec<Junction>, pub warnings: Vec<String>, pub fingerprint: String }
pub struct Junction { pub position: usize, pub end: String,
    pub left_enzyme: Option<&'static str>, pub right_enzyme: Option<&'static str> }
pub const MAX_CANDIDATES: usize = 50;
pub fn restriction_clone(vector: &Sequence, vector_enzymes: &[usize],
                         insert: &Sequence, insert_enzymes: &[usize]) -> CloneResult; // {candidates, warnings}
pub fn product_document(vector: &Sequence, insert: &Sequence, c: &Candidate,
                        provenance: CloningProvenance, name: String) -> DocumentData;
```
A pair is a product iff `compatible(v.three_end(), i.five_end())` AND `compatible(i.three_end(),
v.five_end())`; product top strand = `v.top_residues() ++ i.top_residues()`, topology Circular. Dedup by
`fingerprint` = `provenance::fingerprint(min(min_rotation(top), min_rotation(revcomp(top))))` (naive
O(n^2) is fine). Insert cut with one enzyme -> both orientations survive, each with warning "insert cut
with a single enzyme: both orientations are possible"; palindromic insert collapses by fingerprint.
Caps surfaced as warnings (50 candidates, 16 fragments), never silent.

## Provenance (model/provenance.rs, report.rs)

`Provenance::Cloning(CloningProvenance)` (serde tag "cloning"; older builds read it as Unknown via
`#[serde(other)]`):
```rust
pub struct CloningProvenance { created_at, application, /* no `method` field: Provenance is already tagged with serde tag "method" */
    vector: CloningPartRef, inserts: Vec<CloningPartRef>, junctions: Vec<JunctionRef>,
    product_len: usize, topology: Topology,
    #[serde(default, skip_serializing_if="Vec::is_empty")] dropped_features: Vec<String> }
pub struct CloningPartRef { name, topology, length, #[serde(default)] source: Option<PathBuf>,
    fingerprint: String, enzymes: Vec<String>, fragment_start: usize, fragment_len: usize,
    orientation: Orientation /* reuse analysis::overlap::Orientation */ }
pub struct JunctionRef { position: usize, end: String, enzymes: String }
```
`report.rs::provenance_markdown` is the only exhaustive match: add one arm mirroring the Overlap arm
(parts table, junction list, dropped features). Re-check no other exhaustive match on Provenance appears.

## UI (ui/cloning_page.rs and wiring)

Modal copied from `assembly_page`: `MODAL_ID_SALT` + `modal_id()`, `WindowFrame::show_modal`, footer-height
reservation, `retain_candidates`, recompute cache keyed like `AssemblyKey` (include `Lang`). Reuse
`assembly_page::Candidate` as is.
```rust
pub(crate) struct CloningState { pub open: bool, vector: Option<DocId>, insert: Option<DocId>,
    vector_enzymes: Vec<usize>, insert_enzymes: Vec<usize>, filter: String, name: String,
    chosen: Option<usize>, create_error: Option<String>, cache: Option<(CloningKey, Arc<CloneResult>)> }
pub(crate) enum CloningAction { Create(Box<DocumentData>) }
pub(crate) fn show(ctx, candidates: &[assembly_page::Candidate<'_>], state: &mut CloningState) -> Option<CloningAction>;
```
Two columns (vector / insert): document ComboBox + filtered checkbox list of only the enzymes that cut that
document (shape of `digest_ui::enzymes_page`). Below: candidate Grid (#, length, topology, orientation,
junctions, warnings) with row selection; selected row renders `junction_text` as two monospace lines +-10
bases per junction. Footer: name field + "Create product" gated by a `create_blocker`-style first-reason
function. UI text states out of scope: phosphatase/kinase, partial digests, more than one insert, primer
design, vector self-ligation, methylation.
Wiring: `Command::OpenRestrictionCloning` (label `tr!("Restriction cloning…","Clonación por restricción…")`,
`icons::enzymes()`, enabled `st.sequence_docs >= 2`, in `ACTIONS_MENU` after `OpenAssembly`, NOT in TOOLBAR,
no shortcut), `HomeAction::OpenRestrictionCloning` -> `self.cloning.open()` in app/layout.rs (next to the
OpenAssembly arm), `self.cloning_dialog(&ctx)` beside `assembly_dialog` (body copied from app/jobs.rs
assembly handling incl. tab push and notice).
No new snapshot test. Use non-snapshot patterns from `assembly_page::tests` (`context.run_ui` +
`area_rect(modal_id())`) and `digest_ui::tests` (`visible_text`).

## Tasks and exact test names

| T | Files | Tests |
|---|---|---|
| T10 ends model | new src/analysis/cloning/{mod,ends}.rs; analysis/mod.rs (+`pub mod cloning;`) | blunt_ends_from_equal_cuts, five_prime_overhang_reads_top_strand, three_prime_overhang_reads_bottom_strand, reverse_complement_swaps_strand_ranges, junction_text_shows_both_strands |
| T11 digest -> fragments | new cloning/fragments.rs | linear_template_keeps_blunt_outer_ends, circular_single_cut_gives_one_linear_fragment, ecori_fragment_ends_are_aatt_overhangs, psti_fragment_ends_are_three_prime, cuts_too_close_drop_the_fragment_with_a_warning, feature_inside_the_fragment_is_kept, feature_spanning_a_cut_is_dropped |
| T12 ligation rules | new cloning/ligate.rs | blunt_pair_ligates, matching_five_prime_overhangs_ligate, blunt_against_five_prime_overhang_is_incompatible, smai_against_xmai_is_incompatible, five_against_three_overhang_is_incompatible, different_overhang_sequences_name_both |
| T13 provenance + report | model/provenance.rs, report.rs, session/tests.rs | cloning_provenance_round_trips_through_json, unknown_cloning_method_loads_as_unknown, report_lists_the_cloning_junctions, session_round_trips_a_cloning_product |
| T14 engine | new cloning/restriction_clone.rs | ecori_bamhi_gives_exactly_one_circular_product, product_length_is_the_sum_of_top_strands, single_enzyme_insert_gives_both_orientations_with_a_warning, regenerated_sites_appear_once_in_the_product, palindromic_insert_dedups_to_one_product, candidate_cap_is_reported, product_document_carries_features_and_provenance |
| T15 UI | new ui/cloning_page.rs; ui/{mod,commands,home}.rs, ui/app.rs, ui/app/{layout,jobs}.rs | modal_renders_the_vector_and_insert_columns, modal_keeps_a_stable_area_across_frames, create_is_blocked_until_a_candidate_is_selected, candidate_table_lists_the_junctions, cloning_switches_to_spanish; existing commands::tests::menu_labels_are_unique and menu_shortcuts_are_unique stay green |

## Test fixtures (built in code; one `fn dna(name, residues, circular) -> Sequence` helper per module)

- Vector: 60 bp circular `"GGGGGGGGGG" + "GAATTC" + "AAAAAAAAAA" + "GGATCC" + filler to 60`, feature "ori" at
  30..45 (survives), feature "across-cut" at 8..20 (spans the EcoRI cut -> dropped).
- Insert: 40 bp linear `"GAATTC" + "CCCTTTCCCTTTCCCTTTCCCTTTCCC" + "GGATCC"`, feature "cds" at 10..25.
- Single-enzyme insert: same with `GGATCC` on both flanks.
- Blunt vs overhang: 30 bp linear with one `CCCGGG` (SmaI and XmaI both hit it).
- 3' overhang: 30 bp with `CTGCAG` (PstI). Also assert on one Type IIS (BsaI) in T10/T11.
Keep fixtures under ~80 bp.

## Risks

End-geometry sign errors are the whole phase (assert EcoRI 5', PstI 3', SmaI blunt, BsaI). Cuts at 0 vs n.
Enzyme indices are positional (Phase 6 moves the table to JSON): keep them in UI state only.

## Manual verification before calling Phase 1 done

Open a circular plasmid (repo root has `sequence.gb` and a `.dna`) and a linear insert; Actions ->
Restriction cloning…: enzyme lists show only cutters; EcoRI+BamHI on both -> exactly one candidate; one
enzyme on the insert -> two candidates with the warning; junction strands line up; "Create product" opens a
tab with carried features and a Provenance section in the report; survives `.grsx` save + reload; language
switch has no English leaks; an older build loads the `.grsx` with provenance shown as unknown.
