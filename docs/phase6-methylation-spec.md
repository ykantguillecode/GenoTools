# Phase 6 spec: methylation and enzyme sets (T43-T48)

Architect's plan (Opus), verified against the code on 2026-12-12. Tasks run strictly in order; each ends with
`nice cargo test -j2 -- --test-threads=2` green except the 9 known wgpu snapshot failures. Builds `-j2`;
`rustfmt --edition 2024 <file>` only on edited files. All visible text via `tr!`/`trf!`/`trn!`.

## Decisions

1. **Host lives in `Sequence`** (`model/sequence.rs`): `#[serde(default)] pub methylation: Host`. Methylation
   is a property of the molecule (like `topology`) and this placement needs zero signature churn: the single
   choke point for cloning, `analysis/cloning/fragments.rs ds_fragments(seq, enzymes)`, calls
   `Digest::analyse(seq)` itself, so `restriction_clone` and `golden_gate` honour blocking without new
   parameters. Add it to `Sequence::same_content` (a host change marks the document dirty and gets saved)
   and to the full `Sequence { ... }` literals (ui/pcr_page.rs + 2 in formats/). `#[serde(default)]`;
   NO `SESSION_FORMAT_VERSION` bump; old sessions load as `Host::None`.
2. **Default `Host::None` = "not modelled".** Existing sessions/new documents behave exactly as today. We
   cannot know the propagation strain; defaulting to dam+/dcm+ would delete usable enzymes from digests and
   cloning, and the shipped data is admittedly incomplete. In `Host::None` the Enzymes page may show a weak
   hint "would be blocked by Dam in a dam+ host" but excludes nothing.
3. **Blocked sites are shown greyed with the reason on hover, never hidden; no new toggle.** Hiding makes the
   map disagree with the enzyme table. Clutter is already controlled by `view.layers.restriction` and
   `EnzymeFilter`.
4. **`Blocked` excludes from digest/gel/cloning; `Impaired` only flags** (still cut, with a warning).
5. A methylation motif that overlaps the recognition span (partial overlap included) triggers the enzyme's
   listed effect. NOTHING is derived from sequence alone: no table entry => no effect, ever.
6. **The sensitivity table is data, not code**: `assets/enzymes/methylation.json`, one `source` string per
   entry (URL + access date). Facts are not copyrightable but copy NO vendor prose or artwork; cite Roberts
   et al., Nucleic Acids Res. 2010;38:D234 in the UI. Entries that cannot be read off a primary published
   table are LEFT OUT and the UI says "methylation not modelled for this enzyme". SAME HARD RULE as Phase 4
   att sites: never fill values from memory.
7. **Deferred with reasons**: REBASE wholesale (licence unverified); user-imported EMBOSS file (`Enzyme::name`
   is `&'static str` and `WorkspaceState.selected` is `Vec<usize>` indices into `ENZYMES`, so a runtime-grown
   catalogue would silently re-point saved selections); moving `TABLE` to enzymes.json; suppliers /
   isoschizomers; the `selected: Vec<usize>` -> `Vec<String>` migration; a separate "Manage sets…" window.

## Types and signatures

`src/analysis/methylation.rs` (new, ~150 lines):
```rust
#[derive(Clone, Copy, Default, PartialEq, Eq, Debug, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Host { #[default] None, EcoliDamDcm, Cpg }
impl Host { pub const ALL: [Host; 3]; pub fn label(self) -> &'static str; pub fn has(self, m: Methylase) -> bool; }
        // EcoliDamDcm => Dam|Dcm, Cpg => Cpg
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Methylase { Dam, Dcm, Cpg }
impl Methylase { pub const ALL: [Methylase; 3]; pub fn motif(self) -> &'static str; // GATC, CCWGG, CG
                 pub fn label(self) -> &'static str; pub fn bit(self) -> u8; }
#[derive(Clone, Copy, PartialEq, Eq, Debug, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Effect { Blocked, Impaired, Unaffected }
#[derive(Default, Deserialize)] pub struct Table { entries: Vec<Entry> } // Entry{enzyme,dam,dcm,cpg:Option<Effect>,source:String}
impl Table { pub fn from_json(text: &str) -> Result<Table, serde_json::Error>; // rejects an entry without a source
             pub fn effect(&self, enzyme: &str, m: Methylase) -> Option<Effect>; // None = unknown
             pub fn knows(&self, enzyme: &str) -> bool; pub fn len(&self) -> usize; }
pub fn effect(enzyme: &str, m: Methylase) -> Option<Effect>;   // global table (prod) / thread-local override (tests),
pub fn knows(enzyme: &str) -> bool;                            // mirroring ui/settings.rs CURRENT
#[cfg(test)] pub(crate) fn set_test_table(t: Table);
pub fn methylated(seq: &Sequence) -> Vec<u8>; // per-base bitmask of covering motifs; circular-aware, IUPAC via iupac::mask
```
`analysis/restriction.rs`:
```rust
pub struct Digest { pub sites: Vec<Site>, pub counts: Vec<usize>, pub methyl: Vec<u8> } // filled by analyse, one pass
impl Digest {
    pub fn block(&self, site: &Site, host: Host) -> Option<(Methylase, Effect)>;
    pub fn blocked(&self, site: &Site, host: Host) -> bool;       // Effect::Blocked only
    pub fn cuts<'a>(&'a self, host: Host) -> impl Iterator<Item = &'a Site> + 'a;
}
```
`ui/seqview.rs empty_digest()` gains `methyl: Vec::new()`.

`ui/settings.rs`: `#[serde(default)] pub enzyme_sets: Vec<EnzymeSet>`, `pub struct EnzymeSet { name: String,
enzymes: Vec<String> }` (Serialize/Deserialize/PartialEq). `sanitized()` drops sets with an empty name,
dedups names, drops enzyme names not in `ENZYMES`, caps at 32 sets. Additive.

`SeqViewState`: `pub(crate) enzyme_set: Option<String>` (built-in id or user set name). `WorkspaceState`
(`session/grsx.rs`) gains `#[serde(default)] pub enzyme_set: Option<String>`. Built-in sets are computed from
the catalogue, no data: single cutters (`count == 1`), 6+ bp (`specific_len() >= 6`), blunt (`top == bottom`),
Type IIS (`type_iis()`).

## Tasks and exact test names

**T43 — engine + data file, no UI.** methylation.rs, `Sequence.methylation`, `Digest.methyl` + `block/blocked/
cuts`. DATA STEP in this order: (a) try to read the vendor's published Dam/Dcm/CpG sensitivity table and/or
REBASE's methylation list with WebFetch (send NO personal/project details in any request); (b) write ONLY
entries whose value you can read verbatim from that page, each with `"source": "<url>, accessed <date>"`; (c)
if no primary source is reachable, ship `{"note": "<why>", "entries": []}`: the phase still ships and the UI
says "not modelled". Never fill values from memory. Tests: `dam_mask_marks_gatc_and_wraps_the_origin`,
`dcm_mask_resolves_the_w_in_ccwgg`, `cpg_mask_marks_every_cg`, `table_rejects_an_entry_without_a_source`,
`unknown_enzyme_has_no_effect`, `shipped_table_entries_name_known_enzymes_and_cite_a_source`,
`clai_site_overlapping_gatc_is_blocked_in_a_dam_host` (fixture table via `set_test_table`),
`xbai_with_an_adjacent_gatc_is_impaired_not_blocked`, `no_host_blocks_nothing`.

**T44 — digest and cloning honour blocking.** `ds_fragments` drops `blocked` sites and pushes a warning
naming the methylase and enzyme; `Impaired` sites keep cutting and push an "impaired" warning.
`digest_ui::gel_lanes` and the fragment table use `digest.cuts(seq.methylation)`; when every site of the
chosen enzymes is blocked the Digest page says so. Tests: `cloning::fragments::tests::dam_blocked_site_does_not_cut`,
`cloning::restriction_clone::tests::clai_insert_is_not_cloned_in_a_dam_host`,
`cloning::restriction_clone::tests::same_insert_is_cloned_with_no_host_methylation`,
`cloning::golden_gate::tests::blocked_type_iis_site_is_reported_not_used`,
`digest_ui::tests::all_sites_blocked_reports_instead_of_fragments`.

**T45 — UI: host selector + greyed sites.** Host combo in `display_panel::display_contents` next to the
restriction-sites checkbox (sets `changes.analysis = true`); greyed label colour + `on_hover_text` reason in
both `mapview` label passes; Enzymes-page column "Methylation" (`trf!("{} blocked by {}", ...)` / impaired /
`tr!("not modelled","no modelado")`), cut count split as `n` effective + `(b blocked)`. Tests:
`display_panel::tests::host_selector_changes_the_document_and_requests_analysis`,
`digest_ui::tests::enzymes_page_marks_a_blocked_site_with_its_methylase`,
`digest_ui::tests::enzymes_page_says_not_modelled_for_an_enzyme_without_data`,
`mapview::tests::blocked_site_label_is_greyed`. No snapshot may move (report, do not regenerate).

**T46 — enzyme sets.** `Settings.enzyme_sets` + sanitizer; set combo on the Enzymes page (All, 4 built-ins,
user sets) filtering rows; "Select for digest" fills `view.selected`; "Save selection as set…" (name field)
and "Delete set"; `WorkspaceState.enzyme_set` additive. Tests: `settings::tests::enzyme_sets_round_trip_through_the_file`,
`settings::tests::sanitized_drops_unknown_enzyme_names_and_unnamed_sets`,
`digest_ui::tests::builtin_single_cutter_set_filters_the_table`,
`digest_ui::tests::user_set_selects_its_enzymes_for_the_digest`,
`session::tests::workspace_keeps_the_chosen_enzyme_set`.

**T47 — set import/export as plain text.** One enzyme name per line (`#` comments ignored, case-insensitive,
trailing whitespace trimmed); export writes the set's names; import reports unknown names in a warning and
imports the rest; `rfd` dialogs follow `digest_ui::save_png`'s pattern. Tests: `digest_ui::tests::set_text_round_trips`,
`set_import_reports_unknown_names_and_keeps_the_rest`, `set_import_ignores_comments_and_blank_lines`.

**T48 — honesty, i18n and docs.** Attribution/limits line under the host selector (source count, "unknown =
not modelled", Roberts et al. 2010); all strings via tr!/trf!/trn!; update `docs/snapgene-parity-plan.md`
Phase 6 status and CLAUDE.md "next phase" line; record what was left out. Tests:
`methylation::tests::every_shipped_entry_has_a_nonempty_source`, `digest_ui::tests::methylation_strings_are_translated`.

## Risks

- THE DATA IS THE PHASE. If no primary table is reachable, T43 ships an empty file: engine, UI and sets all
  work, but no enzyme is blocked in the real app. Acceptance tests inject a fixture table. Say so in the UI
  and in the commit message.
- Blocking changes digest results for any document whose host the user sets; `Host::None` default keeps
  existing sessions identical.
- `Digest.methyl` adds 1 byte/base (capped by AUTO_DIGEST_LIMIT = 1 MB); build it in one pass inside `analyse`.
- `Sequence` gains a field: all struct literals and `same_content` must be updated; GenBank/FASTA export
  cannot carry the host (known loss).
- Impaired-vs-blocked is a judgement per source wording; "may be blocked" => `Impaired`; record the wording
  in `source`.

## Manual verification

1. New DNA doc with ClaI over GATC plus a clean ClaI site; host None -> both sites normal. Switch host to
   dam+ dcm+ -> overlapping site greyed with "blocked by Dam" on hover, Digest loses that cut.
2. Restriction cloning with that vector in a dam+ host -> product gone / warning naming Dam; back to None ->
   product returns.
3. Save `.grsx`, reopen -> host and chosen set restored; a pre-Phase-6 `.grsx` loads with host None.
4. Save a 3-enzyme set, relaunch -> present; export, add a bogus name, re-import -> bogus reported, others imported.
5. Switch to Español and re-check every new label.
