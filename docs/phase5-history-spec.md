# Phase 5 spec: history view (collections deferred)

Architect's plan (Opus), verified against the code on 2026-12-12. Tasks T37-T42 run strictly in order; each
ends with `nice cargo test -j2 -- --test-threads=2` green except the 9 known wgpu snapshot failures in
`ui::app::ui_tests`. Builds always `-j2`; `rustfmt --edition 2024 <file>` only on edited files. All visible
text via `tr!`/`trf!`.

## Compatibility facts (verified)

`load_session` (src/session/load.rs ~104) reads ONLY `manifest.json` and the entries listed in
`manifest.documents`; it never enumerates the ZIP. `SessionManifest`/`StoredDocument`/`DocumentData` have
no `deny_unknown_fields` (grep: zero hits in `src/`). So an extra directory `ancestors/` AND an extra
manifest field are both ignored by an older build. **Do not bump `SESSION_FORMAT_VERSION`** (a bump would
lock old builds out via manifest.rs ~73). T39 adds the test that proves this before the feature lands.

## Decisions

1. `uid` is assigned in ONE place: `Document::from_data` (src/ui/seqview.rs ~269), where `DocId` is assigned.
   Every product, import, new sequence and loaded-session document passes through it; an old session
   without `uid` gets one at load, then keeps it on save. `DocumentData::new` stays dumb.
2. uid scheme: `fingerprint(&format!("{ts}|{n}|{residues}"))` with `ts = utc_timestamp()` and `n` from a
   process-local `AtomicU64` (plain FNV(time+content) collides when a document is duplicated within a second).
3. `parents` goes on `DocumentData`, not inside the `Provenance` variants: one additive field, no producer
   edits. Variants already carry operation (variant + `protocol`) and date (`created_at`).
4. NO edits to the five producers. Parent uids are resolved once, in the app, from the fingerprints the
   provenance already stores (`TemplateRef.fingerprint`, `CloningPartRef.fingerprint`,
   `OverlapFragmentRef.fingerprint`), matched against open documents. One helper + one `adopt_product`
   method replacing the five near-identical name/push/notice blocks (layout.rs ~608, jobs.rs ~235/288/336/384).
   `shortcut: two open documents with identical residues resolve to the first match; upgrade when documents get per-document uids in the candidate lists.`
5. Ancestors in the container: blobs at `ancestors/ancestor-NNNN.json` (one `DocumentData` each, not a
   `StoredDocument`), listed in a new optional manifest field (keeps "never enumerate the archive" and
   entry-name validation). Only ancestors that are NOT open are embedded; open ones resolve by uid from
   `manifest.documents`. Dedup by uid.
6. History colours: OUT (needs per-base provenance nothing records).
7. Collections: DEFERRED. Documents live inside `.grsx` sessions, not as files, so a list of uids can only be
   resolved by opening the session that holds them: a re-skin of the existing `recent_sessions` list in
   ui/home.rs. A real collection needs "named session + document names": a separate S item. Phase 5 ships
   the tree.

## Types and signatures

```rust
// model/document.rs — DocumentData
#[serde(default, skip_serializing_if = "Option::is_none")] pub uid: Option<String>,
#[serde(default, skip_serializing_if = "Vec::is_empty")]   pub parents: Vec<ParentRef>,
// same_content(): uid and parents are identity/lineage, NOT content (a loaded old document that just got a uid is not dirty).

// model/provenance.rs
pub struct ParentRef {
    #[serde(default)] pub uid: Option<String>,
    pub reference: TemplateRef,              // name/topology/length/source/fingerprint, reused
    #[serde(default)] pub trimmed: bool,     // boundary node after Trim history
}
pub fn new_uid(residues: &str) -> String;
pub fn operation_label(p: &Provenance) -> &'static str;   // "PCR" | "Overlap assembly" | "Restriction cloning" |
    // "Golden Gate" | "Gateway BP/LR" | "TA/GC cloning" | "TOPO cloning" | "Unknown" (tr! at display time)
pub fn created_at(p: &Provenance) -> &str;                 // "" for Unknown
pub fn parent_refs(p: &Provenance) -> Vec<ParentRef>;      // from the provenance alone, uid = None

// ui/app/history.rs (new, small)
impl GenoTools {
    fn resolve_parent_uids(&self, parents: &mut [ParentRef]);  // fingerprint -> open doc uid
    fn adopt_product(&mut self, document: Document, notice: Option<String>);
    pub(crate) fn ancestor_closure(&self) -> Vec<AncestorBlob>; // non-open, deduped by uid
}

// session/grsx.rs
pub struct AncestorBlob { pub uid: String, pub data: DocumentData }
// session/manifest.rs
#[serde(default, skip_serializing_if = "Vec::is_empty")] pub ancestors: Vec<AncestorRef>, // {uid, entry}
impl SessionManifest { pub fn ancestor_entry(i: usize) -> String; } // "ancestors/ancestor-0000.json"
// session/{save,load}.rs, ui/seqview.rs
pub fn save_session(path, documents: &[StoredDocument], active: Option<usize>, ancestors: &[AncestorBlob]);
pub fn save_documents(path, documents: &[&Document], active: Option<usize>, ancestors: &[AncestorBlob]);
pub struct LoadedSession { /* ... */ pub ancestors: Vec<AncestorBlob> }

// ui/history_page.rs (new)
pub struct HistoryNode { pub depth: usize, pub name: String, pub label: String, pub date: String,
                         pub uid: Option<String>, pub openable: bool, pub trimmed: bool }
pub enum HistoryAction { Open(String), Trim(usize) }
pub fn nodes(data: &DocumentData, pool: &HashMap<String, DocumentData>) -> Vec<HistoryNode>;
pub fn show(ui: &mut egui::Ui, nodes: &[HistoryNode]) -> Option<HistoryAction>;
```
`nodes` walks parents depth-first with a visited-uid set (cycle-safe), labels each node from its own
`DocumentData` when found in `pool` (open docs + loaded ancestors), else from the stored `ParentRef` with
`openable: false`. A document with no provenance/parents yields exactly one node. Layout: draw with
`ui.painter()` — one row per node, x indent = depth, an elbow line to the parent, click = `Sense::click()`
rect (~80 lines). UI entry: `DocTab::History` in `DocTab` and `SELECTOR` (ui/doc_tabs.rs), arm in
`seqview::show`'s match. Trim = a button in the page header with a depth `DragValue` ("Trim history…" /
"Recortar historial…").

## Tasks and exact test names

**T37 — identity and lineage (model).** `uid`/`parents` fields, `ParentRef`, `new_uid`, `operation_label`,
`created_at`, `parent_refs`; assign uid in `Document::from_data`; exclude both fields from `same_content`.
Tests: `model::provenance::tests::uid_differs_for_documents_created_in_the_same_second`,
`parent_refs_cover_every_cloning_part`, `operation_label_names_each_protocol`,
`model::document::tests::uid_and_parents_are_not_content`, `ui::seqview::tests::new_document_gets_a_uid`,
`ui::seqview::tests::loading_a_document_without_uid_assigns_one_and_stays_clean`.

**T38 — one shared parent recorder.** `resolve_parent_uids` + `adopt_product`; replace the five push blocks
with calls to it. Tests (`ui::app::tests`): `pcr_then_clone_then_golden_gate_builds_a_three_deep_tree`
(depths 0..2 and labels "Golden Gate", "Restriction cloning", "PCR"),
`a_product_of_a_closed_parent_keeps_the_parent_without_a_uid`,
`adopting_a_product_still_names_and_activates_the_tab`.

**T39 — container and back-compat (no behaviour yet).** `AncestorBlob`, `AncestorRef`, `ancestor_entry`,
manifest field + validation (entry name shape, uid non-empty), save/load plumbing with an empty list at every
call site (~8 sites incl. session/tests.rs and ui/app/tests.rs). Tests (`session::tests`):
`old_shape_manifest_and_document_still_load` (hand-written JSON with no `ancestors`/`uid`/`parents` -> loads,
one-node tree), `a_session_written_by_this_build_parses_with_the_old_shapes` (deserialize this build's
manifest/document JSON into locally defined structs mirroring v1 exactly), `an_unknown_directory_in_the_container_is_ignored`,
`session_format_version_is_still_one`.

**T40 — embed and restore ancestors.** `ancestor_closure`, `ancestors: HashMap<String, DocumentData>` on
`GenoTools`, filled on load and merged on open; autosave (`AutosaveJobData`) carries the same list. Tests:
`session::tests::ancestors_are_embedded_once_per_uid`, `session::tests::ancestor_without_a_uid_is_skipped_and_the_session_opens`,
`session::tests::save_and_reload_preserves_the_tree`, `ui::app::tests::closing_an_ancestor_tab_keeps_it_in_the_tree`.

**T41 — the view.** `ui/history_page.rs`, `DocTab::History`, click -> switch to the open tab or open the
stored blob. Tests (`ui::history_page::tests`, non-snapshot, `context.run_ui` + `visible_text`,
`crate::ui::fonts::setup`): `tree_shows_one_node_for_a_document_without_provenance`,
`tree_lists_each_ancestor_with_its_operation_and_date`, `a_missing_ancestor_renders_but_is_not_clickable`;
`ui::app::tests::clicking_an_open_ancestor_switches_tabs`, `clicking_a_stored_ancestor_opens_it`.
**Snapshot risk:** a sixth `DocTab` may move a currently-passing wgpu snapshot of the bottom bar: check
`ui::app::ui_tests` before T41; if one moves, REPORT it, do not regenerate.

**T42 — Trim history…** `HistoryAction::Trim(k)`: drop every blob whose minimum depth over all open
documents is > k, set `trimmed = true` on the `ParentRef`s of the depth-k nodes. Tests:
`ui::app::tests::trimming_to_depth_one_marks_the_boundary_and_drops_the_blobs`,
`session::tests::trimming_to_depth_one_shrinks_the_grsx` (compare file sizes, reloaded tree still renders 2
nodes with the boundary labelled "trimmed"/"recortado"), `ui::history_page::tests::a_trimmed_node_is_labelled_and_not_clickable`.
Then update `docs/snapgene-parity-plan.md` (phase 5 done, collections deferred) and the CLAUDE.md
"siguiente fase" line.

## Risks

- `save_session`/`save_documents` gain a parameter: ~8 call sites (mechanical, all in T39).
- Session growth is real: a 3-deep chain embeds 2 extra documents. Trim is the answer.
- `operation_label` duplicates part of report.rs's protocol match; leave `report.rs` untouched.
- Fingerprint-based parent resolution is the one soft spot (decision 4's shortcut).

## Manual verification

Open two plasmids -> PCR one -> restriction-clone the amplicon into the other -> Golden Gate the product with
a third part. History tab on the final document: 3 generations, right labels and dates. Click the amplicon
node (tab open) -> switches. Close that tab, save, reopen the `.grsx` -> the node is still there and
clicking it opens a fresh tab. Trim history… to depth 1 -> file shrinks (check on disk), boundary node shows
"trimmed", tree still draws. Open the same `.grsx` with the previous build binary and confirm it loads
without error.
