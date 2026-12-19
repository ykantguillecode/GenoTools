# Roadmap: SnapGene parity

Source: the `todo` file at the repo root (SnapGene's own feature list, verified below against the live
page, plus the owner's phases 6-8), `docs/feature-gaps.md` §4 and the gaps it leaves open (G5, G6,
G10, G11, G12, G14). Written 2026-12-11 on `dev`. Read-only survey; every "missing" claim below was
checked with grep on `src/`.

Items already shipped are **not** re-planned here: see the Progress list in `docs/improvements-plan.md`
(F, G1, G2, G3, G4, G7, G8, G9, G13).

**Status update (2026-12-11, after merging the audit batches B1-B5 into `dev`)**: feature *delete*
(`ui/feature_menu.rs`, `apply_feature_delete`, undoable) and origin-crossing features in search, the
common-feature scan and the map are now shipped. What is still open from limitation 1 is *selecting*
across the origin by hand (`Feature::selectable_span` returns `None` for wrapping features), and from
limitation 4 *create-from-selection*. Phase 0 items below are narrowed accordingly.

**Status update (later, 2026-12-11)**: Phase 0 now also ships create-feature-from-selection, set
origin, reverse-complement document, and undo of primer add/remove/edit and topology flips (history is
not serialised, so there was no `.grsx` impact). Phase 1 (restriction-ligation cloning, see
`docs/phase1-cloning-spec.md`) is shipped.

**Phase 0 is complete** (2026-12-11): drag-select across the origin on the circular map, cut/type/paste/
delete over a wrapping selection (one whole-document undo step), wrap-aware status bar, features page and
search, and restriction-site clicks that select the whole wrapping site. Not exercised in a running GUI.

Sizes: S = days, M = 1-2 weeks, L = 3-6 weeks, XL = more, or needs a phase of its own.

## References checked

Feature list <https://www.snapgene.com/features> — the `todo` list matches it verbatim as of today.
Support articles, by id under `https://support.snapgene.com/hc/en-us/articles/`:
restriction cloning `10383985198868`, `10384032650260`; Golden Gate `10384193603732`; Gateway
`10384099000468`, `10384092210708` (SnapGene itself refuses vectors with more than one *att* pair);
TA/GC `10384160301460`; TOPO `10384113540372` (TA), `10384192489748` (directional, needs `5'-CACC` on
the forward primer), `10384166099348` (blunt); enzyme sets `10383866546964`, `10383860830356`;
history view `10384024862612` and trim `10384060353684`; map export `10384281303700` and vector
export, PDF/SVG/EMF, `10242711901588`; secondary structure `10384076760852` (ViennaRNA,
single-stranded only, < 3000 nt, top 10) and `20584126491796` (primer monomer/homodimer, 7.1+);
reverse translate `10384361103764`, codon usage tables `10384355738772`, codon change
`10384370732308` (SnapGene warns most Kazusa tables are unsuitable for optimisation); size limits
`10242728035988` (4 GB file, 1 Gbp sequence, performance driven by feature count). Methylation
background: <https://www.snapgene.com/guides/restriction-enzymes>.

**Not verified**: Gibson, NEBuilder HiFi and In-Fusion have no support article that search surfaced,
so their UI is inferred from the feature list. REBASE's redistribution terms could not be fetched
(`rebase.neb.com` fails TLS verification from here); the licensing note below is unconfirmed.

## Licensing constraints for reference data

GenoTools is GPL (`LICENSE`), so anything bundled in `assets/` or compiled into the binary must be
GPL-compatible.

- **REBASE** (recognition sites, methylation sensitivity, suppliers, isoschizomers) is the only
  practical source for Phase 6. Terms unverified — **confirm with NEB in writing before bundling a
  REBASE dump**. Fallback that needs no permission: keep the hand-written table in
  `analysis/restriction.rs:12` and extend it from each supplier's own public catalogue, citing the
  supplier per row. Either way cite Roberts et al., *Nucleic Acids Res.* 2010;38:D234 in the UI.
- **SnapGene's common-feature database is not reusable.** `assets/features/common_features.json` is
  the project's own 53-entry list and must stay that way; grow it from primary literature and from
  Addgene/public plasmid annotations, never by scraping SnapGene files.
- **Codon usage tables** (Phase 9): Kazusa's tables are freely downloadable but SnapGene itself warns
  most are unsuitable for optimisation. Ship no table; let users import one (the support article's own
  workflow), and compute from a user-supplied CDS set.
- **Gateway, TOPO, In-Fusion, NEBuilder** are trademarks. Name the chemistry, do not imply
  endorsement, do not copy vendor artwork.

## Known limitations that block parity (Phase 0 material)

All verified in code:

1. **Selection cannot cross the origin.** `SeqViewState::selection()` (`ui/seqview.rs:953`) returns
   `(anchor.min(head), anchor.max(head))` — one ascending interval, assumed by every consumer (copy,
   extract, mutagenesis, digest click). An insert spanning a plasmid's origin is unreachable by hand.
2. **Undo covers residues and features only.** `Edit` (`model/edit.rs:94`) holds `removed`,
   `inserted`, `features_before/after`. Primers, `reaction` and `topology` live in `DocumentData` /
   `Sequence` outside history, so adding a primer or flipping topology cannot be undone.
3. **No ends model.** `Sequence` is one `residues: String` plus `topology`
   (`model/sequence.rs:106-131`); `digest::Fragment` is `{start, end, len}` (`analysis/digest.rs:5`)
   and `digest::fragments` takes top-strand cuts only — `Site.bottom_cut` is computed and never read.
   Overhangs, phosphorylation and strand extents are not representable. **The single blocker for every
   cloning method.**
4. **No create-from-selection** (delete shipped, see status update). `feature_editor.rs` edits an existing feature;
   `add_annotation` (`ui/seqview.rs:504`) only takes library/ORF entries; `features_page.rs` is a
   read-only table. A hand-picked span cannot be annotated.
5. **No origin change and no reverse-complement of a document.** `edit::reverse_complement` is
   `#[cfg(test)]` (`model/edit.rs:29`); grep finds no rotate/set-origin command (G11).
6. **Document identity is not persisted.** `DocId` is an in-memory `AtomicU64` (`ui/seqview.rs:225`);
   `Provenance` references parents by name/length/fingerprint (`model/provenance.rs:106`), one
   generation deep. A history *tree* needs stable ids in `.grsx`.
7. **Derived state is rebuilt whole.** `DocumentDerived::rebuild_display` clones the entire `Sequence`
   per annotation change and `Digest::analyse` scans ~110 enzymes over the whole molecule. Fine at
   plasmid scale, fatal at chromosome scale (Phase 11).

## Parity matrix

| Capability (SnapGene) | Today in GenoTools | Gap | Size |
|---|---|---|---|
| Restriction cloning | digest sites + fragment table only (`analysis/digest.rs`, `ui/digest_ui.rs`) | whole ligation engine | L |
| Gibson / NEBuilder HiFi / In-Fusion | `analysis/overlap.rs` assembles linear fragments; `:177` rejects circular inputs, `:688` forces a linear product | circular products, method-specific rules, vendor presets | M |
| Golden Gate | Type IIS enzymes parsed (`restriction.rs:101-117`) but only as display sites | digestion to overhangs, overhang-clash matrix, ordering | M |
| Gateway | nothing | *att* site library, BP/LR rules, products | M |
| TA & GC cloning | nothing | A/T and G/C single-base ends, both orientations | S |
| TOPO (TA / directional / blunt) | nothing | three variants, CACC requirement on the forward primer | M |
| Design primers | `analysis/primer_design.rs`, dimers/hairpins shipped (G1) | primers *for a cloning procedure* | S (after Phase 1) |
| Anneal two oligos | done (phase 12; overhangs marked as features) | duplex-from-two-oligos document, with overhangs | S |
| Codon modification from codon usage | done (phase 9, tables in settings) | table import, rare/non-preferred replacement | M |
| Silent mutagenesis to add/remove sites | done (phase 9, local window) | site search within synonymous codon space | M |
| Predefined + custom enzyme sets | filter is cut-count only (`EnzymeFilter`, `ui/seqview.rs:46`) | supplier/cutter sets, user sets, persistence | M |
| Detailed enzyme information | name, site, ends (`Enzyme::ends`) | suppliers, isoschizomers, buffers, incubation, star activity | S-M |
| Methylation sensitivity | nothing | Dam/Dcm/CpG overlay + blocked-digest warnings | M |
| Project folder management | open file / open folder only | in-app project tree, batch operations | M |
| Import common formats | FASTA, GenBank, `.dna`, `.ab1` (`formats/mod.rs:73`) | EMBL/ENA, Swiss-Prot, ApE, Clone Manager, Vector NTI, MacVector, Serial Cloner, alignment formats, … (23 listed) | L |
| Export to standard formats | FASTA, GenBank, primer CSV (`export.rs`) | EMBL, alignment formats, round-trip of primers/notes | M |
| Gel simulation | `analysis/gel.rs`, 6 ladders, 4 agaroses, PCR lanes | more markers; supercoiled mobility deliberately refused (batch F2) | S |
| Create and edit features | edit and delete | create from selection, custom feature types, ribosomal slippage, translation numbering | M |
| Automatic annotation | `features/matcher.rs` + 53 entries | library size | S, ongoing |
| Whole-sequence / 1-3-6 frame translation | done (phase 9; fusion frame check not) | frame views, fusion frame check | M |
| Make protein from DNA | done (phase 9) | "extract as protein document" | S |
| Reverse translate from protein | done (phase 9) | random / degenerate / usage-table modes | M |
| Contig assembly (CAP3) | pairs only (`accumulator.rs:577`) | ≥ 3 reads (G5) | M |
| Alignment algorithms | own pairwise + progressive MSA | Clustal Omega / MAFFT / MUSCLE / T-Coffee need external binaries | out of scope |
| Codon-aware alignment | nucleotide or protein only | G14 | M |
| Large sequence support (1 Gbp) | whole-sequence clone per edit, all-enzyme scan per rebuild | windowed derived state, lazy digest | XL |
| Colour-code sequences | done (phase 12: nucleotide, hydrophobicity, charge) | per-base/per-residue colouring schemes | S |
| ssDNA / ssRNA / oligo secondary structure | oligo ΔG only (`analysis/oligo.rs`, G1) | folding + structure view | L |
| Graphical history of a product | one-generation `Provenance`, no view | document graph + view + trim | L |
| History colours | nothing | per-base recency tint | S (after history) |
| Collections | nothing | grouping and sharing sets of documents | M |
| Search sequences / enzymes / features | `search::Mode::{Sequence, Enzyme, Feature}` | primers are not searchable | S |
| Cross-platform | Linux-first; eframe is portable | Windows/macOS builds untested in CI | S |
| Simulate PCR, overlap extension PCR, primer-directed mutagenesis | `analysis/pcr.rs`, `ui/mutagenesis.rs`, `analysis/overlap.rs` | shipped; nothing planned | — |
| Visualize %GC | GC panel shipped | — | — |
| Verify cloning or mutagenesis (align reads/reference to a construct) | sequencing read-compare + pairwise alignment | one-click "verify against this construct" report; depends on Phase 1 products existing | S |
| Align cDNA to a chromosome | nothing (only ungapped-intron-free local alignment) | spliced alignment with intron gaps, exon feature output | L |
| Create and use custom feature types | `FeatureType` is a fixed enum | user-defined types with colour, persisted in settings | S |
| Colour history / history colours | nothing | see Phase 5 | S |
| Viewer mode | n/a (whole app is free) | — | — |

---

## Phase 0 — Foundations (L)

Nothing above ships honestly without this. No new user-facing feature except items 4 and 5.

- **Goal**: make the document model able to express what the cloning engine will produce, and make
  every change to a document undoable.
- **User flow**: select across the origin of a plasmid and copy/extract it; right-click a span →
  "Create feature here…"; Actions → "Set origin here" and
  "Reverse complement document"; undo reverses primer and topology changes too.
- **Data model**:
  - `SeqViewState`: replace `(anchor, head)` reads with a `Span { start: usize, len: usize }` that is
    allowed to wrap when `topology == Circular`. Keep `anchor`/`head` as the input state; change
    `selection()` to return `Span` and fix every call site (grep: ~40 in `ui/`). This is the bulk of
    the phase.
  - `model/sequence.rs`: add `#[serde(default)] pub top: Option<Range<usize>>` and `pub bottom:
    Option<Range<usize>>` to `Sequence` — the sub-span of `residues` each strand covers. `None`/full
    range = blunt or circular, so every existing document and `.grsx` loads unchanged. Phase 1 uses
    them; Phase 0 only has to carry and serialise them.
  - `History`: extend `Edit` with `primers_before/after: Option<Vec<Primer>>` and `topology_before/
    after: Option<Topology>`, and give `History::apply_document(&mut DocumentData, …)` the
    primer/topology paths. Do **not** add a second remapper: residue edits still go through
    `replace_raw`.
  - **`.grsx` impact**: all additive, all `#[serde(default)]`. Do **not** bump
    `SESSION_FORMAT_VERSION` (`session/mod.rs:29`): the manifest check at `session/manifest.rs:73`
    rejects any session newer than the running build, so a bump locks older builds out of files they
    could still read. Bump only when a field becomes required.
- **Modules**: `model/{sequence,edit,document}.rs`; `ui/{seqview,feature_menu,feature_editor,
  features_page,sequence_viewer,mapview,commands,status_bar}.rs`; `session/grsx.rs`.
- **Algorithms**: origin-crossing span → `Vec<Range>` normalisation (one helper, reused by copy,
  extract, digest selection and feature creation). Set-origin = rotate `residues` by `k` and remap
  every feature range mod `n`, splitting the one feature that straddles the new origin into a
  two-range feature (GenBank `join`). Reverse-complement = `iupac::reverse_complement` plus
  `n - end .. n - start` on every range with `Strand` flipped.
- **Acceptance tests**: a 10 bp circular sequence, span 8..2 → copy yields 4 bases; extract yields a
  4 bp linear document. Set origin at 5 on a circular document with a feature 3..7 → feature becomes
  `[0..2, 8..10]`-equivalent and the residues round-trip to the original after setting the origin
  back. Reverse complement twice is the identity, features included. Undo after "add primer" removes
  the primer and clears the dirty flag. A `.grsx` written by the current build loads in this build and
  a `.grsx` written by this build loads with the fields absent.
- **Risks**: the span refactor touches more call sites than anything done so far; do it as its own
  commit with no behaviour change for linear documents, before the model fields. Snapshot churn
  should be zero — if a snapshot moves, a span was being mis-normalised.
- **Left out**: multi-interval selections (one wrapping span only); phosphorylation state; strand
  extents are stored but not drawn until Phase 1.

## Phase 1 — Ends model and restriction-ligation cloning (L)

- **Goal**: the first complete cloning flow — cut, choose fragments, check end compatibility, ligate,
  get a new document with provenance.
- **User flow**: Actions → "Restriction cloning…" → pick the vector document and its enzymes → pick
  the insert document and its enzymes → a table of candidate products (orientation, junctions,
  warnings) → inspect each junction base by base → "Create product".
- **Data model**: new `analysis/cloning/ends.rs`:
  `DsFragment { residues: String, top: Range<usize>, bottom: Range<usize>, source: FragmentOrigin }`,
  built from the Phase 0 `Sequence` strand ranges, plus `End { kind: Blunt | Five(String) |
  Three(String) }`. `Provenance` gains a `Cloning(CloningProvenance)` variant — safe because
  `Provenance` already has `#[serde(other)] Unknown` (`model/provenance.rs:32`), so sessions written
  here load in older builds as `Unknown` rather than failing. `.grsx`: additive only.
- **Modules**: new `analysis/cloning/{mod,ends,ligate,restriction_clone}.rs`, new
  `ui/cloning_page.rs`; touch `analysis/digest.rs` (fragments must carry both cuts),
  `analysis/restriction.rs` (expose `bottom_cut` per site properly), `model/provenance.rs`,
  `ui/{commands,app/layout}.rs`.
- **Algorithms**: digest → `DsFragment` list using both `top_cut` and `bottom_cut` of each `Site`
  (already computed, never used). Two ends ligate iff both blunt, or both 5′ overhangs that are
  reverse complements, or both 3′ overhangs that are reverse complements. Product enumeration =
  depth-first over compatible ends with a cap (vector + up to 4 inserts, both orientations), dedup by
  rotated/reverse-complemented residue fingerprint. Features carried from each parent fragment with
  the Phase 0 remapper; junction-spanning features dropped, not stretched.
- **Acceptance tests**: pUC-like circular 2686 bp cut with EcoRI+BamHI, insert cut with the same pair
  → exactly one circular product, length = vector backbone + insert, one orientation. Same pair where
  the insert is cut with only BamHI → two products (both orientations) and a warning. Blunt + 5′
  overhang → no product and an explicit incompatibility reason. SmaI/XmaI (compatible after fill-in?
  no — blunt vs 5′ CCGG) must report incompatible, not silently join. A feature spanning the insert is
  present and intact in the product; a feature spanning a cut site is absent.
- **Risks**: product explosion with many fragments (cap it and say so); features that cross the
  product's origin need Phase 0 item 1 to be genuinely finished.
- **Left out**: phosphatase/kinase treatment, partial digests, dephosphorylated-vector self-ligation
  suppression, gel-purification steps, primer design for the cloning (Phase 1b).

## Phase 2 — Homology assembly with circular products (M)

Closes `feature-gaps.md` G6 and gives Gibson / NEBuilder HiFi / In-Fusion.

- **Goal**: circular products from overlapping linear fragments, with method-specific rules.
- **User flow**: the existing `ui/assembly_page.rs` gains a "Product topology: linear / circular"
  choice and a method selector (Gibson, NEBuilder HiFi, In-Fusion). Circular requires the last
  fragment to overlap the first.
- **Data model**: `AssemblyOptions` gains `circular: bool` and `method: HomologyMethod`;
  `OverlapProvenance` records the method. `.grsx`: additive, `#[serde(default)]`.
- **Modules**: `analysis/overlap.rs` (remove the `NotLinear` rejection at `:177` for circular
  *products* while still rejecting circular *inputs*; stop forcing `Topology::Linear` at `:688`),
  `analysis/assembly_primers.rs`, `ui/assembly_page.rs`, `model/provenance.rs`.
- **Algorithms**: reuse the existing overlap search; add a closing junction between last and first
  fragment, then emit a circular `Sequence` rotated so fragment 1 starts at base 0. Method differences
  are minimum overlap length and Tm advice only (Gibson 20-40 bp, HiFi 15-30 bp, In-Fusion 15 bp);
  state in the UI that the chemistry is not otherwise simulated.
- **Acceptance tests**: three fragments with 25 bp overlaps including a closing overlap → one circular
  product, length = sum − 3 × 25. The same three with no closing overlap → circular refused with a
  named reason. A feature spanning the closing junction survives as a two-range feature. Linear mode
  produces byte-identical output to today (regression).
- **Risks**: features crossing the closure, and the rotation choice changing existing linear output.
- **Left out**: real thermodynamic modelling of the chew-back/anneal reaction; multi-product
  enumeration (one best product per fragment order, as today).

## Phase 3 — Golden Gate (M)

- **Goal**: Type IIS digestion to defined overhangs, assembly in a fixed order, clash detection.
- **User flow**: Actions → "Golden Gate…" → pick enzyme (BsaI, BbsI, BsmBI, SapI, PaqCI — all already
  in the table) → pick vector + inserts → an overhang matrix showing which pairs could mispair →
  "Create product".
- **Data model**: no new persistent types; reuses Phase 1 `DsFragment`/`End` and
  `CloningProvenance` with `method: "golden_gate"`.
- **Modules**: new `analysis/cloning/golden_gate.rs`, new `ui/golden_gate_page.rs`.
- **Algorithms**: for each Type IIS site, excise the fragment *between* the cuts (so the recognition
  site leaves the product) using `top`/`bottom` cut offsets already parsed from the `(n/m)` notation.
  Order fragments by unique overhang chaining; report every overhang that appears more than once, and
  every pair differing by ≤ 1 base, as a mispairing risk (SnapGene shows a fidelity matrix).
- **Acceptance tests**: a vector and two inserts with BsaI sites designed to give overhangs
  AATG/GCTT/CGCT → one circular product, no recognition site left in it. Duplicate overhangs → the
  clash matrix flags the pair and no single product is claimed. A fragment whose BsaI site points
  outward (so the fragment keeps the site) is reported, not silently assembled.
- **Risks**: cut-offset sign conventions for enzymes like BtsI `(2/0)` and BsrDI `(2/0)`; write a unit
  test per Type IIS enzyme in the table.
- **Left out**: fidelity *scores* from published ligation data (needs a dataset with its own
  licence); non-Type IIS Golden Gate variants; multi-level MoClo hierarchies.

## Phase 4 — Gateway, TA/GC, TOPO (M)

- **Goal**: the three recombination/overhang chemistries, each with its own rules — not one generic
  dialog.
- **User flow**: one entry per method under Actions, each listing only the valid input combinations.
  Gateway: BP, LR, or BP+LR with 1-4 ordered inserts. TA/GC: one insert, both orientations, always
  warned. TOPO: pick TA, directional, or blunt.
- **Data model**: new `assets/cloning/att_sites.json` (attB1-4, attP, attL, attR core sequences, from
  the published Gateway sequences, written in-house) and `assets/cloning/topo_vectors.json`
  (overhang/topoisomerase geometry per variant). `CloningProvenance.method` gains the labels. `.grsx`:
  no structural change.
- **Modules**: new `analysis/cloning/{gateway,ta_gc,topo}.rs`; `ui/cloning_page.rs` gains three modes.
- **Algorithms**: Gateway = locate *att* core sites by exact match, check donor/acceptor pairing
  (attB×attP → attL+attR; attL×attR → attB+attP), emit both products of the reaction, refuse vectors
  with more than one *att* pair (SnapGene does the same). TA/GC = single 3′ A (or G) overhang on the
  vector against the insert's 3′ T (or C); emit both orientations. TOPO = fixed vector overhang per
  variant; directional requires `CACC` at the insert 5′ end, checked on the forward primer.
- **Acceptance tests**: pDONR × an attB-flanked PCR product → an attL entry clone and the byproduct,
  correct insert orientation. A vector with two attP pairs → refused with the reason. TA cloning →
  exactly two products, orientation named, warning present in both. Directional TOPO without `CACC` →
  refused with the CACC message; with `CACC` → one product, correct frame.
- **Risks**: *att* site variants beyond B1-B4 are numerous; ship B1-B4 and say which are supported.
- **Left out**: MultiSite Gateway beyond 4 inserts, vendor-specific vector catalogues, TOPO
  Cre/loxP variants.

## Phase 5 — History view and collections (L)

**Status: done** (history tree, ancestors embedded in `.grsx`, Trim history). Collections deferred: documents live inside `.grsx` sessions rather than as files, so a list of uids resolves only by opening the session that holds them; a real collection needs a named session plus document names (a separate item). History colours are out (no per-base provenance is recorded). See `docs/phase5-history-spec.md`.

Depends on Phases 1-4 producing real provenance chains.

- **Goal**: see where a construct came from, several generations back, and jump to any ancestor.
- **User flow**: a "History" tab per document showing a top-down tree (ancestors → this document),
  each node labelled with the operation and date, clicking a node opens that ancestor; "Trim
  history…" drops ancestors above a chosen depth.
- **Data model**: the significant change. `DocumentData` gains `#[serde(default)] pub uid:
  Option<String>` (a stable id, FNV of creation time + content, assigned on creation and preserved
  across saves) and `Provenance` gains `parents: Vec<ParentRef>` where `ParentRef` carries `uid` plus
  the existing `TemplateRef` fields. Ancestors that are no longer open are stored as embedded
  documents in the `.grsx` under a new `ancestors/` directory inside the container — the same trade
  SnapGene makes (its files grow with history, hence Trim History). `.grsx`: new directory plus two
  optional fields. Old sessions load (no `uid`, no ancestors, tree shows one node); sessions written
  here load in older builds because the unknown directory is ignored by `session/load.rs` — **verify
  that before shipping**, and bump `SESSION_FORMAT_VERSION` only if it is not true.
- **Modules**: `model/provenance.rs`, `session/{container,grsx,load,save,manifest}.rs`, new
  `ui/history_page.rs`, `report.rs`.
- **Algorithms**: node layout is a simple layered DAG draw (depth = generation, breadth = sibling
  index); reuse `ui/charts.rs` primitives rather than adding a graph library. Trim = drop ancestor
  blobs deeper than `k` and mark the boundary node "trimmed".
- **Acceptance tests**: PCR → restriction clone → Golden Gate gives a 3-deep tree with the right
  labels. Saving and reloading preserves the tree. Trimming to depth 1 shrinks the `.grsx` and keeps
  the tree renderable. A session with an ancestor whose `uid` is missing still opens.
- **Risks**: session size growth; ancestor blobs must be deduplicated by `uid` or a long chain
  multiplies.
- **Left out**: history colours (per-base recency tint) — a separate S item once the tree exists;
  sharing collections between machines; cross-document diffing.

## Phase 6 — Methylation and enzyme sets (M)

> **Status (2026-12-13): done in reduced form** — see `docs/phase6-methylation-spec.md`. Shipped: per-document
> host (`Sequence.methylation`: none / *E. coli* dam+dcm+ / CpG; default none = not modelled), blocked sites
> dropped from digest/gel/cloning with a warning, impaired sites flagged, greyed map labels with reason,
> "Methylation" column, built-in + user enzyme sets (settings), plain-text set import/export.
> **Data caveat:** `assets/enzymes/methylation.json` holds 29 entries read from Promega's published table
> (the vendor page of the other main source returned HTTP 403). That table never says "blocked", so plain `s`
> is omitted and only `s(ol)` -> impaired / `i` -> unaffected are modelled: **no enzyme is actually blocked in
> the real app until a source that says so is added**; blocking is covered by fixture-table tests.
> **Deferred**: REBASE import (licence unverified), `enzymes.json` catalogue, suppliers/isoschizomers,
> `selected: Vec<usize>` -> names migration, "Manage sets…" window, host in GenBank/FASTA export.

Closes `feature-gaps.md` G12.

- **Goal**: stop recommending a digest that will not cut, and let users work with the enzymes their
  supplier sells.
- **User flow**: enzyme chooser gains a set selector (All, Unique cutters, by supplier, user sets) and
  a "Manage sets…" dialog; methylation-blocked sites are struck through on the map with a reason on
  hover; a digest whose sites are all blocked says so instead of showing fragments.
- **Data model**: `analysis/restriction.rs` `Enzyme` gains `suppliers: &'static str`,
  `methylation: MethylationSensitivity`, `isoschizomers: &'static [&'static str]`, and the table moves
  from a `&[(&str,&str)]` tuple list to `assets/enzymes/enzymes.json` loaded by `LazyLock` (the table
  is already behind `LazyLock`, so this is contained). User sets live in the settings file
  (`ui/settings.rs`), not in `.grsx`; the per-document `selected: Vec<usize>` in `WorkspaceState`
  becomes `Vec<String>` of enzyme names — **this one is not additive**: `selected` indices into a
  growing table are already fragile, so migrate on load (index → name using the current table) and
  keep accepting the old shape with `#[serde(untagged)]`.
- **Modules**: `analysis/restriction.rs`, new `analysis/methylation.rs`, `ui/{seqview,digest_ui,
  settings,settings_window,display_panel}.rs`, `session/grsx.rs`.
- **Algorithms**: Dam = `GATC` (methylated A), Dcm = `CCWGG` (internal C), CpG = `CG`; for each site,
  test whether a methylated base falls inside the recognition sequence and whether the enzyme is
  listed as blocked/impaired/unaffected. Host selector (none, `dam+ dcm+` *E. coli*, CpG-methylated)
  drives which methylases apply.
- **Acceptance tests**: a sequence with a ClaI site overlapping `GATC` is flagged blocked under
  `dam+`, unaffected under "none". XbaI next to a Dam site is flagged impaired. A user set containing
  three enzymes survives an app restart. A `.grsx` with numeric `selected` loads and comes back with
  names.
- **Risks**: the data (see licensing above) is the whole phase; without a verified REBASE licence the
  table is hand-curated and will be incomplete — say so in the UI.
- **Left out**: star activity, buffer/temperature compatibility tables, double-digest buffer advice,
  methylation of the *insert* separately from the vector.

## Phase 7 — Formats: import and export (L)

**Status: done** — EMBL read/write, GFF3 read/write (embedded `##FASTA`), GenBank location fixes, `.ape` opened
as GenBank; export dialog filters from `export::EXPORT_FILTERS`. **Deferred**: SnapGene `.dna` write (reader
ignores cookie/XML details, no verifiable sample), SBOL, vendor binaries, GFF3 merge-into-document, AC line in
EMBL export, strict-reader checks. Details: `docs/phase7-formats-spec.md`.

- **Goal**: read what collaborators send; write what other tools read.
- **User flow**: unchanged (Open / Export) with more filters; unknown formats get a named error rather
  than a parse failure.
- **Data model**: none — every importer lands on `Sequence`. Lossy imports append to
  `Sequence.warnings` (already `#[serde(skip)]`).
- **Modules**: new `formats/{embl,swissprot,ape,clonemanager,vectornti,serialcloner}.rs`;
  `formats/mod.rs` dispatch + `IMPORT_EXTENSIONS`; `export.rs`; `ui/app/documents.rs` filters.
- **Order of work, by value per effort**: (1) EMBL/ENA and Swiss-Prot — documented text formats, close
  to the existing GenBank parser; (2) ApE and Serial Cloner — community formats, mostly GenBank
  variants; (3) alignment formats on import (FASTA/Clustal/PHYLIP are already written by
  `ui/msa_results_page.rs`, so reading them is symmetric); (4) Clone Manager, Vector NTI, MacVector —
  binary and undocumented; reverse-engineer only with real sample files in `tests/fixtures/`, and skip
  any format for which no sample exists. **Do not guess a binary layout.**
- **Algorithms**: EMBL = line-code parser (`ID`, `FT`, `SQ`) reusing the GenBank feature-location
  grammar; Swiss-Prot = same shape, protein, `FT` → features. Export EMBL by mirroring
  `export::to_genbank`.
- **Acceptance tests**: per format, one fixture in `tests/fixtures/` round-tripping name, topology,
  length, feature count and one feature's exact location, including a `join()` and a `complement()`.
  An unsupported extension yields the "unsupported format" error, not a panic.
- **Risks**: binary formats are a sink of effort with no spec. Cap them: three formats, then stop.
- **Left out**: 20 of the 23 SnapGene import formats; writing `.dna` (reading it is enough);
  SnapGene's notes/metadata fields beyond what `Sequence` holds.

## Phase 8 — Map export: SVG and PDF (M)

> **Status: SVG and PDF done (PDF with svg2pdf from the same SVG, see `docs/phase8-pdf-spec.md`)** — SVG details in `docs/phase8-map-export-spec.md`. Built by converting
> the epaint shapes the map already draws (`ui/svg_writer.rs`, `ui/map_export.rs`) instead of the planned
> `MapLayout` split: the map code mixes drawing with input and measures text through egui, so a display list
> would not remove the egui dependency and would duplicate ~900 lines. Output: whole map at zoom 1, always the
> light theme, no selection/search marks, real `<text>` (no embedded fonts, `textLength` pinned), plus a legend
> (capped at 200 entries). Names too long for their band appear only in the legend. Primers appear only as
> `primer_bind` features. "Save map as…" offers SVG and PNG (PNG keeps the screenshot path).
> Also fixed: arrow heads of features crossing the origin (`Feature::head`). Known leftover: the visibility
> cull in `sequence_viewer.rs` (~l.277) still uses `feature.start()/end()` for wrapping features.
> **PDF:** the old T59 (own Helvetica writer) was replaced by `svg2pdf` converting the SVG above, with Inter and Hack
> embedded as subsets. "Save map as…" now offers SVG, PDF and PNG.

PNG shipped in G3 via a screenshot of the live widget; vector export cannot reuse that.

- **Goal**: figures that survive being resized in Illustrator/Inkscape.
- **User flow**: the Map side-strip save button becomes "Save map as…" with PNG / SVG / PDF.
- **Data model**: none.
- **Modules**: `ui/mapview.rs` must be split: the geometry it already computes (arc positions, label
  placement, tick positions, feature arrows) is extracted into a `MapLayout` struct that both the egui
  painter and a new `export/vector.rs` consume. New `export/{svg,pdf}.rs`.
- **Algorithms**: SVG is text generation, no dependency. PDF needs a minimal writer (one page, one
  content stream, base-14 fonts, path and text operators), ~400 lines, which the no-new-dependencies
  rule requires; Spanish accents are Latin-1 so base-14 covers the glyph set.
- **Acceptance tests**: a fixture plasmid with 5 features exports SVG that parses as XML, contains
  every feature name and whose `viewBox` matches the layout bounds; the PDF starts `%PDF-`, ends
  `%%EOF`, page box matches. Golden-file test on `MapLayout`, not on rendered bytes.
- **Risks**: the `mapview.rs` split is the real work. Extract geometry with *no* numeric change first,
  snapshot-clean, then add the writers.
- **Left out**: EMF; vector export of the sequence view, alignments or AB1 traces (SnapGene tells
  users to print to PDF for those); embedded fonts; CMYK.

## Phase 9 — Translation, reverse translation and codon tools (M)

> **Status (2026-12-18): done in reduced form** — see `docs/phase9-translation-spec.md`. Shipped: 1/3/6 reading
> frames drawn in the sequence view (display panel; not persisted in `.grsx`), Actions → "Make protein document",
> "Reverse translate…" (most frequent / random / degenerate; L, R, S warn), "Modify codons…" (rare only / all to top)
> and silent site add/remove (windows of up to 3 codons, local check only), all edits through `History`.
> **Deviations:** codon usage tables are stored in `settings.json` (`codon_tables`, max 8, tolerant importer for
> Kazusa/TSV/CSV/JSON), not `codon_usage/<name>.json`; no tables are shipped. **Deferred:** computing a table from
> the user's CDS, protein document from a reverse-strand selection, frames on protein documents.
> Known limit resolved in Phase 11: `draw_frames` now translates only the visible window.

Closes G10 and the two remaining PCR-and-Mutagenesis items.

- **Goal**: the protein side of the app, and codon-level editing.
- **User flow**: a "Translation" panel on the Sequence tab with 1 / 3 / 6 frame modes over the whole
  sequence or the selection; Actions → "Make protein document"; Actions → "Reverse translate…"
  (random / most-frequent / degenerate); Actions → "Modify codons…" on a CDS (replace rare, replace
  non-preferred); Actions → "Add or remove a restriction site silently…".
- **Data model**: codon usage tables are user data: `assets/` ships none, and tables import into the
  settings directory as `codon_usage/<name>.json` (`{codon: count}`). `DocumentData` unchanged.
  `.grsx`: unchanged.
- **Modules**: new `analysis/{codon_usage,reverse_translate,silent}.rs`; `ui/{sequence_page,
  display_panel,commands}.rs`; new `ui/codon_tools.rs`.
- **Algorithms**: frames reuse `genetic_code::CODES` and `analysis/codons.rs`. Reverse translate: most
  frequent codon, a random one weighted by frequency, or the minimal IUPAC degenerate codon (Leu, Arg
  and Ser have no unambiguous degenerate codon — report that, do not pick). Rare-codon replacement =
  relative synonymous codon usage below a threshold, or always the top codon. Silent site engineering
  = enumerate synonymous substitutions in a window over the CDS, test whether the target site appears
  or disappears with the translation unchanged, rank by number of changed bases.
- **Acceptance tests**: six-frame translation of a 30 bp sequence matches hand-computed strings in all
  six frames, reverse frames in the right direction. Reverse translating `MW` with a table topped by
  `ATG`/`TGG` gives `ATGTGG`. Degenerate mode for `L` reports the ambiguity. Silent insertion of an
  EcoRI site returns a change whose translation equals the original, or an empty list when unreachable.
- **Risks**: codon-usage advice is easy to over-trust; the UI must name the table and repeat
  SnapGene's own warning that most downloaded tables are unsuitable.
- **Left out**: shipped tables for any organism; whole-gene optimisation objectives (GC content, mRNA
  structure, repeats, batch site avoidance); "design a synthetic construct".

## Phase 10 — ssDNA / ssRNA secondary structure (L)

> **Status (2026-12-18): done in reduced form** — see `docs/phase10-structure-spec.md`. Shipped: `analysis/fold.rs`
> (Zuker MFE, same energy model as `oligo.rs::hairpin`, i32 0.01 kcal/mol, 1 M Na+, temperature adjustable),
> alternatives by helix exclusion (max 10, 5 kcal/mol window, only up to 600 nt: 1000 nt took 23 s in release),
> background job with cancel (3000 nt MFE = 18.6 s release), "Structure" tab (hidden until used) with arc diagram,
> dot-bracket and an always-visible "estimate" label. DNA only; a selection or the whole sequence is folded.
> **Unverified data:** DNA bulge / internal-loop tables and the 0.3·|A−B| asymmetry are verified against SantaLucia & Hicks 2004
> (Table 4, Eq. 12); the DNA multiloop stays `UNVERIFIED` (the paper says multiloops are its least verified parameters), flagged in code and UI. **Blocked (T76):** RNA is refused
> with a named reason until the owner supplies a published RNA parameter set. No salt correction, no pseudoknots.

- **Goal**: fold a single-stranded sequence or an oligo and show the structure.
- **User flow**: on an RNA or single-stranded DNA document under 3000 nt (SnapGene's own limit), a
  "Structure" tab listing the top structures by free energy, with a dot-plot or arc diagram and a
  temperature/salt parameter box.
- **Data model**: results are derived, never persisted. `.grsx`: unchanged.
- **Modules**: new `analysis/fold.rs`; new `ui/structure_page.rs`; run through the existing
  `ui/job.rs` background machinery with the same cell-budget refusal pattern.
- **Algorithms**: Zuker-style MFE folding with nearest-neighbour stacking, hairpin/bulge/internal-loop
  penalties and Jacobson-Stockmayer extrapolation — the same parameter families `analysis/oligo.rs`
  already uses for hairpins. O(n³) time, O(n²) memory: 9 M cells at 3000 nt, so the budget check is
  mandatory. Suboptimals by traceback within ΔΔG of the MFE, capped at 10. Arc diagram, not SnapGene's
  polymer layout — far less code for the same information.
- **Acceptance tests**: `GGGGAAAACCCC` folds to the expected 4 bp stem with a ΔG within 0.1 kcal/mol
  of `analysis/oligo.rs::hairpin` for the same stem (the two must not disagree). A sequence with no
  complementary pair folds open at ΔG 0. Folding is refused above 3000 nt with a named limit.
- **Risks**: the one phase where materially wrong thermodynamics is likely and users will compare
  against ViennaRNA/mfold. Label every number an estimate and publish the parameter set, as G1 did.
- **Status**: done, reduced form. RNA is folded with a reduced Turner 2004 model (NNDB, 37 °C only, G·U pairs allowed; see `docs/phase10-rna-spec.md`). RNA multiloop a and c are verified against the NNDB table (average-asymmetry and strain terms omitted); 1x1/1x2 internal loops use the generic value; no terminal mismatches, dangling ends or special loops. RNA at 600 nt with alternatives took 13.4 s (release), so the alternatives limit is per species: 600 nt DNA, 400 nt RNA (cubic-scaling estimate, ~4 s, not re-measured).
- **Left out**: pseudoknots, multibranch-loop optimisation beyond a linear penalty, partition function
  and base-pair probabilities (so no confidence colouring), DNA:RNA hybrids, ViennaRNA parity.

## Phase 11 — Large sequences (XL)

> **Status (2026-12-18): done in reduced form** — see `docs/phase11-large-sequences-spec.md` ("Medidas antes/después").
> Shipped: `frame_letters` computed per visible window (T81), status bar GC/selection without copying the span
> (T82), ORF prediction and restriction analysis off above `AUTO_DIGEST_LIMIT` = 1 Mbp, with the limit named in the
> display panel and the Enzymes page (T85). Release, no-GPU harness (lower bound), 20 Mbp / 0-10 000 features:
>
> | Metric | Before | After |
> |---|---|---|
> | 6 frames, 1 frame draw | 459-634 ms | 2.8-3.4 ms |
> | select all, 1 frame | 29-31 ms | 10-19 ms |
> | scroll frame (median) | 3.1-3.6 ms | 3.1-3.6 ms |
> | is_dirty | 1.4-1.6 ms | unchanged |
> | edit 1 base + frame | 24-43 ms | unchanged |
> | find 8 nt | 138 ms | unchanged (UI thread) |
>
> At 50 Mbp: 6 frames 1.63 s -> 7 ms, select all 60-68 ms -> 27-34 ms, scroll median 7-8 ms.
> **f32 ceiling (analytic estimate, not measured)**: `Metrics::block_top` is f32, exact to 2^24 = 16.7 M px;
> with ~100 bases per line and `block_h` ~80 px (assumed) that is ~21 Mbp at 1 px precision, ~9 Mbp with 6 frames;
> 50 Mbp (40 M px) is already in 4 px steps. Not fixed.
> **Cut, and why**: digest/ORF windowing (the digest is simply off above 1 Mbp: `rebuild` at 1 Mbp takes
> 13-34 ms, so no window cache was needed); the feature interval index (10 000 features cost < 4 ms per frame);
> `display_sequence` stays a clone, not a view (the edit + frame at 20 Mbp is 24-48 ms and at 50 Mbp 106-137 ms,
> acceptable); T83 (cached `is_dirty`) and T84 (`rebuild_display` without reassigning) dropped on the data:
> `is_dirty` 1.6 ms at 20 Mbp, edit + frame 43 ms. Target stays well under 100 Mbp: the measured limits are the
> f32 coordinates and the 8 nt search on the UI thread (353 ms at 50 Mbp).

- **Goal**: open and browse a chromosome without the app becoming unusable.
- **User flow**: unchanged; what changes is that it does not freeze. Operations that cannot scale
  (whole-sequence digest, ORF scan) become explicit, cancellable, windowed jobs.
- **Data model**: `DocumentDerived` stops holding whole-sequence products.
  `display_sequence: Arc<Sequence>` (a full clone per annotation change, `ui/seqview.rs:209`) becomes
  a view over the stored residues plus an overlay of predicted features; `digest` becomes a cache
  keyed by visible window; features move to an interval index (sorted by start + a max-end array,
  not a new crate). `.grsx`: unchanged — this is all derived state.
- **Modules**: `ui/seqview.rs` (`DocumentDerived`, `rebuild_display`, `schedule_analysis`),
  `analysis/restriction.rs` (windowed `analyse`), `analysis/orf.rs`, `analysis/layout.rs`,
  `ui/{sequence_viewer,mapview,features_page}.rs`.
- **Algorithms**: window = visible bases ± margin; digest and ORF scans run on the window only, the
  map drawing a density summary instead of individual sites when zoomed out. Feature queries go
  through the interval index. Edits invalidate only the affected window.
- **Acceptance tests**: a 50 Mbp synthetic sequence opens, scrolls and selects within a measured frame
  budget; the digest of a 10 kb window matches today's whole-sequence digest restricted to that
  window, exactly; an edit at base 1 does not recompute the far end (assert the cache key, not timing).
- **Risks**: the biggest refactor here and it touches every view. Start it only when a user actually
  opens more than a few Mbp; otherwise it is speculative work against a structure Phases 0-5 are still
  changing. Target 100 Mbp, not SnapGene's 1 Gbp.
- **Left out**: SnapGene's 4 GB / 1 Gbp ceilings; memory-mapped storage; multi-threaded digest.

## Phase 12 — Small items without a phase of their own (S each)

> **Status (2026-12-18): done except gel markers** — see `docs/phase12-small-items-spec.md`.
> Shipped: anneal two oligos (`analysis/cloning/anneal_oligos.rs`, dialog, overhangs as `misc_feature`s: documents store
> both strands as one sequence), primer search (`Mode::Primer`, button only when the document has primers), custom feature
> types (Settings → Feature types, in `settings.json`, max 32, names <= 15 chars), colour schemes for bases/residues
> (Display panel, not persisted), CI matrix Linux/Windows/macOS with the wgpu snapshot tests in a separate non-blocking
> Linux job (**not yet run on GitHub**: the old CI failed at the Test step, cause unverified).
> **Gel markers: unchanged.** No manufacturer band sizes could be verified (NEB returned 403), and the six existing
> ladders cite no source. To add one, the owner supplies the datasheet URL/catalogue number; each ladder then gets a
> `// fuente: <fabricante> <catálogo>, <URL>, consultado <fecha>` comment. `ladder_bands_strictly_decrease` guards the data.
> **Snapshots:** the 9 that fail on this machine (`common_features` x3, `gc_panel` x2, `new_sequence` dark, `primers_tab`
> x2, `search_compact` light) depend on the machine/wgpu adapter. Not regenerated. Owner command:
> `UPDATE_SNAPSHOTS=1 nice cargo test -j2 ui::app::ui_tests -- --test-threads=2`. Snapshots regenerated on purpose in
> phases 9-12 because the UI changed: `display_panel_compact_light_600x400`, `settings_general_light_900x600`,
> `settings_primers_dark_900x600`, `settings_primers_es_light_600x400`.

Each is independent, needs no Phase 0-5 work, and can be picked up between larger phases.

- **Anneal two oligos** — Actions → "Anneal oligos…": two primers (or typed sequences) → duplex document
  with 5′/3′ overhangs computed from the offset. Reuses `analysis/anneal.rs`. Test: `GATCC` + `GATCC`
  rev-comp offset by 4 gives a 4 nt overhang on each end. Needs the Phase 0 `top`/`bottom` fields to
  *store* overhangs; until then emit the blunt core plus a warning.
- **Search primers** — add `Mode::Primer` to `analysis/search.rs` (both strands, name and sequence).
  Test: a primer found at its own binding site and by name.
- **Custom feature types** — let the user add a type name + colour; persisted in `ui/settings.rs`, not
  `.grsx` (unknown types already round-trip as strings through GenBank). Test: a custom type survives
  restart and exports under its own key.
- **Colour-code sequences** — per-residue schemes (nucleotide, hydrophobicity, charge) as a display
  option in `display_panel.rs`; no model change. Snapshot test per scheme.
- **More gel markers** — extend `analysis/gel.rs` ladders from supplier-published band sizes, citing the
  source per ladder.
- **Windows / macOS CI** — add the two OS targets to `.github/workflows`; the only known risk is
  `wgpu` snapshot tests, which are already machine-dependent (9 fail locally on Linux today), so run
  snapshots on one pinned runner and the rest on all three.
- **Snapshot hygiene** — the 9 failing UI snapshots (`common_features`, `gc_panel`, `new_sequence`,
  `primers_tab`, `search_compact`) must be reviewed and regenerated before any phase relies on
  "snapshot churn should be zero" as an acceptance check.

## Open questions for the owner

1. REBASE licence (Phase 6): ask NEB, or commit to the hand-curated supplier tables?
2. Binary import formats (Phase 7): are there real sample files for any of Clone Manager, Vector NTI,
   MacVector? Without samples those three are dropped.
3. Spliced cDNA-to-genome alignment: wanted at all? It is L-sized and used by few cloning workflows.
4. Phase 11 (large sequences): answered by the measurements. Browsing, selecting and 6-frame view are fluid up to 50 Mbp (frames < 10 ms in the no-GPU harness), so it did not need the full refactor. What remains: digest/ORF off above 1 Mbp, f32 position precision from ~20 Mbp, 8 nt search on the UI thread (353 ms at 50 Mbp). Still open for the owner: does anyone need digest or ORFs on a chromosome? If so, that is the windowed-job work that was left out.

## Deliberately not planned

- External aligners (Clustal Omega, MAFFT, MUSCLE, T-Coffee) and CAP3: they are separate binaries, not
  code this app can contain. GenoTools keeps its own pairwise/progressive MSA and says which algorithm
  it is. Contig assembly of ≥ 3 reads (G5) stays as an in-house heuristic.
- Viewer mode / licence activation: the whole app is free.
- SnapGene's project-folder manager: the OS file manager plus `.grsx` sessions already cover it.
  Collections (Phase 5) are the part worth having.
- Ribosomal slippage and SnapGene's translation-numbering options: niche; revisit if asked.
- Supercoiled plasmid mobility on the gel: deliberately refused in batch F2 and still refused.

## Recommended first three work items

1. **Phase 0, the selection span** — replace `(anchor, head)` with an origin-aware `Span` and fix
   every call site, with no other behaviour change. It unblocks every cloning phase, it is the one
   item that gets harder the longer the UI grows, and it should move no snapshot.
2. **Phase 0, feature create-from-selection and delete** (plus set origin / reverse complement) — the
   smallest genuinely user-visible win in the roadmap, lands on top of item 1, and makes every later
   phase testable by hand.
3. **Phase 1, the ends model and restriction-ligation** — the first complete cloning flow, the owner's
   own phase 6, and the thing that turns the existing digest and PCR engines into a workflow instead
   of two read-only analyses.

## Revisión final de paridad (2026-12-18)

Informe completo en `docs/snapgene-parity-review.md`. Mejoras aplicadas tras la revisión: atajos de edición fuera de la
pestaña Secuencia, Ctrl+1..6 para las vistas, menú Ayuda (atajos y Acerca de), isoesquizómeros calculados, "Verificar
contra esta construcción" en la comparación de lecturas, avisos de los límites de la búsqueda de proteína y del Newick,
y primers automáticos para la clonación por restricción. Siguen fuera, con su motivo en el informe: marcadores de gel,
multibucle de ADN sin verificar y multibucle de ARN sin asimetría ni strain (ARN en modelo reducido), proveedores/bloqueo real por metilación, importadores binarios, PDF/impresión,
collections, colores de historial, cDNA a cromosoma y accesibilidad de los lienzos.
