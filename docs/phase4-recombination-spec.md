# Phase 4 spec: Gateway, TA/GC, TOPO (recombination & overhang chemistries)

Architect's plan (Opus), verified against the shipped code on 2026-12-12. Tasks T31-T36 run strictly in
order; each ends with `nice cargo test -j2 -- --test-threads=2` green except the 9 known wgpu snapshot
failures in `ui::app::ui_tests`. Builds always `-j2`; `rustfmt --edition 2024 <file>` on edited files only.
All visible text via `tr!`/`trf!`; att-site names, overhangs, `CACC` and fingerprints stay untranslated. Any
cache holding translated text also holds `crate::i18n::Lang`.

## Facts checked in the code

- `End::{Blunt,Five,Three}` + `DsFragment{residues,top,bottom,parent_start,features,left/right_enzyme,
  left/right_forward}`; `five_end`/`three_end` derive the overhang from the two strand ranges,
  `top_residues()` INCLUDES the 3'/5' overhang on the right and EXCLUDES the left one (verified by
  `product_length_is_the_sum_of_top_strands`): `a.top_residues() + b.top_residues()` writes each junction
  overhang exactly once. Phase 4 reuses this unchanged.
- `ligate::compatible(left_3prime, right_5prime)` already accepts 1-nt `Three` pairs (`Three("T")` vs
  `Three("A")`: `a == revcomp(b)`) and n-nt `Five` pairs. No change.
- `restriction_clone::{canonical_fingerprint, shifted, oriented, enzyme_names}` are `pub(super)`: reuse
  all four; `Junction` is `pub`.
- `CloningProvenance.protocol: Option<String>` is additive and already shipped (`GOLDEN_GATE`); report.rs
  has a single `Provenance::Cloning` arm that already matches on `protocol.as_deref()`. No `.grsx` or
  `SESSION_FORMAT_VERSION` change. The parts table prints `part.enzymes.join(", ")`: an empty vec renders an
  empty cell, which is what these chemistries want.
- Wiring template (copy, don't abstract): commands.rs (`OpenGoldenGate` sites), home.rs, app/layout.rs,
  app.rs field, app/jobs.rs `golden_gate_dialog`, `ui/golden_gate_page.rs` (MODAL_ID_SALT, footer-height
  reservation, retain_candidates, cached_result, create_blocker, `context.run_ui` + `visible_text` tests).
- `assets/features/common_features.json` is loaded with `include_str!`: same mechanism for the att table.

## Decisions

1. **No digest in Phase 4.** TA/GC and TOPO take two LINEAR documents (circular input refused with a reason)
   and synthesise the ends the chemistry provides. `shortcut: the linear vector document is the duplex
   WITHOUT its single 3' tail and without the directional 4-nt overhang; GenoTools adds them. Upgrade when
   the vector can be linearised inside the app (Phase 6).` The junction text is shown in the dialog so the
   user can check the convention. Out of scope: cutting/A-tailing the vector in-app, polymerase-dependent
   A-tailing, dephosphorylation, topoisomerase kinetics.
2. **Two engine modules**: `analysis/cloning/overhang_clone.rs` (TA, GC and the three TOPO variants, held in
   one explicit `Chemistry` enum) and `analysis/cloning/gateway.rs`. Rules stay separate and named.
3. **One `ui/recombination_page.rs` with a mode selector** (Gateway / TA-GC / TOPO), one ACTIONS_MENU entry,
   one HomeAction, one dialog fn. Each mode prints its own rules and its own "Not covered" line.
4. **Gateway needs no vendor sequence data for geometry.** Sites are located by (a) feature names matching
   `^att[BPLR][1-4]$` (case-insensitive) and (b) exact match, both strands, circular-aware, against the
   bundled table. The crossover point is the longest common substring of the two recombining sites (the
   shared core), required `>= MIN_CORE = 7` and unique inside both sites, else refused. A missing/empty att
   table degrades to "annotate your att sites", never to wrong sequences.
5. **att sequences: NONE ARE VERIFIED. `assets/cloning/att_sites.json` ships with the schema below and ONLY
   entries the implementer can verify against a primary published source, each carrying its `source`
   citation; anything not verifiable is left OUT, never guessed.** An empty `"sites": []` is an acceptable
   shipping state; the UI then says sites come from annotations. Test fixtures use synthetic 15-bp cores
   named `PLACEHOLDER_CORE_1/2` with a comment forbidding their use as real data. Only numbers 1..=4.
6. **Gateway ships one insert per reaction** (exactly two att sites per partner). MultiSite (3-4 sites) and
   BP+LR in one step are out of scope: a deliberate reduction from the roadmap (needs the owner's nod
   before T33).
7. TA/GC and TOPO-TA/TOPO-blunt always emit BOTH orientations (deduped by `canonical_fingerprint`, so a
   palindromic insert gives one) and every product carries the orientation warning. Directional TOPO emits
   one.

## Types and signatures

```rust
// analysis/cloning/overhang_clone.rs (new)
pub const DIRECTIONAL_PREFIX: &str = "CACC"; // vector's 4-nt 5' overhang is revcomp(CACC) = "GGTG";
// vendor literature writes it "GTGG" (same strand, 3'->5'). Derive it, never hard-code it.
pub enum Chemistry { Ta, Gc, TopoTa, TopoDirectional, TopoBlunt }
impl Chemistry { pub fn label(&self) -> String; pub fn protocol(&self) -> &'static str;
                 fn tails(&self) -> Option<(char, char)>; } // (vector 3' base, insert 3' base): Ta/TopoTa ('T','A'), Gc ('G','C')
pub struct OverhangProduct { pub residues: String, pub features: Vec<Feature>,
    pub orientation: Orientation, pub junctions: Vec<Junction>, pub warnings: Vec<String>, pub fingerprint: String }
#[derive(Default)]
pub struct OverhangResult { pub products: Vec<OverhangProduct>, pub warnings: Vec<String>,
    pub refusal: Option<String> }           // refusal => products empty
pub fn overhang_clone(vector: &Sequence, insert: &Sequence, chem: Chemistry) -> OverhangResult;
pub fn overhang_provenance(vector: &Sequence, insert: &Sequence, chem: Chemistry, p: &OverhangProduct) -> CloningProvenance;
pub fn product_document(chem: Chemistry, p: &OverhangProduct, prov: CloningProvenance, name: String) -> DocumentData;
fn tailed(seq: &Sequence, tail: char) -> DsFragment; // residues = complement(tail) + seq + tail, top = 1..n+1, bottom = 0..n
fn blunt(seq: &Sequence) -> DsFragment;              // top = bottom = 0..n
fn five_overhang_insert(seq: &Sequence, n: usize) -> DsFragment; // top = 0..m, bottom = n..m
```
`tailed` gives `five_end() == three_end() == Three(tail)`: assert that first. Product = `v.top_residues() +
i.top_residues()` after `compatible(v.three_end(), i.five_end())` and `compatible(i.three_end(),
v.five_end())`, exactly as `restriction_clone`; features via `shifted`. Directional TOPO: vector = `blunt`,
insert = `five_overhang_insert(insert, 4)`, so `CACC` appears once and the product is `V + I`; frame note
when `insert.residues[4..7]` is `ATG`.

```rust
// analysis/cloning/gateway.rs (new)
pub const MIN_CORE: usize = 7;
pub enum AttKind { B, P, L, R }
pub struct AttSite { pub kind: AttKind, pub number: u8, pub range: Range<usize>, pub strand: Strand, pub name: String }
pub enum Reaction { Bp, Lr }
impl Reaction { pub fn clone_kind(&self) -> AttKind;      // Bp -> L, Lr -> B
                pub fn byproduct_kind(&self) -> AttKind;  // Bp -> R, Lr -> P
                pub fn protocol(&self) -> &'static str; }
pub struct GatewayProduct { pub residues: String, pub features: Vec<Feature>, pub topology: Topology,
    pub byproduct: bool, pub sites: Vec<(AttKind, u8)>, pub insert_orientation: Orientation, pub fingerprint: String }
#[derive(Default)]
pub struct GatewayResult { pub reaction: Option<Reaction>, pub vector_sites: Vec<AttSite>,
    pub insert_sites: Vec<AttSite>, pub products: Vec<GatewayProduct>, // [clone, byproduct]
    pub warnings: Vec<String>, pub refusal: Option<String> }
pub fn att_sites(seq: &Sequence) -> Vec<AttSite>;       // annotations first, then the bundled table
pub fn gateway(vector: &Sequence, insert: &Sequence) -> GatewayResult; // reaction inferred from the kinds
pub fn gateway_provenance(vector: &Sequence, insert: &Sequence, r: Reaction, p: &GatewayProduct) -> CloningProvenance;
pub fn product_document(r: Reaction, p: &GatewayProduct, prov: CloningProvenance, name: String) -> DocumentData;
fn shared_core(a: &str, b: &str) -> Option<Range<usize>>; // longest common substring, >= MIN_CORE, unique in both
```
**Recombination (arm swap).** Vector (circular) = `A1 [cassette] A2 [backbone]`; insert source =
`D1 [insert] D2`. Pair by number (`A1<->D1`, `A2<->D2`); each pair's core comes from `shared_core`. Then
`clone = core1 + <donor D1.core_end .. D2.core_start> + core2 + <vector A2.core_end .. A1.core_start (through
the backbone, wrapping)>`, always Circular, carrying `clone_kind` sites (attL1/attL2 for BP) as new features;
`byproduct = core1 + <vector A1.core_end .. A2.core_start> + core2 + <donor D2.core_end .. D1.core_start>`,
with `byproduct_kind` sites; Circular iff the donor is circular, else Linear (BP against a linear attB PCR
product gives the linear attR1-ccdB-attR2 by-product, pinned by a test). If the insert's sites are on
`Strand::Reverse`, work on the revcomp of the donor and record `Orientation::Reverse`.
**Refusals** (first wins, each naming the offending sites): vector not circular; a partner with more or fewer
than 2 att sites of one kind, or more than one att pair (e.g. two attP pairs -> `trf!("\"{}\" carries {} att
pairs; Gateway needs exactly one", ...)`); kinds that do not form BxP or LxR; numbers that do not match across
partners; number outside 1-4; no unique shared core of at least MIN_CORE bp.

```json
// assets/cloning/att_sites.json (include_str!, parsed once into a OnceLock)
{ "note": "Written in-house from published sequences; every entry cites its source. Never guess an entry.",
  "sites": [ { "name": "attB1", "kind": "B", "number": 1, "sequence": "...", "source": "<citation>" } ] }
```

## Provenance, report, wiring

- model/provenance.rs: consts next to `GOLDEN_GATE`: `GATEWAY_BP = "gateway_bp"`, `GATEWAY_LR = "gateway_lr"`,
  `TA_GC = "ta_gc"`, `TOPO_TA = "topo_ta"`, `TOPO_DIRECTIONAL = "topo_directional"`,
  `TOPO_BLUNT = "topo_blunt"`. No struct change.
- Both engines fill `CloningProvenance` like `cloning_provenance`: `enzymes: Vec::new()`, `fragment_start/len`
  = the segment taken from each partner, `orientation` from the product, `junctions` = `JunctionRef {
  position, end: "attL1" / "3' T" / "5' CACC", enzymes: "-/-" }`, `dropped_features` = features of either
  input outside the kept segment.
- report.rs: more arms in the existing `match cloning.protocol.as_deref()`, e.g. `Some(GATEWAY_BP) =>
  tr!("- Method: Gateway BP recombination\n", "- Método: recombinación Gateway BP\n")`, `Some(TOPO_DIRECTIONAL)
  => tr!("- Method: directional TOPO cloning\n", "- Método: clonación TOPO direccional\n")`; nothing else.
- ui/commands.rs: `OpenRecombination` right after `OpenGoldenGate` (ACTIONS_MENU only, no toolbar, no
  shortcut), label `tr!("Gateway, TA/GC, TOPO…", "Gateway, TA/GC, TOPO…")`, `icons::enzymes()` reused,
  enabled `st.sequence_docs >= 2`; `HomeAction::OpenRecombination`; home.rs; app/layout.rs arm ->
  `self.recombination.open()`; app.rs field; app/jobs.rs `recombination_dialog` copied from
  `golden_gate_dialog`, notice `tr!("Recombination product opened in a new tab.", "Producto de recombinación
  abierto en una pestaña nueva.")`.
- ui/recombination_page.rs: `MODAL_ID_SALT = "genotools.recombination.modal"`.
  ```rust
  pub(crate) enum Mode { Gateway, TaGc, Topo }
  pub(crate) struct RecombinationState { pub open: bool, mode: Mode, chemistry: Chemistry,
      vector: Option<DocId>, insert: Option<DocId>, picked: usize, name: String,
      create_error: Option<String>, cache: Option<(RecombinationKey, Arc<Outcome>)> }
  pub(crate) enum RecombinationAction { Create(Box<DocumentData>) }
  pub(crate) fn show(ctx: &egui::Context, candidates: &[assembly_page::Candidate<'_>],
                     state: &mut RecombinationState) -> Option<RecombinationAction>;
  ```
  `RecombinationKey { mode, chemistry, vector: (DocId,u64), insert: (DocId,u64), lang }`; `Outcome` is an
  enum over the two result types. Body: three `selectable_value` mode tabs; vector + insert combos; per mode a
  rules paragraph and (TOPO) a variant radio, (TA/GC) a T/G radio; then either the refusal in muted colour
  or a radio list of products (`picked`) showing length, topology, orientation, flanking site names and the
  junction text, plus warnings; footer = name field + "Create product" gated by a `create_blocker`-style
  first-reason fn. "Not covered" lines: Gateway — "MultiSite (3-4 sites), BP+LR in one step, vendor vector
  catalogues; att sites B1-B4 only, read from annotations or the bundled table"; TA/GC — "the vector is
  assumed already linear and untailed; no A-tailing prediction"; TOPO — "Cre/loxP variants, topoisomerase
  kinetics". No new snapshot test.

## Tasks and exact test names

| T | Files | Tests |
|---|---|---|
| T31 TA/GC engine | new analysis/cloning/overhang_clone.rs (+mod.rs) | `tailed_ends_are_single_base_three_prime`, `ta_cloning_gives_exactly_two_oriented_products`, `both_ta_products_carry_the_orientation_warning`, `ta_product_length_adds_the_two_tails`, `gc_cloning_uses_g_and_c_tails`, `a_palindromic_insert_dedups_to_one_product`, `a_circular_input_is_refused_with_a_reason`, `features_of_both_parts_are_carried` |
| T32 TOPO variants | analysis/cloning/overhang_clone.rs | `directional_topo_without_cacc_is_refused_with_the_cacc_message`, `directional_topo_with_cacc_gives_one_product_in_frame`, `directional_topo_keeps_the_cacc_exactly_once`, `the_directional_overhang_is_derived_from_cacc`, `blunt_topo_gives_both_orientations`, `topo_ta_matches_ta_cloning_geometry`, `each_chemistry_reports_its_own_protocol` |
| T33 att location | new analysis/cloning/gateway.rs, new assets/cloning/att_sites.json | `the_bundled_att_table_parses`, `att_sites_are_read_from_feature_names`, `att_sites_from_the_bundled_table_match_both_strands` (skipped-with-assert when the table is empty), `att_numbers_outside_one_to_four_are_ignored`, `a_document_without_att_sites_is_refused`, `shared_core_finds_the_crossover`, `too_short_or_repeated_a_core_is_refused` |
| T34 BP/LR | analysis/cloning/gateway.rs | `pdonr_times_attb_pcr_gives_an_attl_entry_clone_and_a_linear_byproduct`, `the_entry_clone_keeps_the_insert_orientation`, `a_reverse_annotated_insert_still_recombines`, `attl_times_attr_gives_an_attb_clone_and_an_attp_byproduct`, `lr_products_are_both_circular`, `a_vector_with_two_att_pairs_is_refused_with_the_reason`, `mismatched_att_numbers_are_refused`, `attb_times_attl_is_refused`, `a_linear_vector_is_refused` |
| T35 provenance + report | model/provenance.rs, report.rs, session/tests.rs | `gateway_provenance_round_trips_through_json`, `overhang_provenance_round_trips_through_json`, `report_names_each_recombination_protocol`, `parts_without_enzymes_render_an_empty_column`, `session_round_trips_a_gateway_product`; existing cloning provenance/report tests stay green |
| T36 UI + wiring | new ui/recombination_page.rs; ui/{mod,commands,home}.rs, ui/app.rs, ui/app/{layout,jobs}.rs | `modal_lists_the_three_modes`, `modal_keeps_a_stable_area_across_frames`, `create_is_blocked_until_a_product_is_picked`, `directional_topo_shows_the_cacc_refusal`, `gateway_lists_the_clone_and_the_byproduct`, `ta_mode_shows_both_orientations_and_the_warning`, `recombination_switches_to_spanish`; existing `commands::tests::{menu_labels_are_unique,menu_shortcuts_are_unique}` stay green |

## Fixtures (in code, `fn dna(name, residues, circular)` per module)

- TA/GC/TOPO: vector = 60 bp linear filler with features `ori` (inside) and `edge` (touching the last base,
  to exercise `shifted`'s drop); insert = 30 bp linear with feature `cds`; directional insert =
  `"CACCATG" + 24 bp payload`; a `CACCATG`-less copy for the refusal; a palindromic insert for the dedup test.
- Gateway: `const PLACEHOLDER_CORE_1/2: &str` = two distinct synthetic 15-bp strings (**comment: synthetic,
  not real att sequences, never copy into att_sites.json**). Site = `left_arm(5) + core + right_arm(5)`, arms
  distinct per kind so the hybrids are checkable. pDONR fixture = circular `attP1 + "CCDB"*n + attP2 +
  backbone(30)` with features `attP1`,`attP2`,`ccdB`; PCR product = linear `flank(6) + attB1 + insert(21,
  feature "gene") + attB2 + flank(6)`; LR fixture = circular entry clone (attL1/attL2) x circular destination
  (attR1/attR2); the two-pair fixture = the pDONR with a second attP1/attP2 pair in the backbone. Assert
  product residues by building the expected string from the same arm/core constants, not by eyeballing lengths.

## Risks

- att sequences are the one thing that can silently be wrong: if no published source can be cited for an
  entry, leave it out; "sites come from your annotations" is the shipping behaviour. A wrong table is worse
  than none.
- The directional overhang's strand convention (`CACC` vs vendor "GTGG") is the classic sign error;
  `the_directional_overhang_is_derived_from_cacc` pins it through `ligate::compatible`.
- The "linear vector without its tail" convention is a real assumption about user input; it is a `shortcut:`
  comment, a UI line and the shown junction text, not a silent rule.
- `shared_core` by longest common substring can latch onto a repeat; require uniqueness in both, else refuse.
- Which hybrid lands on which product (attL with the insert, attR with the cassette) is easy to swap; the BP
  and LR tests are the guards, and the by-product topology rule (circular iff the donor is circular) is the
  second.
- Scope reduction vs the roadmap: one insert per Gateway reaction (no MultiSite, no BP+LR in one step).

## Manual verification before calling Phase 4 done

Open a circular pDONR-like file plus a linear attB-flanked product; Actions -> "Gateway, TA/GC, TOPO…":
Gateway mode names the reaction (BP), lists the attL1/attL2 entry clone (circular) and the linear attR
by-product, and the insert's orientation; Create opens a tab whose report says "Method: Gateway BP
recombination" with att features annotated; duplicating the att pair in the vector makes the dialog refuse
with the pair count. TA/GC mode on two linear documents shows two products, both warned, junction text
showing the T/A pair. TOPO: directional without `CACC` refuses with the CACC message, with `CACCATG` gives
one product with `CACCATG` at the junction once; TA and blunt give two products each. Products survive
`.grsx` save + reload; Phase 1 and Phase 3 products still load with their old reports; language switch
leaks no English.
