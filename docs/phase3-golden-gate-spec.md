# Phase 3 spec: Golden Gate (Type IIS assembly)

Architect's plan (Opus), verified against the code on 2026-12-12. Tasks T26-T30 run strictly in order; each
ends with `nice cargo test -j2 -- --test-threads=2` green except the 9 known wgpu snapshot failures in
`ui::app::ui_tests`. Builds always `-j2`; `rustfmt --edition 2024 <file>` only on edited files. All
user-visible text via `tr!`/`trf!`; enzyme names, residues, overhangs and fingerprints stay untranslated.
Any cache holding translated text also holds `crate::i18n::Lang`.

## Facts checked in the shipped code

- `Enzyme::parse` (analysis/restriction.rs ~131): `"GGTCTC(1/5)"` -> `top = len+1 = 7`, `bottom = len+5 = 11`.
  Caret enzymes satisfy `top + bottom == site.len()`; every `(n/m)` enzyme satisfies
  `top + bottom > site.len()` (n,m >= 0). **That inequality is the Type IIS test: no table change.**
- `scan` (~269): forward site at `s` -> `(tc, bc) = (s+top, s+bottom)`: cuts lie DOWNSTREAM of the site.
  Reverse site at `s` (pattern = revcomp, length m) -> `(s+m-bottom, s+m-top)`: cuts lie UPSTREAM. Holds
  for every `(n/m)` row incl. BtsI/BsrDI `(2/0)` (top=8, bottom=6 -> 3' 2-nt overhang, still downstream).
- `ds_fragments` keeps recognition sites inside fragments and records only `left_enzyme`/`right_enzyme`
  names, not site orientation. Orientation is the one missing bit; everything else (circular wrap, overhang
  sign handling, feature carry-over via `carry_features` + `keeps_feature`, the 16-fragment cap, the "cuts
  closer than the overhang" drop) is reusable as is.
- `CloningProvenance` has no `method` field (the serde tag is `method`). `report.rs` ~317 is the only
  exhaustive `Provenance` arm for Cloning.
- `restriction_clone` privates needed: `canonical_fingerprint`, `shifted`, `oriented` -> make `pub(super)`.
  `Junction` is already pub.

## Decisions

1. **Excision rule (defined by cut geometry).** A forward site's cuts are downstream, so the site lies on
   the LEFT of its own cut; a reverse site's cuts are upstream, so the site lies on the RIGHT of its own
   cut. A fragment is **clean (both sites excised)** iff `left boundary came from a forward site AND right
   boundary came from a reverse site`. Any other combination leaves >= 1 recognition site inside the
   fragment -> **reported, never assembled**. (MoClo wording: `GGTCTCn NNNN payload NNNN nGAGACC` is
   clean.) Invariant under `reverse_complement` (swaps and negates both flags).
2. Reuse `ds_fragments`; the only engine change is plumbing site orientation into `DsFragment`.
3. **One enzyme per reaction**, from non-palindromic Type IIS rows (BsaI, BbsI, BsmBI, SapI, PaqCI, FokI,
   EarI, BsmAI, PleI, MboII, BbvI, BfuAI, BpmI, MmeI, HgaI, BtsI, BsrDI). Palindromic enzymes never yield a
   clean fragment; exclude them from the picker and `enzymes()`.
4. **Orientation per part is enumerated** (`[Forward, Reverse]`, vector pinned Forward). A part stored as its
   reverse complement is the same duplex and must still assemble. Products deduped by `canonical_fingerprint`.
5. Exactly one valid circular order => one product. Zero or more than one => no product + a named warning.
6. Risks are reported, never scored (no fidelity data; MoClo levels and non-IIS variants left out).
7. New `ui/golden_gate_page.rs`, not a mode in `cloning_page` (copy the ~80-line modal skeleton; share only
   `assembly_page::Candidate`).
8. **Provenance marker**: one additive field `#[serde(default, skip_serializing_if = "Option::is_none")] pub
   protocol: Option<String>` on `CloningProvenance` (`Some(GOLDEN_GATE)`; `None` for Phase 1 products ->
   byte-identical JSON for existing products). `pub const GOLDEN_GATE: &str = "golden_gate";`. No
   `SESSION_FORMAT_VERSION` bump.

## Types and signatures

```rust
// analysis/restriction.rs (additive)
impl Enzyme { pub fn type_iis(&self) -> bool { self.top + self.bottom > self.site.len() } }

// analysis/cloning/ends.rs (two additive fields on DsFragment)
pub left_forward: Option<bool>,   // Some(true): the site that made the left cut points right (site left of its cut)
pub right_forward: Option<bool>,  // None on a blunt linear-input end
// reverse_complement: left_forward: self.right_forward.map(|f| !f), right_forward: self.left_forward.map(|f| !f)

// analysis/cloning/fragments.rs: Cut becomes (usize, usize, &'static str, bool); ds_fragments fills the fields.

// analysis/cloning/golden_gate.rs (new)
pub const MAX_PARTS: usize = 9;      // vector + 8 inserts
const MAX_ORDERS: usize = 8;
pub fn enzymes() -> Vec<usize>;      // indices into ENZYMES: type_iis() && !palindromic
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OverhangRef { pub part: usize, pub left: bool, pub overhang: String } // top-strand form
pub enum RiskKind { Duplicate, NearMatch, Palindromic }
pub struct Risk { pub kind: RiskKind, pub ends: Vec<OverhangRef>, pub text: String } // translated
pub struct Product { pub residues: String, pub features: Vec<Feature>,
    pub order: Vec<(usize, Orientation)>,   // circular order starting at the vector (part 0)
    pub junctions: Vec<Junction>, pub fingerprint: String }
pub struct GoldenGateResult { pub overhangs: Vec<OverhangRef>, pub risks: Vec<Risk>,
    pub product: Option<Product>, pub warnings: Vec<String> }
pub fn golden_gate(parts: &[&Sequence], enzyme: usize) -> GoldenGateResult;   // parts[0] = vector
pub fn golden_gate_provenance(parts: &[&Sequence], enzyme: usize, p: &Product) -> CloningProvenance;
pub fn product_document(p: &Product, provenance: CloningProvenance, name: String) -> DocumentData;
// private
fn clean_fragment(seq: &Sequence, enzyme: usize, part: usize, warnings: &mut Vec<String>) -> Option<DsFragment>;
fn top_overhang(left: bool, end: &End) -> String;   // "" if blunt
fn chain(frags: &[DsFragment]) -> Vec<Vec<(usize, Orientation)>>;
```
`top_overhang` = the overhang as written on the TOP strand of the duplex: `(true, Five(s)) => s`,
`(false, Five(s)) => revcomp(s)`, `(true, Three(s)) => revcomp(s)`, `(false, Three(s)) => s`, `Blunt => ""`.
For the BsaI fixture this gives vector `(AATG, CGCT)`, insert 1 `(CGCT, GCTT)` — asserted in a test.

**Engine flow.** `golden_gate`: reject `parts.len() < 2` or `> MAX_PARTS`, or an enzyme not in `enzymes()`
(warning). Per part: `ds_fragments(seq, &[enzyme])`, keep fragments with `left_forward == Some(true) &&
right_forward == Some(false)`; != 1 clean fragment -> warning naming the part ("the Type IIS site in
\"{name}\" would stay in the product" / "no cassette delimited by two sites") and `product: None`.
Overhang table = both ends of every clean fragment in part order. Risks over all `C(2N,2)` end pairs:
`Duplicate` when a top-strand overhang occurs MORE than twice in the pool (exactly twice = a normal
junction), `NearMatch` for two different equal-length overhangs at Hamming distance 1, `Palindromic` for
`s == revcomp(s)` (once per end). Risks never block the product. `chain`: DFS over `(part, orientation)`
with part 0 pinned Forward, edge `i->j` iff `ligate::compatible(&a.three_end(), &b.five_end()).is_ok()`,
Hamiltonian cycles only, dedup by `canonical_fingerprint`, capped at `MAX_ORDERS` (then a warning). Product
top strand = `oriented(frag, o).top_residues()` concatenated in order (each junction overhang appears exactly
once, the Phase 1 invariant); features via `shifted(frag, offset)`; topology Circular; junctions at the
cumulative offsets. Pass `ds_fragments` warnings through into `GoldenGateResult.warnings`.

## Provenance, report, UI wiring

- model/provenance.rs: the `protocol` field + `GOLDEN_GATE` const. `golden_gate_provenance` fills `vector` =
  part 0, `inserts` = parts 1.. in circular order, `enzymes: vec![name]` on every part, `fragment_start/len`
  from the clean fragment, `orientation` from `order`, `dropped_features` as in `cloning_provenance`.
- report.rs (Cloning arm): swap only the method line: `match cloning.protocol.as_deref() { Some(GOLDEN_GATE)
  => tr!("- Method: Golden Gate (Type IIS) cloning\n", "- Método: clonación Golden Gate (Tipo IIS)\n"), _ =>
  <existing line> }`. No new exhaustive match.
- ui/commands.rs: `OpenGoldenGate` after `OpenRestrictionCloning` in `ACTIONS_MENU` (not in TOOLBAR, no
  shortcut), label `tr!("Golden Gate…", "Golden Gate…")`, `icons::enzymes()`, enabled `st.sequence_docs >= 2`,
  `HomeAction::OpenGoldenGate`; ui/home.rs; ui/app/layout.rs arm -> `self.golden_gate.open()`; ui/app.rs
  field; ui/app/jobs.rs `golden_gate_dialog` copied from `cloning_dialog` (tab push + notice
  `tr!("Golden Gate product opened in a new tab.", "Producto Golden Gate abierto en una pestaña nueva.")`).
- ui/golden_gate_page.rs: `MODAL_ID_SALT = "genotools.golden-gate.modal"`, footer-height reservation,
  `retain_candidates`, cache keyed by `GoldenGateKey { enzyme, parts: Vec<(DocId, u64)>, lang }`.
  ```rust
  pub(crate) struct GoldenGateState { pub open: bool, enzyme: usize, vector: Option<DocId>,
      inserts: Vec<DocId>, name: String, create_error: Option<String>,
      cache: Option<(GoldenGateKey, Arc<GoldenGateResult>)> }
  pub(crate) enum GoldenGateAction { Create(Box<DocumentData>) }
  pub(crate) fn show(ctx: &egui::Context, candidates: &[assembly_page::Candidate<'_>],
                     state: &mut GoldenGateState) -> Option<GoldenGateAction>;
  ```
  Body: enzyme ComboBox over `golden_gate::enzymes()` (default BsaI); vector ComboBox; insert checkbox list of
  the other open documents (order is computed, not chosen — say so); overhang Grid (part | 5' end | 3' end);
  risk list (kind + text, muted); one product row (length, topology, order as part names); footer = name
  field + "Create product" gated by a `create_blocker`-style first-reason fn. Out-of-scope line: "Not
  covered: fidelity scores, MoClo levels, non-Type IIS variants, partial digests, methylation." No new
  snapshot test; use `context.run_ui` + `visible_text` as in `cloning_page::tests`.

## Tasks and exact test names

| T | Files | Tests |
|---|---|---|
| T26 excision geometry | analysis/restriction.rs, cloning/ends.rs, cloning/fragments.rs, new cloning/golden_gate.rs (+mod.rs) | `type_iis_enzymes_are_detected_by_cut_offsets`, `type_iis_cut_offsets_match_the_notation` (data-driven over every `(n/m)` row, asserting forward `(s+len+n, s+len+m)` and the mirrored reverse pair, incl. BtsI/BsrDI `(2/0)` and SapI `(1/4)`), `excision_drops_the_recognition_site_for_every_type_iis_enzyme`, `excision_is_orientation_independent`, `a_part_whose_site_points_the_wrong_way_is_reported` |
| T27 chaining + product | cloning/golden_gate.rs, cloning/restriction_clone.rs (3 fns pub(super)) | `vector_and_two_inserts_give_one_circular_product`, `the_product_keeps_no_recognition_site`, `product_length_is_the_sum_of_the_part_top_strands`, `a_reverse_written_part_still_assembles`, `two_valid_orders_report_an_ambiguity`, `features_of_every_part_are_carried` |
| T28 overhang risks | cloning/golden_gate.rs | `overhang_table_uses_the_top_strand`, `duplicate_overhangs_are_flagged_and_no_product_is_claimed`, `near_match_overhangs_are_flagged_but_the_product_stands`, `palindromic_overhang_is_flagged`, `risks_are_empty_for_the_clean_fixture` |
| T29 provenance + report | model/provenance.rs, report.rs, session/tests.rs | `golden_gate_provenance_round_trips_through_json`, `cloning_provenance_without_protocol_still_loads` (Phase 1 JSON unchanged), `report_names_the_golden_gate_method`, `session_round_trips_a_golden_gate_product` |
| T30 UI + wiring | new ui/golden_gate_page.rs; ui/{mod,commands,home}.rs, ui/app.rs, ui/app/{layout,jobs}.rs | `modal_lists_the_enzyme_and_the_parts`, `modal_keeps_a_stable_area_across_frames`, `create_is_blocked_until_a_product_exists`, `overhang_table_and_risks_are_shown`, `golden_gate_switches_to_spanish`; existing `commands::tests::menu_labels_are_unique` / `menu_shortcuts_are_unique` stay green |

## Fixtures (in code, one `fn dna(name, residues, circular)` helper per module)

Junction overhangs AATG / GCTT / CGCT, circle `V -CGCT-> I1 -GCTT-> I2 -AATG-> V`.
- **Vector** (circular, ~51 bp), written from the backbone's left cut:
  `"AATG" + <30 bp backbone filler> + "CGCT" + "A" + "GAGACC" + <6 bp filler> + "GGTCTC" + "A"`. Forward site
  cuts at `(0,4)` after the wrap, reverse site (`GAGACC` at 39) cuts at `(34,38)` -> backbone `top 0..34`,
  `five_end = 5' AATG`, `three_end = 5' AGCG`. Feature "ori" inside the backbone, "across-cut" spanning 34.
- **Insert template** (linear): `"CC" + "GGTCTC" + "A" + <left 4mer> + <payload> + <right 4mer> + "A" +
  "GAGACC" + "CC"`. I1 = (CGCT, GCTT), I2 = (GCTT, AATG); payloads are `"CCCTTT"` repeats (no
  `GGTCTC`/`GAGACC`), feature "cds" inside each payload.
- Variants: **duplicate** = I2's left 4mer changed to `CGCT`; **near match** = I2's right 4mer `AATC` vs the
  vector's `AATG`; **palindromic** = a junction 4mer `AATT`; **wrong-way** = I2's right `GAGACC` written as
  `GGTCTC`; **reverse-written** = revcomp of I1's document. Keep every fixture <= 80 bp. Assert "no site
  left" by building the product as a circular `Sequence` and checking `Digest::analyse(&product)` counts of
  the enzyme are 0 (catches sites created across the wrap).

## Risks

- Cut-offset sign conventions are the whole phase; T26's data-driven test over every `(n/m)` row is the guard.
- `top_overhang`'s `Three` arms (BtsI/BsrDI, SapI 3-nt) are easiest to get backwards; pinned by
  `overhang_table_uses_the_top_strand`.
- `ds_fragments`' "cuts closer than the overhang" drop and the 16-fragment cap silently remove candidates:
  pass its warnings through.
- Enzyme indices are positional (Phase 6 moves the table to JSON): UI state only; provenance stores names.
- DFS blow-up with permissive overhangs: `MAX_ORDERS` cap + warning, never silent.
- The hand-derived fixture offsets (vector cut positions) may be off by one: let the tests, not the spec, be
  the authority, and assert the overhang strings before anything else.

## Manual verification before calling Phase 3 done

Open `sequence.gb` plus two linear parts; Actions -> Golden Gate…: the enzyme list shows only Type IIS rows
and defaults to BsaI; vector + two inserts yields one product with the computed order shown; the overhang
table shows three fusion sites and no risks; making one insert's overhang duplicate another flags it and the
product disappears; a wrong-way part is named in the warnings; "Create product" opens a tab with no BsaI
site, carrying `ori`/`cds`, whose report shows "Method: Golden Gate"; survives `.grsx` save + reload; a
Phase 1 cloning product's `.grsx` still loads with its old report; language switch leaks no English.
