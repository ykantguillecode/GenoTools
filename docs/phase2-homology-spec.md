# Phase 2 spec: homology assembly with circular products (G6)

Architect's plan (Opus), verified against the code on 2026-12-12. Tasks T22-T25 run strictly in order; each
ends with `nice cargo test -j2 -- --test-threads=2` green except the 9 known wgpu snapshot failures in
`ui::app::ui_tests`. Builds always `-j2`; `rustfmt --edition 2024 <file>` only on edited files. Every
user-visible string uses `tr!/trf!/trn!`; `AssemblyKey` already carries `crate::i18n::Lang` — keep it.

## Decisions

1. **Scope.** Circular *inputs* stay rejected (`AssemblyError::NotLinear`, overlap.rs ~:368). Cutting a
   circular vector open is NOT in Phase 2 (Phase 1's `ds_fragments` territory). Designed mode
   (`assemble_designed`) stays linear-only: the closing primer would have to be designed too. UI says so.
2. **No chemistry.** `HomologyMethod` only carries a recommended overlap range + Tm advice. UI states it.
3. **No rotation needed.** The linear chain already starts with fragment 1; the closing overlap is a suffix
   of the last fragment equal to fragment 1's prefix, so closing = `residues.truncate(len - closing)`.
   Fragment 1 is at base 0 by construction. Do not add a rotate step.
4. **Method does not reshape the engine.** Changing the method in the UI sets `min_overlap` to that
   method's minimum (user can override); nothing else.
5. **`assembly_primers.rs` needs no method default.** Only its junction-count guard changes (T23).
6. **Closing overlap is recorded for free** as `placements[0].overlap_with_previous = closing`, which
   `OverlapProvenance::from_assembly` already copies into `fragments[0].overlap_with_previous` (0 in linear
   mode, so the linear report stays byte-identical).

## Types (src/analysis/overlap.rs)

```rust
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum HomologyMethod { #[default] Gibson, NebuilderHifi, InFusion }

impl HomologyMethod {
    pub const ALL: [HomologyMethod; 3];
    pub fn label(self) -> &'static str;                    // "Gibson" / "NEBuilder HiFi" / "In-Fusion" (untranslated marks)
    pub fn overlap_range(self) -> std::ops::RangeInclusive<usize>; // 20..=40 / 15..=30 / 15..=15
    pub fn min_overlap(self) -> usize { *self.overlap_range().start() }
    pub fn advice(self) -> String;                         // trf! with the range + "aim for a Tm near 50 °C"; translated
}

pub struct AssemblyOptions {               // existing fields kept, order unchanged
    pub min_overlap: usize,
    pub max_overlap: usize,
    pub circular: bool,                    // NEW, Default false
    pub method: HomologyMethod,            // NEW, Default Gibson
}

pub struct Assembly { /* existing */ pub circular: bool }   // NEW

pub enum AssemblyError { /* existing */
    NoClosingOverlap { last: usize, min: usize },           // NEW, the named refusal reason
}
```
`Display for NoClosingOverlap`: `trn!(*min, "no closing overlap of at least {min} base between fragment {} and
fragment 1; a circular product needs one", …, last + 1)` + Spanish.

Mechanical churn: `AssemblyOptions` is built as a struct literal in ~27 places (overlap.rs x14,
provenance.rs x4, assembly_primers.rs x5, session/tests.rs x3, assembly_page.rs ~1223). Add
`..Default::default()` to each. `OverlapParameters { … }` has one literal site (report.rs ~618): add the two
fields there explicitly. Run `nice cargo check --tests -j2` first in T22 to find all of them.

## Engine (overlap.rs `assemble`, after the fragment loop)

```rust
let mut circular = false;
if options.circular {
    let last = fragments.len() - 1;
    let closing = longest_overlap(&oriented[last], &oriented[0], options)
        .ok_or(AssemblyError::NoClosingOverlap { last, min: options.min_overlap })?;
    if closing >= oriented[0].len() || closing >= oriented[last].len() || closing >= residues.len() {
        return Err(AssemblyError::FragmentConsumed { index: last, overlap_len: closing });
    }
    let n = residues.len() - closing;
    residues.truncate(n);
    wrap_features(&mut features, n);            // new private fn, see below
    placements[last].end -= closing;            // == n
    placements[0].overlap_with_previous = closing;
    junctions.push(Junction { left: last, right: 0, overlap_len: closing,
        kind: JunctionKind::Detected, product_start: 0, product_end: closing });
    circular = true;
}
```
The closing junction's homology lives at `[0, closing)` in the product (the trimmed tail duplicated it), so
`product_start/product_end` stay sliceable. Adapt names to the real code (verify `longest_overlap`,
`FragmentConsumed`, `JunctionKind::Detected` etc. exist; use the real equivalents).

`fn wrap_features(features: &mut Vec<Feature>, n: usize)`: for each range `r`: `r.start >= n` ->
`r.start - n .. r.end - n`; `r.end > n` -> split into `r.start..n` and `0..(r.end - n)` (GenBank `join`,
feature survives as two ranges); else unchanged. Then drop features through `keeps_feature` using the
pre-wrap ranges, so a feature reduced to bare insertion points is dropped (same rule as `mapped_features`).

`product_document`: `topology: if assembly.circular { Topology::Circular } else { Topology::Linear }`; keep
the existing description string verbatim for linear, add a circular variant
(`trf!("Circular overlap assembly of {n} fragments", "Ensamblaje circular por solapamiento de {n} fragmentos")`).

## Provenance + report

`OverlapParameters` gains `#[serde(default)] pub circular: bool` and `#[serde(default)] pub method:
HomologyMethod`, filled by the existing `From<&AssemblyOptions>`. Additive; old `.grsx` loads as
Gibson/false. Do not bump `SESSION_FORMAT_VERSION`. `OverlapProvenance::from_assembly`: the invariant check
(provenance.rs ~338) becomes `assembly.junctions.len() != fragments.len() - 1 + usize::from(assembly.circular)`.
`report.rs` Overlap arm (~195): after the parameters line add `- Method: {label} · Product topology:
{Topology::label()}` (translated), using `parameters.method` and `parameters.circular`. Linear reports must
change by that one line only (update the existing golden expectations accordingly, deliberately).

## assembly_primers.rs

Guard (~248) becomes `assembly.junctions.len() != fragments.len() - 1 + usize::from(assembly.circular)`, and
the loop does `if assembly.circular && junction.right == 0 { continue; }`. Comment:
`// shortcut: the closing junction gets no designed primers; upgrade if users ask for closing-junction primer design.`

## UI (ui/assembly_page.rs)

- `AssemblyKey` already holds `options: AssemblyOptions`, so the new fields enter the cache key; keep `lang`.
- In the "Junction method" block, under the Automatic/Designed selector, when `mode == Automatic`:
  - `section_header(tr!("Product topology","Topología del producto"))` + two `selectable_value`s on
    `state.options.circular` (`tr!("Linear","Lineal")` / `tr!("Circular","Circular")`). Circular selected =>
    muted line `tr!("The last fragment must overlap the first.","El último fragmento debe solapar con el primero.")`.
  - `section_header(tr!("Homology method","Método de homología"))` + three `selectable_value`s over
    `HomologyMethod::ALL` with `label()`. On change: `state.options.min_overlap =
    state.options.method.min_overlap(); state.invalidate_internal_primers();`.
  - muted lines: `method.advice()` and `tr!("Only the recommended overlap length and Tm advice differ between
    methods; the chemistry is not simulated.","Entre métodos solo cambian la longitud de solapamiento
    recomendada y el consejo de Tm; la química no se simula.")`.
  - `mode == Designed` => `state.options.circular = false;` plus a muted
    `tr!("Designed junctions produce a linear product.","Las uniones diseñadas producen un producto lineal.")`.
- Junction grid: per row, if `overlap_len` is outside `state.options.method.overlap_range()`, append a
  `palette(ui).warning` cell with `trf!("{} bp is outside the {}–{} bp recommended for {}", …)`.
- External primers: a circular product has no ends. When `state.options.circular`, skip the external-primer
  section and use `Ok(None)` for `external_pair` instead of calling `resolve_external_pair`; stored choices
  are left untouched so switching back to linear restores them.
- Result header: show the product topology next to the length.

## Tasks and exact test names

| T | Files | Tests (new unless noted) |
|---|---|---|
| T22 options and method types (no behaviour change) | analysis/overlap.rs, model/provenance.rs, analysis/assembly_primers.rs, ui/assembly_page.rs, session/tests.rs, report.rs (literal churn only) | `homology_method_ranges_and_minimums`, `default_options_are_linear_gibson`; all existing overlap/assembly_primers/session/report tests stay green |
| T23 circular engine + primer guard | analysis/overlap.rs, analysis/assembly_primers.rs | `three_fragments_close_into_one_circular_product`, `circular_product_starts_with_the_first_fragment`, `circular_is_refused_without_a_closing_overlap`, `closing_overlap_consuming_a_fragment_is_refused`, `feature_crossing_the_closing_junction_becomes_two_ranges`, `feature_inside_the_trimmed_tail_maps_onto_the_origin`, `linear_assembly_is_unchanged_by_the_circular_option` (same `Assembly` as the default-options path: residues/junctions/placements/features identical), `product_document_is_circular_for_a_closed_assembly`, `internal_primers_skip_the_closing_junction` |
| T24 provenance + report | model/provenance.rs, report.rs, session/tests.rs | `overlap_provenance_records_method_and_topology`, `overlap_parameters_without_method_fields_load_as_gibson_linear` (deserialize a hand-written JSON with only min_overlap/max_overlap), `report_mentions_the_homology_method_and_topology`, `circular_overlap_product_session_round_trip` |
| T25 UI | ui/assembly_page.rs | `modal_renders_the_topology_and_method_selectors`, `circular_mode_hides_the_external_primer_section`, `junction_outside_the_method_range_is_warned`, `changing_the_method_raises_the_minimum_overlap`, `circular_assembly_switches_to_spanish`; existing `assembly_is_reused_until_a_part_changes`, `modal_keeps_a_stable_area_across_frames`, `create_error_is_cleared_when_fragments_or_options_change` stay green. No new snapshots; use `context.run_ui` + `area_rect(modal_id())` / `visible_text` |

## Fixtures (built in code, no binary files)

Reuse the `fn dna(name, residues) -> Sequence` helper in each module's tests. Acceptance fixture: three 65 bp
linear fragments with 25 bp shared blocks: `A = H3 + X + H1`, `B = H1 + Y + H2`, `C = H2 + Z + H3` where
`H1/H2/H3` are distinct 25-mers and `X/Y/Z` are 15-mer spacers (sum 195, product 195 - 3x25 = 120 bp).
Drop `H3` from `C` for the refusal case. For the two-range feature, put a feature on `C` spanning its last
10 bases plus 5 into the spacer so it straddles the closing junction. Check that the fixture 25-mers do not
create accidental extra overlaps.

## Risks

- Truncate + wrap order: wrap features AFTER truncating and use the same pre-wrap ranges for `keeps_feature`,
  or insertion-point features are dropped wrongly.
- `placements[0].overlap_with_previous` must stay 0 in linear mode or the report and session golden text move.
- The closing `Junction { left: last, right: 0 }` breaks "junction i joins i and i+1"; the only consumers of
  `assembly.junctions` are assembly_primers.rs, the assembly_page.rs grid and provenance.rs: grep before T23.

## Manual verification before calling Phase 2 done

Three linear fragments designed to close; Actions -> Overlap assembly: method selector with the three methods
and advice; Gibson raises the minimum overlap to 20; Circular yields one product of the expected length with
the closing junction listed and no external-primer section; removing the closing homology refuses with the
named reason; the product opens circular, the map shows a feature crossing the origin as two arcs, the report
names the method and "circular"; `.grsx` save + reload preserves it; Español shows no English leaks; Linear
mode produces the same product as before.
