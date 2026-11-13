# Common Features Finder - Implementation Plan

## Overview
Add a searchable library of common molecular biology features (promoters, terminators, resistance genes, origins of replication, etc.) with fuzzy sequence matching to find and annotate them in the current document.

## Data Model

### FeatureLibraryEntry
```rust
pub struct FeatureLibraryEntry {
    pub name: String,           // "pUC19 ori", "bla (ampR)", "T7 promoter"
    pub feature_type: FeatureType,
    pub sequence: String,       // DNA sequence (can be RNA for promoters)
    pub description: String,    // Human-readable description
    pub source: String,         // "Addgene #50000", "NEB", "custom"
    pub tags: Vec<String>,      // ["promoter", "constitutive", "E. coli"]
}
```

### FeatureType enum
```rust
pub enum FeatureType {
    Promoter,
    Terminator,
    RibosomeBindingSite,
    OriginOfReplication,
    AntibioticResistance,
    SelectableMarker,
    FusionTag,
    SignalPeptide,
    Enhancer,
    Insulator,
    Other(String),
}
```

## Library Source
- **Bundled JSON**: `assets/features/common_features.json` with ~200 common features
- **User-extensible**: Load additional `*.json` from `~/.config/gene-rs/features/`
- Format: Array of `FeatureLibraryEntry` objects

## Matching Algorithm

### Option A: Smith-Waterman (local alignment)
- Pros: Exact local alignment, handles partial matches
- Cons: O(m×n) per query, slow for large sequences

### Option B: k-mer Index + Banded Alignment (Recommended)
1. Build k-mer index (k=11) of document sequence on load
2. For each library entry, find k-mer hits → seed regions
3. Run banded Smith-Waterman around seeds
4. Report matches above identity threshold (default 80%)

### Option C: BLAST-style (seed-and-extend)
- Use existing BLAST infrastructure if available
- Otherwise, simplified version of B

## UI Integration

### 1. Contextual Menu Addition
In `feature_menu.rs`, add:
- "Find Common Features in Selection" → runs matcher on selected region
- "Scan Document for Common Features" → runs on whole sequence

### 2. Results Panel (new)
- Sidebar or bottom panel (like PCR/gel panels)
- List: Feature name | Type | Position | Identity % | Strand | Action
- Action: "Annotate" → adds Feature to document

### 3. Library Browser (modal)
- Searchable tree: By type → By organism → By name
- Preview sequence, description
- "Add to Document" at cursor/selection

## Files to Create/Modify

### New Files
- `src/features/library.rs` - Library loading, entry structs
- `src/features/matcher.rs` - k-mer index, alignment, matching logic
- `src/features/mod.rs` - Public API
- `assets/features/common_features.json` - Bundled library

### Modified Files
- `src/ui/feature_menu.rs` - Add menu items
- `src/ui/seqview.rs` - Add panel state, wire results panel
- `src/ui/mapview.rs` - Show match highlights on map
- `Cargo.toml` - Add `bstr` or `bio` crate for alignment if needed

## Phased Implementation

### Phase 1: Library & Types (1-2 days)
- [ ] Define `FeatureLibraryEntry`, `FeatureType` in `src/features/`
- [ ] Create bundled JSON with ~50 core features (pUC/pBR322 ori, common promoters, antibiotic markers)
- [ ] JSON loading with user config directory fallback

### Phase 2: Matching Engine (2-3 days)
- [ ] k-mer index builder (k=11, spaced seeds optional)
- [ ] Banded Smith-Waterman implementation
- [ ] Match struct: library_entry, position, strand, identity, alignment
- [ ] Configurable thresholds (identity %, min length)

### Phase 3: UI - Context Menu & Panel (2 days)
- [ ] Add "Find Common Features" to feature_menu.rs
- [ ] Add `common_features_matches` to `SeqViewState` / `DocumentDerived`
- [ ] Results panel in mapview.rs (bottom, like PCR panel)
- [ ] "Annotate" action → adds Feature to document.data.sequence.features

### Phase 4: Library Browser Modal (1-2 days)
- [ ] Modal dialog with searchable tree view
- [ ] Filter by type, organism, tags
- [ ] Preview pane with sequence
- [ ] "Add at position" action

### Phase 5: Polish (1 day)
- [ ] Map view highlights for matches (colored arcs/brackets)
- [ ] Persist panel state in WorkspaceState
- [ ] Tests for matcher accuracy
- [ ] Documentation

## Dependencies
Consider adding:
- `bio` crate: has Smith-Waterman, k-mer indexing - but heavy
- `bstr` + custom alignment: lighter, more control
- No new deps: implement banded SW inline (~100 lines)

Recommendation: **Inline banded Smith-Waterman** - no new deps, full control, fast enough for <10kb queries against ~200 library entries.

## Example Library Entries
```json
[
  {"name": "pUC ori", "type": "OriginOfReplication", "sequence": "GAATTCC...", "tags": ["ori", "high-copy", "E. coli"], "source": "pUC19"},
  {"name": "bla (ampR)", "type": "AntibioticResistance", "sequence": "ATGCCC...", "tags": ["ampicillin", "beta-lactamase"], "source": "pBR322"},
  {"name": "T7 promoter", "type": "Promoter", "sequence": "TAATACGACTCACTATAGGG", "tags": ["T7", "strong", "phage"], "source": "NEB"},
  {"name": "rrnB T1 terminator", "type": "Terminator", "sequence": "GGCGGTT...", "tags": ["rrnB", "strong", "E. coli"], "source": "NEB"},
  {"name": "lac promoter", "type": "Promoter", "sequence": "TTGACA...", "tags": ["lac", "inducible", "E. coli"], "source": "pUC19"},
  {"name": "His-tag", "type": "FusionTag", "sequence": "CATCATCATCATCATCAT", "tags": ["6xHis", "purification"], "source": "common"}
]
```

## Integration Points
- `DocumentDerived` gets `common_feature_matches: Vec<FeatureMatch>`
- Map view draws match brackets (like restriction sites)
- Selection menu triggers scan on selected region
- "Annotate" creates `Feature` with `kind` from library `feature_type`