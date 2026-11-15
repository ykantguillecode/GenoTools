# ui redesign

Improvement Plan (Prioritized)

  Phase 1: Theme Foundation (High Impact, Low Risk)                                                                                                                       

  Files to create/modify:  
  - src/ui/theme.rs — Central theme module (NEW)
  - src/ui/colors.rs — Migrate to theme palette
  - src/main.rs — Initialize theme at startup
 
  Changes:
  1. Define Palette struct with semantic colors: bg, fg, muted, accent, danger, success, warning, surface, border, selection, overlay
  2. Implement visuals_for_theme(Theme::Dark/Light) returning complete Visuals with:
     - Corner radius: 4px everywhere
     - Stroke width: 1px
     - Widgets: flat at rest, subtle hover fill, primary button filled
     - Both dark (~#1e1e1e base) and light (~#f7f6f3 base) palettes
  3. In main.rs: cc.egui_ctx.set_visuals_of(Theme::Dark, ...) + Theme::Light + cc.egui_ctx.set_theme(ThemePreference::System)
  4. Replace all hardcoded Color32::from_rgb(...) with theme::palette(ui).accent etc.
 
  Phase 2: Spacing Tokens (High Impact, Low Risk)

  Files: src/ui/theme.rs (extend) or new src/ui/spacing.rs                                                                                                                

  Define tokens matching egui-layout spec:                                                                                                                                
  pub const SP_XS: f32 = 4.0;
  pub const SP_SM: f32 = 8.0;
  pub const SP_MD: f32 = 12.0;
  pub const SP_LG: f32 = 16.0;
  pub const SP_XL: f32 = 24.0;
  pub const SP_2XL: f32 = 32.0;

  Replace in code you touch: All raw ui.add_space(N.0) and inline padding/margins.

  Phase 3: Layout Helpers (Medium Impact)                                                                                                                                 

  File: src/ui/layout.rs (NEW, per egui-layout skill)                                                                                                                     

  Implement:
  - centered_column(ui, max_width, |ui| ...) — for forms/dialogs (max 480-560 for forms, 680-800 for reading)
  - form_grid(ui, |ui| ...) — egui::Grid with 2 columns, label right-aligned
  - card(ui, |ui| ...) — single flat Frame, no nesting
  - action_bar(ui, primary: &str, secondary: &[&str], on_primary, on_secondary) — primary first in RTL
  - list_row(ui, icon, main_text, meta_text, selected, on_click) — 24-32px fixed height
  - empty_state(ui, message, action_label, on_action) — centered, concrete sentence + one action
 
  Phase 4: Component Standardization (Medium Impact)

  File: src/ui/components.rs (NEW)                                                                                                                                        

  Standardize: 
  - primary_button(ui, "Label") → uses theme accent, on_accent text
  - secondary_button(ui, "Label") → flat, hover fill only
  - icon_button(ui, icon, tooltip) — 32x32 min, monochrome SVG
  - combo_box(ui, id, selected, options) — consistent sizing
  - drag_value(ui, &mut value, range) — consistent speed/range
  - section_header(ui, "Title") — strong, muted, not heading everywhere

  Phase 5: Screen-by-Screen Fixes (High Impact, More Work)

  ┌──────────────────┬──────────────────────────────────────────────────────────────────────────────┬──────────────────────────────────────────────────────────────────────────┐
  │      Screen      │                                  Key Issues                                  │                                  Fixes                                   │
  ├──────────────────┼──────────────────────────────────────────────────────────────────────────────┼──────────────────────────────────────────────────────────────────────────┤
  │ titlebar.rs      │ Hardcoded 32px height, traffic lights painted manually, menu bar loose       │ Use SP_LG height; move traffic lights to theme; egui::MenuBar is fine    │
  ├──────────────────┼──────────────────────────────────────────────────────────────────────────────┼──────────────────────────────────────────────────────────────────────────┤
  │ home.rs          │ Hardcoded colors (SG_TITLE, SG_SELECTED), emoji icons, toolbar_button custom │ Replace colors with palette; SVG icons; use action_bar / card            │
  ├──────────────────┼──────────────────────────────────────────────────────────────────────────────┼──────────────────────────────────────────────────────────────────────────┤
  │ mapview.rs       │ 1000+ lines, custom painter, raw spacing                                     │ Extract helpers; use spacing tokens; consider egui::Plot for map         │
  ├──────────────────┼──────────────────────────────────────────────────────────────────────────────┼──────────────────────────────────────────────────────────────────────────┤
  │ sequence_page.rs │ Complex metrics, inline drawing, raw colors                                  │ Extract to sequence_viewer.rs; use theme colors for selection/highlights │  
  ├──────────────────┼──────────────────────────────────────────────────────────────────────────────┼──────────────────────────────────────────────────────────────────────────┤
  │ primers_page.rs  │ Grid, custom windows, hardcoded colors                                       │ Use form_grid for editor; card for preview                               │  
  ├──────────────────┼──────────────────────────────────────────────────────────────────────────────┼──────────────────────────────────────────────────────────────────────────┤
  │ pcr_page.rs      │ ui.horizontal_wrapped for forms, hardcoded LIGHT_RED/green                   │ Convert to form_grid; theme colors for accepted/rejected                 │  
  ├──────────────────┼──────────────────────────────────────────────────────────────────────────────┼──────────────────────────────────────────────────────────────────────────┤
  │ assembly_page.rs │ Modal 680px wide, loose horizontal_wrapped, raw colors                       │ Use centered_column(560); form_grid; theme palette                       │  
  ├──────────────────┼──────────────────────────────────────────────────────────────────────────────┼──────────────────────────────────────────────────────────────────────────┤
  │ window_frame.rs  │ 10px radius, 1px stroke hardcoded                                            │ Use theme radius (4px) + stroke (1px)                                    │  
  └──────────────────┴──────────────────────────────────────────────────────────────────────────────┴──────────────────────────────────────────────────────────────────────────┘

  Phase 6: Icons & Typography (Polish)

  - Add egui_extras with svg feature + install_image_loaders
  - Replace all emojis with monochrome SVGs (folder, file, search, plus, minus, etc.)
  - Define TextStyle overrides in theme: Body ~14px Inter, Monospace 13px for sequences, Small 11px for metadata
  - Ensure AA contrast (4.5:1) in both themes

  ---

  Files to Create (New)

  1. src/ui/theme.rs — Palette, Visuals for Dark/Light, palette(ui) accessor
  2. src/ui/spacing.rs — SP_* constants (or inline in theme.rs)
  3. src/ui/layout.rs — Layout helpers (centered_column, form_grid, card, action_bar, list_row, empty_state)
  4. src/ui/components.rs — Standardized widgets (primary_button, etc.)
  5. src/ui/icons.rs — SVG icon loading + Icon enum

  ---

  Files to Modify (Priority Order)

  1. src/main.rs — Theme initialization
  2. src/ui/colors.rs — Use theme palette instead of hardcoded RGB
  3. src/ui/titlebar.rs — Spacing tokens, theme colors
  4. src/ui/home.rs — Spacing, theme colors, SVG icons, layout helpers
  5. src/ui/window_frame.rs — Theme radius/stroke
  6. src/ui/pcr_page.rs — Form grid, theme colors
  7. src/ui/assembly_page.rs — Centered column, form grid, theme colors
  8. src/ui/sequence_page.rs — Theme colors for selection/highlights
  9. src/ui/mapview.rs — Spacing tokens, theme colors
  10. src/ui/primers_page.rs — Form grid, card, theme colors

  ---

  Checklist (per egui-layout/egui-design review)         

  - [ ] Both Dark and Light Visuals defined via set_visuals_of
  - [ ] ThemePreference::System set once at startup
  - [ ] All spacing uses SP_* tokens (no raw numbers in new code)
  - [ ] Forms use egui::Grid (2 cols, labels right-aligned)
  - [ ] No nested Frames; at most one flat Frame per group
  - [ ] One primary action per view (filled), others flat
  - [ ] Primary button uses theme::primary_button (accent fill + on_accent text)
  - [ ] Corner radius = 4px, stroke = 1px everywhere
  - [ ] Icons are monochrome SVG (no emojis)
  - [ ] Body text ~14px Inter; monospace for sequences; metadata muted
  - [ ] AA contrast 4.5:1 verified in both themes
  - [ ] Panel widths: left ~220-280px, right ~260-320px, centered forms 480-560px
  - [ ] Empty states: concrete sentence + single action, centered
  - [ ] Loading/error states inline, no layout jump

  ---

  Risk Notes

  - Low risk: Theme, spacing, layout helpers are additive
  - Medium risk: Screen-by-screen changes — do incrementally, test each
  - High risk: mapview.rs and sequence_page.rs are complex custom painters — extract drawing helpers first, then apply theme

  ---