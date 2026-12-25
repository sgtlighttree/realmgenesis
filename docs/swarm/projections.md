# Map projections (roadmap step 5)

Status: **running** (2026-12-25).

## Brief

Read `docs/swarm/COMMON.md` first and follow it exactly. Task name: `projections`.

Our map is plate carrée only; others have ten or eleven projections.

**Core:** one module (`rg-geo/src/projection.rs`; needs `DetMath`) with forward and inverse, outline and suited uses for: plate carrée, Mercator (cut at 85°), Mollweide, Robinson or Winkel Tripel, orthographic, Lambert azimuthal equal-area, Lambert conformal conic, interrupted Goode or sinusoidal, icosahedral (Fuller-like or the plain unfolded d20). Any middle point and any turn. Formulas from a source you opened (Snyder, "Map Projections: A Working Manual", is public domain); round trips to 1e-9 in tests.

**Then:** (1) pictures: `rg-pipeline/src/export_raster.rs` and `picture.rs` in any projection. (2) Lines and areas: `rg-pipeline/src/vector/project.rs` cuts outlines at the edge of the map; make that work for every projection, interrupted ones included, plus the grid of latitudes and longitudes and the outline. (3) On screen: `rg-render` draws the 2D map with a shader (`ViewMode::Map`, `MapView`); add projections there, with picking (screen to place and back) for the app, sharp at every zoom, 60 frames a second on an M1. Rivers, close-ups, labels and borders on the 2D map have to follow: find out how each is placed (`rg-render`, `rg-app/src/ui/people.rs` for reading only) and give the app one function to use for all.

**Checks:** areas for the equal-area ones, angles for the conformal ones, no crossing or missing pieces at 180° and at the poles, all three outputs agree with each other within a pixel. Write `docs/design/projections.md`. Another agent (`map-looks`) uses `vector/`: keep its functions stable and land changes to signatures quickly.
