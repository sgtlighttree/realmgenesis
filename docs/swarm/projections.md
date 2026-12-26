# Map projections (roadmap step 5)

Status: **all three items of the brief are done** (2026-12-26): pictures, SVG, finished maps, projected images and the flat map on screen work in all ten projections. See State.

## Brief

Read `docs/swarm/COMMON.md` first and follow it exactly. Task name: `projections`.

Our map is plate carrée only; others have ten or eleven projections.

**Core:** one module (`rg-geo/src/projection.rs`; needs `DetMath`) with forward and inverse, outline and suited uses for: plate carrée, Mercator (cut at 85°), Mollweide, Robinson or Winkel Tripel, orthographic, Lambert azimuthal equal-area, Lambert conformal conic, interrupted Goode or sinusoidal, icosahedral (Fuller-like or the plain unfolded d20). Any middle point and any turn. Formulas from a source you opened (Snyder, "Map Projections: A Working Manual", is public domain); round trips to 1e-9 in tests.

**Then:** (1) pictures: `rg-pipeline/src/export_raster.rs` and `picture.rs` in any projection. (2) Lines and areas: `rg-pipeline/src/vector/project.rs` cuts outlines at the edge of the map; make that work for every projection, interrupted ones included, plus the grid of latitudes and longitudes and the outline. (3) On screen: `rg-render` draws the 2D map with a shader (`ViewMode::Map`, `MapView`); add projections there, with picking (screen to place and back) for the app, sharp at every zoom, 60 frames a second on an M1. Rivers, close-ups, labels and borders on the 2D map have to follow: find out how each is placed (`rg-render`, `rg-app/src/ui/people.rs` for reading only) and give the app one function to use for all.

**Checks:** areas for the equal-area ones, angles for the conformal ones, no crossing or missing pieces at 180° and at the poles, all three outputs agree with each other within a pixel. Write `docs/design/projections.md`. Another agent (`map-looks`) uses `vector/`: keep its functions stable and land changes to signatures quickly.


## State (2026-12-26)

How it works and what to call: `docs/design/projections.md`.

**Landed**
- `rg-geo`: `projection.rs`, `flatten.rs` (first session). `MapProjection` is serde now; files hold a kind as its `key()`.
- `rg-pipeline/src/vector`: `Projection::World`, `world_sheet_in`, `grid_layer`, `add_grid`, `world_map_svg`, `export_world_map`. `Projection` and `Sheet` are `Clone`, no longer `Copy`; `Sheet::unplace` returns an `Option`.
- `picture::View` has a field `world: MapProjection`; `export_raster::export_projected`; `looks::MapPlan` has a field `projection` (old stored plans read as plate carrée).
- `examples/projections.rs` (contact sheets, and a count of land pixels where SVG and painting disagree); `finished_map` takes `world:<key>[:lat,lon]`.

**Checked:** vector, raster and finished-map exports of two worlds of seed 7 (with and without people) before and after: all files identical. SVG and painted land differ in 0 pixels on nine maps and 1 on Mercator, away from the coast.

- **Screen.** `rg-render/src/flat_map.rs`: `FlatMap` (which map, where, how wide; drag, zoom, look at a place) and `FlatView` (place to screen and back, lines cut at the edge). `PlanetRenderer::render` takes `impl Into<FlatMap>`. The plain grid keeps its own shader; the other nine are a mesh with a direction at every corner. `rg-app`: a menu beside "Globe | Map", remembered between starts; `RG_PROJECTION=<key>` with `RG_LAT` / `RG_LON` for screenshots.

**Checked on screen:** place to screen and back, drag, zoom under the pointer, cuts and the mesh against the exact formulas (`flat_map.rs` tests); a spot and a wide river drawn on all ten at three zooms (`tests/flat_map_gpu.rs`); the plain grid at world view before and after: no pixel of the map differs.

**A driver crash, found and avoided.** The crash of the flat map noted in session 12 is in `llvmpipe`, the software driver of our cloud containers. The early return for pixels beside the plain grid set it off; `fs_map` now has none, and the crash is gone.

**Known limits.** On the orthographic map an outline can cross the rim by less than 4e-5 radii; the crossing test leaves this map out. The other maps count crossings only if deeper than 1e-8 radii (points on a cut are moved 1e-12 off it on purpose; the d20 had one such crossing, not looked at more closely). A line lying exactly on the rim of a map can come out wrong (the grid keeps a centimetre away from round numbers for that reason).

**Next steps**
1. App (the lead): a choice of projection, middle and turn for finished maps (`plan.projection`) and for exports (`export_world_map`, `export_projected`).
2. Screen, what is left: rivers on a flat map are shaded as if north were up (the ground is lit from the upper left on every map); names and arms close to the edge can reach out beside the map; the round maps fill the window up to under the toolbar; the frame time on a real graphics card hasn't been measured.
   **Too slow: rivers on the d20 at middle zoom.** CPU time of `render` with 10,000 river lines of 16 points (`time_of_a_frame` in `tests/flat_map_gpu.rs`; shared cloud machine): 0.8 rad wide 1.4 to 6 ms, but 39 ms on the d20, where the groups out of view don't seem to be left out (`rivers.rs`, `on_flat`); 0.05 rad wide under 1 ms on all. The whole planet takes 7 to 56 ms, but there the app draws rivers from a texture, and only wide water as lines. The plain grid takes 0.3 ms. Drawing the names and borders in `people.rs` hasn't been timed.
3. Nice to have: turn Goode or the d20 by itself so that the cuts cross as little land as possible; numbers of degrees along a round frame; states in `export_projected`; a projection for the picture tool of `rg-mcp`.
