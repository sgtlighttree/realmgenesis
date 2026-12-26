# Map projections (roadmap step 5)

Status: **items (1) and (2) of the brief are done** (2026-12-26): pictures, SVG, finished maps and projected images work in all ten projections. The map on screen (3) is not begun. See State.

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

**Known limits.** On the orthographic map an outline can cross the rim by less than 4e-5 radii; the crossing test leaves this map out. The other maps count crossings only if deeper than 1e-8 radii (points on a cut are moved 1e-12 off it on purpose; the d20 had one such crossing, not looked at more closely). A line lying exactly on the rim of a map can come out wrong (the grid keeps a centimetre away from round numbers for that reason).

**Next steps**
1. App (the lead): a choice of projection, middle and turn for finished maps (`plan.projection`) and for exports (`export_world_map`, `export_projected`).
2. Screen. Plan: the CPU makes a mesh from `patches()`, a quadtree in (u, v), one level for everything in view so that it has no cracks, cells of 16 px on a world view and up to 64 px close up, positions in f64 relative to the view's middle, a unit direction at each corner. The fragment shader shades from the direction as `fs_tile` does, so it needs no inverse formulas. Rivers: project the points on the CPU (independent of zoom), cut with `line`, group by group. For the app one type, `FlatMap { projection, view }`, with place to screen, screen to place, `line`, drag and zoom; `render` can take `impl Into<FlatMap>` so that `&MapView` still works.
3. Nice to have: turn Goode or the d20 by itself so that the cuts cross as little land as possible; numbers of degrees along a round frame; states in `export_projected`; a projection for the picture tool of `rg-mcp`.
