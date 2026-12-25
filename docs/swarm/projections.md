# Map projections (roadmap step 5)

Status: **paused** (2026-12-25, usage ran low): the formulas and the cutting are in `rg-geo`; pictures, SVG and the screen are not begun. See State.

## Brief

Read `docs/swarm/COMMON.md` first and follow it exactly. Task name: `projections`.

Our map is plate carrée only; others have ten or eleven projections.

**Core:** one module (`rg-geo/src/projection.rs`; needs `DetMath`) with forward and inverse, outline and suited uses for: plate carrée, Mercator (cut at 85°), Mollweide, Robinson or Winkel Tripel, orthographic, Lambert azimuthal equal-area, Lambert conformal conic, interrupted Goode or sinusoidal, icosahedral (Fuller-like or the plain unfolded d20). Any middle point and any turn. Formulas from a source you opened (Snyder, "Map Projections: A Working Manual", is public domain); round trips to 1e-9 in tests.

**Then:** (1) pictures: `rg-pipeline/src/export_raster.rs` and `picture.rs` in any projection. (2) Lines and areas: `rg-pipeline/src/vector/project.rs` cuts outlines at the edge of the map; make that work for every projection, interrupted ones included, plus the grid of latitudes and longitudes and the outline. (3) On screen: `rg-render` draws the 2D map with a shader (`ViewMode::Map`, `MapView`); add projections there, with picking (screen to place and back) for the app, sharp at every zoom, 60 frames a second on an M1. Rivers, close-ups, labels and borders on the 2D map have to follow: find out how each is placed (`rg-render`, `rg-app/src/ui/people.rs` for reading only) and give the app one function to use for all.

**Checks:** areas for the equal-area ones, angles for the conformal ones, no crossing or missing pieces at 180° and at the poles, all three outputs agree with each other within a pixel. Write `docs/design/projections.md`. Another agent (`map-looks`) uses `vector/`: keep its functions stable and land changes to signatures quickly.


## State (2026-12-25)

**Landed** (nothing calls it yet, so no world or export changes):
- `crates/rg-geo/src/projection.rs`: `MapProjection { kind, middle_deg, turn_deg }`, ten kinds (plate carrée, Mercator cut at 85.05°, Winkel Tripel, Mollweide, sinusoidal, Goode interrupted, orthographic, azimuthal equal-area, conformal conic, icosahedron as a gnomonic d20 net), with `key`, `label`, `good_for`. `Projector`: `forward`, `inverse`, `stretch` (for scale bars), `patches`/`patch_point` (for a mesh). Map units are planet radii, y up. The formulas come from Snyder (USGS PP 1395 and 1453; both PDFs opened).
- `crates/rg-geo/src/flatten.rs`: `Projector::line`, `area` (rings, inside on the left), `outline`, `bounds`. Every map cut is a great-circle arc; the cuts form a tree, and the map's edge is one walk around it.
- Tests: round trips to 1e-9 (orthographic looser towards its rim), equal areas, conformal angles, book values, 9 circles over cuts and poles on 40 maps compared with `inverse` point by point.

**Known limits.** On the orthographic map an outline can cross the rim by less than 4e-5 radii; the crossing test leaves this map out. The other maps count crossings only if deeper than 1e-8 radii (points on a cut are moved 1e-12 off it on purpose; the d20 had one such crossing, not looked at more closely).

**Not begun:** items (1), (2) and (3) of the brief, `docs/design/projections.md`, any picture. Nobody has looked at a map drawn with this yet. `world_hash` was run once before the work, not after (nothing calls the new code). No work in progress is left anywhere.

**Next steps**
1. An example in `rg-pipeline/examples` that draws land, grid and edge of seed 7 in all ten; look at them.
2. `vector/project.rs`: a third variant of `Projection`, for `MapProjection`, calling `Projector::area` then `group`, and `line`. Leave `Equirect` and `Regional` as they are, so today's files stay the same. `Within::new`, `Sheet::km_per_unit` and five `== Equirect` checks in `alive/atlas.rs` need a case. The SVG's ocean rectangle becomes `outline()`. Grid: lines of directions as a `MapLayer`.
3. `picture.rs` (`Sheet::unplace` must return an `Option`: beside the map there is no place) and `export_raster.rs`, pixel by pixel with `inverse`.
4. Screen. Plan: the CPU makes a mesh from `patches()`, a quadtree in (u, v), one level for everything in view so that it has no cracks, cells of 16 px on a world view and up to 64 px close up, positions in f64 relative to the view's middle, a unit direction at each corner. The fragment shader shades from the direction as `fs_tile` does, so it needs no inverse formulas. Rivers: project the points on the CPU (independent of zoom), cut with `line`, group by group. For the app one type, `FlatMap { projection, view }`, with place to screen, screen to place, `line`, drag and zoom; `render` can take `impl Into<FlatMap>` so that `&MapView` still works.
5. Nice to have: turn Goode or the d20 so that the cuts cross as little land as possible.
