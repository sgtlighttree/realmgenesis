# Map projections

The whole world on flat paper, in ten ways. The formulas and the cutting are in `rg-geo` (`projection.rs`, `flatten.rs`); pictures, SVG and finished maps in `rg-pipeline` use them. The app's own map view is still plate carrée (state and next steps: `docs/swarm/projections.md`).

Pictures: `cargo run -p rg-pipeline --release --example projections -- <seed | world.rgworld> <folder> [wide] [kind | all] [lat,lon,turn] [svg]` puts all ten on two sheets, one painted, one from the SVG export.

## The ten

`rg_geo::ProjectionKind`: plate carrée ("Plain grid"), Mercator (cut at 85.05°), Winkel tripel, Mollweide, sinusoidal, Goode's homolosine (interrupted), orthographic, azimuthal equal-area, conformal conic, icosahedron (a d20's net). `label()` is the name on screen, `good_for()` one line of advice, `key()` the name in files, `true_areas()` and `true_angles()` what is kept.

`MapProjection { kind, middle_deg, turn_deg }` is the author's choice: any place in the middle, any turn. It is plain data (serde). Sources of the formulas: Snyder, "Map Projections: A Working Manual" (USGS PP 1395) and "An Album of Map Projections" (PP 1453).

## What to call

| For | Call |
|---|---|
| Painted ground with light | `picture::View { map: None, world: projection, long_side }` with `picture::{ground, lines, map}`. White beside the map. |
| SVG of the whole world | `vector::export_world_map(world, projection, grid_deg, dir, name, progress)`; or `vector::world_map_svg` to keep the text |
| Finished map | `looks::MapPlan.projection`, used when `extent` is `Extent::World` |
| Heights, colours, land mask | `export_raster::export_projected(world, projection, long_side, dir, name, progress)` |
| Place to paper and back | `vector::svg_out::Sheet::{place, unplace}`, from `vector::world_sheet_in(projection)`; `unplace` is `None` beside the map |

The older functions (`export_vectors`, `export_region`, `export_rasters`) are unchanged and so are their files, byte for byte. Rasters for a sphere in Blender or a game engine must stay plate carrée, which is why the projected ones are a separate export.

## How it fits together

- `vector::project::Projection` has a third variant, `World(Arc<WholeMap>)`. `Projection::world(what)` gives the old `Equirect` for the untouched plate carrée, so the usual files keep their exact path through the code.
- **Areas and lines** are cut by `Projector::area` and `line`, then sorted into outer rings and holes as before. Pixels ask `inverse` for their place. Both agree: on all ten maps no pixel of land more than two pixels from a coast differs (one, on Mercator, in 24 000).
- **The edge**: the sea is the outline as a shape, and the last layer, "Map edge", is the line around it. The frame has 0.3% of room for it.
- **Scale**: a world sheet has the same units per kilometre whatever its projection, so towns, names and lines have one size; a globe's sheet is simply smaller. `km_per_unit` holds in the middle of the map.
- **Names** are only written where the whole name is on the map: never across the edge or a gap. A range that is cut in two gets its name along the longer part.
- **Grid**: `vector::add_grid(&mut layers, degrees)`. Only every third meridian runs on to the poles. The lines lie a centimetre beside the round numbers, because some maps end exactly at one, and a line on the edge itself is neither inside nor outside.

## On screen

`rg_render::FlatMap` is the flat view: a kind, its middle, the place on the paper in the middle of the window, and the width. `FlatMap::on(aspect)` gives a `FlatView` for one frame, and everything that is drawn or picked on the flat map goes through it: `at(direction)` (place to screen), `ground(share)` (screen to place, `None` beside the map), `line(points, margin)` (cut where the map is cut), `parted(a, b)` (is there a cut between two places?) and `ground_across()` (for the scale bar). Shares are 0..1 of the window, from the upper left.

- **The plain grid** keeps the shader it always had, one triangle over the whole window. It runs on endlessly east and west.
- **The other nine** are a mesh made on the CPU for every frame: a quadtree over `Projector::patches()`, one level for everything in view (no cracks), in blocks of 8 × 8 cells. Every corner has its place on the screen and its direction on the planet; the fragment shader shades from the direction, so the GPU needs no inverse formulas. Cells are 8 to 64 px: the error of a cell grows with its size squared. Close up, the two round maps use plain squares instead.
- **Rivers** are projected on the CPU and cut at the edge. The plain grid still does that on the GPU.
- **Moving.** Mercator, Winkel tripel, Mollweide, sinusoidal and the cone turn the planet east and west and slide north and south; the two round maps roll any way; Goode and the d20 turn while the whole map is in view and slide over the paper when zoomed in, so the cuts stay where they were put.

## Finished maps

- The survey of the ground runs on under the margin: a point beside the map counts as the nearest place that is on it. Otherwise every map would get a coast along its edge.
- The margin covers what lies beside the outline; the frame follows the outline. Goode's map gets one line only, as its gaps are too narrow for a double one. Degrees along the frame and corner ornaments are for rectangles only.
- A compass is drawn only where north is up everywhere (plate carrée and Mercator, neither tilted nor turned).
- The scale says where it holds: "at the equator" or "in the middle of the map".

## Known limits

- Goode and the die are cut where the Earth has oceans. On another world the cuts can run through land; turn the map with `middle_deg` until they don't. (An automatic choice would be nice.)
- States, cultures and religions are not in `export_projected`; their colours are in the SVG export.
- Close to the rim of the azimuthal equal-area map lines crowd together: the far side of the planet is stretched along the edge.
