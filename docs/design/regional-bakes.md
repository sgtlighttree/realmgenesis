# Regional bakes (R4, "Gaea mode")

2026-12-23. Status: **being built** (crate `rg-regional`, example `regional_bake`). Revises `regional-detail.md` (s02, before land with ages).

**Goal.** Choose a window of 150-600 km anywhere on the planet and get a heightmap of 150-300 m cells with its own rivers, as a raster that can be stored, drawn and exported.

## Decision: solve the window, don't decorate it

| | Old plan (s02): noise + incision, coarse to fine | New plan: the exact solution on the window's own grid |
|---|---|---|
| Where relief comes from | noise per octave, then 1-16 Myr of cutting | the uplift history the planet was made from |
| Young against old land | same recipe, different amplitude | follows from the history, as at every preset |
| Time steps and cascade levels | 3 levels, about 30 steps, all tunable | none: 5-8 rounds of "route rivers, compute heights" |
| Agreement with the planet | pulled back after each level | the committed heights scale the uplift, so rivers still fall |
| Code | a second erosion model to tune | `transient::Walk`, the one that is being tuned anyway |

`refine_aged.rs` proved the idea from 31 km to 11 km cells. A window goes 40 times finer still. Three things change at that scale:

1. **Hillslopes appear.** A 250 m cell (0.06 km²) is smaller than the land that feeds the smallest stream (`stream_head_km2`, 1 km²). Above the stream head the slope stays what it is at the head, limited to about 35° (`landslides`; its limit happens to give that at 250 m). A cell no longer has hidden hilltops: `hilltop_yr` is 0 by itself.
2. **The sea is outside the window.** See "Rivers across the edge".
3. **The planet's height is an average, the window's is a surface.** See "Agreement".

What survives of the old plan: the planet as boundary, inflow carrying its drainage, fixed coasts, position-keyed noise, determinism by grid methods, committed rasters, "prove the look first". What goes: the cascade, the implicit steps, droplet ideas, and the window glued to one cube face.

## The window

A square, `n × n` samples, in a **gnomonic projection** about its centre, north up. Great circles are straight lines in it, cells are square to 0.5% at 600 km, and it works across cube-face edges. The old plan wanted cube-face (u, v) so that texels line up with render tiles; the cells there are up to 1 : 1.4 rectangles, an export would be distorted, and render tiles interpolate anyway.

It is a normal `rg_tectonics::Grid` (directions, areas, 8 neighbours), so routing, filling and landslides are the planet's own functions.

## Rivers across the edge

- **The planet's river tree** is read back from the committed `flow_dir` (each points exactly at a neighbour) and `drainage_km2`. So it works on a loaded file, at any preset.
- **In.** Where a committed river link enters the window, the edge cell there gets the link's drainage on top of its own.
- **Out.** Where a link leaves, the edge cell there is a river mouth of the window. No other edge cell is.
- **The mouth's past.** The exact solution needs everything downstream, back to the sea. The committed links from the mouth to the sea are solved for each epoch, which gives the mouth's height through time. That is a few hundred nodes, so it costs nothing.
- **Course.** For the first routing, the ground slopes gently towards the committed rivers from one planet cell away. So the big rivers go the way the map shows, but find their own bends.
- Closed lakes and the sea end rivers. Open lakes are flat at their water level and pass their drainage on.

## Agreement with the planet

1. **Large scale.** Compare solved and committed heights, both smoothed over about 1.5 planet cells, and multiply the *uplift* by the ratio (smooth, limited), each round. Correcting uplift instead of heights keeps every river falling. What is left at the end is subtracted, and rivers are lowered where that would make them climb.
2. **Edge.** Over the outer band (about one planet cell) the raster fades to the committed surface; the outermost ring equals it. A real valley floor lies far below the average height of a planet cell, so in mountains rivers rise towards the average in that band. It is unavoidable with a coarser planet around it: choose the window a little larger than the place you want.
3. **Coast.** Land is exactly where the displayed surface (`TerrainSampler`) has land. Coasts are therefore as smooth as the planet's. Bays and islands finer than that need a rule for the outside map too, so: later.

## Storage (spec only; needs a review before it is built)

One region = one header entry and up to four optional chunks. Old files load; old apps ignore unknown chunks (to check in the review).

- Header `regions[]`: `id`, `version`, `center` (lat, lon), `size_km`, `n`, `projection: "gnomonic"`, `height_offset_m`, `height_step_m`, `band_km`, `seed`, bake parameters.
- `region.<id>.height` u16, `n²` (metres = offset + step · value; the step is at most 0.15 m).
- `region.<id>.drainage` u16, `log2(km²)`, for drawing rivers by size.
- `region.<id>.water` u16, the water level in the height's scale, 0 = dry. Only if there is a lake.
- `region.<id>.receiver` u8, neighbour number 0-7, 8 = end. Only if river lines are to be edited.

Size at 1025²: 2 MB per u16 chunk. **The bake is committed; its inputs are not.** The history (`AgedLand`) is about 70 MB at Normal, so a new bake makes it again from the world's parameters (the Normal stage, some seconds). If the generator has changed since the world was saved, the texture will differ but the committed heights still rule. Storing it as u16 (about 35 MB) is the alternative if that turns out to matter.

## Renderer hand-off (spec only)

- `TerrainSampler` gets a list of regions. `macro_height(dir)`: project `dir`; inside, read the region's raster (bilinear), else the planet. No blending: the band is already in the raster.
- Each region carries a mip pyramid (box averages, made on load). A tile takes the level whose cell is nearest its own vertex spacing, else distant tiles shimmer.
- The normal map is baked per region from the full raster, as the global one is.
- Colour stays at planet resolution inside (10-30 km) until a regional biome pass exists.
- River lines: the committed river curves are hidden inside the window, and lines are traced from `drainage` instead. They meet at the crossing cells.

## Checks

Tests in the crate, on small synthetic windows: edge ring equals the planet; large-scale heights agree; drainage in = drainage committed, and drainage out = in + the window's own; land and sea match; rivers never climb outside the band; the same window gives the same bytes.

By eye, at three kinds of land, next to Earth: sheer walls on divides, smooth domes, rings around small sinks, rivers along grid directions.

## Not in version 1

Finer coasts, new small lakes, glacial forms, deposits (fans, deltas), sharing texture between overlapping windows beyond the position-keyed noise.
