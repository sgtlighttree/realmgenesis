# Close-ups in the app (R4, s11, 2026-12-25)

A **close-up** is a square window baked at 150-600 m by `rg-regional` (see `regional-bakes.md`), kept in the world and shown in place on the globe and the map. Until now only the example `regional_bake` could make one. This replaces the "Storage" and "Renderer hand-off" sketches in `regional-bakes.md`.

## What the user does

- Panel section **Close-ups**: a size (150, 300 or 600 km; 1024 samples a side, so 147, 293 or 587 m) and **Choose a place**. The square then follows the pointer over the globe or map; a click starts the bake, Esc puts the tool down.
- It takes 20-60 s in the background (longer the first time: the crust's history is made again). Progress and cancel (Esc) as for generating.
- A list: go there, save as pictures, remove. Up to 8.
- Two close-ups may not overlap: each fades to the planet at its edge, so an overlap would show a seam. The square turns red there.

## Data

`rg_geo::Window` (moved from `rg_regional`): the gnomonic projection, `dir`, `place`, `from_edge`. `Window::grid` becomes a free function in `rg_regional`.

`World.close_ups: Vec<CloseUp>`, in `rg-pipeline`:

| Field | In the file | |
|---|---|---|
| `id`, `window`, `band_m`, `bake_version` | header `close_ups[]` | the centre as a unit vector, all numbers exact |
| `height_m` | `closeup.<id>.height`, u16 | offset and step in the header; the step is about 0.1-0.2 m |
| `water_m` | `closeup.<id>.water`, u16 | level of lakes in the same scale; 65535 = none; only if there is a lake |
| `sea` | `closeup.<id>.sea`, u8 | sea and fjords. Not derived from height: dry land can lie below sea level |
| `drainage_km2` | `closeup.<id>.drainage`, u16 | log2 scale, 0 = none |
| `receiver` | `closeup.<id>.receiver`, u8 | neighbour 0-7, 8 = end. For drawing rivers |

- About 9 MB each. Values are rounded to the file's steps **when made**, so a world looks the same before and after saving.
- The bake is committed; its inputs aren't stored (`regional-bakes.md`, Storage).
- `WORLD_SCHEMA` 8; optional, older files load. A file with a broken close-up loads without it and says so.
- A new world, climate or coast has no close-ups. Editing people keeps them. People never read them: towns, borders and roads come from the planet's own fields, so a close-up can't change them.

## Showing it

**Heights (CPU).** `TerrainSampler` gets `patches: Arc<Vec<Patch>>`: window, display heights (ground, or the lake's level) and their mip levels (2 × 2 averages).
- `macro_height(dir)`: the finest level inside a patch, else the planet. Camera, hover and labels use it.
- `height_at(dir, cell_m)`: the level nearest to a tile's spacing. Tiles use it, or distant ones would shimmer. Near a window's edge the levels blend to the planet's own height, so they agree there.
- `terrain_sampler(world)` stays the bare planet (exports, SVG); the app uses `display_sampler(world)`.

**Tiles.** Today every tile splits down to one level for the whole planet (5 km cells at Ultra). A tile now says whether it is the `finest`: past the planet's level only tiles touching a patch split further, down to about the patch's cell. The morph target takes the parent level's heights, which differ from the tile's own now.

**Shader.** A uniform with up to 8 windows (centre, east, north, size) and two texture arrays with mips, 1024² per layer:
- *ground*, RGBA16F: slope east, slope north, height, water (1 = sea or lake);
- *colour*, RGBA8: the layer's colour; alpha = distance to the nearest river, as the planet's river field.

`close_up_at(up)` finds the window and the place in it. Globe and map both use it: colour, normal, water and hillshade come from the arrays, blended to the planet's over the outer 2%. The level of detail comes from metres per pixel. Memory 17 MB per close-up.

**Colour.** Has to be baked per close-up: the coast moved by up to a planet cell, so the planet's colours have sea on new land. The same function as the planet's layer picture, at 1024² samples with the close-up's own heights (snow lines then follow real peaks).

**Rivers and fjords.** The planet's river field, river lines and fjord ribbons are left out inside a window (in the fragment shader). The window's own rivers come from the alpha channel.

**Zoom.** The floor is 8 px per texel. It becomes a function of the target: the close-up's texel inside, rising with the distance outside, so that panning out lifts the camera gently.

## Stages

1. `Window` moved; `CloseUp`, its file chunks, `make_close_up`. Tests: round trip, rounding, broken chunks, same bytes twice, people unchanged.
2. Sampler, tiles, shader, colours; looked at in the app through an environment variable.
3. Tool, panel, job, removal.
4. Saving one as pictures: 16-bit heights (PNG and EXR), colour, water and river masks.

## Not now

Overlaps; more than 8; baking around a place without choosing it; towns and roads fitted to the new coast; the planet's own coast; editing inside a close-up.
