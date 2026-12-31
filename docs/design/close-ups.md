# Close-ups in the app (R4, s11, 2026-12-25)

A **close-up** is a square window baked at 150-600 m by `rg-regional` (see `regional-bakes.md`), kept in the world and shown in place on the globe and the map. Until now only the example `regional_bake` could make one. This replaces the "Storage" and "Renderer hand-off" sketches in `regional-bakes.md`.

## What the user does

- Panel section **Close-ups**: a size (150, 300 or 600 km; 1024 samples a side, so 147, 293 or 587 m) and **Choose a place**. The square then follows the pointer over the globe or map; a click starts the bake, Esc puts the tool down.
- It takes 20-60 s in the background (longer the first time: the crust's history is made again). Progress and cancel (Esc) as for generating.
- A list: go there, save as pictures, remove. Up to 8.
- Two close-ups that belong to the world may not overlap (exports and regional maps would have both). The square turns red there. Those that are only to look at may, see below.

## Detail that comes by itself (s12, 2026-12-26)

Zoom in and hold still: the land in view is worked out as a close-up that is **only to look at**. "Keep it" at the bottom of the view makes it a part of the world. Picture: `img/regional/by-itself.jpg` (before, after). Code: `rg-app/src/detail.rs` (when and where), `close_ups.rs` (the job), `shown.rs` (what is drawn of it).

- **When:** the view shows less than 700 km from north to south, has been still for 0.8 s, and nothing else is going on (no tool in hand, no other job, no finished map). The preparation starts at 1,600 km already, on the way down.
- **Where:** 150, 300 or 600 km, whichever fits the view. One square covers the view from north to south (150 km up to 112 km of view, 300 up to 225). **Squares overlap (2026-12-27):** the next one lies three quarters of its size further on, so both show all their detail where one passes into the other. The solver makes nearly the same land in both, so no seam shows. Finer ones lie over coarser ones. The rule is `rg_geo::layered`, the same in `planet.wgsl`; heights, colours and rivers all follow it. One that overlaps a kept one can't be kept. Not for open sea. First the middle of the view, then what is still bare at its sides, if that is worth it (a sixth of the view). **In a tilted view** squares of 600 km then go under the land far behind, up to 1200 km away, where most of the picture is still bare (`far_behind` in `detail.rs`); it was smooth pillows. Two of the six are left for them.
- **The finest ones, 50 km wide, points 49 m apart (2026-12-27; `img/regional/near-range.jpg`, `near-fjord.jpg`):** for views that show up to 37 km. Baked from the planet they had other valleys, so the land changed on the way down. Now each takes its land from the close-up that it lies in (`rg_regional::closer`): heights averaged over 2.5 of that one's samples, shores, lakes and rivers stay; the solve adds only the smaller valleys and ribs. The parent can have any size, kept or not, and comes first. The finest ones are never kept: "Keep it" keeps the parent. They go when their parent goes (`close_ups::is_orphan`), and a parent doesn't go before them (`goes_next`). 11-20 s in the cloud, 25 s with the app running; the camera stops with about 10 km in the picture, where they are still sharp (it was 5 km of blur; `texel_m`, `LEAST_M`).
- **It stops** when the square is out of the view, or with "Stop" and Esc; then not again until the view shows another place.
- **Room:** six of them stay for when the view comes back, the oldest goes first; those at the sides never push each other out of the view. They lie where a new one goes: they go. Kept and passing ones together are at most 8.
- **Files, exports and finished maps have only kept ones** (`CloseUp::kept`, `close_up::only_kept`), and only those count as unsaved work.
- **Off:** Land tab, "Detail by itself when I zoom in". `RG_DETAIL=0`; also off in scripted pictures (`RG_SHOT`, `RG_CLOSE_UP`).
- **Waiting:** a new world keeps the history of its crust (`World::history`, 70 MB, not in files), so only the bake is left. For an opened world the history is worked out first (26 s on 4 cloud cores, in many small steps).
- **No stop when it arrives:** the job also works out all that the app draws of it (rivers, borders and roads that follow them, colors). Main thread 3.4 -> 0.5 s with the software renderer. It comes in over 0.7 s.

**A rough version comes first** (2026-12-31, `img/rough-first.jpg`: the planet, the rough one, the finished one). The solver works from large cells to small ones; after the last stage that ends within a third of its work the land is finished from there and shown, then the solver goes on (`bake_with_first`). The end is the same, bit for bit. In the app both go the way of all changes to close-ups (`waiting`, `settle` in `close_ups.rs`): the finished one takes the rough one's place by its number. The rough one is never kept, saved or offered, and goes if the work stops. The finest squares come without one: their land is there already.

Not yet: the finest ones in finished maps and exports, which only have what is kept.

## Data

`rg_geo::Window` (moved from `rg_regional`): the gnomonic projection, `dir`, `place`, `from_edge`. `Window::grid` becomes a free function in `rg_regional`.

`World.close_ups: Vec<Arc<CloseUp>>` (people edits copy the world), in `rg-pipeline`:

| Field | In the file | |
|---|---|---|
| `id`, `window`, `band_m`, `made_by` (version of the bake) | header `close_ups[]` | the centre as a unit vector, all numbers exact |
| `height_m` | `close_up.<id>.height`, u16 | offset and step in the header; sea level is exactly one of the values, and land stays above it |
| `lake_level_m` | `close_up.<id>.lake`, u16 | in the same scale; 65535 = none; only if there is a lake |
| `water` | `close_up.<id>.water`, u8 | 0 land or lake, 1 sea, 2 fjord |
| `drainage_km2` | `close_up.<id>.drainage`, u16 | log2 scale, 0 = none |
| `receiver` | `close_up.<id>.receiver`, u8 | neighbour 0-7, 8 = end. For drawing rivers |

- About 9 MB each. Values are rounded to the file's steps **when made**, so a world looks the same before and after saving.
- The bake is committed; its inputs aren't stored (`regional-bakes.md`, Storage).
- `WORLD_SCHEMA` 8; optional, older files load. A file with a broken close-up is refused, like one with any other broken part.
- `World.eroded_under`: the planet settings the land was eroded with. A climate rerun replaces `params.planet`, and the crust history would then be made with the wrong rain. Older files use the current ones.
- Generating drops the close-ups; a climate rerun keeps them (heights don't change) and only paints them again. Editing people keeps them. People never read them: towns, borders and roads come from the planet's own fields, so a close-up can't change them.

## Showing it

**Heights (CPU).** `TerrainSampler` gets `patches: Arc<Vec<Patch>>`: window, display heights (ground, or the lake's level) and their mip levels (2 × 2 averages).
- `macro_height(dir)`: the finest level inside a patch, else the planet. Hover, labels and the camera's clearance use it; the height the camera orbits follows `height_at(dir, distance / 50)`, or it would jolt over every ridge.
- `height_at(dir, cell_m)`: the level nearest to a tile's spacing. Tiles use it, or distant ones would shimmer. Near a window's edge the levels blend to the planet's own height, so they agree there.
- `terrain_sampler(world)` stays the bare planet (exports, SVG); the app uses `display_sampler(world)` for tiles, camera, hover and marks, and the bare one for the planet's lighting, river lines and fjords.

**Tiles.** Today every tile splits down to one level for the whole planet (5 km cells at Ultra). A tile now says whether it is the `finest`: past the planet's level only tiles touching a patch split further, down to about the patch's cell. The morph target takes the parent level's heights and the split error the child level's; both differ from the tile's own now. Neighbours can now be four levels apart, so past the planet's level a skirt is at least a quarter of the planet's finest cell deep.

**Shader.** A uniform with up to 8 windows and two texture arrays with mips, 1024² per layer:
- *ground*, RGBA16F: slope along the window's own axes (local east and north turn within a window and end at the poles), how steeply the land rises around it (`sides` in `close_ups.rs`, for the shade in valleys; worked out once, 0.15 s), water (1 = sea, fjord or lake);
- *colour*, RGBA8: the layer's colour.

Globe and map share the lookup: colour, slope, water and hillshade come from the arrays, blended to the planet's over the outer 2%. The level comes from metres per pixel. On the map the place in the window is worked out from the small differences to its centre: WGSL's `sin` may be 3 km off. Memory 17 MB per close-up.

**Relief from afar.** The globe exaggerates heights with distance (6.8× at 1000 km) and the map's hillshade is ×12. On real 300 m slopes that is all rock and black. Inside a window: bare rock from the true slope; slopes from a coarser level as exaggeration grows; the map's factor falls towards 2 as the level gets finer.

**Colour.** Baked per close-up: fjords move the coast, so the planet's colours have land on new sea. The same function as the planet's layer picture (`ground_colour`), with the close-up's own heights (snow lines then follow real peaks).

**Rivers.** The same line drawing as the planet's (`rivers.rs`), from `receiver` and `drainage`; small ones fade in with the zoom. A distance field in the colour's alpha was planned first: a line in it can't be thinner than a texel, which is up to 38 px at the zoom floor, and one field has one size of river for all distances. The planet's river field and lines are left out inside a window. Reaches that cross a window's edge are drawn straight, without the planet's wander, so they meet the window's river.

**Fjords.** The planet's fjords are sea in the bake (`PlanetInput::fjords`), at the same places with uneven shores, so its rivers run into them and the walls rise from the water (`MADE_BY` 3; before, the planet's ribbon lay flat on the close-up's ground). Its glaciers can dig more. The planet's ribbon ends exactly where the close-up's water begins.

**Boats** follow the close-up's own rivers inside it (`CloseUp::waterways`).

**Zoom.** The floor is a number of px per texel (32, a setting). It becomes a function of the target: the close-up's texel inside, rising with the distance outside, so that panning out lifts the camera gently.

## Stages

0. The bake's sea floor: the planet's old coast mustn't stay as a ridge under water.
1. `Window` moved; `CloseUp`, its file chunks, `close_up::make`. Tests: round trip, rounding, broken chunks, same bytes twice, people unchanged.
2. Sampler, tiles, shader, colours; looked at in the app through an environment variable.
3. Tool, panel, job, removal. A finished bake is dropped if the heights changed meanwhile (a counter; the world's address changes with every rename). A light update path: only the tiles and the layer it touches, no flash.
4. Saving one as pictures: 16-bit heights (PNG and EXR), colour, water and river masks.

**All four are built** (2026-12-25). The pictures are described in `exports-raster.md`.

## Not now

Overlaps; more than 8; towns and roads fitted to the new coast; the planet's own coast; editing inside a close-up.

Also left as they are: cards of towns and landmarks give the planet's height, ships may cross up to a cell of new land, towns can only be put on the planet's land, "Export maps" shows the planet without close-ups (the button's tip says so).

## Review (fresh reader, 2026-12-25)

"Build with changes": 12 findings, all taken into the text above. The biggest: rivers as lines, not a field; exaggeration on real slopes; the old coast on the sea floor; the climate rerun; the hover readout must read the close-up.
