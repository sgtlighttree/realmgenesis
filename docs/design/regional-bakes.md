# Regional bakes (R4, "Gaea mode")

2026-12-23. Status: **the bake works** (crate `rg-regional`, example `regional_bake`; results at the end). Storage, drawing and UI are specs only. Revises `regional-detail.md` (s02, before land with ages).

**Goal.** Choose a window of 150-600 km anywhere on the planet and get a heightmap of 150-300 m cells with its own rivers, as a raster that can be stored, drawn and exported.

## Decision: solve the window, don't decorate it

| | Old plan (s02): noise + incision, coarse to fine | New plan: the exact solution on the window's own grid |
|---|---|---|
| Where relief comes from | noise per octave, then 1-16 Myr of cutting | the uplift history the planet was made from |
| Young against old land | same recipe, different amplitude | follows from the history, as at every preset |
| Time steps and cascade levels | 3 levels, about 30 steps, all tunable | none: 8 rounds of "route rivers, compute heights" |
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

## Results (2026-12-23)

Picture: `img/regional/first-bakes.jpg` (300 km windows, 293 m cells). Top: a high range of world 22, never used for tuning, as the planet has it and as baked. Bottom, world 4: the edge of a high plateau, and an old range.

| Window (Ultra planet, 1025²) | Relief in 10 km squares, p50 / p90, m | Slope p50 / p99 | Uplift scale p50 | Hack exponent |
|---|---|---|---|---|
| World 22, high range (7° S 25° W) | 1442 / 2045 | 18.9° / 33.4° | 0.87 | 0.58 |
| World 4, young range (38° S 164° W) | 1171 / 1535 | 12.5° / 26.0° | 0.95 | 0.53 |
| The same place, 150 km at 146 m | 1120 / 1364 | 12.6° / 32.6° | 0.97 | 0.53 |
| World 4, plateau edge (28° N 139° E) | 680 / 1399 | 3.8° / 24.2° | 1.26 | 0.55 |

- **Uplift scale near 1** means that the window needs almost no correction in ranges: the same physics gives the planet's heights at 31 km, 11 km and 0.3 km cells. On high plateaus it goes up to 2.7-3.8 (p90), in plains down to 0.25-0.6.
- 17-22 s per 1025² window on two cores, after about 15 s for the history.

Found on the way, all in `bake.rs`:

- **Late rivers** (`late_yr`) are known per 31 km cell. Used directly they made smooth ramps with sharp corners. The delay now stretches the rivers' travel times (`delays`), so the front runs up the valleys first.
- **Filled flats** drained dead straight along the grid for 50 km. The flood now crosses ground of uneven difficulty (`flood`).
- **Even slopes** kept parallel threads of water and became planes. A little unevenness while routing, less each round, gathers them into valleys (`GATHER`).
- **Rock and uplift** change from one 31 km cell to the next along straight lines. They are read a few km to the side (`ASIDE_M`).

Still artificial: plains and young plateaus are too even (10 km relief around 16 m on plains, with planes and straight divides when exaggerated); streams run star-shaped towards small closed lakes; the edge band is a visible soft frame in mountains; long side valleys still run rather parallel. Not compared with a real 300 m elevation model yet.

## Coasts as built (s11, 2026-12-25)

A bake has the planet's own coast, which runs between the cells' centres since s11 (`rg-terrain/src/coast.rs`, raster-renderer.md "Coasts and shores"). Its shortest bends are 1/85 of a cell, about what a bake can show, so the coast stays where it was when a close-up is made. Only fjords move it, where the ice cuts them.

- Before that the bake drew a line of its own (`rg-regional/src/coast.rs`, removed). It could lie up to a cell off the planet's.
- Flat coasts still have a few long straight pieces.

## Sameness (Matt, 2026-12-26: "the ridges look a bit samey close up")

First comparison with real elevation data at the same cell size (293 m, 14 regions of 300 km, AWS terrain tiles; `docs/tools/earth300_*.py`, with paths of the cloud session in them). Picture: `img/regional/sameness.jpg` (Alps, before, after).

- *Averages* were already right in mountains: squares of 10 km with 600-1,200 m of relief had a median slope of 11.2° (Earth 8.9°), and detail finer than 1 km was 5.2% of the relief (Earth 4.2%).
- *Variety* was not: relief p10/50/90 709 / 877 / 1064 m within one window, against 343 / 1643 / 2258 in the Alps. No flat valley floors, no trunk valleys between massifs, one pattern of side ridges everywhere. Cause: rock and uplift known only per 31 km, so a window was one even block.
- *Plains* had a third of Earth's slopes and half its fine detail.

Built (`MADE_BY` 5; `BakeParams::fabric`, 0 = off, `RG_FABRIC` in the example):

- `fabric.rs`: layers of 17, 6.5 and 2.6 km across the strike of the belts (domes and basins elsewhere), hard and soft up to about 1 : 5; faults along the strike and in any direction, broken ground on them and one side pushed up; uneven rise; streams that start with 1 to 10 km² of land. Some country stays one kind of rock.
- `floors.rs`: flat valley floors, wide in soft rock, gorges in hard; only ground that drains to the river, else its neighbour needs a slot to get out. Valleys of the ice ages cut into plains (about 60 m). Slopes averaged like the cells of an elevation model.
- Floors widen during the rounds, so valleys capture each other's rivers, and the rivers find their way once more at the end.

After (seed 1, 53° N 8° E): relief 610 / 941 / 1415, slope p50 / p95 11.2 / 20.8° (Rockies 8.2 / 19.0), 7% of the ground flat (was 1%, Alps 11%). Plains: relief of 10 km squares 22 -> 32-35 m (Kansas 54).

### "Still a bit uncanny and fractal like" (Matt, same day; `MADE_BY` 6)

The real Alps, put into our own app beside our close-up, looked fine: the drawing isn't at fault, the shape is. Valleys faded out gradually uphill like the veins of a fern. Picture: `img/regional/fern.jpg` (before, after, Alps).

- Slopes stopped steepening above the first stream. Now they are nearly even over a whole hillside, so there are broad faces (`fed` in `bake.rs`).
- Walls stood at one angle at most. Now the limit follows the rock (`steepest`, `landslides_by`).
- Side valleys joined at one lazy angle. Now the first rivers are laid over land where hard rock stands up to 150 m higher, so they follow soft rock and faults from the start. (Lowering soft rock instead pulled the planet's own rivers off course: a test caught it.)
- Rock layers and faults are stronger, valley floors wider. Thin layers are left out where the strike's lines bunch up, else they made stripes and rings like a target.

Median slope from the crest down to the first streams: 19.9, 17.6, 12.4, 8.5°. Relief p10/50/90 there 721 / 1067 / 1574 m, slope p50 / p95 14.7 / 27.4° (Alps 20.3 / 34.1°, Rockies 8.2 / 19.0°).

Tried and dropped: no widening of floors after the last round (one-cell slots went from 2,378 to 3,981 in one window). The shaded pictures of the example draw lake beds without their water; a comb-like pattern there is under a lake.

**Then broad faces (`MADE_BY` 7).** Small gullies were finer and more crowded than the Alps', so slopes looked furry from afar. Every step between two cells had become a gully of its own. Picture: `img/regional/faces.jpg` (real Alps left, ours right, in the app).

- Slopes without a stream are evened out before the water picks its way, each round, over the same distance at any cell size (`soil`), and small unevenness no longer has parts below 1.2 km.
- Streams start with more land in hard rock, and first valleys follow the hard and soft layers more.
- Cells beside a diagonal step of a river come down to its bed (`floors::open_corners`): a river at an angle to the grid was a row of pits with walls between. One-cell slots 2,681 -> 836 and 1,586 -> 1,042 in two windows.

How alike the directions of slopes are 0.6 and 1.2 km apart (1 = one even face): Alps 0.56 / 0.26, version 6 0.48 / 0.14, version 7 0.64 / 0.25. Relief p10/50/90 713 / 1079 / 1535 m, slope p50/90/99 15 / 26 / 35° (Alps 21 / 34 / 42, Rockies 11 / 21 / 31). Looked at: three windows of 300 km, one of 150 and one of 600 km, a fjord coast (67° S 147° W, seed 1), and one beside the real Alps in the app.

**Faster, same land:** 46 -> 29 s for 300 km on 4 cloud cores, pixel for pixel the same: the run of the glaciers (9.4 -> 1 s) worked the same powers out 40 times, and smoothing had run on one core. Fewer rounds than 8 would save little: 5 rounds look the same by the numbers, but more valleys run in parallel.

**Still off:** less relief than the Alps (the planet's own heights set it); spurs fade out gradually, so valley systems still look more like ferns than the Alps' do; the steepest gorges still show the grid a little. The time on the M1 isn't measured.

### "Maybe it's the shading, but it looks the same to me" (Matt, 2026-12-27; `MADE_BY` 8)

Both were at fault. Drawn in plain gray (`img/regional/gray.jpg`: Rockies, Andes, Alps, and three places of ours with version 8), version 7 had one size of ridge everywhere, standing on flat valleys. In the app (`img/regional/light.jpg`: before, after) the colors made it worse.

**The land**
- *Side valleys climbed half as steeply as real ones* (3-10 km² of land: 9%, Rockies 14, Andes 19, Alps 20), so the height was all in the last kilometer. One river law held for all sizes; valleys scoured by debris flows depend much less on the land they drain ([Stock & Dietrich 2006](https://pubs.usgs.gov/publication/70028136)). `cutting` in `bake.rs`: exponent 0.25 below 200 km². The bed slopes hardly rose (8.5-9.5%), but height moved to larger forms: massifs with valleys between them.
- *The last averaging is gone.* It blurred the crests, and streams then sawed one-cell slots through it: the rows of dots on valley walls.
- Streams start with less land (x0.6), walls stand up to 17% steeper. Streams that start much smaller (x0.12) bring the fur back.
- The place compared so far has the Rockies' relief (lowest to mean 640 m within 30 km, Rockies 647, Alps 985): the Alps were the wrong yardstick for it.

**The light** (`planet.wgsl`)
- Ground above the trees was five times as bright as forest, and sunlight changes a slope only about twofold: every ridge near the tree line shone like the vein of a leaf. There are meadows in between now, and thin snow starts 3 degrees colder. The planet has the same colors.
- Close-ups were read more coarsely and exaggerated more the further away the view. Real slopes are read at full sharpness now and hardly exaggerated.
- Stronger light and shadow on close-ups. All this on the globe only: the flat map has its own shading, unchanged but for the colors.

**Still off:** side valleys are still too gentle; gullies run in parallel combs on some slopes; dots in a few narrow gorges; some straight fault lines.

**Open:** variety is still less than the Alps' (the planet's own heights set the frame); steps along divides on plains; long parallel ridges like the Zagros' rarely show; the rocks layer (`rg-pipeline/src/rocks.rs`) doesn't know this fabric; dark specks beside a few of the highest peaks.

### A new solver: valleys that compete for land (Matt's goal, 2026-12-27; `MADE_BY` 9)

Goal: natural, Earth-like terrain without an artificial look. Pictures: `img/regional/compete.jpg` (the real Rockies left, ours right, plain gray, heights as they are) and `img/regional/natural.jpg` (in the app).

**The root cause of the fake look** was the solver, not the light. It drew one river tree and set all heights from it, so streams never took land from each other: long thin catchments side by side, like a comb. Catchment length / √area (90th percentile, 3-10 km²) was 5-7; the Rockies have 2.3, version 9 has 2.0.

How a bake works now:

1. **`evolve.rs`:** the land wears down step by step. What it lost lately comes back as uplift, hollows fill, water splits over all lower neighbours, rivers cut, slopes slide. Coarse cells first (100 steps at up to 1.7 km), then finer (60, 30, 16).
2. **Bends (`bent` in `bake.rs`):** water on a grid runs in eight directions, so coarse passes left straight 8 km pieces with 45° turns (Matt saw them). Before each finer pass the ground is moved aside a little, here one way and there another. River cells that run dead straight: 2.3 % before, 0.9 % after. Not after the finest pass: slopes looked crumpled.
3. **Dry country** has at least as many gullies as wet (`head_m2` counts rain only up to the average): deserts were bald.
4. **Glaciers (`ice::thickness`):** the ground worn under ice is the ice's surface, the bed is that minus the ice. The old way lowered whole catchments and left cliffs at divides.
5. **Floors (`floors::fill`):** gravel up to a level, so edges follow the hillsides.
6. **Fjords:** the planet's lines are coarse, so they were tubes with elbows. They bend now, each shore wanders by itself (0.6 to 2 times the width), and low ground beside them drowns too. Less than 600 m from the middle to the shore: a river. Inside a close-up the planet's own ribbons aren't drawn (`has_own_fjords`). Picture: `img/regional/fjords.jpg`.

Rivers are drawn smoothed, as long as the line stays on its valley's floor; in shallow valleys they wind a little.

| | Rockies | version 9 |
|---|---|---|
| River bed slope, % at 0.3-1 / 1-3 / 3-10 / 10-30 / 30-100 / 100-300 km² | 24 / 18 / 14 / 9 / 6 / 3 | 29 / 22 / 15 / 10 / 6 / 3 |
| Catchment length / √area, median and p90 | p90 2.3 | 1.66, p90 2.0 |

A bake takes about 20-30 s alone in the cloud (1024²). The same land comes out at any window size and place, but for its edge.

Looked at in the app: snowy ranges, a desert, forest hills, a fjord coast, a high plateau, tilted views, on seeds 1 and 50.

A stream that runs right beside the bigger river before they meet goes straight over to it (`joins_early`).

**Beside four real ranges** (`img/regional/real-and-ours.jpg`: Rockies, Alps, Zagros, New Zealand; z1 to z4 are ours, seeds 1 and 50; 150 km each, plain gray):

| | the four real ones | our four |
|---|---|---|
| Bed slope, % at 1-3 km² | 18-27 | 22-26 |
| at 30-100 km² | 4-7 | 5-9 |
| Catchment length / √area at 3-10 km², p90 | 2.3-2.4 | 2.0-2.3 |
| Share of the relief at 0.3 km | 0.11-0.15 | 0.09-0.11 |

**Still off:** ours are a little softer at the finest scale; the smallest creeks are fairly straight, as the gullies they run in; our ranges are more regular than the Rockies.
