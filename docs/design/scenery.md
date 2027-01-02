# Scenery: towns, woods and roads in 3D (begun 2027-01-01)

Matt: "ultra deep zoom showing cities and roads and forests in 3D, in simple low poly geometry with basic detail, procedurally generated and arranged based on a few dozen meshes and models". This file is kept current.

**What it is:** zoom in on a town until its houses, walls, streets, fields and trees stand on the ground, like a tidy tabletop model. **What it isn't:** a city planner. Nobody places houses; the world does, from what it knows about the place. It is no battle map either (ROADMAP, "On purpose not").

## Scale

- The finest ground has points 49 m apart; today the camera stops with about 10 km in the picture. Scenery starts to fade in at about 12 km, and with it the camera may go down to about 300 m.
- Before machines people lived close together, 100 to 200 to a hectare. A town of 3,000 is 500 m across, one of 50,000 about 2 km.
- Real sizes, no oversized houses. At 10 km a house is a pixel or less: there, merged blocks and clumps (`Detail::Far`) carry the look.

## Parts

| Part | Where | Does |
|---|---|---|
| Models | `rg-scenery/src/kit.rs` | A few dozen, built in code: no files, no licences |
| Arrangement | `rg-scenery/src/` | From a description of a place to a `Scene` for each tile |
| What the world knows | `rg-pipeline/src/scenery.rs` | Town, size, culture, climate, rivers, coast, roads → that description |
| Drawing | `rg-render/src/scenery.rs`, `scenery.wgsl` | Instances on the globe, with the ground's light and haze |
| App | `rg-app/src/scenery.rs` | Makes tiles in the background, throws old ones away, the switch under "Show" |

`rg-scenery` knows neither the world nor the GPU. It asks for the ground through closures, so it can be tried with invented land.

## The contract (`rg-scenery/src/lib.rs`)

- Tiles of level 13 of the cube-sphere (1.2 km on an Earth). `Frame::of_tile` lays a plane on the tile's middle; everything in a `Scene` is in metres on it. The renderer puts a corner at `normalize(up·R + east·x + north·y) · (R + ground·exaggeration + z)`.
- `Piece`: one instance, 40 bytes. `Cover`: a corner of something flat on the ground.
- Heights are without exaggeration; z of a model is never exaggerated.
- **Deterministic:** the same world and tile give the same bytes (`DetMath`, `pcg3d`). A piece belongs to the tile its middle is on, so neighbours neither repeat nor miss any.
- Limits for a tile in view: 20,000 pieces near, 2,000 far; a model at most about 200 triangles, trees 30. In all at most 2 million triangles in a frame on an M1.

## What the world knows (`rg-pipeline/src/scenery.rs`)

`Scenery::new(&world)` once for a world: again after Generate, a change to the people or a new close-up. Then `scenery.scene(&world, &sampler, tile, detail)` for each tile, from any thread; `sampler` is `close_up::display_sampler`. Towns are built when a tile first needs them, and kept.

| What | From |
|---|---|
| Ground | `display_sampler`, 33 × 33 heights for each tile |
| Water | Seas and lakes as shown (the coast of the planet, water of close-ups). Rivers and fjords as lines, where they are drawn: the planet's (`river_lines::Courses`), in close-ups their own. Width of a river: 1.5 m × √(km² behind it), as in close-ups |
| Woods | `looks::survey::cover_of` (warmth and rain at the height of the place, so there is a tree line), none in desert and tundra (Köppen BW, E) and on slopes over about 40°. The share becomes woods and clearings through noise with waves of 1.4 km |
| Fields cut out of woods | `rural_per_km2`; at 70 to the km² nearly all is tilled (a judgment, not a source) |
| Town | True population; style from the climate at its culture's hearth and its way of life, so a culture builds alike; keep = seat of a state; walls from 4,000 to 12,000 people on, by chance, for seats from 1,000, only from Classical to Early modern times, never for nomads |
| Villages | `town::village_site` with `rural_per_km2`, one square of level 12 at a time, kept (600 squares); none near towns and within 260 m of a road of the world |
| Roads | As drawn (`alive::bend_roads`), corners rounded over 250 m. Ribbons: 6.5 m main road, 4 m side road, 2 m path. They end where the town's own begin (`Built::edge_m`) |
| Lanes | `scenery/lanes.rs`: dirt tracks of 2.8 m from each village to the nearest road of the world within 4.5 km, or to a nearer village that is closer to a road than itself. So none is laid twice, and all lead to a road in the end. The easiest way over squares of 16 m (A*): around slopes, water, towns and the houses and fields of villages; rivers up to 24 m wide with a bridge. A lane belongs to the square of its village, never to a tile, so neighbours agree. The villages' own streets lead to where the lanes go |
| Snow | The share that the satellite layer shows (`layers::snow_share`). In `Piece::tint`'s alpha (255: none): whatever looks up whitens (`Piece::with_snow`, the same in `scenery.wgsl`); fields, yards and the floor of woods as much as the ground, streets half |
| Bridges | Where a drawn road meets a drawn river. The kind comes from the nearest `Crossing` of that road within 40 km; over 250 m wide there is never a bridge. At fords and ferries the road stops at the banks |

**Known gaps**
- The world puts its towns on a coarse map (cells of 31 km): river towns stand 4 to 16 km from the river as it is drawn, so most have no river in their scenery.
- The satellite layer has snow only where the year's mean is under about -7°, and no town of world-1 or world-2 is that cold: snow shows in woods and wilds, hardly ever on roofs.
- Farmland outside the fields of towns and villages is only open ground.
- A few villages have no lane: nobody within 4.5 km, or water, cliffs or fields in between (`lanes::Alone`).
- Close-ups: their water, rivers and heights are read, but it was only tried in worlds without one.
- The first tile near a very large town waits for it to be built.

## Stages

1. Contract (here). 2. In parallel: models and arrangement with an example that draws them into a PNG; drawing on the globe with the two models that exist. 3. Together in the app. 4. Woods and fields everywhere, not only around towns. 5. Later: shadows, snow on roofs by month, lit windows at night, ships in harbors; export of a town as glTF for Blender.

## Models (`kit.rs`, `kit/`)

48, built from flat faces by `kit::Builder`; numbers in `kit::id`, in the order of `kit::models()`. Houses front south (-y) onto their street and have 30-52 triangles; trees 12-42; the keep (126) and the temple (156) are the heaviest. Walls of houses go 1.5 m into the ground, those of towns 6 m, so slopes show no gaps. Alpha takes the tint: roofs (walls of the flat-roofed), leaves, awnings, sails. `WALL`, `FENCE` and `HEDGE` are 1 m long and made to be stretched along x. `CRAG` is a rock with a flat top 9 m up; what stands on it has its `ground_m` raised.

## Arrangement

`scene(tile, radius_m, detail, land, towns)` is all that the app calls for a tile: the towns' parts, then trees wherever `Town::keeps` says no. `land: &dyn Land` answers by direction: height, water (rivers too), woods 0..1, `Climate`. `Town::new(&site, land)` is worked out once (0.1 s for 9,000 people, 0.5 s for 400,000, with a simple invented ground) and kept as long as the site and the ground stay. Order in it (`town/build.rs`):

1. A raster of the ground (7-14 m). The market goes to dry, even ground near the middle.
2. Each arriving road takes the easiest way to it (Dijkstra: slopes, soft noise, water 7 times as dear); later roads join earlier ones.
3. What is quickest to reach from the market, along roads twice as fast, is the town: so it stretches along its roads and hardly over its river. `close` is 1 in the middle, 0 at the rim.
4. Walls where `close` is 0.1, off the water, gates at the main roads. From 14,000 people a wide street with trees where an older wall stood (0.52).
5. Church or temple at the market (a great hall for peoples of huts and longhouses); for a capital (or a walled town over 6,000) a castle on its crag, on high ground inside; a square for every 6,000 people with a well and its own church.
6. Side streets branch off (blocks 46-78 m), lean to the lie of the land, end at others; what is still empty gets streets from the nearest one.
7. One harbor where deep water (130 m wide) is nearest to the market, at most 18 piers (see Harbors); water mills where there is land across; windmills on rises outside.
8. Houses along both sides of all streets, main streets first: wall to wall where `close` > 0.42, with gardens further out; then small ones in the yards, and trees. Kinds by `Style`, roofs by quarter.
9. `town/fields.rs`: patches about 165 m wide, ploughed across the slope in strips of 13-30 m, hedges or trees between them, farms; fewer where there are woods.

**Harbors** (`town/build/harbor.rs`, models in `kit/harbor.rs`): villages have fishing boats (8 m), towns also sailing ships (24 m), from 25,000 people on great ships (40 m) too. They lie along both sides of the piers, and up to 26 further out: some at anchor with the bow into one wind, some under sail. Sails come in ten colors (the tint), hulls take a little of it. Cranes from 5,000 people on. Where there is open sea (600 m free over 45°, so never on a river), ports over 25,000 people get two sea walls, or one, from the shore around the piers, with an opening of 70 m and a lighthouse at each side of it; over 100,000 with towers on them. If not all piers fit inside, they protect the nearest ones. Other ports from 700 people on have one lighthouse on the shore. What is on the water is kept in a list of boxes, so that nothing overlaps; what doesn't fit is left out.

Size: 45 people to a hectare in a village, 150 from 16,000 on, up to 250; above 600 ha a city only gets fuller. Houses come out at about 4.3 people each (greater cities: 29-41 houses to a hectare); if the first try is off by more than a fifth, it takes more or less ground and starts again (at most 4 tries).

Woods (`woods.rs`): 130 x 130 places on a tile (9 m), shifted rows, each moved a little within its cell: even but without a pattern, and no tile needs its neighbour. Clearings are noise in space. Kinds keep together a little; where it is dense, crowns are larger. A darker floor (48 m squares) makes it a wood instead of trees on a lawn; it is the same for `Far`. Far clumps are 53 m apart with 4-5 triangles to a crown: 25,000 triangles for a tile full of them.

Villages (`town/villages.rs`): `village(square, radius_m, seed, style, rural, land, taken)` gives each square of level 12 (2.4 km) at most one, from the people on a square kilometre outside the towns: 60-450 of them, on the best of a dozen spots (even, dry, water near), with roads towards its three nearest neighbours. It is an ordinary `Site`. 25 squares: 20 ms to find, 60 ms each to lay out. Call it for the squares around the view and lay out only those that are near. Main roads fade out at the edge of a plan, where the map's own line or a lane goes on (`Town::ways`).

Pictures: `cargo run --release -p rg-scenery --example tabletop -- <folder> [kit|town|close|far|keep|village|desert|city|capital|capital-near|capital-far|castle|capital-harbor|capital-harbor-far|town-harbor|village-harbor|ships|huts|north|desert-near|harbor|mill|woods|woods-far|country]`, without a GPU, 2 seconds each.

Checked by tests (`tests/towns.rs`): the same every time; each piece on one tile; houses dry and apart; no crash on an islet, a mountainside or open water; a city of 900,000 has about 5,900 pieces (near) and 984 (far) on its fullest tile. Densities and sizes are chosen for looks, not taken from a source.

**Left:** fields on the far side of wide rivers only reach as far as the raster; streets in the smallest hamlets; reeds, cacti and bridges for side streets are hardly used; a near tile of closed wood has 300,000-400,000 triangles, so only a few may be near at once.

## Drawing (`rg-render/src/scenery.rs`, `scenery.wgsl`; 2027-01-01)

`PlanetRenderer::scenery` holds tiles: `insert(device, tile, detail, frame, &scene, from..to)`, `remove`, `clear`, `has`, `resident`, `count`. A tile shows between two distances from the eye and fades at both ends, so that near and far detail take over from each other without a jump. Only on the globe, not on maps drawn by hand and not under an x-ray.

- **Its own pass, after the planet's.** The ground is colored from its depth afterwards (`raster-renderer.md`), so the depth can only be written again once that is done. Without scenery in view there is no such pass, and nothing costs more than before.
- **Order:** covers, shadows, pieces. Covers are sorted by `above_m`, pulled towards the eye (4 m and 6 pixels' worth) and write no depth; pieces aren't pulled, they reach into the ground. So a street never lies over a house.
- **Places** are worked out from small numbers only (`stands_at`): the tile's middle minus the eye in f64 on the CPU, the rest in f32, exact to about a millimetre.
- **Light:** sun, sky from above and a little from below, as a share of what flat ground gets, and then `shade_ground`, so air, haze and the look of the photo are the ground's own. Covers are lit as the slope they lie on.
- **Shadows:** each model pressed flat onto the ground away from the sun. They go into the picture's alpha with "the darkest counts", then the colors are multiplied with it: shadows that overlap are as dark as one. They fall on the ground, not on other houses, and lie level: on a steep slope they are a little off.
- **Fading** goes through the four samples of a pixel (alpha to coverage), so nothing has to be sorted. What is smaller than about a pixel isn't drawn, shadows from two pixels on.
- **Culling:** by tile, with the frustum, the horizon and the distance. One indexed instanced draw for each model on a tile, twice (shadow and piece).

Tested on the GPU (`tests/scenery_gpu.rs`): a house is where its place is in the picture, seen from above, tilted and nearly level; a field of 400 m on hills has no holes at 3,600 places.

**Numbers** (lavapipe, a software renderer on the processor of a shared container, 1200 × 800 with 4 samples, reading the picture back included; no graphics card has drawn it yet). A walled town of 9,000 on hills between woods, near detail up to 2.5 km:

| Eye to middle, tilt | Tiles | Pieces | Triangles | Draws | ms | ms without scenery |
|---|---|---|---|---|---|---|
| 0.5 km, 62° | 64 | 85,000 | 3.3 million | 275 | 1,272 | 394 |
| 1 km, 55° | 35 | 78,000 | 2.8 million | 191 | 1,132 | 308 |
| 3 km, 50° | 58 | 64,000 | 2.5 million | 265 | 1,267 | 334 |
| 8 km, 40° | 103 | 19,500 | 1.4 million | 342 | 1,549 | 294 |
| 1.5 km, from above | 22 | 66,000 | 2.3 million | 171 | 905 | 204 |

With the two first models (10 to 20 triangles), 18,700 pieces at 3 km were 140,000 triangles and took 408 ms instead of 264.

Draws and triangles are without the shadows, which cost up to as many again. **That is over the limit of 2 million triangles.** With near detail up to 3.8 km it was 4.5 million, so `NEAR_M` in the app is 2.5 km. A near tile of closed wood has 300,000 to 400,000 triangles, and a tilted view has about five to eight tiles within 2.5 km: 2 to 3 million, and the shadows again. **A guess for an M1, not measured:** 1.5 km in closed woods (two to four tiles, about a million), 2.5 km around towns in open land. Better than one distance for all: let a tile's own triangle count decide how far it stays near, since `insert` takes the distances for each tile. Measure on the M1 first (the window Performance).

## In the app (`rg-app/src/scenery.rs`)

- A thread makes the tiles in view, the nearest first, once the eye is nearer than 13 km: first far detail for all of them, which is there at once, then near detail up to 2.5 km. **A tile with more than 160,000 triangles shows its houses and trees less far** (`near_end`, down to 1.2 km: dense woods 1.6 km, a large town 2 km), and far detail begins at 0.72 of that. It holds the world only while it makes a tile, so edits of the world needn't copy it. After an edit the old tiles stay until the new ones are there.
- **Only where the ground is fine** (`fine_at`: inside a close-up with samples at most 110 m apart). Elsewhere the mesh lies metres above or below the real heights, and houses would float.
- **On by default**, with a switch under Show ("Towns and woods in 3D"). `RG_SCENERY=0` leaves it out. What stands where comes from `rg_pipeline::scenery`.
- **The map's own ink fades** on the way down (`map_ink`, from 7 to 3 km from the eye): lines of roads, sea routes and borders, names and arms of states and provinces. Names of towns, rivers and landmarks stay.
- For pictures: `RG_DOWN=<m>,<tilt>` takes the view down once the ground of `RG_CLOSE_UP` is there.
- **Seen running** (2027-01-01, `img/scenery.jpg`, `img/scenery-river.jpg`, `img/scenery-forest.jpg`): world-1, by wheel from the planet down to Nirahao, capital of 320,000, tilted with the right button. The ground takes three steps (squares of 300, 150 and 50 km, 35, 25 and 17 s in the container); the town then came tile by tile in about 15 s.
- There the view may come as near as 300 m to its target (`FLOOR_M`).
- No scenery on the web: there are no threads.

## Ways of building that the user chooses (2027-01-02, `img/scenery-styles.jpg`)

"Houses" on a town's or a state's card (`Command::SetBuildings`, `alive/edits.rs::HandBuildings`, kept in the world file; a town's own choice beats its state's, that beats its people's). `Site::share`, 0 to 1, is the slider below it.

| Style | What is special | Slider |
|---|---|---|
| Tree city | After Matt's own pictures. One great tree near the market (up to 300 m, `kit/tree_city/great_tree.rs`), homes in giant trees about 50 m apart, their rooms bulge out of the trunks, a walkway 9 m up, rope bridges between neighbors of the same height; towers, a hall, small houses. Woodlanders of the tropics build like this by themselves | Homes in trees |
| Modern city | Streets in a grid, bungalows and rows at the rim, apartments, offices, towers, a TV tower; asphalt with lines, ferries and container ships; no walls, castle or mills | High-rise |
| City of the future | White towers between gardens, domes, one building like a city (`ARCOLOGY`) | High-rise |

Towns under 2,000 people stay low, those under 12,000 get no towers (`Works::new_house`).

**Harbors** (`town/build/harbor.rs`): ships by size of the town, in any color, along the piers and at anchor; cranes from 5,000 people; sea walls with lighthouses from 25,000, only in open water.

**Night** (Show > Night): alpha 1 of a corner's color is a window (`kit::LIT`, one in three stays dark), alpha 2 a strip that glows in its own color (`kit::NEON`), alpha 254 of a cover a street with lamps (`LAMPLIT`). The stars are made up.

**As a file** (`rg-pipeline/src/export_town.rs`, "Save for Blender" on the town's card): a `.glb` of the town with its ground, in meters. Meshes by kind; "Windows" has a material of its own, so a night picture needs only its Emission. Opened and rendered in Blender 5.3.

## Left to do

- **Speed on a real graphics card**: never measured.
- Towns by a river mostly stand some kilometers from the river as it is drawn ("What the world knows").
- Shadows on other houses, on slopes, and under trees at noon (a dark disc).
- Merged blocks stand in until a tile's houses are there; then those appear at once.
- Near tiles of 20,000 pieces draw everything; pieces behind the eye within a tile are only dropped by the GPU.
