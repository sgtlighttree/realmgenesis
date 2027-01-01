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
| Villages | `town::village` with `rural_per_km2`, one square of level 12 at a time, kept (600 squares); none near towns and within 260 m of a road of the world |
| Roads | As drawn (`alive::bend_roads`), corners rounded over 250 m. Ribbons: 6.5 m main road, 4 m side road, 2 m path. They end where the town's own begin (`Built::edge_m`) |
| Bridges | Where a drawn road meets a drawn river. The kind comes from the nearest `Crossing` of that road within 40 km; over 250 m wide there is never a bridge. At fords and ferries the road stops at the banks |

**Known gaps**
- The world puts its towns on a coarse map (cells of 31 km): river towns stand 4 to 16 km from the river as it is drawn, so most have no river in their scenery.
- Snow is known (`Climate::snow`, share of the months below 0°) but not shown.
- Farmland outside the fields of towns and villages is only open ground, and villages aren't joined to the roads of the world.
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
7. One harbor where deep water (130 m wide) is nearest to the market, at most 18 piers, with quays and boats; water mills where there is land across; windmills on rises outside.
8. Houses along both sides of all streets, main streets first: wall to wall where `close` > 0.42, with gardens further out; then small ones in the yards, and trees. Kinds by `Style`, roofs by quarter.
9. `town/fields.rs`: patches about 165 m wide, ploughed across the slope in strips of 13-30 m, hedges or trees between them, farms; fewer where there are woods.

Size: 45 people to a hectare in a village, 150 from 16,000 on, up to 250; above 600 ha a city only gets fuller. Houses come out at about 4.3 people each (greater cities: 29-41 houses to a hectare); if the first try is off by more than a fifth, it takes more or less ground and starts again (at most 4 tries).

Woods (`woods.rs`): 130 x 130 places on a tile (9 m), shifted rows, each moved a little within its cell: even but without a pattern, and no tile needs its neighbour. Clearings are noise in space. Kinds keep together a little; where it is dense, crowns are larger. A darker floor (48 m squares) makes it a wood instead of trees on a lawn; it is the same for `Far`. Far clumps are 53 m apart with 4-5 triangles to a crown: 25,000 triangles for a tile full of them.

Villages (`town/villages.rs`): `village(square, radius_m, seed, style, rural, land, taken)` gives each square of level 12 (2.4 km) at most one, from the people on a square kilometre outside the towns: 60-450 of them, on the best of a dozen spots (even, dry, water near), with roads towards its three nearest neighbours. It is an ordinary `Site`. 25 squares: 20 ms to find, 60 ms each to lay out. Call it for the squares around the view and lay out only those that are near. Main roads fade out at the edge of a plan, where the map's own line goes on; between villages there is no road yet.

Pictures: `cargo run --release -p rg-scenery --example tabletop -- <folder> [kit|town|close|far|keep|village|desert|city|capital|capital-near|capital-far|castle|capital-harbor|huts|north|desert-near|harbor|mill|woods|woods-far|country]`, without a GPU, 2 seconds each.

Checked by tests (`tests/towns.rs`): the same every time; each piece on one tile; houses dry and apart; no crash on an islet, a mountainside or open water; a city of 900,000 has about 5,900 pieces (near) and 984 (far) on its fullest tile. Densities and sizes are chosen for looks, not taken from a source.

**Left:** lanes from village to village; fields on the far side of wide rivers only reach as far as the raster; streets in the smallest hamlets; reeds, cacti and bridges for side streets are hardly used; a near tile of closed wood has 300,000-400,000 triangles, so only a few may be near at once.
