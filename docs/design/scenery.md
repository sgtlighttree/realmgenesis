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

## Stages

1. Contract (here). 2. In parallel: models and arrangement with an example that draws them into a PNG; drawing on the globe with the two models that exist. 3. Together in the app. 4. Woods and fields everywhere, not only around towns. 5. Later: shadows, snow on roofs by month, lit windows at night, ships in harbors; export of a town as glTF for Blender.
