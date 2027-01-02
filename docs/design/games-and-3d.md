# For games and 3D, and the look of the planet (roadmap step 7)

The brief and what is done: `docs/swarm/game-export.md`. This file holds the decisions and the facts looked up, so that nobody has to look them up again. **Built** and **planned** are marked.

## Grid for tabletop games (built)

`rg-pipeline/src/grid.rs`. Hexes (two ways round) or squares of a true size on the ground, numbered, over a regional map.

- For a sheet with a frame: `Grid::svg_group([wide_km, high_km], km_per_unit)` gives one SVG group, with its corner at 0, 0. `Grid::legend()` gives "1 hex = 10 km".
- For a finished SVG: `grid::add_to(svg, [wide_km, high_km], &grid)`.
- For another painter: `Grid::over` gives lines and numbers in km from the north-west corner.
- PNG: draw the SVG (`rg-mcp/src/picture.rs` does that with resvg).
- Try it: `cargo run -p rg-pipeline --release --example grid -- <world.rgworld> <lat> <lon> <wide_km> <high_km> <cell_km> <hex|pointed|square> <out.svg>`

## Masks (built)

`rg-pipeline/src/masks.rs`, one `Piece` for a close-up (`Piece::of_close_up`) or any place on the planet (`Piece::of_planet`: a flat square, or a face of the cube). Both report their progress and can be stopped.

- **Covers** share out each point: forest, grass, desert, tundra, rock, snow, beach, bed (under water). As bytes they add up to exactly 255, what engines want for painted landscapes. Eight, so that they fit into two RGBA pictures. What lies on top takes its share first: snow, beach, rock, tundra, desert, forest, and grass gets the rest.
- **Measures** stand alone: wetness, flow, river plain, slope (degrees = grey · 90 / 255), curvature (128 is even), rivers, lakes, sea.
- Climate decides as on the satellite layer. The ground changes it: low ground beside water (height above the water that the place drains to) and shady slopes are damper, steep ground and ridges are bare, above the last trees sooner than below.
- Between a close-up's own points the ground runs on along a smooth curve, plus small bumps on slopes (none on shores and beside rivers). These bumps are decoration, not simulated.
- The strengths and limits are set by eye, not taken from a source.
- Points on the edge of a cube's face are the same numbers on both faces.
- Try it: `cargo run -p rg-pipeline --release --example masks -- <world.rgworld> <folder> [close-up number | face:0-5] [points]`

Tuned 2026-12-26 on seed 7's close-ups (mountains, two coasts, savanna) and one face of the planet:

- **The false strip of grass along the edges** had two causes. All small valleys at the edge lead out of the close-up, so their height above "their" water was 0 and they passed for river plains; now they take it from the nearest point that knows (`near_edges`). And where a close-up fades into the planet the land is smoother than land is; it is lifted out of the plains there.
- **Rock** went from 0.6% to 9% in the high mountains and 0.2% to 1% in the lower ones: lower limits, and ridges count.
- **Clearings** have their own noise now: 4 to 8% grass in damp forest country.
- **Beaches** are up to 2 points wide on flat shores, none more than 15 m up or down, and none on the whole planet, whose points are 30 km apart.
- Still true: beaches are far under 1% of a close-up 300 km wide.

## Export for game engines (built)

`rg-pipeline/src/export_game/`: `export(world, &What, Engine, dir, name, &report)` writes one folder `<name>_<engine>` with only what that engine needs, and a README.txt with this landscape's numbers filled in. Example `export_game`.

- **`What`**: a close-up or any square of the planet, points (`Engine::sizes`), the width in the game and how many times as high heights are. Usual: about 2000 points, 8 km, 2 × (a land made 20 to 40 times smaller looks flat in true proportion). All meters in the files are the game's; sea level is 0; the middle is at 0, 0.
- **Every engine** gets the color, a normal map against level ground, and eight measures as grey pictures.
- **Godot and Unity** build the landscape with a script we ship, with the beds of lakes in the ground and the water as meshes. **Unreal** goes through its own import, where a script would be more to go wrong: lakes are filled, their beds are in a second heightmap.
- **Not built**: the planet as six faces with a level pyramid. Heights would be every second point of the finer level, colours and masks a 1-2-1 mean, tiles of 256 cells + 1 point. No engine loads that without own code, so nobody can use it yet.
- 4097 points a side take 1.6 GB of memory (measured), so Unreal's 8129 isn't offered.

### Unreal 5

From the [technical guide](https://dev.epicgames.com/documentation/unreal-engine/landscape-technical-guide-in-unreal-engine) and [importing heightmaps](https://dev.epicgames.com/documentation/unreal-engine/importing-and-exporting-landscape-heightmaps-in-unreal-engine):

- Sizes: 8129, 4033, 2017, 1009, 505, 253, 127 points.
- Heights: 16-bit grey PNG or r16. At Z scale 100 the range is −256 to 255.992 m, grey 32768 is the actor's own height. So **Z scale = metres per grey step · 12800**. We take the smallest with two decimals that holds all heights.
- One 8-bit grey picture per layer, as large as the heightmap. Layers show in the import only when the material has them ([Landscape Layer Blend](https://dev.epicgames.com/documentation/unreal-engine/landscape-materials-in-unreal-engine), LB Weight Blend).
- Tiles are named `name_x0_y0.png` (we write one piece).
- Normal maps have green down there; ours for Unreal are written that way. They are then X, Y, Z of the world.
- **Not checked in Unreal itself.**

### Unity 6

From the [manual](https://docs.unity.com/en-us/engine/6000.0/manual/creating-environments/script-terrain/terrain-heightmaps), [SetAlphamaps](https://docs.unity.com/en-us/engine/6000.0/script-reference/unityengine/terraindata/setalphamaps), [SetHeights](https://docs.unity.com/en-us/engine/6000.0/script-reference/unityengine/terraindata/setheights) and the [source of Import Raw](https://github.com/Unity-Technologies/UnityCsReference/blob/master/Editor/Modules/TerrainEditor/Managed/TerrainWizards.cs):

- Sizes 2^n + 1, 33 to 4097. A `.raw` of 16-bit numbers, Windows byte order.
- Import Raw divides by **65536**, not 65535: terrain height = (highest − lowest) · 65536 / 65535. Our script doesn't go through it.
- The file's first row becomes z = 0. North should be +z, so the south is **written first**, and Flip Vertically stays off.
- `SetAlphamaps` takes `[y, x, layer]`, y from the south. `Editor/RealmGenesisTerrain.cs` sets up terrain, one picture or eight layers, sea and lakes.
- **The script has never run in Unity.** It compiles against stand-ins for Unity's classes (written by hand from the documentation), and its reading of heights and lakes was run that way.

### Godot 4

Godot has no terrain of its own. [Terrain3D](https://terrain3d.readthedocs.io/en/stable/docs/import_export.html) (MIT, 1.1.0 for Godot 4.5 and later) is the usual one:

- Godot reads only 8 bits of a PNG: heights as r16 (lowest and highest are typed in) or EXR.
- Regions of 64 to 2048 points, at most 32 × 32 of them; `vertex_spacing` sets the size. A place to import to is rounded to whole regions.
- Which texture lies where goes into the [control map](https://terrain3d.readthedocs.io/en/stable/docs/controlmap_format.html), 32 bits a point: two textures and how much of the second. We write it raw (`control.bin`).
- What the documentation doesn't say, found by trying: the region's size, the spacing and the data folder must be set after the node is in a scene; setting the data folder after an import crashes; textures must be files of their own.
- **Checked** with Godot 4.6.2 and Terrain3D 1.1.0: `build_terrain.gd` run in the editor without a screen, 2000 heights read back from the made scene (all within 0.02 mm), and a picture on lavapipe.
- To do that again: `Godot_v4.6.2-stable_linux.x86_64.zip` and `terrain3d_v1.1.0-stable.zip` from their GitHub releases, about 115 MB.

### Mesh

`Engine::Mesh` writes one `.glb` with our own small writer (`export_game/glb.rs`, glTF 2.0): Y up, south is +Z, meters. At most 513 × 513 points, with pictures of up to 4097; separate meshes for sea and lakes. Checked with Khronos' [glTF validator](https://github.com/KhronosGroup/glTF-Validator) (no errors, no warnings) and by looking at it in Godot; not in Blender (a single town, `scenery.md`, was). The mesh's normals point straight up and the picture of the normals carries the whole slope, so that the light shows every point of the pictures.

## The planet as a picture (built: see `clouds.md`; this was the plan)

- Clouds are worked out once on the processor from rain, wind and storms into one grey picture of the whole globe (about 4096 × 2048), city lights into another from the towns.
- One see-through pass after the rivers: the ray meets the shell of air and the shell of clouds. It gives the edge of the sky, the clouds, the night and its lights. The clouds' shadow and the sun's glint on the sea belong in `shade_ground` (`planet.wgsl`).
- Clouds fade out near the ground. Everything is off by default, so that maps and the pictures the tests compare stay as they are.

## State and next steps (2026-12-26)

Built in the core and on the shared branch: grid (in the app), masks, export for engines, mesh. Not started: the planet as a picture, and the planet as tiles.

Tests of `rg-pipeline` passed before the last rebase, except those under `alive::`, which were left out for lack of time.

1. The app's panel: `export_game::export` on a worker thread. Offer a close-up first: a square of the planet without one is smooth, with points 30 km apart (at 320 cells).
2. Follow the READMEs once in Unity 6 and Unreal 5, and open the `.glb` in Blender.
3. Clouds, sky and glint: built (`clouds.md`). Night lights: dropped, no town before electricity can be seen from space.
