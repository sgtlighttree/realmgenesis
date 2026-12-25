# For games and 3D, and the look of the planet (roadmap step 7)

The brief and what is done: `docs/swarm/game-export.md`. This file holds the decisions and the facts looked up, so that nobody has to look them up again. **Built** and **planned** are marked.

## Grid for tabletop games (built)

`rg-pipeline/src/grid.rs`. Hexes (two ways round) or squares of a true size on the ground, numbered, over a regional map.

- For a sheet with a frame: `Grid::svg_group([wide_km, high_km], km_per_unit)` gives one SVG group, with its corner at 0, 0. `Grid::legend()` gives "1 hex = 10 km".
- For a finished SVG: `grid::add_to(svg, [wide_km, high_km], &grid)`.
- For another painter: `Grid::over` gives lines and numbers in km from the north-west corner.
- PNG: draw the SVG (`rg-mcp/src/picture.rs` does that with resvg).
- Try it: `cargo run -p rg-pipeline --release --example grid -- <world.rgworld> <lat> <lon> <wide_km> <high_km> <cell_km> <hex|pointed|square> <out.svg>`

## Masks (core built, tuning unfinished: not for the app yet)

`rg-pipeline/src/masks.rs`, one `Piece` for a close-up (`Piece::of_close_up`) or any place on the planet (`Piece::of_planet`: a flat square, or a face of the cube).

- **Covers** share out each point: forest, grass, desert, tundra, rock, snow, beach, bed (under water). As bytes they add up to exactly 255, what engines want for painted landscapes. Eight, so that they fit into two RGBA pictures. What lies on top takes its share first: snow, beach, rock, tundra, desert, forest, and grass gets the rest.
- **Measures** stand alone: wetness, flow, river plain, slope (degrees = grey · 90 / 255), curvature (128 is even), rivers, lakes, sea.
- Climate decides as on the satellite layer. The ground changes it: low ground beside water (height above the water that the place drains to) and shady slopes are damper, steep ground is bare.
- Between a close-up's own points the ground runs on along a smooth curve, plus small bumps on slopes (none on shores and beside rivers). These bumps are decoration, not simulated.
- The strengths and limits are set by eye, not taken from a source.
- Points on the edge of a cube's face are the same numbers on both faces.
- Try it: `cargo run -p rg-pipeline --release --example masks -- <world.rgworld> <folder> [close-up number | face:0-5] [points]`

Seen in the first pictures (seed 7's close-ups at 53.2 N 7.6 E and 54.3 N 1.5 W, 1024 points), still to fix:

- **Rock is missing**: 0% even in mountains up to 3460 m. The limits for steep ground (`cliff`, `high` in `covers`) are too high for ground 300 m from point to point; tune them on several close-ups.
- **A false strip of grass along the edges** of a close-up. The cause isn't found; the ragged band where it blends into the planet is the first suspect.
- **Forest is almost all or nothing**, with 0 to 1% grass: too few clearings in damp country. Beach is under 1% also on a coast.
- Deserts, planet faces and sizes above 1024 points (the bumps) haven't been looked at.

## Export for game engines (planned)

One export for one engine, so that a folder holds only what that engine needs, with a README. A true-size close-up is 150 km wide: let the person choose the size in the game and a factor for the heights. A level pyramid for the planet: heights are every second point of the finer level, colours and masks a 1-2-1 mean; tiles of 256 cells + 1 point.

### Unreal 5

From the [technical guide](https://dev.epicgames.com/documentation/unreal-engine/landscape-technical-guide-in-unreal-engine) and [importing heightmaps](https://dev.epicgames.com/documentation/unreal-engine/importing-and-exporting-landscape-heightmaps-in-unreal-engine):

- Sizes: 8129, 4033, 2017, 1009, 505, 253, 127 points.
- Heights: 16-bit grey PNG or r16. At Z scale 100 the range is −256 to 255.992 m, grey 32768 is the actor's own height. So **Z scale = metres per grey step · 12800** (1600 for our step of 0.125 m).
- One 8-bit grey picture per layer, as large as the heightmap.
- Tiles are named `name_x0_y0.png`.
- Normal maps have green down there: switch on Flip Green Channel for ours.

### Unity 6

From the [manual](https://docs.unity3d.com/6/Documentation/Manual/terrain-Heightmaps.html), [SetAlphamaps](https://docs.unity3d.com/6/Documentation/ScriptReference/TerrainData.SetAlphamaps.html) and the [source of Import Raw](https://github.com/Unity-Technologies/UnityCsReference/blob/master/Editor/Modules/TerrainEditor/Managed/TerrainWizards.cs):

- Sizes 2^n + 1, 33 to 4097. A `.raw` of 16-bit numbers, Windows byte order.
- Unity divides by **65536**, not 65535: terrain height = (highest − lowest) · 65536 / 65535.
- The file's first row becomes z = 0. North should be +z, so **write the south first**, and Flip Vertically stays off.
- `SetAlphamaps` takes `[y, x, layer]`, y from the south. A small C# editor script should read the JSON and set up terrain, layers and water.

### Godot 4

Godot has no terrain of its own. [Terrain3D](https://terrain3d.readthedocs.io/en/stable/docs/import_export.html) (MIT, 1.1.0 for Godot 4.5 and later) is the usual one:

- Godot reads only 8 bits of a PNG: heights as r16 (lowest and highest are typed in) or EXR.
- Regions of 64 to 2048 points, at most 32 × 32 of them; `vertex_spacing` sets the size.
- By script: `Terrain3DUtil.load_image(file, cache, r16_range, r16_size)`, `data.import_images([height, control, colour], position, offset, scale)`, `data.save_directory(folder)`. The layers go into the [control map](https://terrain3d.readthedocs.io/en/stable/docs/controlmap_format.html).
- It can be tested without a screen: `Godot_v4.6.2-stable_linux.x86_64.zip` and `terrain3d_v1.1.0-stable.zip` download from their GitHub releases and hold Linux builds.

### Mesh (planned)

Own writer for `.glb` (glTF 2.0, no crate needed): Y up, south is +Z. A square of at most 513 × 513 points with separate ground, sea and lakes; the planet as six faces with the heights made taller by a factor.

## The planet as a picture (planned)

- Clouds are worked out once on the processor from rain, wind and storms into one grey picture of the whole globe (about 4096 × 2048), city lights into another from the towns.
- One see-through pass after the rivers: the ray meets the shell of air and the shell of clouds. It gives the edge of the sky, the clouds, the night and its lights. The clouds' shadow and the sun's glint on the sea belong in `shade_ground` (`planet.wgsl`).
- Clouds fade out near the ground. Everything is off by default, so that maps and the pictures the tests compare stay as they are.
