# Raster exports for Blender, compositing and game engines (R5a)

Code: `rg-pipeline/src/export_raster.rs`. Try it with
`cargo run -p rg-pipeline --release --example export_raster -- <seed | world.rgworld> <folder> [width]`.

## What gets written

For a world called `NAME`, one image grid (`width × width/2`, 8192 × 4096 by default):

| File | Format | Contents |
|---|---|---|
| `NAME_height.png` | 16-bit grey | `metres = (grey − 32768) · 0.5` |
| `NAME_height.exr` | 32-bit float, one channel `Y`, ZIP | metres above sea level, exact |
| `NAME_albedo.png` | 8-bit sRGB | the satellite layer: surface colour without hillshade, rivers not drawn |
| `NAME_land.png` | 8-bit grey | 255 = land (lakes included), 0 = ocean |
| `NAME_lakes.png` | 8-bit grey | 255 = lake |
| `NAME_rivers.png` | 8-bit grey | river lines about one pixel wide, soft-edged; not true widths |
| `NAME.json` | | bounds, size, radius, scale and offset, sea level, height range, file names |

- **Projection:** equirectangular. The top row is north, column 0 starts at 180° W, and pixel centres sit at half steps, so the left and right edges join on a sphere without a doubled column.
- **Surface:** the one the app displays (`terrain_sampler`). At lakes it is the lake bed, as in the app.
- **Real detail:** `world_cell_m` in the JSON is the world's own sample spacing (31 km at Normal). Pixels finer than that only interpolate.

- **The masks never overlap:** a river pixel is dry land, a lake pixel is land. To paint rivers, mix the albedo towards `river_srgb` (in the JSON) by the river mask.

## Decisions

- **Sea level is always grey 32768 and a step is 0.5 m** (1 m if a world's relief passes about ±15 km). The older heightmap export stretches grey from the lowest to the highest point. That is slightly finer, but every world then needs its own numbers typed into the importer. The step is far below what a 5 km pixel can show, and the EXR has the exact values.
- **Land never rounds down to sea level.** `grey > 32768` is land and nothing else is, so the coast in the PNG is the coast in the masks and the EXR.
- **An in-house EXR writer** (about 100 lines, `export_raster/exr.rs`) instead of the `exr` crate (1.74.3, BSD-3-Clause, pure Rust). The crate adds about five crates to the tree for one file layout. If we ever read EXR files, use the crate.
- **ZIP compression saves only about 12%** on exact 32-bit heights (119 MB against 134 MB at 8192 × 4096). Rounding to 1/32 m would bring it to about 85 MB. We keep the exact values.
- **Bands of 64 rows**, so memory doesn't grow with the image: 238 MB peak for the whole process at 8192 × 4096, generation included.

## Checks

- Unit tests: every pixel of both files against the world's sampler, at the position the JSON's formula gives; orientation; bit-exact EXR round trip.
- The reference library (OpenEXR 3.5.5, Python) opens the 8192 × 4096 EXR. It differs from the PNG by at most 0.5 m, and the coast agrees at every pixel.
