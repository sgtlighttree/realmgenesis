# export-raster: R5a raster and tile exports

Status: **not started** (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it exactly. Task name: `export-raster`.

Goal: the raster half of ROADMAP item R5: exports that Blender and game engines can use directly.
1. Equirectangular height as 16-bit PNG and 32-bit float OpenEXR in metres, at a chosen width (for example 8192×4096), with a JSON sidecar (bounds, resolution, radius, scale and offset, sea level).
2. A matching albedo PNG without baked shading, plus land/water and river/lake masks.
3. Game-engine tiles: a simple tile pyramid (choose and justify a scheme) with 16-bit heights and a JSON manifest, edges matching exactly between neighbouring tiles.

You own: new files `crates/rg-pipeline/src/export_raster.rs` and `export_tiles.rs`, an example `crates/rg-pipeline/examples/export_raster.rs`, and `docs/design/exports-raster.md`, which includes short, checked import recipes for Blender (displacement on a sphere and on a plane), Unreal, Unity and Godot, each saying which height range and format it expects. Another agent owns SVG/GeoJSON vector exports, so leave those alone. Allowed hook: `mod` lines in `rg-pipeline/src/lib.rs`.

Start by reading `crates/rg-pipeline/src/{export,layers,palette}.rs`, `docs/design/raster-renderer.md`, and the output spec in `docs/lineage/roadmap-v2-tcotg-era.md`. For EXR, compare a small in-house uncompressed or ZIP scanline writer with the `exr` crate (check licence, dependency weight, wasm) and pick one with a reason. Stream rows so an 8192×4096 export doesn't need gigabytes. Test: round trips, orientation (north up, column 0 at 180° W), tile seams, and that heights sampled from the export match the world's own sampler.
