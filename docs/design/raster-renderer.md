# R2: raster-displacement globe (design, s03, 2026-11-04)

Status: **proposed**, fresh-context review pending. Parent: `docs/design/v2-direction-s03.md` (R2).

## Goal

Heights come from a **baked raster on the GPU**, not from per-vertex CPU sampling:
- tiles become geometry only (sphere positions + face uv);
- the vertex shader displaces by the raster;
- the fragment shader lights from a baked gradient raster, so normals are per pixel at any zoom.

That removes the CPU height path (detail network, gullies, per-tile sampling), its latency and its UI stalls. It also gives later work one place to write heights: R4's regional bakes override the raster inside their footprint, and R5's exports read the same raster.

**Expectation (for Matt):** at the same data, R2 looks about like today's macro-only Ultra. The macro is the data. R2 buys smoothness at every zoom, no stalls, and the plumbing for regions and exports. *Detail* comes from R1 (routing) and R4 (bakes).

## What stays

Built and working, kept as is:
- the quadtree selection, cache/LRU, culling and horizon test (`rg-render/src/terrain.rs`);
- camera-relative instances (f64 centre − eye on the CPU);
- skirts and the exaggeration uniform, with its orbit → near-ground fade and "keep relief";
- the equirect layer texture for colour (plus its `height_tex`, used by the 2D map);
- the camera and tilt rules.

## Data: `DisplayRaster` (CPU, then GPU)

- **Layout:** 6 faces × (S+1)² samples, **corner-aligned like `CubeField`** (face-edge samples duplicated). Bilinear and bicubic then agree at face edges without cross-face lookups, except for the 1-texel bicubic footprint (see seams).
- **S = 2048** for every preset: ~4.9 km per texel at Earth radius. One code path and predictable memory. For presets coarser than 2048 it's a bicubic upsample.
- **Height:** baked from `TerrainSampler::macro_height` in macro-only mode: Catmull-Rom, brought to 0 at the coast (see "Coasts and shores" at the end; until s11 the coast sign came from the drained surface). This is a *display* cache derived from committed fields; it isn't committed, and it isn't stored in the world file. Region bakes (R4) will be committed and stored.
- **Gradient:** the tangent-plane gradient of h (m/m) in a local (east, north) frame. It's baked by 3D central differences on the sphere (`macro_height(dir ± ε·east)`, etc.), so it crosses face edges correctly; that's the cross-face apron the reviewer asked for. The frame is singular exactly at the poles: there, fall back to a fixed tangent (`normalize_or`); it only affects a pixel or so.
- **GPU formats:**
  - height `R32Float` in a `texture_2d_array` (6 layers), read with `textureLoad` (needs no filterable-float feature);
  - gradient `Rg16Float` array, hardware-filtered (filterable everywhere).
  - Memory: ~100 MB + ~100 MB at S = 2048. The CPU copy is kept (it serves CPU height queries: camera clearance, hover).
  - Later options if memory bites: `R16Uint` heights (0.3 m steps over −11…+9 km), or S = 1024 on Draft/Normal.
- **Bake cost:** 25 M samples. Run it on the generation thread with rayon, as a stage after climate ("display raster" in the console). Estimate 2–5 s on the M1; to be measured. It reruns on load and on relief/sea-level changes that alter the macro.

## Tiles (CPU, trivial)

- The `TileVertex` becomes:
  - `pos` (sea-level sphere point minus the tile centre, f32, as today);
  - `uv` (face uv in raster texel space);
  - `skirt`.
- Per instance: today's `offset`/`morph`/`skirt_m`/`cell_m`, plus the **face layer**.
- `TileGenerator::generate` shrinks to positions + uv (4.4k `uv_to_dir` calls, well under 1 ms), so tiles can generate synchronously in `select` order. Worker threads become optional; keep the queue for now.
- **Error and split:**
  - `child_error_m` comes from the raster: the max |bicubic − bilinear-between-vertices| at cell centres, computed once per tile on the CPU from the `DisplayRaster` copy.
  - **No splitting below `cell ≤ texel / 2`**: past that the mesh only re-samples a smooth spline.
  - Today's τ-px rule stays.

## Shaders (`planet.wgsl`, globe path)

- **Height:** Catmull-Rom over 4×4 `textureLoad`s at the vertex uv (bilinear would crease the geometry at texel scale, the s02 "triangular" look). Indices are clamped within the face. The duplicated edge samples keep same-face edges exact; across a face edge, the one-sided stencil leaves a sub-texel kink, which is hidden by the gradient normals.
- **Geomorph:** as today, morph only the height toward the parent mesh. The parent height at an odd vertex is the mean of the heights at its two parent-grid neighbours' uvs (parity from `vertex_index` on the 65-wide grid; neighbour uv = uv ± one tile cell). That's up to two extra bicubic samples per vertex: about 48 loads, ~2.5 M vertices, fine on the M1 (to be measured).
- **Normal (fragment):** sample the gradient texture (hardware bilinear) at the interpolated uv. Normal = normalize(up − exag·(gₑ·east + gₙ·north)), with east/north from `up` and the same pole fallback. The vertex normal attribute goes away.
- **Rivers:** the existing layer-alpha river overlay. Its zoom fade (built so the detail network's carved valleys took over) is **removed**, so rivers stay visible at all zooms. A vector river layer is a separate later step (it also feeds the SVG export).

## Zoom floor (coverage-based)

- min altitude = max(terrain clearance, texel_m × (viewport_h_px / (2·tan(fov/2))) / M), where M = the allowed magnification (screen px per data texel).
- **texel_m** = the *data* texel: max(raster texel, macro cell). So Normal (31 km cells) floors higher than Ultra.
- **M defaults to 8** (reviewer's rule; ~800 km over a 5 km texel at 1080 px, 45° FOV). It's a slider in the view settings so Matt can push it; R4 regions lower texel_m locally.

## Removed from the app (code stays in git history)

- The "Streamed detail (experimental)" toggle, the `DetailNet` build in `start_tiles`, network root tiles, and the per-vertex sampler call in tiles.
- `rg-terrain`'s detail code (`detail_net.rs`, `erosion_filter.rs`, gullies) stays for the probes until R1 lands. Deleting it is a separate commit after Matt signs off.

## Steps and gates

1. **`DisplayRaster` + bake** (`rg-terrain`). Unit tests:
   - equals `macro_height` at nodes;
   - identical across face-edge twins;
   - gradient vs an analytic field (`d.z · 3000`) within 2%.
2. **Render path:** texture arrays, new vertex/instance formats, WGSL height/geomorph/normal.
   - Gate: same-level neighbours share edge heights (port `shared_edges_match_between_neighbours` to uv sampling), plus `cargo test`/clippy.
3. **App:** drop the detail toggle/network, sync tile generation, split cap, zoom floor + slider, river fade removed, bake stage in the console.
4. **Measure and look** (seed 1 Ultra, Matt's s02 viewpoints):
   - fps orbit/close, idle CPU, RSS (today: 0% idle, 625 MB at Normal);
   - bake time;
   - screenshots at 3 altitudes, compared with s02.
   - Matt judges.

## Risks

- The vertex-shader cost of 16–48 loads: if fps drops, cache the parent heights in a per-tile buffer (CPU-sampled, 17 KB per tile) instead.
- A gradient/height mismatch at face edges (lighting seam): the 3D-difference bake should prevent it; check the 12 edges visually.
- Pole frame: check the poles visually.
- Display S = 2048 vs Ultra's 1024 macro: double bicubic smoothing, harmless.

## Fresh-context review (s03): go with changes. Revised design (supersedes the sections above where they conflict)

Reviewer findings (verified file:line in its report):
- The warp mapping is fine: `CubeField` indexes the warped u (`field.rs:77`), and `uv_bounds` (`cube.rs:106`) subdivides the same u. At S = 2048, tile vertices land on texels for L ≤ 5 and on half-texels at L6. **"cell ≤ texel/2" caps the level at 6** (today `max_level` is 14, `app.rs:561`). The texel size varies up to ~1.7× toward the face corners.
- The GPU-displacement plan had several problems:
  - the bind-group visibility and dimension changes (`planet.rs:150`);
  - skirt vertices break the `vertex_index` parity;
  - **the geomorph rule was wrong** for (odd, odd) vertices: those sit on the a–d diagonal (`tile.rs:205`), so their parent is the mean of (i−1, j−1) and (i+1, j+1);
  - `max_height_m` / `parent_error_m` / `child_error_m` (culling, horizon, skirt, split) had no replacement without a min/max pyramid.
- Camera clearance and the target height (`app.rs:518–547`) and hover (`describe`) must read the same surface as the display.
- The zoom floor must clamp `EarthCamera::distance_m` (eye–target; `earth_camera.rs:35/112`), not altitude. Measuring the texel from the macro cell would floor Normal at ~5000 km, which effectively kills zoom.

**Revised (simpler) design, adopted:**
1. **Heights stay per-vertex on the CPU, sampled from the `DisplayRaster`.** CPU Catmull-Rom on the raster copy (16 reads per vertex, ~70k reads per tile, well under 1 ms) replaces the detail network's 56–240 ms. Unchanged and correct as is: the existing `TileData` (heights, parent heights with the a–d rule, the three error fields, skirts), the vertex format, the vertex shader, culling and geomorph. The diff shrinks to the sampler plus the fragment normals. The vertex shader can take over later (with a min/max pyramid) if a future region resolution needs it.
2. **Per-pixel normals from the baked gradient texture:**
   - a `Rg16Float` `texture_2d_array`, 6 layers of (S+1)², **fragment-only**, with a new clamp sampler and normalised uv `(x + 0.5) / (S + 1)`;
   - the vertex gets a face uv (+ the face layer per instance);
   - this is the visible gain over today: full raster lighting detail at every LOD, including coarse orbit tiles.
3. **One surface everywhere:** tiles, camera clearance/target height and hover all read `DisplayRaster::height(dir)` (the same Catmull-Rom, with the coast as in the last section).
4. **Level cap** = the deepest level whose cell exceeds texel/2 (L6 at S = 2048).
5. **Zoom floor:**
   - clamp `distance_m` to ≥ raster texel × (viewport_h / (2·tan(fov/2))) / M;
   - the texel is the **raster texel**, never the macro cell, so Normal isn't floored at orbit, it just looks softer;
   - M is a slider, default 8.
6. **Web:** a 2049² texture exceeds WebGL2's 2048 limit. The native and WebGPU builds are fine. The web build is optional now (native-first).
7. Height textures: none needed on the GPU for now. Memory = ~100 MB gradient array + ~100 MB CPU height copy.

## Coasts and shores (s11, 2026-12-25)

The planet knows land and sea per cell (31 km at Normal, 10 km at Ultra). A line along the cells is a staircase, so it is drawn between their centres (`rg-terrain/src/coast.rs`):

- **Line:** share of land over the 3 × 3 cells around a place (quadratic B-spline) minus one half, plus noise. Small bends along flat land, larger ones where the land nearby is above 200 m.
- **What stays:** every cell's centre is what it was, and neighbouring cells stay connected (land across a side; sea nearly always across a corner too). So rivers reach the sea and towns stand on land. The bends only take the room that is left at each place.
- **Heights** rise from 0 at the line to their own value at the cells' centres, with no steps, also across the cube's edges (test).
- **Lakes** get their shores by the same rule.
- **Sharp at any zoom:** `bake_coast` writes the two shares (land against sea, lake against land) into a two-channel texture on the cube's faces, six times 2049² at Ultra (50 MB). Every cell's centre is a texel, so no small island is lost. The shader finds the line in it per pixel and takes each side's colour only from pixels of that kind.
- **One rule for all:** exports and close-ups read the same heights. Roads, ships, landmarks and towns ask `rg_terrain::is_land` and `lake_share`, not the sign of a height read between cells: that puts the coast near the sea cell's centre, and roads ran 1% of their length through the shown sea.
- **Still blocky:** climate zones and bare rock, which come from the layer picture's own cells.

## The globe in two passes (s12, 2026-12-28)

The shape's triangles were at most 6 px wide (now 12: the light doesn't come from them any more). Coloured while they are drawn, a pixel is worked out again for every triangle that touches it. So:

1. **Shape:** `vs_tile` draws the tiles into a 4x multisampled depth buffer, no colours.
2. **Colours:** `fs_globe`, one triangle over the whole view, reads the pixel's four depths. Distance = near plane / depth, so place = ray x distance, then everything as on the map. Empty samples give the sky its share at the rim. At a ridge the side with more samples counts, the nearer one if equal; `ground_pixel_m` guesses the size of a pixel on the ground there, for its neighbour lies somewhere else.
3. Rivers, fjords and clouds follow in the same pass as before; the depth buffer is only read.

Times: "Drawing speed" in the s12 log. To measure: Show > Performance > "Measure this view".

## Layers up close (s11, 2026-12-25)

A layer is a picture 2,048 to 4,096 pixels wide, so mixing its pixels blurs and steps every sharp border. `LayerLook` says how a layer is drawn:

- **Picture:** mixed as before (Elevation, temperatures, ...).
- **Areas** (States, Cultures, Religions): the picture is 8,192 wide and has the owners also under water. The shader takes the colour that most of the 3 x 3 texels around have. From afar, where a pixel is wider than a texel, it mixes.
- **ClimateZones** (Köppen): the shader has what the climate's year comes to (`rg-render/src/year.rs`: 1440 x 720, four RGBA16F images, since 2026-12-28; before, all twelve months were added up in every pixel) and classifies four places in each pixel with the heights from the height picture. The rules are in Rust and in WGSL; `tests/zones_gpu.rs` compares them for all 30 classes. Change both. Exports still use the Rust one, at their own size.
- **Satellite:** the same climate, with the ground tones, bare rock and snow of `layers::satellite` in WGSL (`satellite_ground`). Sea and lakes still come from the picture, which is smooth there. Same test.
