# River lines: crisp rivers when zoomed in (2026-12-22)

Status: **built** (measurements at the end); Matt hasn't judged the look yet. Follows s08b (rivers as a distance field) and s09's "second fault".

## Problem

Rivers are a distance field in one world-wide texture, 8192 texels around (about 4.9 km each; the web build has 4096, 9.8 km). The shader can't draw a line thinner than about 1.2 texels, because a distance read between texel centres is up to half a texel off and a thinner line breaks into dashes (s08b). So once a texel is bigger than a screen pixel, every river grows with the zoom.

Arithmetic, for a view 1000 px tall (40° field of view, so 1 px ≈ distance / 1374):

| camera distance | ground per px | texel on screen | headwater width | biggest rivers (size bonus 1.9 texels a side) |
|---|---|---|---|---|
| 6,700 km | 4.9 km | 1 px | 1.2 px | 5 px |
| 2,000 km | 1.5 km | 3.4 px | 4 px | 17 px |
| 700 km | 0.5 km | 10 px | 12 px | 48 px |

The field is right for the far view and wrong for the near one.

## Options

**A. Line geometry.** Each river course is a polyline on the terrain. The vertex shader widens it to a ribbon of a fixed number of *screen pixels*, and the depth test hides what is behind mountains or the planet.

**B. A finer distance field around the camera.** Draw the nearby rivers into a second texture that follows the camera, about one texel per pixel, and read it in the terrain shader as today.

| | A. lines | B. camera field |
|---|---|---|
| Sharpness | exact at every zoom, including regional bakes later (R4) | about one texel, so it needs a texel ≤ a pixel everywhere |
| Tilted views | nothing special | near ground needs far finer texels than the horizon: several nested levels |
| Draping | needs matching heights and a depth bias | perfect by construction |
| Moving the camera | nothing to update | redraw the texture on every move, snapped to its texel grid, or the lines shimmer |
| Memory | about 270 bytes per river reach: about 3 MB at Normal | 2048² × 1–2 bytes × levels, plus a render target |
| WebGPU limits | plain vertex buffers and a 6 KB uniform | an extra render pass, and min-blending into the field |
| Later use | coasts, borders and roads want the same thing (ARCHITECTURE §8: "screen-space-constant strokes in 2D and draped on the globe in 3D") | rivers only |

**Chosen: A.** B's one real advantage is draping, and the ways A can go wrong there are bounded (next section). Also rejected: a bigger world texture. 16384 × 8192 is 128 MB, the largest size the M1 browser probe reported (ARCHITECTURE §2), and it only halves the problem.

## Design

### Courses (CPU, `rg-pipeline/src/river_lines.rs`)

- The curve maths moves out of `layers::bake_rivers` (which stubs are hidden, the Catmull-Rom course, the sideways wander, the size bonus) into one shared type. The distance field and the lines then follow **the same curves**, so nothing shifts when one replaces the other. `bake_rivers` must stay byte-identical.
- Each reach (one node-to-node hop) becomes the field's 8 straight pieces, about 4 km each at Normal. Each point has a direction, a height and a size bonus. One extra point at each end tells the ribbon which way the neighbouring reach runs, so joints line up.
- **Heights come from the terrain mesh, not the smooth surface.** Triangles bridge valley floors, so a line at the true valley height would sink under them. Heights are interpolated along the triangles of the finest tile level the app draws.
- **Lines stop at the coast.** The last hop of a river ends at a node in the sea, up to a cell offshore. A thick stroke hid that; a thin line would show it.

### Ribbons (GPU, `rg-render/src/rivers.rs` + `rivers.wgsl`)

- One instance per piece, four corners each. The shader gets four consecutive points (before, start, end, after) by binding the same buffer four times, one point further each time, and mitres the joints. Neighbouring pieces compute the same corner, so there are no gaps and no double-blended overlaps along a course.
- Edges are anti-aliased from the distance to the centre line in pixels, with the field's own formula.
- **Precision:** points are grouped by cube tile (level 3, up to 384 groups) and stored relative to the group's centre. The CPU sends `centre − eye`, computed in f64, each frame, as terrain tiles do.
- **Culling:** whole groups by view frustum and horizon, with the tile code's own tests.
- **Limb:** no special case. The far side fails the depth test against the near side.
- **Depth fighting:** ribbons are pulled towards the eye by a few pixels' worth of distance, keeping their place on screen. Tile selection keeps the mesh within a few pixels of the finest surface, so the pull is sized in pixels too (8). The hardware depth bias isn't used: on a float depth buffer its size varies with depth. The cost: a river just behind a crest thinner than the pull shows through it. Ridges are at least two cells (about 60 km) wide, far more than the pull.
- **Lighting:** the ribbon runs the same shading function as the terrain under it (slope, rock tint, day side, haze, lat/lon grid), so its colour matches the field's.
- **2D map:** the same buffer, projected to longitude and latitude, drawn up to three times where the view wraps past ±180°. No depth test.

### Width

`half width = 0.6 px + bonus / max(texels per px, 1)`: exactly the field's width where a texel is a pixel, then **constant on screen** while zooming in (1.2 px for headwaters, up to 5 px for the biggest rivers). Real widths aren't used: at these zooms almost every river is narrower than its line.

### Hand-over

Driven by one number per frame, field texels per screen pixel at the view centre (`tpp`; it falls while zooming in):

- `tpp` 1.6 → 1.1: lines fade in over the field;
- `tpp` 1.1 → 0.75: the field fades out under them.

One is always at full strength, so rivers never dim part-way. Both are about the same width there, on the same course. Above 1.6 nothing changes from today and the lines aren't drawn at all. On the web build the field is coarser, so the lines take over from twice as far, which is what it needs.

### Fallback

The field stays, unchanged. It is used alone at every zoom when no lines are loaded or `RenderStyle::river_lines` is off (`RG_RIVER_LINES=0` for comparisons).

### M1 Air budget (estimate, not measured)

Seed 1 at Normal has 11,955 reaches: about 130,000 instances if everything were visible, before culling and only when zoomed in. A terrain tile draws 8,192 triangles plus its skirt, so at worst the lines cost about as much as 30 more tiles. lavapipe timings in the container say nothing about the M1.

## Not covered

- Real widths, once regional bakes (R4) allow zooms where a river is wider than its line.
- Lines through lakes: drawn over the lake, as today.
- The 1.2 px is physical pixels, as today, so half as wide in points on a Retina screen.
- Shores in the colour layer are blocky (about 10–20 km per texel), so a line that stops at the true shore can end a few pixels inside the drawn sea or short of it.

## Measured (container, software Vulkan)

`crates/rg-render/tests/river_lines_gpu.rs` renders 40 made-up rivers on rough land offscreen, 1200 × 800, and measures the picture. It is skipped where there's no GPU.

| view | field, mean width | lines, mean width (intended) |
|---|---|---|
| globe, 5,000 km | 3.6 px | 3.8 px (3.5) |
| globe, 2,000 km | 8.9 px | 3.6 px (3.5) |
| globe, 700 km | 22.4 px | 3.1 px (3.0) |
| map, 50° wide | 3.8 px | 3.8 px (3.5) |
| map, 12° wide | 15.6 px | 3.5 px (3.3) |

- No gaps in any view, including tilted ones and full 35× relief close up. Without the pull towards the eye, the terrain covers half of each line (1.8 px at 2,000 km), and the test fails.
- The pull doesn't make rivers show through mountains: at 35× relief, 700 km and 55° tilt, 32% of the hidden course has paint within two pixels, against 33% for the field, which can't show through.
- In the app (seed 1, Normal), the picture at 12,000 km is byte-identical to the one before this change. Building the lines took 145 ms (11,244 lines from 11,955 reaches).

Not measured: frame time on the M1, and the web build.
