# river-lines: Zoomed-in river line rendering

Status: **not started** (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it exactly. Task name: `river-lines`.

Problem: zoomed in on a small continent (camera around 2,000 km and closer), rivers are fat blurry strokes. The river distance field is an 8192-wide texture (about 4.9 km per texel) and the shader never draws under about 1.2 texels. See `docs/session-logs/2026-11-14-s09-import-rivers.md` ("Second fault") and `2026-11-10-s08-equirect-patch-fidelity.md` (s08b), `layers::bake_rivers` in `crates/rg-pipeline/src/layers.rs`, `crates/rg-render/src/{planet.rs,planet.wgsl}` and `crates/rg-app/src/app.rs`.

Goal: crisp, thin rivers of sensible on-screen width at every zoom, on the globe and the 2D map, following exactly the same curved courses as now so nothing jumps while zooming. Compare real line geometry draped on the terrain (screen-space-width ribbons with depth bias) with a finer distance field around the camera, consider draping, depth fighting, limb culling, wasm/WebGPU limits and the M1 Air as minimum spec, write the choice up in `docs/design/river-lines.md`, land that, then build it. Keep the far view as it is today, with a smooth hand-over, and keep the old path as a fallback.

You own: `docs/design/river-lines.md`, a new file in `crates/rg-render/src/` (for example `rivers.rs` plus its own `.wgsl`), a new curve-extraction function (put it in a new file `crates/rg-pipeline/src/river_lines.rs`, sharing the curve maths with `bake_rivers` so its output stays byte-identical), and small hooks in `planet.rs`, `planet.wgsl` and `app.rs`. The lead is changing river *routing* in rg-erosion; do not touch that crate.

Verify in the real app: HANDOFF.md ("Visual checks in the container") explains running it natively under Xvfb + lavapipe, and `RG_SHOT`/`RG_SHOT_EXIT`/`RG_SEED`/`RG_LAYER` plus the camera environment variables take screenshots. Installing those apt packages is fine; pick your own display number and stop only what you started. The rg-app build is the heaviest in the project, so build it sparingly. Take before/after shots at three zoom levels, look at them, and report the absolute paths.
