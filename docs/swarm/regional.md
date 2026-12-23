# regional: R4 regional bakes crate

Status: **done** (2026-12-23): `crates/rg-regional`, `docs/design/regional-bakes.md`.

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it exactly. Task name: `regional`.

Goal: move ROADMAP item R4, regional bakes ("Gaea mode": 150–300 m detail in a chosen window, with its own rivers, stored as rasters), from spike to a headless library.

You own: a new crate `crates/rg-regional`, a new example `crates/rg-pipeline/examples/regional_bake.rs` (window on the command line; writes a hillshade PNG, a 16-bit height PNG and a JSON sidecar), and a new design doc `docs/design/regional-bakes.md` that revises `docs/design/regional-detail.md` (leave the old one in place with a pointer line at the top).

Start by reading `docs/design/regional-detail.md`, the M0 spike `crates/rg-pipeline/examples/regional_spike.rs`, the spike results in the s02 session log, `docs/design/canonical-refine.md`, and `crates/rg-erosion/src/{refine,solver}.rs`. ROADMAP R4 now says to reuse `refine` ideas and R2's stored-raster path; decide in the doc what survives from the old plan and why. If the `rg-erosion` functions you need are private, make them `pub` rather than copying them; the lead is editing `solver.rs`, `refine.rs` and `condition.rs` right now, so change visibility only.

Requirements: the bake must agree with the committed macro surface at the window's edges and at large scale, rivers entering the window carry their upstream drainage, coast signs match, and the same window gives the same bytes every time. Cover each with a test on a small window. Keep test and probe runs small (512² or 1024²); do not run 4096². Also spec the storage as optional world-file chunks and the renderer hand-off, but do not implement either: schema changes need a review first. Look at the hillshade PNGs yourself, say honestly what still looks artificial, and report the absolute paths.
