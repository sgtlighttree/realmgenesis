# spec-vector-sculpt: Spec: vector layer and sculpting

Status: **not started** (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it exactly. Task name: `spec-vector-sculpt`.

Goal: build-ready designs for two app features named in the ROADMAP's Engineering section and never specified: (a) the vector layer (coastlines, rivers, borders, roads, labels and icons drawn crisply over the globe and the 2D map, with picking), and (b) terrain sculpting (brushes that raise, lower, smooth, carve and stamp, with erosion re-run locally).

You own: `docs/design/vector-layer.md` and `docs/design/sculpting.md`. Specs only, no code.

Another agent (`river-lines`) is building crisp river rendering in `rg-render` right now and will land `docs/design/river-lines.md`: fetch and read it, and design the vector layer so that rivers become its first customer without rework. Another (`regional`) is moving regional bakes into a crate and will land `docs/design/regional-bakes.md`; sculpting must say how it interacts with regional windows.

Read `docs/ARCHITECTURE.md`, `docs/design/{raster-renderer,tile-streaming,coastline-conditioning,canonical-refine,heightmap-import,terrain-model}.md`, all of `crates/rg-render/src/`, `crates/rg-app/src/{app,commands,history,tiles,worldgen}.rs`, `crates/rg-app/src/ui/coasts.rs` (the existing brush and edit history), and `crates/rg-tectonics/src/mask.rs` (import layers, pins and freedom).

Vector layer: geometry and styling model, level of detail, line joins and screen-space widths, draping on terrain without z-fighting, limb culling, text (font choice with licence, signed distance fields or another method, curved labels along rivers and across regions, collision handling, constant screen size), icons, picking, the 2D map path including the 180° meridian, wgpu and WebGPU limits, memory and frame budgets for the M1 Air.

Sculpting: what an edit is and where it lives (an edit layer over the committed heights, at which resolution level), how it composes with imports, pins, coast strokes, regeneration and canonical/refine, live preview while dragging, local re-erosion with matching edges, keeping rivers and lakes valid, coast changes, undo memory, file storage, and pen pressure if winit offers it (check).

For each: a staged build order where every stage is visible to Matt, gates, tests, and failure modes. End each doc with the decisions only Matt can make, with your recommendation. Then attack your own designs as a hostile reviewer would and record what you changed.
