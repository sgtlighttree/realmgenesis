# spec-isostasy: Spec: crustal isostasy

Status: **not started** (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it exactly. Task name: `spec-isostasy`.

Goal: a build-ready design for ROADMAP terrain item 3, "Crustal isostasy", which fixes "heights are fitted, not modelled" at its root: crustal thickness from shortening with a 65–70 km cap, Airy isostasy, then flexure (effective elastic thickness 20–40 km). Rock uplift becomes the thickening rate and replaces the exponential mountain belts and the 7 km elevation cap; hypsometry stays only as a check.

You own: `docs/design/crustal-isostasy.md` and, for a proof, a standalone new module `crates/rg-tectonics/src/flexure.rs` with tests, not called by the generator yet (one `mod` line in `rg-tectonics/src/lib.rs`).

Read `crates/rg-tectonics/src/{plates,relief,crust,coast,fit}.rs`, `crates/rg-erosion/src/{uplift,hypsometry,solver}.rs`, `docs/design/terrain-model.md`, `docs/design/coastline-conditioning.md`, `docs/lineage/v1-tectonics-v3.md` and `docs/research/2026-11-02-terrain-erosion.md`, and check the literature (isostasy and flexure references such as Turcotte & Schubert or Watts, CRUST1.0 thickness statistics, shortening rates and orogen widths, the critical taper and thin viscous sheet arguments for plateau height).

The spec must cover: the equations and constants with sources, thickening from the fitted plates' convergence over time including width and partitioning, crust types, how erosion unloads the crust (isostatic rebound) inside our implicit solve, flexure on a cube-sphere (choose a solver and justify its cost at resolution 320 and 1024), foreland basins, what happens to the calibration factor, imported heightmaps and coastlines (land that must stay land), parameters and their sliders, expected results against Earth (mean height, share above 2 and 4 km, peak height), a staged build order with gates, tests and failure modes. In the module, implement the flexure solve on a sphere patch or the full grid and verify it against the analytic line-load or point-load solution. End with the decisions only Matt can make. Then attack your own design as a hostile reviewer would and record what you changed.
