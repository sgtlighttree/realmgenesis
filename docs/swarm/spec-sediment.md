# spec-sediment: Spec: sediment and deltas

Status: **not started** (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it exactly. Task name: `spec-sediment`.

Goal: a build-ready design for ROADMAP terrain item 2, "Sediment & deltas": transport-limited deposition (Yuan et al. 2019, the implicit ξ–q scheme), alluvial plains, fans, deltas fed by the erosion flux, filled basins, and margin sediment tied to river mouths instead of today's uniform wedge.

You own: `docs/design/sediment-and-deltas.md` and, for a proof, a standalone new module `crates/rg-erosion/src/sediment.rs` with its tests, not called by the solver yet (one `mod` line in `rg-erosion/src/lib.rs`; the lead is editing other files in that crate).

Read `crates/rg-erosion/src/{solver,lakes,refine,hypsometry}.rs`, `docs/design/terrain-model.md`, `docs/design/canonical-refine.md`, `docs/research/2026-11-02-terrain-erosion.md`, and the primary literature (Yuan et al. 2019; Davy & Lague 2009; Shobe et al. 2017; Guerit et al. 2019 for the deposition coefficient; delta and shelf progradation models). Check the equations against the papers and derive the discrete form yourself.

The spec must cover: exact equations and units, how the implicit solve works with our receiver stack and with lakes (including lakes that fill up), mass balance including what reaches the sea, delta growth and how a coast may advance despite the strict-coast rule and imported coastlines, interaction with height calibration and with canonical/refine, pinned heightmap imports, parameters with defaults and ranges, cost at resolution 320 and 1024, a staged build order with a gate for each stage, the tests, and the failure modes. In the module, implement the 1D/graph version of the implicit scheme on plain arrays and verify it against an analytic steady state and for exact mass balance. End the doc with the decisions only Matt can make. Then attack your own design as a hostile reviewer would and record what you changed.
