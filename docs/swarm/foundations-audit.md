# foundations-audit: Hostile audit of our terrain pipeline

Status: **not started** (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it. Exception: Matt has just asked "Are we sure we're using the best foundational terrain gen algorithms right now? Not opposed to an overhaul or a major revision", so for your task the terrain *algorithms* are open for debate even where HANDOFF calls them settled. Task name: `foundations-audit`.

You own: `docs/research/2026-12-22-foundations-audit.md` and, if you need one, a new probe `crates/rg-pipeline/examples/probe_ablation.rs`. Do not change how terrain is generated.

Be a hostile but fair reviewer of our own terrain pipeline, working from code and evidence rather than from what the docs claim. Read `crates/rg-tectonics/src/`, `crates/rg-erosion/src/`, `crates/rg-pipeline/src/lib.rs`, `docs/design/terrain-model.md`, `docs/design/canonical-refine.md`, and grep the session logs for every complaint Matt has made about how terrain looks ("griddy", "floors", "mechanistic", "plateaus", "blobs", and so on).

1. Trace each stage's actual equations, assumptions, resolution and tuned constants. List which outputs are predicted, which are calibrated, and which are checked against the same data they were tuned on.
2. For each visual complaint find its root cause: the input fields (plates, uplift, lithology), the routing on the lattice, the cell size, the solver, the calibration, the refinement, or the renderer. Use ablations through the existing `RG_*` overrides in `examples/common/mod.rs` and the `river_map`, `field_maps`, `find_peaks` and `probe_realism` examples, and look at the PNGs with your own eyes at two seeds. Compare them with real Earth at the same cell size using the approach in `examples/earth_reference.rs` if the network allows it.
3. Answer directly: how much of the remaining unrealism would better erosion fix, how much better uplift and crust, how much finer resolution, how much sediment? Give the ceiling of the current architecture if every existing ROADMAP item were done.
4. Rank the changes by visible improvement per unit of work, and separate what can be fixed in place from what needs an overhaul.

Another agent (`validation`) is measuring drainage laws; use its results if they have landed instead of repeating them. Report the absolute paths of the most telling images.
