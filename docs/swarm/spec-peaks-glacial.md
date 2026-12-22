# spec-peaks-glacial: Spec: peaks and glacial landforms

Status: **not started** (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it exactly. Task name: `spec-peaks-glacial`.

Goal: a build-ready design for ROADMAP terrain items 1 and 6: peaks top out near 5 km (Earth 8.8 km) because real summits stand 2–3 km above smoothed plateaus, and there is no glacial regime (equilibrium-line "buzzsaw", U-shaped valleys, cirques, fjords).

You own: `docs/design/peaks-and-glacial.md` and, for a proof, a standalone new module `crates/rg-erosion/src/glacial.rs` with tests, not called by the solver yet (one `mod` line in `rg-erosion/src/lib.rs`; the lead is editing other files in that crate).

Read `docs/design/terrain-model.md`, `docs/design/canonical-refine.md`, `docs/design/regional-detail.md`, `docs/research/2026-11-02-terrain-erosion.md`, `crates/rg-erosion/src/{solver,refine}.rs` and `crates/rg-climate/src/types.rs`, plus the literature (Egholm et al. 2009 and Mitchell & Montgomery on the buzzsaw; shallow-ice erosion laws; Cordonnier et al. 2023 and similar fast glacial erosion for terrain generation; Deal & Prasicek 2021's sliding-ice stream-power formulation; fjord and overdeepening statistics). Check equations at the source.

The spec must separate what can exist at 31 km cells, at the ~10 km Ultra grid and in 150–300 m regional bakes, and say which feature belongs to which layer: sub-cell summit relief as a committed statistic, for example, versus carved geometry. Cover: the equilibrium line from our climate including a glacial-maximum climate offset, ice routing on the existing receiver stack, the erosion law, fjords against the strict-coast rule and imported coastlines, overdeepened lakes, order of operations with river erosion and calibration, ice-sheet areas, parameters with defaults and ranges, cost, a staged build order with gates, tests, and failure modes. In the module, implement the equilibrium-line field and the stream-power-like glacial incision on plain arrays and verify it against an analytic or published case. End with the decisions only Matt can make. Then attack your own design as a hostile reviewer would and record what you changed.
