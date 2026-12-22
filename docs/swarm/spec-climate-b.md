# spec-climate-b: Spec: tier B climate model

Status: **not started** (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it exactly. Task name: `spec-climate-b`.

Goal: a build-ready design for tier B climate (the slower, better climate run once when a world is committed), plus the cheap fixes to tier A that make the biggest visible difference, including a better potential evapotranspiration than Thornthwaite in dry regions (ROADMAP terrain item 4: our closed basins cover 2–4.5% of land against Earth's ~20%).

You own: `docs/design/climate-tier-b.md` and, for a proof, a standalone new module `crates/rg-climate/src/pet.rs` with tests, not used by the pipeline yet (one `mod` line in `rg-climate/src/lib.rs`).

Read `docs/research/2026-11-02-climate-tier-b.md`, all of `crates/rg-climate/src/`, the climate parts of `docs/ARCHITECTURE.md`, and grep HANDOFF.md for tier A's known weaknesses (dry Brazil-like interiors, weak monsoon, cold mid-latitude west coasts in winter, blocky 1° edges). Check the literature for every equation you adopt.

The spec must cover: which model class to build and why (for example a simplified-physics dry or moist dynamical core, or a layered energy-balance plus moisture-transport model), its grid and time step, ocean heat transport and currents, moisture and orographic rain, monsoon, snow and ice albedo, how months of climate are extracted, native CPU threads versus GPU compute and what that costs on an M1 Air (state your basis for any time estimate), determinism and what is committed to the world file, fantasy settings (axial tilt, rotation rate, day length, star brightness, atmosphere), downscaling to the terrain grid with sharper edges, validation against real Earth geography through the existing `earthlike` example with target scores, a staged build order with gates, tests, and failure modes. In the module, implement at least two alternatives to Thornthwaite (for example Hargreaves–Samani and Priestley–Taylor with estimated radiation), verify them against published worked examples (FAO-56), and report what each would do to the dry-land water balance. End with the decisions only Matt can make. Then attack your own design as a hostile reviewer would and record what you changed.
