# foundations-survey: Survey of terrain generation foundations

Status: **not started** (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it. Exception: Matt has just asked "Are we sure we're using the best foundational terrain gen algorithms right now? Not opposed to an overhaul or a major revision", so for your task the terrain *algorithms* are open for debate even where HANDOFF calls them settled. Rust, native-first, a spherical planet and the M1 Air as minimum spec stay. Task name: `foundations-survey`.

You own: `docs/research/2026-12-22-foundations-survey.md`. No code.

Survey what exists for planet-scale and large-scale terrain generation as of now (late 2026), using web search and primary sources, not memory: procedural tectonics (for example Cortial et al. 2019 and what followed), uplift-driven erosion (Cordonnier et al. 2016 onwards, Schott et al. 2023, analytical stream-power solutions such as Tzathas et al. 2024, and newer work), GPU and multigrid erosion, sediment and glacial models, landscape-evolution codes from geoscience (FastScape, Landlab, goSPL, Badlands, CIDRE) and global tectonic reconstructions or mantle-driven uplift, orometry- and example-based synthesis, learned generators (diffusion, GAN or autoregressive terrain models, including any planet-scale or infinite ones, with their training-data and weight licences), river-first and drainage-first methods, irregular meshes against lattices, and what Gaea, World Machine, Houdini, World Creator and hobby planet generators actually do.

For each serious candidate give: what it takes in and puts out, realism (with evidence), scale and measured cost on named hardware, control for the user (seeds, drawn coastlines, imported heightmaps), determinism, licence, difficulty in Rust, and how it would work on a sphere with a coarse canonical solve and finer refinement. Then read our pipeline (`docs/design/terrain-model.md`, `docs/design/canonical-refine.md`, `docs/ARCHITECTURE.md`) and give a verdict per stage: keep, upgrade or replace, with the best alternative and your confidence. Mark every claim you could not verify at its source. State what evidence would change your mind.
