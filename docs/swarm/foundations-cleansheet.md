# foundations-cleansheet: Clean-sheet terrain engine design

Status: **not started** (cut off while reading, 2026-12-22; nothing written).

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow its working rules (setup, landing, CPU slots, final report), **but skip its instruction to read the project's design docs**: you are the clean-sheet designer and must not be anchored. Task name: `foundations-cleansheet`.

You own: `docs/design/clean-sheet-terrain.md`. No code.

Do not open anything under `docs/design/`, `docs/research/`, `docs/session-logs/`, `HANDOFF.md`, or the source of `rg-tectonics` and `rg-erosion` until Part 2.

Brief: design the best possible terrain generator for a fantasy planet, as if starting today. Requirements: a whole sphere of Earth-like size; a new planet from a seed in about 10 seconds on an M1 MacBook Air (4 performance cores, 16 GB, integrated GPU through wgpu) and up to a few minutes for a final high-quality one; 150–300 m detail on demand in chosen regions; looks natural from orbit down to about 20 km altitude; physically grounded and checkable against Earth, including the ocean floor; rivers, lakes and climate that agree with the terrain; the user can import or draw coastlines, import a hand-drawn heightmap and have it kept exactly or loosely, paint active and passive coasts, and sculpt; deterministic; the same seed looks the same at every resolution; Rust. Built mostly by AI agents with one human judging looks, so stages must be separately testable and visibly checkable.

Part 1: research with primary sources, consider at least three really different architectures (for example a time-stepped tectonic history feeding landscape evolution; a drainage-first or analytical approach; a hybrid with a learned component), score them against the requirements, pick one, and specify it stage by stage: data, equations, grids, algorithms, cost estimates with their basis, user control, failure modes, and how to verify each stage. Land Part 1 before going on.

Part 2: only then read our actual pipeline (`docs/design/terrain-model.md`, `canonical-refine.md`, `coastline-conditioning.md`, `heightmap-import.md`, `docs/ARCHITECTURE.md`, `crates/rg-tectonics/src/`, `crates/rg-erosion/src/`) and write a comparison: where your design beats it, where ours is as good or better, which of our parts could be reused, and a migration path in steps that each leave a working app. Do not edit Part 1 afterwards to look better; put corrections in Part 2.
