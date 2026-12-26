# Mountains and rivers by hand (roadmap step 2)

Status: **running** (2026-12-25).

## Brief

Read `docs/swarm/COMMON.md` first and follow it exactly. Task name: `hand-terrain`.

Matt can draw coasts, towns and borders, but not a mountain range or a river. This is the biggest gap against every other map creator, and stage 4 of the agents (`docs/design/agent-api.md`).

**What the author can do in the end:** paint a mountain range (a stroke along its crest, with width and height), a plateau, a basin, hills; lower land; draw a river from its source to the sea or a lake, and the ground gives way to it, with a real valley and tributaries that join it; put a lake somewhere; move, turn and resize a landmass. All of it is stored, goes through ⌘Z, survives "Generate" and any detail preset, shows in close-ups, and can be done by an agent as well.

**The idea to test first:** strokes should steer the physics, not sit on top of it. A range is uplift (with an age) for the erosion to carve; a drawn river is a path that the drainage has to follow. Compare that with the simple way (add heights at the end) on real pictures. Coasts already work like this (`rg-tectonics/src/mask.rs`, `coastline-conditioning.md`), and imported heightmaps hold heights exactly (`heightmap-import.md`): read how.

**Order:** (1) a short design in `docs/design/terrain-by-hand.md`: data model, what each tool does to the physics, order of operations, what happens at coarse and fine presets, quick preview while drawing (under 100 ms, may be rough), undo, file, limits. Land it, and tell the lead that it is ready for review. Then go on without waiting. (2) Ranges, plateaus, basins. (3) Rivers. (4) Lakes. (5) Landmass moves.

**You own:** new files in `rg-tectonics`, `rg-erosion`, `rg-terrain`, `rg-pipeline/src/by_hand/`, and hooks in the pipeline. **Checks:** drawn range within 15% of the asked height; drawn river: at least 95% of its course within one cell; no pits; nothing changes far from a stroke (say how far and how much); same result shape at Normal and Ultra.
