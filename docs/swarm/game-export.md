# For games and 3D (roadmap step 7), and the look of the planet

Status: **stopped early** (2026-12-25, usage was running low). See State at the end.

## Brief

Read `docs/swarm/COMMON.md` first and follow it exactly. Task name: `game-export`.

1. **Tiles for game engines.** Notes at the end of `docs/design/exports-raster.md`. For a region or a close-up (what a game really needs) and for the whole planet as six cube faces: 16-bit heights, colour, masks, normal map; sizes each engine wants (Unreal landscape sizes, Unity 2^n+1, Godot Terrain3D); a level pyramid; a README with exact steps for Unreal 5, Unity 6 and Godot 4, checked against their current documentation (cite). Also a mesh (glTF, own writer or a small crate) with textures, for Blender and engines.
2. **Masks that artists use:** forest, grass, desert, rock, snow and ice, beach, wetness, flow, slope, curvature, sediment or river plain. From climate and terrain, soft-edged, that add up where they should. For planet exports and close-ups alike.
3. **Grid:** hexes or squares over a regional map, with numbers, true size on the ground, for tabletop games, in SVG and PNG (another agent, `map-looks`, makes the sheet; give it one function).
4. **The planet as a picture:** `rg-render`: clouds that follow the climate (rain belts, trade winds, storms), a better sky at the edge, sun glint on the sea, a night side with city lights where the people are. Subtle, switchable, off for map work. At 60 frames a second on an M1. Test with lavapipe (`VK_ICD_FILENAMES=/usr/share/vulkan/icd.d/lvp_icd.json XDG_RUNTIME_DIR=/tmp`; see `crates/rg-render/tests/*_gpu.rs`). Another agent (`projections`) works on the 2D map in the same crate: stay with the globe.

**You own** new files `rg-pipeline/src/export_game/`, `src/masks.rs`, `src/grid.rs`, and the globe's shaders in `rg-render`. Write `docs/design/games-and-3d.md`.

## State (2026-12-25)

**Landed**

- **Grid (item 3): done in the core.** `rg-pipeline/src/grid.rs`, example `grid`. The sheet calls `Grid::svg_group`, a finished SVG `grid::add_to`. In the app since 2026-12-26 (`MapPlan.grid`).
- **Masks (item 2): the core and its tests, tuning unfinished.** `rg-pipeline/src/masks.rs`, example `masks`. Nothing calls it. Its known faults are listed in `docs/design/games-and-3d.md`; fix them before anyone gets to see it.
- **`docs/design/games-and-3d.md`:** decisions, and what the engines' documentation says, with links.

**Not started:** the export for game engines and the mesh (item 1), and the planet as a picture (item 4). There is no `export_game/` and no change in `rg-render`; only the plan in the design document.

**Work in progress:** none left outside the shared branch.

**Next steps**

1. Tune the masks: rock, the strip along the edges, clearings, beach. Look at close-ups 0, 2, 3 (coast in the warm belt) and 7 of seed 7's test world, and at one face of the planet.
2. `export_game/`: a `Piece` in, one folder per engine out (sizes, scales and row order are in the design document). Begin with Godot: it can be tested without a screen.
3. The `.glb` writer, checked in Blender's `bpy` or Godot.
4. Clouds, sky, glint and night lights in `rg-render`, off by default, with a lavapipe test.
5. The app's panel, once the new shell is in.
