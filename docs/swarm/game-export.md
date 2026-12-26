# For games and 3D (roadmap step 7), and the look of the planet

Status: items 1 to 3 done in the core, item 4 not started (2026-12-26). See State at the end.

## Brief

Read `docs/swarm/COMMON.md` first and follow it exactly. Task name: `game-export`.

1. **Tiles for game engines.** Notes at the end of `docs/design/exports-raster.md`. For a region or a close-up (what a game really needs) and for the whole planet as six cube faces: 16-bit heights, colour, masks, normal map; sizes each engine wants (Unreal landscape sizes, Unity 2^n+1, Godot Terrain3D); a level pyramid; a README with exact steps for Unreal 5, Unity 6 and Godot 4, checked against their current documentation (cite). Also a mesh (glTF, own writer or a small crate) with textures, for Blender and engines.
2. **Masks that artists use:** forest, grass, desert, rock, snow and ice, beach, wetness, flow, slope, curvature, sediment or river plain. From climate and terrain, soft-edged, that add up where they should. For planet exports and close-ups alike.
3. **Grid:** hexes or squares over a regional map, with numbers, true size on the ground, for tabletop games, in SVG and PNG (another agent, `map-looks`, makes the sheet; give it one function).
4. **The planet as a picture:** `rg-render`: clouds that follow the climate (rain belts, trade winds, storms), a better sky at the edge, sun glint on the sea, a night side with city lights where the people are. Subtle, switchable, off for map work. At 60 frames a second on an M1. Test with lavapipe (`VK_ICD_FILENAMES=/usr/share/vulkan/icd.d/lvp_icd.json XDG_RUNTIME_DIR=/tmp`; see `crates/rg-render/tests/*_gpu.rs`). Another agent (`projections`) works on the 2D map in the same crate: stay with the globe.

**You own** new files `rg-pipeline/src/export_game/`, `src/masks.rs`, `src/grid.rs`, and the globe's shaders in `rg-render`. Write `docs/design/games-and-3d.md`.

## State (2026-12-26)

**Landed**

- **Grid (item 3)**: done, in the app.
- **Masks (item 2)**: done and tuned. `rg-pipeline/src/masks.rs`, example `masks`.
- **Export for engines and the mesh (item 1)**: done in the core for a close-up or any square of the planet: Godot 4, Unity 6, Unreal 5, `.glb`. `rg-pipeline/src/export_game/`, example `export_game`. Checked in Godot; **not** in Unity and Unreal.

What was decided and found: `docs/design/games-and-3d.md`.

**Next steps**

1. The app's panel: `export_game::export` on a worker thread, with a choice of engine, points, width in the game and heights.
2. Someone with Unity 6 and Unreal 5 follows the two READMEs once.
3. Clouds, sky, glint and night lights in `rg-render` (item 4), off by default, with a lavapipe test. Not started.
4. The planet as six faces with a level pyramid. Not started, and only worth it for someone who writes their own engine code.
