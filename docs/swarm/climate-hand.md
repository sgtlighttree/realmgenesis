# Layers and climate by hand (roadmap step 6)

Status: **stopped early** (2026-12-26, usage). See "State" at the end.

## Brief

Read `docs/swarm/COMMON.md` first and follow it exactly. Task name: `climate-hand`.

The climate model works out winds, ocean currents and every month, and the app never shows them. Nor can an author say "this valley is warmer".

1. **Show it.** `rg-climate/src/physics.rs` has winds and currents per month; find out what is kept in the `World` and keep what is needed (memory and file size!). New layers in `rg-pipeline/src/layers.rs`: temperature, rain, snow and climate zones for the year or any month; winds and currents as arrows or, better, as flowing lines (a core function that gives streamlines with speed and warm/cold, for screen and SVG); growing season, dryness, sea ice. Colour scales that are readable, also for the colour-blind, each with its legend (`legend.rs`).
2. **Several layers at once:** how a base (satellite, heights, plain) and overlays (states, climate, rain, …) with own strength combine, in one function for screen, exports and the agent server; the app now bakes one layer into one texture. Propose the least costly way for `rg-render` and build it there.
3. **Climate by hand:** the author paints "warmer / colder / wetter / drier by so much" over an area, or places a rain shadow or a warm current; edits are stored, undone, survive "Generate", and act **before** what follows from the climate (biomes, rivers, erosion if asked, towns). Say clearly what follows and what does not, and how long it takes.
4. **Rocks, ores and food** if time allows: a plain, sourced first version from plates, ages, volcanoes and climate (where coal, iron, gold, salt, gems would be; what the land could feed), as layers and in the gazetteer. Ideas only from World Orogen (GPL).

**You own** `rg-climate`, `layers.rs`, `legend.rs`, `palette.rs`. Write `docs/design/layers-and-climate-by-hand.md`.

## State (2026-12-26)

**Only the model's side is there. Nothing in the pipeline, the renderer or the app calls it, so nothing shows yet.**

In `rg-climate`:
- `by_hand.rs`: `ClimateEdits` (serde; a list of strokes in degrees with radius and `Change`): `Paint` (°C, rain times, all year / summer / winter), `Current` (warm or cold). `climate_by_hand(planet, input, edits)` runs the model with them. `repaint(fields, edits, radius)` lays only the paint on again, without the model; `ClimateFields::before_paint` keeps the climate from before. `for_land()` is meant for "erosion too, if asked" (`shapes_land`).
- `derived.rs`: snow on the ground, months of snow and of sea ice, aridity (P/PET), growing days. Sources are in the comments.
- `ClimateFields::current_u/v`: the currents, mean of the year (the model has no months for them). **In memory only:** `file.rs` doesn't save them, so they are empty after loading.
- Measured on a made-up continent (`by_hand` tests): asked for -8 °C, a cold current made the sea 6.9 °C and the coast 5.3 °C colder, with 0.68 times the rain there.

**Taken out again: a rain shadow** (an unseen wall that holds moist air back). A wall that should stop 80% made the land behind it only 12% drier (and 11% wetter before it): the ground's own moisture and storms fill it up. The code is on the local branch `swarm/climate-hand-wip` (not pushed; worktree `.claude/worktrees/agent-a67ceb71be0925406`, commit 8eaa2a9). Try next: drier ground behind it, or simply paint "drier" on the lee side of the line, as the wind blows.

Smallest stroke that makes sense: one climate cell (about 110 km). A narrower valley gets less than was asked for.

**Not checked:** `world_hash -- --same` after the change (output from before, 199 lines: scratchpad `climate-hand/hash0.txt`, gone with the container). By reading, worlds without edits are the same; the one line of sums that moved is in `water.rs`.

**Next steps, in order:**
1. `WorldParams::climate_by_hand: ClimateEdits`. `run_climate` (`rg-pipeline/src/lib.rs`) takes the edits and calls `climate_by_hand`: the final climate, `normal` and `rerun_climate` get all of them, `erode_canonical` gets `for_land()`. Close-ups run erosion again (`regional.rs`, `crust_history` and `ice_line`), so the world must also keep the edits it was eroded with, as `eroded_under` does for the planet.
2. `file.rs`: edits in the header (only if there are any), chunks `climate.current_u/v` and the two of `before_paint`; bump `WORLD_SCHEMA`. Then `world_hash -- --same`: all but the header and the new chunks must be as before.
3. `layers.rs`: `enum When { Year, Month(u8) }`; layers `Temperature(When)`, `Rain(When)`, `Snow(When)` (with sea ice), `Wind(When)`, `Currents`, `GrowingSeason`, `Dryness`, `Plain`, each with a legend. `rg-mcp/src/picture.rs` uses the old names. Rain's colours go from dark to light to dark again: make them get darker evenly.
4. Flowing lines: evenly spaced streamlines on the sphere, with speed, and warm or cold by how the temperature changes along the line; as a `MapLayer` for SVG.
5. Several layers: keep the base texture as it is; add a texture array of up to four overlays (RGBA, alpha = where it applies) with strength and "areas or picture" in the uniforms, mixed in `albedo()` in `planet.wgsl` before the relief shading. A slider then changes one number, no new bake. The same mix in one CPU function for exports and agents.
6. Rocks, ores and food: not begun. `alive/trade.rs` has invented ore places to replace.
