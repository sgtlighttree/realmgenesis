# Layers and climate by hand (roadmap step 6)

Status: steps 1 to 4 are in the core (2026-12-26); the app has to be wired. See "State" at the end.

## Brief

Read `docs/swarm/COMMON.md` first and follow it exactly. Task name: `climate-hand`.

The climate model works out winds, ocean currents and every month, and the app never shows them. Nor can an author say "this valley is warmer".

1. **Show it.** `rg-climate/src/physics.rs` has winds and currents per month; find out what is kept in the `World` and keep what is needed (memory and file size!). New layers in `rg-pipeline/src/layers.rs`: temperature, rain, snow and climate zones for the year or any month; winds and currents as arrows or, better, as flowing lines (a core function that gives streamlines with speed and warm/cold, for screen and SVG); growing season, dryness, sea ice. Colour scales that are readable, also for the colour-blind, each with its legend (`legend.rs`).
2. **Several layers at once:** how a base (satellite, heights, plain) and overlays (states, climate, rain, …) with own strength combine, in one function for screen, exports and the agent server; the app now bakes one layer into one texture. Propose the least costly way for `rg-render` and build it there.
3. **Climate by hand:** the author paints "warmer / colder / wetter / drier by so much" over an area, or places a rain shadow or a warm current; edits are stored, undone, survive "Generate", and act **before** what follows from the climate (biomes, rivers, erosion if asked, towns). Say clearly what follows and what does not, and how long it takes.
4. **Rocks, ores and food** if time allows: a plain, sourced first version from plates, ages, volcanoes and climate (where coal, iron, gold, salt, gems would be; what the land could feed), as layers and in the gazetteer. Ideas only from World Orogen (GPL).

**You own** `rg-climate`, `layers.rs`, `legend.rs`, `palette.rs`. Write `docs/design/layers-and-climate-by-hand.md`.

## State (2026-12-26, second run)

How it works, what follows from a stroke, times and what an app calls: `docs/design/layers-and-climate-by-hand.md`.

**In the core, tested:**
- Strokes in `WorldParams::climate_by_hand`, used by the pipeline, saved (schema 10); `rg_pipeline::climate_by_hand`: `preview`, `apply`, `came_out`, `land_is_behind`. `world_hash -- --same` before and after: only the header (schema number) differs and the currents are new, so worlds without strokes are the same bit for bit. Files from before schema 10 have no currents until the climate runs again.
- Layers for the year or a month, each with a legend.
- `flow_lines`: winds and currents as lines, and as SVG layers.
- Pictures of all of it: `cargo run --release -p rg-pipeline --example climate -- <seed|world.rgworld> <folder> layers`, or `hand <strokes.json>` for before and after.

**Not wired in the app:** strokes, months, lines.

**Next steps, in order:**
1. The app calls the above.
2. Several layers at once: keep the base texture as it is; add a texture array of up to four overlays (RGBA, alpha = where it applies) with strength and "areas or picture" in the uniforms, mixed in `albedo()` in `planet.wgsl` before the relief shading. A slider then changes one number, no new bake. The same mix in one CPU function for exports and agents.
3. Rocks, ores and food: not begun. `alive/trade.rs` has invented ore places to replace.
4. A rain shadow by hand. Tried as an unseen wall that holds moist air back: a wall that should stop 80% made the land behind it only 12% drier, because the ground's own moisture and storms fill it up. Simplest: paint "drier" on the lee side of a line, as the wind blows.

**Known flaws:** tiny polar islands are small wet squares on the rain layer (single climate cells). Near the poles a stroke's narrow parts are as coarse as the climate's cells (110 km).
