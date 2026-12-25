# Layers and climate by hand (roadmap step 6)

Status: **running** (2026-12-25).

## Brief

Read `docs/swarm/COMMON.md` first and follow it exactly. Task name: `climate-hand`.

The climate model works out winds, ocean currents and every month, and the app never shows them. Nor can an author say "this valley is warmer".

1. **Show it.** `rg-climate/src/physics.rs` has winds and currents per month; find out what is kept in the `World` and keep what is needed (memory and file size!). New layers in `rg-pipeline/src/layers.rs`: temperature, rain, snow and climate zones for the year or any month; winds and currents as arrows or, better, as flowing lines (a core function that gives streamlines with speed and warm/cold, for screen and SVG); growing season, dryness, sea ice. Colour scales that are readable, also for the colour-blind, each with its legend (`legend.rs`).
2. **Several layers at once:** how a base (satellite, heights, plain) and overlays (states, climate, rain, …) with own strength combine, in one function for screen, exports and the agent server; the app now bakes one layer into one texture. Propose the least costly way for `rg-render` and build it there.
3. **Climate by hand:** the author paints "warmer / colder / wetter / drier by so much" over an area, or places a rain shadow or a warm current; edits are stored, undone, survive "Generate", and act **before** what follows from the climate (biomes, rivers, erosion if asked, towns). Say clearly what follows and what does not, and how long it takes.
4. **Rocks, ores and food** if time allows: a plain, sourced first version from plates, ages, volcanoes and climate (where coal, iron, gold, salt, gems would be; what the land could feed), as layers and in the gazetteer. Ideas only from World Orogen (GPL).

**You own** `rg-climate`, `layers.rs`, `legend.rs`, `palette.rs`. Write `docs/design/layers-and-climate-by-hand.md`.
