# Map looks and finished maps

**In the app:** the Map tab, "Finished map" (`rg-app/src/finished_maps.rs`, `ui/finished_map.rs`). The map is drawn on a thread (about 10 s), shown in place of the planet, and written only with "Save this map", into a folder of its own that never replaces an older one.

Code: `crates/rg-pipeline/src/looks/`. Pictures: `cargo run -p rg-pipeline --release --example finished_map -- <world.rgworld | seed> <folder> <lat,lon,width_km | world> [look | all] [pixels] [title]`.

## What the app calls

- `looks::MapPlan` (serde): title, subtitle, `Extent::{World, Region}`, a `projection` for the whole world (`docs/design/projections.md`), `Paper::{A4, A3, A2, Pixels}`, upright or not, a `Look`, and switches for compass, scale and legend. `MapPlan::new(title, extent, look)` fills in the rest.
- `looks::Look::built_in()`: Atlas, Parchment, Ink. A look is plain data; saving one means writing it as JSON.
- `looks::svg(&world, &plan)`: the map as text. `looks::png(&svg, long_side, out)`: that text as a picture, up to 16384 pixels. `looks::export(...)`: both as files, with the fonts beside them.

## How a map is made

Everything is measured in **points on the page** (1/72 inch), so a symbol, a letter and a line have the same size on A4 and A2, and a larger sheet holds more of them.

1. `page.rs`: where the map lies on the paper, and the projection. It goes through `vector::project`.
2. `survey.rs`: height, slopes, climate and distance to the coast on a fine grid over the page.
3. `draw.rs` marks lines, then puts things down in order of importance. `marks.rs` remembers what is taken: coast, rivers, borders, roads, title box, towns, names of states and seas, town names, mountains, names of ranges and rivers, woods. Each keeps clear of those before it.
4. `place.rs`: mountains are put on the real high points (at most 22% of the land, or a map of the world is nothing but mountains), highest first, size by height above the surroundings; hills where the land is rough but low; woods, marsh, dunes and grass by the climate. All are drawn from north to south, so nearer rows cover farther ones.
5. `names.rs`: a name for a state or a sea looks for the place, angle, bend and size at which all its letters lie inside and little is hidden. Ranges get a curve along the crest, rivers a line beside their course.
6. `sheet.rs`: title box in the corner with the least land, scale, legend with only what is on this map, compass on empty sea, frame, degrees, old paper.

**The sea is drawn over the land.** Borders, roads and rivers may reach a little too far: the sea cuts them off exactly at the coast without clipping, and the file stays easy to change. The margin does the same at the edge of the map.

**Symbols** (`symbols.rs`) are drawn by code from random numbers made from the seed and the place: every mountain is different, and the same world gives the same map. Light comes from the left, hatching lies on the right.

## Fonts

IM Fell English, Alegreya Sans and Almendra, all under the SIL Open Font License, unchanged, with their licences in `src/looks/fonts/`. Texts stay texts in the SVG, so another program needs the fonts installed; `export` writes them beside it.

## Dependencies

`resvg` 0.50 (Apache-2.0 or MIT, already used by `rg-mcp`) draws the PNG, `skrifa` 0.49 (Apache-2.0 or MIT) measures letters.

## Open

See "State" in `docs/swarm/map-looks.md`.

## Maps that stay with the world (2026-12-26)

`WorldParams.maps` holds `KeptMap { id, seed, plan }`; the file has them in its header. The app side is `rg-app/src/my_maps.rs`. A map becomes a kept one with the first change to a name on it or when it is saved as a picture; plain looking around leaves nothing behind. The whole look is stored, so a map is drawn the same when a built-in look changes later. Next: a small picture in the list.

## Own looks, "Make it mine" (2026-12-26)

A copy of any look with its own name, changed under Finished map (`ui/own_look.rs`): colors, lettering, drawings, borders and roads, coast and frame. Undo, redo, "Back to the original" (keeps the name), delete and "Bring back".

- **Core:** `looks/own.rs`. `Part` moves every color that belongs to a thing (ink moves all pen lines), `Letters` and `Stroke` do the same for names and lines. `OwnLook` holds the look and the original it came from.
- **Where they are:** `~/RealmGenesis/looks/<name>.json`, one file a look, so every world has them (`rg-app/src/my_looks.rs`). Kept maps carry their whole look, so deleting or changing a look leaves them alone.
- **Preview:** a map is `Ground` (coast, rivers, borders: slow), `Layout` (where names and drawings go) and the sheet. `sheet_on` reuses the first two; `Layout::fits` says if it can. A change draws a 1100 px draft at once and the full picture after a pause of 0.7 s. Measured on a busy machine: ground 4-7 s, layout 0.5-1.5 s, sheet about 1 s, draft picture about 1 s, full picture about 3 s.
- Whoever changes a world in place must call `finished_maps.forget_ground()`, or the next preview uses the old ground.

### Own drawings and fonts (2026-12-31)

Picture: `img/own-drawings.jpg`.

- **Drawings** ("Drawn by you" under Drawings): SVG or PNG files in place of our mountains, trees, towns…, kind by kind, up to 12 of each; kinds without any keep ours. `looks/stamps.rs`. They live in the look (`SymbolStyle.own`), so a look stays one file and kept maps keep them. What comes in is read by `usvg` and written as a plain copy: no scripts, no links to files (tested). An opaque PNG is taken for a scan: its white paper becomes clear. PNGs are cut to what is drawn and to 512 pixels.
- A drawing stands with the middle of its lower edge on the place and fills the room that ours would have. It keeps its own colors: "Ink" and "Woods" don't change it.
- In the SVG each is written once and then referred to (`<use>`), so a map with thousands of them is 2 MB. In Illustrator they should arrive as symbols (not tried).
- **Fonts** (last line of every menu of letters): `.ttf` or `.otf`, copied to `~/RealmGenesis/fonts/` and read at the start (`rg-app/src/my_fonts.rs`). A look only knows the family's name; where the file is missing, the letters are Alegreya Sans and the menu says "(not here)". `looks/fonts.rs` holds the list for the whole program; files are only added, since the numbers of fonts must stay true. egui can draw with a new font only from the next frame on, and stops the program before that: `pens::drawn_with` asks first.
- **Checked:** a look with eleven drawings of eight kinds and a font from the folder, in the app: the panel, the live map, the finished map; then its SVG, PNG and PDF with `finished_map` (which takes an own look's file now). **Not tried:** the file dialogs themselves (there are none on the cloud machine), Illustrator, the live globe in such a look.

**Checked** in the running app (cloud, software renderer): make a copy of Parchment and of Atlas, change the sea color with the drawn map following, find both looks again after a restart, "Back to the original". The core test compares a recolored map with one drawn from the beginning.
**Not tried in the running app:** fonts and sizes, drawings on a copy of Atlas, borders, frame, undo and redo, renaming, delete and "Bring back", a kept map with an own look.
**Clicks that did nothing** in the scripted runs: egui dropped clicks that took over 0.8 s with slow frames. The limit is gone (`ui/theme.rs`); "Change it" and "Draw the map" work.
**Next:** the untried list, then a color picker in plain words (egui's shows "U8" and R G B).
