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

`WorldParams.maps` holds `KeptMap { id, seed, plan }`; the file has them in its header. The app side is `rg-app/src/my_maps.rs`. A map becomes a kept one with the first change to a name on it or when it is saved as a picture; plain looking around leaves nothing behind. The whole look is stored, so a map is drawn the same when a built-in look changes later. Next: the author's own looks (the plan can already hold them; the app finds a look by its name among the built-in ones), a small picture in the list.
