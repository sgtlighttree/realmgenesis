# Climate layers, winds and currents, climate by hand (roadmap step 6)

Status: climate by hand, the climate layers, the flowing lines and several layers at once are in the core (2026-12-26). The app doesn't call it yet. Task and state: `docs/swarm/climate-hand.md`.

## 1. Climate by hand: the idea

Like mountains by hand (`terrain-by-hand.md`): what the author wants is stored as strokes, never as the climate that came out. So it survives "Generate" and every detail preset, and undo is a copy of a small list.

Two kinds, which work at different moments:

- **Paint** ("5 °C warmer here, a third less rain; all year, in summer, in winter") is laid over the finished climate. It gives exactly what was asked for, there and nowhere else.
- **A current**, warm or cold, goes into the physics as heat in the sea. The wind decides how far it reaches and what it does to the rain.

## 2. What is stored

`WorldParams::climate_by_hand: ClimateEdits` (crate `rg-climate`, module `by_hand`):

```
ClimateEdits { edits: Vec<ClimateEdit>, shapes_land: bool }
ClimateEdit  { id, seed, enabled, path, width_km, change }
change       = Paint { warmer_c, rain, season } | Current { warmer_c }
```

`id`, `seed`, `enabled`, `path` (unit vectors) and `width_km` mean what they mean for mountains: a stroke counts only on its own seed. `add` refuses what makes no sense, with a sentence for the author; `on(seed)` leaves out what a damaged file brings. Limits: ±30 °C, 0 to 8 times the rain, 100 to 10,000 km wide.

A stroke is full in about the middle half of its width and fades out to the sides. Its edge wanders a little (noise that belongs to the stroke's `id`): a round patch of ice in the sea looked drawn. The climate's cells are about 110 km wide, so a narrower one gets less than was asked for.

`World::eroded_by_hand` holds the strokes that the land was eroded with, beside `eroded_under` for the planet. Close-ups run erosion again and need them.

In the file (schema 10): `climate_by_hand` and `eroded_by_hand` in the header, only if there are any; `climate.unpainted_*` (the climate under the paint), only if there is paint; and the currents, `climate.current_u/v`, always (0.5 MB, twice that on worlds finer than Normal).

## 3. What follows from it, and what doesn't

| | Follows? |
|---|---|
| Climate zones, vegetation, snow, sea ice | At once; the renderer works them out from temperature and rain |
| Towns, farmland, roads, sea routes, borders, names of climate | Yes, when the people are settled again (a few seconds). Their rivers carry the new rain: habitat and boats count it |
| Snow line, glaciers and fjords in the land | Only with `shapes_land` |
| Courses of the rivers, valleys, lakes and inland seas, shape of the mountains | Only with `shapes_land`, and then with the next "Generate" |
| Width of the rivers on the map | No: it goes by the area they drain |

**Why the land stays as it is by default:** rivers share out a continent by every metre, so a little more rain in one valley would change valleys far away (`terrain-by-hand.md` §8). And painting would cost a whole "Generate" instead of milliseconds.

With `shapes_land` on, the strokes are in the climate that erosion runs under. Then the whole planet's land changes a little, because the runoff counts relative to the planet's mean. `land_is_behind(world)` says whether the switch or the strokes have changed since the land was made.

## 4. What it costs

Measured on seed 1, Normal, 2 cores that other work shared, so rather too long than too short:

| | Paint only | With a current |
|---|---|---|
| `preview` | 16 to 29 ms | 17 ms |
| `apply` | 8 to 21 ms | 6.5 s (the model runs) |
| `came_out` | 18 to 42 ms | 7.1 s (the model runs once more, without strokes) |

So `preview` can follow the pointer. `apply` and `came_out` belong off the UI thread as soon as a stroke is a current. Settling the people again comes on top.

What the strokes did there: wet and cooler paint over a desert, 66 -> 391 mm and 15.7 -> 11.8 °C, cold desert (BWk) to cold steppe (BSk). A warm current along a cold west coast: 16.4 -> 22.0 °C in the sea, 6.9 -> 10.9 °C and 920 -> 1,297 mm on the land under the stroke, tundra to a mild oceanic climate.

## 5. What an app calls (`rg_pipeline::climate_by_hand`)

- While drawing: `preview(world, &wanted)`: the climate to draw the globe with (`layers::climate_images_of(world, &preview.climate)` → `set_climate`), and a list of the cells that change, for a coloured patch. Paint is exact. Of a current only the warmer or colder water shows.
- When a stroke ends: `apply(&mut world, &planet, &edits)`. True if the model ran.
- For the list: `came_out(world)`: for each stroke temperature, rain and climate zone, without strokes and now, on land and at sea.
- "Generate" needs nothing: the strokes are in the parameters.

## 6. Layers

`Layer::Temperature`, `Rain`, `Snow` and `Wind` take a `When`: `Year` or `Month(0..=11)`. `Layer::ALL` lists each once, as the year; `layer.at(when)` gives the month and `layer.when()` tells whether a layer has months. New besides these: `Currents`, `GrowingSeason`, `PlantGrowth`, `Dryness`, `Plain` (land and water without colours, for other things on top).

- **Scales** get darker, or lighter, all the way and by about the same with each stop, so they work in grey print and for the colour-blind. `palette::tests::scales_are_even` measures it (CIE L*). Rain used to go dark, light, dark. Temperature stays light at the freezing point and dark to both sides.
- **Over the sea** temperature, rain and wind are paler: without that nobody finds the coast.
- **Legends** of uneven scales are swatches, one for each stop. A bar would squeeze the lower half into a few pixels.
- A month of rain has the same colours as a tenth of it in a year.
- **Plant growth** is what wild plants grow in a year, by warmth and rain alone (the "Miami model", source in `rg_climate::derived::plant_growth_t_ha`). It is not a harvest: no soils, no fields.
- **Currents** are the mean of the upper 500 m, as the climate model has them: a few cm/s. The surface is faster. The legend says so.

## 7. Flowing lines (`rg_pipeline::flow_lines`)

`winds(world, when, spacing_km)` and `currents(world, spacing_km)` give lines on the sphere, about evenly apart (after Jobard & Lefer 1997). Each point has a speed and a `warmth`: by how many °C the air gets colder over the next 1,000 km along the line. Above 1.5 it counts as a warm current, below -1.5 as a cold one. `pieces()` cuts a line where that changes, `heads()` gives the arrow heads as three places each. `wind_layer` and `current_layers` make SVG layers of them, with thicker lines where it flows faster.

Currents never cross the land that is drawn. No winds within 4° of a pole: a flat map would draw them out to its whole width.

## 8. Several layers at once

One base layer, as before, and up to three over it (`rg_render::OVERLAYS`).

- **On the globe and the flat map:** `PlanetRenderer::set_overlays(device, queue, &[Overlay { image, kind }])`, from the bottom up. `image` is what `Equirect::bake` gives for a layer, or `bake_areas` for layers of people; each keeps its own size. `kind`: `Areas` where `layer.lies_as_areas()` (sharp borders; land that is nobody's stays clear), otherwise `Land` or `LandAndWater`. The strengths are in `RenderStyle::overlays`, so a slider costs nothing but a frame. An empty list gives the memory back.
- **In pictures and for agents:** `picture::ground_with(world, view, base, &[Over { layer, strength, water }])`. Not for layers of people, which are outlines there.
- **Same colors in both:** they mix as light (`layers::mix_over`), before the relief's shading. `rg-render/tests/overlays_gpu.rs` compares them.
- Rivers near and far, close-ups, the coast and the grid work as before. Overlays lie over a close-up at the planet's resolution.
- Climate zones over another layer come from the baked picture, not pixel by pixel as when they are the base, so their borders are coarser close up.
- What it costs on a real graphics card is not measured (only software Vulkan here).

