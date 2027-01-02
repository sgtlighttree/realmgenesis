# GeoJSON import

Code: `crates/rg-pipeline/src/geojson_in/`, panel: `crates/rg-app/src/ui/geojson_in.rs`.

```rust
let found = geojson_in::read(&bytes, "world_towns.geojson")?;      // what is in it
found.add(another);                                                // one file per layer is usual
let report = geojson_in::bring_in(&found, Choice::all(&found), &mut params, Some(&world))?;
```

`read` sorts the features by what the world can take. `bring_in` writes the chosen ones into
`WorldParams` as **things made by hand**, the same edits the app's tools make. So they are stored,
survive "Generate", and can be changed or removed one by one. There is nothing new in the world file.

## What becomes what

| In the file | In the world | What is lost |
| --- | --- | --- |
| Areas of land | The coast mask, for the whole planet, in longitude and latitude. Kept as a 4096 × 2048 PNG | Detail under 10 km. **Everything else becomes sea** |
| Lakes | Lakes by hand: a band with the same area and length | The shore. Lakes under 80 km across (the narrowest the tool draws) |
| Rivers | Rivers by hand, source to mouth, with their names | Those under 100 km, and all but the 200 longest: every drawn river gets water of its own, and the world adds its own small ones |
| Towns | Towns by hand with name and number of people. A capital founds a state | The smaller of two towns in the same 40 km cell |
| States | Their seat (founded) and painted land, with the name | Detail under 10 km; free land inside. A state without a town inside doesn't come in |
| Landmarks | Landmarks by hand with name and note | Kinds the world doesn't have become "Place" |
| Points of seas, lakes, ranges, rivers | Names by hand; each goes to the nearest of its kind | |
| Provinces, cultures, religions, roads, borders as lines, contours, winds, armies, fjords, zones | Nothing. Counted, with the reason | |

Towns, states and landmarks that the world has made itself stay beside those of the file.

Towns are not checked against the ground, because the ground may be another one once the coast of
the same file is in. A town that ends up in the sea waits, as after any change of the land.

## How a feature is recognized

In this order (`words.rs`):

1. Azgaar's cells (`biome`, `height`, `neighbors`) and zones (`cells`, `color`).
2. The collection's `name`: our export and QGIS write one. The last word that means something counts:
   "Sea routes" are routes.
3. The feature's own `kind`, `type`, `featurecla`, `fclass`, `class`, `category`, `place`, `natural`,
   `waterway`, `layer` or `group`. In a layer of landmarks this one tells which.
4. The file's name: `world_towns.geojson`.
5. What it has: a number of people makes a town, a name or an icon a landmark.

Areas that nothing tells anything about count as land, and the panel says so. Lines don't count as
anything: a road taken for a river would do harm.

## Azgaar's Fantasy Map Generator

Checked in its source (MIT), `src/services/io/export.ts`, commit `8ff82a0` of 2026-12-31:
<https://github.com/Azgaar/Fantasy-Map-Generator/blob/8ff82a07e98015e119b439b08d5cfeab0440b5c5/src/services/io/export.ts>.
The wiki names the same columns, and "island" and "lake" as types of cells:
[GIS data export](https://github.com/Azgaar/Fantasy-Map-Generator/blob/8ff82a07e98015e119b439b08d5cfeab0440b5c5/docs/wiki/GIS-data-export.md).

| Its file | Properties | Here |
| --- | --- | --- |
| Cells | `id, height, biome, type, population, state, province, culture, religion, neighbors` | `type` "island" and "lake" are land. Their states are only numbers: not taken |
| Rivers | `id, source, mouth, parent, basin, widthFactor, sourceWidth, discharge, name, type, group`; `null` for a river without a course | Rivers |
| Markers | `id, type, icon, x, y, name, note, size, fill, stroke` | Landmarks; the note loses its HTML |
| Routes | `id, group, name` | Counted |
| Zones | `id, name, type, color, cells` | Counted |

Its towns ("burgs") have no GeoJSON, only a CSV. QGIS makes points of that, and those come in.
Its map can cover a part of the globe; its coordinates say which part, and the rest becomes sea.

## Coordinates

- Only longitude and latitude. A `crs` other than WGS 84 (CRS84, EPSG:4326) is refused, with the way
  to do it in QGIS. Files whose numbers are all off the globe are refused too; single things off the
  globe are counted.
- Longitudes up to 360 either way are turned around. A step of more than 180° is taken to cross the
  180° meridian, unless it runs along a pole or from edge to edge of the map (-180 to 180), which is
  how outlines are cut there. So an area more than 180° wide needs a point on the way, as any real
  coast has. An outline that goes once around the planet holds the pole of its half.
- Areas are drawn one by one and added. So neighbors close without a seam and areas that overlap
  stay whole.
- Files up to 256 MB. Coordinates are read straight into numbers, not through `serde_json::Value`.

## The app

Drop one or more `.geojson` or `.json` files on the window, or choose them with "Bring my own map…".
The panel counts what there is, with a tick for each kind, and lists what stays out and why. More
files can be dropped while it is open. "Bring in" makes the world again if the ground changes, or
else settles the people again. It is one step for ⌘Z: the two histories (ground and people) get an
entry with the same number, and entries with the same number go together.

## Checked

Small invented files (holes, 180°, both poles, overlaps, a wrong `crs`, things off the globe, the
columns of Azgaar's files) and our own export of a small world with people (seed 7, 48 cells):

- its land as a mask differs on 0.1% of the planet;
- back in the same world: all 2,409 towns in their cells with their people, all names of towns,
  states and nature, all landmarks of the terrain (volcanoes, springs, waterfalls, passes), and
  99.8% of the land cells under the same state;
- **18 of 64 bridges and ferries are lost.** The world finds them on its main roads, which are built
  again when the people are settled, and the import only gives a name to one that is there already.
  Why the roads differ isn't looked into. Towns come back up to half a meter off (5 decimals).

Not checked: the panel, the drop and the single undo in the running app (they compile; only the rule
which entries belong together has a test), a real file from Azgaar's program or QGIS, a file of
100 MB, and "Generate" with the land, lakes and rivers of a file.

## Open

- Bridges and ferries (above): bring them in by hand, without a second one where the world has it.
- Land as a part of the world, with the rest of the coasts kept. Now it is the whole planet.
- States of Azgaar's cells: join the cells of a state, and take its name from elsewhere.
- Cultures, religions and provinces have paint by hand, but need a hearth, a holy city or a seat.
- How much 200 drawn rivers slow down "Generate" isn't measured.
