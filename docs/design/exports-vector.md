# Vector exports: SVG and GeoJSON (R5b)

Code: `crates/rg-pipeline/src/vector/`. One call does it all:

```rust
rg_pipeline::vector::export_vectors(&world, &VectorOptions::default(), &[], dir, name, &|share| true)
```

It has the shape of `export_raster::export_rasters` (progress callback that can stop it, files
appear only when all are done). The third argument takes extra layers. From the shell:

```
cargo run -p rg-pipeline --release --example export_vector -- <seed | world.rgworld> <folder> [lat,lon,width_km,height_km]
```

| File | What it is |
| --- | --- |
| `<name>_map.svg` | World map, equirectangular, 4096 × 2048: Ocean, Land, States, Coastline, Contours, Rivers, Lakes, State borders on rivers (long dashes, so that the river shows), State borders, State frontiers, Towns, Names (without people: only the ground) |
| `<name>_cultures.svg` | The same with cultures in place of states, and no towns |
| `<name>_climate.svg` | Land and lakes with the winds, the currents (cold, neither, warm) and the ways of the typhoons of three years, a layer for each strength |
| `<name>_coast.svg` | Only the land. **This is the one to edit and import again** as a coast (the importer takes every filled shape as land, even-odd, so the full map with its ocean would come in inside out) |
| `<name>_region.svg` | With `VectorOptions::region`: a rectangle around a place, Lambert azimuthal equal-area. The app's button "Map of this view" writes one by itself (`export_region`), up to 8,000 km across; its outlines are made finer than the world map's (`extract::finer`) and lines and text larger (`Sheet::line`, `REGION_POINT`) |
| `<name>_<layer>.geojson` | One FeatureCollection per layer, plus `places`: seas, lakes, ranges and rivers with a name, as points |

Seed 1 at Normal: 4.4 s, 6.8 MB map, 0.9 MB coast.

## How it works

1. **Outlines** (`extract.rs`). Marching squares on a lattice over the cube-sphere. Points on cube
   edges and corners have one identity, so every lattice edge has exactly two cells and outlines
   close everywhere, with no case for face edges, 180° or the poles. The place where an outline
   crosses a lattice edge is found by halving on the displayed surface (`Ground`, the same as the
   image export). Interpolating between lattice values was tried first: it put coasts offshore,
   0.6% too much land on the test world, because the sea side is steeper than the land side.
2. **Areas with holes.** Connected lattice points form an area; each outline belongs to the area
   on its left. No ring is "the outer one" on a sphere.
3. **Cutting** (`project.rs`). An outline that leaves the map is cut there, and the pieces are
   joined counter-clockwise along the map's edge. The poles and the 180° meridian are just edge,
   and the regional map uses the same code with its frame.
4. **Rivers** (`rivers.rs`) follow the curves the app draws (`river_lines::Courses`). One line per
   river from its source to the shore, to the end of its course, or to the larger river it joins;
   the largest basin goes on at a confluence. Grouped by Strahler order. The line width is a map
   convention (logarithm of the basin), **not** the river's real width.

`spacing_km` (default 8) is how often outlines get a point. At Normal the ground itself has 31 km
cells, so coasts show their steps when enlarged, as in the app; a larger spacing gives simpler
lines with fewer points, a finer world gives finer ones.

## Illustrator and layers

SVG has groups, not layers. **Illustrator opens every SVG as one "Layer 1" with the named groups
inside it, and no attribute changes that:**

- An Adobe community expert on exactly this question (October 2025): not possible, file a feature
  request. [community.adobe.com](https://community.adobe.com/questions-652/how-to-create-g-elements-in-svg-that-are-recognized-as-layers-in-illustrator-817756)
- Illustrator's own SVGs come back as groups too, unless saved with "Preserve Illustrator Editing
  Capabilities", which embeds a proprietary blob.
  [stackoverflow.com/q/6745952](https://stackoverflow.com/questions/6745952/creating-illustrator-top-layers-in-svg),
  [stackoverflow.com/q/56757587](https://stackoverflow.com/questions/56757587/paper-js-adobe-illustrator-svg-layers-compatibilty)

So each layer is one top-level group with a plain name, and
`crates/rg-pipeline/src/vector/groups_to_layers.jsx` turns those groups into layers (File > Scripts >
Other Script). **The script has not been run in Illustrator.** Names in `id` are spelled the way
Illustrator writes them (space = `_`, others `_x23_`), with the plain name in `data-name`. Inkscape
gets real layers through its own `inkscape:groupmode="layer"`.

## GeoJSON

[RFC 7946](https://www.rfc-editor.org/rfc/rfc7946): right-hand rule (§3.1.6), nothing crosses 180°
(§3.1.9), 5 decimals. The RFC ties coordinates to Earth's WGS 84, so GIS tools measure lengths as on
Earth; `area_km2`, `basin_km2` and `length_km` in the properties use the planet's radius.

## Borders and other layers

`MapLayer::polygons(name, style, [(name, rings)])` and `MapLayer::lines(name, style, [(name, points)])`
take unit vectors. Rings need the area on their **left** and no repeated end point, which is what
`rg_realms`' `rings(owner)` promises. `Feature::fill` gives a state its own colour, `group` nests
features, `props` go to the GeoJSON.

Open: state territories run through coastal water and must be cut with the coastline first; there is
no polygon intersection here yet. Border **lines** have the same issue. Labels (points with text)
have no shape type yet.

## Checked

Tests (64-cell world with erosion): land area within 0.04% of the image export's mask and lakes
within 0.25%; no crossing outlines after the cut, 180° and poles included; exported coast imported
again differs on 0.08% of the land area; tributaries end on the river they join; the RFC's rules on
the written GeoJSON text. Seed 1 at Normal rendered in Chromium, world map and a region across 180°.

Not checked: Illustrator, QGIS, Inkscape.
