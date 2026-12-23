# export-vector: R5b SVG and GeoJSON exports

Status: **landed** (2026-12-23), see `docs/design/exports-vector.md`. Open: cutting states with the coastline, labels, the app button.

## Brief

Read /tmp/claude-0/s/054784669855/scratchpad/SWARM.md first and follow it exactly. Task name: `export-vector`.

Goal: the vector half of ROADMAP item R5: coastlines, lakes, rivers and contours as clean, editable vectors for Adobe Illustrator and GIS tools.
1. Extract coastline and lake polygons (rings with holes) on the sphere from the committed height field, handling cube-face edges, the 180° meridian and polar land correctly.
2. Rivers as connected polylines from source to mouth or confluence with an order and a width attribute, following the same courses the app draws (see `layers::bake_rivers`; factor out shared logic only if it stays byte-identical).
3. Optional elevation contours and hillshade-free biome polygons if time allows.
4. Writers: SVG with named, separate layers that Illustrator shows as layers (check the real convention for that and cite it), in equirectangular plus at least one regional projection; and GeoJSON following RFC 7946 (winding, antimeridian cutting).

You own: a new module folder `crates/rg-pipeline/src/vector/`, an example `crates/rg-pipeline/examples/export_vector.rs`, and `docs/design/exports-vector.md`. Another agent owns raster and tile exports. Allowed hook: a `mod` line in `rg-pipeline/src/lib.rs`. Note that `crates/rg-pipeline/src/svg.rs` is the existing SVG *importer*; a coastline you export should import again and give nearly the same coast, so make that a test.

Leave room for borders: another agent is building states, so define a generic "layer of named polygons" and "layer of polylines" input that borders and labels can use later. Also test: rings close, no self-crossings at the antimeridian, polygon areas match the raster's land area within a small error. Render the SVG to PNG with whatever is available here (Chromium through Playwright works) and look at it. Report absolute paths of samples.
