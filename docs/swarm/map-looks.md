# Map looks and finished maps (roadmap steps 3 and 4)

Status: **running** (2026-12-25).

## Brief

Read `docs/swarm/COMMON.md` first and follow it exactly. Task name: `map-looks`.

Our maps have one look and no way to finish them. Make maps one would hang on a wall.

**Core (`rg-pipeline`, new folder `src/looks/`, and the SVG writer in `src/vector/`):**
1. **A look as plain data** (serde): colours for land, sea, water lines, borders, roads, relief; fonts; which symbols; paper. Built in: **Atlas** (a good school atlas: layer tints and soft hillshade), **Parchment** (hand-drawn fantasy: warm paper, ink coast with ripples, brown mountains), **Ink** (black on white, for printing and colouring). Later perhaps a dark one. An author can save an own one.
2. **Symbols** for mountains, hills, forests (broadleaf, conifer, jungle), swamps, dunes, drawn by us as vector paths, several variants each, placed by the **real** terrain and climate: a range must read as that range, big peaks as big symbols, rows overlapping correctly from north to south, clear of towns, names, rivers. No raster stamps, nothing taken from others.
3. **Labels** that follow what they name: curved along ranges, rivers and seas, spaced across a state. An author can move, bend, resize, hide a label and write free text (stored, survives "Generate"; keyed by thing).
4. **A finished sheet:** title, frame, compass, scale bar, legend, margins, paper size (A4 to A2, or pixels).
5. **Out:** SVG that stays usable in Illustrator (named groups, text as text; `docs/design/exports-vector.md`), PNG at any size up to 16k, PDF. Look at `resvg`/`usvg`/`svg2pdf` (check version and licence; pure Rust), and fonts under the OFL that we may ship, 2-4 families that suit fantasy maps.

Works for the regional map (`export_region`) first, then the world map. Another agent (`projections`) owns `vector/project.rs`: go through its functions. Write `docs/design/map-looks.md`.

**Judge by eye, hard.** Compare with the best hand-made fantasy maps you can describe. Show the same region of seed 7 in every look.
