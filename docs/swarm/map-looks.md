# Map looks and finished maps (roadmap steps 3 and 4)

Status: **paused** (2026-12-25, 22:55 UTC), code in `docs/swarm/map-looks.patch`.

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

## State

**Landed:** only this file, `docs/design/map-looks.md` (how it works, what the app calls) and `docs/swarm/map-looks.patch` (all code and fonts, made on `bb2bed0`). No code is in the crates yet.

**What the patch has:** `rg-pipeline/src/looks/` with three looks (Atlas, Parchment, Ink), drawn symbols, curved names, title box, scale, legend, compass, frame, old paper; SVG with named groups and texts as texts; PNG up to 16384 pixels, drawn in strips; fonts under the OFL; example `finished_map`.

**Checked:** all of the patch compiles without warnings (on `bb2bed0`). The first version drew region 38,14 (3400 km wide) of seed 7 in all three looks on A3, 7 to 9 s each at 2000 pixels. They look like finished maps already.

**Not checked:** a second round of changes drew the region in Parchment and the world map in Atlas and Parchment (2 to 3 s each), but **nobody has looked at those pictures**. No test, clippy or `world_hash` comparison has been run on any of it, and neither the 16k PNG nor the SVG in Illustrator has been tried.

**The second round tries to fix what the first pictures showed:** a stray coast line across the open sea at the lower left (`Path::blob`), last letters missing on bent names (`Out::label`), hills like the scales of a fish and too few mountains (`place.rs`), state edges along the map's edge, empty rows in the legend box. It also adds volcanoes with their names.

**Next steps, in this order:**
1. In the worktree: `git am --3way docs/swarm/map-looks.patch`, then remove the patch file and the "Not in the code yet" line in the design note.
2. `slot.sh cargo build --release -p rg-pipeline --example finished_map`, fix what no longer compiles on the newer branch.
3. `finished_map <world-7.rgworld> <folder> 38,14,3400 all 2000 "The Eastern Reaches"`, and once with `world`. Look at them, check the list above.
4. Tests of `rg-pipeline`, clippy with `-D warnings`, `world_hash -- --same` before and after; land.
5. Own changes to names (move, bend, resize, hide) and free text: `HandLabel` and `HandText` in `AliveEdits` (serde default, skipped when empty), copied in `set_names`, found again with `AliveEdits::find`; `looks::labels(world, plan)` returns what was placed so that the app can pick one. Test: they survive a file and "Generate".
6. PDF. Plan: write it from the `usvg` tree (paths, clips, opacity, pictures), so that no second `usvg` is needed; `svg2pdf` and `krilla-svg` were behind our version on 2026-12-25.
7. Saving own looks and finished maps in the world; the app's panel once the new shell is in.
