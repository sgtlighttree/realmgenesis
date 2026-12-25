# RealmGenesis v2: roadmap

Checked against the code on 2026-12-25. Current state and evidence: `HANDOFF.md`. History: `docs/session-logs/`. The older roadmap, with its reasoning, is in git (`git show 501f407:ROADMAP.md`).

**The product (s03):** a fantasy-oriented, user-friendly FOSS alternative to Gaea; native-first; Rust.

## Built

| What | Where to read more |
|---|---|
| **R1, R2** Terrain that agrees at every resolution; raster renderer | `docs/design/raster-renderer.md` |
| **R3** Coastlines: PNG and SVG import, brush, active and passive coasts; heightmap import | `coastline-conditioning.md`, `heightmap-import.md` |
| **R3b** Open-ocean sea floor: ridges, fracture zones, seamounts, trenches | `open-ocean-seafloor.md` |
| Land with ages: old and young ranges, plateaus, river plains, inland seas | `ages-pipeline.md` |
| Climate from physics | `climate-physics.md` |
| **R4** Close-ups (150-600 km windows at 150-600 m) with their own rivers and glaciers; fjords on the planet | `close-ups.md`, `regional-bakes.md`, `peaks-and-glacial.md` |
| **R5** Exports: height and colour maps, SVG, GeoJSON, regional maps, gazetteer | `exports-raster.md`, `exports-vector.md` |
| **Alive world**, all eight stages: towns, cultures, states, names, roads and ships, provinces, landmarks, boats, trade, religions, diplomacy, arms, armies; all editable | `alive-world.md`, `alive-world-roads-and-provinces.md`, `alive-world-powers.md` |
| Worlds as files; the same seed gives the same world on every computer | session log s11 |
| **Agents, stage 1 of 5:** a read-only server on a world file | `agent-api.md` §6 |

(All in `docs/design/`.)

## Waiting for Matt

- How it looks and feels: land, sea floor, climate, close-ups, borders, names.
- The SVG in Illustrator: names editable, layers useful?
- Agents: which world first (Klerga?), and may the agent settle small misfits itself and list them (`agent-api.md` §8)? This decides stages 2-5.
- Coats of arms for provinces too? Would Matt draw a lion or an eagle?
- Should a culture keep its language when its starting place shifts a little in a new climate?

## Next: on a par with other map creators (Matt, 2026-12-25)

Who can do what, with sources: `docs/research/2026-12-25-other-map-creators.md`. We lead in the planet itself and in going from the globe down to a valley. We trail in shaping it by hand and in finishing a map. In this order; each step is of use alone.

1. **Everyday things.** Find any name and fly there; measure along a line (km, and days on foot, riding, by ship) and an area; a scale bar; autosave, with the last few copies kept.
2. **Mountains and rivers by hand.** Paint a range, a plateau, a basin; draw a river and the ground gives way to it; a lake where I want one. Move, turn or resize a landmass. All with ⌘Z, and it survives "Generate". The largest gap, and also stage 4 of the agents. Design and review first (brief: `docs/swarm/spec-vector-sculpt.md`).
3. **Map looks.** Atlas, parchment and ink to begin with, on screen and in exports; symbols for mountains, hills and forests, placed by the real terrain and climate; one's own colours, fonts and symbols.
4. **A finished map.** Labels moved, sized, bent, hidden, and free text; title, frame, compass, scale bar, legend; PNG at a chosen size, SVG and PDF.
5. **Projections.** About six (Mercator, Mollweide, Robinson or Winkel Tripel, orthographic, conic, icosahedral), turned to any middle, on screen and in every export.
6. **Layers and climate.** Several layers at once with their own strength; winds, currents and single months (already computed, never shown); a place made warmer, colder, wetter or drier by hand.
7. **For games.** Tiles for engines, with recipes for Unreal, Unity and Godot (notes: end of `exports-raster.md`); masks for forest, grass, rock and snow; a hex or square grid over a regional map.

**Beside it: agents as co-authors, stages 2-5** (`agent-api.md` §6). 2: old maps laid on the planet, facts with their source. 3: changes, on a copy, one step = one undo. 4: with step 2 above. 5: beside the open app. Starts when Matt has answered.

**On purpose not:** battle maps, city and house plans, a stock of thousands of stamps (Inkarnate and Dungeondraft do that), battle and economy simulators, a node graph as in Gaea.

## Later: terrain

None of these blocks anything. Each makes the land more correct.

- **Sediment that travels:** deltas, fans and margins fed by their rivers. Today basins and river plains fill, but nothing is carried from one place to another. Several sessions; no design yet (`docs/swarm/spec-sediment.md`).
- **Crustal isostasy:** mountain heights that follow from crustal thickness, in place of a limit set by hand (`crust_limit_m`, 7 km). Several sessions; no design yet (`docs/swarm/spec-isostasy.md`).
- **Summit heights** per cell (an 8 km peak hides in a 6 km cell), **trough lakes** on the planet, and **ice sheets** with a shape (`peaks-and-glacial.md` §7, §8). Glaciers that wear down cold mountains are built.
- **Checks still owed:** drainage ratios, shelf width and slope, share of closed basins and slope-area against Earth on today's land. The old numbers for these are from before land had ages.
- **Escarpments** along passive coasts.

## Later: small things

- GeoJSON import.
- Rocks, ores and what the land could feed, from the plates, ages and climate we have (World Orogen shows how useful that is; its code is GPL, so ideas only).
- Clouds and a sky for pictures of the planet.
- Harbours that prefer fjords; two oceans with nearly the same name; notes on armies.
- Sea floor speed at Ultra.
- Web and phone: kept compiling, not designed for (s03). The phone was slow in s01; not measured since.

## Dropped

- **Detail network and its GPU port:** deleted in s03; close-ups do that job.
- **Drainage jitter:** tested, off.
- **Bowls (cirques) in close-ups:** they need 30-50 m cells.

## Licences

FMG (MIT), mewo2 (MIT) and mapgen4 (Apache-2.0) may be ported with attribution. watabou TownGenerator and planet_heightmap_generation are GPL-3.0: ideas only. Armoria has no LICENSE file: hold off. WappenWiki charges are CC BY-NC: blocked.
