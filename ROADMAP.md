# RealmGenesis v2: roadmap

Checked against the code on 2026-12-25; the seven steps on 2026-12-26. Current state and evidence: `HANDOFF.md`. History: `docs/session-logs/`. The older roadmap, with its reasoning, is in git (`git show 501f407:ROADMAP.md`).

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
- Should painted rain also reshape the rivers (off now)?

## Next: on a par with other map creators (Matt, 2026-12-25)

Who can do what, with sources: `docs/research/2026-12-25-other-map-creators.md`. We lead in the planet itself and in going from the globe down to a valley. We trail in shaping it by hand and in finishing a map. In this order; each step is of use alone.

Where they stand (2026-12-26):

1. **Everyday things: done.** Search, measuring, scale bar, autosave.
2. **Mountains and rivers by hand: built.** Mountains, plateaus, lowlands, rivers, lakes; ⌘Z; it survives "Generate" (`terrain-by-hand.md`). Move, turn or resize a whole landmass (`move-land.md`).
3. **Map looks: built.** Seven (parchment, atlas, ink, storybook, watercolor, sea chart, midnight), live and as finished maps, and one's own colors; symbols follow the real terrain and climate, and one's own fonts and drawings (SVG, PNG) can take their place (`map-looks.md`).
4. **A finished map: done.** Names moved, sized, bent, hidden; free text; title, frame, compass, scale, legend; PNG, PDF, SVG; maps stay with the world.
5. **Projections: done.** Ten, on screen and in exports (`projections.md`). **Open:** the d20 is slow at middle zoom.
6. **Layers and climate: done.** Months, winds, currents, up to three layers over the first, climate by hand (`layers-and-climate-by-hand.md`).
7. **For games: built.** Landscapes for Godot, Unity, Unreal and Blender, masks, hexes and squares (`games-and-3d.md`). **Open:** Unity, Unreal and Blender never tried; the planet as six cube faces.

**Then, the feature to perfect (Matt, 2026-12-26): detailed terrain on zooming in.** Close-ups have it (150-600 m cells), but one must ask for each, and there are at most 8. Steps: (1) measure frames per second and the time for one on the M1; (compared with real elevation data and rock structure built in on 2026-12-26: `docs/design/regional-bakes.md`, "Sameness"; the planet itself, 31 km cells, still has none); (2) **done:** when the user zooms in and rests, the view is worked out by itself, only to look at until kept (`docs/design/close-ups.md`); (3) finer than 150 m by going one level deeper inside a close-up; (4) plains and young plateaus less even, the soft frame at the edges gone.

**Then deeper: towns, roads and woods in 3D (Matt, 2027-01-01).** Zoom in until simple low-poly houses, walls, streets, fields and trees stand on the ground, arranged by the world itself from a few dozen models (`docs/design/scenery.md`, `docs/design/img/scenery.jpg`). **The first version is in the app** (2027-01-01). Since 2027-01-02: tree cities, modern cities and cities of the future ("Houses" on a card), harbors with ships, night with lit windows, a town as a file for Blender. Open: speed on the M1, towns that stand beside their rivers. Lanes from villages to the roads and snow in cold wilds are in too.

**Beside it: agents as co-authors, stages 2-5** (`agent-api.md` §6). 2: old maps laid on the planet, facts with their source. 3: changes, on a copy, one step = one undo. 4: with step 2 above. 5: beside the open app. Starts when Matt has answered.

**On purpose not:** battle maps, city and house plans to draw on (the 3D towns are there to look at), a stock of thousands of stamps (Inkarnate and Dungeondraft do that), battle and economy simulators, a node graph as in Gaea.

## Later: terrain

None of these blocks anything. Each makes the land more correct.

- **Terrain controls: built** (Land > Close-ups > "Advanced: shape of the land"; `docs/design/terrain-controls.md`): eight sliders and six presets for the land that comes on zooming in, one set for the whole world. Open: settings of their own for single places.
- **Sediment that travels:** deltas, fans and margins fed by their rivers. Today basins and river plains fill, but nothing is carried from one place to another. Several sessions; no design yet (`docs/swarm/spec-sediment.md`).
- **Crustal isostasy:** mountain heights that follow from crustal thickness, in place of a limit set by hand (`crust_limit_m`, 7 km). Several sessions; no design yet (`docs/swarm/spec-isostasy.md`).
- **Summit heights** per cell (an 8 km peak hides in a 6 km cell), **trough lakes** on the planet, and **ice sheets** with a shape (`peaks-and-glacial.md` §7, §8). Glaciers that wear down cold mountains are built.
- **Checks still owed:** drainage ratios, shelf width and slope, share of closed basins and slope-area against Earth on today's land. The old numbers for these are from before land had ages.
- **Escarpments** along passive coasts.

## Later: small things

- **GeoJSON import: built** (`docs/design/geojson-import.md`): land, lakes, rivers, towns, states, landmarks and names, from our own export, QGIS or Azgaar. Tried with our own export. Open: a try with files of QGIS and Azgaar; towns and states of the world beside those of the file.
- Rocks, ores and what the land could feed (begun 2026-12-26, `rocks-and-ores.md`), from the plates, ages and climate we have (World Orogen shows how useful that is; its code is GPL, so ideas only).
- **Clouds: built** (`docs/design/clouds.md`), on the globe and flat maps, and they drift. **Typhoon tracks: built** (`typhoons.md`). Open: weather that changes from day to day.
- Harbours that prefer fjords; two oceans with nearly the same name; notes on armies.
- Sea floor speed at Ultra.
- Web and phone: kept compiling, not designed for (s03). The phone was slow in s01; not measured since.

## Dropped

- **Detail network and its GPU port:** deleted in s03; close-ups do that job.
- **Drainage jitter:** tested, off.
- **Bowls (cirques) in close-ups:** they need 30-50 m cells.

## Licences

FMG (MIT), mewo2 (MIT) and mapgen4 (Apache-2.0) may be ported with attribution. watabou TownGenerator and planet_heightmap_generation are GPL-3.0: ideas only. Armoria has no LICENSE file: hold off. WappenWiki charges are CC BY-NC: blocked.
