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

## Next, in this order

1. **Agents as co-authors, stages 2-5** (Matt asked for this, 2026-12-25). An agent blends a world that exists already (maps, notes, a wiki) into RealmGenesis together with its author. 2: old maps laid on the planet, facts with their source. 3: changes, on a copy, one step = one undo. 4: mountains and rivers by hand. 5: beside the open app.
2. **Mountains and rivers by hand, as tools in the app.** The same work as stage 4 above, and the largest thing an author still can't do: coasts, towns and borders can be drawn, a mountain range can't. No design yet (brief: `docs/swarm/spec-vector-sculpt.md`).
3. **Tiles for game engines**, the last piece of R5, with recipes for Unreal, Unity and Godot (notes: end of `exports-raster.md`).

## Later: terrain

None of these blocks anything. Each makes the land more correct.

- **Sediment that travels:** deltas, fans and margins fed by their rivers. Today basins and river plains fill, but nothing is carried from one place to another. Several sessions; no design yet (`docs/swarm/spec-sediment.md`).
- **Crustal isostasy:** mountain heights that follow from crustal thickness, in place of a limit set by hand (`crust_limit_m`, 7 km). Several sessions; no design yet (`docs/swarm/spec-isostasy.md`).
- **Summit heights** per cell (an 8 km peak hides in a 6 km cell), **trough lakes** on the planet, and **ice sheets** with a shape (`peaks-and-glacial.md` §7, §8). Glaciers that wear down cold mountains are built.
- **Checks still owed:** drainage ratios, shelf width and slope, share of closed basins and slope-area against Earth on today's land. The old numbers for these are from before land had ages.
- **Escarpments** along passive coasts.

## Later: small things

- GeoJSON import.
- Harbours that prefer fjords; two oceans with nearly the same name; notes on armies.
- Sea floor speed at Ultra.
- Web and phone: kept compiling, not designed for (s03). The phone was slow in s01; not measured since.

## Dropped

- **Detail network and its GPU port:** deleted in s03; close-ups do that job.
- **Drainage jitter:** tested, off.
- **Bowls (cirques) in close-ups:** they need 30-50 m cells.

## Licences

FMG (MIT), mewo2 (MIT) and mapgen4 (Apache-2.0) may be ported with attribution. watabou TownGenerator and planet_heightmap_generation are GPL-3.0: ideas only. Armoria has no LICENSE file: hold off. WappenWiki charges are CC BY-NC: blocked.
