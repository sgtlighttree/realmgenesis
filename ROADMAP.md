# RealmGenesis v2: roadmap

Current state and evidence: `HANDOFF.md`. Detail and history: `docs/session-logs/`. Terrain design: `docs/design/terrain-model.md` and `docs/design/drained-detail-network.md`.

## Direction since s03 (2026-11-04): the R-sequence

Decided in the s03 review (`docs/design/v2-direction-s03.md`; log `docs/session-logs/2026-11-04-s03-project-review.md`). Product: a fantasy-oriented, user-friendly FOSS alternative to Gaea; native-first; Rust stays.

| | What | Status |
|---|---|---|
| **R1** | Un-grid the terrain: resolution coherence, no lattice-bound rivers | **Done differently.** The real cause of "different terrain per resolution" was plate seeds picked by node index (fixed: r 0.38 → 0.93). The straight escarpments were uplift Voronoi steps (fixed: "uplift blend"). Noisy plateaus came from open lakes never eroding (fixed: "plateau dryness"). Drainage jitter tested; off (code kept for R4). |
| **R2** | Raster renderer: heights from the stored raster, per-pixel lighting, zoom floor | **Done.** The detail network was deleted. |
| **R3** | **Coastline conditioning:** import (vector/raster), place/scale on the sphere, draw or edit coastlines, regenerate terrain that fits. Includes the **plausibility pass**: plates fitted to the continents, active coasts (boundary + trench + arc + mountains) vs passive coasts (shelf, rift shape). Active coasts are chosen automatically by default and can be repainted (Matt: "both"). **Bathymetry near the coasts is part of it:** shelf/slope/rise from passive vs active margins, trenches only at active margins and arcs, mid-ocean ridges placed to mirror the rifted coasts. | **Built (s05):** R3.1a plausibility pass, R3.1b strict coasts, R3.2 PNG + SVG import, R3.3 brush (MVP). **Waiting on Matt's feedback.** GeoJSON, polygon rotation, escarpments deferred. |
| **R3b** | **Open-ocean seafloor:** ridge–transform segmentation, fracture zones, abyssal hills, seamount chains; replaces the "unnatural blobs and trenches" (Matt, s02, parked). Fixes the circular validation (age remap and dynamic-topography std were tuned on the bands they're checked against). | Right after R3 (needs R3's plate boundaries). |
| **R4** | Regional bakes ("Gaea mode"): 150–300 m detail in chosen windows, own rivers inside, stored rasters | After R3. Reuses R2's raster path. |
| **R5** | Exports: Blender (16-bit/EXR height + albedo), Illustrator (SVG coasts/rivers/borders), game-engine tiles | After R4 (the heightmap PNG export already exists). |

Then the "alive world" layer (below). Matt, s03: "largely satisfied with land terrain."

## Agents as co-authors: an MCP server / API (Matt, 2026-12-25)

**Asked for:** an MCP/API with which agents help to blend an existing world into RealmGenesis, by hand and creatively. Not a converter: the agent reads what a world already has (a hand-drawn map, a wiki, notes, an Azgaar or other export), makes choices, looks at the result, and corrects it, together with the author.

**Status:** designed and reviewed (`docs/design/agent-api.md`). Stage 1 of 5 is built: a read-only server on a world file, `realmgenesis mcp <world file>` (how to connect it: §6 there). Nothing can be changed through it yet.

What it probably needs, for that document to test:

- **One set of actions for people and agents.** The app already does everything through `Command`s (`rg-app/src/commands.rs`), but that type lives in the app and some jobs (generate, import, close-ups, export) run there. Move the actions that change a world into a core crate without a UI; the app and the server both call them. Undo stays: an agent's step is one ⌘Z.
- **Two ways to run:** beside the open app, so the author watches and can take over, and without a window on a world file.
- **Reading:** the world in words and numbers (the gazetteer has much of it), "what is at this place", search by name, and **pictures** of any view and layer. An agent that can't see the map can't blend creatively.
- **Doing:** place and scale an image or a vector coast (import exists), paint coasts, active coasts, mountains; found, move and rename towns and states; borders, cultures, sounds of languages, religions, roads, landmarks, notes.
- **What the source says stays:** each fact from the old world ("Klerga is a port, three days from X") is kept with its source and checked after every step: kept, bent, or broken, with a list for the author. Fixed things survive a new generation, as hand-made ones do now.
- **Where the old world and the physics disagree** (a river that splits, a desert beside a rain forest), the agent offers choices instead of silently picking one.
- **Safety:** local only, off by default, a copy of the world before the first change.

Open questions for Matt: which world is the first test (Klerga?), and in which forms it exists (images, text, both).

## Where terrain stood (end of s01; superseded where the table above says so)

The terrain is physically grounded and checked against Earth by the same code that scores ours (`examples/earth_reference.rs`):
- **Drainage:** closed depressions 0.00% on the final surface, by construction.
- **Slopes:** mountains 10–18° mean (Appalachian-class), lowlands 2–5°.
- **Hypsometry (emergent, not forced):** > 2 km 9.1%, > 4 km 2.0% (Earth 6–9% / ~2%).
- **Oceans:** mean depth 3626–3709 m across seeds (Earth 3688).
- **Climate:** land runoff 333 mm/yr (Earth ~300).
- **Lakes and erosion:** climate-driven erosion; lakes and closed basins from a water balance; exact mass balance.

## Next: terrain (choose one per session)

1. **Peaks** (the lake-rim half of this item is obsolete: it was about the detail network, deleted in s03)
   - ~~Closed-lake rims leak:~~ valleys of a neighbouring basin cut below the lake level across the macro divide, so water stands as a wall on part of the shore. Fix: inside closed catchments, only wedges draining to that lake count, with a continuous rim at catchment boundaries (beware: min/max compositions can create pits).
   - Peaks top out near 5 km (Earth 8.8). Real summits stand 2–3 km above smoothed plateau levels through deep valley and glacial incision.
2. **Sediment & deltas** *(big scientific step, multi-session)*: transport-limited deposition (Yuan et al. 2019, implicit ξ–q). Alluvial plains, fans and deltas fed by the erosion flux, filled basins, and margin sediment tied to river mouths (today GlobSed's wedge is uniform).
3. **Crustal isostasy** *(fixes "heights fitted" at its root, multi-session)*: crustal thickness from shortening with a 65–70 km cap, Airy isostasy, then flexure (Te 20–40 km). Rock uplift = thickening rate (replaces the exp(−d/L) belts and the 7 km elevation cap). Hypsometry stays a check only.
4. **Endorheic share:** we get 2.3–4.5% of land vs Earth's ~20%. 90–95% of ours is arid (the mechanism is right). Needs a fair Earth measurement at macro resolution (HydroSHEDS-conditioned DEM; the 0.25° test is dominated by resampling artifacts on both sides), a better arid PET than Thornthwaite, and tectonically maintained basins.
5. **Slope–area θ:** ours is −0.04–0.27 vs Earth's 0.19–0.45. Channel heads are relief-capped.
6. **Glacial regime:** ELA "buzzsaw", U-shaped valleys, cirques, fjords. **Seafloor fabric:** ridge–transform segmentation, axial morphology vs spreading rate, ridge-parallel abyssal hills.
7. **Validation debt:** the bathymetry age remap and dynamic-topography std were tuned on the bands they're checked against; Horton/Tokunaga ratios and per-basin HI on the final surface; shelf width and continental-slope gradient.

## Next: the "alive world" layer

From `docs/research/2026-11-02-alive-world-features.md` (licences verified there). In dependency order:
1. Population / habitability.
2. Names (our own phoneme grammars; don't copy FMG's name lists).
3. Burgs, capitals, ports.
4. Cultures (cost-weighted flood fill).
5. States / borders.

Then labels, markers (waterfalls from knickpoints, volcanoes on arcs), roads and trade, provinces, religions, and later military, diplomacy and heraldry.

Licence rules: FMG (MIT), mewo2 (MIT) and mapgen4 (Apache-2.0) may be ported with attribution. watabou TownGenerator and planet_heightmap_generation are GPL-3.0: ideas only. Armoria has no LICENSE file, so hold off. WappenWiki charges are CC BY-NC: blocked.

## Engineering

- **Mobile/web performance (Matt, s01: "pretty bad" on his phone, web preview v7):** measure frame and tile time on the phone first. Then: a lighter detail path for web/mobile (fewer network levels, or the old detail as a quality option), smaller cache budgets on wasm, and the GPU tile port.
- **Tile cost:** network tiles cost 85–240 ms on the CPU (old noise detail: 9–33 ms). Native copes on worker threads; the web build streams slowly. Plan: the GPU port (`rg-gpu`), since the per-patch channel buffers port directly; per-level window reuse across tiles in the meantime.
- **Generation time:** ~6 s at Normal (two climate passes + lakes per step).
- **Cleanup:** retire the old hills/gully detail once the app no longer needs the fallback (the MPL port stays in its own file until removed deliberately). Store macro receivers instead of snapping `flow_dir`.
- **App:** M1c items (close-up albedo, LOD normal seams, picking), tier B climate, vector layer, sculpting.
