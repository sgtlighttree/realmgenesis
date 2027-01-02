# HANDOFF

The current state, for the next session. History lives in `docs/session-logs/`. The newest log is the detail behind this file. **What to do next: `ROADMAP.md`.**


**Newest (2027-01-01): towns, woods and roads in 3D** (Matt's "ultra deep zoom"): zoom in on a town on the globe (`docs/design/scenery.md`, `docs/design/img/scenery.jpg`, crate `rg-scenery`, `rg-pipeline/src/scenery.rs`, `rg-render/src/scenery.rs`, `rg-app/src/scenery.rs`). Since 2027-01-02 also tree cities, modern and future cities, harbors, night, "Save for Blender" (`docs/design/scenery.md`, "Ways of building"). Never measured on a real graphics card: **Matt's M1 test is on hold until he says so**. **GeoJSON import** (`docs/design/geojson-import.md`; drop a file on the window). No agents are at work. **Sliders for the shape of the land** (Land > Close-ups > Advanced; `docs/design/terrain-controls.md`).

**Before that (2026-12-31): seven looks live and finished** (new: Storybook, Watercolor, Sea Chart, Midnight), "Finish" beside the layer menu, and the findings of two fresh reviews fixed, three of which could lose work (`rg-app/src/before.rs`, `close_ups.rs`; end of the s12 log). **Move, turn and resize a landmass** (Land > Whole landmasses; `docs/design/move-land.md`, `docs/design/img/move-land.jpg`).  **Clouds are on flat maps too and can drift with the wind** (Show > Clouds > Drift; `docs/design/clouds.md`, `docs/design/img/clouds-map.jpg`). **Typhoon tracks** (`docs/design/typhoons.md`), in the app, on town cards, in the clouds and in `_climate.svg`. **Own drawings and fonts in map looks** (`docs/design/map-looks.md`, `docs/design/img/own-drawings.jpg`); the file dialogs need a try on the Mac. **Detail shows a rough version first**, after about a third of the time (`docs/design/close-ups.md`, `docs/design/img/rough-first.jpg`).

**Before that (2026-12-28, evening): the looks Parchment, Atlas and Ink are live**, in the layer menu over the view ("Drawn maps"), on the globe and flat maps, with mountains, woods, houses, borders and lettering of each look (`docs/design/img/live-parchment.jpg`; parts and files at the end of the s12 log). **Detail on zooming in works on Retina screens** (it never came there), and the wheel on the globe zooms to the pointer. Matt has "Performance is great" for the speed work below. **Next:** Matt's look at both on the M1.

**Before that (2026-12-28, later): drawing speed. 60 fps on GitHub's Mac in every view tried, the whole window turning at full sharpness** (it was 3-6 fps on the globe and 15 on the map on Matt's M1). How: the globe in two passes (shape, then each pixel coloured once), no freeze when a close-up arrives, the climate's year and the valleys' shade worked out beforehand, no small rivers sent that don't show, a coarser mesh, helper threads in the background class (`rg_geo::priority`; use it wherever threads are started). New window **Show > Performance** (card's clock, sharpness, softer while moving, switches, "Measure this view", X-ray views). Numbers and causes: "Drawing speed" at the end of the s12 log. `.github/measure-on-mac.sh` measures on a real Mac at every push (job `native`, macOS; artifact `drawing-speed`); when GitHub has no Mac free, the job is cancelled after 15 minutes: push again later.

**Before that (2026-12-28):** **clouds over the globe**, half worked out, half real: the planet's own wind, warmth and rain shape fronts and storms, pieces of real satellite pictures give the texture, real typhoons among them (`docs/design/clouds.md`, `docs/design/img/clouds-blend.jpg`; noise alone looked "perlin-y" to Matt, who asked for the blend): Show > Clouds, "Another day", months; also in the map export. Night lights are dropped (Matt). **Next:** Matt's look at them in the app.

**Before that (2026-12-27, late night):** wide collision belts bend, rise in ranges and leave low blocks between them, instead of one even block of ridges with a straight edge (`ranges_and_blocks` in `rg-erosion/src/transient.rs`, `docs/design/img/belts.jpg`); bare rock on high ground begins gradually (`satellite` in `layers.rs`); edges of plateaus have bays and spurs instead of ruled lines (`holds_out` in `refine_aged.rs`, `docs/design/img/scarps.jpg`); rims reached late no longer stand as walls (`rims_like_plateaus` in `transient.rs`, `rims.jpg`). Matt on the land: "feels like actually looking at Google Earth now".

**Before that (2026-12-27, night):** new worlds have natural divides, no more tablelands shaped like an octagon, longer ranges, desert lakes with natural shores, and shelves that fill bays and thin out at capes (`docs/design/img/shelves.jpg`) (`refine_aged.rs`, `docs/design/img/regional/{divides,desert-lake}.jpg`).

**Before that (2026-12-27, evening):** rivers seen from afar no longer climb in stairs (`relaxed` in `rg-pipeline/src/river_lines.rs`, `docs/design/img/regional/rivers-far.jpg`); coasts bend more; mouths fade into the sea; exports show close-ups in the app's colours. **New worlds have natural coasts** instead of round arcs with pointed capes (`inside` in `rg-tectonics/src/crust.rs`, `docs/design/img/coasts.jpg`, measured against Earth in the s12 log). **Next:** angular desert lakes, clouds. The goal (natural land, no artificial look) waits for Matt's eye on rivers, deltas and coasts.

**Before that (2026-12-27):** rivers wind and leave oxbow lakes (`rg-pipeline/src/meanders.rs`), large ones build deltas and split into arms (`deltas.rs`, close-ups version 14), with sand bars and mud in photos; no pits in the sea off steep coasts. Pictures: `docs/design/img/regional/rivers-wind.jpg`, `deltas.jpg`. **Next: the photo look (new colours, beaches, mud) in exports and finished maps, then clouds.** Waiting on Matt's word on rivers and deltas (the goal: natural land without an artificial look).

**Earlier (2026-12-27):** **a new solver for close-ups (version 11): valleys compete for land**, so the land no longer looks fractal or combed; it is beside the real Rockies in `docs/design/img/regional/compete.jpg` ("A new solver" in `docs/design/regional-bakes.md`). Rivers and valleys bend, fjords have bays, squares of detail pass into each other without blur, tilted views have land to the horizon, and **near views get squares of 50 km, points 49 m apart**, that keep the land of the one around them (`docs/design/close-ups.md`). Ground colours vary up close (Satellite), and fault fronts are worn back instead of ruler-straight. Matt: "Looks better", then "starting [to] look like shots from a really high airplane or from the ISS". After nine climates: "The contrast isn't great but they do look better still, so next would probably be smarter and better shaders and graphics": that is the current work (done: light, tone curve, sky and haze, see the end of the s12 log; flat map too, creeks faint on Satellite; ground texture; close-ups version 13: no straight creases along coasts, no pits in the sea beside them; beaches; Matt: "The land looks a lot natural now"; next: the same colours in exports, clouds; speed on the M1 unmeasured). The goal "natural, earth like terrain" waits for Matt's word; so does the speed on the M1. A fresh-context review of the solver and of `closer.rs` is due (agents only when Matt asks).

**Before (2026-12-26 evening):** close-ups got rock layers, faults, uneven blocks and flat valley floors ("Sameness" in `docs/design/regional-bakes.md`), then steeper crests and valleys that follow the rock ("Still a bit uncanny", same file; it says what is still off), and broad faces instead of furry slopes (version 7). Version 8 (2026-12-27): massifs with valleys between them, crisp crests, and light instead of glowing ridges ("Maybe it's the shading", same file); waits for Matt's look. **Detail now comes by itself** when the view is near and still ("Detail that comes by itself" in `docs/design/close-ups.md`), only to look at until "Keep it". Next: measure both on the M1; a coarse version first.

## Roadmap at a glance

R1-R5, the climate and the whole alive world are built. Next: seven steps to be on a par with other map creators (everyday things, mountains and rivers by hand, map looks, finished maps, projections, layers and climate, games), and beside them the agents (stage 1 of 5 built; stage 2 waits for Matt's answers). Everything else is in `ROADMAP.md`, rewritten and checked against the code on 2026-12-25. "Next" and "open" further down in this file are from their own day: the roadmap wins.

## Now (s12, 2026-12-26): a friendlier window, and roadmap steps 1-7 begun

Log: `docs/session-logs/2026-12-26-s12-friendlier-app.md` (its end says what is still unchecked). Design: `docs/design/ui.md`. Five agents' states are in `docs/swarm/*.md` and `docs/design/terrain-by-hand.md`; next, tell or do: each feature gets its panel in the new window (one file, one line in `ui/tabs.rs`).

**In the app since:** finished maps (Map tab; `docs/design/map-looks.md`); Matt's house style (`docs/design/ui.md`); **mountains, plateaus, lowlands, rivers and lakes by hand** (Land tab; `docs/design/terrain-by-hand.md`, its "Next" has what is unchecked). Also in: ten projections for finished maps and exports (Map tab; `docs/design/projections.md`). Also: names on finished maps moved, bent and written by hand; PDF and A4 sheets; the flat map in ten projections; **climate by hand** (Land tab), layers with months, winds and currents, layers over layers (`docs/design/layers-and-climate-by-hand.md`). Export for Godot, Unity, Unreal and Blender (Map tab, `docs/design/games-and-3d.md`; Unity, Unreal and Blender never tried). **Next:** rocks and ores (a subagent, `docs/design/rocks-and-ores.md`), cube-face tiles, clouds and night lights. The review of the day is fixed (log). Finished maps are stored in the world file now ("maps that stay", `my_maps.rs`).

## Punch list: "until you're satisfied with the product" (Matt, 2026-12-25; goal cleared by Matt the same day)

Use the app as Matt would; fix what is ugly or broken. Done: blocky coasts, climate zones, rock in snow, state colours, rivers that stop short of lakes.

Also done: boats on the bends of their rivers (close-ups too), the planet's fjords as real water in close-ups, "Map of this view", first minute, eight close-ups at once, both reviews' findings.

Imported maps tried by hand (2026-12-25): dark land on white paper was read inside out, a tint covered the finished world, JPEGs weren't taken; all fixed.

**Worlds are files now (2026-12-25):** Open…, Save as…, ⌘S, ⌘O, `realmgenesis <file>`, a file dropped on the window; a new world never takes another one's file (it was `world-<seed>`, overwritten silently); a question before unsaved work by hand is lost. `rg-app/src/documents.rs`. **On the Mac** every way to quit (⌘Q, menu, Dock) asks too (`mac.rs`: winit's delegate gets `applicationShouldTerminate:`). CI uses the app on a real Mac at every push: quits it both ways, saves and opens with the dialogs (`.github/try-on-mac.sh`; pictures in the artifact `looks-on-the-mac`).

**Left for Matt alone:** how it looks and feels; the SVG in Illustrator; which world the agents blend in first, and whether they ask or decide when a fact can't hold (agent-api.md §8).

Tried by hand: saved and reopened with close-ups, a new climate with one shown.

Also done: a new climate during a bake; sea specks at the edge of close-ups; close-ups in regional maps; rivers that cut a corner outside a close-up keep their water (they ended at its edge; close-ups made before 2026-12-25 15:30 should be made again).

Borders and roads wind, and borders lie on their rivers, also in close-ups (`rg-pipeline/src/alive/winding.rs`; only drawn, `alive::as_drawn`: the world file keeps the plain lines). Provinces end on their state's border. Reviewed, four findings fixed. Mac code type-checks in the cloud: `rustup target add aarch64-apple-darwin; cargo check -p rg-app --target aarch64-apple-darwin`.

Looked at and left as they are: straight stretches on flat coasts (natural at 450 km), steep one-cell islands.

In the SVG a border on a river is dashed, so the river shows.

**New on the roadmap (Matt, 2026-12-25):** an MCP server / API for agents that blend an existing world in (ROADMAP.md, "Agents as co-authors"). Design: `docs/design/agent-api.md`. **Stage 1 is built:** crate `rg-mcp`, `realmgenesis mcp <world file>`, read-only, reviewed. Stage 2 waits for Matt's answers (§8 there).

## s11 (2026-12-24, cloud): the living world, stages 1-8

Log: `docs/session-logs/2026-12-24-s11-living-world.md`. Branch `claude/determined-bell-57z80n`, **PR #3** into `claude/peaceful-brahmagupta-rkl4y0` (open; new commits join it until it is merged).

- **In the app: towns, cultures, states, borders and names** (B, or "Peoples"). `rg-pipeline/src/alive.rs`, `rg-app/src/ui/people.rs`, spec and what was built: `docs/design/alive-world.md` §3.6. World files are schema 7.
- **Stage 2 is in the app too:** click a state or town for its card (rename, new name, links; a culture's sound), section "Peoples" with technology, towns, cultures, small states and reach, ⌘Z shared with the coast edits. `rg-pipeline/src/alive/edits.rs`, `rg-app/src/people_edits.rs`, `ui/people_card.rs`; alive-world.md §6.3a.
- **Stage 3 is built:** layers "States" and "Cultures" (`alive/map.rs`); names and cards of seas, lakes, ranges and rivers (`alive/nature.rs`, app `ui/nature.rs`); names of whatever is larger than the view; "Export maps" also writes SVG and GeoJSON with states, borders, towns and names, and images with an id per state (`alive/atlas.rs`, `vector/`). What was built: alive-world.md §6.4, §7, §8.
- **Stage 4 is built:** paint and claim borders, found and dissolve states, place, move, keep, resize and remove towns, all with ⌘Z. `rg-settle/src/by_hand.rs`, `rg-realms/src/edits.rs`, `alive/edits.rs`, app `ui/people_tools.rs`; alive-world.md §6.3b. Reviewed, ten findings fixed (log).
- **Stage 5 is built:** roads, trails, bridges, passes, sea routes and ferries on globe and map ("Roads and ships"); a town's card lists the nearest towns with days on foot, riding and by ship, and the way lights up under the pointer; layers "Roads", "Trails", "Sea routes" in SVG and GeoJSON; the gazetteer (whole world with "Export maps", or "Write gazetteer" on a town's or state's card). `crates/rg-routes`, `alive/ways.rs`, `alive/gazetteer.rs`, app `ui/ways.rs`; alive-world-roads-and-provinces.md §1a, alive-world.md §8.1. Roads by hand (tool "Road") came with the polish.
- **Stage 6 is built:** provinces (`rg-realms/src/provinces.rs`) and landmarks (`alive/landmarks.rs`), both with cards, edits, layers in SVG and GeoJSON, and in the gazetteer; alive-world-roads-and-provinces.md §5, §6.
- **Stage 7 is built:** river boats (`rg-routes/src/boats.rs`), trade (`alive/trade.rs`, switch "Trade", what a town sells and buys), religions (`alive/religion.rs`, layer "Religions", found, end, paint, rename), all in the exports and the gazetteer; same document §7, §8. The 11 findings of the stage 6 review are fixed; provinces are no longer strips along rivers. Next: fresh review of stage 7, then polish. Stage 8 (armies, diplomacy, arms) needs a design first.
- **Seeds are portable now (Matt's decision):** sims use `rg_geo::DetMath` (`x.sin_det()`), never `x.sin()`; clippy enforces it, the job `compare` in `build.yml` proves it (Linux, Windows and Mac agree on `bb0a126`) (ARCHITECTURE §5). New worlds changed once.
- The 11 findings of the stage 7 review are fixed (end of the s11 log).
- **Stage 8 is built** (`docs/design/alive-world-powers.md`): diplomacy (`alive/relations.rs`: war to allied with reasons, on the state's card and its borders), coats of arms (crate `rg-arms`, `alive/arms.rs`, app `ui/arms.rs`: on card and map, editor, SVG/PNG), armies (`alive/armies.rs`, app `ui/armies.rs`: garrisons with reasons, field armies as flags, switch "Armies", raise, move, resize). All three are made in `alive::last_step`, 10 ms, at once after an edit. Probes: `examples/relations.rs` (`RG_LIST=1`, `RG_ARMIES=1`), `examples/arms.rs` (a sheet of all arms).
- **Next:** what is open is at the end of the s11 log.
- People in world files are version 9. Older ones open; the Peoples section offers "Update".
- Tools: `resettle <world>` settles a saved world again and lists its landmarks.
- **Waiting for Matt's look, and for a try of the SVG in Illustrator.** 
- **Fjords (s11):** new worlds have them on cold, steep coasts, as lines of real width (`rg-erosion/src/fjords.rs`, peaks-and-glacial.md §6a), on globe, map, SVG and GeoJSON. Long ones have names and cards (people files are version 10). Probe: `examples/fjords.rs`. Next in that document: ice cutting cold mountains lower, ice sheets with a height.
- **Glacier wear (s11): on by default** (slider "glacier wear ×", `glacier_cut`; Matt: "Keep going" after the before/after picture): cold mountains no longer stand kilometres above the snow line (six seeds and Ultra match Earth; peaks-and-glacial.md §4 "As built"). Every new world changed; saved worlds stay without it. **Ice in regional bakes** (same document §5): see the next line.
- **Glaciers in regional bakes (s11), built:** troughs, finger lakes and fjords at 200 m cells (`rg-regional/src/ice.rs`; peaks-and-glacial.md §5 "As built", with the targets missed). `RG_ICE=0` in the example `regional_bake` leaves them out. Bakes have the planet's coast. **Next:** summit heights, ice sheets and trough lakes on the planet (same document §4, §7, §8).
- **Close-ups (s11), all four stages built:** regional bakes in the app (sidebar "Close-ups": 150, 300 or 600 km, choose a place, about a minute; go to, export, remove). Part of the world and its file (schema 8). Spec `docs/design/close-ups.md`; code `rg-pipeline/src/{close_up,export_close_up}.rs`, `rg-terrain/src/patch.rs`, `rg-render/src/close_ups.rs`, app `close_ups.rs` + `ui/close_ups.rs`. Blender recipe: `exports-raster.md`. Reviewed, nine findings fixed. **Open:** memory and speed with eight close-ups on a real GPU.
- **Coasts and lake shores (s11):** drawn between the cells' centres, the same line on globe, map, exports and close-ups (`rg-terrain/src/coast.rs`; raster-renderer.md, last section). Climate zones and areas of people are sharp at any zoom (`LayerLook`).
- **Climate (s11): a warm ocean layer** thaws the Norwegian Sea (-6.5 to -0.5 °C in January, Earth +6) and brings Western Europe's winter to Earth's; the `climate-coasts` agent's other two ideas made climate zones worse and were dropped (climate-physics.md, last section). New worlds change a little.

## s10 (2026-12-22, cloud): terrain verdict, import fixes, agent swarm

Log: `docs/session-logs/2026-12-22-s10-swarm-and-exact-drift.md`. **Work continues on `claude/determined-bell-57z80n`.**

- **Terrain foundations (Matt's question): a major revision, not a rewrite.** Three reviews agree: keep plates, solver, lakes, import and ocean floor; overhaul what drives the land. Uplift with real geology *and* land that keeps its structure close ~65% of the visible gap to Earth together, ~20% each alone. Reports: `docs/research/2026-12-22-foundations-{survey,audit}.md`, `docs/design/clean-sheet-terrain.md` (§13 is the migration path).
- **Land with ages is the default land (s10), at every preset, also around imported heightmaps.** Code: `rg-erosion/src/transient.rs` (history + solver), `refine_aged.rs` (finer presets), `solver.rs` (`LandModel`). Score any world with `cargo run --release -p rg-pipeline --example score_land -- <res> <seeds> [out dir]` (settings by env, see the file). Results against Earth, on worlds never used for fitting: end of the s10 log; pictures: `docs/design/img/ages/`. **Waiting for Matt's look in the app.**
- **Goal (Matt, 2026-12-24): (1) sea floor and mid-ocean ridges, (2) climate. Both built, both waiting for Matt's look.** (1) `docs/design/open-ocean-seafloor.md`, View slider "sea floor"; the creases Matt marked are fixed. (2) `docs/design/climate-physics.md`: heat, winds, currents and rain replace the rule-based tier A; Köppen class right on 45% of Earth's land (was 30), no more hard zone edges. Pictures: `docs/design/img/{seafloor-seed-1,climate-before-after}.jpg`. The app's colours are also right for the first time (were converted twice, far too dark). Both reviewed (2026-12-24): sea floor and inland-sea findings fixed; climate's findings fixed too (`53b1575`).
- Also specced: glaciers (`docs/design/peaks-and-glacial.md`); fjords are built (s11). Questions for Matt: end of the s10 log.
- **Known gaps:** land above 4 km 0.7-1.4% at Normal (Earth 1.9); shelves 8-9% of the sea (Earth 7); Agno and Columbia basins off with the map-rivers switch. (Taal missing on the Philippines import is the test data's fault: its lake surface is noise, -13 to 15 m, not flat.) The fresh review is done (2026-12-24, six bugs fixed; see the log).
- **Imported rivers:** the switch "rivers follow the map's valleys" (real elevation maps, off by default) traces rivers on the map itself (`rg_tectonics::map_rivers`): Bicol, the Agus, the Lena and the Amur now reach the right sea. The checkbox was seen and ticked on screen; Generate after ticking wasn't tried by hand.
- **Imported ranges** keep their height since `874f19a` (typical error 0%, was -11% against a perfect grid).
- **New (2026-12-23):** great plateaus with gorge-cut edges, and most cut-off seas filled in (setting "inland seas %"; slider seen on screen, not dragged). Shelves 8-9% of the sea (Earth 7).
- **Still off:** lowlands ~40% rougher than Earth's at Ultra; land above 4 km still a third short (1.3-1.5% at Normal, 1.1% at Ultra, Earth 1.9; was 0.6 until 2026-12-23); lakes ~1.1% (Earth ~2.5). Newest numbers: end of the s10 log.
- **Open-ocean trenches fixed (s10), waiting for Matt's look:** coast trenches end at the coast; curved island arcs are new (`rg-tectonics/src/arcs.rs`, `probe_seafloor`). Details: end of the s10 log. New worlds change. The rest of `docs/swarm/` `seafloor` is still open.
- **Export button (2026-12-23):** "Export maps" now writes the full Blender set in the background.
- **Lakes fixed in the app (2026-12-23):** no lake above its way out, no water counted twice. New worlds change.
- **Fixed:** "Exact" imports drifting on gentle maps; rivers on imports at every preset (s09's open question: `refine.rs` routed on its own network); soft import edges; square stamps at Ultra; rivers too wide when zoomed in; the macOS CI runner.
- **Waiting for Matt:** Klerga V2 at Normal and XHigh: do the rivers look right?
- **New, not in the app yet (2026-12-23):** cultures and states (`rg-realms`), SVG/GeoJSON export (`rg-pipeline/src/vector/`), regional bakes at 150-300 m (`rg-regional`). Results, weak spots and the questions for Matt: end of the s10 log.
- **Terrain, 2026-12-23:** quiet land is now high but smooth, shelves slope, inland basins exist. Scores against Earth and what is still off: end of the s10 log. Check new terrain in **false colours** too (hue repeats every 200 m): scores alone missed three large flaws.
- **Philippines test, 2026-12-23 (end of the s10 log):** with a real height map, ranges and the large river basins come out right; lakes need the new import option "flat areas are lakes" (off by default) and Ultra: Laguna de Bay and Lanao appear, Taal doesn't. **16-bit height maps now keep all their levels** (they were cut to 256). Fixed on the way: imports losing detail at fine presets, false lakes in gorges, flat islands, and the active-coast brush doing nothing on islands. Tool: `rg-pipeline/examples/import_window.rs`.
- **Not reviewed by a fresh context yet:** the river law, `capture`, and the import changes (`valley_m`, `refine.rs`, `refine_aged.rs`).
- **Swarm:** `docs/swarm/README.md` (at most 4–5 agents at once).

## s09 (2026-11-14, local): rivers on imports — WIP, stopped by the usage limit

- Log: `docs/session-logs/2026-11-14-s09-import-rivers.md` (findings, what was tried, next steps).
- **State: prototype committed, not finished.** `rg-erosion/src/condition.rs` + `Network::wander` route imports' final drainage on a conditioned copy (shallow pits filled, stochastic slope-weighted receivers). Heights untouched. It has `RG_COND_*` env knobs and debug blocks in a core crate: remove before calling it done. Untested: `cargo test`, clippy, the hash gates.
- **Open:** the app's rivers didn't change (refine path suspected, unverified); zoomed-in rivers are fat (4.9 km texels).

## s08 (2026-11-10, local): equirect patch projection + continuous fidelity

- Log: `docs/session-logs/2026-11-10-s08-equirect-patch-fidelity.md`.
- **Equirect patch ("counter distort", s07 item 6):** `Placement::Patch` has a `projection` (`Azimuthal` default, `Equirect` = plate carrée about the centre, equal degrees per pixel, `km_per_px` along a meridian). UI: "projection: regional / flat lat/lon", the span in degrees, a "fit 360°" button. `RG_MASK_PROJ=equirect` in the app and probes. Limits: a one-pixel seam opposite the centre at exactly 360°; rotation turns the image in its own plane.
- **Continuous fidelity (7b):** `Elevation.fidelity` is gone; `freedom` 0..1 + `tolerance`. **Freedom = the share of the guided erosion's change that is kept**, inside the tolerance (any freedom > 0 runs the full guided solve). Blending the uplift instead was tried twice and gave no gradation (log). UI: "erosion freedom" and "tolerance %" sliders. New layers still start at 0 (exact).
- **Gates:** Exact and Guided worlds are bit-identical to before (Klerga V1, `world_hash`); world files written at the old settings have the same header.
- **Next: Matt tries both in the app** (an Azgaar map as a flat lat/lon patch with "fit 360°"; the freedom slider at 0.3 / 0.6 / 1 on V1). Then: flip the default freedom if Guided earns it; R3b.
- **s08b (same day), rivers:** Matt found rivers on an imported map too wide and unnatural. Measured: density equals procedural; the fault was the drawing (10–50 km bands baked into the layer texture). Now rivers are a **distance field in their own 8192-wide texture** (`layers::bake_rivers`, `PlanetRenderer::set_rivers`, `planet.wgsl` `albedo`): ~1.2 px on screen at any zoom, curved courses, stubs hidden. **Waiting on Matt's verdict.** Open: routing over drawn flats (13% of river length; plan Stage C, needs a review first), blocky lakes on imports.
- **s08b, drop bug (open):** Matt: dropping a second heightmap removes the first; the Import button doesn't. `RG_DROP="a;b"` (+ `RG_DROP_BUTTON=1`, `RG_DROP_EXIT=1`) replays both paths: identical, both layers kept. Not reproduced. Ask Matt whether the layer list still shows both; suspects in the log. Multi-file drops now import every file.
- **Sharing the Mac with TCHQ (Blender):** message the `claude-playground` session before heavy runs and hold builds when it asks; RAM/swap is the tight resource, so `-j 2`.

## s07 (2026-11-07, local): heightmap import

- Log: `docs/session-logs/2026-11-07-s07-heightmap-import.md`.
- Fresh review of `docs/design/heightmap-import.md`: **go with changes, all adopted** (doc section "Revised design (s07)"): a pin weight that skips calibration/soft limit/taper; Guided = **inverted uplift** (U = K·A^m·S makes the import a steady state); Exact = the same with no erosion steps; mip-pyramid height sampling; streaming PNG decode. Both Klerga PNGs are 8-bit.
- **Built** (all 7 steps). Matt's first app feedback: 5 of 7 fixed same session (handles, overlay UVs, ⌘-drag view, thick 0°/180°, transparent heightmap sea for multi-heightmap planets, peak boost); undo past a Generate now regenerates (Matt decided; built, untried). **Queued: equirect patch projection ("counter distort"), continuous fidelity + tolerance sliders** (log). New heightmap layers default to **Exact**, a deviation from Matt's Q1 (Guided) until he has judged Guided.
- (Was: building in the doc's 7-step order.) Progress: steps 1–5 done; **Exact works end to end** (inverted uplift holds the import to 1e-6 m; pinned land out of calibration; refine scale 1 on pinned land). Step 7 UI built too (kind switch, max height, curve, smooth, fidelity, sea floor; new layers default to Exact). V1 Exact checked headless: r 1.0000. Step 6 Guided v1 built (smoothed inverted uplift σ 100 km + ±10% clamp): V1 r 0.993, most land moved 40–400 m within the clamp (hard to see at 31 km). V1 Exact at XHigh: r 0.98, refine cuts dendritic valleys into the drawn ranges. Fixed a step-4 bug (blank-ocean worlds skipped the solve). **Next: Matt tries V1/V2 in the app (kind → heightmap) and judges Guided; then tune the clamp/σ, flip the default to Guided if it earns it.** Untested: the map-sea-floor (V2) path end to end, XHigh/Ultra refine on an import.

## s06 (2026-11-06, local): R3 feedback, round 1

- Log: `docs/session-logs/2026-11-06-s06-r3-feedback.md`.
- **Decided (Matt):** passive segments in closing rims are now **0%**; the plate slider shows the achieved count; the hypsometry floor of 300 m is accepted.
- Land % is disabled when an imported mask decides the land.
- Gates (seeds 1–5): active coast with a trench 0.81–0.885 (gate 0.90); passive coast near a trench 0.03–0.12; plates 19–37.
- **Matt in the app:** plates "pretty natural"; the bunched microplates stand out but "could still be natural" (left as is). The brush worked but had no feedback, and import wasn't discoverable.
- **Built:** brush bands plus a circle cursor (globe and map); an "Import coastline…" file dialog (`rfd`) plus drag-and-drop; `RG_SHOT_UI=1` for whole-window screenshots (the only way to check the UI here).
- **Import adjust + Move patch (built, `73d1ad3` + `79ade10`):** PNG preview, threshold, invert, channel, crop; drag/⌥-scroll placement with the mask tinted on the view. Not yet screenshot-verified (the screen was locked); check it first next time with `RG_MASK=<png> RG_MASK_PATCH=lat,lon,km,rot RG_SHOT=… RG_SHOT_UI=1 RG_SHOT_EXIT=1`, uncapped.
- **Standing rules (Matt, s06):** after each app build, close every running `realmgenesis` and relaunch the new build in a background shell. When a build fails on a missing crate, check the Wi-Fi SSID: home or office means download; otherwise ask.
- **s06 (2026-11-07) built:** (1) edit history: undo/redo (Cmd+Z), edit list, per-seed strokes, world history, stale-world hint; (2) import layers + blank-ocean base (several coastlines, later wins inside its patch). (3) The heightmap-upscale design is **drafted** with **Matt's answers in** (Guided default, the panel sets the scale, V2 sea grey ≈ 0.235 + bathymetry, map sea floor when present, patch by default): `docs/design/heightmap-import.md`. **Next: a fresh-context review of that doc, then build.** Blank ocean now also turns tectonic islands off.
- **Next:** Matt tries the import panel (his greyscale coastline), Move patch and the brush; then R3b (open-ocean fabric on R3's ridges).

## s05 (2026-11-05, local): R3 built, waiting on Matt's feedback

- Log: `docs/session-logs/2026-11-05-s05-r3-build.md` (plan, advisor verdicts, gate numbers, deviations, test edits).
- **R3.1a plausibility pass** (`coast.rs`, `fit.rs`):
  - seaways classified on a **fixed res-128 grid** (opening / closing / one-sided, steered by "active coasts %", default 25%, with an "All passive" button);
  - plates fitted to the classes, kinds and polarity prescribed, Euler vectors from least squares;
  - uplift reads the committed `convergence_mm_yr`;
  - shelves follow the class;
  - new "Coast margins" layer.

  Coherence 320/640: r 0.997, same plate 99.9%. Bathymetry mean 3,734 m ✓. Ultra tectonics 7.2 s (+35%). The trench-near-active-coast gate measures 0.77 (target 0.90): the misses are small basins and segment ends; main margins all have trenches (log).
- **R3.1b strict coasts** (`mask.rs`): coasts drawn first, heights conform, erosion's ocean comes from the mask. Tests cover the exact sign match.
- **R3.2 import:**
  - PNG and SVG (in-house SVG subset), as a whole-world map or a regional patch (azimuthal equidistant: centre, km/px, rotation);
  - procedural continents outside a patch, kept 800 km away;
  - schema 5 stores the source file and the placement.
- **R3.3 brush (MVP):** paint land, sea, active or passive on the globe; Generate applies. No live preview yet.
- **Every procedural world changed** (new plates). `plate_count` is now a target: seed 1 gives 23 plates.
- **Ask Matt (feedback before the next item):**
  - does the active/passive split read right in the app (Coast margins layer)?
  - the Voronoi-like web of ridges between continents (every opening seaway has one): fine, or too geometric?
  - plate count vs the slider;
  - try an import (UI: Coasts → Imported mask, path field) and the brush;
  - **passive segments in closing rims** (15%, approved) cause most of the gate misses: setting them to 0 takes passive coast near a trench from 0.093 to 0.032 and active coast with a trench from 0.77 to 0.85 (seed 1). Drop them?
  - the hypsometry test's median floor went 330 → 300 m (seed 3: 318 m after R3, from wider passive plains);
  - the land-% slider isn't disabled for imports yet; brush strokes have no live preview.
- `RG_LAYER` renumbered: 4 = Coast margins, Köppen moved to 5 (and the rest shifted by one).
- Next after feedback: R3 polish from that feedback, then **R3b** (open-ocean fabric on R3's ridges).

## s04 (2026-11-04, local): R3 design (done)

- Log: `docs/session-logs/2026-11-04-s04-r3-design.md`. Deliverable: `docs/design/coastline-conditioning.md` + fresh review. No code until Matt approves.
- **Resolution coherence: BUILT (s04, `c2c2609`)**: "Ultra basically upscales Normal" (Matt). Design: `docs/design/canonical-refine.md`.
  - Erosion, lakes and calibration run at `canonical_res` 320 (Normal). Finer presets go through `rg_erosion::refine` (`generate_refined` in rg-pipeline): up(H_canon) plus zero-mean sub-cell tectonic detail plus a 3 Myr, 4-step incision with no uplift. Canonical lakes are flooded inside their own cells; lakes under 3,900 km² become playas.
  - **Normal byte-identical** (seed 1 hashes, `examples/world_hash`). Guard: `rg-pipeline` `coherence_tests` (64 → 128; fails under the old behaviour).
  - Lake display floor is now an area (3,900 km²), not a node count.
  - Leftovers:
    - faint ladder gullies in places;
    - fine-res max 7.7 km vs canonical 5.0 (sub-cell tectonic peaks);
    - Draft and coarse Custom are now a **seed scanner** (no erosion; Matt). Coastlines and plates match Normal;
    - R4 should reuse `refine`.
  - **Matt confirmed in the app** (N → H → XH → U behave as expected). **Next: R3.1a.**
- **Design v2 done:** advisor plus a fresh review ("go with changes", all adopted). **Waiting on Matt:** approval, plus the 7 open questions at the end of the doc.
- Build order once approved:
  - **R3.1a:** plausibility pass on procedural continents. Seaways → classes → fitted plates → solved motion; polarity prescribed; uplift reads a committed `convergence_mm_yr`. The sea-level bisection stays.
  - **R3.1b:** strict coasts, with ocean from the mask on the erosion grid.
  - **R3.2:** import (PNG, then GeoJSON).
  - **R3.3:** the brush.
- Earth figures (s04 fact-check): passive margins 105,000 km and convergent 53,000 km (Bradley 2008, verified); shelf 88 km passive vs 31 km active (Harris et al. 2014, verified); default active share 0.25.

## s03 (2026-11-04): review and build

- Matt answered the 12 questions: `docs/session-logs/2026-11-04-s03-project-review.md`.
- Proposed direction (**not yet approved**): `docs/design/v2-direction-s03.md`. In short: keep Rust; native-first; R1 un-grid macro routing (jitter/MFD + position-keyed roughness) → R2 raster-displacement renderer (zoom floor 20 km) → R3 coastline-conditioning design → R4 regional bake → R5 exports.
- Fresh-context review: **go with changes**, all adopted. Revised order: R2 raster renderer on today's macro (+ river overlay, coverage-based zoom floor) → R3 coastline design → R1 jitter-only experiment → R4 → R5.
- Matt approved (s03): go on R2; Q9 = in-house (FOSS Gaea alternative); native-first CLAUDE.md edits done; `node_modules/` → Trash, `target/` cleaned (40 GB free). `spike/` + `heightmap-1.*` → `~/.Trash/realmgenesis-s02-leftovers-20261104/` (Matt). Spike PNGs also in `~/RealmGenesis/spike/`.
- **R2 built and accepted by Matt** (`3b819c0`; clippy clean, workspace tests pass; zoom floor OK at 32): macro-only display (CPU bicubic heights per vertex) plus per-pixel lighting from a baked gradient texture, detail toggle gone, level cap, zoom-floor slider (default 32 px per texel). Design + review: `docs/design/raster-renderer.md` (the "revised design" section at the end).
- **Since R2 (s03):**
  - the sun is fixed to the ground (NW, 40°);
  - lat/lon grid with labels;
  - the detail-network code is deleted (−3k lines; tiles ~1 ms);
  - **uplift blend** slider: the "floors"/straight escarpments were Voronoi steps in the convergence-rate factor; default 200 km, 0 = old look;
  - "uplift focus" → **belt width** (the old slider did nothing);
  - in-app screenshots: F12, or `RG_SHOT=<png> RG_SHOT_EXIT=1` + `RG_EXAG`/`RG_KEEP_RELIEF`/camera envs. Use these instead of `screencapture`, which fails here.
- **Resolution coherence fixed at the root:**
  - `plates.rs`/`relief.rs` picked plate seeds and hotspots by random node *index*, so plates moved with resolution;
  - now `Grid::nearest_node(rng.unit_vec())`;
  - seed 1, 320 vs 640: height r 0.38 → 0.93, same plate 7.7% → 99.7% (`probe_res_coherence`);
  - every regenerated world changed.
- **R1 spike in the app:** "drainage jitter" slider (0–0.4, default 0).
  - At 0.35: the straight parallel gully grain goes away (Ultra, n=1); river coherence across resolutions 52% → 59%;
  - cost +22% erosion time, +0.3 GB at Ultra.
  - Position-keyed roughness (`roughness_wavelength_km`) had no measurable effect; keep it 0 (candidate for removal).
- **The app folder `~/RealmGenesis` is this repo** (case-insensitive macOS), so saves, exports and F12 shots land in the repo root (gitignored now). Proposed: move it to `~/Documents/RealmGenesis`.
- **Plateaus fixed and tunable** (s03): open lakes used to be fixed, never-eroding base levels, which carried dry interiors up as noisy plateaus. Now only closed lakes, plus open lakes drier than the **"plateau dryness mm"** slider (default 60), hold.
- **Legend** for each layer (bottom-left of the viewport, "Legend" checkbox; `rg-pipeline/src/legend.rs` holds the data, `ui/mod.rs` draws it). Unseen by me; Matt to check.
- **Decided (s03):**
  - **Continents first**, plates fitted to them by a plausibility pass (R3);
  - drainage jitter off and its slider removed (code kept for R4).
- **Next session: R3 design** (`docs/design/coastline-conditioning.md`, then a fresh review):
  - coastline import (vector/raster), align/scale on the sphere, edit, regenerate;
  - the plausibility pass: active vs passive coasts, boundaries + trench/arc/mountains on active coasts, shelf/rift geometry on passive ones;
  - **open question for Matt:** pick active coasts automatically (ocean-facing, a share per seed) or paint them on an imported map?
  - plate/coast alignment today: plates grown after the continents with only a soft margin wall (`plates.rs`, `crust.edge_m` cost).
- Parked: tall flat-topped ranges (`elevation_limit_m` taper?); erosion's remaining resolution dependence (rivers ~59% overlap).

## Previous: project-wide review brief (s02 wrap-up, 2026-11-04)

Matt wasn't satisfied with how terrain *detail* turned out ("the base maps plus the approach to geometry make decent terrains anyway. It's the extra details that we're running into problems"). He expected **raster displacement maps** for geometry. The next session is a **broad review of the whole project** before any further building.
- Start by reading the "Wrap-up" section at the end of `docs/session-logs/2026-11-03-s02-local-m1.md`: **12 grilling questions** (answers pending; ask Matt for them first), the B / M0 spike results, and the raster-displacement discussion.
- Context to weigh: `ROADMAP-V2.md` on `main` (Oct 7, raster-first paradigm from tcotg, Python + TS plan) vs what s01 built (Rust + wgpu, procedural per-tile detail); `docs/design/regional-detail.md`; `docs/design/s02-progress-console-and-macro-mode.md`.
- Get a fresh-context reviewer's verdict on whatever direction comes out (project rule).

## Local session quickstart (s01 wrap-up)

- Branch `claude/peaceful-brahmagupta-rkl4y0` is the whole of v2. It's an **orphan history**, so it shares no commits with `main` (V1, TypeScript). Don't PR it into `main`; check it out directly:
  - `git fetch origin claude/peaceful-brahmagupta-rkl4y0`
  - `git switch claude/peaceful-brahmagupta-rkl4y0`
  - To give it a friendlier name locally: `git switch -c v2 origin/claude/peaceful-brahmagupta-rkl4y0`
- Rust toolchain pinned to 1.97.0 (`rust-toolchain.toml`; rustup picks it up). Web builds need `trunk` and the `wasm32-unknown-unknown` target.
- Run: `cargo run -p rg-app --release` (native). Tests: `cargo test --workspace --release` (~2 min; `terrain_realism` takes ~45 s). CI (`.github/workflows/build.yml`) was green on the last s01 commit.
- Science probes (all in `crates/rg-pipeline/examples/`):
  - `probe_realism`: the scorecard (`RG_PROBE_SURFACE=net`);
  - `probe_hypsometry`;
  - `probe_bathymetry`;
  - `probe_lakes`;
  - `probe_climate_erosion`;
  - `earth_reference` (real-Earth reference; fetches AWS terrain tiles with curl);
  - `endorheic_compare`;
  - `river_map` (PNG hillshade; `RG_MAP_FULL=1`);
  - `bench_tiles`.
  - Probe worlds are cached in `target/probe-cache/`.
- **On Matt's M1 (s02):** see CLAUDE.md → "Local (M1) sessions": builds/tests capped with `taskpolicy -b -j 4`, timing runs uncapped, a lean offline toolchain (minimal profile + `rustup override set 1.97.0`, no wasm32 yet). The full test suite takes ~14 min capped.
- Web preview artifact (claude.ai): https://claude.ai/artifact/1Tq1v7fz6zdbLTtUoLMPME (v7, from before lakes/climate erosion; rebuild with `scripts/build-web-artifact.sh`).

## State (2026-11-02, s01: MVP reached)

- **Branch:** `claude/peaceful-brahmagupta-rkl4y0`, an orphan history (v2 has no V1 ancestry). V1 lives on `main`.
- **What works** (verified by native Xvfb screenshots, plus all workspace tests and clean clippy):
  - Generate: tectonic snapshot (`rg-tectonics`, about 0.8 s at res 192) → tier A climate (`rg-climate`, about 0.2 s) → layers baked per pixel with climate downscaling (`rg-pipeline`).
  - Layers: satellite, elevation, plates, Köppen, temperature (year/Jan/Jul), precipitation. Globe + 2D equirect map, with a hover readout (lat/lon, height, °C, mm, Köppen).
  - Save/load `~/RealmGenesis/world-<seed>.rgworld` (`rg-world` container; byte-identical round trip; golden determinism test). 16-bit heightmap export + JSON sidecar.
  - Web preview artifact: https://claude.ai/artifact/1Tq1v7fz6zdbLTtUoLMPME. **Confirmed working by Matt on his Android phone** (claude.ai app, 2026-11-02): WebGPU in the artifact frame works on mobile too. GPU probe: https://claude.ai/artifact/64fD9SPXY3zpiZh8HjAURZ.
  - **M1a tile streaming on the globe** (`docs/design/tile-streaming.md`): zoom from orbit to the ground, Google Earth–style camera (drag pans, right-drag/Shift-drag/two fingers tilt and turn), worker-thread tile generation natively, frame-budgeted on the web. The web preview is not yet tested with tiles.
  - Quality presets Draft 192 / Normal 320 (default) / High 448 / XHigh 640 / Ultra 1024, plus Custom in km per cell (capped at 1024). Ultra ≈ 19 s tectonics, 1.04 GB peak (4-core container).
  - **Realistic terrain** (`docs/design/terrain-model.md`), checked against Earth:
    - tectonics → stream-power erosion (Braun–Willett + Priority-Flood; Hack h 0.54, concavity verified analytically) → hypsometric calibration (mean land 841 m vs Earth 840) → climate;
    - streamed detail = Johansen erosion filter (3D, MPL-2.0 port) on a drained macro interpolant (hills off since s01, see the current goal below);
    - rivers + lakes in the layers; world file schema 4;
    - CDLOD geomorph on the globe tiles.
  - Polar ice/snow edges are noise-perturbed (no longer latitude circles). The HUD shows fps vs cpu ms, tiles and altitude.
  - Controls sidebar toggles (`«`/`»` button at the top-left of the viewport, or **H**). It starts hidden when the window is under 700 px wide.
  - CI: `.github/workflows/build.yml` (test + clippy, macOS arm64 / Windows / Linux binaries, web bundle). **All green on 496a464** (run 41410046937). The toolchain is pinned to 1.97.0 in `rust-toolchain.toml`, because CI stable (1.99) added clippy lints that broke `-D warnings`.
- **Rebuild the preview:** `scripts/build-web-artifact.sh <out>`, then republish to the same URL (from a new session, pass `url`).
- **Visual checks in the container:** web screenshots don't work (WebGPU canvases capture blank). Use the native app under Xvfb + lavapipe:
  1. `apt-get install -y mesa-vulkan-drivers libxkbcommon-x11-0 xdotool`
  2. `Xvfb :99 &`
  3. `DISPLAY=:99 XDG_RUNTIME_DIR=/tmp RG_SEED=3 RG_LAYER=4 RG_VIEW=map ./target/debug/realmgenesis &`
  4. `PIL.ImageGrab.grab(xdisplay=':99')`

  xdotool keypresses don't reach the window (no window manager), so use the `RG_*` env vars.

## Current goal (Matt, s01): "very realistic, mathematically and scientifically accurate terrain", **plus bathymetry**

**Tools:**
- Scorecard: `cargo run -p rg-pipeline --release --example probe_realism -- 3`. `RG_PROBE_SURFACE=net` is the network via sub-patches; `=gully` the old detail; `=macro` the bare macro. It reports depressions, coherence/aspect (orientation), and 90 m slopes. Worlds are cached in `target/probe-cache/`, keyed by binary build time.
- Eyes: `--example river_map -- <seed> <lat> <lon> <half_km> <out.png>`, with `RG_MAP_FULL=1` for the final surface. Also `--example probe_bathymetry -- <seed>` and `--example bench_tiles`. `RG_NET_PROF=1` prints patch-build profiling.
- **Always check renders, not just numbers** (s01 lesson: the scorecard said Earth-like while the hillshade showed fishbones and mesas).

**State (all pushed):**
- **Macro:** erosion at the preset res; 20 steps; Rho8 with topological diagonals; relief-scaled roughness; lithology σ 0.3; k_sn = U/K from the committed uplift (schema 4).
- **Bathymetry:** Parsons age distribution, GlobSed sediment, Hoggard dynamic topography, Harris plateaus, narrow trenches. Mean ocean depth 3652–3687 m vs Earth 3688; bands within a few points.
- **Detail = drained detail network** (`rg-terrain/src/detail_net.rs`; design `docs/design/drained-detail-network.md` v1.1 plus the log):
  - min of valley wedges, drained by construction;
  - junction-up stream-power channels, incised below the coarser surface;
  - children attach to the lowest coarser wedge;
  - sibling chaining by hillslope rank;
  - per-channel junction angles, thinning, staggered LOD with an ancestor-consistent fade;
  - meandering 3-piece child channels; Catmull-Rom level-0 trunks;
  - flat hydraulic-geometry floors, band-limited;
  - exact block pruning and hierarchical candidate lists;
  - caches budgeted by bytes.
- **Scorecard** (seed 3, res 320): depressions **0.00%** in every box; mountains 15–23° mean, p99 31–35°; lowland 2.1°; coherence 0.28–0.49 (old gullies 0.48–0.91).
- **River overlay:** coverage in the layer alpha, faded when zoomed in. This fixes Matt's "terrain near rivers doesn't generate".
- **Web preview v7** at the URL above, with all of the above.

**State of the physics (end of s01):**
- **Calibration:** one physical factor (`linear_mean_m` 656, i.e. fitting K); hypsometry emergent and checked. Uplift tapers to zero at 7 km (strength cap). Seed 3: median land 329 m (Earth ice-free ~330–400), > 2 km 10.7% (6–9), > 4 km 3.3% (~2), max 5.4 km (8.85).
- **Climate → erosion:** Thornthwaite PET + Budyko–Fu runoff (land mean 333 mm/yr vs Earth ~300); runoff-weighted incision (wet land erodes far more than dry).
- **Lakes / endorheic basins:** `rg-erosion/src/lakes.rs` (flux fill–spill–merge), run inside the solve as base level, no rock fill. Mass balance exact (~1e-14). Seed 3: endorheic **4.5%** of land (Earth ~20%), lakes 0.25%.
- **Committed fields:** uplift is the *effective* rate; `height_scale`; `lake_depth_m` = water depth (height = bed).
- **Earth reference** (`--example earth_reference`, AWS terrain tiles, same metric code as `probe_realism`):
  - coherence: Earth 0.23–0.59, ours 0.21–0.31;
  - β: Earth 2.3–4.7, ours 2.7–3.1;
  - θ: Earth 0.19–0.45, ours −0.04–0.14 (low);
  - mountain slopes: Earth 26° (steep ranges) / 16° (Appalachians), ours 8–13° in the rugged boxes (low).
- **Bathymetry:** mean depth 3626–3709 m on hold-out seeds (Earth 3688).

**Known gaps (ranked):**
0. **Performance.** Mobile is bad (Matt, web preview v7, end of s01); network tiles are 56–148 ms each on an M1 P-core, single-threaded on the web. **s02 (native, M1):** the app locked up the Mac and dragging crawled. Fixed in code, **not yet confirmed by Matt in the app**:
   - a red STOP BACKGROUND RENDERING button (top-right of the globe) that cancels queued tiles and stops the repaint loop;
   - camera height queries no longer build 240 ms detail patches on the UI thread mid-drag (macro height above 10 km clearance; one quantised cut-off below);
   - tile workers: half the cores (≤ 4), utility QoS on macOS, unwanted tiles skipped;
   - no repaint on mere hover.
   **s02 later:** world generation now runs on a background thread natively (live status line + console; the web build keeps the synchronous path), and **streamed detail is off by default** (macro-only tiles: idle at 0% CPU, 625 MB, n=1). The detail network is one toggle away ("Streamed detail (experimental)"); it draws structural artifacts from orbit at every tile band (s02 log). **Direction (Matt): A now (macro + bigger monolith), B next = ROADMAP-V2's regional "Gaea mode" DEMs** (design doc + fresh review first). Design: `docs/design/s02-progress-console-and-macro-mode.md`. On the web the button pauses the in-frame tile generation. See ROADMAP → Engineering.
1. **Leaky lake rims:** neighbour-basin wedges cross the macro divide below a closed lake's level; water stands as a wall on part of the footprint edge. Fix idea: partition wedges by terminal sink inside closed catchments, with a continuous rim (needs design; min/max compositions can make pits).
2. **Endorheic 4.5% vs ~20%:** Thornthwaite underestimates arid PET; no sediment infill; 1° climate.
3. **Mountains too gentle and θ low:** relief-limited channel heads, effective uplift; no glacial/threshold landscapes as steep as Taiwan/Himalaya.
4. **High ground ~1.5× Earth, peaks low:** no crustal thickening/isostasy; no deep incision above plateaus.
5. **Bathymetry partly circular:** the age remap and the dynamic-topography std were tuned on the validation bands.
6. Sediment transport/deposition, deltas; glacial; ridge–transform fabric (see the scientific review in the log).

**Also next:**
1. **Tile cost:** 85–240 ms per tile natively (gullies: 9–33). Ideas: per-level window reuse across tiles, cheaper attach for the finest level, and eventually the GPU port. The web is single-threaded, so it streams slowly.
2. **Looks:** the uniform flat floodplain band of big rivers; faint arcs (reach walls); verify the globe app natively (Xvfb), including river areas.
3. **Final-surface hypsometry** (mean ~100 m below macro): a strictly increasing remap g with g(0) = 0. Stored receivers instead of flow_dir snapping.
4. Retire the gully/hill code once the app is happy; update `docs/design/terrain-model.md` §3 to the network.
5. **"Alive world" layer:** research in `docs/research/2026-11-02-alive-world-features.md`. Top 5: habitability/population → names → burgs → cultures → states. Licence flags are in the doc.
6. Reviewer leftovers: lithology tied to crust/terranes; χ-analysis.

## Settled decisions (don't re-litigate)

- Rust + wgpu + eframe/egui. The UI is isolated behind commands, and a redesign is planned later.
- Native-first (s03): threads/rayon allowed in core; GPU where it pays. Web build optional.
- Sphere by default (`f = 0`), with the ellipsoid in the same code path. Geodetic latitudes.
- Cube-sphere tile quadtree with the tangent warp; 257² corner-aligned vertices per tile. Committed macro at L3 (≈4.9 km). L4 is sparse macro edits, L10 local edits, L12 (≈9.5 m) was the zoom floor; **s03 replaces it** with a coverage-based floor (one stored texel ≤ ~8 px: ~800 km unbaked, ~25 km over 150 m bakes).
- Sims are stepped `Job`s (async web readback). High-octave noise uses integer lattice coordinates from the tile address. The world file + golden tests land at M2.
- Climate: one physics model for everything (s10; was tier A preview + tier B commit). Committed fields are stored, never re-derived.
- Tectonics: a snapshot for the MVP; history mode parked.
- Borders: procedural by default, editable.
- Desktop/laptop only. Minimum spec: M1 Air.
- Rust stays the engine (s03; rewrite rejected, disk managed by pruning `target/`).
- Product (s03): a fantasy-oriented, user-friendly FOSS alternative to Gaea; regional detail in-house; Gaea/Terragen parity is a long-term stretch. Blender/Illustrator/engines are export consumers.

## MVP definition (Matt's /goal: "until we have MVP", s01)

1. Native + web app; web preview artifact; CI binaries.
2. Generate: seed + params → tectonic snapshot → macro heights, fast reroll.
3. Tier A climate → monthly T/P → Köppen.
4. Layers: satellite-ish (biome colour + relief shading), height, plates, temperature, precipitation, Köppen.
5. 3D globe + 2D equirectangular map.
6. Save/load a versioned world file (native), and a 16-bit heightmap PNG export.

Post-MVP: LOD tile streaming, tier B climate, sculpting, the vector layer, erosion/rivers.

## Next (post-MVP, roughly by value)

1. Matt checks the web preview and the CI macOS binary on the M1; fix whatever he hits.
2. **Known quality gaps:**
   - Climate edges are blocky (1° grid; better downscaling or 0.5°).
   - Tier A weaknesses, listed in the rg-climate agent report (s01 log): dry Brazil-analogue interiors, weak monsoon, cold mid-latitude west coasts in winter.
   - Satellite palette tuning.
   - Tectonics: smooth Voronoi-ish plate borders, no fracture zones, land p99 about 6200 m.
3. **Terrain follow-ups:** detail isn't routed against the macro network between 5 and 30 km (closed depressions possible); peaks reach about 9–10 km with detail; tile CPU cost is about 40 ms deep, so the web build streams slowly (fix = GPU port).
3. **M1b:** `rg-gpu` compute tile generation, with a 3D integer-lattice noise port (see the review notes in the design doc); `Job` stepping for world generation (it still blocks with a busy overlay; Ultra ≈ 20 s).
   **M1c:** detail albedo close up (the global layer is ~10–20 km/px, so it's blurry); LOD normal seams; tile-height picking; a clearance check ahead of the camera; 2D map tiles.
4. Tier B climate on the GPU (see the research doc).
5. Hydrology/erosion/rivers → the vector layer (coastlines, rivers, borders, labels) → sculpting.
6. A file dialog (`rfd`) instead of the fixed folder; saving on the web.

## Open questions for Matt

- **The 12 review questions** at the end of `docs/session-logs/2026-11-03-s02-local-m1.md` (s02).
- Resolution coherence: key the erosion's initial roughness/Rho8 to position (agreed "after M0"; changes every generated world).

- Paste one `mediasheet-for-obs` session log so the log style can match. It isn't in the public repo.
