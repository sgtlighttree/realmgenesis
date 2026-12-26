# s11: the living world, stage 1 (2026-12-24, cloud)

Matt: checkpoint PR (done, #3), "then we can start with the alive bits".

- Applied the prototype patch (now removed from `docs/swarm/patches/`, it is in the history), fixed its open points, and looked at seeds 1, 3 and 50 on globe and map, Normal, Ultra and Draft.
- **Found by comparing presets:** seed 1 had other states and town names at Ultra than at Normal. The spec had accepted that ("half the towns change place"). Decided against it: Matt chooses worlds at Normal and bakes them finer, so people now always settle on Normal's ground, which finer worlds carry along and save. Test: `a_finer_world_has_the_same_people`.
- F12's first version still showed the legend: egui takes the picture a frame or two after the request, so the overlays stay hidden until the picture is in.
- Saving is safe against crashes now (temporary file, then rename).
- The app's time estimate was far too low since the new climate (6.6 s for Normal). Scaled by what the cloud measures now (Normal 35 s, Ultra 116 s): 18 s and 138 s for the M1. **Not measured on the Mac.**
- Noticed, not touched: the sea floor takes ~46 s of an Ultra world's 116 s.

## Review of stage 1, fixed (`87c80ff`)

Suite before the fixes (`9e71ebc`): 275 passed. The reviewer found harbours on dry land on finer worlds, name lookups in unsorted lists, unchecked references in damaged files, no sample file for the format, and holes in the name filter. All fixed. `crates/rg-pipeline/tests/data/alive-1.json` now pins every stored word; `BLESS=1` rewrites it.

## Stage 2: read, rename, sounds, settings, undo (`c04ddf7`)

What was built and where it differs from the spec: alive-world.md §6.3a.

Tried in the real app under Xvfb with xdotool (seed 1, Normal, loaded from a saved world): click a state, click a town, type a name, undo, redo, follow a link, change a culture's sound and undo it, drag "towns ×" (2344 → 4884 towns, 5.2 s, panel greyed out meanwhile). Found that way: after ⌘Z the card was right but the map kept the old names until the mouse moved (no frame was asked for); fixed.

A coast stroke and a rename undone and redone in turn: right order, seen on screen.

### Review of stage 2 (fresh context), all ten findings fixed (`d7e8e48`, `9381b8b`)

The worst: ⌘Z got stuck for good on a world without people (Draft); names were worked out in two places, so finer worlds would have renamed unrelated towns; typing "25" for cultures settled the world with 2; a damaged id in the file crashed the app; redo could bring back a dead edit. The cure for most of them was one function that gives all names (§6.3a). Keys and clicks are now handled before the map is drawn, so card and map change together.

Suite on `9381b8b`: **green, 283 passed**, clippy clean, gates 0.909 / 0.030 / 0.782.

Climate rerun with people, on screen: works in the background (5.6 s after the climate). With rainfall × 2.15 there are 28 cultures instead of 24 and nearly all names are new: a culture is known by the cell of its hearth, and the hearths moved. Open question whether a hearth that moves a few cells should keep its language.

## Stage 3, first part: maps of states and cultures

Two layers at the end of the list, `Layer::States` and `Layer::Cultures` (`rg-pipeline/src/alive/map.rs`). The areas are filled row by row between the border lines, which know their owners on both sides, so colours and lines meet exactly. Neighbouring states differ in hue, vassals are a paler shade of their overlord, cultures of one family share a hue. On the map of cultures the borders, names and clicks are the cultures'. State names have more places to go to when a town or a degree label is in the way (Faneshifas had none).

Next in stage 3: names of rivers, seas, lakes and ranges (alive-world.md §6.4), then names and areas in the SVG and as masks.

Suite on `1f9546b` (maps of states and cultures): **green, 284 passed**.

## Stage 3, the rest: names of nature, and the exports

- **Seas, lakes, ranges, rivers** (`alive/nature.rs`), 0.5 s. Listed with `--example list_nature -- 1`. They have cards, renaming, new names and undo like towns, because names all come from `give_names`.
- World file: people version 2. A version 1 file opens and offers "Update" (tried in the app with the saved seed 1).
- **Names of what is larger than the view**: sample points over the screen, the widest part in view gets the name.
- **Shared label rules** in `alive/labels.rs`, used by the app and the export.
- **Exports:** states, cultures, borders, frontiers, towns, names in the SVGs; state and culture images with ids. "Export maps" now writes the vectors too: before, they could only be made with an example.
- **Bug found on the way:** the regional map was covered by one far-away state. `Region::contains` looked in one direction only, and exactly there the outline of that state makes a tiny loop where two border lines meet. It now asks in seven directions and takes the majority; test `a_tiny_loop_in_an_outline_does_not_turn_it_inside_out`. The loop itself (one in all borders of seed 1) is left: the cut at the coast cleans it up.

Suite on `0cc938f` (stage 3): 287 passed, 2 failed, both tests that list the kinds of names by hand; fixed in `a7a06c2`.

### Review of stage 3 (fresh context), all eight findings fixed (`7cdc521`, `816ea68`)

A strip of coast couldn't be clicked (the 39 km cell there counts as sea); range names over the 180° line got a wrong angle; "bay" didn't ask for a larger neighbour; "Black Sea Sea"; polygons in GeoJSON that crossed themselves after rounding (the cut is now done in whole steps of 1e-5°, so nothing is rounded afterwards); a wrong grey level for states without a culture; two texts. New test: no ring crosses itself, none runs beside the map's edge.

## Stage 4: borders, states and towns by hand

What was built: alive-world.md §6.3b. The simulation part came first (`rg-realms`, `rg-settle/src/by_hand.rs`, `alive/edits.rs`), then the tools.

Tried in the real app under Xvfb with seed 1 at Normal: paint a strip of land and undo it; claim an area; dissolve a state; move a seat (its state comes along), undo and redo; a click on water (refused, with the reason in the bar); a new town, a state founded in it; paint for a culture; save and load. Found and fixed that way:

- **Dissolving one state recoloured the whole planet.** Colours went by position in the list. They now come from the state's id, and `State::moved_from` keeps the colour when a seat moves. Neighbours of a change can still take another hue, because neighbours must differ.
- A claim could only be closed with a double-click. It also closes on its first corner now.
- The reason why a click did nothing was only in the status bar.

Good to know:

- Settling again takes 4.2-5 s at Normal in the cloud, for every border edit. Names stay instant.
- Seed 1 saved before today changes slightly at its first edit (its people came from an older version of the generator).
- A state founded in a small town between strong neighbours gets very little land (Kemot, 9,900 people: a dot). Raise its people, or claim land for it.
- Land cut off from its seat by a painted strip becomes nobody's.

Suite on `816ea68`: **green, 298 passed**, clippy clean, gates 0.909 / 0.030 / 0.782.

### Review of stage 4 (fresh context), all ten findings fixed

No crashes, but edits could be lost or hit the wrong town. The worst: one dab of paint on the (invisible) place a culture comes from wiped out the culture and renamed towns 6,000 km away; a card still open on a moved town's old id cloned the town; saving while an edit was being worked out said "Saved" without it; edits made for one town passed to another that came to its cell. The rules that came out of it: alive-world.md §6.3b, "Ids" and "Until the world has caught up". New tests: `edits_dont_pass_to_another_town`, `edits_under_an_older_id_move_too`, `a_culture_survives_paint_on_its_hearth`.

Tried in the app afterwards: save right after moving a seat, undo, load (the move is finished on load); rename a state while a stroke is being worked out; paint "Nobody", rub it out; Keep, a population of 2.5 million (the state grows), Remove; an old file of version 1. Found on the way: the note about older files widened the sidebar.

Suite on `3535556`: 301 passed, gates unchanged; its last step (doc tests) saw my half-written next change and failed to compile. The suite now runs from its own copy of the commit.

Matt: land cut off by a painted strip goes to **nobody** (as built). PR #3 is being watched. Codacy's check on the PR says "action required" without any text; it isn't part of our build.

### Stage 5: roads and sea routes

New crate `rg-routes`. What differs from the design, and why:

- **20 km grid for roads** (`ROAD_RES` 512) instead of 39 km: towns stand about 100 km apart, so a road between neighbours would have had three steps. Ships stay on 39 km.
- **From town to town first, then main roads.** The design started with roads between capitals. On plains these were ruled lines 900 km long that passed the towns by. Now neighbouring towns are joined first (of three neighbours only the two shorter ways), and the main roads between capitals and cities of 50,000 follow those. The rule for detours became unnecessary: the way by road to the six nearest towns is 1.09 times the straight line (median), 1.48 at the ninth tenth.
- A little luck in the ground (`Land::effort`), or roads over plains follow the grid's eight directions.
- Rivers are crossed where the line really crosses a river's course, not "from cell to cell"; a road that swings over a river and back has no bridge. Test against trying every river: `no_crossing_is_missed` (it found one missed at the corner of two cells).
- File version 4: `alive.routes` (JSON) and `alive.route_points` (single precision). Older files load without roads and offer Update.
- On finer worlds, towns move up to 45 km onto the real coast; the last 60 km of their roads give way (`Routes::follow`).

**In the app and in files (stage 5b).** Drawing: `ui/ways.rs`, by class from 16, 6 and 4 km per point; every fourth point from far away. Names and roads are made at the same time (`join`), so the stage "names and roads" costs little more than roads alone.

The gazetteer's test found a real flaw: ship routes were measured from harbour water to harbour water, so 316 of 18,000 trips were shorter than the straight line. They run from town to town now.

Two yardsticks in `rg-routes/src/tests.rs` changed: the road through a gap is now checked to be in the gap (before: longer than the one over the wall, which held only by luck of the ground), and the ship's distance includes the harbours.

An edit stays local: one town less changes 6 of 4,193 roads, all within 2,000 km.

**Fresh review of stage 5: 14 findings, 13 fixed.** The ones that mattered:

- One bridge in eight was missing: a river met near *any* bend of a road was ignored (meant only for towns on a river). Crossings are exact now. The old test used the function it tested; the new one asks on which bank a road's ends are, with rivers laid exactly through the roads' turning points, and fails with the old rule.
- The gazetteer hid the quickest way: "118 days on foot" where road and ship take 12. It gave tributaries' bridges the main river's name, listed crossings backwards on the way back, and wrote a file without days for people made before there were roads.
- Absurd numbers in a damaged file could make a search run forever. They are refused.
- On finer worlds only roads followed their towns; now ships, bridges, passes and times do too.
- Opening a version 3 file with hand edits would have made its people again without asking. `Alive::has_no_roads` is apart from `behind` now.

Left: a pass exactly at a fork isn't noted.

Suite on `9a13c33` (stage 5): **green, 316 passed**, clippy clean, gates unchanged. Drawing with roads, provinces and names at 3,000 km altitude: 9 ms per frame on the CPU of a quiet cloud machine (43 ms before was a busy one). Not measured on the M1.

**New goal from Matt: "until you're satisfied with the alive world layer".** Order: stage 6, stage 7, each reviewed and looked at in the app, then polish.

### Stage 6: provinces and landmarks

Built as noted in alive-world-roads-and-provinces.md §5 and §6. What came up:

- The first look at provinces: light dotted lines read as trails, "X PROVINCE" everywhere was noise. Now dark dashes, and half of them have own names.
- The first landmarks: a "volcano" 29 m high, no gorge at all, and a volcano on a mainland whose card said "an island in the deep ocean". Thresholds now follow measured distributions (seed 1), and each claim is checked.
- `a_finer_world_has_the_same_people` caught two flaws: volcanoes came from the finer world's plate map (Normal's is now kept in the file), and rivers saved in single precision could put a landmark into the next cell after loading (people now always read rivers as precise as the file has them).
- Tried in the app: cards, New landmark, a note, clicking away while writing, undo. In the SVG: symbols and names, the arc along the coast of Fasnoel.

**Fresh review of stage 6 (2026-12-24): 11 findings,** being fixed now, worst first:

1. A world where nobody can live crashes (a volcano without a culture asks for a name) and Generate loses it.
2. Removing a renamed landmark gives its name to its neighbour.
3. A note being typed is lost when the people are settled meanwhile, or while a world is generated.
4. A note can't be cleared once its landmark has shifted a cell; two edits can land on one landmark.
5. Moving a town renames its province, and brings back one that was dissolved.
6. "A province in the interior" is mostly false.
7. Bridges are "near" and named after towns up to 600 km away.
8. An absurd cell in a hand-made landmark crashes the settling.
9. A new landmark can be invisible (zoomed out, or on the map of cultures).
10. Small provinces are squeezed flat in the exports (59 of 986 under 70% of their land), some seats lie outside.
11. A dissolved crownland can't be brought back by a button.

### Stage 7: river boats, trade, religions (core built)

- **River boats** (`rg-routes/src/boats.rs`): from town to town down rivers of 100 m³/s or more, not through rapids. 60 km a day down, 25 up; closed in frozen months. Seed 1: 415 legs.
- **Trade** (`alive/trade.rs`): 19 goods from climate, height, coasts, forests and luck in the ground. Each town sells up to three it has more of than others, buys where the way is cheap (ship « wagon « pack), and the ways it uses become busy. A first ranking put tiny ports on top because ships pass them; now only goods that change hands or vehicles count in full.
- **Religions** (`alive/religion.rs`): each family of cultures has old beliefs; a few religions are founded in large cities and travel along roads and ships, slower among strangers and across borders; the largest one can split. About 60% of seed 1's people follow a founded one. At first it was 29%: too few for about 1300 CE.
- Still to come: cards, a map of religions, busy routes, exports, gazetteer, tests.

**Review findings fixed** (`15c1be9`), each with a test where one was possible (`edits_of_landmarks_stay_with_them`, `a_province_moves_with_its_seat`, `nobody_can_live_everywhere`). Suite on stage 6 was red for two reasons, both in tests: the names test had no load for the new kind of name, and a bridge may take the name of a new town beside it.

**Seen in the app:** layer "Religions" (founded ones strong, old ways pale), switch "Trade" (great rivers are the arteries, as they should be), cards with "Sells … to", "Known for", "Religion". A town's card had grown taller than a small window: it scrolls now.

**CI red on `15c1be9` and `3dd7d9a`:** `edits_of_landmarks_stay_with_them` found no two landmarks side by side on CI. Cause: a newer glibc there, whose `sin`/`pow` differ in the last digit, so the same seed gives a slightly different world (ARCHITECTURE section 5). Reproduced here by running the test with Ubuntu 26.04's libc6 (unpacked, not installed: `ld-linux-x86-64.so.2 --library-path <dir> <test binary>`). The test now puts the second landmark there itself, and passes with both. Tests share one small world (`peopled_world`).

**Open question for Matt:** should a seed give the same world on every computer? It would change all worlds once.

**Provinces were ribbons.** Export check on seed 1: 51 of 986 provinces were drawn at under 70% of their land, 40 seats lay outside. `SMALL_CELLS` (review finding 10) was the wrong cure: most had 7 to 14 cells, but in a strip one cell wide along a river, because rivers are slow to cross and both neighbours were faster on their own bank. Now a seat holds the cells around it, a town whose province is still a ribbon (under 60% in its body) isn't a seat and another one gets its chance (`provinces.rs`, 4 rounds), and border lines stay close to the grid where land is one or two cells wide (`borders.rs`, for states too). Result: 981 provinces, none under 70%, 6 seats outside by at most 9 km. Test `provinces_are_no_ribbons`.

The town card uses the whole height of the window now and scrolls.

**Religion edits are quick:** founding, ending or painting one took as long as settling everything (10 to 26 s); `believe_again` spreads only the religions again, under 5 s in the cloud app. Same result as the long way (test). The long way stays for finer worlds, for worlds where a generated town was removed or moved, for people made by an older build, and when nothing changed. A full settling of seed 1 takes 10 s here: towns 1.4, realms 1.7, seas and names 0.4, roads and boats 3.5, trade 2.1, the rest 0.8. Settling twice gives the same file, byte for byte.

**Clicked in the app, all fine, with undo where tried:** found and end a religion, move and remove a landmark, dissolve a province. The status line at the bottom no longer runs into the coordinates.

**Decided (Matt, 2026-12-24): seeds must give the same world everywhere.** All sims move to the pure Rust `libm` crate (through `rg_geo::DetMath`, and glam's `libm` feature); new worlds change once.

**Review of stage 7 (fresh agent, read-only, `d7fe0ed..63cb5be`), to fix after that:**
1. "End it" on a religion that split off: the next largest town founds the same one again (`religion.rs` `split`). Choose the city first, then look at `ended`.
2. Moving a seat writes down derived province names ("Tesil Crownland") as given by hand (`edits.rs` `move_town`): only when `has_own_name`.
3. Moving a founding city can make its religion vanish: store `HandReligion { exists: true }` for the new id.
4. Paint for one province can make its neighbour a "ribbon" and drop it whole (`provinces.rs`): judge ribbons without paint.
5. Paint for "Old Ways" is lost when that culture's hearth shifts; not reported as waiting (`of_religions`).
6. Lighthouses count river boats as sea routes (`landmarks.rs`).
7. Religion paint tests all cells against every stroke on one thread: use `Near` and `par_map` as `paint_locks` does.
8. A damaged file with an old belief of an unknown culture panics at the first rename (`check`).
9. `next_town` in `boats.rs` can loop forever on a stretch that ends where it starts.
10. Gazetteer: "road and boat" is summed up as "on foot and by ship".
11. Religion card looks up capitals by `seat`, all else by cell: they can disagree on finer worlds.
Also: `believe_again` misses a kept town whose generator town now stands in another cell (very rare).

**Seeds are the same everywhere (built):** `rg-geo/src/det.rs`, about 700 calls in 96 files replaced, `clippy.toml`, `world_hash --same`, CI job `same-worlds`. Here: glibc 2.39 and 2.43 give 134 of 134 identical fingerprints (two worlds, people, SVG, GeoJSON, gazetteer). Time of a 128 world: 11.7 and 12.3 s against 11.9 and 11.4 s before. Mac and Windows: see that CI job.

**Seeds: proven on CI for Windows and Linux** (run on `e20acf9`: all 134 fingerprints equal those made here). The Mac runner was still queued.

**The 11 findings are fixed.** What changed in behaviour:
- Founding cities are chosen among the towns as the generator had them (`founding_cities`, like states). Moving a founding city takes its religion along (same belief, same name); adding, resizing or removing a town no longer redraws the world's religions. Removing a founding city ends its religion and no other takes the place; the button's tip says so.
- `believe_again` makes the generator's towns again when towns were edited, so the short way is exact there too (it used to give up on moved or removed towns).
- Ribbons are judged without paint (one more `divide` when there is paint).
- Derived province names ("March of Tesil") are not written down on a move. A moved seat can still switch between a derived name and one of its own, because the id decides (`has_own_name`).
- `Waiting::founded`: states and religions founded by hand whose town is gone are listed too.
New tests: `religions_stay_with_their_town`, `paint_of_old_beliefs_follows_the_hearth`, more in `provinces_can_be_painted`.

**Second review (fresh agent, `63cb5be..de380bc`): the maths swap is sound; these were not, and are fixed:**
- A religion or state went to the wrong town when a town by hand stands in the cell of a lost generator town. `Settled::replaced` now says so, `towns_for_realms` lists both (the generator's as `gone`, the new one apart), and states and religions look for `instead_of` first.
- Luck went by a town's exact place, so one shifted inside its cell (or only kept on a finer world) could redraw the religions. Now by the centre of its cell. **New worlds' religions change once more by this.**
- Taking away the town of a religion that split off founded the same one next door.
- Removing a town made by hand left its state, religion, name and paint behind for a neighbour within 60 km (`remove_town` now forgets them).
- `believe_again` goes the long way when the towns come out differently than those stored (a file from another build).
- Old beliefs shared by related peoples: paint for either finds them. The number of religions goes by the generator's people.
- `-0.0` and `0.0`: `max` may give either, depending on the processor, and `total_cmp` tells them apart. Stored fields and the sorts of the erosion add `+ 0.0`.
- `libm` is pinned to `=0.2.16`.
- CI: `same-worlds` is a workflow of its own that a new push doesn't cancel (Macs queue for long), says which systems were compared, and has a third world (cold, drawn coast, edited people, no finer ground).
Not covered by the fingerprints: the real sizes, imported heights, regional bakes, raster exports.

**Seeds: proven on all three systems.** Workflow `same worlds` on `bb0a126`: Linux x64, Windows x64 and macOS arm64 (Apple Silicon) give the same 187 fingerprints, and so does this container (another glibc). Tests of the changed crates pass (35 `alive`, 15 realms, 11 settle, 32 erosion).

## Polish after stage 7 (Matt: "polish what's there first, then do the rest")

- **Clicked for the first time, all four fine:** Make it a province, Keep / Let go, Wilderness, Clear border edits.
- **Card:** name, facts, notes and buttons first; trade and travel lists at the end (they pushed the buttons out of sight). The scrollbar stands beside the text.
- **Notes on everything** (`AliveEdits::notes`, `HandNote`): towns, states, provinces, cultures, religions, seas, rivers, mountains. They follow their thing like names (`find`, `renumber`, `settle_ids`, `forget`), wait when it is gone, and are in the gazetteer and GeoJSON. Those of landmarks stay in `HandLandmark`.
- **Roads by hand** (`rg_routes::RoadEdit`, `hand.rs`; `HandRoad`): Build { two towns, class } is searched like any road, but prefers the direct way over old roads (they cost 0.9 instead of 0.6 of open country). Remove takes the stretch up to the next town or fork, known by its towns, or by its place if it ends at a fork. Applied one after the other to the generator's finished network, so the rest of the network stays the same to the last bit (tested).
- App: "Roads" in the sidebar, "Road to…" on a town's card, one tool with Main road / Road / Path / Take away. What isn't worked out yet is drawn in gold and red.
- `north at …°` beside "Write gazetteer"; also used by "Export maps".
- `alive.*` files are version 6 (sample `alive-6.json`).

### Polish, then stage 8 (Matt: "polish what's there first, then do the rest")

**Polish:** notes on everything with a card; roads by hand (tool "Road"; "Take away" on a road). A review found that taking one road away could cut others: `RoadEdit::Remove` now names both ends and never touches another road. Boat lines on finer worlds jumped between neighbouring rivers; they follow one course now (`nature::Downriver`), checked at Ultra.

**Design** (`docs/design/alive-world-powers.md`), read by a fresh reviewer before any code. What came of it: arms are kept like names, luck goes by the state's first id, trade gives no points, one shared last step.

**Diplomacy** (files v7). Over seeds 1-8: 4.8% of pairs at war, 8.9% hostile, 19.8% cold, 46.7% neutral, 11.2% friendly, 8.2% allied; at most 3 wars for one state. The first luck was skewed (seed and ids cancelled each other); `luck_is_even` watches it.

**Coats of arms** (files v8). `rg-arms` knows nothing of worlds: facts in, arms out; blazon, pixels, SVG. 39 charges drawn by us, no animals. Each state's symbol says why ("Ship for its harbour"); vassals carry their overlord's sign on top.

**Armies** (files v9). Soldiers by technology and by the worst relation. Seeds 1-8 (Medieval): 1.5 to 2.3 soldiers per 1000 people, 240 to 320 garrisons, 33 to 42 field armies, the largest 69,000 (an empire of 19 M people at war). Changed against the design: an army at war stands at the border town nearest to the enemy's seat as the crow flies, not by road, so that a road built far away moves no army; no riders; no notes on armies.

`last_step` runs in `set_names` only when a relation, arms or an army changed: a renamed town must not change what an older build worked out.

**Fresh review of stage 8 (diplomacy, arms, armies): 14 findings, 13 fixed.** What changed in behaviour:
- Arms follow their state wherever its seat goes (by the id it began with, `State::moved_from`), also on a second move and on undo. The rule "what many have becomes rarer" is gone: it made a coat depend on all others, so undo and a finer preset could repaint it. Still varied: at most 9 of 71 states share a symbol (seeds 1-3).
- "New arms" for a vassal keeps its overlord's sign, whoever that is (`HandArms::drawn`); arms made in the editor are shown as made.
- Relations over sea go by the distance between the ports' cells, and overseas armies by the ship routes: both the same at every preset. (`a_finer_world_has_the_same_people` had caught the second one.)
- "Reset armies" is there when an army was taken away too. An army with a size by hand doesn't depend on what the generator would give it. An army that has gone while "Move" was in hand is refused.
- Taking away one of two roads between the same forks takes the one that was clicked.
- A hand-made town that rules a state keeps the state's luck when it moves (`TownEdit::first`).
- A relation by hand between lord and vassal is listed as waiting. Damaged files: no endless river, no army in the middle of the planet, no overflow.
- **Not fixed:** files saved in the 30 minutes between `bee655a` and `9313fe6` with a road taken away don't open (`RoadEdit::Remove` got another field). Nobody should have one.

**Clicked in the app (seed 1), all fine:** an army moved, raised (also at sea), taken away, reset, undo; march text; the switch "Armies"; the town's garrison line; a colour of the arms changed by menu; notes with undo and redo; exported SVG and PNG of arms looked at. Garrisons were white squares, just like seats of states; now crossed swords, only beside towns that are shown.

**Open after stage 8:** arms for provinces; animals in the arms (a lion drawn by Matt in Illustrator could be pasted in as path data); notes on armies. Waiting for Matt's look.

Suite on `13e6403` (stage 8): **green, 349 passed**, clippy clean, gates unchanged. CI on `b512632`: tests, native builds, web and the seed comparison on all three systems are green.

## After stage 8 (Matt: "Ignore codacy, keep going")

- **PR #3:** the only open review comment was right (climate grids with one coarse row crashed): fixed with a test (`24b3aa9`), thread closed. Commits that only touch notes no longer start builds: they took places in GitHub's short queue for Macs, which made the seed comparison red ("NOT COMPARED") without anything being wrong.
- **Climate:** the stopped `climate-coasts` agent's work scored idea by idea. Kept: a warm ocean layer. Dropped: ocean highs, wind along mountains (climate-physics.md, last section).
- **Fjords built** (peaks-and-glacial.md §6a). Matt hadn't answered the spec's questions; taken as suggested there: fjord lines first, Earth-like ice ages, off on drawn coasts (switch). Seen in the app on seed 3 at Normal and Ultra: looks like East Greenland.
- **Review of climate + fjords** (fresh reader): ten findings, all fixed. The worst: fjords of the previous world stayed on a new one without rivers; the warm ocean layer divided by zero on some planet radii with warm poles (test: infinite at 1,190 km before the fix); it also added heat to the planet instead of moving it. With heat kept, Earth's scores stay and sea points go from 4.35 to 4.29 °C off.
- **Fjord names and cards.** People files are now version 10.
- **Fjord mask** in the raster export (`<name>_fjords.png`, share of each pixel, true width). Checked on seed 3 at 8192 wide and in the SVG: clean outlines, no holes, only fjords on the 180° meridian are in two pieces.
- **CI red on `8c45dfa` (two tests), fixed.** (1) A real bug that this climate's test world brought out: taking away the town of a branch religion could make another religion the largest, and that one split instead, far away. Now counted by the towns as the generator had them. (2) The export test took a border that passes 18 m from the 180° meridian for a rounding error (limit now 5 m; rounding makes 1-2 m). Checked with both climates.
- **Glacier wear built, off by default** (`glacier_cut`, slider "glacier wear ×"): land above the snow line below 60° falls from 0.3-0.8% to 0.01-0.10% (Earth 0.02%) on six seeds, and Ultra agrees. Found on the way: small rests of opened plateaus never eroded (the smooth lumps). Before/after sent to Matt; **he decides whether it becomes the default**. Then: bless new test worlds, run everything, new seed 50 pictures.
- **Review of glacier wear (fresh agent): five findings, all fixed.** Icy ranges inside a closed plateau opened the dry ground around them; a changed default would have changed old worlds; tiny strengths opened plateaus fully; last-bit differences at finer presets with 0; a misplaced comment. Six seeds measured again: same picture.
- Suite on `e6a9013`: green, 360 tests; CI green too, Mac included. Ultra seed 50 after the fixes: 0.05% above the snow line. `world_hash` runs with the default (glaciers off), so the systems have **not** been compared with glacier wear on; that comes with the new default. Waiting for Matt's decision on it.
- **Matt: "Keep going" -> glacier wear is the default (1.0).** Next: ice in regional bakes (peaks-and-glacial.md §5).
- New default: one test red, `a_gazetteer_makes_sense`. Not a bug: its guard "more than 10 roads over two rivers were compared both ways" depends on the world (18 without glacier wear, 26 at half, 6 at full); every comparable road agrees. Guard lowered to 3, the comparison itself is unchanged.
- Suite on `c1d0f9f` (new default): green, 360 tests. CI: Linux and Windows make the same worlds with glacier wear on; the Mac got no runner (cancelled), so it is still **not compared**.
- **Glaciers in regional bakes built** (`63016b2`; peaks-and-glacial.md §5 "As built"). Went wrong on the way: the land rose 800 m because only the rivers were slowed; the window's edge dammed glaciers; troughs were V-shaped because side cells had half the ice; gravel at the full rate of uplift filled every lake and the fjord. Example windows: seed 50 Ultra, `-53 82 250 1250` and `-63.3 90.2 300 1500`. Picture sent to Matt. Fresh review and full suite are running on it.
- **Review of glaciers in bakes (fresh agent): eight findings, all fixed, with tests.** On coasts that must stay as drawn the country rose by up to 50 m (rebound for ground that was put back); beds of new lakes were cut off at sea level; rebound made walls up to twice too steep; dry basins filled with water at several levels and closed lakes grew (now: older lakes keep the planet's size, dry basins stay dry); fjords could be cut off from the sea by the edge band; gravel passed through older lakes; small climbs on flat ground; ice coming across the edge didn't melt on its last link. Seed 50's two windows look the same afterwards. The closed coast is only checked on the made-up test planet, not on an imported map.
- Suite on `63016b2` (glaciers in bakes, before the review's fixes): green, 363 tests.
- **Coasts in bakes** no longer follow the planet's square cells (regional-bakes.md, last section). Before/after picture sent to Matt. Full suite on it is running.
- CI on `63016b2`: **Linux, Windows and Mac make the same worlds with glacier wear on.** (`21ade10` is red only because the Mac job was cancelled again.)
- **Close-ups in the app started.** Design `docs/design/close-ups.md`, reviewed by a fresh reader: build with changes; all 12 findings are in the text. Measured on seed 50 Ultra: history 28 s (once per world), planet 2 s, bake 31 s, 1.4 GB at the peak (with the test suite running beside it).
- Stage 0 and 1 done: the sea floor falls away from the new coast (the planet's old one stayed as a ridge under water); `Window` in rg-geo; `World.close_ups` and `World.eroded_under` in the file (schema 8); one colour function for the planet's picture and close-ups (all 13 layers unchanged, hashes).
- Suite on `723e08b` (coasts in bakes): green, 364 tests.
- **Stages 2 and 3 of close-ups done:** they show on the globe and the map, and the app makes them (sidebar "Close-ups": size, choose a place, list with go-to and remove; Esc stops). Clicked through under Xvfb: choosing, overlapping (red), waiting 55 s at Normal, go to, remove, Esc for the tool and for the job. New test `close_ups_gpu`: a close-up covers exactly its square on globe and map, also at the date line and near a pole. Changes against the spec: slopes from afar are read at most as coarsely as the planet's own (coarser looked flat at 2,000 km), with four reads so their grid doesn't show; close-up rivers are lit as flat; their fjords take the colour of coastal water.
- Known: rivers of a bake can run along the window's edge for a while (seed 50, -53 82, west side).
- **Review of stages 2 and 3 (fresh agent): nine findings, all fixed.** The real bug: close-ups were baked into the planet's lighting on load, so a removed one left its slopes behind. Also: the map's shading jumped at the edge; rivers sank up to 100 m under the terrain mesh; rivers too small to see were still drawn; Satellite colours (0.3 s per close-up) were painted again on every change of layer; starting one while a world is generated; Stop stopped other work too; the view jumped on removal; the web button only failed.
- **Stage 4 done:** "Export" beside each close-up writes 9 files (heights as 16-bit PNG and EXR, ground under lakes, colour, four masks, JSON). Blender recipe in `exports-raster.md`, rendered with 5.3.1; picture sent to Matt.
- Clicked: go to, export, remove (no slopes left, the view backs off slowly). For test scripts: at 1 frame per second send press and release together (`xdotool click 1`), egui drops clicks over 0.8 s.
- Suite on `6de5896` (all of close-ups): green, 377 tests. Linux, Windows and Mac make the same worlds.
- **Started: the planet's own coast between its cells** (`TerrainSampler::planet_height`), so globe, maps and exports lose the steps too.
- **Planet coasts and lake shores done** (`16401f2`; raster-renderer.md, last section). Looked at Normal and Ultra, globe and map, next to close-ups. The bake's own coast line is gone: it uses the planet's, so a close-up doesn't move the coast. Tried first: bends of a fixed size (cut narrow land and straits) and one that only bakes had (almost no difference to see).
- **Review of the coasts (fresh agent): eight findings, all fixed but one.** The real bugs: shelves beside the deep sea came up to 0 m and were painted as land; roads, ships and landmarks still asked the sign of a height between cells, so 1.3% of the roads ran through the shown sea (now 0.01%) and 13 of 343 landmarks stood in it (now 1); at Ultra some one-cell islands were missing on the globe (the coast field is now on cube faces, 0 cells wrong). Also: bakes drop ponds that a coast's bends cut off, and have the planet's lake shores; `MADE_BY` 2. Left: one-cell islands are steep-sided. Baking the coast field takes 2 s here, on every new or loaded world.
- **Goal (Matt, 2026-12-25): "until you're satisfied with the product".** The punch list is at the top of HANDOFF.md.
- **Up close, first round:** (1) Rock squares in snow: Satellite skipped snow on the very coldest ground. (2) Köppen's zones are worked out per pixel in the shader (`zone_colour` in planet.wgsl, `LayerLook::ClimateZones`); test `zones_gpu` holds them to the CPU's, all 30 classes. (3) States, cultures and religions: a finer picture (8192 wide) without sea or lakes, and the shader takes the commonest colour around instead of mixing (`LayerLook::Areas`), so colours end at the border lines. (4) The 30th parallel was drawn twice in the software renderer (`asin` jumps there): `atan2` now. (5) Rivers stopped short of lakes: in dry country many end in lakes under 2 m deep, which weren't drawn (21 of 41 lake ends at Normal, up to 860,000 km² of country). Lakes where a river ends are now shown whole, and lakes are followed across the cube's edges (`visible_lakes`). Worlds with people from before may have a road through such a lake until "Update".
- **Matt: new feature for the roadmap,** an MCP server / API for agents that help to blend an existing world in, by hand and creatively. Written down in ROADMAP.md with a first sketch and two questions.
- **Exports looked at** (seed 50 Normal, resettled): SVG and rasters good. Found: every coastal cell had a dimple in the sea floor, dots along the coast in Satellite. Near the coast heights now come from the cells of the same kind only, exact at the centres (`own_m` in rg-terrain/src/coast.rs). To do: names of states too small for their size on the SVG; the regional SVG is too faint.
- The web build compiles.
- **Satellite per pixel too** (`satellite_ground` in planet.wgsl, `LayerLook::Satellite`): edges of snow and forest were blurred squares at Ultra. Same test as Köppen's zones: at most 3 of 255 off anywhere. Heights for this come from land texels only (`land_at`). The height picture carries the snow noise as a second value (Rg32Float).
- **Suite on `351703c`: red, one test** (379 passed), and CI on the same one: `lines_stop_at_the_shore_and_join_up` expected the shore at exactly 0° longitude; coasts bend now. It asks the surface where the shore is, and still checks that lines end on it to 0.05°.
- **"Map of this view"** (File section): what the view shows as an SVG for Illustrator, north up, up to 8,000 km across, 17 s here. Coasts and lakes in it have points every 1-2 km (`extract::finer` halves the outline's pieces and moves the new points onto the real line). States that only reach into the frame have their name there. Pressed by hand under Xvfb, file looked at.
- World SVG: names of states and oceans grow with their size (up to 72 points instead of 26), and shrink where something is in the way instead of being left out.
- **First minute, by hand:** while the first world is made the view is empty with the progress in the middle (it had degree labels floating in black, zooming led into flat blue, and the text ran out of its box). To look at: "names and roads" is 18 of 71 s at Normal here (with a test suite beside it).
- **Boats follow the drawn river** (`river_lines::boat_lines`, app and SVG): 630 of 659 boat ways on two worlds, 11 ms; the rest keep their stored line. Lengths stored stay (the drawn way is 6% longer, median).
- Suite on `048b1a1`: 381 pass, 1 failed: `earth_like_planet_is_plausible` took 20 s against its limit of 15 s because I ran the app and a close-up beside it; alone 4.4 s. Not a fault.
- Close-up made by hand in the app (choose, click, 146 s beside the suite, shown, zoomed into): good. Plain ground outside close-ups stays: Matt had procedural detail removed in s03.
- **Eight close-ups in one world** (115 MB file): load and show fine. Ugly and fixed: the planet's fjords lay on them as flat ribbons with the close-up's own river beside. They are sea in the bake now (`MADE_BY` 3), rivers end in them. Boats follow the close-up's rivers. Ribbons end at the exact edge, and fade out in the open sea (coasts are sharp now, so the old third of a cell stuck out).
- **Review of the code since `351703c` (fresh agent):** one bug that mattered: a boat started at the *lowest* river point within 25 km of its town, so at Ultra every way began with up to 25 km straight across land. It starts at the nearest one now. Also fixed: "Map of this view" was too wide away from the equator in Map view; no state's name on maps under ~100 km (`labels::areas_close`); outlines skipped on maps smaller than one piece; lakes smaller than a texel on Satellite; sampling around the poles; file names of near views were the same. Left: `finer` can cross itself at sharp corners, about once in 50,000 pieces.
- **Review of the agent API design (fresh agent): go, with changes.** The main ones: start read-only on a world file, not by moving the app onto a `Session`; a list of changes needs a *plan* in the core first (names for things that don't exist yet); edits belong to one seed; old maps by known points, with the error reported. All in `docs/design/agent-api.md`.
- **Rivers no longer run along a close-up's edge** (`2deb4b8`).
- **Agent server, stage 1** (`rg-mcp`): read-only, on a world file. A fresh agent used it: stable, but wrong in five places (distances to middles instead of borders and shores, pale fjords, `at` without fjords, planet rivers drawn over close-ups, a black weave when zoomed into one). All fixed, with six smaller ones; list in agent-api.md §6 "As built". Of 117 fjords in the test world, 100 checked by their own point: 87 answer with their own name, 9 with a neighbour's they join, 4 with the sea they open into.
- **Straight walls in dry high ground.** Rivers eat back at one speed in all directions of the grid, so plateaus ended as plates with ruler-straight edges. `70fcbdf` (patches of uneven rock) helped, but I claimed too much: the reviewer showed one at seed 7, -15.3/121, sharper at Ultra. What it took: real lengths for diagonal steps; rock that differs from cell to cell too (`UNEVEN_CELLS`; patches alone leave straight edges at any strength); at Ultra, weak and strong rock for the steps rivers eat into (`WEAK_ROCK`: at 2.5 some edges stay straight, at 8 every river sits in a gorge, 3 chosen by eye) and Normal's heights read from a place that wanders by a cell (alone it did nothing to see). Also: cell-sized blocks up to 3 km high in lowland, rests of a province marked "just cut". A count of straight steep edges went from 20.3 to 15.4 per 1000 along the grid (seeds 7, 3, 50, Normal): most of what is left are real valleys. Pictures decided. Every new world changes; Ultra has bays and spurs along its scarps now.
- **Imported coasts, by hand:** a drawing with dark land on light paper is recognised (light all round its edge) and read the right way round; JPEG works (`zune-jpeg`); the green tint goes away once the world is made. Tried with a JPEG drawing as a patch on seed 12: 60 s, right coast, towns and states on it.
- **Walkthrough: saving and opening.** Found: the only way to open a world was "Load latest"; Save wrote `world-<seed>.rgworld` over whatever was there, also over another world of that seed; closing the window lost everything without a word; an imported world showed the green tint again when opened. Now `documents.rs`: a world knows its file; Save, Save as, Open, Open latest, ⌘S, ⇧⌘S, ⌘O, the file as an argument or dropped on the window; "Save your work first?" when closing or opening with changes no file has (coasts, climate, people, close-ups; not for an untouched seed). A world with another seed starts a new file, `world-12-2` if `world-12` exists. Coast undo no longer reaches back into the world opened before.
- Shortcuts read the modifiers of the key press, not of the frame: in a slow frame ⌘S was lost and ⌘R could count as R (a new random world). ⌘S works while a slider has the keyboard.
- Checked under Xvfb: opened by argument, close-up made, closed with "Save", reopened (close-up there), colder climate with the close-up shown, ⌘S, closed without a question. File dialogs can't be tried here.
- The disk was full once: 12 GB of raw height dumps from December 23 deleted (own experiments, old land algorithm).
- **The straight line on the sea floor** (seed 50, -66/100) was a ridge's rift valley that ran up onto a shelf and stopped there. What spreading leaves on the floor now fades out where the sea is shallow (10% at 200 m, all of it from 2,200 m on; `finish` in relief.rs). Looked at in Ultra: gone, deep floor unchanged.
- **Close-ups in the regional map (SVG).** Inside a close-up's window its own rivers, lakes and contours take the planet's place (`vector/close_ups.rs`; outlines by marching squares on its samples); as many rivers as the scale can show. The planet's big rivers bend to meet the close-up's own at the edge (up to 20 km). Names stay on the planet's rivers and lakes. Also in the agent server's `map`. Checked on six close-ups of seed 7.
- **Rivers on plains ran dead straight** in close-ups (7 km at a time, where the water found its way across a flat). `CloseUp::curves` now shifts them to both sides by a smooth field, full on ground level within 4 m over four samples, none at 15 m, near water or the edge. Only the drawn line: receivers and heights are as before. Rivers that only run along the window's edge aren't drawn.
- **A crash found by hand:** seed 50 in Ultra with a cold climate panicked while naming ("some proposal obeys the rules"); the app said only "The people stay as they were". Sound changes could turn a daughter language's word for the sea into one that the filter refuses in every name: 1 language in 500. Such changes are now skipped, and a language that still can't make a name of some kind gives an old root. Test: `every_language_can_name_every_kind`.
- A world without people that could have some (saved before they were ready) has a button "Settle people"; it said to generate a new one.
- Checked by hand: a new climate while a close-up is baked. The bake goes on with the climate the land was made in (`World::eroded_under`).
- **A bug in settling the people no longer costs the world:** `GenJob` used to lose the finished world with them. Failed jobs (`worldgen::Poll::Failed`) say in the console what went wrong.
- `examples/stress.rs`: small worlds with settings from the sliders' whole range, each settled, given another climate, saved, opened and drawn. Running over hundreds of worlds now.
- **Review of the code since `4fd4e00` (fresh agent): ten findings, all fixed.** Losing work: ⌘Q on the Mac ended the app without the question (`mac.rs` lets the menu's Quit close the window; the Dock's Quit still ends it at once); close-ups were compared by a number that is used again; keys went through the open question (Esc stopped the running work, G began a world behind it); ⌘S could replace a world made from another imported map, or one with close-ups, by a new one with the same seed; edits weren't saved when the seed box said something else; a name typed without extension could overwrite. Now G and R ask when close-ups are in no file, and a world made with settings of one's own counts as work. Asking for nothing: other radii, heightmap lakes. On regional maps a planet's river joined a bigger neighbour's at a close-up's edge; they are matched by basin now. The Mac code can be checked in the cloud: `rustup target add aarch64-apple-darwin`, `cargo check -p rg-app --target aarch64-apple-darwin` (4 min).
- Full suite green on `ed8ce44` (395 passed).
- **Big rivers ended at the edge of close-ups.** Found while checking the joins in a regional map: a river of 1.4 million km² came into the window at 36/12, and seven samples on it was gone. When a committed river comes in, goes out over a corner and comes in again, all its links were crossings of their own: the mouth of the small stream before (or of the river itself) lay beside the place where the big one came in, and swallowed it. Five of 13 entering rivers in one world with eight close-ups. `Planet::crossings` now leaves out a way out that comes back within two cells and 1.5 cells' distance, and takes its water off what comes back. Test `rivers_that_cut_a_corner_outside_go_on` (fails on the old code). `MADE_BY` 4.
- **Borders and roads wind** (`alive/winding.rs`). In a regional map they were straight sticks with corners beside rivers that wind: the realms are drawn on 31 km cells. Now, when they are drawn or exported: a border gets a point every 4 km and is bent by one field of small shifts that depends only on the place (so shared borders stay shared, and lines don't start to cross); roads by the same kind of field, with towns, bridges and passes held still; and a border that goes along a river (20,000 km² or more, within 12 km, 32 km long or more) lies on the river as it is drawn. In close-ups it goes over to the close-up's own river. All in `alive::as_drawn`, which the app's lines and all exports use (0.3 s with eight close-ups on a busy cloud machine). Seed 7: 19 of 2,299 towns are on the other side of their border now, 12 before. Nothing of it is in the file, so older worlds have it at once.
- **That was wrong at first (`3b2d550`), CI found it:** the bent lines were stored. Then the same people had other borders on a finer world, and roads (single precision in the file) changed by saving. Now the world keeps the plain lines, like the rivers' (`river_lines`).
- **Review of `1c1fc0a..b81b597` (fresh agent): four findings, all fixed.** (1) An outline fell apart here and there, because the end of a line was rounded twice. (2) A narrow land along a river lost its ground: both banks were laid on the river. Now a stretch goes onto a river only where no other border is within 6 km, and no two take the same stretch (`Space`, `take`). (3) Province borders ended up to 12 km from the state border once that lay on its river. Now provinces are drawn after the states: where they are the same border they are the same line (842 of 844 in the test world), and the others are led to it (`provinces`). (4) A new world, Open… and quitting threw away a close-up in the making without a question. Sound: `crossings`, `join`, `Course`, saving, the Mac menu by reading.
- By hand: R while a close-up is baked asks "Stop the close-up?"; the question used to claim that finished ones were unsaved too.
- With the layer States on and eight close-ups, every edit bent all borders ten times (0.3-0.6 s each). Now `ui::people::rebuild` does it once and `bake_layer` uses that (`PeopleView::drawn`); the picture is the same to the pixel.
- CI: `build` on `3b2d550` was red for a real reason (stored bends, see above). `c238c73` and `8208bfa` are red only because the Mac job waited 15 minutes in the queue and was cancelled.
- **Checks at the end:** local suite green on `ed7c88c` (407 passed), CI's tests green on `3ca1f61`; 30 small worlds with extreme settings, every third with a close-up: none went wrong. Not tried anywhere yet: the app by hand on a Mac.
- **Quitting on the Mac, once more:** the Dock's Quit still ended the app without a question. Instead of changing the menu, winit's application delegate now gets the method `applicationShouldTerminate:` (`mac.rs`), which every way to quit goes through. `RG_QUIT=1` quits that way in a script, `RG_LOAD=ask` opens the file dialog; the Mac job in `build.yml` does both and keeps pictures.
- **SVG:** where a state's, culture's or religion's border lies on a river, it is drawn in long dashes (layer "State borders on rivers"); solid, it hid the river.
- **Tried on a real Mac (CI, `f6f899e`), with pictures:** the app draws with Metal; quitting with nothing unsaved ends it, with an unsaved close-up it asks; the file dialog opens in `~/RealmGenesis`. Making a Normal world takes 33 s there, a close-up 24 s. Two things came up on the way: a scripted quit has to come between frames, and window screenshots never arrived when another window covered the app (`ui_shot_waits` asks the GPU for them now). Not tried on a Mac: saving through the dialog, and Quit from the Dock itself (it uses the same call).
- Local suite green on `f94268f` (408 passed).
- **The rest on the Mac too (CI, `501f407`):** the quit message the Dock sends (`NSRunningApplication.terminate`) ends the app, or asks when a close-up is unsaved; a world saved through the dialog opens again from its file. `.github/try-on-mac.sh`.
- **Matt cleared the goal and asked whether the roadmap is clear.** It wasn't: the alive world, sea floor, close-ups and exports still stood as "next". `ROADMAP.md` rewritten from the code: built, waiting for Matt, next, later, dropped. The old text is in git at `501f407`.
- **Matt: "what will you add to the Roadmap so we have near feature parity with other map creators".** Read eight programs' own pages, compared with our code (`docs/research/2026-12-25-other-map-creators.md`). Seven steps added to `ROADMAP.md`. Order is my proposal, not yet confirmed.
