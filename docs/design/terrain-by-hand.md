# Mountains and rivers by hand (roadmap step 2)

Status: **reviewed (`terrain-by-hand-review.md`), being built** (progress at the end). Brief: `docs/swarm/hand-terrain.md`.

**State (2026-12-26): all three parts, mountains, rivers and lakes, are in the app.** "Next" at the end has what is unchecked.

**Order after the review:** (1) ranges, plateaus, basins; (2) one river from source to sea; (3) lakes. Not in the first version and not in the file format: moving landmasses, hills, "large" rivers, rivers that join drawn lakes. Sections 4 and 5 change with parts 2 and 3 (review points 1-3, 5, 11-13, 16, 17); section 6 needs a design of its own.

**Goal:** the author paints a mountain range, a plateau, a basin or hills, lowers land, draws a river, puts a lake somewhere, moves a landmass. It is stored, goes through ⌘Z, survives "Generate" and every detail preset, shows in close-ups, and an agent can do it too.

## 1. The idea

A stroke is an instruction to the physics, not paint on top of the result.

- A range is **uplift with an age**. Erosion cuts its valleys, rebound lifts it, the climate rains on one side of it. The program finds how much uplift gives the height that was asked for.
- A river is **a course the drainage has to take**. The solver works out the height of its bed like that of any other river, so the ground gives way: a gorge through a range, a broad valley in a plain, and streams from both sides that run into it.
- A lake is **a stretch of river without a fall**. Valleys grade to its level.

The simple way (add heights at the end) is still needed twice: as the quick preview while drawing, and at Draft, where nothing erodes.

## 2. What is stored

`TectonicsParams::by_hand: ByHand` (crate `rg-tectonics`, module `by_hand`), beside `conditioning`, because it is the same sort of thing: what the author wants, not what came out.

```
ByHand { edits: Vec<Edit> }                       later ones win where they overlap
Edit   { id, seed, enabled, shape: Shape }        seed: as with coast strokes, only on that world
Shape  = Relief { kind, path, width_km, height_m, age }     kind: Range | Plateau | Basin
         (later: River, Lake)
```

- `path` is a list of places on the globe (unit vectors), `width_km` the full width of the brush. No pixels, no cells: every preset reads the same line.
- In the file: `by_hand` in the header, as JSON. Absent in older files: nothing by hand. No new schema number is needed to read old files; older programs would ignore it, so the number goes up by one.
- Undo: `ByHand` is small and plain data (`Clone`, `PartialEq`). The app puts it into the same snapshot as `Conditioning`. One gesture = one entry.
- Agents: the same `Edit` as JSON, so `change` can carry it.

## 3. What each tool does

| Tool | The author gives | In the history (`transient.rs`) |
|---|---|---|
| **Range** | crest line, width, height of its tops above the sea, young or old | uplift with a ridge-shaped profile across the line. Young: over the last 20 Myr, still rising. Old: 90 to 40 Myr ago, with a hard core, so that something is left of it. Its rock is that of a belt (rivers cut it faster than old quiet land), its folds run along the line |
| **Plateau** | area, height | uplift with a flat top over 20 Myr, on quiet rock, so it stays whole inside and is cut at its edges. High and dry enough, it closes by itself like Tibet |
| **Basin / lower land** | area, height | the ground sinks. It never goes below its own river: sediment fills it, and where it is dry it may end as an inland sea |

**A stroke replaces nature's uplift** where it lies (by its profile). Otherwise a low range drawn over a high one would need negative uplift and come out upside down, and a basin over mountains would have to sink without end.

**Height is absolute** (metres above the sea), because that is what one reads on a map. It means:
- range: the **tops along the crest**, i.e. the highest cell across the line at each place along it, at Normal;
- plateau and basin: the **average** of the middle of the area.

**How the height is met.** Uplift and height aren't proportional (valleys, rebound, crust that spreads). So each edit has an amount per 90 km of its length, and after each of the solver's 20 rounds that amount is corrected by 60% of what is missing. It is bounded (25 km up, 3 km down). Basins stop sinking where sediment already fills them to their river's level, and stop moving before round 10, when the inland seas are decided. Closed provinces are chosen from nature's crust plus drawn plateaus; ranges and basins always have valleys that lead out. `by_hand::reached` tells how high each stroke came out, for the author. Valleys stay the physics' own: only the average along the line is steered, never a single cell. Limit: 6,000 m, because the crust model holds no more over a whole cell.

**Overlaps:** the later edit decides; the earlier one isn't measured there any more.

**Over water:** a range or plateau higher than the sea makes land (an island chain); a basin never makes sea. For that there is the coast brush. With drawn or imported coasts (`strict`) no stroke makes land: there the mask decides, and the author should use the coast brush first.

## 4. Rivers

1. The line is turned into a chain of cells, each a neighbour of the last: the cheapest way over land that stays by the line. It ends at the first cell of the sea after the line's own mouth, in a drawn lake, in a river drawn earlier, or (if the line stops inland) it finds its own way from there.
2. In every round, and again in the final routing, the ground along the chain is lowered until it falls from source to mouth, and its cells drain into each other. So no water can leave it and none has to climb.
3. **The source gets water of its own**, as much as a river needs to be shown (20,000 km² worth; "large" five times that). Without it, the upper part would be too small to appear, and too weak to cut a valley.
4. Neighbours see a low river and run into it: tributaries, without doing anything for them.
5. Closed plateaus open along the river. Ice, plains and rock work as usual.

A river can't leave the sea and can't run up into itself. Two drawn rivers that cross become one from there on.

## 5. Lakes

In the solver a lake's cells lie on the bed of the river that leaves it (no fall, no travel time). At the end the lake is level with its outlet and has its bed dug below that. The outlet is the drawn river if one leaves it, else the lowest place on its shore. It is full and flows out, however dry the climate: the author asked for a lake.

## 6. Moving a landmass

The author circles a landmass (or clicks on it: the outline is then found and stored). `Move` turns, resizes and shifts everything inside the outline: crust, heights before erosion, and the uplift history with its mountains. Sea floor fills the place it left. Then rivers and climate are made anew in the new place, because a continent moved to the tropics has other rivers. Plates stay where they are.

Coast strokes and by-hand edits made on it move along (they are transformed once, when the move is made).

## 7. Order

Nature's crust (`transient::history`) is worked out from the heights and coasts **without** the edits (`TectonicSnapshot::untouched_m`), so it is exactly that of the unedited world: no height counts twice, and new land doesn't change how an island next to it was built. The drawn uplift is added on top.

1. crust, plates, sea level: as today, without looking at the edits. So the sea level never moves because of a mountain;
2. landmass moves;
3. rough heights of the edits (the simple way), for the coast, the first climate and Draft;
4. history: uplift of each edit added, amplitudes steered per round; rivers and lakes in the routing;
5. finer presets: the same history, uplift included, on the fine grid; rivers and lakes on their own fine cells;
6. final climate on the finished ground, close-ups from the committed ground and history (nothing special needed).

## 8. Nothing changes far away

Two things could carry a change around the globe: the sea level (§7, solved without the edits), and the climate before erosion (runoff is relative to the planet's average, and one flipped river changes its whole basin). So erosion gets the climate of the world **without** edits, everywhere. (Blending in the edited one within 1,500 km was tried first: a median change of 60 m at 1,000-2,000 km. How much of that the climate caused isn't measured yet.) The price: a drawn range's rain shadow shows in the final climate, but not in how fast its rivers cut. What reaches out by itself is the crust: rebound (100 km) and spreading (200 km). **And rivers:** a range that turns a river changes that river's old and new valley all the way to the sea. So the promise is "nothing changes outside the river basins it touches", not "nothing far away". Measured under Progress.

The final climate is worked out honestly for the whole planet, so rain and temperature may change a little anywhere, and with them towns.

## 9. Quick preview

`by_hand::preview` answers for a list of samples of the shown world: their height with the edits added the simple way. Only samples near the edit that is being drawn are touched, so it takes milliseconds. It is honest about being rough: no tributaries, no gorge.

## 10. Limits

- Uplift lives on Normal's 31 km cells at every preset, so a stroke is at least 60 km wide.
- The height asked for is an average over 31 km. Single peaks at finer presets and in close-ups stand higher; the window should say so.
- Heights above 6,000 m as an average over a cell don't exist in the crust model.
- Imported heightmaps win over edits, exact and guided ones, by their weight.
- `LandModel::Steady` knows no edits (only used by tests and imports).
- Edits belong to a seed, as coast strokes do.

## 11. In the window (2026-12-26)

`rg-app/src/ui/mountains.rs`, the group "Mountains" of the Land tab: Mountains (young or old), Plateau, Lowland. Draw a line or click; height and width; a list with on/off, choose, delete. Until "Apply changes" a sketch lies on the planet (`by_hand::preview`, coloured and lit). Undo and "unsaved work" know the strokes (`history::same_drawing`, `documents::Work`). When a stroke came out more than 15% + 50 m off, the list says so and why.

## 12. Only the river basins it touches

How rivers share out a continent hangs on every metre, so one stroke used to change single places on every continent, by up to 2.5 km. Now `solver.rs` solves twice: first the world without strokes; then, with them, only the river basins that a stroke touches (`Raised::reach`). All others are held at the first result (`Given::walls`): no river crosses into them, and their every number is taken from the first solve. Outside the touched basins the difference is exactly 0.

Where a touched river ends inland, in a sea or on a closed plateau, that end stays as it was and goes on taking the water in (`Given::sinks`). Only a stroke on the end itself frees it, together with all its rivers and the basins it would overflow through.

**At finer presets this isn't exact.** They route the rivers again on their own grid, without walls: at 640 cells, 1.4% of the land outside the touched basins moved by more than 50 m (most: 2 km, valleys that changed places). Holding it there too would double the time of every fine world; not done.

 It costs one more solve: at Normal 34 s in place of 25.

## 13. What was measured (seed 1, Normal, four cores)

- Young range of 4,500 m: stands at 4,540 (4,596 at 640 cells). Old range of 1,800 m: 1,734 (1,645). No pits that weren't there without them.
- **The old range used to overshoot** (3,336 m): all its uplift lay 90-40 million years back, so a correction showed only many rounds later, and by then the steering had asked for ten times too much. Now half of it goes on until today: old ranges do rise a little, as what wears off makes their crust lighter.
- **A lowland of 200 m in the middle of mountains stands at 1,252 m.** That is its river's way out: it can't lie lower than that. The app says so.
- People (seed 7, a 2,000 km range): beyond 4,000 km 2,051 of 2,054 towns stand where they did, 90% with the same name; within 1,500 km 76 of 125.
- Without strokes, every world is bit for bit what it was (`world_hash --same` against CI's run of 8d3eb5a).

## 14. Rivers as built (2026-12-26)

Simpler than section 4, because the solver's heights always fall along its own rivers, and everything after it keeps the solver's course wherever that is downhill:

- `rg_tectonics::by_hand::river::lay` turns a line into a chain of cells: along the line (with some wandering), into the sea or into a river drawn earlier. A line that stops on land goes on by the lowest way out. One that would cross an imported map is left out, and the list says so.
- `rg_erosion::by_hand::follow_drawn` sends the water down the chain in every round of the solver and of the finer presets (`AgedLand::rivers`). That is all: no change to lakes, fills or the last routing.
- It is laid over the world **without** drawings (the first of the two solves), and frees every basin it passes. Closed plateaus and inland seas it runs through are drained.
- **It cuts 12 times faster than others of its size and falls as gently as one with 20 times the water** (`CUTS_FASTER`, `LIKE_LARGER`; chosen by eye). Before that, a small river through a new range had to climb it: its source stood at 1,556 m in land of 200 m, like a dam (review point 5). Now 239 m, with a gorge.
- Its source has the water of 30,000 km² of average land (`SPRING_M2`). This counts in the stored drainage, so towns, borders and names treat it as the river it is.

Measured (seed 1, a range and three rivers): all run along their lines, at Normal and at 640 cells; no new pits; outside the touched basins 1 cell over 50 m at Normal.

Known limits: a close-up around the source doesn't know of the spring (review point 1). The slider for the smallest river shown can hide a drawn one that is small.

## 15. Lakes as built (2026-12-26)

- `rg_tectonics::by_hand::lake::fill` finds a lake's cells: on land, not at the coast, with a wandering shore and a shore between two lakes. At least 80 km wide, because maps leave out lakes under 3,900 km².
- For the routing, `rg_erosion::by_hand::sink_lakes` lowers the ground under it to a pit. The solver's own filling then finds the lowest place of the shore, and all its water leaves there. A drawn river in it takes that part instead.
- No fall and no travel time from lake cell to lake cell, so its surface is level and the valleys around it grade to it.
- At the very end (`LakeCells::dig`) the bed is dug below the water. It can't lie below the sea (heights under 0 are sea here), so a lake in low land is shallow; the list says how deep.
- Not in nature's inland seas, and on one side of a closed plateau's rim.
- **One way out.** The first drawn river that leaves a lake is its outlet; later rivers end in it. If rivers only run into it, the first goes on out of it along the lowest way (`river::lay`). If a circle still forms, only the last river in it gives way.
- **One level at every preset:** finer worlds take Normal's (`levels`, `drain_with_lakes`), and ground that drains into the lake isn't lower than it. Before, one low cell on the shore pulled a whole lake from 172 m down to 6.

Measured (seed 1): level to within 0.1 m, no new pits. Where a touched basin sinks, its held neighbors stood over it as a cliff (up to 400 m). `soften_edges` lets the ground beyond the divide sink with it, 5 m less for every km, but every river keeps a quarter of its fall. Now a single new step is over 200 m (253 m), and the change reaches a few cells further out.

## Next

1. A plateau 700 km wide near 14° S 38° E on seed 1, where it may close like Tibet; a close-up across the edge of a touched basin.
2. A close-up around a drawn source, and across a gorge (review point 1).
4. A lowland that is dry and closed (Death Valley) could lie below its surroundings' rivers.
