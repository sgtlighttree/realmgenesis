# Mountains and rivers by hand (roadmap step 2)

Status: **reviewed (`terrain-by-hand-review.md`), being built** (progress at the end). Brief: `docs/swarm/hand-terrain.md`.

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

## 11. For the window (when the new shell is in)

- `Work::of`, `same_edits` and `not_in_world` in `rg-app/src/documents.rs` must know `tectonics.by_hand`, or an edit made since the last Generate doesn't count as unsaved (review point 9).
- Undo: `ByHand` belongs in the same snapshot as `Conditioning`.
- Say it when `by_hand::reached` is far from what was asked, and that the height is an average.

## Progress and next steps

**State, 2026-12-25 22:55 UTC (paused).** No code has landed. Part 1 is in `docs/swarm/hand-terrain-wip.patch`, two commits on 7c53be3: `git am docs/swarm/hand-terrain-wip.patch`. The first is part 1; the second only keeps the unfinished, never compiled drafts for rivers and lakes (`water.rs`, `by_hand_rivers_draft.rs`; neither is in a `mod` line).

What part 1 has: `rg_tectonics::by_hand` (data, lines, shapes, rough heights), `rg_erosion::by_hand::Raised` (uplift, steering), hooks in `history`, `solve_history`, `solver.rs`, `erode_canonical` and `file.rs` (`by_hand` in the header), `rg_pipeline::by_hand::{preview, reached}`, and the example `by_hand` (three pictures side by side: without, simple way, built in; plus numbers).

Review points checked against the code: 4, 6, 7, 8, 10 and 15 are right. Taken care of in the patch, but only 4 and 6 have been seen working.

Measured with the **first** version of part 1 (seed 1, Normal):
- a world without edits: `world_hash --same` identical to before;
- young range 4,500 m: reached 4,483. Plateaus 4,500 and 1,200 m: 4,480 and 1,209. No pits;
- old range 1,800 m: only 487. Basin 200 m in the middle of mountains: 1,021 (probably its rivers' way out; not checked);
- a small stroke at sea: nothing over 1 m beyond 500 km. A 3,000 km range or a plateau on a continent: medians 60-130 m up to 1,000 km, a median of 0 beyond 4,000 km, but single places there changed by over 2 km. Why isn't known;
- preview 33-69 ms at Normal. Generating takes about 60 s instead of 45 on two shared cores.
- **Built in or simple way?** Built in wins clearly: the simple range is a sausage on top of the rivers, the other has ridges and valleys, and the rivers go around it.

Changed after that and **not compiled or run**: outlines that wander (a round plateau looked like a button), no seam beyond the ends of a line, a harder old range that rose 90-40 Myr ago, erosion on the unedited climate only, and `outside_basins` in the example.

**Next:**
1. `git am`, build the example, run `world_hash --same` before and after.
2. Run it on these (window `-36 17 7000`, seed 1), look at the pictures and fix the old range:
   `[{"kind":"range","path":[[-33.75,3.11],[-38.26,13.02],[-36.67,25.83],[-39.05,40.46]],"width_km":350,"height_m":4500,"age":"young"},{"kind":"basin","path":[[-52.93,-27.16]],"width_km":900,"height_m":200},{"kind":"range","path":[[-14.99,45.57],[-8.49,38.84],[-6.94,31.13]],"width_km":300,"height_m":1800,"age":"old"}]`
   and on a 700 km wide plateau near 14° S 38° E, where it may close like Tibet.
3. Find out why single places beyond 4,000 km change: does the promise "only the river basins it touches" hold?
4. Tests: height within 15%, no pits, unchanged coast with drawn coasts, an imported heightmap wins, file round trip. Raise `WORLD_SCHEMA` (8 now; check if somebody else has). Clippy. Ultra against Normal, a close-up, preview time at Ultra.
5. Land part 1. Then part 2 (one river to the sea) with review points 1-3, 5, 11-13, 16; then part 3 (lakes) with 17.
