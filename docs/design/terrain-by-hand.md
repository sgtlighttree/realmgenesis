# Mountains and rivers by hand (roadmap step 2)

Status: **design, 2026-12-25; being built** (progress at the end). Brief: `docs/swarm/hand-terrain.md`.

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
Shape  = Relief { kind, path, width_km, height_m, age }     kind: Range | Plateau | Basin | Hills
       | River  { path, water }                             source first
       | Lake   { path, width_km, depth_m }
       | Move   { outline, to, turn_deg, scale }
```

- `path` is a list of places on the globe (unit vectors), `width_km` the full width of the brush. No pixels, no cells: every preset reads the same line.
- In the file: `by_hand` in the header, as JSON. Absent in older files: nothing by hand. No new schema number is needed to read old files; older programs would ignore it, so the number goes up by one.
- Undo: `ByHand` is small and plain data (`Clone`, `PartialEq`). The app puts it into the same snapshot as `Conditioning`. One gesture = one entry.
- Agents: the same `Edit` as JSON, so `change` can carry it.

## 3. What each tool does

| Tool | The author gives | In the history (`transient.rs`) |
|---|---|---|
| **Range** | crest line, width, height of its tops above the sea, young or old | uplift with a ridge-shaped profile across the line. Young: over the last 25 Myr, still rising. Old: over 60 Myr, ended 60 Myr ago. Its rock is that of a belt (rivers cut it faster than old quiet land), its folds run along the line |
| **Plateau** | area, height | uplift with a flat top over 25 Myr, on quiet rock, so it stays whole inside and is cut at its edges. High and dry enough, it closes by itself like Tibet |
| **Basin / lower land** | area, height | the ground sinks. It never goes below its own river: sediment fills it, and where it is dry it may end as an inland sea |
| **Hills** | area, height of the hills above their surroundings | folds without a direction, uneven uplift |

**Height is absolute** (metres above the sea) for everything but hills, because that is what one reads on a map. It means:
- range: the **tops along the crest**, i.e. the highest cell across the line at each place along it, at Normal;
- plateau and basin: the **average** of the middle of the area.

**How the height is met.** Uplift and height aren't proportional (valleys, rebound, crust that spreads). So each edit has an amplitude per 60 km of its length, and after each of the solver's 20 rounds that amplitude is corrected by what is missing. Valleys stay the physics' own: only the average along the line is steered, never a single cell. Limit: 6,000 m, because the crust model holds no more over a whole cell.

**Overlaps:** the later edit decides; the earlier one isn't measured there any more.

**Over water:** a range or plateau higher than the sea makes land (an island chain); a basin never makes sea. For that there is the coast brush.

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

1. crust, plates, sea level: as today, without looking at the edits. So the sea level never moves because of a mountain;
2. landmass moves;
3. rough heights of the edits (the simple way), for the coast, the first climate and Draft;
4. history: uplift of each edit added, amplitudes steered per round; rivers and lakes in the routing;
5. finer presets: the same history, uplift included, on the fine grid; rivers and lakes on their own fine cells;
6. final climate on the finished ground, close-ups from the committed ground and history (nothing special needed).

## 8. Nothing changes far away

Two things could carry a change around the globe: the sea level (§7, solved without the edits), and the climate before erosion (runoff is relative to the planet's average, and one flipped river changes its whole basin). So erosion gets the climate of the world **without** edits, and the one with them only near the edits (fully within 500 km, fading out to 1,500 km). Costs one more climate run (about 2 s). What reaches out by itself is the crust: rebound (100 km) and spreading (200 km).

The final climate is worked out honestly for the whole planet, so rain and temperature may change a little anywhere, and with them towns.

## 9. Quick preview

`by_hand::preview` answers for a list of samples of the shown world: their height with the edits added the simple way. Only samples near the edit that is being drawn are touched, so it takes milliseconds. It is honest about being rough: no tributaries, no gorge.

## 10. Limits

- A cell is 31 km at Normal: a range narrower than 60 km or a lake under two cells is only itself at finer presets.
- Heights above 6,000 m as an average over a cell don't exist in the crust model.
- Imported heights ("exact" layers) win over edits: there the import is the author's word.
- `LandModel::Steady` knows no edits (only used by tests and imports).
- Edits belong to a seed, as coast strokes do.

## Progress

- 2026-12-25: design written.
