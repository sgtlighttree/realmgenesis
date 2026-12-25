# Climate from physics (s10, 2026-12-24)

Replaces the rule-based "tier A". Code: `rg-climate/src/physics.rs` (model), `sweep.rs` (solver). Pictures: `img/climate-before-after.jpg` (four worlds, old and new).

## What it does

Monthly temperature, rain and wind on 360 x 180 cells. Four parts, seven rounds:

1. **Heat.** Sun minus outgoing heat, stored in ground or sea (land answers fast, sea slowly), moved by wind, currents and storms. Clouds shade, evaporation cools, dry ground, snow and ice reflect. Ice sheets (land that never thaws) keep their snow all summer. Brightness goes by how low the sun stands, not by latitude, so a planet on its side has warm poles. Solved on 2 degree cells.
2. **Wind.** The three belts of a rotating planet, shifted by the sun and by hot land, plus air drawn to warm lows and out of cold highs. Monsoons come from this. The heat lows of deserts are shallow and draw in less.
3. **Currents.** Wind-driven gyres per ocean (Stommel 1948) and cold upwelling along coasts. On top a **warm layer** (`conveyor`): fed from below everywhere, emptied where water gets cold enough to sink. Its thickness evens out, and that slope takes warm water to cold seas, but only at latitudes where land bars the way around the globe (the North Atlantic has it, the Southern Ocean doesn't). Under sea ice currents keep most of their heat. What currents bring to cold seas is taken from all the open sea, evenly (`rising` in `heat`): without that the layer heated the planet as a whole, by up to 58 W/m² in a bad case.
4. **Water.** Evaporated from sea and wet ground, carried by wind, blocked by mountain crests, raining out as the air fills (Bretherton et al. 2004).

**The rounds have to settle.** Rain draws in wind and wind brings rain, so taking each new answer whole makes the two swing between two climates for ever (found in s10: a fourth round moved yearly rain by 430 mm rms). Each round now keeps half of the rain before it, starts from the water already in the air, and solves it until it stops moving. One more round changes yearly rain by 6 mm rms and temperature by 0.1 °C.

Crests come from a grid six times finer (`ClimateInput::from_fine`), so ranges narrower than a cell still cast rain shadows. About 2 s on four cores; a world needs it twice (once to drive erosion). Same result for any number of threads. Storms mix as much per degree on a small planet as on a large one.

## Fit

About 45 constants (`Tune`), fitted by Gauss-Newton on Earth's own relief against WorldClim 2.1 normals on land, plus about 35 sea and polar points typed in from memory of published climatologies (approximate, a few degrees). **The points matter:** without them the fit got land right with frozen northern seas, and Antarctica at 0 degrees C in January.

The score is on the planet it was fitted on; there is no second planet to test with. The checks for other planets are in `src/tests.rs`: no tilt gives no seasons, slower rotation moves deserts poleward, an all-ocean world is symmetric, an all-land world works, a planet on its side has warm poles, a small planet's poles do not drown, more rounds and a closer rain solution change little.

| On Earth's relief | tier A | s10 |
|---|---|---|
| Köppen main group right (share of land) | 61% | 68% |
| Köppen class right | 30% | 46% |
| Monthly temperature, typical error | 5.9 °C | 3.7 °C |
| Yearly rain, typical factor off | 2.55 | 1.84 |
| Yearly rain, log correlation | 0.55 | 0.80 |
| Monthly rain, typical error | 79 mm | 59 mm |
| Mean land rain (Earth 805 mm) | 730 | 690 |

Rerun: `cargo run --release -p rg-climate --example earth_score -- <heights.f32> <out stem> 360 [name=value ...]`. WorldClim data may not be redistributed, so neither it nor the scoring script's input is in the repo.

## Inside a cell

Measured on WorldClim (10' cells against their 1 degree means), used by `ClimateSample` and `rg-settle`:

- Temperature falls 4.9 °C per km (was 6.5).
- Rain rises 34% per km where it is dry, fading to nothing at 1,200 mm a year.

## Drawing

- Satellite colours blend by warmth, moisture and drought (`ground_tone`) instead of one flat colour per Köppen class, which made hard edges.
- The +-11 °C noise that stood in for currents is gone; ice edges follow the climate. Only fine noise is left, for ragged floes and snow patches. Snow edges used to stop dead at 30 degrees latitude.
- Lakes freeze like the sea.

## Known errors on Earth

- **Too dry:** southeast China, southeast US, Pampas and southern Brazil (warm east coasts in winter), Indonesia.
- **Too wet:** East Africa and Somalia, Patagonia's lee side, Arabia in July.
- **Too cold:** northern Russia and Scandinavia in January (Norwegian Sea about 6 °C too cold), Sahara and Arabia in July (3-6 °C).
- Too much steppe (17% of land, Earth 11) and too little desert (12%, Earth 19).
- Cold upwelling coasts (Peru, Namibia) are 5-7 °C too warm at sea.
- Tundra reaches too far south in Alaska and Siberia.

Next steps if it matters: a second air layer (jet and storm tracks) for the east coasts.

## Tried and dropped (2026-12-24, s11)

From the `climate-coasts` agent's branch, each scored alone with today's constants:

| | Köppen class | group | temperature | sea points | Norwegian Sea, January |
|---|---|---|---|---|---|
| before | 46% | 68% | 3.7 °C | 4.5 °C | -6.5 °C (Earth +6) |
| **warm layer (kept)** | 46% | 68% | **3.5** | **4.35** | **-0.5** |
| highs over the east of wide oceans | 43-45% | 67% | 3.6 | 4.5 | |
| wind turned along mountains | 44% | 68% | 3.8 | 4.5 | |
| all three, refitted by the agent | 41% | 66% | 3.6 | 4.1 | -0.1 |
| warm layer, 900 tries of refitting | 47% | 67% | 3.5 | 4.1 | -5.4 |

The last one gains a point of one score and freezes the sea it was meant for, so the constants stay. The branch is only in the s10 container; nothing else in it is worth having.
