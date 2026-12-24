# Climate from physics (s10, 2026-12-24)

Replaces the rule-based "tier A". Code: `rg-climate/src/physics.rs` (model), `sweep.rs` (solver). Pictures: `img/climate-before-after.jpg` (four worlds, old and new).

## What it does

Monthly temperature, rain and wind on 360 x 180 cells. Four parts, three rounds:

1. **Heat.** Sun minus outgoing heat, stored in ground or sea (land answers fast, sea slowly), moved by wind, currents and storms. Clouds shade, evaporation cools, dry ground, snow and ice reflect. Ice sheets (land that never thaws) keep their snow all summer. Solved on 2 degree cells.
2. **Wind.** The three belts of a rotating planet, shifted by the sun and by hot land, plus air drawn to warm lows and out of cold highs. Monsoons come from this.
3. **Currents.** Wind-driven gyres per ocean (Stommel 1948) and cold upwelling along coasts.
4. **Water.** Evaporated from sea and wet ground, carried by wind, blocked by mountain crests, raining out as the air fills (Bretherton et al. 2004).

Crests come from a grid six times finer (`ClimateInput::from_fine`), so ranges narrower than a cell still cast rain shadows. About 1.6 s on four cores; a world needs it twice (once to drive erosion). Same result for any number of threads.

## Fit

About 45 constants (`Tune`), fitted by Gauss-Newton on Earth's own relief against WorldClim 2.1 normals on land, plus about 35 sea and polar points typed in from memory of published climatologies (approximate, a few degrees). **The points matter:** without them the fit got land right with frozen northern seas, and Antarctica at 0 degrees C in January.

The score is on the planet it was fitted on; there is no second planet to test with. The checks for other planets are in `src/tests.rs`: no tilt gives no seasons, slower rotation moves deserts poleward, an all-ocean world is symmetric, an all-land world works.

| On Earth's relief | tier A | now |
|---|---|---|
| Köppen main group right (share of land) | 61% | 67% |
| Köppen class right | 30% | 45% |
| Monthly temperature, typical error | 5.9 °C | 3.7 °C |
| Yearly rain, typical factor off | 2.55 | 1.81 |
| Yearly rain, log correlation | 0.55 | 0.81 |
| Monthly rain, typical error | 79 mm | 60 mm |
| Mean land rain (Earth 805 mm) | 730 | 700 |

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
- **Too cold:** northern Russia and Scandinavia in January (Norwegian Sea about 13 °C too cold), Sahara and Arabia in July (3-6 °C).
- Too much steppe (17% of land, Earth 11) and too little desert (12%, Earth 19).
- Cold upwelling coasts (Peru, Namibia) are 5-7 °C too warm at sea.
- Tundra reaches too far south in Alaska and Siberia.

Next steps if it matters: a second air layer (jet and storm tracks) for the east coasts, stronger western boundary currents for the Norwegian Sea.
