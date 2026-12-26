# Land with ages in the pipeline

2026-12-23. Status: **built** (steps 1-5; results: end of the s10 log). Kept from the review: imports go through the steady solver first and are then held fixed, instead of step 2's own inversion. Original plan below. Code it builds on: `rg-erosion/src/transient.rs` (`history`, `solve_history`), driven so far only by the example `proto_ages`.

**Goal (Matt):** a highly realistic, detailed, but flexible terrain algorithm, as what the app generates by default. Old saved worlds may break.

**Done means** (measured on seeds never used for tuning):

| Test | Earth | Accept (average of 6 worlds) |
|---|---|---|
| Mean / median land height, m | 656 / 382 | ±15% / ±25% |
| Land above 2 km / 4 km, % | 5.6 / 1.9 | 4-9 / 0.7-3 |
| Plains / high plateaus, % | 16.6 / 1.2 | 12-24 / 0.6-2 |
| Lakes, % of land | 2-3 | 1-4 |
| Relief at 11 km cells (Ultra), young ranges, against Earth's 6-arcminute grid | measure | within 30% |
| Same world at Normal and Ultra, averaged per Normal cell | | rms ≤ 10% of p99 (today's gate) |
| Imports: "exact" keeps the drawn heights | | to the metre |
| Speed on 4 cores: Normal / Ultra erosion stage | 4 s / 25 s today | ≤ 10 s / ≤ 60 s |

## Step 1: Normal

`ErosionParams` gets `land: LandModel { Ages (default), Steady }`. Steady is today's solver; it stays as a fallback for a grid that isn't the plates' own (`res`, `max_res`, node jitter) and as the reference in tests.

`erode_climate_with_progress` keeps its beginning (nodes, strict coast, pins, runoff, lakes) and its end (lakes, rivers, fields). Only the solve in between changes:

1. The caller passes the plate model (`rg_tectonics::generate_with_model`), because `history` needs the borders.
2. `solve_history` runs on the raised land's climate, as `RAISED=1` does. The climate runs again on the result, as today.
3. **No rescaling to 656 m.** K is a fitted constant, so a flat world may be flat. `height_scale` = 1.
4. **Draining the drawn land.** The drawn height is a cell average, which may have hollows along a river. Walk the solver's own river tree from the sources down and lower each receiver's average to just below its donor's. The bed is always lower than the donor's bed, so this never goes under the river bed. No filling, no sediment from nowhere. Rivers then follow the solver's tree.
5. **Lakes.** Closed provinces keep their hollows. The existing lake model runs on the final surface and fills them from the water balance. Shallow ones (under 40 m, `condition::PIT_M`) are filled first, as on imports.
6. `uplift_mm_yr` = today's epoch including rebound.

## Step 2: imports and drawn maps

- **Drawn coasts:** nothing to do; `history` reads the ocean it is given.
- **Exact heightmap** (pin 1, freedom 0): the node is an outlet of the exact solution, held at its drawn height for the whole history (`floors`, as closed provinces are). Water still flows through it. The feathered edge blends by pin weight.
- **Guided heightmap** (freedom > 0): the uplift is found by the solver itself. Start at drawn height / 40 Myr, and each round add the drawn-minus-solved height, smoothed over 100 km, as the rebound already does. Then today's tolerance and freedom share.
- The import's river steering and carved routing copy stay as they are.

## Step 3: finer presets by the same physics

Today `refine.rs` adds noise and 3 Myr of incision without uplift. The exact solution needs no time steps, so it can be evaluated directly on the fine grid:

1. Route the fine grid on `up(canonical river bed) + fine folds`. Lakes, closed provinces and coasts as `refine.rs` handles them now.
2. Walk the fine river tree with the canonical history (total uplift per epoch including rebound and spreading, sampled per node, never stored for the whole fine grid) and fine rock. That gives bed and average per fine cell. Two or three rounds, so the rivers settle.
3. Keep only what is new below a canonical cell, as now, so Normal and Ultra stay the same world.

## Step 4: realism

Too many plains, too little land above 4 km, too few high plateaus. Then pictures at every preset, next to Earth.

## Step 5: controls

Sliders that mean something in the new model: mountains (height), mountain age (young and sharp to old and worn), erosion strength (K), belt width, plateaus (closed provinces, 0 = none), roughness. "Maturity", "uplift blend" and "plateau dryness" go, or map onto these.

## After the first look in the app (s10)

Added to the fine presets: a limit on cliffs (`landslides`), river capture below walls, sharper ranges on plateaus and on ground rivers reached lately, and a smallest size for inland seas. Why, and the numbers: end of `docs/session-logs/2026-12-22-s10-swarm-and-exact-drift.md`. Pictures: `img/ages/ultra-vs-earth-closeups.jpg` (top row Earth), `img/ages/ultra-unseen-worlds-21-23.jpg`.
