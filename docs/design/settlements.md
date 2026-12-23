# Settlements: habitability, people, towns, capitals and ports

Crate: `crates/rg-settle`. Picture and statistics: `crates/rg-pipeline/examples/settle_map.rs`.
Status: first version, tuned on seeds 1–3 of the terrain as of 2026-12-23. The app does not call it yet.

![Seed 1: habitability and settlements above, rural density below](img/settlements/seed1.png)

Top: habitability (green), rivers, settlements (red square = capital, cyan = sea port, white = other).
Bottom: rural density. The specks inside the deserts are small lakes.

```
cargo run -p rg-pipeline --release --example settle_map -- 1 seed1.png
cargo run -p rg-pipeline --release --example settle_map -- --compare 1 320 640
```

Environment variables for the example: `RG_RES`, `RG_TECH` (0–4), `RG_PEOPLE`, `RG_DENSITY`, `RG_BOX=lat0,lat1,lon0,lon1`.

## 1. The model

`settle(SettleInput, SettleParams) -> Society`. The input is plain fields (heights, lakes, drainage, climate),
not a `World`; the adapter is `settle_world` in the example, to be copied into the app when it is wired up.

1. **Habitability, 0–1** (`habitat.rs`): warmth (growing degree days) × water (actual over potential
   evaporation) × tropical factor × slope × thin air, then a bonus for rivers, lakes and coast. Large rivers
   irrigate dry cells. The two climate curves are from Ramankutty et al. 2002.
2. **Capacity and rural density** (`tech.rs`, `people.rs`): capacity is habitability × what the technology
   level can feed. Settled history is uneven, so appeal is habitability² × smooth noise, and one unknown is
   solved so that the total matches the requested population.
3. **Sites** (`sites.rs`): river mouths, confluences, lake outlets and shores, riversides, coasts, harbours.
   The harbour score is shelter: 24 rays look for land within 200 km. Every port names the water body it
   touches, and ports with the same `sea` number are connected by water.
4. **Placement** (`place.rs`): capitals, then cities, then towns. Each round picks the best *district*, then
   the best spot in it. Travel time (`travel.rs`: slope, terrain, rivers, sailing) marks down places near an
   existing settlement; two settlements are never closer than 12 h.
5. **Sizes**: rank–size, population = largest × rank^−0.65, at least 500 people. The order follows the
   hinterland each site draws on.

**Fixed grid.** Everything lands on a 256-per-face cube grid (~39 km cells on an Earth-sized planet), whatever
the terrain resolution. Together with a quota per km² of habitable land this keeps V1's fix: the number of
towns follows the planet's area, not the mesh. `settlement_density` 0 gives capitals only, also as in V1.

**Ids.** `SettlementId` is the settlement's cell number on that grid, so names can key on it. It survives a
rerun with the same input, but not a town moving to the next cell (§5). Settlements and their names must
therefore be stored in the world file once committed (ARCHITECTURE §5), not derived again.

**For `rg-realms`:** use `rural_per_km2`, `habitability` and `settlements`. Samples on cube-face edges exist
twice, so sum through `Society::cells`, never over the raw field.

## 2. Technology levels and history

| Level | Seed 1 people | per km² | Settlements hold | Largest |
|---|---|---|---|---|
| EarlyFarming | 25 M | 0.16 | 0.14% (31 capitals only) | 5 k |
| Classical | 308 M | 2.01 | 2.4% | – |
| Medieval (default) | 531 M | 3.47 | 6.0% | 755 k |
| EarlyModern | 786 M | 5.13 | 7.1% | – |
| EarlyIndustrial | 1687 M | 11.02 | 10% | 4.0 M |

(– = not recorded.)

Sources for those levels, read as search extracts or data files rather than whole papers:

- **World population:** HYDE 3.2 (Klein Goldewijk et al. 2017, *ESSD* 9:927, table 6), millions: 19 (5000 BCE),
  232 (1 CE), 323 (1000), 503 (1500), 592 (1700), 1271 (1850). Our 1300 value, 400 M, is interpolated. Over
  ~130 M km² that is 3.1 per km², the medieval target.
- **Urban share:** HYDE 3.5 via Our World in Data: 0.136% (5000 BCE), 2.42 (year 0), 6.05 (1300), 7.15 (1700),
  10.05 (1850).
- **Best land, 60 per km² medieval:** Capasso & Malanima 2007, table 1, in 1300: Italy 41.5, Belgium 41.7,
  France 29.4, England and Wales 29.8, Europe without Russia 15.8. Campbell 2008: Norfolk c. 1290 at 168 per
  square mile (65 per km²).
- **City sizes:** Reba et al. 2016 (Chandler and Modelski lists): in 1500 Beijing 672 k, Vijayanagar 500 k,
  Cairo 400 k, tenth city 147 k. Slopes we fitted over the top 60: 0.58 (1300), 0.64 (1500), 0.71 (1700),
  0.68 (1800 and 1850). We use 0.65.
- **Travel:** Tobler 1993 for walking on slopes. ORBIS (Stanford) for the ratio of river to road.
- **Sites:** Bosker & Buringh 2017: river and sea access raise a place's odds of becoming a city, and a city
  within 20 km lowers them.
- **Market towns** stood about 10–15 km apart in well-populated Europe (Boerefijn 2010). Our cells are 39 km, so
  this list is the *major* towns; villages and small markets stay in the rural field.

**Not sourced, chosen by us:** the pull of each kind of site, slope and altitude limits, irrigation (1% of a
river per cell, up to 35% of the cell), tropical factors, how uneven history is, luck, settlements and capitals
per million km², sailing speed and time to embark, the trebled slope in travel, and the 50 m³/s a river needs
to count for a town.

## 3. Results, medieval level, resolution 320

| | Seed 1 | Seed 2 | Seed 3 |
|---|---|---|---|
| People, millions | 531 | 492 | 409 |
| Per km² of land (target 3.1) | 3.47 | 3.21 | 2.66 |
| Mean habitability | 0.428 | 0.396 | 0.329 |
| Rural density, best 1% / 5% / 10% of land | 24 / 15 / 10 | 25 / 13 / 9 | 26 / 12 / 7 |
| Rural people on the fullest 3% / 10% of land | 22 / 51% | 24 / 52% | 30 / 60% |
| Settlements (capitals) | 2554 (38) | 2527 (38) | 2305 (35) |
| Largest city | 755 k | 702 k | 604 k |
| Nearest neighbour, median (least), km | 122 (49) | 117 (48) | 119 (27) |
| Capitals apart, median (least), km | 1737 (1125) | 1954 (1159) | 2010 (1170) |

Sites, all settlements: river mouth 15–21%, harbour 5–9%, other coast 3–4%, confluence 13–16%, riverside
30–37%, inland 23–26%, lakes 0.0%.

`DEFAULT_FILL` (13.5% of capacity) was set so these three worlds average near the medieval target. A harsher
world gets fewer people on purpose. **Recheck it when the terrain changes.**

## 4. Density setting (seed 1)

`settlement_density` 0 → 38 settlements, 0.5 → 1296, 1 → 2554, 2 → 5070. The largest city's size and the
capitals' spacing do not change.

## 5. Agreement between resolutions

Same seed at 320 and 640. "Agree" = the town has a counterpart within 80 km among the other run's top 2N.

| | Seed 1 | Seed 2 | Seed 3 |
|---|---|---|---|
| Top 20 | 85% | 72% | 85% |
| Top 50 | 92% | 75% | 82% |
| Top 100 | 88% | 71% | 75% |
| Top 300 | 80% | 78% | 76% |
| Capitals | 74% | 76% | 74% |
| Any settlement near, any rank | 86% | 86% | 85% |
| Same id | 50% | 51% | 46% |
| Correlation: habitability / rural density | .991 / .983 | .989 / .984 | .990 / .985 |

"Any rank" flatters: towns are dense enough that chance alone gives roughly 39% (a rough estimate). The ranked
rows are the ones to watch.

The first version scored only 37–61% on the top 50 although the fields already agreed: a greedy pick turns a
tiny difference into a different town, and every later pick shifts. Three changes fixed most of it: choose the
district before the spot, mark down by distance smoothly instead of cutting off, and tie luck to the place. We
expect much of the rest to come from rivers, since only ~64% of upstream river cells overlap at 640 (s04 session
log), but we have not isolated it.

## 6. Known limits

- **Lake towns are untested on real worlds.** They round to 0.0% on all three seeds (at most one town each); a unit
  test covers them.
- **Harbour means "a coast where harbours are likely".** Shelter only sees shapes at grid spacing (12.5 km steps),
  not a real cove.
- Hot desert habitability (0.11–0.14) looks high. Few people end up there (0% rounded).
- The fullest 3% of land probably holds too few people compared with medieval China.
- No soils, no foragers, no trade network, no growth over time. Capitals are candidates by size and spacing;
  borders and politics belong to `rg-realms`.
