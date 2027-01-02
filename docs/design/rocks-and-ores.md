# Rocks, ores and what the land could feed

State (2026-12-26, task `rocks-ores`): **rocks, deposits, trade from deposits and the food layer are built. The app marks deposits (`ui/ores.rs`); the world file stores them with the people.** Code: `crates/rg-pipeline/src/rocks.rs` (rocks, `Layer::Rocks`), `rocks/finds.rs` (deposits), `rocks/food.rs` (food, `Layer::Food`), `alive/trade.rs::mines`. Pictures and counts: `cargo run -p rg-pipeline --release --example rocks -- <seed> <folder> [wide] [lat lon km]`.

World Orogen showed how useful this is; its code is GPL and was not opened.

## What for
A world builder asks: why is there a town here, who has the iron, what is the war about? The world already knows its plates, old and young mountains, volcanoes, rivers and climate. This turns them into (1) a rock for every place, (2) single deposits with a place, a size and a reason, (3) people per km² that the land could feed.

## Rocks: seven classes

| Class | On Earth's land (GLiM, S1) | Where here |
|---|---|---|
| Young river and coast sediment | 25% loose sediment | a little above the nearest big river, lake or sea, on flat ground |
| Sandstone and shale | 31% | basins and tables: the layers above and below the limestone |
| Limestone | 8% (15% with mixed beds, S2) | bands around domes and basins; ribs along mountain belts |
| Volcanic rock | 7% | behind trenches, islands on ocean crust, rifts, a few old lava plains |
| Folded mountain rock (slate, marble, gneiss) | 13% metamorphic, with the shields | young and old mountain belts |
| Granite | 7% | long bodies in the cores of belts |
| Old hard shield | (see folded) | far inland, where the cover is worn off |

GLiM's shares are of all land; 10% is ice and water.

**Borders like a geologist's map, not blobs.** Layers of rock lie on each other like a stack of blankets, bent into wide domes and basins and cut off by erosion. So there is one smooth number per place, *how deep the land is cut into the stack* (slow noise, the old belts of the erosion model, less in basins), and the classes are steps of it: shield, sandstone, limestone, sandstone and shale. That gives rings around domes and basins. In mountain belts the number is folded along the strike, which gives long parallel ribs. Valleys cut deeper than the hills beside them, so borders follow valleys. Young sediment, volcanic rock and granite lie over or cut through that.

**Measured** (seed 3 at Normal; seeds 1 and 2 were near it before the last changes to the young sediment): run the example for today's shares. Folded rock is above Earth's metamorphic share because old belts are wide here and nothing hides under it; loose sediment is below Earth's 25%, since blown sand and glacier rubble are missing. The numbers behind all this (`LAYERS`, `RIB_KM`, `mud`) are our own, set by eye and by these shares.

**Same everywhere.** Everything is read from Normal's ground (`World::normal`, or the world itself at Normal), on the 39 km society grid, and interpolated: the same rocks at every preset. All maths through `DetMath`.

## Deposits
Iron, copper, tin, gold, silver, coal, salt, gems, building stone, clay. Each kind has one to three **rules**: where (0..1 per cell), how many per million km² *of ground that suits*, how far apart, and a sentence. So a world without trenches has little copper, and it knows why.

| Kind | Where | Source |
|---|---|---|
| Iron | banded iron in shields; bog iron in cool wet lowlands | S3, S4 |
| Copper | behind trenches (porphyry); red sandstone of old rift basins | S5, S6, S7 |
| Tin | granite in mountain belts; river gravel beside it (80% of known tin is in gravel or on the sea floor) | S8 |
| Gold | quartz veins in the roots of mountains; near volcanoes; river gravel below other gold | S3 |
| Silver | veins near volcanoes; with lead in limestone | S3, S9 |
| Coal | sandstone basins in front of mountains | S10 |
| Salt | beds of dried-up seas in basins; salt lakes in dry country without a way to the sea | S11 |
| Gems | rubies and sapphires in marble where continents collided; diamonds in old shields | S12, S13 |
| Building stone | limestone, marble, granite in hills | common; our choice |
| Clay | river plains | common; our choice |

**How many.** USGS lists 691 porphyry copper deposits (S6), about 5 per million km² of land, and in well-explored volcanic belts 4 or more per 100,000 km² in nine areas of ten (S5). A map of a planet can't show that. Numbers here are **our own choice**: a few per million km² of land for each kind, so that a realm of 500,000 km² has some things and lacks others. The first count on seed 3 gave 1,214 deposits (gold was then cut by almost half, clay and bog iron doubled). Sizes: about one in twenty is *great* (known across the world), one in five *large*, the rest *small*.

## What the land could feed
`Layer::Food`: people per km² with the farming of the world's technology (`TechLevel::best_land_per_km2`: 60 on perfect land with medieval farming). A **map to look at**; settlements keep their own `habitability`, which knows no soils. Three parts, as shares of what perfect land feeds:

- **Fields:** 0.8 × soil × what tropical rain leaves × warm enough × wet enough × slope × thin air. Warm and wet are the cultivation index that `habitability` uses (`rg_settle::Climate::crops`); wild plant growth was the first idea, but it is highest in rainforest, where crops do badly. Soil by rock: young 1.25, volcanic 1.2, limestone 1, granite 0.7, others 0.8. Wet tropics are marked down as in `rg_settle`, much less on young and volcanic ground (S14, S15). Large rivers water up to 65% of their own plain.
- **Herds:** up to 3%, where wild plants grow (`plant_growth_t_ha`).
- **Fish:** 6% on shores that aren't frozen.

The order follows the sources; the numbers are our own. On the small test world the land feeds 3.3 billion, against 3.0 by the towns' measure. Missing: loess and black earth, ice-scraped ground, terraces.

## Stored or worked out again?
**Rocks: worked out again** (ARCHITECTURE §5), a pure function of what is stored (Normal's heights, plates, rivers, climate, seed).
**Deposits: stored** when people settle, in `Alive::deposits` (`alive.lists`, version 11), because the trade depends on them. The file has ore, size, place, cell, rock and the *key* of the rule ("bog iron"); the sentence comes from the rule, so that it can get better. The keys and the words of `Ore`, `Size` and `Rock` are for ever (`tests/data/alive-11.json` guards them). `finds::of(&world)` gives the stored ones, and works them out for a world without people or from an older file. The author's changes can follow as with landmarks, by `Deposit::key` (kind and cell).

## Trade
`alive/trade.rs::mines` replaces the ore that was invented with noise. Towns within 75 km of a small, 112 km of a large and 150 km of a great find sell it. The find adds as much to their trade as the work of 5,000, 30,000 or 200,000 people, shared by nearness, so a great one supplies far countries from a small town. New goods at the end of `Good`: tin, gold, gems, coal, pottery (from clay). Salt comes from finds, dry coasts and lakes. Numbers are our own.
Seed 1: of 2,387 towns 18 are known for iron, 66 for gold, 58 for tin, 30 for copper; five of about 50 towns looked at get their iron from one town of 9,567 people. Cards, state cards, the gazetteer and arms ("for its gold") say so by themselves.

## How to go on
Checked: tests of rocks, deposits, food, trade, arms, gazetteer, the file, legend and palette; clippy; pictures of seed 3. Not checked: the whole test suites, `a_finer_world_has_the_same_people` since the trade change, the app with the food layer, food pictures after the last change (no fish on frozen coasts).

1. App: `ui/ores.rs` still works deposits out again; let it call `finds::of(&world)`, and forget them when people settle again.
2. A line on a town's card and in the gazetteer: which find lies near, how large, and why.
3. The author adds, moves and removes deposits (`Deposit::key`), then trade follows.
4. "Mine" landmarks and a named mining town beside great finds. Coal matters more with early industry.

## Open questions
- Mud in mountain valleys shows as small patches at close range, because the rocks see only Normal's ground.
- The volcanic strip behind a trench is narrow and rather even.
- Lead, sulfur, jade, obsidian, amber? Easy to add: one rule each.
- Fantasy ores (mithril) as the author's own kind, when deposits can be edited.
- Ice sheets hide the rock; the layer shows what is under them.

## Sources (opened 2026-12-26)
S1 Hartmann & Moosdorf 2012, GLiM, table 1, doi 10.1029/2012GC004370. S2 Goldscheider et al. 2020, doi 10.1007/s10040-020-02139-5. S3 Wikipedia, "Ore genesis" (iron from banded iron formations; gold with mountain building and as placers; lead, zinc and silver in limestone). S4 Wikipedia, "Bog iron". S5 Singer et al. 2005, "Porphyry copper deposit density", USGS page (abstract). S6 Singer et al. 2008, USGS OFR 2008-1155; the count of 691 as quoted by John & Taylor 2016. S7 USGS SIR 2010-5090-J (sediment-hosted copper: failed rifts that became wide basins). S8 USGS PP 1802-S, Tin (abstract). S9 Wikipedia, "Epithermal vein deposit" (Guanajuato, Comstock). S10 McCabe 1991, "Tectonic controls on coal accumulation" (abstract, osti.gov 5091900). S11 Wikipedia, "Evaporite". S12 Giuliani & Groat 2019, Gems & Gemology (GIA). S13 Wikipedia, "Kimberlite". S14 Neall, "Volcanic soils", UNESCO-EOLSS. S15 Sanchez 2000, "Tropical soils, climate and agriculture", table 3. Lava plains: Courtillot & Renne 2003 (typically 1 million km²); rift volcanoes: Biggs et al. 2021 (about 10% of the world's).
