# Rocks, ores and what the land could feed

State (2026-12-26, task `rocks-ores`): **rocks, their layer and the deposits are built, the app marks deposits (`ui/ores.rs`), and the world file stores them with the people. Trade doesn't use them yet; food is only described.** Code: `crates/rg-pipeline/src/rocks.rs` (rocks, `Layer::Rocks`), `rocks/finds.rs` (deposits). Pictures and counts: `cargo run -p rg-pipeline --release --example rocks -- <seed> <folder> [wide] [lat lon km]`.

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

## What the land could feed (not built)
A second layer and a number for the card of a place. People per km² with the farming of the world's technology (`TechLevel`): what perfect land feeds (`rg_settle`: 60 with medieval farming) × plant growth (`plant_growth_t_ha`, full from 12 t/ha) × length of the season × slope × soil. Soil: river plains and volcanic rock good; sandstone and shields poor; wet tropics leached except on those two (S14, S15). Big rivers water the plains in dry country.
It will be a **map to look at**. Settlements keep their own `habitability`.

## Stored or worked out again?
**Rocks: worked out again** (ARCHITECTURE §5), a pure function of what is stored (Normal's heights, plates, rivers, climate, seed).
**Deposits: stored** when people settle, in `Alive::deposits` (`alive.lists`, version 11), because the trade depends on them. The file has ore, size, place, cell, rock and the *key* of the rule ("bog iron"); the sentence comes from the rule, so that it can get better. The keys and the words of `Ore`, `Size` and `Rock` are for ever (`tests/data/alive-11.json` guards them). `finds::of(&world)` gives the stored ones, and works them out for a world without people or from an older file. The author's changes can follow as with landmarks, by `Deposit::key` (kind and cell).

## Later: trade (not done)
`alive/trade.rs::yields` invents ore with noise (`found(5..8)`). Instead: for each town, sum over deposits within `AROUND_KM` the size (small 0.3, large 0.7, great 1) into `has[Stone, Iron, Copper, Silver]`; Salt becomes the larger of today's pans and the deposits; new goods Tin, Gold, Gems, Coal, Clay at the **end** of `Good` (order is stored). A great deposit should sell farther than its town's population says: today a seller's weight is `share × population`; multiply it by the size for ores. Then deposits must be stored (above), every world's trade changes, and `alive::VERSION` goes up. Also: a named mine town beside great deposits, and food into `habitability`.

## How to go on
Checked: the tests of `rocks`, `layers` and `legend`, clippy, and `world_hash --same` (every fingerprint as before; run for the rocks, before the deposits, which nothing calls). Not checked: the whole test suite of `rg-pipeline`, a build of `rg-app`, and pictures after the last change of numbers (mud, gold, clay, bog iron): look at them first.

1. App: marks on the map by `Ore::colour`, larger for larger `Size`, small ones only from near by; a card with ore, size, rock and `why`; a filter by ore. Call `Rocks::of(&world)` once per world (about a second), then `finds::find(&rocks)` (0.2 s) and `rocks.at(dir)` for the card of a place.
2. Food as above: `Layer::Food`, in `rocks/food.rs`.
3. Store deposits, let the author add, move and remove them, then trade.

## Open questions
- Mud in mountain valleys shows as small patches at close range, because the rocks see only Normal's ground.
- The volcanic strip behind a trench is narrow and rather even.
- Lead, sulfur, jade, obsidian, amber? Easy to add: one rule each.
- Fantasy ores (mithril) as the author's own kind, when deposits can be edited.
- Ice sheets hide the rock; the layer shows what is under them.

## Sources (opened 2026-12-26)
S1 Hartmann & Moosdorf 2012, GLiM, table 1, doi 10.1029/2012GC004370. S2 Goldscheider et al. 2020, doi 10.1007/s10040-020-02139-5. S3 Wikipedia, "Ore genesis" (iron from banded iron formations; gold with mountain building and as placers; lead, zinc and silver in limestone). S4 Wikipedia, "Bog iron". S5 Singer et al. 2005, "Porphyry copper deposit density", USGS page (abstract). S6 Singer et al. 2008, USGS OFR 2008-1155; the count of 691 as quoted by John & Taylor 2016. S7 USGS SIR 2010-5090-J (sediment-hosted copper: failed rifts that became wide basins). S8 USGS PP 1802-S, Tin (abstract). S9 Wikipedia, "Epithermal vein deposit" (Guanajuato, Comstock). S10 McCabe 1991, "Tectonic controls on coal accumulation" (abstract, osti.gov 5091900). S11 Wikipedia, "Evaporite". S12 Giuliani & Groat 2019, Gems & Gemology (GIA). S13 Wikipedia, "Kimberlite". S14 Neall, "Volcanic soils", UNESCO-EOLSS. S15 Sanchez 2000, "Tropical soils, climate and agriculture", table 3. Lava plains: Courtillot & Renne 2003 (typically 1 million km²); rift volcanoes: Biggs et al. 2021 (about 10% of the world's).
