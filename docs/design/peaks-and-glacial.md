# Peaks, glaciers and fjords

2026-12-24. Status: **design; the core is built and tested** (`rg-erosion/src/glacial.rs`), nothing calls it yet, so no world changes. Covers ROADMAP terrain items 1 (peaks) and 6 (glacial).

Source marks: **[R]** read at the source. **[A]** abstract only. **[M]** measured here (how: section 12). Anything unmarked is a design choice.

## 1. What is wrong, measured

The old complaint was "peaks top out near 5 km, Earth 8.8". With land that has ages this is no longer the problem:

| | Earth | seed 1 | seed 3 | seed 50 |
|---|---|---|---|---|
| Land above 4 km (31 km cells) | 1.9% | 1.9% | 0.5% | 0.4% |
| Highest 31 km cell | 5.6-5.7 km in the Himalaya and Karakoram | 6.0 | 6.5 | 6.4 |
| Highest point, Ultra (11 km cells) | about 6.5 km | 6.8 | 6.1 | 6.2 |

[M] The average height of the ground around Everest is 5-6 km. Our highest cells already match or exceed that. So there are two real problems, and a third that matters more to the eye:

**1. Summits are hidden inside cells.** A summit stands this far above the average of its cell [M, elevation tiles of about 75-150 m]:

| Region | 31 km cell: typical / top tenth | 10 km cell: typical / top tenth |
|---|---|---|
| Himalaya (Khumbu) | 1,200 / 2,300 m (most: 3,700) | 750 / 1,400 m (2,700) |
| Karakoram | 1,800 / 2,700 | 1,100 / 1,800 |
| Alps | 1,600 / 2,300 | 1,000 / 1,400 |
| New Zealand Alps | 1,300 / 1,600 | 900 / 1,200 |
| Tibet, middle | 650 / 1,000 | 330 / 600 |
| Appalachians | 740 / 1,000 | 420 / 630 |

An 8 km peak is therefore a 5.5-6 km cell plus 2-3 km of relief that no planet preset can hold. A regional bake holds it.

**2. Cold mountains are far too high.** On Earth almost no land stands above today's snow line outside the polar regions: glaciers cut it down. Same climate model and same formula on Earth's relief and on ours, |latitude| < 60° [M]:

| | Earth | seed 1 | seed 3 | seed 50 |
|---|---|---|---|---|
| Land above the snow line | **0.06%** | 0.62% | 0.46% | 1.27% |
| Land more than 1 km above it | 0.00% | 0.09% | 0.08% | 0.46% |
| Worst place | 1.4 km above | 3.5 km above (58° S: 5.6 km high, line at 2.1) | 2.2 km (equator) | 4.0 km above (58° S: 6.1 km high, line at 2.0) |

Seed 50 has a Tibet-high range at the latitude of southern Alaska. On Earth, most summits lie within 1,500 m of the local snow line, in every mountain range and whatever its uplift (Egholm et al. 2009 [R]). This is the "glacial buzzsaw", and it is visible on the globe, not only up close.

**3. High-latitude coasts have no fjords.** Section 6.

## 2. Which feature lives where

A valley glacier is 0.5-5 km wide. That decides everything:

| Feature | Size on Earth | Planet, 31 km (Normal) | Planet, 11 km (Ultra) | Bake, 150-300 m |
|---|---|---|---|---|
| Snow line | hundreds of km | field | field | field |
| Buzzsaw (cold ranges lower) | whole ranges | **height itself** | follows Normal | follows the planet |
| Summit above its cell | 0.3-3.7 km | statistic, for labels | statistic | **real ground** |
| Ice sheets | > 1,000 km | cover + thickness field | same | flat ice surface |
| Fjords | 1-5 km × 10-200 km | - | **lines** drawn as water | **carved** |
| U-shaped valleys, hanging valleys | 0.5-5 km | - | - | **carved** |
| Trough lakes | 1-5 km × 5-50 km | - | lines, as fjords | **carved** |
| Cirques | about 0.5-1 km | - | - | hinted at 150 m |

Rule: **never put a glacial shape on the planet grid.** A fjord drawn with 11 km cells is a bay. The planet stores lines and numbers. The bake makes the shapes.

## 3. Snow line

`glacial::equilibrium_line_m`. Glaciers balance where yearly precipitation P (mm) and summer temperature T (°C) satisfy `P = 957 + 264.1 T` (104 glaciers, error ±650 mm; Ohmura & Boettcher 2018 [R]). The older fit (Ohmura et al. 1992 [R]: `645 + 296 T + 9 T²`, 70 glaciers) is similar. Starting from a climate cell's height, temperature and rain, solve for the height.

**Checked** against measured balance heights of 164 glaciers in 82 one-degree cells (WGMS database, 2023-09) [M]:

| Climate used | Correlation | Middle error before shift | After a 1.6 °C shift |
|---|---|---|---|
| WorldClim (measured) | 0.95 | +500 m | +250 m |
| Ours, on Earth's relief | 0.93 | +240 m | **0 m** (typical error 450 m, one in ten above 1,100 m) |

- Lapse rate for this step: **6.5 °C/km**, not the 4.9 measured between ground stations inside a cell. The formula wants free-air temperature, and 4.9 gives lines 700 m too high.
- The 1.6 °C shift is a fit. It covers snow drifting, shade and the extra rain on mountains.
- Known misses: too high in inner Asia, the southern Andes and New Zealand (+700 to +1,500 m), too low in Arctic Canada and Svalbard (-500 to -900 m).

**Ice ages.** The cold state is a temperature drop, one number for the planet:

| State | Snow line lower by | Drop at 6.5 °C/km | Used for |
|---|---|---|---|
| Average of the last 2.6 Myr | 500 m (Porter 1989 [A]) | 3.25 °C | buzzsaw, cutting valleys |
| Coldest | 900-1,000 m (tropical Andes: Porter 2001 in Bräuning 2009 [R]; middle value 900 m: Hanson & Hooke 2011 [A]) | 6 °C | how far ice reached: fjord ends, sheets |

Dry inner Asia changed much less (about 100 m in places, Mark et al. 2005 [A]); one number overstates it there.

Land above the line (Ultra) [M]: today 0.7 / 3.2 / 3.8% for seeds 1 / 3 / 50, average ice age 2.4 / 5.8 / 7.0%, coldest 5.7 / 9.8 / 11.7%. Earth with the same code: 11.3, 13.0, 16.3% (Antarctica and Greenland dominate).
