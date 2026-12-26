# Peaks, glaciers and fjords

2026-12-24. Status: **step 2, fjord lines, is built** (section 6a; `rg-erosion/src/fjords.rs`). The rest is design with a tested core (`rg-erosion/src/glacial.rs`). Covers ROADMAP terrain items 1 (peaks) and 6 (glacial).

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

## 4. Buzzsaw on the planet

In `solve_history`, a river link's travel time is `L / (K·Qᵐ)`. Where the ground stands above the **average ice-age snow line**, divide it by G:

`G(z) = 1 + (glacier_cut − 1) · smoothstep(−200, +800, z − line)`, with z the cell mean from the round before, averaged half and half with the last value so the rounds settle.

That is all. Faster cutting shortens the response, so high cold ground gets lower, and everything above it too. The exact solution, rebound, plateaus and refinement stay as they are.

- **The snow line comes from the climate pre-pass** (`erode_canonical` already runs one). Rebound feeds back by itself: cutting valleys lifts summits, as in Egholm's model [R].
- **Closed provinces must not survive under ice.** Plateaus count as closed because lakes on them evaporate. Ice doesn't, it flows over the rim. So a province's ground above the line leaves the province.
- **Simplification:** G acts through the whole history (tens of Myr), while Earth's ice ages lasted about 2.6 Myr. The exact solution allows only one speed per link. So `glacier_cut` is a fitted number, not a measured erodibility.
- **Fine presets** must use the same G (`refine_aged`, `rg-regional`): store it per canonical node in `AgedLand`, like `softness`. Otherwise Ultra cancels it.

### Tried (throwaway patch, not in the repo)

Normal preset, same climate for judging every version, |latitude| < 60° [M]:

| | Earth | seed 1 | seed 3 | seed 50 |
|---|---|---|---|---|
| Above today's line, before | 0.06% | 0.55% | 0.43% | 1.17% |
| G = 3 | | 0.51% | 0.27% | 0.66% |
| **G = 4, hilltops sped up too** | | **0.41%** | **0.29%** | **0.45%** |
| More than 1 km above it, before | 0.00% | 0.10% | 0.08% | 0.40% |
| **G = 4, hilltops too** | | **0.02%** | **0.05%** | **0.08%** |

- It works, but not completely: still 5-8 times Earth's share, so gate 1 (section 11) needs more than this patch. G = 6 hardly helps more than 3.
- **One place does not react at all** (seed 50, 58° S 95° E: 6.2 km in every run). Something other than river speed holds it up, probably a plateau rule. Find out first.
- **Hilltops need the same G** (`inside_yr / G`), or the cell mean stays high.
- **Price:** mean height falls 16-29 m (3-4%). Land above 4 km in seed 1 falls from 1.9 to 0.8%. Using today's line instead of the average one keeps 1.5% there, but then more land stays above the line (0.92%).
- Rivers elsewhere change course: about 120 m typical height change even on land far below the line. A world with ice ages is a *different* world, not the same one with lower peaks.
- No measurable extra time.

### As built (2026-12-25)

`AgeParams::glacier_cut` (1 = Earth, 0 = off; the default is 1 since Matt's go-ahead), `transient::glacier_speed`: G = 1 + 3 · smoothstep(-200, +800 m above the average ice-age line). The average ice age is 0.54 × the coldest (`fjords.colder_c`). Rivers and hilltops both get it, and `AgedLand::ice_speed` hands it to the finer presets and the regional bakes. Example: `glaciers`.

| Normal, below 60° latitude | Earth | 1 | 2 | 3 | 29 | 30 | 50 |
|---|---|---|---|---|---|---|---|
| Above today's line, before, % | **0.02** | 0.32 | 0.30 | 0.45 | 0.51 | 0.79 | 0.54 |
| after | | 0.02 | 0.02 | 0.03 | 0.10 | 0.02 | 0.01 |
| Mean land height, before, m | | 676 | 653 | 667 | 702 | 773 | 717 |
| after | | 656 | 632 | 638 | 688 | 704 | 699 |

- Land more than 1 km above the line is gone (0.00%). Ultra, seed 50: 0.59 -> 0.05%.
- **The place that did not react** (58° S 95° E) was a leftover of a closed province. When the ice opened most of a plateau, small rests counted as "no river has reached this yet" and kept their full height. Now all ground of a province above the line is open, closed or not. These rests were also the smooth lumps in the old pictures.
- Half strength (0.5) lies between: seed 1 keeps 1.7% above 4 km, seed 50 has 0.16% above the line.
- An icy range inside a dry plateau drains onto the plateau, so no cut from the sea starts at it (found in review).
- Saved worlds without the setting load with 0, whatever the default is: they were made without glaciers.
- Tried: stronger (6) or without an upper end (G grows with height squared): no better. Starting at -600 or -400 m: no better, but lowers more land. Opening provinces only 250-600 m above the line: no better.
- **Price:** land above 4 km falls to about a half (seed 1: 2.0 -> 1.2%, seed 50: 0.6 -> 0.2%; Earth 1.7). Earth's is mostly Tibet: high, dry and at a warm latitude.

### Summit heights

One committed number per canonical cell, `summit_m`: how far its highest summit stands above the cell mean.

- Start: `summit = hilltop height − cell mean` from the solution itself (`Walk` already has the height at the end of `inside_yr`), times one factor fitted to the table in section 1.
- Use: labels ("Mount X, 8,412 m"), the find-peaks list, the climate's crests. **Never added to the drawn ground**: single-cell spikes are what that would give.
- A bake then has a target: its highest point per planet cell should match `summit_m` within a third.

## 5. Ice in a bake (150-300 m)

New step in `rg-regional::bake`, after the rounds and before the final agreement with the planet:

1. Snow line per sample from the planet's climate field, at the average ice age.
2. `ice_flux` down the window's own tree. Snow falls on whole cells, but melts only on the glacier's own strip, so a glacier ends at the same place on any grid. Ice entering across the edge comes from the planet-scale flux of section 6, as river water does today.
3. `IceShape`: width 302 m × (flux in km²)^0.3, thickness ¼ of the width. Exponent from 52,000 glaciers (Prasicek et al. 2020, quoted in Hergarten 2021 [R]); the size is Hergarten's example. **Check:** 19 New Zealand fjords have depth/width 0.24 (middle), 0.17-0.28 for half of them [R, NIWA table; M]. So ¼ is right for troughs too. For the Sognefjord's 12,518 km² the formula gives 5.1 km wide and 1,280 m of ice. Real: 4-5 km wide, 1,303 m of water over some 200 m of mud (Nesje 2024 [R]). So size grows correctly over a factor of 100 in area; the biggest fjords come out some 20% too shallow.
4. `widen`: the whole trough gets the flux of its middle line.
5. `cut`, 40 steps of 25,000 years (1 Myr: the Sognefjord's estimated time under ice, with 0.4 mm/yr of erosion, Nesje 2024 [R]). Flux again every 10 steps.
6. `landslides` (exists) on the new trough walls, limit 35-40°.
7. Refill: hollows become lakes where the water balance allows, as now. Hollows below sea level next to the sea become fjords.

**Law** (Hergarten 2021, eq. 25 [R], with n = 1): `E = K·(ice·Aᵢᵐ + melt·(A − Aᵢ)ᵐ)·S`, S the slope of the ice surface. m = 0.45 is our rivers' value; ice theory gives 0.47 there. Deal & Prasicek 2021 get about ⅓ for thick ice, so big glaciers are somewhat too strong here.

**Why it makes the right shapes:** the ground may be dug below the ground downstream, as long as the ice surface still falls. Where a side glacier joins, thickness jumps, and the ground gets a step: hanging valleys and trough lakes (Hergarten 2021, section 6).

**Lakes: targets.** Below ice sheets, hollows in valleys are typically 230-300 m deep, with 7-8% over 500 m; about 3.3 times longer than wide; the deepest point lies upstream of the middle (Patton et al. 2016 [R]). They cover only hollows over 40 m deep and 5 km long.

**What the module proves** (9 tests):

| Test | Result |
|---|---|
| Full ice against the analytic profile `H = U/(ice·K)·χ` | 1 part in a million |
| Valley with a glacier, against Hergarten's figure 8: slope 1 without ice, ½ under ice (ice = 2), never above the river profile | holds: 2% without ice; 0.38-0.53 at the top |
| Uplift doubled: rivers alone double in height, with glaciers less than 1.75 times | holds |
| Ice cuts below the sea and never deeper than it floats; rivers never do | holds |
| 60 long steps = 6,000 short ones | 1 part in a million |
| A glacier's end on 200 m and on 10 km cells | within one coarse cell |

**Left out:** quarrying as its own process, ice flowing over passes, ice frozen to the ground (polar ice hardly cuts), sediment. The full ice-flow method of Cordonnier et al. 2023 [R] does all but the last, and takes 9.8 minutes on a GPU for 1024². Ours should take seconds.

### As built (2026-12-25)

`rg-regional/src/ice.rs`, used by `bake` when `PlanetInput::ice` is set (worlds with glacier wear; the line is `regional::ice_line`). Differences from the plan above:

- **Only the difference counts.** The million years run twice from the finished ground, with ice and without, and the ground is lowered by the difference. Without any ice the bake is bit for bit the old one.
- The solve's rivers already include the planet's glacier wear (`ice_speed`). Here both K and uplift are divided by it. (Slowing only the rivers let the land grow by 800 m during the run.)
- **Ice thins towards the sides of its trough** like a parabola (`widen` now returns thickness too). Before, a side cell had half the ice, so its ground stayed 200 m higher and troughs were just sharper Vs.
- Where a river leaves the window its glacier leaves too, or the edge acts as a dam with a lake behind it.
- What valleys lose comes back as rebound over about a planet cell, so the window keeps the planet's mean height.
- **Gravel** fills hollows flat from the bottom: 15,000 years x 15% of what rises upstream. The Alps rise about 1 mm/yr; their rivers carry 0.03-0.36 today and 0.62 on average since the ice left (Hinderer 2001 [abstract]). With 0.6-1.0 every lake and fjord fills up, so today's figure is used. Hollows under 8 cells or 10 m deep are full.
- Fjords only where the sea may change the coast (`fjords::allowed`). Lakes and fjords fade out before the edge band.

| Seed 50, Ultra, 200 m cells | Mountains 53° S 82° E, 250 km | Coast 63° S 90° E, 300 km |
|---|---|---|
| Valley floors of 500-5000 km² deeper by (median) | 170 m | 174 m |
| Largest lakes: km², deepest, long | 110, 108 m, 63 km; 82, 105 m, 61 km | 2.6, 226 m, 4 km |
| Fjord | none | 700 km², 393 m deep |
| Extra time | about 15 s | about 20 s |

**Targets missed:**

- *Cross-section 2-4 times a river valley's:* measured below 500 m above the river, only 0.9-1.1 (1.4 for the biggest). Our river valleys are 7 km wide at that height, so a trough 1-2 km wide adds little. The troughs themselves follow the size checked on New Zealand's fjords.
- *Lakes 230-300 m deep:* ours reach about 100 m after filling, 230-340 m before.
- Below about 1 km a trough is five cells wide and still reads as a V.

Measured with throwaway scripts; `RG_ICE=0` in the example `regional_bake` gives the picture without ice.

**No cirques to speak of.** They are 0.5-1 km wide, 2-6 cells at 150-300 m. `widen` gives round valley heads. Real bowls would need a stamp at 30-50 m cells: not planned.

## 6. Fjords

Fjords are glacier troughs that the sea filled when the ice left. Rivers can't make them: they don't cut below the sea. Ice did it in less than a million years, a kilometre deep, by gathering in the passes of coastal ranges, and **deepest where the range is highest** (Kessler et al. 2008 [A]). On Earth nearly all lie poleward of 42-43° (Kuijpers & Andresen [A]; World Ocean Assessment III [R]). Norway's roughly 1,190 (with Svalbard; Wikipedia's list) and 42 longer than 18.5 km in British Columbia show how dense they stand.

### On the planet: fjord lines

Fjords are 1-5 km wide, so no planet preset can hold one in its heights. But a coast without them is what looks wrong from space. So, as with rivers, they become lines:

1. Coldest state (6 °C). Ice flux down the committed river tree (`flow_dir`), with each cell's own rain.
2. A **mouth** is a coast cell where more than 100 km² worth of ice reaches the sea.
3. From there upstream along the biggest glacier while the ground can lie below the sea: `valley floor < 0.89 · thickness` (ice floats at 89% of its thickness), with thickness at most 1,500 m. Side glaciers give arms.
4. Valley floor = cell mean minus the hidden depth of the valley (the solution's river bed, `Transient::bed_m`, not the drawn cell average).
5. Relief gate: at least 400 m between the floor and the cells beside it within 30 km. Flat cold coasts (Hudson Bay, western Siberia) get no fjords.
6. Commit per point: position, width, depth, water level. Curves as in `river-lines.md`.

**Drawing.** Water colour, true width but at least about 1.2 px, tapering inland. The coastline layer, exports and labels use them ("Something Fjord"). Settlements may count the shore as harbour.

**In a bake** the line is a target: the trough carved by section 5 must be under water where the line says fjord. If the carved ground stays above the sea, lower the trough along the line to the committed depth.

### Drawn and imported coasts

Strict coasts promise that land is exactly where the map has land. Fjord lines break that by subtraction only, a few km wide. Rule:

| Coast | Default |
|---|---|
| Generated | fjords on |
| Drawn or imported, strict | **off**; a "Cut fjords into this coast" switch |
| Heightmap with its own sea-floor or fjords | off |

Even when on: a line never cuts an island off or joins two seas. It ends at least two cells before another shore. Pinned heights stay as they are, the line is drawn over them.

### Islands off fjord coasts

Low skerries (strandflat) belong to such coasts too. Not planned here: it would add land.

### Tried on three worlds

Steps 1-3 and 5 with the module, on Ultra's 11 km rivers, coldest state [M]. Nothing was drawn. The valley floor was the plain cell mean, because worlds don't store the river bed.

| | seed 1 | seed 3 | seed 50 |
|---|---|---|---|
| Glaciers of over 100 km² that reach the sea | 798 | 1,809 | 1,429 |
| Of these, fjords (steep land, over 8 km long) | 33 | 76 | 73 |
| Length, middle / top tenth, km | 21 / 52 | 32 / 107 | 27 / 164 |
| Width, middle / top tenth, km | 1.7 / 3.0 | 2.3 / 4.8 | 2.1 / 5.5 |
| Depth, middle / top tenth, m | 390 / 680 | 510 / 1,070 | 460 / 1,220 |
| Nine in ten lie poleward of | 44° | 49° | 51° |

- **Sizes look right**: New Zealand's middle fjord is 16 km long, 1.2 km wide and 320 m deep, the Sognefjord 205 km, 4-5 km and 1,300 m.
- **Far too few.** Norway alone lists about 1,190. An 11 km cell mean stands high above its valley floor, so most valleys fail step 3. The river bed (step 4) must fix that. It wasn't tried.
- **Two mistakes to rule out.** The longest in seed 50 is 494 km: cap the length at 250 km. Seeds 1 and 3 have a fjord near the equator, under ranges far above the snow line. The buzzsaw should lower those, but also require that the snow line of the coldest state lies below 1,500 m at the mouth.

## 6a. Fjord lines as built (s11, 2026-12-25)

`rg_erosion::fjords::find` (core), `rg-pipeline/src/fjords.rs` (climate and rivers in, lines out), `Hydrology::fjords` (committed; chunk `hydrology.fjords`, optional, so older files still open). Settings: `ErosionParams::fjords` (on, 6 °C colder, not on drawn coasts); in the app under "River erosion".

Steps 1-3 and 5 of the plan, with these differences:

- **River bed:** the solver's bed at both grids (`bed_m` of `ErosionResult` and `Refined`), handed on, not stored in the file.
- **Walls:** 400 m above the bed within **50 km**, not 30, and hilltops count (as far above the cell's average as the river lies below it). With 30 km, Ultra found a third as many as with 50.
- **Smallest glacier 40 km²** instead of 100: Ultra's cells are only 120 km².
- **No fjord where the ground is above today's snow line:** those valleys are still full of ice.
- The mouth's snow line at the coldest must be below 1,500 m (no fjords near the equator), length at most 250 km, at least 8.
- The final climate is used, not the pre-pass.

| | seed 1 | seed 3 | seed 50 | seed 7 |
|---|---|---|---|---|
| Fjords with arms, Normal / Ultra | 48 / - | 145 / 232 | 132 / - | 116 / - |
| Length, middle / top tenth, km (seed 3, Ultra) | | 32 / 107 | | |
| Width, depth, middle, m (seed 3, Ultra) | | 1,890, 420 | | |

(Seeds 50 and 7 before the last two rules.) How many depends on how much steep coast lies in the cold: seed 1 has little.

**Drawing:** the ribbons of the river lines with a real width in metres and the colour of the sea off their mouth, on every layer that shows water. **Exports:** layer "Fjords" in the SVGs and `<name>_fjords.geojson`, one area per fjord and per arm, with length, width and depth.

**Names:** fjords and arms of 40 km or more (`alive/nature.rs::add_fjords`, `What::Fjord`), after everything else, so no other name depends on them. They're the only names that differ between Normal and Ultra. A click on the name opens a card (length, depth, arms).

**Reviewed** (fresh reader, ten findings, all fixed): old fjords stayed on a new world without rivers; banks crossing themselves in tight bends left holes in the SVG; too narrow on the map near the poles; fjords through lakes; made-up strict coasts counted as drawn.

**Raster export:** a mask of their own, `<name>_fjords.png` (part of each pixel, true width); land mask and heights stay without them.

**Open:** harbours don't use them; regional bakes don't carve them; Ultra and Normal have different ones, as they have different small rivers.

## 7. Trough lakes on the planet

Same lines, inland: where the ice was thicker than the valley floor's fall further down, mark a finger lake (Lake Como, Wakatipu). Only above 60 km² of water, or the map fills up. Second step, after fjords work.

## 8. Ice sheets

`docs/design/climate-physics.md` has ice sheets as brightness only. Give them a shape, for display and for the climate's heights:

- Where land is above **today's** snow line over more than 50,000 km², solve a flat-bed profile inward from the sheet's edge: `s² = bed² + 2·τ/(ρ·g)·x`, with τ = 100 kPa and x the distance to the edge. This is Nye's perfect-plastic profile (ETH lecture notes, eq. 2.7 [R]), good to about 100 m at Greenland's summit. It gives 1.5 km at 100 km, 3.3 km at 500 km.
- Commit `ice_m` (thickness) per cell. **Ground heights do not change.** Drawn surface = ground + ice. Snow colour, no river lines beneath.
- Sheets of the ice age are not drawn, but rivers there may keep a sign of them: many small lakes on old hard rock (Canada, Finland). A lake-density field for bakes, later.
- Feedback (the sheet's surface is higher and so colder): at most one repeat of the climate. Optional.

## 9. Order of operations

```
tectonics → climate pre-pass → snow lines (average, coldest)
  → solve_history with G                      ← buzzsaw, only new step inside a solver
  → refine_aged with the same G
  → river tree committed
  → ice flux on it → fjord lines, trough lakes, summit_m
  → final climate → ice sheets (thickness)
bake:  history rounds → ice (section 5) → landslides → lakes and fjords → agree with planet → edge band
```

- **Calibration.** No height rescaling exists in the ages model (K is fitted), so buzzsaw goes in, then the scores of `score_land` are checked again. If the mean drops by more than 3%, raise K's fit, never the heights.
- **The agreement step of a bake** scales uplift until large-scale heights match the planet. Run after ice it would push troughs back up. So: agree first, then ice, then only the smooth remainder is corrected, with fjords and lakes excluded.
- **The bake's edge band** fades to the planet's surface. A fjord crossing it must be cut into the band too (from the line), or it ends in a wall.

## 10. Parameters

`GlacialParams` in `ErosionParams`. Files without it load as `enabled: false`, so old worlds keep their bytes. New worlds: on, once gate 2 is passed.

| Name | Default | Range | Meaning |
|---|---|---|---|
| `enabled` | false, later true | | |
| `ice_age_c` | 3.25 | 0-8 | how much colder the average ice age was; 0 = no buzzsaw, no troughs |
| `coldest_c` | 6 | 0-12 | how much colder at worst: fjords, sheets |
| `local_c` | 1.6 | 0-4 | fitted shift of section 3 |
| `lapse_c_per_km` | 6.5 | 5-8 | |
| `glacier_cut` | see gate 1 | 1-10 | G of section 4 |
| `ice`, `melt` | 2, 1 | 0-10 | cutting in bakes relative to rivers |
| `ice_myr` | 1 | 0-3 | time under ice in a bake |
| `width_1km2_m`, `thickness` | 302, 0.25 | 150-600, 0.1-0.4 | glacier size |
| `fjords` | auto | off / auto / on | auto = section 6 table |

In the app: one slider "Ice ages" (none, Earth, severe) that sets `ice_age_c` and `coldest_c`, and the fjord switch. The rest stays out of the UI.

## 11. Build order

| Step | Work | Gate |
|---|---|---|
| **1. Buzzsaw** | snow line per node, G in `solve_history`, same G in `refine_aged` and bakes, provinces open under ice | Land above the snow line below 60° at most 0.2%, over 1 km above it 0.02% (six seeds; the patch reached 0.3-0.45% and 0.02-0.08%); `score_land` within its present spread; Normal and Ultra agree; old worlds same bytes. *Matt compares two globes* |
| **2. Fjord lines** | river bed stored, flux on the committed tree, mouths, relief gate, commit, draw | None below 40° latitude; none on flat coasts; half of the steep coasts beyond 55° have them; *Matt looks at one cold coast* |
| **3. Ice in bakes** | section 5 | Glaciated valleys of more than 50 km² have 2-4 times the cross-section of river valleys (Montgomery 2002 [A]); lake depths near section 5's; every river still reaches its mouth. *Matt compares with a Norwegian tile* |
| **4. Fjords in bakes** | lines as targets, edge band | water depth within 30% of the line; no wall at the edge |
| **5. `summit_m`** | statistic, labels | 31 km surplus within 25% of section 1's table, by type of range |
| **6. Ice sheets** | thickness, drawing | Greenland and Antarctica on Earth's relief: highest point within 20% |
| **7. Trough lakes** | lines inland | |

Step 2 needs only the river bed from the solver and shows most. Step 1 changes every new world, so it should come before anything is tuned on the present mountains.

**Cost.** Snow lines and flux on the whole Ultra planet: 0.14 s [M, with the first version of the flux]. Buzzsaw: nothing extra [M]. In a bake: 40 passes of `cut` over 1 M cells, about 1-2 s; `widen` is the unknown, because every ice cell visits the cells within half a width (up to 300 at 250 m): estimated 1-5 s per call, 4 calls. Memory: one f32 per canonical cell each for G and `summit_m`; fjord lines a few 10 kB.

**Tests** beyond the gates: same bytes twice; a planet with `ice_age_c = 0` equals `enabled: false`; an all-warm planet has no fjord; drawn coast keeps its sign at every node when fjords are off; file round trip.

## 12. How things were measured

- Earth heights: 0.1° grid used by `score_land`; summits: AWS terrain tiles (zoom 10), typical = middle value of the higher half of the cells in the region. Regions with broken pixels (Patagonia, Alaska) left out.
- "Above the snow line": our climate, today, section 3's formula with the 1.6 °C shift, heights at 0.1°.
- Balance heights: WGMS FoG 2023-09, glaciers with at least 8 years, line through balance against altitude, at zero.
- Scripts are throwaway and not in the repo.

## 13. Attack on this design

What a hostile reviewer would say, and what changed.

| Objection | Answer |
|---|---|
| "The premise is stale: peaks are fine now." | True. Measured first; the design now targets cold ranges and hidden summits. |
| "Melting whole cells makes glaciers end sooner on coarse grids." | True, and it was in the first version of the module. Now melts only the strip under ice, with an exact solution per link. New test. |
| "The snow-line check is circular: fitted shift, same climate." | Partly. The correlation (0.93) isn't fitted, the shift is. For the comparison with Earth both sides use the same formula and climate, so a wrong shift moves both. |
| "Average heights of 11 km cells against Egholm's *summits*." | True: 1,500 m is about summits. Gate 1 therefore compares cell means with cell means of Earth, not with 1,500 m. |
| "G for the whole history is wrong physics." | Yes. It is a fitted number and the document says so. A true last epoch needs time-dependent speeds, which the exact solution doesn't have. |
| "The buzzsaw is disputed." | Fair. Some volcanoes outgrow it, and polar ice frozen to its bed hardly cuts (both Egholm et al.). G is a slider, and it should fade out where the mean yearly temperature is below about −15 °C (ice frozen to the ground; the number is a guess). |
| "Glacier width from one author's example." | Checked against 19 New Zealand fjords and the Sognefjord, a factor of 100 in area. Not checked in between. |
| "Fjords follow today's rivers, but ice crosses passes." | True, and Kessler's mechanism *is* the crossing of passes. Fjords from inland ice sheets through a coastal range will be missing. Accepted for step 2, since the river tree is all we have; to be judged by eye. |
| "Ultra's thickness formula gives 3 km of ice for continental rivers." | Seen in the first run. Thickness is capped at 1,500 m. The relief gate and the length rule leave 33-76 of 800-1,800 glaciers. |
| "Fjord lines and settlement harbours, exports, drawn coasts will disagree." | Real risk. Lines are committed once and everything reads them; strict coasts have them off. |

**Not solved:** the place that ignores G; whether fjord lines look good (none has been drawn); sea level 120 m lower in ice ages (fjord mouths and shelves); land rising after ice (raised beaches); U-shape under `widen` has only been tested on a straight valley, never looked at.

## 14. Decisions for Matt

1. **May every new world change?** The buzzsaw reroutes rivers everywhere. Suggested: yes, for new worlds only, together with the next change that does so anyway.
2. **How cold were the ice ages by default?** Earth-like (many fjords beyond 55-60°), or milder. Suggested: Earth-like.
3. **Fjords on drawn coasts:** off with a switch (suggested), or on.
4. **Ice sheets:** may they raise the drawn surface by up to 3 km (as Greenland's do), or stay flat white?
5. **What first?** Suggested: fjord lines, because they show most and touch nothing else.

## 15. Sources

**Read (whole or the passages used):** Hergarten 2021 (10.5194/esurf-9-937-2021). Egholm et al. 2009 (10.1038/nature08263). Ohmura, Kasser & Funk 1992. Ohmura & Boettcher 2018. Patton et al. 2016 (10.1016/j.quascirev.2016.07.012). Prasicek et al. 2018 (10.1029/2017JF004559). Cordonnier et al. 2023, *Forming Terrains by Glacial Erosion*. Nesje 2024 (10.17850/njg104-1-4). NIWA Memoir 88, table 1. ETH *Physics of Glaciers* notes, ch. 2. World Ocean Assessment III, 5R.

**Abstract only:** Deal & Prasicek 2021 (10.1029/2020GL089263; its exponent as quoted by Hergarten). Kessler et al. 2008 (10.1038/ngeo201). Mitchell & Montgomery 2006 (Cascades: peaks at most 600 m above the cirques). Montgomery 2002. Porter 1989. Hanson & Hooke 2011. Mark et al. 2005. Kuijpers & Andresen, *Fjords*.
