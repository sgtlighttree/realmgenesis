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

## 4. Buzzsaw on the planet

In `solve_history`, a river link's travel time is `L / (K·Qᵐ)`. Where the ground stands above the **average ice-age snow line**, divide it by G:

`G(z) = 1 + (glacier_cut − 1) · smoothstep(−200, +800, z − line)`, with z the cell mean from the round before, averaged half and half with the last value so the rounds settle.

That is all. Faster cutting shortens the response, so high cold ground gets lower, and everything above it too. The exact solution, rebound, plateaus and refinement stay as they are.

- **The snow line comes from the climate pre-pass** (`erode_canonical` already runs one). Rebound feeds back by itself: cutting valleys lifts summits, as in Egholm's model [R].
- **Closed provinces must not survive under ice.** Plateaus count as closed because lakes on them evaporate. Ice doesn't, it flows over the rim. So a province's ground above the line leaves the province.
- **Simplification:** G acts through the whole history (tens of Myr), while Earth's ice ages lasted about 2.6 Myr. The exact solution allows only one speed per link. So `glacier_cut` is a fitted number, not a measured erodibility.
- **Fine presets** must use the same G (`refine_aged`, `rg-regional`): store it per canonical node in `AgedLand`, like `softness`. Otherwise Ultra cancels it.

### Summit heights

One committed number per canonical cell, `summit_m`: how far its highest summit stands above the cell mean.

- Start: `summit = hilltop height − cell mean` from the solution itself (`Walk` already has the height at the end of `inside_yr`), times one factor fitted to the table in section 1.
- Use: labels ("Mount X, 8,412 m"), the find-peaks list, the climate's crests. **Never added to the drawn ground**: single-cell spikes are what that would give.
- A bake then has a target: its highest point per planet cell should match `summit_m` within a third.

## 5. Ice in a bake (150-300 m)

New step in `rg-regional::bake`, after the rounds and before the final agreement with the planet:

1. Snow line per sample from the planet's climate field, at the average ice age.
2. `ice_flux` down the window's own tree. Ice entering across the edge comes from the planet-scale flux of section 6, as river water does today.
3. `IceShape`: width 302 m × (flux in km²)^0.3, thickness ¼ of the width. Exponent from 52,000 glaciers (Prasicek et al. 2020, quoted in Hergarten 2021 [R]); the size is Hergarten's example. **Check:** 19 New Zealand fjords have depth/width 0.24 (middle), 0.17-0.28 for half of them [R, NIWA table; M]. So ¼ is right for troughs too. For the Sognefjord's 12,518 km² the formula gives 5.1 km wide and 1,280 m of ice. Real: 4-5 km wide, 1,303 m of water over some 200 m of mud (Nesje 2024 [R]). So size grows correctly over a factor of 100 in area; the biggest fjords come out some 20% too shallow.
4. `widen`: the whole trough gets the flux of its middle line.
5. `cut`, 40 steps of 25,000 years (1 Myr: the Sognefjord's estimated time under ice, with 0.4 mm/yr of erosion, Nesje 2024 [R]). Flux again every 10 steps.
6. `landslides` (exists) on the new trough walls, limit 35-40°.
7. Refill: hollows become lakes where the water balance allows, as now. Hollows below sea level next to the sea become fjords.

**Law** (Hergarten 2021, eq. 25 [R], with n = 1): `E = K·(ice·Aᵢᵐ + melt·(A − Aᵢ)ᵐ)·S`, S the slope of the ice surface. m = 0.45 is our rivers' value; ice theory gives 0.47 there. Deal & Prasicek 2021 get about ⅓ for thick ice, so big glaciers are somewhat too strong here.

**Why it makes the right shapes:** the ground may be dug below the ground downstream, as long as the ice surface still falls. Where a side glacier joins, thickness jumps, and the ground gets a step: hanging valleys and trough lakes (Hergarten 2021, section 6).

**Lakes: targets.** Below ice sheets, hollows in valleys are typically 230-300 m deep, with 7-8% over 500 m; about 3.3 times longer than wide; the deepest point lies upstream of the middle (Patton et al. 2016 [R]). They cover only hollows over 40 m deep and 5 km long.

**What the module proves** (8 tests):

| Test | Result |
|---|---|
| Full ice against the analytic profile `H = U/(ice·K)·χ` | 1 part in a million |
| Valley with a glacier, against Hergarten's figure 8: slope 1 without ice, ½ under ice (ice = 2), never above the river profile | holds: 2% without ice; 0.38-0.53 at the top |
| Uplift doubled: rivers alone double in height, with glaciers less than 1.75 times | holds |
| Ice cuts below the sea and never deeper than it floats; rivers never do | holds |
| 60 long steps = 6,000 short ones | 1 part in a million |

**Left out:** quarrying as its own process, ice flowing over passes, ice frozen to the ground (polar ice hardly cuts), sediment. The full ice-flow method of Cordonnier et al. 2023 [R] does all but the last, and takes 9.8 minutes on a GPU for 1024². Ours should take seconds.

**No cirques to speak of.** They are 0.5-1 km wide, 2-6 cells at 150-300 m. `widen` gives round valley heads. Real bowls would need a stamp at 30-50 m cells: not planned.

## 6. Fjords

Fjords are glacier troughs that the sea filled when the ice left. Rivers can't make them: they don't cut below the sea. Ice did it in less than a million years, a kilometre deep, by gathering in the passes of coastal ranges, and **deepest where the range is highest** (Kessler et al. 2008 [A]). On Earth nearly all lie poleward of 42-43° (Kuijpers & Andresen [A]; World Ocean Assessment III [R]). Norway's 1,190 (with Svalbard) and 42 longer than 18.5 km in British Columbia show how dense they stand.

### On the planet: fjord lines

Fjords are 1-5 km wide, so no planet preset can hold one in its heights. But a coast without them is what looks wrong from space. So, as with rivers, they become lines:

1. Coldest state (6 °C). Ice flux down the committed river tree (`flow_dir`), with each cell's own rain.
2. A **mouth** is a coast cell where more than 100 km² worth of ice reaches the sea.
3. From there upstream along the biggest glacier while the ground can lie below the sea: `valley floor < 0.89 · thickness` (ice floats at 89% of its thickness). Side glaciers give arms.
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
