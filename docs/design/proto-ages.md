# Prototype: land with ages (clean-sheet steps 1 and 2)

> **Update 2026-12-23:** the plateau, tableland and hardness results below are superseded. Newer defaults, numbers and dead ends are in the s10 session log under "2026-12-23". The "plateaus" score used here mostly measures Africa-type highlands, not Tibet.

2026-12-22. This tests one idea from [clean-sheet-terrain.md](clean-sheet-terrain.md) (sections 5.2, 5.6 and 13): give every mountain belt an age, and make erosion slow enough to remember it. Nothing in the pipeline calls this code, so worlds are unchanged.

## 1. Verdict: go, with changes

**The idea works for ranges, old belts and lowlands. It does not yet work for plateaus.**

- Young ranges, worn old belts and flat lowlands now sit next to each other on one planet. Today, old belts are no higher or rougher than quiet land.
- One fitted number (K) gives three planets a mean land height of 655, 658 and 673 m, against Earth's 656 m. Today every planet is rescaled to hit that figure.
- Plateaus cover 0.1–0.3% of land, against 3.2% on Earth. That is **worse than today** (0.4–1.0%) and far worse than the cheap fix of a 1 Myr run (3.3–4.4%). Only recently raised blocks stay flat.
- The 1 Myr run also ties on parallel ranges. Ages beat it on high peaks, on fine texture and on the contrast between young and old belts.

Change these before it goes near the pipeline: closed basins on high ground (section 6), harder rock in continental interiors, and a decision on drawing river beds or average ground.

## 2. Pictures

From top to bottom: today, the 1 Myr run, ages. Same colours, light and scale, with today's sea floor in the last panel.

![Seed 1](img/proto-ages/globe-seed1.png)
![Seed 3](img/proto-ages/globe-seed3.png)

Close-ups are 1800 km wide. Columns: today, 1 Myr, ages. Rows: a young range, an old belt, a raised block. The example picks the places by rule, not by eye.

![Seed 1](img/proto-ages/closeups-seed1.png)

- **Young range** (rising for 9 Myr): a high core with flat land on both sides.
- **Old belt** (stopped 101 Myr ago): a broken range of 1–2 km. Today shows a low swell there.
- **Raised block** (15 Myr ago): flat top, cut edge towards the sea. Today it is carved into valleys.

![Seed 3](img/proto-ages/closeups-seed3.png)

- **Old belt** (stopped 300 Myr ago): almost gone, and no better than today.
- **Raised block** (15 Myr ago): only a low dome is left.

Earth with the same renderer and cell size: central Andes, Urals, Colorado Plateau.

![Earth](img/proto-ages/closeups-earth.png)

**One choice to know about.** My first rule for the raised block ignored its age. On seed 1 it picked a block raised 51 Myr ago, which had been worn to a plain. I then made the rule prefer blocks younger than 30 Myr, as it already did for young ranges. So the picture shows the best case, and the plateau share below shows the general one.

## 3. What was built

`crates/rg-erosion/src/transient.rs`, driven by `crates/rg-pipeline/examples/proto_ages.rs`.

**Solver.** I used the exact solution of section 5.6, not the implicit solver. A height is the uplift met by a wave travelling up the river from the coast, so there are no time steps. It took little time to get right, and it makes the "cell averages" item below almost free. On a small branched river with uplift that varies in space and time, it matches the implicit solver with links split 64 times to 0.42% of mean height (the gate was 0.5%).

**Ages.** Sixteen epochs over 400 Myr. The shapes and noise streams are copied from `relief.rs`, whose functions are private. Ages come from slow noise keyed to seed and position. All these time ranges are my assumptions:

| Shape in `relief.rs` | Rises |
|---|---|
| Collision and Andean belts | from 8–60 Myr ago until today |
| Old belts | for 60 Myr, ending 60–300 Myr ago |
| Tablelands | for 15 Myr, starting 15–80 Myr ago |
| Rifts / broad swells and sags / ocean islands | last 25 / 40 / 20 Myr |
| Everything else | the surface at the start |

Background uplift is zero. Old belts get a total of 3500 m, because the 1300 m in `relief.rs` is their height *after* wear.

**Three additions**, each of which can be switched off:

- **Rebound.** Removing rock lets the crust float up by 85% of the thickness removed, spread over about 100 km. Valleys cut fast while whole ranges sink slowly.
- **Spreading.** Today's cap reduces uplift towards zero at 7 km and discards the rest. Here the rest goes to the surroundings, so volume is kept.
- **Cell averages.** The solver gives river beds. A 31 km cell also contains the land between its rivers, which responds later. The drawn height is an average from river to hilltop, with streams starting at 1 km² (assumed).

**Lakes are off.** Every node drains to the sea. Runoff comes from today's finished climate.

## 4. Sweep of K (seed 1)

| K | Mean m | Median m | >2 km % | >4 km % | Old belts: height / relief m | Plateaus % | Median response Myr |
|---|---|---|---|---|---|---|---|
| 1e-5 (today's) | 166 | 45 | 0.6 | 0.0 | 52 / 41 | 0.0 | 1 |
| 3e-6 | 373 | 126 | 2.9 | 0.2 | 176 / 169 | 0.0 | 4 |
| 2e-6 | 483 | 189 | 4.9 | 0.4 | 284 / 272 | 0.1 | 6 |
| **1.2e-6** | **655** | **301** | **8.5** | **1.0** | **489 / 465** | **0.2** | **10** |
| 6e-7 | 940 | 529 | 15.9 | 2.2 | 902 / 838 | 0.6 | 20 |
| 3e-7 | 1272 | 832 | 24.2 | 4.2 | 1466 / 1289 | 1.3 | 38 |
| 1e-7 | 1728 | 1380 | 37.0 | 7.3 | 2339 / 1666 | 2.9 | 115 |
| *Earth* | *656* | *382* | *5.6* | *1.9* | *311–565 / 381–669* | *3.2* | |

I took the K that gives Earth's mean height on seed 1 and left it alone for the other seeds. The clean sheet feared that no K would keep old ranges. **Rebound solves that**: at 1.2e-6 without it, old belts average 73 m instead of 489 m.

No K gives both Earth's heights and Earth's plateaus.

## 5. Numbers at K = 1.2e-6

| | Earth | Today (seeds 1 / 2 / 3) | 1 Myr run | **Ages** |
|---|---|---|---|---|
| Mean m | 656 | 656, forced | 656, forced | **655 / 658 / 673**, not forced |
| Median m | 382 | 307 / 303 / 335 | 463 / 470 / 490 | **301 / 298 / 342** |
| >2 km % | 5.6 | 7.8 / 8.4 / 7.5 | 4.5 / 4.6 / 3.7 | **8.5 / 9.0 / 8.9** |
| >4 km % | 1.9 | 1.8 / 1.2 / 0.8 | 0.1 / 0.1 / 0.0 | **1.0 / 0.8 / 0.3** |
| Highest cell m | 6118 | 5372 / 5882 / 4976 | 4617 / 4605 / 4192 | **7353 / 5775 / 6786** |
| Plateaus % | 3.2 | 0.4 / 1.0 / 0.9 | 3.3 / 3.8 / 4.4 | **0.2 / 0.3 / 0.1** |
| Parallel ranges | 0.64 | 0.38 / 0.38 / 0.37 | 0.51 / 0.46 / 0.50 | **0.48 / 0.46 / 0.47** |
| Veins | 0.080 | 0.124 / 0.124 / 0.121 | 0.109 / 0.109 / 0.103 | **0.078 / 0.086 / 0.080** |
| Plains % | 16.6 | 16.9 / 14.9 / 9.8 | 8.9 / 9.3 / 5.7 | **28.8 / 24.6 / 24.3** |
| Erosion time, 2 cores | | 4.1 s with its climate pass | the same | **22–24 s** |

Plateaus, parallel ranges, veins and plains use the audit's code, copied from `probe_ablation.rs`. Earth's heights are from `hypsometry.rs`.

**Old against young belts**, mean height / relief across 150 km, in m:

| | Earth | Today (seeds 1 / 2 / 3) | 1 Myr run | **Ages** |
|---|---|---|---|---|
| Young | Tibet and Himalaya 4196/1383, Andes 2147/1852, Alps 1070/1612 | 1551/1219, 1654/1466, 1341/1141 | 1503/1183, 1547/1228, 1330/1123 | **1971/1369, 2085/1293, 1728/1221** |
| Old | Urals 311/381, Appalachians 362/394, Scandinavia 565/669 | 372/333, 478/400, 503/413 | 652/512, 710/532, 792/520 | **489/465, 559/537, 754/693** |
| Quiet | East European plain 152/86 | 392/355, 356/270, 436/368 | 303/205, 278/180, 314/200 | **270/199, 258/180, 222/177** |

Earth's rows are rough boxes I drew around known belts, so treat them as a guide.

**What each part does** (seed 1):

| Left out or changed | Effect |
|---|---|
| No rebound | Mean 264 m; old belts 73 m |
| No spreading | Highest cell 9117 m instead of 7353 |
| River beds instead of cell averages | Mean 518 m; parallel ranges 0.42; veins 0.087 |
| Old belts 1300 m instead of 3500 | Mean 532 m; old belts 276 m, close to quiet land |

So cell averages, not ages, account for the gain in parallel ranges beyond 0.42. Today's land and the 1 Myr run might gain from them too. I did not test that.

**Step 1 check.** With today's uplift as one constant epoch and K = 1e-5, the statistics look like today's (parallel ranges 0.36, veins 0.129), but r with today's heights is only 0.71. The audit's own control without lakes scored 0.75. I did not compare the pictures.

## 6. Why plateaus fail

The audit asks whether plateaus survive through memory or through continued uplift. **Ours rely on memory alone**, and there is not enough of it. Half the land responds within 10 Myr and 95% within 53–67 Myr. A block raised 15 Myr ago can stay flat. One raised 50 Myr ago, or a collision that has been rising for 35 Myr, is cut by valleys.

I tried four ways out on the plateau share:

| Change | Seed 1 | Seed 3 |
|---|---|---|
| Flat-topped collision blocks, same peak height | 0.4% | 0.5% |
| Interior rock 3 times harder, K 1.8e-6 | 0.6% | 0.3% |
| Both | 0.7% | 0.5% |
| Much drier dry land (K 1e-6) | 0.4%, from 0.3% | not run |

So the shape of the uplift is not the cause; the cutting is. My explanation, not tested: Tibet and the Altiplano are largely closed basins whose rivers never reach the sea, so nothing cuts them from below. This solver can't produce that. It keeps every node above its river, so no basin ever closes.

## 7. Other failures

- **Too much dead-flat lowland.** On 21–27% of land the river would sit at or below its outlet, and the code holds it at a fixed gentle slope. These areas look like blank green sheets. Harder interiors help: at K = 1.8e-6 on seed 1, plains fall from 36% to 26%, and the median (367 m) comes close to Earth's while the mean stays at 652 m.
- **Some interior highlands are too high.** The central continent of seed 3 has white peaks. They look like old belts in dry areas, where rivers are weak, but I did not trace them.
- **Old belts cover too much.** Roughly a quarter to a third of land counts as old belt. That comes from the noise in `relief.rs`.
- **Comb-like valleys** along the grid directions remain in close-ups. Ages don't address them.
- **The drawn surface may contain pits**, because it is an average. River beds always drain. Rivers would need to be drawn at bed height.
- **About 5 times slower than today's erosion.** Most of it is the rebound and spreading loop: an early version without either took 1.2 s.

## 8. Recommendation

1. **Keep** the exact solver, ages, rebound and spreading, behind a world parameter.
2. **Next test: closed basins.** Let dry high basins act as river outlets at their own level, as today's solver does with lakes. If plateaus stay under about 1.5% of land, stop and reconsider.
3. **Then rock by province** (clean-sheet step 4), starting with harder interiors.
4. **Try cell averages on today's land.** It is cheap, and it may improve the shipped look by itself.
5. **If only a quick win is wanted,** the 1 Myr run is it. It costs nothing, and brings plateaus back, but loses the high mountains and most plains.

## 9. Not verified

- Matt has not judged the pictures.
- Lakes, heightmap import, drawn coasts, refinement above Normal, and other resolutions.
- Climate was not rerun on the new land.
- The age ranges, the 3500 m, the 100 km and 200 km widths and the 1 km² stream size are assumptions without a checked source.
- Rivers keep today's course through the whole history. How much that matters is unknown.

## 10. Run it

```
cargo run -p rg-pipeline --release --example proto_ages -- <seed> <out_dir> 1.2e-6
```

`PNG=1` writes the pictures. The other switches are listed at the top of the example.
