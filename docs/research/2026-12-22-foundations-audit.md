# Foundations audit: what limits how our land looks (2026-12-22)

A hostile but fair review of our own terrain pipeline, prompted by Matt's question: "Are we sure we're using the best foundational terrain gen algorithms right now?" It works from the code and from measurements, not from what the design docs claim.

## Short answer

- **The erosion solver is a good, standard choice. What we feed it, and how long we run it, are not.** The land is fully determined by a four-number uplift map, and the run is about ten times longer than the land's memory, so every trace of tectonic structure is erased.
- **Our statistics already match Earth's; our map does not look like Earth.** Height distribution, relief and roughness at 31 km cells are close to the real ones. What is missing is arrangement: plateaus (0.4–0.9% of land, Earth 3.2%), ranges that run parallel (0.38, Earth 0.64), and smooth quiet land between them.
- **Even Earth's own uplift comes out wrong through our erosion** (image A5): Tibet turns into a hollow with a rim. So better uplift alone is not enough. The land also has to *remember*.
- **Finer cells, better routing and sediment each help a little.** None of them touches the main problem.
- **Recommendation:** keep the solver, the grid and the import path. Replace the forcing: a short tectonic history that leaves old and young land side by side, with crust thickness, sinking basins and slower erosion.

Evidence: `examples/probe_ablation.rs`, seeds 1 and 3, res 320. Its `base` reproduces the shipped seed 1 world exactly (height hash `7e2a9be6efc7aa86`). Earth is GMT's `earth_relief_06m_p` (SRTM15+) averaged onto our own cells, without Antarctica and Greenland, scored by the same code.

![Ours and Earth, side by side](2026-12-22-foundations-audit/earth-vs-ours.jpg)

## 1. What each stage really computes

Normal is res 320: 614,402 nodes, about 31 km apart, about 830 km² each. Every finer preset is Normal plus detail.

| Stage | Equation or rule | Main constants | Where |
|---|---|---|---|
| Continents | threshold on `max(strength − distance to a spine / R0)` + warp + fBm | R0 0.42 rad, continental crust = 1.4 × land share | `rg-tectonics/src/crust.rs:118,168` |
| Plates | grown and rotated to fit the coast classes; no history | 12 plates, active share 0.25 | `fit.rs`, `coast.rs` |
| Tectonic relief | sum of bell curves of distance to the nearest boundary, plus noise | ~40 hand-set amplitudes and widths | `relief.rs:295–410` |
| Uplift | `U = 0.15 + 2.5 · exp(−d/400 km) · crust · closing speed` mm/yr | four constants | `rg-erosion/src/uplift.rs:175–177` |
| Erosion | `∂h/∂t = U − K·A^0.45·S`, implicit, 20 steps of 1.5 Myr, D8 with random diagonals (Rho8) | K 1e-5, 30 Myr, 7 km elevation cap | `solver.rs:138–160,348` |
| Lakes | closed lakes and dry open lakes held as base level | dryness 60 mm/yr | `solver.rs:163` |
| Calibration | multiply all land by one number so that the mean is 656 m | 656 m, measured from Earth | `solver.rs:931` |
| Refine (High to Ultra) | Normal, smoothly upsampled, + sub-cell tectonic noise + 3 Myr of incision, zero mean per Normal cell | 3 Myr, 4 steps, no uplift | `refine.rs:86,175,231` |

### Predicted, calibrated, or checked against itself

| Output | Status |
|---|---|
| Drainage reaches the sea, coast unchanged, mass balance | True by construction. Good engineering, not evidence of realism. |
| Mean land height 656 m | **Calibrated** to Earth. |
| Share above 2 km and 4 km, median height | **Predicted in shape**, given the mean. This is the only honest land check we have, and it depends on uplift constants that were chosen by hand. |
| "Uplift-normalised concavity = 0.45 ± 0.03" | **Circular.** At steady state `S = (U/K)·A^−m` is the equation itself. The test (`tests/geomorphology.rs:19`) shows that the solver converged, not that Earth looks like this. |
| Hack's exponent 0.54 | Weak check. Almost any space-filling tree on a lattice lands in 0.5–0.6. |
| Basin hypsometric integral 0.2–0.6 | Weak check: the accepted range is most of what is possible. |
| Ocean depth bands | **Circular**: the age remap forces Earth's area–age curve (`relief.rs:66`), and the 350 m dynamic topography was tuned on the same bands (`relief.rs:40`). The project already lists this as validation debt. |
| Land runoff 333 mm/yr | Predicted, not tuned. |

Nothing in the test suite looks at the *arrangement* of land relief: where plains, plateaus and ranges are, or how parallel ranges run. That is what a viewer sees first.

## 2. The central finding: the land is a steady state of a four-constant uplift map

**Erosion forgets everything it starts from.** In one 1.5 Myr step at Normal, the implicit factor for a single cell is `F = K·Δt·A^m/L = 1e-5 · 1.5e6 · (8.3e8)^0.45 / 31,300 ≈ 4.9`. A headwater cell keeps 1/(1+F) ≈ 17% of its height above its receiver per step, and rivers respond faster. The time for a change to travel up a 3,000 km river is roughly 2–3 Myr. The run lasts 30 Myr, so about ten times over.

Consequences:

Measured: flattening the starting land to 2% of its relief changes almost nothing (correlation with the shipped world r = 0.975). Starting from *another seed's* land gives r = 0.96 at both seeds. The tectonic surface itself correlates with the result at only 0.38.

1. **`relief.rs` barely reaches the land.** The Tibet-like plateau (line 322), foreland basin (324), Andean cordillera and Altiplano (345–346), rift valleys (361), old belts like the Urals (380), tablelands (393) and continental swells are only a starting height. Erosion removes them. The "continental dynamic topography as an uplift rate" hook exists (`uplift.rs:49`) but is switched off (`lib.rs:207`, `dynamic_topo_m: None`).
2. **What survives is `U` and the drainage tree.** `U` is one smooth bump along active boundaries on a constant 0.15 mm/yr everywhere else.
3. **Every quiet continent gets the same treatment:** a steady state with constant uplift is exactly `h = (U/K)·χ`, so all quiet land is one branching pattern of divides. Real cratons, basins and old ranges have uplift near zero or below, and different ages. (I expected this to show up as "every continent is a dome". It doesn't: height follows distance from the sea about as much as on Earth, rank correlation 0.37 and 0.43 against 0.34.)
4. **Nothing on land may sink.** `U ≥ 0.15 mm/yr` everywhere, so there are no foreland basins, no interior seas and no place for sediment to collect.
5. **Longer runs change nothing** (120 Myr: r = 0.98), and even 3 Myr is nearly the same world (r = 0.90). "Maturity 120 Myr leaves the fronts in place" (s03 log) is this fact seen from the other side.

This is not a bug in the solver. Braun & Willett's method does what it promises. We feed it inputs that contain almost no geology.

## 3. Smaller structural findings

- **At Normal, one cell is one valley.** With no smallest-channel area, every 830 km² cell counts as a river. A headwater cell stands `U·L/(K·A^m)` above its receiver: about 800 m in a fast belt and about 45 m on quiet land, before calibration. So the sharpest relief on the map is always exactly one cell wide and follows the lattice. s04 tested a channel-head area; it fixed resolution coherence and was rejected for its look.
- **Heights are channel heights but are drawn as the mean surface.** The solver's `h` is the river bed at the cell outlet. Earth at 31 km is an average over ridges and valleys.
- **One lithology:** a smooth blob field, σ(ln K) 0.3, 250 km (`solver.rs:150`), not tied to crust, belts or age. Real contrasts are larger, sharper and stretched along strike.
- **The elevation cap flattens instead of building.** `U·(1 − h/7 km)` (`solver.rs:571`) imitates crustal strength without crust thickness, so plateaus can't widen.
- **One global scale factor couples every region.** Anything that changes one continent rescales all the others (s04 found this).
- **Refine cannot repair the plan view.** It is zero mean per Normal cell by design (`refine.rs:231`), so Ultra keeps every Normal trunk river and adds texture. Matt's "dumb upscale" verdict (s02) describes it exactly.
- **The "Exact" import drift (s10) is the same property again.** A steady state belongs to one river network. If one river changes course, uplift sized for a large river acts on a small one, and r falls from 1.00 to 0.29 in 20 steps. So "invert the uplift from a target surface" is fragile unless the uplift is blurred well beyond the river scale.

## 4. Matt's complaints, traced

| Complaint | Session | Root cause | Status |
|---|---|---|---|
| "Don't follow typical erosion and IRL terrain" | s01 | No erosion then | Fixed by stream power |
| Dead-straight parallel rivers | s01 | Routing: plain D8 on smooth slopes | Mostly fixed by Rho8 |
| "Snowflakey artifacting", canyon maze, fish scales | s02 | Detail network construction | Fixed by deleting it |
| "Griddy", "mechanistic", "dumb upscale" | s02 | Refinement keeps the macro's plan view, which was routed in 8 directions with valleys one cell wide | **Open** |
| Different terrain per resolution | s02, s04 | Plate seeds by node index, then stream power's own dependence | Fixed by canonical + refine |
| Stair-stepped straight escarpment | s03 | Input: uplift jumped along Voronoi lines | Fixed (blend 200 km) |
| "Floors", "massive plateaus", noisy flats | s03 | Solver: dry open lakes held as base level | Tuned, not modelled: these are our only plateaus and they are a lake artifact |
| Flat-topped super-tall ranges | s03 | Probably the 7 km uplift cap | Unconfirmed |
| Seafloor "blobs and trenches" | s02 | Input: smoothed distance to ridge plus thresholded noise | Open (R3b) |
| Ruler-straight rivers on imports | s09 | Routing: steepest descent on smooth drawn slopes | Open |

Of the ten, four came from inputs, four from routing, lakes or resolution inside erosion, and two from detail or refinement. After each fix the next complaint moved closer to "it still looks computed".

Measured since, and it corrects one guess above: "griddy" is **not** mainly the lattice. Plain D8, Rho8 and jittered nodes give nearly the same world (r = 0.97–0.98) and the same comb of side spurs (images B1–B3). The mechanical look comes from smooth uplift at steady state, which cuts evenly spaced, similar valleys everywhere.

## 5. Ablations against Earth

Three measures separate our land from Earth's. The usual ones (median, share above 2 km, relief, roughness against distance) don't.

- **Plateaus:** share of land above 1 km with under 400 m of relief across 150 km.
- **Parallel ranges:** how strongly slopes within about 200 km share one direction, in rugged land (0 = none, 1 = all).
- **Veins:** how much of the local relief is one-cell ridges and valleys (median). Lower means smoother land between real features.

| Case | Plateaus % (seed 1 / 3) | Parallel ranges | Veins | r with shipped |
|---|---|---|---|---|
| **Earth, cell means** | **3.2** | **0.64** | **0.080** | |
| Earth, one 11 km sample per cell | 2.7 | 0.59 | 0.093 | |
| **Shipped** | **0.4 / 0.9** | **0.38 / 0.37** | **0.124 / 0.121** | 1 |
| Before erosion | 7.5 / 7.6 | 0.71 / 0.72 | 0.051 / 0.047 | 0.38 |
| Plain D8 instead of Rho8 | 0.4 / 1.0 | 0.39 / 0.37 | 0.121 / 0.119 | 0.98 |
| Jittered nodes ¹ | 0.8 / 1.5 | 0.43 / 0.41 | 0.102 / 0.099 | 0.97 |
| Uniform rock | 0.7 / 1.4 | 0.36 / 0.34 | 0.130 / 0.127 | 0.95 |
| Uplift shaped by the tectonic relief | 1.6 / 2.8 | 0.40 / 0.36 | 0.119 / 0.117 | 0.77 / 0.68 |
| 1 Myr instead of 30 | 3.3 / 4.4 | 0.51 / 0.50 | 0.109 / 0.103 | 0.76 |
| Control for the next two (own solver, no lakes) | 0.0 / 0.3 | 0.37 / 0.36 | 0.133 / 0.132 | 0.75 |
| … + deposition (G = 1) | 0.1 / 0.3 | 0.37 / 0.36 | 0.133 / 0.131 | 0.75 |
| … + deposition + sinking forelands ² | 0.0 / 0.1 | 0.42 / 0.41 | 0.119 / 0.116 | 0.65 |
| Earth's uplift, 100 km blur, our 30 Myr | 0.1 | 0.38 | 0.129 | |
| Earth's uplift, 50 km blur, our 30 Myr | 0.1 | 0.46 | 0.114 | |
| Earth's heights, 50 km blur, our 0.3 Myr ³ | 4.7 | 0.64 | 0.092 | |

At finer cells (seed 1 only):

| Case | Plateaus % | Parallel ranges | Veins |
|---|---|---|---|
| Ultra as shipped (10 km) | 3.6 | 0.42 | 0.057 |
| Earth at 10 km | 7.0 | 0.60 | 0.083 |

¹ Part of this gain is only smoothing: jittered results are interpolated back to the lattice.
² The last sweep still moved 50 m somewhere, so treat it as indicative. The foreland is a crude moat of constant width.
³ An upper bound, not a result: it starts from Earth's own shape.

What this separates:

- **Uplift field:** necessary, not sufficient. Earth's own uplift at a 100 km blur scores no better than ours, although the image is recognisably Asia.
- **Solver settings (memory):** the largest single lever. 1 Myr closes about half of the parallel-ranges gap and all of the plateau gap. It isn't a finished fix: what it keeps is `relief.rs`'s soft bell curves, and it makes other numbers worse (seed 1 / 3: land above 4 km 0.1 / 0.0%, Earth 1.9; plains 8.9 / 5.7%, Earth 16.6; median height 457 / 483 m, Earth 386).
- **Lattice routing:** small at world scale.
- **Cell size:** Earth averaged to our 31 km cells still shows ranges, plateaus and basins, so cell size does not hide them. Ultra narrows the gap somewhat but at 10 km it is *smoother* than Earth.
- **Calibration:** not a cause of the look. One factor can't move a mountain.
- **Refinement:** adds two artifacts of its own (section 6).
- **Sediment:** nothing without places that sink; with them, plains appear in front of ranges (image A3).

![Routing and cell size](2026-12-22-foundations-audit/routing-and-cell-size.jpg)

## 6. Defects found on the way

- **Square stamps on dry plateaus at Ultra.** `refine.rs` raises small canonical lakes flat to their water level, inside whole Normal cells, which leaves 31 km squares in the height field. In-place fix: flood by the fine terrain, or fade the edge.

  ![Square playas at Ultra](2026-12-22-foundations-audit/ultra-playa-squares.jpg)

- **Trenches in the open ocean form closed, straight-sided polygons** (visible at both seeds in the world maps below). This is the most visible flaw on the whole map that isn't on land. I did not trace it further; it belongs to the seafloor task.
- **A strait with ruler-straight sides** near 28° S 104° E at Ultra (seed 1), which is land at Normal. Not explained.

![World maps](2026-12-22-foundations-audit/worlds.jpg)

## 7. Direct answers

**How much of the remaining land unrealism would each fix?** The middle column is measured: the share of the gap to Earth closed, over the three measures and both seeds. The last column is my judgement of the visible difference on a world map, not a measurement.

| Change | Gap closed (measured) | My estimate of the visible gap |
|---|---|---|
| Better routing or an irregular mesh | ranges 15–19%, plateaus 14–26%, veins ~50% (partly smoothing) | ~10% |
| Better uplift and crust, erosion unchanged | with Earth's own uplift: ranges 0–31%, plateaus none, veins 0–23% | ~20% |
| Letting land keep its structure, inputs unchanged | ranges ~50%, plateaus all (overshoots), veins 34–44% | ~20% |
| Both together | upper bound: ranges 100%, plateaus all (overshoots), veins ~73% | ~65% |
| Finer cells | ranges gap about a third smaller at Ultra | ~10% from orbit; most of it close up |
| Sediment, nothing else | 0–3% | ~0% |
| Sediment + sinking basins | ranges ~18%, veins 26–31%, plateaus none | ~15% |

The rows overlap, so they don't add to 100%. The important line is that uplift and memory are worth far more together than apart.

**Ceiling of the current architecture.** Suppose every terrain item on ROADMAP were done: peaks, sediment, isostasy, closed basins, glaciers, regional bakes. If the land is still solved to a steady state for 30 Myr, image A5 is close to the best we can get, because there the uplift is *Earth's own*. Continents would be recognisable, ranges in the right places, forelands filled and close-ups good. Still missing would be a Tibet or an Altiplano, smooth old shields, worn-down old ranges next to young ones, and long parallel ridges. ROADMAP item 3 (isostasy) as written, "rock uplift = thickening rate", keeps the steady state and so stays under this ceiling.

Two limits of this test:

- A5 is a strong indication, not a proven bound. Its uplift is the one that would hold Earth's surface steady, blurred to 50 km. A flat plateau at steady state needs almost no uplift inside, which is why Tibet hollows out. A hand-tuned uplift could do somewhat better.
- It has no lakes and no rainfall pattern. Dry closed basins would hold up some plateau, as they do in our shipped world (0.4–0.9%).

## 8. Ranking: visible improvement per unit of work

Sizes: S = part of a session, M = one or two sessions, L = several.

### Can be fixed in place

| # | Change | Size | Why here |
|---|---|---|---|
| 1 | **Make erosion remember**: lower K about tenfold (or shorten the run) and stop erasing the start. Try it now: the "maturity Myr" slider goes down to 1 | S to try, M to tune | Largest single lever. Changes every world, so it needs a new versioned default |
| 2 | **Give uplift geology**: signed uplift with sinking forelands and interior basins, near-zero shields, old belts, broad plateaus. Most shapes already exist in `relief.rs` and are thrown away | M | Little effect without #1, large with it |
| 3 | **Fix the ocean trench polygons** | S–M | The most visible flaw outside the land |
| 4 | **Fix the square playas in refine** | S | A plain bug at Ultra |
| 5 | **Lithology in bands along strike**, with sharper contrast | S–M | Today's blobs do almost nothing (r = 0.95 without them). The benefit is untested |
| 6 | **Deposition**, after #2 | M | Worth nothing until something sinks |
| 7 | **Irregular mesh or multi-direction flow** | M | Real but small at world scale. Matters more for regional bakes |

### Needs an overhaul

| # | Change | Size | Why |
|---|---|---|---|
| A | **A short tectonic history** (a few hundred Myr of collisions, rifts and quiet) that hands erosion crust thickness, age and uplift through time, so old and young land coexist. Coasts and imports stay the fixed end state | L | The only route past the ceiling. #1 and #2 are its first half and are not wasted |
| B | **Crust thickness + isostasy + flexure** as the source of height | L | Gives plateaus that widen and basins that sink from one cause instead of hand-set curves. Belongs inside A |

**Not worth doing for looks:** replacing Braun & Willett's solver, changing the calibration, raising Normal's resolution, or adding sediment first.

**Order I would take:** #1 and #2 together behind one switch, judged by Matt on two seeds next to the Earth panel; then A with B, with #6 inside it.

**Add to the tests:** the three measures from section 5, with Earth's values as targets. Our current checks pass on a map that doesn't look like Earth.
