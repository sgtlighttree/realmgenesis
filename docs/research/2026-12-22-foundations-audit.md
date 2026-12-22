# Foundations audit: what limits how our land looks (2026-12-22)

A hostile but fair review of our own terrain pipeline, prompted by Matt's question: "Are we sure we're using the best foundational terrain gen algorithms right now?" It works from the code and from measurements, not from what the design docs claim.

Status: sections 1–4 come from reading the code and logs. Section 5 (ablations against Earth) and the numbers in 6–7 are filled in as they are measured.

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

1. **`relief.rs` barely reaches the land.** The Tibet-like plateau (line 322), foreland basin (324), Andean cordillera and Altiplano (345–346), rift valleys (361), old belts like the Urals (380), tablelands (393) and continental swells are only a starting height. Erosion removes them. The "continental dynamic topography as an uplift rate" hook exists (`uplift.rs:49`) but is switched off (`lib.rs:207`, `dynamic_topo_m: None`).
2. **What survives is `U` and the drainage tree.** `U` is one smooth bump along active boundaries on a constant 0.15 mm/yr everywhere else.
3. **Every quiet continent is the same object:** a dome that rises with distance from the sea, because a steady state with constant uplift is exactly `h = (U/K)·χ`. Real cratons, basins and old ranges have uplift near zero or below, and different ages.
4. **Nothing on land may sink.** `U ≥ 0.15 mm/yr` everywhere, so there are no foreland basins, no interior seas and no place for sediment to collect.
5. **Longer or shorter runs change nothing.** "Maturity 120 Myr leaves the fronts in place" (s03 log) is this same fact seen from the other side.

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
