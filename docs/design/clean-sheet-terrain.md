# Clean-sheet terrain generator

Status: design study, 2026-12-22. Part 1 was written without opening this project's design docs, research notes, handoff or terrain source, so that it would not be anchored to them. (The one exception is the root `CLAUDE.md`, which names the crates and the build rules.) Part 2 compares it with what we have and was written afterwards.

Source marks: **[R]** I opened the source and read the passage. **[A]** abstract or search summary only. **[M]** from memory, check before relying on it. **[T]** I measured it with a throwaway probe (section 7). A number without a mark is a design choice or my own arithmetic.

---

# Part 1: the design

## 1. What the requirements force

| Requirement | What follows from it |
|---|---|
| New planet in ~10 s on 4 fast cores | About 40 core-seconds in total. No stage may iterate a global grid hundreds of times |
| Same seed looks the same at every resolution | A finer level has to *add to* the coarser one. Re-running a simulation on a finer grid gives a different river network, so it is ruled out |
| 150–300 m on demand | The detail must be a local function of the coarse result, with a bounded halo |
| Imported coastline or heightmap, kept exactly or loosely | The present day is the *input*. A forward simulation whose end state is unknown cannot meet this |
| Rivers agree with terrain | Rivers must be the skeleton the elevation is built on, not something traced afterwards |
| Checkable against Earth | Every stage must accept Earth's data in place of the previous stage's output |
| AI agents build, one person judges looks | Stages exchange plain fields that can each be drawn as a map |

The second and fourth rows matter most. They reject the obvious design (simulate forward, then upscale) and most of the literature with it.

## 2. What the literature offers

**Time-stepped tectonics.** Cortial et al. 2019 move rigid plates over the sphere in 2 My steps and create ocean crust, subduction uplift, collisions and rifts by rule [R]. On an i7-6700K a step takes 0.28 s at 100,000 points (78 km) and 1.9 s at 500,000 (35 km). Regenerating ocean crust costs another 1.2 s and 13.1 s each time it runs [R]. They report realistic planets after a few hundred iterations, roughly 250 My [R]. The authors list three limits that hit our requirements directly: the user has "only indirect control over the final shape of the continents", passive margins are not modelled, and there are no hot spots [R]. Their remeshing is the expensive part, and section 5.1 avoids it.

**Plate layout.** Earth has seven large plates of similar size plus small ones whose areas follow a fractal distribution. Mallard et al. 2016 explain the large ones by the spacing between slabs and the small ones by trench bending [A].

**Landscape evolution.** The stream-power law, dz/dt = U − K·Aᵐ·Sⁿ, is the common core (U uplift, K erodibility, A drainage area, S slope). Cordonnier et al. 2016 run it for graphics with n = 1, m = 0.5 and need about 200 steps to converge: 252 s for 160,000 samples on a 3 GHz i7, in code they call not fully optimised [R]. Schott et al. 2023 make it interactive by authoring uplift rather than height and approximating drainage area [A].

**Analytical landscape evolution.** With n = 1 the law has an exact solution along a river. Steer 2021 applies it to every node of a 2D drainage tree in one upstream pass, then re-routes and repeats until the tree stops changing [R]. It has no time step and no numerical diffusion, and it accepts variable uplift, erodibility and runoff. The number of repeats grows with the square root of the number of points: 127 for a 40,401-point grid, with fast improvement up to about 40 [R]. That scaling is what a coarse-to-fine scheme removes, and Tzathas et al. 2024 report exactly such a multigrid acceleration [A].

**GPU flow routing.** FastFlow (Jain et al. 2024) routes flow in O(log n) passes and depressions in O(log² n), 34–52 times faster than earlier work at 1024², measured on an RTX A6000 with a 20-core Xeon for the CPU side [R].

**Learned terrain.** Terrain Diffusion (Goslin 2025) is the strongest entry. It is seed-consistent, has random access and works at 90 m on 46 km tiles [R]. A 512² tile takes 0.66 s on an RTX 3090 Ti and 2.2 GB of video memory [R]. Its own limits section says global structure cannot be learned because Earth has only a handful of continents, so the coarse map has to come from a procedural prior [R].

## 3. Four architectures

**A. Forward simulation.** Time-stepped plates drive a time-stepped erosion model over the whole sphere. This is the most physical option and the natural first idea.

**B. Present-anchored analytical.** Plate motion is a small set of rotations whose reference frame is the present day. It yields uplift history and sea-floor age. Land elevation is the exact solution of the stream-power law for that history, solved coarse to fine. Finer levels only insert points between existing ones.

**C. Procedural prior plus a learned generator.** A cheap continent map conditions a diffusion model that paints 90 m terrain.

**D. Drainage-first procedural.** Rules grow river trees inward from the coast, and height is assigned from distance and stream order (Kelley 1988, Derzapf 2011, Génevaux 2013 [M]). Tectonics is decoration.

| Requirement (weight) | A forward | B analytical | C learned | D drainage rules |
|---|---|---|---|---|
| 10 s draft on M1 (3) | 1 | 4 | 1 | 5 |
| Detail on demand, same at every resolution (3) | 1 | 5 | 4 | 5 |
| User coastline and exact heightmap (3) | 1 | 5 | 3 | 4 |
| Looks natural at 20 km altitude (3) | 4 | 4 | 5 | 2 |
| Looks natural from orbit (2) | 4 | 4 | 2 | 2 |
| Rivers and lakes agree with terrain (2) | 5 | 5 | 2 | 5 |
| Physically grounded, checkable (2) | 5 | 4 | 1 | 1 |
| Ocean floor (1) | 4 | 5 | 2 | 1 |
| Deterministic across machines (1) | 3 | 4 | 2 | 5 |
| Separately testable stages (2) | 3 | 5 | 2 | 4 |
| **Total of 110** | **62** | **99** | **57** | **78** |

The scores are my judgement. The ones that decide it have reasons:

- **A on speed.** Cordonnier's timing scales to far more than 10 s for millions of land cells even with a 20× faster implementation, before any tectonics.
- **A on control.** Hitting a drawn coastline means solving an inverse problem over a chaotic simulation.
- **C on speed.** An M1 GPU has roughly one fifteenth of the arithmetic rate of a 3090 Ti (2.6 against about 40 TFLOPS [M]), so a 46 km tile takes on the order of 10 s. Earth's land is about 70,000 such tiles.
- **C on rivers.** Nothing in the model guarantees that water runs downhill to the sea.
- **D on looks.** Every landscape has the same age and rock, so there are no plateaus, old worn ranges or escarpments.

**Pick: B.** It borrows A's plate history (cheap once remeshing is gone) and D's nested river tree. C stays out of the core. A learned model could later be used offline, as a critic that scores tiles against real ones, which needs no shipping weights and no determinism.

## 4. The three ideas that carry the design

1. **Present-day frame.** Each plate stores its crust in a raster whose coordinates equal world coordinates *today*. Motion only rotates lookups. Undeformed crust therefore ends exactly where the user drew it, and nothing is resampled along the way.
2. **Elevation is an integral up the river tree.** For n = 1, a point's height is the uplift collected by a wave travelling up from the coast, so uplift *history* gives today's height without time stepping. Young ranges come out sharp, old ones low, and recently raised blocks stay flat on top with cut edges.
3. **Nested points with pins.** Level k+1 keeps every point of level k at its exact height and inserts new ones. Imported heights, drawn coasts and the draft planet are all just pinned points. "Exact" and "loose" import differ only in the level at which pinning stops.

## 5. Stages

### 5.0 Grid

HEALPix in nested order: 12 square faces, each a quadtree, 12·4ᵏ equal-area cells [R for equal area]. Faces map directly onto a 12-layer GPU texture array.

| Level | Cells | Spacing | Used for |
|---|---|---|---|
| 6 | 49,152 | 102 km | climate |
| 7 | 196,608 | 51 km | plate history |
| 9 | 3.1 M | 12.7 km | first full picture |
| 10 | 12.6 M | 6.4 km | **draft planet** (about 1 pixel from orbit) |
| 12 | 201 M | 1.6 km | **final planet** |
| 15 | n/a | 200 m | on-demand regions |

**Jittered nodes.** Square grids make rivers run at multiples of 45°, which is visible from 20 km up. Each cell therefore owns one node at a pseudo-random position inside it, keyed by cell id. Flow uses true distances between nodes. A parent's node is one of its four children's nodes (picked by hash), so node sets are nested. This gives the irregular look of a triangle mesh with the storage of an array.

*Verify:* cell areas equal; neighbour relation symmetric, including the 24 cells with 7 neighbours [M]; histogram of flow directions on a cone is flat; parent node is bit-identical to a child node.

### 5.1 Plate history

**Data.** 8 large and 20–40 small plates; 10–25 continental fragments; per plate a list of (start, end, pole, rate); events `Rift`, `Suture`, `SubductionStart`. Per plate a crust raster at level 7: type, birth time, thickness, along-ridge coordinate `s`, last orogeny.

**Algorithm.** 50 steps of 5 My from 250 Ma to today. At each step, for every world cell and every plate whose bounding cap covers it, rotate the cell centre into the plate frame and read its crust.

- **No plate covers it:** a gap opened. Create ocean crust with birth time now, owned by the nearest plate, and record `s`, the position along the ridge.
- **One plate:** nothing to do.
- **Two or more:** convergence. Ocean goes under continent, and older ocean under younger. The loser's cell is removed, and the winner's cell accumulates convergence rate for this 5 My epoch. Continent against continent removes nothing: the overlap is added as thickness over a 200–600 km wide belt, so crust volume is conserved.

**Two authors, one evaluator.** A random planet starts from a supercontinent, breaks it along warped cracks and moves the pieces forward. An imported planet takes today's fragments from the drawing and picks poles that open its passive coasts and close its active ones. Both write the same history object, and everything downstream reads only that.

**Cost.** 196,608 cells × 50 steps × about 3 candidate plates ≈ 30 M rotate-and-read operations. A read costs 24 ns [T], so 0.7 core-seconds, plus a nearest-plate search in gaps.

**User control.** Drag plates, set poles, paint a coast active (adds convergence there) or passive (forces a rift age), choose the breakup age.

**Failure modes.** Slivers between plates (merge regions under 5 cells). Continents overlapping too far (cap at 600 km of shortening, then suture). A painted set of coasts that no rigid motion satisfies: solve poles by least squares, and show the user which stretches were overridden.

**Verify.** Feed Earth's present plates and published rotations, then compare the age grid with the published one (correlation and median error in My). Crust volume conserved to 1%. Plate-area distribution against Bird 2003 [M]. *Look at:* an animation of the 50 frames, and an age map with stripes parallel to the ridges.

### 5.2 Crust and forcing

**Output per level-8 cell.** Crust thickness h, uplift rate U at 16 epochs, erodibility K, and rock structure.

- **Isostasy (Airy):** z = (ρm − ρc)/ρm · (h − h₀). With 3300 and 2800 kg/m³ this is 0.15 m of height per metre of crust, so a 5 km plateau needs 33 km of extra crust.
- **Uplift:** that factor times the thickening rate from convergence, spread across the belt by a profile that peaks 100–250 km behind the front. Add arc magmatism, rift shoulders, hot-spot swells and long-wavelength dynamic topography (hundreds of metres).
- **Subsidence:** flexural foredeep in front of each belt, w(x) = w₀·e^(−x/α)·cos(x/α), with α from plate stiffness. Rifts and passive margins sink with time.
- **Erosional rebound:** removing rock lets the crust float up. Over wide areas the surface falls at only 1 − ρc/ρm = 0.15 of the erosion rate. Using K′ = 0.15·K in the solver includes this, and is why old ranges survive for hundreds of My.
- **Rock structure:** K varies by province (shield, platform cover, fold belt, arc) and, inside fold belts, in bands along the fold direction. The bands are a formula in the distance from the front, so they stay sharp at any resolution and produce ridge-and-valley country.

**Cost.** Under 0.3 core-seconds, mostly distance fields on 786,432 cells.

**Failure modes.** Every range the same width (draw width from convergence angle and age). Visible band edges at province borders (blend K in log space).

**Verify.** Put Earth's crust thickness in and compare isostatic height with ETOPO smoothed to 200 km. *Look at:* U as an animated map; K as a geology map.

### 5.3 Ocean floor

Closed-form in smooth fields, so it can be evaluated at any resolution.

1. **Age with fracture zones.** Interpolate birth time and `s`. Cut `s` into segments of 50–100 km, give each a random ridge offset, and shift age by offset ÷ spreading rate. Depth then steps sharply across fracture zones even though the stored field is 51 km.
2. **Depth from age.** GDH1 (Stein and Stein 1992) is the simple closed form: d = 2600 + 365·√t for t < 20 My, else 5651 − 2473·e^(−0.0278·t) metres [M for the formula; plate 95 km, ridge 2.6 km R]. Holdt et al. 2025 refit an equally simple plate model on five times more depth data and get a 105 km plate, 1,326 °C and a 2.5 km ridge [R]. Use the newer parameters in the same formula family.
3. **Sediment.** Thickness from age and distance to large river mouths, with the isostatic correction (ρm − ρs)/(ρm − ρw).
4. **Abyssal hills.** Noise stretched along the ridge direction, with height and width depending on spreading rate, and smoothed by sediment (Goff and Arbic 2010 [A]).
5. **Seamounts and hot-spot tracks.** A track is the plume position rotated through plate history. Scattered seamounts are a random point process with many small and few large.
6. **Trenches.** The flexural curve of 5.2 on the incoming plate, depth growing with age and rate.
7. **Margins.** Passive: crust thins from about 38 to 7 km across 60–300 km, with a sediment wedge giving shelf, slope and rise. Active: a narrow shelf dropping to the trench. Canyons continue the river tree across the slope.

**Cost.** Draft: 9 M ocean cells × about 0.5 µs = 4.5 core-seconds on the CPU. This is the one stage where the GPU clearly pays, for display. The stored copy stays on the CPU (section 6).

**Verify.** Median depth against age on our planet and on Earth's age grid plus ETOPO. Area share of shelf, slope, abyss and ridge. Roughness spectrum along and across the ridge. *Look at:* fracture zones at right angles to ridges, and no blurred noise.

### 5.4 Coastline and sea level

**Random planet.** The first land mask is isostatic height above a sea level chosen by bisection to give the requested land share. Rivers are solved to the *ice-age* shoreline, about 120 m lower [M], and the sea then floods them. Bays, estuaries and islands appear as drowned valleys, so no noise is needed on the coast.

**Drawn coastline.** The drawn line becomes the river outlets, pinned at 0 m. Land solved upstream of an outlet is above it by construction, so the coast is exact. The crust type follows the drawing, extended seaward by a shelf whose width depends on active or passive.

**Failure modes.** Sub-cell islands vanish at the draft level: keep a list of pinned coastal nodes at their own level and force their cells. Low, flat coastal plains flood patchily: the alluvial slope of 5.7 prevents exact-zero plains.

**Verify.** Import Natural Earth's coastline and measure the mismatch (target: zero cells at the pinning level). Coast fractal dimension against Earth at 5–500 km.

### 5.5 Climate

At level 6 for 12 months, on the isostatic land first and once more after the first solve.

- **Temperature:** seasonal energy balance with diffusion, land and ocean heat capacity, and 6.5 K/km lapse rate.
- **Wind:** prescribed zonal belts that follow the sun, plus flow around thermal highs and lows for monsoons.
- **Moisture:** evaporation, transport by wind, and rain where air rises or converges.
- **Mountain rain:** a linear model along the wind at level 8, so windward sides are wet and lee sides dry. Hergarten and Robl 2022 do this with two moisture stores, vapour and cloud water. It reproduces both mountain rain and the drying of continental interiors, and its cost grows only linearly with cell count [R, abstract].
- **Runoff:** precipitation minus evaporation from a Budyko curve. It replaces area in the erosion law: Q = Σ runoff × cell area.

**Cost.** 49,152 cells × 12 months × about 100 iterations × 10 ns ≈ 0.6 core-seconds per pass. The level-8 rain adds about 0.3.

**Verify.** Run it on *Earth's* topography and compare with observed temperature and rain: correlation, zonal means, share of cells in the right Köppen group. This is the most informative test in the design, because errors cannot hide behind invented geography. *Look at:* deserts near 20–30°, wet west coasts, rain shadows.

### 5.6 Rivers and mountains

**Equation.** For n = 1 a change in height travels upstream at speed K′·Qᵐ. Let τ be the travel time from the coast to a point, the sum of d/(K′·Qᵐ) over the links below it. A point's height today is everything the wave collected on its way up:

    z(x) = ∫₀^τ(x) U( place reached at travel time τ′ , at the moment τ(x) − τ′ ago ) dτ′

plus the initial surface if the wave started before the history does. This is Steer's solution [R] extended to uplift that varies in space *and* time.

**Evaluating it exactly.** Uplift is constant within each of 16 epochs. Walk the river tree depth first and keep, for the current path only, the running sums C_e = ∫ U_e dτ′ for each epoch e. A node's height is then 16 differences of C_e between two places on its own path, the ones the wave had reached when the epoch began and ended. Those places only move upstream along a path, so a pointer per epoch finds them in a step or two. There is no time step, no interpolation and no stored history. Then cap the slope at the hillslope limit.

**Solver.** From level 6 to level 10:

1. Copy the coarser level's nodes. Lay a path of new nodes along each river link with heights in between; where two paths share a node, keep the lower height. Hang the remaining new nodes just above their parent's node.
2. Pick receivers (steepest descent among up to 8 neighbours).
3. Order nodes depth first from the outlets and accumulate Q downward.
4. Apply the equation upward.
5. Repeat 2–4: about 50 times at level 6, then 30, 20, 10 and 5.

**No pit filling.** After step 4 every node is above its receiver, so in the next step 2 it still has a lower neighbour. Step 1 keeps this true between levels. The probe found zero pits at the start of every level and after every repeat [T]. Where recent uplift downstream would put a node below its receiver, raise it to just above and mark it as ponded: that is where lakes and basin fill belong.

**What the probe showed [T].** On a 6,400 km island with a young range, an old range and a recently raised block:

- The exact solution agrees with a conventional implicit solver to 0.07% of mean height once the conventional one is given links 64 times finer. At grid resolution the *conventional* solver is the one that is off, by 2.9%, because it smears uplift pulses. (Ponded nodes are excluded; they need stage 5.7.)
- The river tree settles quickly from a coarse start: at 12.5 km the mean height change per repeat is 55 m, then 8 m at the third and 1 m at the tenth.
- One update costs 96–153 ns on one 2.1 GHz Xeon core, rising with grid size as the cache fills.
- The young range and the plateau with cut edges look right and look the same at 25 and 6 km. The old range (active 135–180 My ago) had vanished completely, so K′ needs calibrating against surviving old ranges, or old ranges need harder rock.
- Between levels, shared nodes moved by about 30 m on a mean height of 220–340 m. So this solver is *similar* across levels, not identical. Identity comes only from the pinned refinement of 5.9.

**Consequence.** The level where this solver stops is a property of the world, stored in its file. Everything finer comes from 5.9.

**Cost.** With 30% land: level 6 0.7 M, level 7 1.8 M, level 8 4.7 M, level 9 9.4 M, level 10 19 M node-updates, 36 M in all. At 200 ns (the measured 153 plus a margin for sphere neighbours and varying runoff) that is 7 core-seconds, about 2 s on 4 cores if basins are shared out well. Basins are independent in steps 3 and 4, and step 2 is independent per node.

**Memory.** About 40 bytes per land node: 150 MB at level 10.

**User control.** Brushes for uplift, rock hardness and "raise this now" (adds recent uplift). River strokes pin receivers.

**Failure modes.** Walls at divides where two trees meet at different heights (Steer's crest mismatch [R]): more sweeps, then hillslope smoothing. Look-alike ranges: vary K and uplift age. n = 1 cannot make some knickpoint shapes: accept.

**Verify.** Against a conventional implicit solver with finely split links on the same tree: under 0.5% where not ponded. River statistics against HydroSHEDS: concavity near 0.45, Hack exponent 0.5–0.6 [M], channel steepness by tectonic setting. *Look at:* a shaded relief of one young range, one old range and one plateau.

### 5.7 Sediment, plains and lakes

- **Plains.** Where a node sits lower than an alluvial slope above its receiver, raise it to that slope. The added height is deposit. The total deposit may not exceed the eroded volume, and if it does, the basin stays underfilled and becomes a lake or a gulf.
- **Lakes are inputs, not errors.** Depressions come only from named causes: rifts, underfilled foredeeps, ice scour, craters and calderas, ponded nodes. Each has a cause the user can see.
- **Water level.** Fill to the spill point. If evaporation over the lake exceeds inflow first, stop there: a salt lake without an outlet, whose floor becomes a local base level for its rivers.

**Cost.** Two linear passes, under 1 core-second.

**Verify.** Volume balance per continent. Lakes against HydroLAKES: 1.42 million of at least 0.1 km², covering 1.8% of land [R]. Share of land draining inland. *Look at:* wide flat plains below ranges, and lakes only where a cause exists.

### 5.8 Ice and coast finishing

Ice discharge is accumulated down the same tree from cells above the snow line at glacial maximum. Where ice flowed, widen valleys to a U shape scaled with ice discharge, allow scour below the outlet, and record a lake or fjord. The sea-level drop of 5.4 is the last epoch of the outlet height. **Cost:** under 0.5 core-seconds. **Verify:** fjords only on cold wet mountainous coasts; valley width against ice discharge.

### 5.9 Canonical refinement

This produces the final planet and the 200 m regions with the same code.

**Rule from level k to k+1.**

1. Parent nodes keep position, height, discharge and receiver.
2. Each parent river link is replaced by a path through one or two new nodes, chosen by hash inside the two parent cells. Repeated over levels this gives natural meandering.
3. Heights along the path keep both ends fixed and share the drop according to K′·Qᵐ, so they always fall downstream.
4. The other new nodes start as small tributaries. Run 5–8 capture sweeps in which only they may change receiver, and only to a river in the same or a neighbouring parent cell.
5. Apply hillslope limits, rock bands, ice widening and floodplains at this level's scale.

**Why it is consistent.** Every value depends only on parent cells within a fixed radius, so a tile and a whole-planet run give the same bytes. The total halo is a geometric sum, less than twice the halo at the coarsest level.

**Cost.** A 256² tile at 200 m, with halo and all parent levels, is about 140,000 nodes × 8 sweeps × 200 ns ≈ 0.22 core-seconds. A 500 × 500 km region is about 100 tiles: 6–7 s on 4 cores. The final planet at level 12 has 60 M land nodes: 60 M × 1.33 × 8 × 200 ns ≈ 130 core-seconds, about 40 s on 4 cores, plus the ocean.

**Failure modes.** Coarse pinned links leave straight reaches: allow two-node detours. A pinned hilltop beside a deep new valley makes a spike: limit it by the hillslope slope and move the difference into the valley walls. *This stage has the most visual risk, my probe did not cover it, and it should be prototyped first.*

**Verify.** Tile against global: identical bytes. Level k against level k+1 averaged back down: difference below a set bound. Slope and curvature histograms, and power spectrum, against real tiles at 200 m. Earth's topography follows a power law with exponent near 2 over many scales (Gagnon et al. 2006 [R]). *Look at:* the same place at five zoom levels side by side.

### 5.10 Import and sculpting

| User action | Mechanism |
|---|---|
| Heightmap, exact | Resample onto nodes at the level matching its pixels and pin all of them. Route rivers over it with depressions filled virtually. Refinement only adds detail finer than the source |
| Heightmap, loose | Pin only down to a chosen level (for example 100 km). Infer uplift from the smoothed height, then solve the finer levels normally |
| Coastline | Pin the outlets (5.4) |
| Active or passive paint | Constraint on plate poles (5.1) |
| Sculpt height | Pinned nodes under the brush, with falloff |
| Sculpt "geology" | Add uplift, harden rock, place a lake cause, then re-solve |

Because refinement is local, an edit recomputes the touched drainage basins at the draft level and the visible tiles. Exact import and natural rivers can conflict: a hand-drawn map often has rivers that cannot reach the sea. The tool should then list the depressions and let the user breach them, make lakes of them or leave them.

## 6. Determinism

Canonical results are computed on the CPU. WGSL promises correct rounding only for add, subtract and multiply, while division may be off by 2.5 units in the last place [R], so results can differ between GPUs. The GPU is used for display and for previews that are never stored. Randomness is keyed by (seed, stage, cell id). Parallel loops write to their own cell only, and sums run in tree order. Rust's own documentation says the precision of `powi` and similar functions "varies by platform, Rust version" [R], so canonical code uses a pure-Rust maths library.

## 7. Budget

| Stage | Core-seconds (draft, level 10) | Basis |
|---|---|---|
| Plate history | 1–2 | 30 M reads × 24 ns measured [T], plus gap search |
| Crust and forcing | 0.3 | operation count |
| Climate, two passes | 2 | operation count × 10 ns |
| Rivers and mountains | 7 | 36 M updates × 200 ns, measured 96–153 [T] |
| Sediment, lakes, ice | 1.5 | linear passes |
| Ocean floor | 4.5 | 9 M cells × assumed 0.5 µs |
| **Total** | **about 17, so 5–6 s on 4 cores** | assumes 70–85% parallel efficiency |

The probe was a single-file Rust program run on one core of the shared cloud container (Xeon, 2.1 GHz), on a flat 1024² grid rather than a sphere. An M1 performance core should be at least as quick, but nobody has measured this on an M1. The ocean and climate figures are operation counts, not measurements. A planet with 60% land doubles the river cost.

The fallback is to stop the solver at level 9 (12.7 km, 3.5 core-seconds) and get level 10 from the pinned refinement. The choice is stored per world, because the two routes give slightly different planets.

## 8. Order of building

1. Refinement on a synthetic island (5.9), because it carries the visual risk.
2. River solver with transient uplift (5.6). The probe already shows the equation works; calibrate K′ next.
3. Climate on Earth's topography (5.5).
4. Plate history on Earth's rotations (5.1), then the ocean floor (5.3).
5. Join them, then import and brushes (5.10).

Every step has an Earth test and one picture for a person to judge.

## 9. Sources

Read: Cortial et al. 2019 (hal-02136820). Steer 2021 (esurf-9-1239-2021), sections 1–5. Cordonnier et al. 2016, model and performance sections. Jain et al. 2024 (FastFlow), complexity and performance sections. Goslin 2025 (arXiv 2512.08309v3), evaluation, limits and appendix; its code is MIT-licensed. Holdt et al. 2025 (10.1029/2024JB029890), search extract with the parameter table. Messager et al. 2016 (HydroLAKES, ncomms13603) and Gagnon et al. 2006 (npg-13-541-2006), key figures only. HEALPix (astro-ph/0409513), equal-area property only. WGSL specification, accuracy table. Rust standard library, `f64`.

Abstract or summary only: Tzathas et al. 2024 (10.1111/cgf.15033). Schott et al. 2023 (10.1145/3592787). Schott et al. 2024 (10.1145/3658200). Mallard et al. 2016 (10.1038/nature17992). Goff and Arbic 2010. Harris et al. 2014. Hergarten and Robl 2022 (gmd-15-2063-2022).

To be checked: every [M] above.

---

# Part 2: comparison with what we have

Written after Part 1 landed (`e483136`), from `terrain-model.md`, `canonical-refine.md`, `heightmap-import.md`, `ARCHITECTURE.md`, most of `coastline-conditioning.md`, the documentation comments and defaults in `rg-tectonics` and `rg-erosion`, and sections 1–4 of the foundations audit. I read the code's structure and constants, not every line, and ran none of it. Figures marked [audit] are the audit's.

## 10. Corrections to Part 1

- **The 20 km score was too kind.** Section 5.9 belongs to the same family as our drained detail network: jittered points, nested levels, rivers drained by construction. That was built, judged ("snowflakey artifacting", canyon maze, fish scales) and deleted [audit]. Until a prototype passes Matt's eye, architecture B deserves 3 there, not 4. Its total becomes 96, and the ranking stays the same.
- **Plate history conflicts with a settled decision.** `coastline-conditioning.md` records "No history simulation" (s03). Section 12 therefore gets ages onto the land without one.
- **HEALPix is not worth a switch.** Our cube-sphere shares vertices between parent and child, which is the nesting that 5.9 needs, and it inverts in closed form in shaders.
- **Loose import must blur strongly.** Inferring uplift from a target surface fails if rivers change course: r fell from 1.00 to 0.29 in 20 steps [audit]. Part 1 said "smoothed" without saying how much. Our 100 km is the better-informed answer.
- **A wrong comparison.** Holdt et al. used five times more depth data than Richards et al. 2018, and only twice as much as GDH1.

## 11. Side by side

### Where the clean-sheet design is better

| Topic | Ours today | Clean sheet | Why it matters |
|---|---|---|---|
| **Age of the land** | One uplift map for 30 My with K = 1e-5. A headwater cell adjusts in about 0.3 My, so the result is a steady state and forgets its start | Uplift in 16 epochs, slower erosion, exact transient solution | The biggest difference. It allows plateaus with cut edges, worn old ranges and quiet lowlands. Today every quiet continent is the same dome |
| **Sinking land** | Uplift is at least 0.15 mm/yr everywhere on land | Subsidence is an ordinary input | Foreland basins, inland seas, wide plains |
| **Tectonic shapes** | `relief.rs` draws plateaus, rifts and old belts as a *starting height*, which erosion wipes out [audit] | The same shapes enter as uplift through time | The shapes we already have would finally show |
| **Crust** | A 7 km cap on uplift | Crust thickness and isostasy | Plateaus widen instead of being cut off |
| **Rock** | One smooth random field | Provinces, plus bands along folds | Variety at the 5–50 km scale |
| **Height calibration** | One factor for all land, so changing one continent rescales the others | Fixed K; heights follow from uplift and age | Local edits stay local |
| **Solver resolution** | Canonical solve at about 31 km, 20 steps, pit filling where needed | 6.4 km, coarse to fine, no pit filling | Trunk rivers are not one 31 km cell wide |
| **Ocean fabric** | Listed as not done | Fracture zones and abyssal hills as formulas | Removes the blurred look of the sea floor |

### Where ours is as good or better

- **Coasts and plates.** Seaways decide which coasts are active, and plates and their motion are then fitted to that. This is more worked out than my 5.1 for drawn coastlines, it is already built, and the 0.25 active share comes from a checked source.
- **Heightmap import.** Pin weights, inverted uplift, sea-floor greys, a mip pyramid and memory limits were all reviewed and tested on real files. My 5.10 has only the principle.
- **Lakes.** The water balance inside the solver works today. Mine is a paragraph.
- **Sediment, plateaus and depth bands at sea.** Ours has numbers from sources, and they land close to Earth. The audit rightly notes that the age and depth fits are partly circular.
- **Scale guarantee.** `refine.rs` forces zero mean change per canonical cell. That is simpler than my pins, and tested.
- **Determinism.** We store committed results instead of recomputing them. That is safer than my section 6.

### About equal

Isolated stages, seeded randomness by position, the same stream-power law with the same exponent, and runoff-weighted drainage area.

## 12. What can be reused

| Part | Verdict |
|---|---|
| `coast.rs`, `mask.rs`, `fit.rs`, `crust.rs`, `plates.rs` | Keep. Add an age and a duration to each boundary |
| `relief.rs`, land part | Keep the shapes, change their meaning from starting height to total uplift |
| `relief.rs`, ocean part | Keep. Add fracture zones and hills on top |
| `uplift.rs` | Replace by an epoch version |
| `solver.rs` | Keep as the reference and for old worlds. Add the transient solver beside it |
| `lakes.rs`, `condition.rs`, import code | Keep |
| `jitter.rs` | Keep the idea. The offsets must be inherited between levels |
| `refine.rs` | Keep until 5.9 beats it in a side-by-side picture |
| Grid, tiles, world file, climate | Keep. Climate was not reviewed here |

So this is a replacement of the land forcing and the erosion solver, not a rewrite.

## 13. Migration path

Each step sits behind a world parameter whose default reproduces today's bytes. Each leaves a working app and ends with one picture to judge.

1. **Transient solver.** A new `rg-erosion/src/transient.rs` with the equation of 5.6 and an epoch uplift input. Feed it today's uplift as one constant epoch, with K = 1e-5. *Gate:* on the same river tree it matches the implicit solver with split links to 0.5%, and with these inputs the picture looks like today's. Lakes stay fixed outlets, as now, and this pairing is untested.
2. **Ages without a history simulation.** Give every convergent boundary a start age and every old belt a start and an end, from the seed and the coast class. Turn the land shapes in `relief.rs` into uplift totals over those ages. Let background uplift be zero or negative. Lower K until old belts survive. *Look at:* one young range, one old one and one plateau on the same planet. **This is where Matt decides whether the overhaul is worth continuing.**
3. **Basins and plains.** Subsidence in front of ranges, alluvial slopes, and the volume check of 5.7.
4. **Rock.** Provinces and fold bands.
5. **Finer canonical solve.** Coarse to fine up to about 8 km, with inherited jitter. *Gate:* the cell-average agreement test we already use for refine.
6. **Pinned refinement in one window.** This is roadmap item R4 (regional bakes). Compare with `refine.rs` side by side. If it brings the snowflake look back, stop and keep `refine.rs`.
7. **Ocean fabric.** Fracture zones and abyssal hills. Independent of the others, so it can go at any time.
8. **Real plate history (optional).** Only if the assigned ages of step 2 look wrong, and only if Matt reopens the s03 decision.

**The main tuning risk is K.** Ours is 1e-5. Counting rebound (5.2) makes that effectively 1.5e-6. My probe used 6e-7 and still erased a range that stopped rising 135 My ago. Steps 1 and 2 should therefore begin with a sweep of K on one planet, not with one chosen value.

## 14. Recommendation

Do steps 1 and 2 first and judge there. They address the audit's central finding, that the land is a steady state of a very simple uplift map. They reuse almost everything else, and the solver has been checked in a probe. Steps 3–5 are worth doing if step 2 convinces. Step 6 is a gamble with one failure of its kind behind us.

**Not verified:** any of this on a sphere, on an M1, with lakes, or combined with our climate. The stage costs in section 7 other than the river solver and the plate lookups are estimates.
