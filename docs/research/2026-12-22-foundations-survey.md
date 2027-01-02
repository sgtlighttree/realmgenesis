# Foundations survey: are we using the best terrain algorithms? (2026-12-22)

Matt's question: "Are we sure we're using the best foundational terrain gen algorithms right now?"

**How to read the marks.** **[V]** = I read it in the paper, the official docs or the licence file. **[A]** = I only read an abstract, README, search extract or forum/issue post. **[E]** = my own estimate or inference. **[U]** = not checked. Nothing here was run or benchmarked by us. Timings are the authors' own, on their hardware.

## 1. Short answer

The skeleton is right, and I found nothing that should replace it wholesale. What it lacks is processes and structure.

- **Right:** plates fitted to continents, uplift, implicit stream-power erosion, one canonical solve, then finer refinement. Published planet and landscape work uses the same pieces. Ours is the only generator I found that fits plates to a drawn or imported coastline.
- **Not ahead of the field:** the free World Orogen shares our skeleton and already ships much of what we lack: a computed geological past, foreland basins, sediment, ice and rock-controlled relief (§4). It is GPL-3.0, so we can learn from its documentation but not port its code.
- **Behind the state of the art, in order of how much it probably shows:**
  1. **The uplift field.** Mountains are smooth bands that fade with distance from a plate boundary. There is no crust thickness, isostasy, folding, faulting or old worn-down range.
  2. **Rivers only cut, never deposit.** So no alluvial plains, fans, deltas or filled basins. A direct method exists that fits our solver at about 12% extra cost (§3.3).
  3. **Flow direction on a regular grid.** The 45° bias is a known fault of single-direction routing, and finer grids don't cure it.
  4. **Refinement.** Ours adds noise and a short incision run. The 2024 multi-scale method does this job better, with MIT-licensed reference code.
- **Not worth replacing with:** a learned (diffusion) generator as the foundation, a full mantle or landscape-evolution code, or a full plate-history simulation as the only source of continents.
- **Worth a cheap test:** a learned generator as an optional *detail* stage on top of our coarse map. A hobby project already runs one on Rust and wgpu from a 162 MB download (§3.6).

## 2. Verdict per stage

"Upgrade" means a new option behind a parameter or generator version, so existing worlds don't change.

| Stage | Now | Verdict | Best alternative | Confidence | What would change it |
|---|---|---|---|---|---|
| Plates and continents (`rg-tectonics`) | Present-day snapshot; continents first, plates fitted to coasts | **Keep**, upgrade with a synthetic past (old belts, sutures, cratons, crust age) | A past in closed form, as World Orogen's Generate does; full history (Cortial 2019) as a separate mode | Medium-high | A history simulation that hits a prescribed coastline; or Matt preferring history-made worlds side by side |
| Uplift (`uplift.rs`) | Exponential falloff from the nearest convergent boundary | **Upgrade first** | Crust thickness + isostasy, with asymmetric belts and folds (Cordonnier 2018 for the folds) | High that it is the weakest stage; medium on the exact recipe | An ablation where a real crust or uplift map fed to our solver looks no better than our belts |
| Erosion solver (`rg-erosion`) | Implicit O(n) stream power, n=1 | **Keep the core**, add deposition, then hillslopes, then ice | Shared stream power (Hergarten 2020); glacial version (Hergarten 2021) | High on keeping; medium-high on Hergarten | Lakes and closed basins breaking the direct solve; deposition invisible at 10–30 km cells |
| Flow routing and mesh | D8 + Rho8 on the cube-sphere graph | **Upgrade** | Irregular or jittered nodes for the solve, raster for storage | Medium | A jitter/hex/Voronoi run where a blind viewer still sees the grid, or where river coherence drops |
| Height calibration | One global factor | **Keep for now**, retire once isostasy sets heights | Isostasy | Medium | Isostatic heights missing Earth's height distribution by more than the factor does |
| Canonical solve + refine | Solve at 320, upsample, short incision | **Keep the architecture, replace the refine step's contents** | Multi-scale erosion (Schott 2024) | Medium-high | Rivers moving between presets, or cost over budget on the M1 |
| Regional detail (R4) | Proposed cascade: stream power + talus | **Keep the plan**, adopt Schott 2024 including deposition | Later: particle transport (McDonald & Cordonnier 2026) for baked windows | Medium-high | M1 timing; or a learned detail stage winning a blind comparison |
| Bathymetry (`relief.rs`) | Age–depth, sediment, dynamic topography, trenches | **Keep**, continue with R3b | None found that is better at our scale | Medium (least searched) | A generator with better ocean floors; none of those I read had one |
| Learned generation | None | **Don't adopt as foundation; test as optional detail** | Terrain Diffusion (MIT code), PlanetDiffusion (MIT code and weights) | Medium-high | See §6 |

## 3. The serious candidates

### 3.1 Kinematic plate history: Cortial et al. 2019 ("Procedural Tectonic Planets") [V]

- **In/out:** plate count, land share, seed, optional edits to plate motion → crust type, thickness-like elevation, age and fold direction on sphere points; then exemplar or procedural detail.
- **How:** 2-million-year steps. Rigid plates move; subduction, continent collision, ridge creation and rifting change the crust. All points are resampled every 10–60 steps by barycentric interpolation. (Our V1 note said nobody advects crust by interpolated resampling. This paper does.)
- **Cost:** Intel i7-6700K, seconds per step at 60k / 100k / 250k / 500k points: 0.19 / 0.28 / 1.24 / 1.90, plus ocean-crust generation 0.58 / 1.22 / 3.58 / 13.10. Our canonical grid (6 × 320²) is 614k points, so a 100-step history costs minutes unless it runs on a coarser mesh [E].
- **Realism evidence:** 24-person study, preferred over a fractal planet 97 votes to 47.
- **Control:** weak. The authors say continent shape is only indirectly controlled. That conflicts with drawn and imported coastlines.
- **Authors' limits:** no passive margins, no hot spots, no drainage, too many forced subductions, simplified rifting.
- **Determinism:** not discussed; a serial or carefully ordered Rust version could be exact [E]. **Licence:** no code found. **Rust difficulty:** high (re-meshing, topology changes).
- **Successors:** I found no later peer-reviewed planet-scale plate *simulation* in graphics. PlanetDiffusion (2026) still cites this one as the reference.
- **Fit:** use it as a source of ideas for a *past*: a few synthetic old boundaries carrying age and worn-down belts, laid under our fitted present-day plates. World Orogen's Generate made this exact choice, although its author also has a full history engine. Its guide [V] describes continents assembled from pieces, cores about 2,000 million years old with younger rings outward (margins 40–300), each range worn down by its age, foreland basins, rifts as chains of basins, and ranges broken into massifs instead of even bands.

### 3.2 Better uplift: Cordonnier et al. 2016 and 2018, plus isostasy

- **2016** (uplift + stream power on an irregular mesh) [A, timing table read]: the ancestor of our pipeline. i7 3 GHz: 160,000 samples, 1.27 s per step, about 200 steps to converge (252 s).
- **2018 "Sculpting Mountains"** [V for the extracts read, not the whole paper]: plates as a viscous sheet; compression thickens crust; a one-sided main fault gives asymmetric ranges; folds follow lines across the compression direction, with spacing set by layer thickness and stiffness. 10 ms per iteration on 1024² (Xeon 3.7 GHz + GPU), 5 iterations for 5 million years. **It ignores isostasy**, and says so.
- **Take from it:** thickening from convergence, asymmetry, and oriented fold trains. Add isostasy ourselves (crust floats, so roughly 6–7 km of root per km of height at usual densities [E, textbook]). Flexure spreads the load and makes foreland basins, which is where the new sediment would go.
- **Why first:** erosion can only carve the shape it is given. More erosion detail on a smooth band is still a smooth band. Schott et al. 2023 support this indirectly: they recover an uplift map from a real height map and regrow similar terrain from it, so the uplift map carries much of the large-scale shape. Still, this is an argument, not a measurement of our own worlds; the ablation in §5 would test it.
- **Control:** good. It adds fields a user could paint. **Determinism:** easy. **Rust difficulty:** medium; flexure on the sphere needs a multigrid or relaxation solve.

### 3.3 Sediment that fits our solver: Hergarten 2020 [V]

- **What:** one equation covering both cutting and deposition ("shared stream power"), solved directly, without iteration, in O(n), stable at any step size. It walks the same single-receiver tree we already build.
- **Cost:** 112% of the detachment-only step on a 5000 × 5000 grid (Table 1; relative, no hardware given). The common alternative (Yuan et al. 2019) iterates: per Hergarten, about 8 rounds at typical natural values, roughly 5× the cost.
- **Limits:** direct only for n=1 (ours is) and a tree of flow (ours is). Splitting flow between several neighbours rules it out. **Lakes are the main risk:** the paper says dams may erode too fast, so lakes may not last long enough, and that this "cannot be fixed easily" in the implicit scheme. Flow-direction changes still limit the step, and large steps can leave odd ridges where sediment builds up. We have lakes and closed basins, so this needs a spike before a commitment.
- **Realism:** the physics is mainstream; I found no visual study at planet scale.
- **Rust difficulty:** low to medium. **Licence:** implement from the paper. His OpenLEM code is C++, licence [U].
- **Same author, useful next:** rivers as linear elements (2020) removes the dependence of relief on cell size, which is exactly the mismatch between our presets; Hergarten & Pietrek 2023 extends it to hillslopes; Hergarten 2021 does valley glaciers implicitly at 1.7–2.7× the fluvial cost, giving hanging valleys and overdeepenings (valley glaciers only; the U shape is imposed).

### 3.4 Refinement and regional detail: Schott et al. 2024, multi-scale erosion [V]

- **In/out:** a coarse heightmap → the same terrain at 16–32× the resolution (for example 128 → 4096), doubling each level and running stream power, thermal erosion and deposition, then breaching pits and pulling prescribed peaks back to height.
- **Cost, RTX 3080, ms per iteration** (1024² / 2048² / 4096²): erosion 0.33 / 1.27 / 5.07; thermal 0.06 / 0.23 / 0.90; deposition 0.69 / 2.70 / 10.7. Breaching and retargeting run on the CPU, a few seconds at 4096².
- **On our sphere:** Ultra is 6.3 M cells, about 1.5 × 2048², so roughly 6 ms per iteration on that card. An M1 has about a tenth of its compute and memory bandwidth, so perhaps 60–80 ms [E, unmeasured]. A few hundred iterations would fit in tens of seconds.
- **Limits:** 8192² on one GPU; tiles need drainage passed across their edges. We already have the coarse drainage to pass.
- **Control:** strong; it keeps the coarse shape, so imported maps survive. **Licence:** code MIT [V]. **Rust difficulty:** medium (compute shaders to WGSL).
- **Determinism:** same GPU likely repeatable, across GPUs not guaranteed [E]. Our contract already stores committed results.

Schott et al. 2023 [V], the same group: paint uplift, get terrain in seconds at up to 1024² (GTX 1080 Ti), and recover uplift from a real height map. Useful for editing and for our Guided import. MIT code [A].

### 3.5 Particle transport: McDonald & Cordonnier 2026 (SIGGRAPH) [V]

- The best physical realism I found: meanders, braided rivers, deltas, alluvial and debris fans, without the straight-line artefacts of stream power.
- **Cost:** RTX 5070 Ti, 51 ms per iteration at 1024², 1–10 minutes per run. On an M1 that is likely many times longer [E].
- **Limits:** tens-of-metres cells; results drift slightly at coarse resolution; no glaciers. Repeatability bit-for-bit is not claimed.
- **Licence:** paper CC BY. The full solver sits in `soillib`, which is **LGPL-3.0**; reimplement from the paper, don't port.
- **Fit:** not a planet solver. It is the later quality ceiling for small baked windows.

### 3.6 Learned generators

**Terrain Diffusion / InfiniteDiffusion** (SIGGRAPH 2026) [V]
- Coarse elevation and climate → 90 m or 30 m elevation, unbounded, any window on demand.
- RTX 3090 Ti: 1.7 s to first tile, 0.66 s per further 512² tile. FID 14.8, against 187 for blended Perlin noise. Image statistics are excellent.
- **No rivers or lakes** (open issue #27 [A]). Planar, not spherical. The main network has about 254 million parameters, 1 GB as published [A].
- **Repeatability:** one user (M4 Max) reports the same seed giving different heights between runs, mean 2.6 blocks, in the Minecraft mod [A, single report]. We would have to store results.
- **Licence:** code MIT. The 90 m model trained on MERIT DEM (CC BY-NC or ODbL) and both use WorldClim (no commercial use without permission) [V for the data terms]. Whether that binds the weights is a legal question I can't settle.

**Neural Earth and Magna Urbis** (hobby, October–December 2026) [A] are the closest thing to a rival plan: World Orogen's plates, erosion and climate feeding a compressed Terrain Diffusion 30 m model.
- They have a **native Rust engine on wgpu** and a browser one, with a **162 MB** download. Size and Python are no longer blockers.
- **Speed:** a 40 km map in about 1 s on an RTX 3090 with an earlier version of the engine; about 2 s per uncached 30 m tile in Chrome on the same card. Scaled by raw compute, an M1 might need 15–30 s each [E]. The authors say GPU use on a real Mac is unverified.
- **Compression has a floor:** smaller networks ran 5–7 times faster but were rejected because they erased river valleys and drew straight lines. The 162 MB version still computes as much as the original.
- **Still missing:** coastlines can move during refinement, and neural detail "does not guarantee connected rivers", in the README's words.
- **Licence:** Magna Urbis is AGPL-3.0 and Neural Earth has no licence of its own, so we can't port either engine. The original model is described as MIT.

**PlanetDiffusion** (Eurographics 2026) [V]
- Painted globe sketch (78 km pixels) → height and satellite colour at 2.4 km, river-conditioned. Code and weights MIT.
- 1.5–5 h on part of an H100. On an RTX 3070, 45 min at the fastest preview setting and 6–21 h at full quality, depending on land area. No bathymetry, blocky coasts, no guarantee that rivers reach the sea. The authors themselves suggest coupling it with tectonic and erosion simulation.

**MESA** and **Pixels2Peaks** work on 10 km-class tiles. Pixels2Peaks shows that MESA's terrain pools water in false pits, and that drainage guidance during generation fixes it [V]. That is the feature to wait for. Its code is research-only.

### 3.7 Fast steady state: Tzathas et al. 2024 [V]

- Jumps straight to an aged landscape with a closed-form stream-power solution; an "age" slider. Xeon E5-2650 v4: 1024² in 8.2 s, 2048² in 33.7 s.
- Its own baseline used 10,000-year steps. We take 20 large implicit steps, so its speed-up doesn't carry over to us [E].
- The authors say deposition "might prove challenging" to add, so it would block that upgrade, and that valleys can jump as the age changes. **Licence:** Inria research-only. **Verdict:** skip.

## 4. What everyone else does

**Geoscience codes.** goSPL (GPL-3.0) [V] has nearly everything on our list on a global mesh, including deposition, flexure and ice. A 10 km globe took 521 s on 16 processes at 6.6 GB each. That confirms the direction and rules it out as a laptop engine. fastscapelib (GPL-3.0) [V] offers a HEALPix sphere and triangle meshes, and says triangle routing looks more natural than D8. The one published mantle simulation that forms Earth-like tectonics by itself has 23 km cells at the surface and covers 1,500 million years, using a code its owners share only on request [V]. It is a research run, not a component, and its continents emerge rather than being drawn [E]. Landlab, Badlands and CIDRE: known, not checked this round [U].

**Meshes.** Single-direction flow depends strongly on grid orientation, and finer grids don't remove it (Hyväluoma 2017) [V]. D8 paths can only turn in 45° steps (ESurf 2025) [V]. Irregular and hexagonal grids behave more consistently (Gasparini et al. 2024) [V]. Our own jitter test agrees in part: 0.35 jitter removed the parallel gullies for 22% more time.

**Commercial tools.** None simulates plates or climate, as far as their docs show.
- **Gaea 2.3** [V]: deterministic erosion with separate sediment types; advises a baked world stage, then tiled detail. No sphere.
- **World Machine** [V]: much faster erosion since 2024, a breaching device, a river tool. No sphere.
- **Houdini** [V]: erosion feature size in metres, so results hold across resolutions; cascade from large to small.
- **World Creator 4** (Early Access) [V]: **real spherical planets**, six cube faces up to 65,536 samples each, with erosion and rivers crossing the faces. The closest commercial rival. Its landforms are placed noise and stamps, and since a planet has no edge, sediment settles in the lowest basin.

Gaea and Houdini both recommend our shape: settle the large scale first, then refine.

**Hobby generators.**
- **World Orogen** (GPL-3.0) [V, its own guides; I did not run it]: the strongest, and the project to measure ourselves against. Fibonacci/Voronoi sphere and the same implicit stream-power method as ours.
  - *Generate* makes a snapshot with a computed past in seconds. *Evolution* simulates 300–1,500 million years of plate history on 20,000–160,000 cells, then details one moment at up to 10 million cells in about three minutes.
  - Its finish adds sediment, closed basins, an ice age, dunes and rock hardness.
  - Imported maps get climate, rivers and ice but no plates. Fitting plates to a drawn coast is still ours alone.
- **world-builder** (Rust, **MIT** [V]) [A]: deterministic pipeline on hexagonal, jittered and Voronoi spheres. Worth reading before we write our own mesh code.
- **WorldEngine / plate-tectonics** (MIT / LGPL) [A]: a flat-grid plate simulation from 2012. **tectonics.js** [A]: plate physics, coarse. **Demiurge** and **mappa** [A]: snapshot plates plus stream power, like us.

**River-first.** Génevaux et al. 2013 [V for extracts] grows a river network, then builds land around it; several hundred km² in seconds. The network only branches upstream, so no deltas, and flat rivers can cut through high mountains. We already get rivers and land that agree, so there is no reason to switch. The idea may still help when a user draws a river.

**Example-based.** Argudo et al. 2019 (orometry) [V for extracts] matches the statistics of real peaks and saddles. In a 65-person study it was the only synthetic method whose realism range overlapped the version built from a real range's ridge tree, and it beat uplift-plus-erosion from 2016. No synthetic method matched the real terrain. It is flat, 90 km tiles, with no real drainage. Use its *statistics as a test* of our mountains, along with the 2025 terrain-descriptor survey by the same group.

## 5. Suggested order

1. **Uplift ablation** (cheap, decides the most): feed our solver a real crust-thickness or smoothed real uplift map and compare with our belts. If the real input looks much better, uplift is the bottleneck.
2. **Crust thickness + isostasy + asymmetric belts**, behind a parameter.
3. **Hergarten deposition spike**, lakes first, since that is the known risk.
4. **Mesh test**: same world on the plain, jittered and hex/Voronoi graph; blind look plus river statistics.
5. **Schott 2024 in the refine step**, then R4. Time one level on the M1 before designing around it.
6. **Learned-detail trial**, two steps. First, half an hour with the Magna Urbis app on the M1: does it run, how fast, does it look better? Only if yes, send our coarse map through Terrain Diffusion and judge it blind against 5. Evaluation only until the data licence is settled.

Before step 1, it is worth making one World Orogen world and looking at it next to ours. That is the fastest honest check of where we stand.

## 6. What would change my mind overall

- **Towards learned detail:** Matt prefers it blind; an M1 bakes a window in under a minute; it keeps our coastline and rivers; and the weights come from clearly licensed data (Copernicus GLO-30 allows adaptation with attribution [V]).
- **Towards simulated history:** a method that reaches a prescribed coastline, or a decision that drawn coastlines matter less than emergent ones.
- **Against the uplift-first order:** the ablation in §5.1 showing no visible gain.
- **Against all of it:** if the "mechanistic" look comes mainly from shading and colour. No survey can rule that out; a real Earth height map in our renderer can.

## 7. Not verified

- Every M1 figure here is an estimate.
- Not read: Cortial's thesis and 2020 follow-up; Yuan et al. 2019 directly (cited through Hergarten); the full Cordonnier 2016 and 2018 and Génevaux 2013 papers; Dendry and mapgen4; GPlates-driven uplift.
- I judged World Orogen, World Creator and Magna Urbis from their documentation. I ran none of them.
- Licences marked [A] come from repository listings, not the licence files.
- "I found no successor" means exactly that, not that none exists.

## 8. Sources

- Cortial et al. 2019: https://onlinelibrary.wiley.com/doi/10.1111/cgf.13614
- Cordonnier et al. 2016: https://www.cs.purdue.edu/homes/bbenes/papers/Cordonier16CGF.pdf
- Cordonnier et al. 2018: https://doi.org/10.1109/tvcg.2017.2689022
- Hergarten 2020, transport-limited and shared stream power: https://esurf.copernicus.org/articles/8/841/2020/
- Hergarten 2020, rivers as linear elements: https://esurf.copernicus.org/articles/8/367/2020/
- Hergarten 2021, glacial: https://esurf.copernicus.org/articles/9/937/2021/
- Hergarten & Pietrek 2023: https://esurf.copernicus.org/articles/11/741/2023/
- Yuan et al. 2019 (not read directly): https://doi.org/10.1029/2018JF004867
- Schott et al. 2023: https://doi.org/10.1145/3592787, code https://github.com/H-Schott/StreamPowerErosion
- Schott et al. 2024: https://doi.org/10.1145/3658200, code https://github.com/H-Schott/MultiScaleErosion
- McDonald & Cordonnier 2026, "Stochastic geomorphological transport for terrain erosion simulation", ACM TOG 45(4), article 78
- Tzathas et al. 2024: https://doi.org/10.1111/cgf.15033, licence https://gitlab.inria.fr/landscapes/analytical-terrains/-/blob/main/LICENSE.md
- Terrain Diffusion: https://arxiv.org/abs/2512.08309, code https://github.com/xandergos/terrain-diffusion
- Neural Earth: https://github.com/dunkean/neural-earth
- Magna Urbis methods page (engine, sizes, timings): https://magna-urbis.org/scientific/; Neural Earth licence question: https://github.com/dunkean/neural-earth/issues/2
- Génevaux et al. 2013: https://dl.acm.org/doi/10.1145/2461912.2461996
- PlanetDiffusion, "Authoring Terrestrial Planets with Diffusion Models", CGF 45(2) 2026, e70390
- MESA: https://paulbornep.github.io/mesa-terrain/
- Pixels2Peaks: http://www-sop.inria.fr/reves/Basilic/2026/JGC26/pixels2peaks.pdf
- Argudo et al. 2019: https://dl.acm.org/doi/10.1145/3355089.3356535; terrain descriptors 2025: https://doi.org/10.1111/cgf.70080
- goSPL 2026 preprint: egusphere-2026-4124; fastscapelib: https://github.com/fastscape-lem/fastscapelib
- Gasparini et al. 2024: ESurf 12, 1227; flow-routing evaluation 2025: ESurf 13, 239; Hyväluoma 2017: IJGIS
- Mantle convection model, 23 km surface resolution: https://hal.science/hal-05338073v1
- World Creator 4 planets: https://www.bitethebytes.com/docs/world-creator-4/reference/spherical-terrain-and-planets
- World Orogen: https://github.com/raguilar011095/planet_heightmap_generation (docs/generate.md, docs/evolution.md, v2/README.md)
- world-builder: https://github.com/Berack96/world-builder; WorldEngine Rust port: https://github.com/ftomassetti/worldengine-rust
- MERIT DEM terms: https://global-hydrodynamics.github.io/MERIT_DEM/; WorldClim terms: https://www.worldclim.org/about.html
