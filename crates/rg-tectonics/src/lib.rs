//! A present-day plate-tectonics **snapshot**: macro relief for a planet, not a history.
//!
//! [`generate`] takes a seed and a few knobs and produces, on the cube-sphere:
//! heights (metres, 0 = sea level), plate ids, crust type and boundary types.
//!
//! How it works, in the order the code runs (each step has its own module):
//!
//! 1. [`crust`]: continental vs oceanic crust from its own noise and a handful of
//!    continental "cores". Independent of plates, so continents are not plate silhouettes.
//! 2. [`plates`]: plates grow from seeds over the sample graph with noisy costs (irregular,
//!    connected, varied in size). Each plate gets an Euler pole and rotation rate. At every
//!    border we compare the two plates' velocities to decide: convergent, divergent or transform.
//! 3. [`relief`]: heights built from distance-to-boundary profiles (mountains, trenches, ridges,
//!    rifts), a seafloor-age depth law, shelves, old eroded belts, and context-scaled noise.
//! 4. Sea level: a vertical offset found by bisection so the land share matches the target.
//!
//! Everything is deterministic (same params, same bytes) and uses no platform clock or hash
//! maps. It uses threads only on native targets (see `util::par_map`),
//! where they change the speed but never the result, so it runs the same on wasm.

pub mod arcs;
pub mod by_hand;
pub mod coast;
mod crust;
pub mod fit;
pub mod grid;
pub mod map_rivers;
pub mod mask;
pub mod plates;
pub mod moved;
mod relief;
mod rng;
pub mod seafloor;
pub mod util;

use glam::DVec3;
use rg_geo::CubeField;

pub(crate) type Params = TectonicsParams;

/// Knobs for [`generate`].
#[derive(Clone, Debug, PartialEq)]
pub struct TectonicsParams {
    pub seed: u64,
    /// Cube-sphere cells per face edge (the output fields have `res + 1` samples per edge).
    pub res: u32,
    /// Planet radius in metres (sets the physical size of mountain belts, shelves, etc.).
    pub radius_m: f64,
    /// Number of tectonic plates.
    pub plate_count: u32,
    /// Target share of the surface above sea level, 0..1.
    pub land_fraction: f32,
    /// Roughly how many large continents to make (smaller landmasses are added on top).
    pub continent_count_hint: u32,
    /// Multiplier on mountain-building amplitudes.
    pub mountain_scale: f32,
    /// Multiplier on fine terrain noise.
    pub roughness: f32,
    /// Target share of continental coast length that is active (trench + cordillera or arc).
    /// Earth: ~0.23 (Bradley 2008; design doc). 0 = every seaway opening ("all passive").
    pub active_share: f32,
    /// Share of the seas cut off from the ocean that stay, 0..1. The rest fill with sediment and
    /// become low plains (see `relief::InlandSeas`). Drawn coasts ignore it.
    pub inland_seas: f32,
    /// Where the coasts come from (R3): procedural and emergent (default), procedural strict,
    /// or an imported mask; plus brush strokes.
    pub conditioning: mask::Conditioning,
    /// Mountains, plateaus and basins drawn by the author.
    pub by_hand: by_hand::ByHand,
}

impl Default for TectonicsParams {
    fn default() -> Self {
        Self {
            seed: 1,
            res: 320,
            radius_m: 6_371_000.0,
            plate_count: 12,
            land_fraction: 0.29,
            continent_count_hint: 5,
            mountain_scale: 1.0,
            roughness: 1.0,
            active_share: 0.25,
            inland_seas: 0.15,
            conditioning: mask::Conditioning::default(),
            by_hand: Default::default(),
        }
    }
}

/// A rigid plate rotating about an Euler pole.
#[derive(Clone, Debug, PartialEq)]
pub struct Plate {
    /// Unit vector: the axis the plate rotates about.
    pub euler_pole: DVec3,
    /// Angular rate, radians per million years. The velocity at unit-sphere point `p` is
    /// `omega * (euler_pole x p)` (radians of arc per Myr; times the radius for metres).
    pub omega: f64,
    /// True if most of the plate's area is continental crust.
    pub continental: bool,
}

/// Boundary classes stored in [`TectonicSnapshot::boundary`].
pub mod boundary_class {
    pub const NONE: u8 = 0;
    pub const CONVERGENT: u8 = 1;
    pub const DIVERGENT: u8 = 2;
    pub const TRANSFORM: u8 = 3;
}

/// The result of [`generate`].
#[derive(Clone, Debug)]
pub struct TectonicSnapshot {
    /// Height in metres relative to sea level (0).
    pub height_m: CubeField<f32>,
    pub plate_id: CubeField<u16>,
    /// 0 oceanic, 1 continental.
    pub crust: CubeField<u8>,
    /// 0 none, 1 convergent, 2 divergent, 3 transform. Set on both sides of each border.
    pub boundary: CubeField<u8>,
    pub plates: Vec<Plate>,
    /// The vertical shift that was applied to hit the land-fraction target (metres).
    pub sea_level_offset_m: f32,
    /// Achieved share of the sphere's area above sea level.
    pub land_fraction: f32,
    /// Coast class per sample near coasts: 0 none, 1 passive, 2 active (`coast::margin`).
    /// R3; absent in worlds saved before schema 5.
    pub margin: Option<CubeField<u8>>,
    /// Clamped convergence rate at convergent boundary samples, mm/yr (0 elsewhere). R3: the
    /// rate the relief used, committed so erosion's uplift reads the same one (absent in old
    /// worlds; uplift then falls back to the plates' rotations).
    pub convergence_mm_yr: Option<CubeField<f32>>,
    /// Strict coasts (R3.1b): 1 land, 0 sea, per sample. Erosion takes its ocean from this
    /// (sampled at its own nodes) instead of the sign of the resampled heights, so coastal
    /// nodes can't flip. Only an erosion input; not stored in world files.
    pub land_cover: Option<CubeField<f32>>,
    /// Continental dynamic topography to build during erosion (m), if generated in this run.
    /// Not stored in world files: only erosion uses it, and its result is committed.
    pub dynamic_topo_m: Option<CubeField<f32>>,
    /// Heightmap pin weight 0..1 per sample (s07): erosion keeps pinned land's heights out
    /// of calibration and inverts uplift from them. Derived from the conditioning (stored);
    /// an erosion input only, not stored in world files. `None` without heightmap layers.
    pub pin: Option<CubeField<f32>>,
    /// That heightmap layer's erosion freedom 0..1 (0 = exact; s07/s08). Same lifetime as `pin`.
    pub guided: Option<CubeField<f32>>,
    /// That layer's guided tolerance (fraction of the imported height; s08). Same lifetime.
    pub guided_tolerance: Option<CubeField<f32>>,
    /// Lowest imported land within each cell, m (NaN off the import): its rivers and lakes follow
    /// this. Same lifetime.
    pub valley_m: Option<CubeField<f32>>,
    /// 1 where the import has a lake of its own. Same lifetime.
    pub map_lake: Option<CubeField<u8>>,
    /// The next grid node down the import's own rivers (`map_rivers`). Same lifetime.
    pub map_downstream: Option<CubeField<u32>>,
    /// The heights without the author's mountains and basins (`by_hand`), if there are any. Same
    /// lifetime.
    pub untouched_m: Option<CubeField<f32>>,
    /// The world before the author moved landmasses (`by_hand::Move`), if any were. Same lifetime;
    /// not made for finer presets.
    pub moved: Option<std::sync::Arc<moved::Moved>>,
    /// Moves that couldn't be made, by number. Not saved with a world.
    pub not_moved: Vec<(u32, moved::Refused)>,
}

/// Area-weighted fraction of a height field above 0 (cube-sphere cells near face corners are
/// smaller than central ones, so a plain sample count would be biased).
pub fn land_fraction_of(height: &CubeField<f32>) -> f32 {
    let g = grid::Grid::new(height.res);
    let mut f = 0.0f64;
    for a in 0..g.n {
        if height.data[g.node_sample[a] as usize] > 0.0 {
            f += g.weight[a] as f64;
        }
    }
    f as f32
}

/// Build a tectonic snapshot.
pub fn generate(p: &TectonicsParams) -> TectonicSnapshot {
    generate_with_model(p).0
}

/// [`generate`], plus the plate model and the fit statistics (for probes and tests).
pub fn generate_with_model(p: &TectonicsParams) -> (TectonicSnapshot, plates::PlateModel, fit::FitStats) {
    build(p, None)
}

/// What a finer preset takes over from the same world at Normal.
#[derive(Clone, Copy)]
pub struct Normal<'a> {
    /// Its inland seas stay seas.
    pub height_m: &'a CubeField<f32>,
    /// 1 in the seas it filled in.
    pub filled_seas: &'a CubeField<f32>,
    pub ridges: &'a seafloor::Ridges,
    pub hotspots: &'a [(DVec3, u64)],
}

impl<'a> Normal<'a> {
    pub fn of(snap: &'a TectonicSnapshot, plates: &'a plates::PlateModel) -> Self {
        Self { height_m: snap.moved.as_ref().map_or_else(|| snap.untouched_m.as_ref().unwrap_or(&snap.height_m), |m| &m.height_m), filled_seas: &plates.filled_seas, ridges: &plates.ridges, hotspots: &plates.hotspots }
    }
}

/// [`generate`] for a finer preset of a world that exists at Normal.
pub fn generate_finer(p: &TectonicsParams, normal: Normal) -> TectonicSnapshot {
    build(p, Some(normal)).0
}

fn build(p: &TectonicsParams, normal: Option<Normal>) -> (TectonicSnapshot, plates::PlateModel, fit::FitStats) {
    let p = &TectonicsParams { res: p.res.max(8), ..p.clone() };
    // Coasts painted on land that had moved shape it before it moves.
    let before = p.conditioning.strokes.iter().any(|s| s.after.is_some()).then(|| {
        let mut before = p.clone();
        before.conditioning.strokes = p.conditioning.strokes.iter().filter_map(|s| p.by_hand.before_moves(s, p.seed)).collect();
        before
    });
    let p = before.as_ref().unwrap_or(p);
    let grid = grid::Grid::new(p.res);
    let tm = std::time::Instant::now();
    let lap = |what: &str| if std::env::var_os("RG_TIMING").is_some() { eprintln!("  {what}: {} ms", tm.elapsed().as_millis()) };
    // R3.1a: classify the coasts on the fixed grid, then fit plates and motion to them.
    let cls = coast::Classification::build(p);
    lap("classification");
    let strict = p.conditioning.strict;
    let mut crust = if strict {
        // R3.1b: the land mask first; crust = land + class-dependent margins.
        let value = crust::continentalness(&grid, p);
        let land: Vec<bool> = mask::land_cover(&grid, p, &value).iter().map(|&c| c > 0.5).collect();
        crust::strict(&grid, p, &land, &cls)
    } else {
        crust::build(&grid, p)
    };
    lap("crust");
    let (mut pm, stats) = fit::build(&grid, p, &crust, &cls);
    pm.ridges = match normal {
        Some(n) => n.ridges.clone(),
        None => seafloor::Ridges::new(&grid, p, &crust, &pm),
    };
    pm.hotspots = match normal {
        Some(n) => n.hotspots.to_vec(),
        None => seafloor::hotspots(&grid, p, &crust),
    };
    let ridges = std::mem::take(&mut pm.ridges);
    ridges.hush(&grid, &mut pm);
    pm.ridges = ridges;
    lap("fit");
    crust.activity = fit::activity(&grid, &cls);
    let mut composed = relief::compose(&grid, p, &crust, &pm);
    lap("relief");

    // Sea level: the offset at which `land_fraction` of the area is above water.
    // Strict coasts: no bisection, the heights conform to the mask instead.
    let offset = if strict {
        0.0
    } else {
        let target = p.land_fraction.clamp(0.0, 1.0) as f64;
        let mut offset = util::solve_threshold(&composed.raw(), &grid.weight, target);
        // More land raises the sea a little, which can cut off new bays.
        let mut seas = relief::InlandSeas::new(&composed);
        for _ in 0..12 {
            if !seas.fill(&grid, p, &mut composed, offset, normal) {
                break;
            }
            offset = util::solve_threshold(&composed.raw(), &grid.weight, target);
        }
        for (s, &node) in grid.sample_node.iter().enumerate() {
            pm.filled_seas.data[s] = seas.filled[node as usize] as u8 as f32;
        }
        offset
    };
    // Heightmap layers (s07): imported heights and their pin weights.
    let imported = if strict { mask::imported_heights(&grid, p) } else { None };
    let mut shore = relief::shore(&grid, p, &crust, &composed, offset, strict);
    // Landmasses move before their shelves are made. The sea level stays.
    let land = shore.iter().map(|h| *h > 0.0).collect();
    let steps = moved::Steps::plan(&grid, &p.by_hand, p.seed, p.radius_m, land, imported.as_ref().map(|im| &im.pin[..]));
    let mut marks = moved::Marks::of(&pm);
    let not_moved = steps.as_ref().map(|s| s.refused.clone()).unwrap_or_default();
    let moved = steps.filter(|s| !s.steps.is_empty()).and_then(|steps| {
        let field = |h: Vec<f32>| CubeField { res: p.res, data: grid.sample_node.iter().map(|&a| h[a as usize]).collect() };
        // Erosion reads the history of the crust from where the land was.
        let was = normal.is_none().then(|| {
            let was = CubeField { res: p.res, data: grid.sample_node.iter().map(|&a| crust.cont[a as usize] as u8).collect() };
            (field(relief::finish(&grid, p, &crust, &composed, &shore, strict, imported.as_ref())), was)
        });
        let (left, borders) = steps.floor_crust(&grid, p.radius_m, &crust, &pm);
        let floor = relief::compose_floor(&grid, p, &left, &crust, &pm, &borders);
        let floor_m = floor.parts.iter().map(|q| q[3] - offset).collect();
        steps.apply(&grid, p.radius_m, &(floor, floor_m), moved::Ground { crust: &mut crust, composed: &mut composed, marks: &mut marks, height_m: &mut shore });
        was.map(|(height_m, crust)| std::sync::Arc::new(moved::Moved { height_m, crust, touched: field(steps.touched(&grid, p.radius_m)), steps }))
    });
    lap("moved land");
    let height_node = relief::finish(&grid, p, &crust, &composed, &shore, strict, imported.as_ref());
    // Mountains by hand come after the sea level, so that it doesn't move because of them.
    let drawn = p.by_hand.placed(p.seed);
    let untouched = drawn.any_on(p.seed).then(|| height_node.clone());
    let height_node = match &untouched {
        Some(h) => by_hand::rough::add_relief(&drawn, p.seed, p.radius_m, strict, &grid.dir, h, imported.as_ref().map(|im| &im.pin[..])),
        None => height_node,
    };
    let achieved = grid.fraction(|a| height_node[a] > 0.0) as f32;

    // Copy node values out to every cube sample (twins on face edges get identical values).
    let mut snap = TectonicSnapshot {
        height_m: CubeField::new(p.res),
        plate_id: CubeField::new(p.res),
        crust: CubeField::new(p.res),
        boundary: CubeField::new(p.res),
        margin: Some(CubeField::new(p.res)),
        convergence_mm_yr: Some(CubeField::new(p.res)),
        land_cover: strict.then(|| CubeField::new(p.res)),
        plates: pm.plates.clone(),
        sea_level_offset_m: offset,
        land_fraction: achieved,
        // Static offset in the heights (see relief.rs); the rate mechanism is off.
        dynamic_topo_m: None,
        pin: imported.as_ref().map(|_| CubeField::new(p.res)),
        guided: imported.as_ref().map(|_| CubeField::new(p.res)),
        guided_tolerance: imported.as_ref().map(|_| CubeField::new(p.res)),
        valley_m: imported.as_ref().map(|_| CubeField::new(p.res)),
        map_lake: imported.as_ref().filter(|im| im.lake.contains(&true)).map(|_| CubeField::new(p.res)),
        map_downstream: imported.as_ref().and_then(|im| im.downstream.as_ref()).map(|_| CubeField::new(p.res)),
        untouched_m: untouched.as_ref().map(|h| CubeField { res: p.res, data: grid.sample_node.iter().map(|&a| h[a as usize]).collect() }),
        moved,
        not_moved,
    };
    for (s, &node) in grid.sample_node.iter().enumerate() {
        let a = node as usize;
        snap.height_m.data[s] = height_node[a];
        snap.plate_id.data[s] = marks.plate_of[a];
        snap.crust.data[s] = crust.cont[a] as u8;
        snap.boundary.data[s] = marks.boundary[a];
        if let Some(f) = snap.margin.as_mut() {
            f.data[s] = marks.margin[a];
        }
        if let Some(f) = snap.convergence_mm_yr.as_mut() {
            f.data[s] = marks.convergence[a];
        }
        if let Some(f) = snap.land_cover.as_mut() {
            f.data[s] = if height_node[a] > 0.0 { 1.0 } else { 0.0 };
        }
        if let Some(f) = snap.dynamic_topo_m.as_mut() {
            f.data[s] = composed.dyn_topo[a];
        }
        if let (Some(f), Some(im)) = (snap.pin.as_mut(), imported.as_ref()) {
            f.data[s] = im.pin[a];
        }
        if let (Some(f), Some(im)) = (snap.guided.as_mut(), imported.as_ref()) {
            f.data[s] = im.guided[a];
        }
        if let (Some(f), Some(im)) = (snap.guided_tolerance.as_mut(), imported.as_ref()) {
            f.data[s] = im.tolerance[a];
        }
        if let (Some(f), Some(im)) = (snap.valley_m.as_mut(), imported.as_ref()) {
            f.data[s] = im.valley[a];
        }
        if let (Some(f), Some(im)) = (snap.map_lake.as_mut(), imported.as_ref()) {
            f.data[s] = im.lake[a] as u8;
        }
        if let (Some(f), Some(down)) = (snap.map_downstream.as_mut(), imported.as_ref().and_then(|im| im.downstream.as_ref())) {
            f.data[s] = down[a];
        }
    }
    (snap, pm, stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::OnceLock;

    fn default_snapshot() -> &'static TectonicSnapshot {
        static SNAP: OnceLock<TectonicSnapshot> = OnceLock::new();
        SNAP.get_or_init(|| generate(&TectonicsParams::default()))
    }

    #[test]
    fn deterministic_same_params_same_bytes() {
        let p = TectonicsParams { res: 64, seed: 99, ..Default::default() };
        let a = generate(&p);
        let b = generate(&p);
        let bits = |f: &CubeField<f32>| f.data.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&a.height_m), bits(&b.height_m));
        assert_eq!(a.plate_id, b.plate_id);
        assert_eq!(a.crust, b.crust);
        assert_eq!(a.boundary, b.boundary);
        assert_eq!(a.plates, b.plates);
        assert_eq!(a.sea_level_offset_m.to_bits(), b.sea_level_offset_m.to_bits());
        // A different seed must actually differ.
        let c = generate(&TectonicsParams { seed: 100, ..p });
        assert_ne!(bits(&a.height_m), bits(&c.height_m));
    }

    #[test]
    fn land_fraction_hits_target() {
        let s = default_snapshot();
        let measured = land_fraction_of(&s.height_m);
        assert!((measured - 0.29).abs() < 0.005, "measured {measured}");
        assert!((s.land_fraction - 0.29).abs() < 0.005, "reported {}", s.land_fraction);
        for target in [0.15f32, 0.45] {
            let q = generate(&TectonicsParams { res: 96, land_fraction: target, ..Default::default() });
            let m = land_fraction_of(&q.height_m);
            assert!((m - target).abs() < 0.005, "target {target} measured {m}");
        }
    }

    /// The nodes under a sea that isn't connected to the world ocean.
    fn cut_off(s: &TectonicSnapshot) -> Vec<bool> {
        let g = grid::Grid::new(s.height_m.res);
        let sea: Vec<bool> = (0..g.n).map(|a| s.height_m.data[g.node_sample[a] as usize] <= 0.0).collect();
        let mut seen: Vec<bool> = sea.iter().map(|&s| !s).collect();
        let (mut ocean, mut largest) = (Vec::new(), 0.0);
        for start in 0..g.n {
            if std::mem::replace(&mut seen[start], true) {
                continue;
            }
            let (mut found, mut at, mut area) = (vec![start], 0, 0.0);
            while at < found.len() {
                area += g.weight[found[at]] as f64;
                for &b in g.neighbors(found[at]) {
                    if !std::mem::replace(&mut seen[b as usize], true) {
                        found.push(b as usize);
                    }
                }
                at += 1;
            }
            if area > largest {
                (ocean, largest) = (found, area);
            }
        }
        let mut cut = sea;
        ocean.into_iter().for_each(|a| cut[a] = false);
        cut
    }

    /// Their area as a share of the sphere.
    fn cut_off_sea(s: &TectonicSnapshot) -> f64 {
        let g = grid::Grid::new(s.height_m.res);
        cut_off(s).iter().zip(&g.weight).filter(|(cut, _)| **cut).map(|(_, &w)| w as f64).sum()
    }

    #[test]
    fn ridges_are_as_long_and_as_broken_as_earths() {
        for seed in [1, 7] {
            let p = TectonicsParams { res: 192, seed, ..Default::default() };
            let (s, plates, _) = generate_with_model(&p);
            let (ridge, faults) = plates.ridges.lengths_km(p.radius_m);
            // Earth: 62,000 km on 361 million km2 of sea, with 44,000 km of transform faults.
            assert!((40_000.0..80_000.0).contains(&ridge), "seed {seed}: {ridge} km of ridge");
            assert!(faults > 0.2 * ridge, "seed {seed}: {faults} km of faults on {ridge} km");
            // The sea floor stands highest where it is made.
            let g = grid::Grid::new(p.res);
            let made = |a: usize| plates.bnodes.iter().any(|b| b.node as usize == a && b.kind == plates::Kind::Ridge);
            let mean = |pick: &dyn Fn(usize) -> bool| {
                let h: Vec<f64> = (0..g.n).filter(|&a| pick(a)).map(|a| s.height_m.data[g.node_sample[a] as usize] as f64).filter(|&h| h < -1500.0).collect();
                h.iter().sum::<f64>() / h.len() as f64
            };
            assert!(mean(&made) > mean(&|_| true) + 800.0);
        }
    }

    #[test]
    fn a_finer_preset_keeps_the_same_ridges() {
        let world = |res: u32| TectonicsParams { res, seed: 3, ..Default::default() };
        let (coarse, plates, _) = generate_with_model(&world(128));
        let fine = generate_finer(&world(256), Normal::of(&coarse, &plates));
        let g = grid::Grid::new(256);
        let mut off: Vec<f32> = (0..g.n)
            .map(|a| (coarse.height_m.sample(g.dir[a]), fine.height_m.data[g.node_sample[a] as usize]))
            .filter(|(c, _)| *c < -2500.0)
            .map(|(c, f)| (c - f).abs())
            .collect();
        off.sort_by(f32::total_cmp);
        let (typical, most) = (off[off.len() / 2], off[off.len() * 95 / 100]);
        assert!(typical < 120.0 && most < 600.0, "off by {typical} m, 95% within {most} m");
    }

    #[test]
    fn inland_seas_fill_as_asked() {
        let world = |inland_seas: f32| generate(&TectonicsParams { inland_seas, ..Default::default() });
        let (none, all) = (world(0.0), world(1.0));
        let (dry, wet) = (cut_off_sea(&none), cut_off_sea(&all));
        assert!(wet > 0.005, "world 1 has inland seas to fill: {wet}");
        assert!(dry < 0.05 * wet, "left {dry} of {wet}");
        assert!((none.land_fraction - all.land_fraction).abs() < 0.005, "the land share holds");
    }

    /// s10 review: the draw differed from grid to grid, so 26 of 41 seas at Normal were dry land
    /// at Ultra.
    #[test]
    fn presets_keep_the_same_inland_seas() {
        let (mut wet, mut lost) = (0.0, 0.0);
        for seed in 1..=3 {
            let world = |res: u32| TectonicsParams { res, seed, inland_seas: 0.5, ..Default::default() };
            let (coarse, plates, _) = generate_with_model(&world(192));
            let fine = generate_finer(&world(320), Normal::of(&coarse, &plates));
            let grid = grid::Grid::new(192);
            for (a, _) in cut_off(&coarse).into_iter().enumerate().filter(|(_, cut)| *cut) {
                wet += grid.weight[a] as f64;
                // Dry by a margin: shores move a little between grids.
                lost += if fine.height_m.sample(grid.dir[a]) > 60.0 { grid.weight[a] as f64 } else { 0.0 };
            }
        }
        assert!(wet > 0.002 && lost < 0.1 * wet, "{lost} of {wet} is dry on the finer grid");
    }

    /// s10: finer presets had open sea where Normal fills a sea in (a strait joined it to the
    /// ocean), or a ring of sea round it (its shores rose over four nodes, whatever their size).
    #[test]
    fn finer_presets_fill_the_same_seas() {
        let (mut filled, mut wet, mut ring) = (0.0, 0.0, 0.0);
        for seed in [1, 3, 50] {
            let world = |res: u32| TectonicsParams { res, seed, inland_seas: 0.0, ..Default::default() };
            let (coarse, plates, _) = generate_with_model(&world(160));
            let fine = generate_finer(&world(480), Normal::of(&coarse, &plates));
            let grid = grid::Grid::new(480);
            for (a, cut) in cut_off(&fine).into_iter().enumerate() {
                let (w, h) = (grid.weight[a] as f64, fine.height_m.data[grid.node_sample[a] as usize]);
                if plates.filled_seas.sample(grid.dir[a]) > 0.6 {
                    filled += w;
                    wet += if h <= 0.0 { w } else { 0.0 };
                }
                ring += if cut { w } else { 0.0 };
            }
        }
        println!("SEAS  filled {filled:.5} wet {wet:.5} ring {ring:.5}");
        assert!(filled > 0.002 && wet < 0.02 * filled && ring < 0.02 * filled, "of {filled}, {wet} is sea and {ring} cut off");
    }

    /// s10: with some seas kept, the draw also kept rings of sea that the rising sea level left
    /// round filled ones (seed 3, near the south pole).
    #[test]
    fn no_sea_rings_a_filled_one() {
        let (mut filled, mut ring) = (0.0, 0.0);
        for seed in 1..=6 {
            let p = TectonicsParams { res: 160, seed, ..Default::default() };
            let (snap, plates, _) = generate_with_model(&p);
            let grid = grid::Grid::new(160);
            let of = |a: usize| plates.filled_seas.data[grid.node_sample[a] as usize] > 0.5;
            let near = grid.nearest_source(&(0..grid.n as u32).filter(|&a| of(a as usize)).collect::<Vec<_>>(), 200e3 / 6371e3);
            for (a, cut) in cut_off(&snap).into_iter().enumerate() {
                let w = grid.weight[a] as f64;
                filled += if of(a) { w } else { 0.0 };
                ring += if cut && near.src[a] != u32::MAX { w } else { 0.0 };
            }
        }
        println!("RING {ring:.5} of {filled:.5}");
        assert!(filled > 0.01 && ring < 0.02 * filled, "{ring} of {filled}");
    }

    #[test]
    fn heights_are_plausible() {
        let s = default_snapshot();
        let (lo, hi) = s.height_m.min_max();
        assert!(s.height_m.data.iter().all(|h| h.is_finite()));
        assert!((4000.0..=9000.0).contains(&hi), "max {hi}");
        assert!((-11_500.0..=-6000.0).contains(&lo), "min {lo}");
        // Typical abyssal depth: median of the sea floor between -3500 and -6000.
        let mut sea: Vec<f32> = s.height_m.data.iter().copied().filter(|&h| h < 0.0).collect();
        sea.sort_by(|a, b| a.total_cmp(b));
        let median = sea[sea.len() / 2];
        assert!((-6000.0..=-3500.0).contains(&median), "median sea floor {median}");
        // Land should not be one flat plain nor all mountains.
        let mut land: Vec<f32> = s.height_m.data.iter().copied().filter(|&h| h > 0.0).collect();
        land.sort_by(|a, b| a.total_cmp(b));
        let p50 = land[land.len() / 2];
        let p99 = land[land.len() * 99 / 100];
        assert!((200.0..=1500.0).contains(&p50), "median land {p50}");
        assert!(p99 > 3000.0, "p99 land {p99}");
    }

    /// Fraction of a plate's samples in its largest connected component.
    fn largest_component_share(res: u32, plate_id: &CubeField<u16>, plate: u16) -> f64 {
        let g = grid::Grid::new(res);
        let id_of = |a: usize| plate_id.data[g.node_sample[a] as usize];
        let mut seen = vec![false; g.n];
        let (mut total, mut largest) = (0usize, 0usize);
        for start in 0..g.n {
            if id_of(start) != plate {
                continue;
            }
            total += 1;
            if seen[start] {
                continue;
            }
            seen[start] = true;
            let mut stack = vec![start];
            let mut size = 0;
            while let Some(a) = stack.pop() {
                size += 1;
                for &b in g.neighbors(a) {
                    let b = b as usize;
                    if !seen[b] && id_of(b) == plate {
                        seen[b] = true;
                        stack.push(b);
                    }
                }
            }
            largest = largest.max(size);
        }
        // `total` counts every node once; components cover the same nodes.
        largest as f64 / total.max(1) as f64
    }

    #[test]
    fn every_plate_is_connected() {
        let s = default_snapshot();
        for id in 0..s.plates.len() as u16 {
            let share = largest_component_share(s.plate_id.res, &s.plate_id, id);
            assert!(share > 0.95, "plate {id}: largest component {share}");
        }
        // And every id used is a real plate.
        assert!(s.plate_id.data.iter().all(|&i| (i as usize) < s.plates.len()));
    }

    #[test]
    fn all_boundary_classes_present() {
        let s = default_snapshot();
        for class in [boundary_class::CONVERGENT, boundary_class::DIVERGENT, boundary_class::TRANSFORM] {
            let n = s.boundary.data.iter().filter(|&&b| b == class).count();
            assert!(n > 20, "class {class}: only {n} samples");
        }
        // Both crust types present.
        assert!(s.crust.data.contains(&0) && s.crust.data.contains(&1));
    }

    #[test]
    fn boundary_classes_present_across_seeds() {
        for seed in 1..=5u64 {
            let s = generate(&TectonicsParams { seed, res: 96, ..Default::default() });
            for class in 1..=3u8 {
                assert!(s.boundary.data.contains(&class), "seed {seed} lacks class {class}");
            }
        }
    }

    #[test]
    fn plates_are_valid_rotations() {
        for pl in &default_snapshot().plates {
            assert!((pl.euler_pole.length() - 1.0).abs() < 1e-9);
            assert!(pl.omega > 0.0 && pl.omega < 0.05);
        }
    }

    #[test]
    fn face_edge_twins_agree() {
        // Samples on a shared cube edge are one place; they must hold identical values.
        let s = default_snapshot();
        let g = grid::Grid::new(s.height_m.res);
        let mut by_node = vec![f32::NAN; g.n];
        for (sample, &node) in g.sample_node.iter().enumerate() {
            let h = s.height_m.data[sample];
            let slot = &mut by_node[node as usize];
            assert!(slot.is_nan() || *slot == h);
            *slot = h;
        }
    }

    /// R3: every discrete coast decision comes from the fixed classification grid, so it
    /// can't differ between Normal and Ultra (`refined_world_keeps_the_canonical_shape`
    /// depends on it).
    #[test]
    fn classification_is_resolution_independent() {
        let a = coast::Classification::build(&TectonicsParams { res: 64, ..Default::default() });
        let b = coast::Classification::build(&TectonicsParams { res: 640, ..Default::default() });
        assert_eq!(a.coast_margin, b.coast_margin);
        let classes = |c: &coast::Classification| c.seaways.iter().map(|s| (s.a, s.b, s.class, s.active_side)).collect::<Vec<_>>();
        assert_eq!(classes(&a), classes(&b));
        // The active share lands near the target (whole seaways are taken, so not exact).
        assert!((a.active_share - 0.25).abs() < 0.1, "active share {}", a.active_share);
    }

    /// s10: strokes on an island the size of Luzon did nothing, because it was too small to be
    /// classified at all.
    #[test]
    fn the_active_brush_works_on_an_island() {
        let at = mask::dir_of(10.0, 40.0);
        let active_near = |brush: bool| {
            let mut p = TectonicsParams { res: 128, active_share: 0.0, ..Default::default() };
            p.conditioning.strict = true;
            p.conditioning.outside_procedural = false;
            p.conditioning.strokes.push(mask::Stroke::new(vec![at], 180.0, mask::StrokeOp::Land));
            if brush {
                p.conditioning.strokes.push(mask::Stroke::new(vec![at], 400.0, mask::StrokeOp::Active));
            }
            let c = coast::Classification::build(&p);
            let km2: f64 = c.landmasses.iter().map(|l| l.area_km2).sum();
            (km2, c.margin_at(at) == coast::margin::ACTIVE)
        };
        assert!(!active_near(false).1);
        let (km2, active) = active_near(true);
        assert!((20_000.0..coast::LANDMASS_MIN_KM2).contains(&km2), "the island has {km2:.0} km²");
        assert!(active);
    }

    #[test]
    fn all_passive_has_no_active_margin() {
        let s = generate(&TectonicsParams { res: 64, active_share: 0.0, ..Default::default() });
        let m = s.margin.as_ref().unwrap();
        assert!(!m.data.contains(&coast::margin::ACTIVE));
        assert!(m.data.contains(&coast::margin::PASSIVE));
    }

    #[test]
    fn active_coasts_get_trenches_and_convergence() {
        let (s, pm, st) = generate_with_model(&TectonicsParams { res: 96, ..Default::default() });
        assert!(s.margin.as_ref().unwrap().data.contains(&coast::margin::ACTIVE));
        let sub = pm.bnodes.iter().filter(|b| b.kind == plates::Kind::Subduction).count();
        assert!(sub > 20, "only {sub} subduction nodes");
        // Every convergent boundary node carries its committed (clamped) rate.
        for b in &pm.bnodes {
            if matches!(b.kind, plates::Kind::Subduction | plates::Kind::Collision) {
                assert!(pm.convergence[b.node as usize] >= 10.0);
            }
        }
        assert!(st.rms_residual_mm_yr.is_finite() && st.wrong_sign_share < 0.4, "{st:?}");
    }

    /// s10 (Matt: "what are these dark lines along the water?"): a trench lies along an active
    /// coast or on the round side of an island arc, never on a bare border in the open ocean.
    #[test]
    fn trenches_stay_at_coasts_and_arcs() {
        for seed in 1..=4 {
            let p = TectonicsParams { res: 96, seed, ..Default::default() };
            let (s, pm, _) = generate_with_model(&p);
            let g = grid::Grid::new(96);
            let cont: Vec<u32> = (0..g.n as u32).filter(|&a| s.crust.data[g.node_sample[a as usize] as usize] == 1).collect();
            let near = g.nearest_source(&cont, std::f32::consts::PI);
            let mut arc = 0;
            for b in pm.bnodes.iter().filter(|b| b.kind == plates::Kind::Subduction) {
                let km = near.dist_rad[b.node as usize] as f64 * p.radius_m / 1000.0;
                match b.arc {
                    Some(_) => arc += 1,
                    None => assert!(b.over_cont && km < 450.0, "seed {seed}: a bare trench {km:.0} km out to sea"),
                }
            }
            for (id, _) in &pm.arcs {
                let land = (0..g.n).filter(|&a| pm.plate_of[a] == *id && s.crust.data[g.node_sample[a] as usize] == 1).count();
                assert_eq!(land, 0, "seed {seed}: an arc on a continent");
            }
            assert!(arc > 10, "seed {seed}: no island arc in the open ocean");
        }
    }

    /// R3.1b gate 1 (tectonic half): with strict coasts the committed height's sign is the
    /// mask's at every node, land ≥ 1 m, sea ≤ −1 m.
    #[test]
    fn strict_coasts_conform_to_the_mask() {
        let mut p = TectonicsParams { res: 64, ..Default::default() };
        p.conditioning.strict = true;
        p.conditioning.islands = false;
        let s = generate(&p);
        let g = grid::Grid::new(64);
        let value = crust::continentalness(&g, &p);
        let cover = mask::land_cover(&g, &p, &value);
        for (a, &c) in cover.iter().enumerate() {
            let h = s.height_m.data[g.node_sample[a] as usize];
            assert_eq!(c > 0.5, h > 0.0, "node {a}: cover {c} h {h}");
            assert!(h >= 1.0 || h <= -1.0, "node {a}: h {h}");
        }
        assert!((s.land_fraction - 0.29).abs() < 0.02, "land fraction {}", s.land_fraction);
        assert!(s.land_cover.is_some());
        // Strokes paint land into the sea and sea into land.
        let sea_dir = (0..g.n).find(|&a| cover[a] < 0.5 && value[a] < value.iter().copied().fold(f32::MAX, f32::min) + 0.3).unwrap();
        p.conditioning.strokes.push(mask::Stroke::new(vec![g.dir[sea_dir]], 600.0, mask::StrokeOp::Land));
        let s2 = generate(&p);
        assert!(s2.height_m.data[g.node_sample[sea_dir] as usize] > 0.0, "painted land stays land");
    }

    /// s07 heightmap gate at the tectonics level: inside a heightmap layer (pin 1) land takes
    /// the imported height exactly, a 6 km import isn't squashed by the soft peak limit, the
    /// coast signs follow the mask, and a flat-sea map leaves the sea floor to bathymetry.
    #[test]
    fn heightmap_layer_sets_land_heights() {
        use mask::{Elevation, Placement, Projection, RasterMask};
        let (w, h) = (64u32, 64u32);
        // Land in the middle columns, rising north → south from grey 0.4 to 1.0; sea grey 0.
        let data: Vec<f32> = (0..w * h).map(|k| if (16..48).contains(&(k % w)) { 0.4 + 0.6 * (k / w) as f32 / 63.0 } else { 0.0 }).collect();
        let e = Elevation { max_m: 6000.0, freedom: 0.0, ..Default::default() };
        let mut m = RasterMask {
            data: std::sync::Arc::new(data),
            w,
            h,
            place: Placement::Patch { center_deg: [0.0, 0.0], km_per_px: 60.0, rotation_deg: 0.0, projection: Projection::Azimuthal },
            adjust: mask::MaskAdjust { threshold: 0.2, invert: false },
            decode: Default::default(),
            channel_used: mask::Channel::Brightness,
            enabled: true,
            name: String::new(),
            source: std::sync::Arc::new(vec![]),
            source_kind: "png".into(),
            step: 1,
            elevation: Some(e),
            heights: None,
            lakes: None,
        };
        m.build_heights();
        let mut p = TectonicsParams { res: 64, ..Default::default() };
        p.conditioning.strict = true;
        p.conditioning.outside_procedural = false;
        p.conditioning.islands = false;
        p.conditioning.masks = vec![std::sync::Arc::new(m.clone())];
        let s = generate(&p);
        let g = grid::Grid::new(64);
        let cover = mask::land_cover(&g, &p, &vec![0.0; g.n]);
        let pin = s.pin.as_ref().expect("pin weights with a heightmap layer");
        let spacing = g.spacing_rad() * p.radius_m;
        let (mut checked, mut top) = (0, 0.0f32);
        for (a, &c) in cover.iter().enumerate() {
            let smp = g.node_sample[a] as usize;
            let hh = s.height_m.data[smp];
            assert_eq!(c > 0.5, hh > 0.0, "coast sign at node {a}");
            if c > 0.5 && pin.data[smp] >= 1.0 {
                let want = m.height_m(g.dir[a], p.radius_m, spacing).unwrap_or(1.0).max(1.0);
                assert!((hh - want).abs() < 1e-2, "node {a}: {hh} vs import {want}");
                checked += 1;
                top = top.max(hh);
            }
        }
        assert!(checked > 20, "only {checked} pinned land nodes");
        assert!(top > 5000.0, "soft limit bypassed: top {top}");
        // Flat-sea map: no sea floor from the import, so sea stays below −1 m (bathymetry).
        assert!(s.height_m.data.iter().zip(&pin.data).all(|(&hh, _)| hh >= 1.0 || hh <= -1.0));
    }

    /// s06 (Matt: "reefs / barrier island chains" around every coast). With strict coasts and
    /// tectonic islands on, land off the mask may only be an island on oceanic crust (arcs,
    /// hotspots), never the continental shelf poking up at the island guard distance.
    #[test]
    fn strict_islands_only_on_oceanic_crust() {
        let mut p = TectonicsParams { res: 96, ..Default::default() };
        p.conditioning.strict = true;
        p.conditioning.islands = true;
        let s = generate(&p);
        let g = grid::Grid::new(96);
        let value = crust::continentalness(&g, &p);
        let cover = mask::land_cover(&g, &p, &value);
        let mut on_shelf = 0;
        for (a, &c) in cover.iter().enumerate() {
            let smp = g.node_sample[a] as usize;
            if c < 0.5 && s.height_m.data[smp] > 0.0 && s.crust.data[smp] != 0 {
                on_shelf += 1;
            }
        }
        assert_eq!(on_shelf, 0, "{on_shelf} off-mask land nodes on continental crust");
        // An erase (sea) stroke over an island leaves open water.
        let island = (0..g.n).find(|&a| cover[a] < 0.5 && s.height_m.data[g.node_sample[a] as usize] > 0.0);
        let a = island.expect("the default seed has an oceanic island to erase");
        p.conditioning.strokes.push(mask::Stroke::new(vec![g.dir[a]], 300.0, mask::StrokeOp::Sea));
        let s2 = generate(&p);
        assert!(s2.height_m.data[g.node_sample[a] as usize] < 0.0, "erased island stays sea");
    }

    /// "One great continent" means one: most of the land hangs together.
    #[test]
    fn a_count_of_one_makes_one_continent() {
        for seed in 1..=8 {
            let p = TectonicsParams { res: 96, seed, land_fraction: 0.32, continent_count_hint: 1, ..Default::default() };
            let t = generate(&p);
            let g = grid::Grid::new(p.res);
            let land: Vec<bool> = (0..g.n).map(|a| t.height_m.data[g.node_sample[a] as usize] > 0.0).collect();
            let (mut seen, mut largest, mut all) = (vec![false; g.n], 0, 0);
            for start in 0..g.n {
                if !land[start] || seen[start] {
                    continue;
                }
                let (mut open, mut size) = (vec![start], 0);
                seen[start] = true;
                while let Some(a) = open.pop() {
                    size += 1;
                    for &b in g.neighbors(a) {
                        let b = b as usize;
                        if land[b] && !seen[b] {
                            seen[b] = true;
                            open.push(b);
                        }
                    }
                }
                all += size;
                largest = largest.max(size);
            }
            println!("seed {seed}: {:.0}% of the land in one piece", 100.0 * largest as f64 / all as f64);
            assert!(largest * 10 > all * 8, "seed {seed}: the largest piece has {largest} of {all}");
        }
    }

    #[test]
    fn scales_with_parameters() {
        let base = TectonicsParams { res: 96, ..Default::default() };
        let lo = generate(&TectonicsParams { mountain_scale: 0.4, ..base.clone() });
        let hi = generate(&TectonicsParams { mountain_scale: 1.6, ..base });
        assert!(hi.height_m.min_max().1 > lo.height_m.min_max().1);
    }
}
