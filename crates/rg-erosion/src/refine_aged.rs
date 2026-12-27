//! Finer presets of land with ages (`docs/design/ages-pipeline.md`, step 3).
//!
//! Normal decides how the crust moved: uplift through time with rebound and spreading, which
//! provinces are closed, where inland seas lie. All of that is smooth over many cells. A finer
//! preset solves the *land* again on its own grid with that same history: it routes its own
//! rivers and gives every cell the exact height at its place on its river (`transient::Walk`).
//! So a finer grid shows more of the same physics instead of noise on top of a blurred map.
//!
//! What a finer grid adds:
//! - its own valleys, ridges and river plains;
//! - bands of hard and soft rock along mountain belts, too narrow for Normal's cells. Rivers
//!   follow the soft ones, which gives ranges their parallel ridges.
//!
//! The heights averaged over about three of Normal's cells are kept, so every preset is the
//! same world.

use rg_geo::DetMath;
use crate::refine::Refined;
use crate::solver::{lithology, priority_flood_fill_to, ErosionParams, Network};
use crate::transient::{corners, crust_holds, hilltop_yr, landslides, plain_fall, under_water, uneven_ground, wear_rims, Given, Walk, STEEPEST_M};
use crate::uplift::smooth_on_sphere;
use glam::DVec3;
use rg_geo::CubeField;
use rg_noise::salt;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{fbm, par_map, ridged, smoothstep};

/// What Normal's solve hands on, per node of its grid.
pub struct AgedLand {
    pub res: u32,
    pub ocean: Vec<bool>,
    /// Land height, m.
    pub height_m: Vec<f32>,
    pub edges_yr: Vec<f64>,
    /// Uplift with rebound and spreading, m/yr, all epochs of a node together.
    pub uplift: Vec<f32>,
    pub softness: Vec<f32>,
    pub start_m: Vec<f32>,
    pub late_yr: Vec<f32>,
    /// How many times faster glaciers made erosion (`transient::glacier_speed`).
    pub ice_speed: Vec<f32>,
    pub grain: Vec<[f32; 4]>,
    pub closed: Vec<bool>,
    /// Water level of inland seas (NaN elsewhere) and the ground without river sediment, m.
    pub inland_sea_m: Vec<f32>,
    pub bare_m: Vec<f32>,
    /// Drawn rivers, from the source to where they end (`by_hand::Raised::lay_rivers`).
    pub rivers: Vec<Vec<DVec3>>,
    pub lakes: Vec<rg_tectonics::by_hand::Lake>,
}

/// Width of the rock bands along belts, m, and how much they change the rock's hardness (in
/// ln K) and the uplift (as a share).
pub const BAND_M: f64 = 38_000.0;
pub const BAND_K: f64 = 0.9;
pub const BAND_UPLIFT: f64 = 0.25;
const RANGES_APART_M: f64 = 90_000.0;
/// How long they run along the belt before they change, m.
const RANGES_LONG_M: f64 = 210_000.0;
/// Height of ranges inside closed provinces above their basins, m.
const RANGE_M: f64 = 1900.0;
/// The same everywhere else: rock varies without a direction.
pub const PATCH_K: f64 = 0.2;
/// See [`bury`].
const BURY_WITHIN_M: f64 = 22_000.0;
const BURY_M: f64 = 30.0;
/// Rounds of "route rivers, then compute heights". Normal's valleys are the first guess. Divides
/// move to where both sides are equally high: after 3 rounds some still stood as walls.
const ROUNDS: u32 = 6;
/// A drop to the other side of a divide that makes it a scarp, m. See [`holds_out`].
const SCARP_M: f64 = 400.0;
/// How far places wander when Normal's heights are read, in its cells (at most; most by half).
const WANDER: f64 = 1.2;

/// Whether strong rock still keeps the rivers below a scarp from taking over the cell at `d` above
/// it. Each round they could take one cell, everywhere along the scarp at once: after 6 rounds
/// ragged edges of plateaus were ruled lines with square corners. Now the scarp gives way in bays
/// and leaves spurs and buttes. `round` counts from 0.
fn holds_out(d: DVec3, round: u32, radius_m: f64, cell_m: f64, seed: u64) -> bool {
    let strong = crate::jitter::roughness_at(d, radius_m, 40_000.0, 2.0 * cell_m, salt(seed, 97));
    strong > 0.1 * round as f64 - 0.3
}

/// Sediment and soil creep level small bumps and dips and leave real hills alone: Earth's lowlands
/// are flat with a few hills, not evenly bumpy. A height `d` above (or below) the land within
/// [`BURY_WITHIN_M`] shrinks to `d²/(d + BURY_M)`: 30 m becomes 15, 300 m becomes 273. Without
/// it our lowlands were 30-40% rougher than Earth's over 11 km. `keep` cells stay as they are.
fn bury(grid: &Grid, h: &mut [f64], keep: &[bool], radius_m: f64) {
    let land: Vec<f64> = keep.iter().map(|&k| !k as u8 as f64).collect();
    let high: Vec<f64> = h.iter().zip(&land).map(|(h, l)| h * l).collect();
    let (high, share) = (smooth_on_sphere(grid, &high, BURY_WITHIN_M, radius_m), smooth_on_sphere(grid, &land, BURY_WITHIN_M, radius_m));
    for i in (0..grid.n).filter(|&i| !keep[i]) {
        let around = high[i] / share[i].max(1e-6);
        let d = h[i] - around;
        // Sediment gathers in low country; high ranges shed it.
        let depth = BURY_M * (1.0 - smoothstep(800.0, 2500.0, around));
        h[i] = (around + d * d.abs() / (d.abs() + depth).max(1e-6)).max(1.0);
    }
}

/// Water one or two cells wide that hangs on a wider lake: it looked like a canal. A lake that is
/// narrow all over (a finger lake) has none.
fn strips(grid: &Grid, wet: &[bool]) -> Vec<usize> {
    let open: Vec<bool> = (0..grid.n).map(|i| wet[i] && grid.neighbors(i).iter().all(|&j| wet[j as usize])).collect();
    let beside_open = |i: usize| open[i] || grid.neighbors(i).iter().any(|&j| open[j as usize]);
    let lake = crate::transient::patches(grid, &mut wet.to_vec(), 1);
    let mut wide = vec![false; lake.iter().max().map_or(0, |&m| m as usize) + 1];
    (0..grid.n).filter(|&i| open[i]).for_each(|i| wide[lake[i] as usize] = true);
    (0..grid.n).filter(|&i| wet[i] && wide[lake[i] as usize] && !beside_open(i)).collect()
}

/// Imported land at the output resolution.
#[derive(Clone, Copy)]
pub struct Import<'a> {
    pub height_m: &'a CubeField<f32>,
    /// The carved copy that guides its rivers (`refine::follow_course`).
    pub course_m: Option<&'a CubeField<f32>>,
    /// Lowest imported ground within each cell (`condition::valley_bed`).
    pub valley_m: Option<&'a CubeField<f32>>,
    /// 1 where the map has a lake of its own.
    pub map_lake: Option<&'a CubeField<u8>>,
    /// The next node down the map's own rivers (`condition::follow_map`).
    pub map_downstream: Option<&'a CubeField<u32>>,
    /// How much the import decides each sample, 0..1.
    pub weight: &'a CubeField<f32>,
}

/// `fine_t`: tectonic heights at the output resolution (they decide the coast). `runoff` is
/// relative (1 = the land mean); `lakes` = (runoff, open-water evaporation − rain), mm/yr.
/// `import`: imported land, already refined; it stays as it is. `on_round(k, of)` as in `solve_history`.
#[allow(clippy::too_many_arguments)]
pub fn refine_aged(c: &AgedLand, fine_t: &CubeField<f32>, runoff: Option<&CubeField<f32>>, lakes: Option<(&CubeField<f32>, &CubeField<f32>)>, import: Option<Import>, radius_m: f64, p: &ErosionParams, on_round: &dyn Fn(u32, u32) -> bool) -> Option<Refined> {
    let (cg, grid) = (Grid::new(c.res), Grid::new(fine_t.res));
    let n = grid.n;
    let a = &p.ages;
    let epochs = c.edges_yr.len() - 1;
    let sphere = 4.0 * std::f64::consts::PI * radius_m * radius_m;
    let cell_m = std::f64::consts::FRAC_PI_2 * radius_m / grid.res as f64;
    let area: Vec<f64> = grid.weight.iter().map(|&w| w as f64 * sphere).collect();
    let mut wet: Vec<f64> = par_map(n, |i| area[i] * runoff.map_or(1.0, |r| r.sample(grid.dir[i]).clamp(0.02, 6.0) as f64));
    // A 2048 grid has 25 million nodes, so an f64 per node costs 200 MB: slow-changing inputs are
    // f32 here, and everything big is dropped as soon as it's done with.
    let node = |f: &CubeField<f32>, i: usize| f.data[grid.node_sample[i] as usize] as f64;
    let t = |i: usize| node(fine_t, i);
    let ocean: Vec<bool> = (0..n).map(|i| t(i) <= 0.0).collect();
    let imported: Option<(Vec<f64>, Vec<f64>)> = import.map(|m| ((0..n).map(|i| node(m.height_m, i)).collect(), (0..n).map(|i| node(m.weight, i).clamp(0.0, 1.0)).collect()));
    let given = imported.as_ref().map(|(height_m, weight)| Given { height_m, weight, walls: &[], sinks: &[] });
    let held: Vec<bool> = (0..n).map(|i| !ocean[i] && given.is_some_and(|g| g.holds(i))).collect();

    // Shares of Normal's four nodes around a node, sea nodes left out. All zero on an island too
    // small for Normal.
    let around_place = |d: DVec3| -> ([usize; 4], [f64; 4]) {
        let (at, [x, y]) = corners(&cg, d);
        let (x, y) = (x as f64, y as f64);
        let at = at.map(|a| a as usize);
        let mut w = [(1.0 - x) * (1.0 - y), x * (1.0 - y), (1.0 - x) * y, x * y];
        for k in 0..4 {
            w[k] = if c.ocean[at[k]] { 0.0 } else { w[k] + 1e-9 };
        }
        let sum: f64 = w.iter().sum();
        (at, if sum > 0.0 { w.map(|v| v / sum) } else { w })
    };
    let around = |i: usize| around_place(grid.dir[i]);
    let read_place = |d: DVec3, f: &dyn Fn(usize) -> f64| -> f64 {
        let (at, w) = around_place(d);
        (0..4).filter(|&k| w[k] > 0.0).map(|k| w[k] * f(at[k])).sum()
    };
    let read = |i: usize, f: &dyn Fn(usize) -> f64| read_place(grid.dir[i], f);

    // Rock bands: noise that is stretched along the belt.
    let s_band = salt(p.seed, 74);
    let band = |d: DVec3, place: f64, k: u32| {
        // Folds bend, split and die out: their place wanders by up to a few widths, and along
        // the belt they change over ~160 km, across it over BAND_M.
        let s = s_band.wrapping_add(k);
        let wander = 90_000.0 * fbm(d, s.wrapping_add(50), radius_m / 260_000.0, 3, 0.55);
        let q = d * (radius_m / 160_000.0) + DVec3::splat((place + wander) / BAND_M / 3f64.sqrt());
        let strong = smoothstep(-0.25, 0.25, fbm(d, s.wrapping_add(60), radius_m / 350_000.0, 2, 0.5));
        (1.8 * fbm(q, s, 1.0, 3, 0.5)).clamp(-1.0, 1.0) * (0.35 + 0.65 * strong)
    };
    let bands: Vec<f32> = par_map(n, |i| {
        if ocean[i] {
            return 0.0;
        }
        let g: [f64; 4] = std::array::from_fn(|k| read(i, &|a| c.grain[a][k] as f64));
        (smoothstep(0.05, 0.5, g[0]) * band(grid.dir[i], g[1], 0) + smoothstep(0.1, 0.7, g[2]) * band(grid.dir[i], g[3], 7)) as f32
    });
    let rock = lithology(&grid, radius_m, &ErosionParams { k: a.k, ..p.clone() });
    let (k, m): (Vec<f64>, Vec<f64>) = par_map(n, |i| {
        if ocean[i] {
            return (a.k, a.m);
        }
        let soft = read(i, &|a| c.softness[a] as f64);
        let patch = crate::jitter::roughness_at(grid.dir[i], radius_m, 80_000.0, 2.0 * cell_m, salt(p.seed, 75));
        let soft = if soft > 0.0 { soft } else { 1.0 };
        let (k, m) = crate::transient::river_law(rock[i] * soft * (PATCH_K * patch - BAND_K * bands[i] as f64).exp_det(), soft, a);
        (k * (1.0 + read(i, &|a| c.ice_speed[a] as f64 - 1.0)), m)
    })
    .into_iter()
    .unzip();
    drop(rock);
    let uplift = |i: usize, out: &mut [f64]| {
        let (at, w) = around(i);
        out.fill(0.0);
        if w.iter().all(|&w| w == 0.0) {
            // An island of its own: as in `history`, it rose over the last 20 Myr.
            for (o, e) in out.iter_mut().zip(c.edges_yr.windows(2)) {
                *o = if e[1] <= 20.0e6 { t(i) / 20.0e6 } else { 0.0 };
            }
            return;
        }
        for q in (0..4).filter(|&q| w[q] > 0.0) {
            for (o, &u) in out.iter_mut().zip(&c.uplift[at[q] * epochs..]) {
                *o += w[q] * u as f64;
            }
        }
        let fold = 1.0 + BAND_UPLIFT * bands[i] as f64;
        out.iter_mut().for_each(|o| *o *= if *o > 0.0 { fold } else { 1.0 });
    };
    let start_m: Vec<f64> = par_map(n, |i| if ocean[i] { 0.0 } else { read(i, &|a| c.start_m[a] as f64) });
    let inside: Vec<f64> = par_map(n, |i| if ocean[i] { 0.0 } else { hilltop_yr(area[i], wet[i], k[i], m[i], a.stream_head_km2) });
    let uneven: Vec<f32> = par_map(n, |i| uneven_ground(grid.dir[i], radius_m, cell_m, p.seed) as f32);

    // Normal's heights, smoothly.
    let mut field = CubeField::<f32>::new(c.res);
    for (s, &a) in field.data.iter_mut().zip(&cg.sample_node) {
        *s = c.height_m[a as usize].max(0.0);
    }
    // Everything that is its own work (divides, scarps, the outlines of closed provinces and
    // inland seas) runs along its grid here and there, or in polygons with sides of two or three
    // cells. So it's all read from the same place beside each node, which wanders by less than
    // one of its cells.
    let coarse_m = std::f64::consts::FRAC_PI_2 * radius_m / c.res as f64;
    let wander = |i: usize| {
        let d = grid.dir[i];
        if held[i] {
            return d;
        }
        let by = |k: u32| crate::jitter::roughness_at(d, radius_m, 5.0 * coarse_m, 2.0 * cell_m, salt(p.seed, 85).wrapping_add(100 * k));
        (d + DVec3::new(by(0), by(1), by(2)) * (WANDER * coarse_m / radius_m)).normalize()
    };
    let normal: Vec<f32> = par_map(n, |i| if ocean[i] { t(i).min(-1.0) as f32 } else { field.sample_smooth(wander(i)).max(1.0) as f32 });

    let mut late: Vec<f64> = par_map(n, |i| if ocean[i] { 0.0 } else { read_place(wander(i), &|a| c.late_yr[a] as f64) });
    // Closed provinces, with an outline that wanders within a Normal cell or two.
    let mut closed: Vec<bool> = par_map(n, |i| !ocean[i] && !held[i] && read_place(wander(i), &|a| c.closed[a] as u8 as f64) > 0.5 + 0.25 * (uneven[i] as f64 / 40.0) - 0.15 * bands[i] as f64);
    for (i, c) in closed.iter_mut().enumerate() {
        *c &= grid.neighbors(i).iter().all(|&j| !ocean[j as usize]);
    }
    // As small as Normal keeps them.
    let smallest = (crate::transient::SMALLEST_PATCH as f64 * (grid.res as f64 / c.res as f64).powi_det(2)) as usize;
    let before = closed.clone();
    crate::transient::patches(&grid, &mut closed, smallest);
    crate::transient::cut_like_around(&grid, &(0..n).map(|i| before[i] && !closed[i]).collect::<Vec<_>>(), &mut late);
    drop(before);
    let mut late: Vec<f32> = late.into_iter().map(|v| v as f32).collect();
    // Inland seas: Normal's outlines, wandering within about one of its cells. (A lake of a single
    // Normal cell keeps its middle, so its basin never drains to the sea.)
    let mut sea_m: Vec<f32> = par_map(n, |i| {
        if ocean[i] || held[i] || closed[i] || read_place(wander(i), &|a| c.inland_sea_m[a].is_finite() as u8 as f64) < 0.5 + 0.35 * (uneven[i] as f64 / 40.0).clamp(-1.0, 1.0) {
            return f32::NAN;
        }
        let (at, w) = around_place(wander(i));
        (0..4).filter(|&k| w[k] > 0.0).map(|k| c.inland_sea_m[at[k]]).fold(f32::NAN, f32::max)
    });
    // Depths from Normal's sea nodes only: outside, `bare_m` is the rock under the sediment, and a
    // rim read from it was dug deep around a dry middle. The roughness is a share of the depth in
    // shallow lakes (in full it dried them out).
    let depth: Vec<f32> = par_map(n, |i| {
        if sea_m[i].is_nan() {
            return 0.0;
        }
        let (at, w) = around_place(wander(i));
        let in_sea = |k: &usize| c.inland_sea_m[at[*k]].is_finite();
        let share: f64 = (0..4).filter(in_sea).map(|k| w[k]).sum();
        let bed: f64 = (0..4).filter(in_sea).map(|k| w[k] * c.bare_m[at[k]] as f64).sum();
        let at_normal = sea_m[i] as f64 - bed / share;
        let at_normal = at_normal.max(1.0);
        (at_normal * (1.0 - (uneven[i] as f64 / (at_normal + 40.0)).min(0.8))) as f32
    });
    // Ground in a province: Normal's, plus the ranges its cells are too coarse for.
    // Sediment lies level between them, so they rise out of flats.
    let octaves = (RANGES_APART_M / (2.0 * cell_m)).log2_det().floor().clamp(1.0, 6.0) as u32 + 1;
    let drawn_lakes = if c.lakes.is_empty() {
        Vec::new()
    } else {
        let sea: Vec<bool> = sea_m.iter().map(|w| w.is_finite()).collect();
        let bed = rg_tectonics::by_hand::lake::Bed { ocean: &ocean, sea: &sea, closed: &closed, held: &held };
        rg_tectonics::by_hand::lake::fill(&grid, &c.lakes, radius_m, &bed, salt(p.seed, crate::by_hand::SHORES))
    };
    let lake_at = crate::by_hand::lake_at(n, &drawn_lakes);
    let rivers = if c.rivers.is_empty() {
        Vec::new()
    } else {
        let inland: Vec<bool> = (0..n).map(|i| closed[i] || sea_m[i].is_finite()).collect();
        let height_m: Vec<f64> = normal.iter().map(|&h| h as f64).collect();
        rg_tectonics::by_hand::river::lay(&grid, &c.rivers, &drawn_lakes, radius_m, &rg_tectonics::by_hand::river::Ground { ocean: &ocean, inland: &inland, held: &held, height_m: &height_m }, salt(p.seed, 90))
    };
    let mut drawn = vec![false; n]; // the bed of a drawn river
    for i in crate::by_hand::channels(&rivers) {
        (drawn[i], closed[i], sea_m[i], late[i]) = (true, false, f32::NAN, 0.0);
    }
    let on_water = |i: usize, next: usize| lake_at[i] > 0 && lake_at[i] == lake_at[next];
    rivers.iter().filter_map(|r| r.first()).for_each(|&c| wet[c as usize] += crate::by_hand::SPRING_M2);
    let ranges_m = |i: usize| {
        // Crests 0.7-1 over most of a range, 0.2-0.5 between them.
        // They run along the belt, like Tibet's: noise without a direction looked like a brain.
        let d = grid.dir[i];
        let across = read(i, &|a| c.grain[a][1] as f64) + 110_000.0 * fbm(d, salt(p.seed, 78), radius_m / 260_000.0, 3, 0.55);
        let q = d * (radius_m / RANGES_LONG_M) + DVec3::splat(across / RANGES_APART_M / 3f64.sqrt());
        let crest = ridged(q, salt(p.seed, 76), 1.0, octaves, 0.7);
        let fold = crest - 0.45 + 0.25 * bands[i] as f64;
        // Some country is mostly basins, some mostly mountains.
        let hilly = 0.45 + 1.1 * smoothstep(-0.3, 0.3, fbm(d, salt(p.seed, 79), radius_m / 500_000.0, 2, 0.5));
        RANGE_M * hilly * (fold.max(0.12 * fold) - 0.08)
    };
    let floor_m = |i: usize| normal[i] as f64 + ranges_m(i);
    // Rivers that came only lately have hardly touched the ranges yet.
    let old_ranges: Vec<f32> = par_map(n, |i| if ocean[i] || closed[i] || late[i] <= 4.0e6 || sea_m[i].is_finite() { 0.0 } else { (smoothstep(4.0e6, 30.0e6, late[i] as f64) * ranges_m(i)) as f32 });
    let mut h: Vec<f64> = par_map(n, |i| if ocean[i] { normal[i] as f64 } else if closed[i] { floor_m(i).max(1.0) } else if sea_m[i].is_finite() { sea_m[i] as f64 } else { normal[i] as f64 });
    wear_rims(&grid, &mut h, &closed, &ocean, a.rim_slope * radius_m);
    if let Some(g) = &given {
        for i in (0..n).filter(|&i| held[i]) {
            h[i] = g.height_m[i];
        }
    }

    let ends: Vec<bool> = (0..n).map(|i| closed[i] || sea_m[i].is_finite()).collect();
    // Where rivers end, and where heights are fixed (rivers cross imported land).
    let base: Vec<bool> = (0..n).map(|i| ocean[i] || ends[i]).collect();
    let fixed: Vec<bool> = (0..n).map(|i| base[i] || held[i]).collect();
    let mut net = Network::new(n);
    net.rho8_seed = p.rho8.then_some(p.seed);
    let mut steer = crate::transient::bends(&grid, &base, radius_m, cell_m, p.seed);
    if let Some(g) = &given {
        let on_import = crate::condition::steering(&grid, radius_m, g.weight, p.seed);
        for i in (0..n).filter(|&i| held[i]) {
            steer[i] = on_import[i];
        }
    }
    net.steer = Some(steer);
    let mut mean = h.clone();
    let mut before: Vec<u32> = Vec::new(); // the receivers of the last round
    for round in 0..ROUNDS {
        if !on_round(round + 1, ROUNDS) {
            return None;
        }
        let base_h: Vec<f64> = (0..n).map(|i| if ends[i] { h[i] } else { 0.0 }).collect();
        let mut ground: Vec<f64> = (0..n).map(|i| if base[i] { h[i] } else { h[i] + uneven[i] as f64 }).collect();
        // Rivers don't take over ground beyond a divide here: Normal has settled that (`capture`).
        // Doing it again, so many metres per cell, moved divides along the grid and left
        // tablelands with the outline of an octagon, 1.5 km high (s12).
        crate::by_hand::sink_lakes(&grid, &drawn_lakes, &mut ground);
        priority_flood_fill_to(&grid, &mut ground, &base, Some(&base_h));
        drop(base_h);
        net.route(&grid, &ground, &ocean);
        if round > 0 {
            let stays: Vec<bool> = par_map(n, |i| {
                let (next, own) = (net.receiver[i] as usize, before[i] as usize);
                !base[i] && next != own && ground[own] < ground[i] && ground[i] - ground[next] > SCARP_M && holds_out(grid.dir[i], round, radius_m, cell_m, p.seed)
            });
            for i in (0..n).filter(|&i| stays[i]) {
                net.receiver[i] = before[i];
            }
        }
        before.clone_from(&net.receiver);
        drop(ground);
        for i in (0..n).filter(|&i| ends[i]) {
            net.receiver[i] = i as u32;
        }
        crate::by_hand::follow_drawn(&grid, &mut net, &rivers, &drawn_lakes, &lake_at);
        net.accumulate(&wet, &ocean);
        let length = |i: usize| ((grid.dir[i] - grid.dir[net.receiver[i] as usize]).length() * radius_m).max(1.0);
        let mut link: Vec<f64> = par_map(n, |i| if fixed[i] || on_water(i, net.receiver[i] as usize) { 0.0 } else { length(i) / (k[i] * net.area[i].powf_det(m[i])) / if drawn[i] { crate::by_hand::CUTS_FASTER } else { 1.0 } });
        // Rims of provinces the rivers reached only lately stand high (see `solve_history`).
        let mut reached = vec![0.0; n];
        let mut rim = vec![false; n];
        for &i in &net.stack {
            let i = i as usize;
            if fixed[i] {
                continue;
            }
            let r = net.receiver[i] as usize;
            rim[i] = late[i] > 0.0 && (rim[r] || late[i] as f64 > reached[r] + link[i]);
            reached[i] = (reached[r] + link[i]).max(late[i] as f64);
            link[i] = reached[i] - reached[r];
        }
        drop(reached);
        let floor = |i: usize, out: &mut Vec<f64>| {
            if ends[i] || held[i] {
                out.resize(epochs + 1, h[i]);
            }
        };
        let (mut bed, mut average, _) = Walk { receiver: &net.receiver, base: &fixed, floor: &floor, link_yr: &link, inside_yr: &inside, edges_yr: &c.edges_yr, uplift: &uplift, start_m: &start_m }.heights(false);
        crate::transient::rims_like_plateaus(&grid, &mut bed, &mut average, &rim, &|i| closed[i] || late[i] > 0.0, radius_m);
        let mut inland: Vec<bool> = (0..n).map(|i| ends[i] && !closed[i]).collect(); // rivers end in an inland sea
        for &i in &net.stack {
            let i = i as usize;
            if fixed[i] {
                continue;
            }
            let r = net.receiver[i] as usize;
            inland[i] = inland[r];
            let slope = if inland[i] { crate::transient::INLAND_PLAIN } else { 1.0 } * a.plain_slope;
            let plain = if ocean[r] { 0.0 } else { h[r] } + if on_water(i, r) { 0.0 } else { plain_fall(slope, if drawn[i] { crate::by_hand::LIKE_LARGER } else { 1.0 } * net.area[i]) * length(i) };
            h[i] = crust_holds(bed[i]).max(plain);
            mean[i] = if lake_at[i] > 0 { h[i] } else { crust_holds(average[i]).max(h[i]) };
        }
        for (i, by) in crate::transient::down_to_shore(&grid, &ocean, &h, &|i| sea_m[i].is_finite().then(|| sea_m[i] as f64)) {
            sea_m[i] -= by as f32;
            h[i] = sea_m[i] as f64;
        }
    }
    for i in (0..n).filter(|&i| ends[i] || held[i]) {
        mean[i] = if sea_m[i].is_finite() { under_water(sea_m[i] as f64 - depth[i] as f64, sea_m[i] as f64) } else { h[i] };
    }

    // How far the river bed lies below the average of its cell.
    let hidden: Vec<f32> = (0..n).map(|i| (mean[i] - h[i]).max(0.0) as f32).collect();
    drop((k, inside, start_m, late, bands));

    // The same world at every preset: what differs from Normal over ~3 of its cells goes.
    // Not judged at the rims of provinces and seas, where the outlines themselves differ.
    let land: Vec<f64> = par_map(n, |i| (!fixed[i] && read_place(wander(i), &|a| (c.closed[a] || c.inland_sea_m[a].is_finite()) as u8 as f64) == 0.0) as u8 as f64);
    let off: Vec<f64> = (0..n).map(|i| land[i] * (mean[i] - normal[i] as f64)).collect();
    let sigma = 1.5 * std::f64::consts::FRAC_PI_2 * radius_m / c.res as f64;
    let (shift, share) = (smooth_on_sphere(&grid, &off, sigma, radius_m), smooth_on_sphere(&grid, &land, sigma, radius_m));
    for i in (0..n).filter(|&i| !fixed[i]) {
        mean[i] = crust_holds(mean[i] - shift[i] / share[i].max(0.3) + old_ranges[i] as f64).max(1.0);
    }
    let water = crate::by_hand::levels(&drawn_lakes, &|i| normal[i] as f64);
    drop((shift, share, off, land, normal, uneven));
    bury(&grid, &mut mean, &fixed, radius_m);
    landslides(&grid, &mut mean, &held, radius_m, STEEPEST_M);
    // Rivers still run downhill: heights are averages, so valleys can take the difference.
    if let Some(g) = &given {
        for i in (0..n).filter(|&i| !ocean[i]) {
            mean[i] += (g.height_m[i] - mean[i]) * g.weight[i];
        }
    }
    let keep: Vec<bool> = (0..n).map(|i| ends[i] || held[i]).collect();
    crate::by_hand::drain_with_lakes(&net, &ocean, &keep, &drawn_lakes, &lake_at, &water, &mut mean);
    let mut h = mean;
    for v in h.iter_mut().zip(&ocean).filter(|(_, o)| !**o).map(|(v, _)| v) {
        *v = v.max(1.0);
    }

    // Lakes and the final rivers, as at Normal.
    // On imported land they see a copy without the drawing's shallow pits, as at Normal.
    let valley: Option<Vec<f64>> = import.and_then(|m| m.valley_m).map(|f| (0..n).map(|i| node(f, i)).collect());
    let mut bed = match &given {
        Some(g) => crate::condition::valley_bed(&grid, &h, valley.as_deref(), &ocean, g.weight),
        None => h.clone(),
    };
    let mut level: Vec<f64> = bed.clone();
    let mut sink = ocean.clone();
    if let Some((ro, ev)) = lakes {
        let (ro, ev): (Vec<f64>, Vec<f64>) = (par_map(n, |i| ro.sample(grid.dir[i]) as f64 * 1e-3), par_map(n, |i| ev.sample(grid.dir[i]) as f64 * 1e-3));
        let lk = crate::lakes::compute(&grid, &bed, &ocean, &ro, &ev, &area);
        for i in (0..n).filter(|&i| !ocean[i]) {
            level[i] = bed[i].max(if lk.level[i].is_nan() { bed[i] } else { lk.level[i] });
            sink[i] = lk.closed_lake[i];
        }
        // The bed of a river that leaves or enters a lake is no part of the lake.
        let wet: Vec<bool> = (0..n).map(|i| !ocean[i] && level[i] > bed[i]).collect();
        for i in strips(&grid, &wet).into_iter().filter(|&i| !held[i] && lake_at[i] == 0) {
            (h[i], bed[i], sink[i]) = (level[i], level[i], false);
        }
    }
    let base_h: Vec<f64> = (0..n).map(|i| if !ocean[i] && level[i] > bed[i] { level[i] } else { 0.0 }).collect();
    let mut f = level.clone();
    priority_flood_fill_to(&grid, &mut f, &sink, Some(&base_h));
    let own = net.receiver.clone();
    let smooth = given.as_ref().map(|g| crate::condition::smooth_part(&h, valley.as_deref(), g.weight));
    if let (Some(steer), Some(g), Some(smooth)) = (&mut net.steer, &given, &smooth) {
        for i in (0..n).filter(|&i| g.weight[i] >= 0.5 && smooth[i] < 0.5) {
            steer[i] = f64::NAN;
        }
    }
    net.route(&grid, &f, &sink);
    for i in (0..n).filter(|&i| !sink[i] && given.as_ref().is_none_or(|g| g.weight[i] < 0.5)) {
        let r = own[i] as usize;
        if r != i && (f[r] < f[i] || sink[r]) {
            net.receiver[i] = r as u32;
        }
    }
    if let (Some(g), Some(smooth), Some(course)) = (&given, &smooth, import.and_then(|m| m.course_m)) {
        // Hollows of the copy fill towards today's lakes and the sea.
        let mut copy: Vec<f64> = (0..n).map(|i| if base_h[i] > 0.0 { level[i] } else if g.weight[i] > 0.0 { node(course, i) } else { f[i] }).collect();
        priority_flood_fill_to(&grid, &mut copy, &sink, Some(&base_h));
        crate::refine::follow_course(&grid, &mut net, &copy, &f, &sink, smooth);
    }
    net.build_stack();
    if let Some(g) = &given {
        crate::condition::follow_map(&grid, &mut net, import.and_then(|m| m.map_downstream), g.weight, &ocean, &sink);
    }
    net.accumulate(&wet, &sink);
    let mut depth: Vec<f64> = (0..n).map(|i| if ocean[i] { 0.0 } else { (level[i] - bed[i].max(h[i])).max(0.0) }).collect();
    crate::condition::add_map_lakes(&grid, import.and_then(|m| m.map_lake), valley.as_deref(), &ocean, &mut h, &mut depth);
    drawn_lakes.iter().for_each(|l| l.dig(&mut h, &mut depth));
    let bed_m = (0..n).map(|i| (h[i] - hidden[i] as f64) as f32).collect();
    Some(Refined { bed_m: Some(bed_m), ..Refined::new(&grid, &h, &depth, &ocean, &net, p) })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A scarp eaten away for all rounds keeps a ragged edge: some places give way at once, some
    /// never. All at the same pace, it became a ruled line.
    #[test]
    fn scarps_give_way_unevenly() {
        let (g, radius) = (Grid::new(1024), 6.371e6);
        let cell_m = std::f64::consts::FRAC_PI_2 * radius / g.res as f64;
        for seed in [1, 27] {
            let some: Vec<usize> = (0..g.n).step_by(97).collect();
            let rounds: Vec<u32> = some.iter().map(|&i| (1..ROUNDS).filter(|&k| !holds_out(g.dir[i], k, radius, cell_m, seed)).count() as u32).collect();
            let share = |f: &dyn Fn(u32) -> bool| rounds.iter().filter(|&&k| f(k)).count() as f64 / rounds.len() as f64;
            let (never, always) = (share(&|k| k == 0), share(&|k| k == ROUNDS - 1));
            assert!((0.1..0.6).contains(&never) && (0.1..0.6).contains(&always), "seed {seed}: {never:.2} never, {always:.2} at once");
        }
    }

    /// Small bumps shrink, a mountain and the kept cells stay.
    #[test]
    fn sediment_buries_bumps_not_hills() {
        let (g, radius) = (Grid::new(128), 6.371e6);
        let keep: Vec<bool> = (0..g.n).map(|i| g.dir[i].z > 0.5).collect();
        let peak = g.nearest_node(DVec3::X);
        let start: Vec<f64> = (0..g.n).map(|i| if i == peak { 3000.0 } else { 200.0 + 10.0 * (i % 3) as f64 }).collect();
        let mut h = start.clone();
        bury(&g, &mut h, &keep, radius);
        let spread = |h: &[f64]| (0..g.n).filter(|&i| g.dir[i].x < 0.0 && !keep[i]).map(|i| (h[i] - 210.0).abs()).sum::<f64>();
        assert!(spread(&h) < 0.5 * spread(&start), "bumps: {:.0} -> {:.0}", spread(&start), spread(&h));
        assert!(h[peak] > 2900.0, "peak {:.0}", h[peak]);
        assert!((0..g.n).all(|i| !keep[i] || h[i] == start[i]), "kept cells moved");
    }

    /// A round lake with a canal: the canal goes. A canal of its own is a narrow lake: it stays.
    #[test]
    fn a_lake_has_no_canals() {
        let g = Grid::new(128);
        let near = |i: usize, at: DVec3, r: f64| (g.dir[i] - at).length() < r;
        let canal = |i: usize, y0: f64, y1: f64, z: f64| g.dir[i].x > 0.0 && (y0..y1).contains(&g.dir[i].y) && (g.dir[i].z - z).abs() < 0.007;
        let wet: Vec<bool> = (0..g.n).map(|i| near(i, DVec3::X, 0.1) || canal(i, 0.05, 0.3, 0.0) || canal(i, 0.05, 0.3, 0.3)).collect();
        let gone = strips(&g, &wet);
        assert!(gone.len() > 10, "{} cells", gone.len());
        assert!(gone.iter().all(|&i| canal(i, 0.08, 0.3, 0.0)), "more than the canal went");
        assert!((0..g.n).filter(|&i| canal(i, 0.13, 0.3, 0.0)).all(|i| gone.contains(&i)), "some of the canal is left");
    }
}
