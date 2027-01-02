//! Land with ages (`docs/design/ages-pipeline.md`, first tried in `proto-ages.md`): heights
//! from an uplift *history* instead of a steady state. `solver.rs` calls it when
//! `ErosionParams::land` is `LandModel::Ages`.
//!
//! For slope exponent n = 1 a change in height travels up a river at speed `K·Q^m`. Let `τ`
//! be the travel time from the coast to a point: the sum of `L / (K·Q^m)` over the river
//! links below it. The point's height today is everything that wave met on its way up:
//!
//! ```text
//! z(x) = ∫₀^τ(x) U( place reached after τ′ , at the moment τ(x) − τ′ ago ) dτ′
//! ```
//!
//! plus the starting surface, if the wave set off before the history begins
//! (`docs/design/clean-sheet-terrain.md` §5.6). Uplift is constant within each epoch, so the
//! integral is a difference of running sums along the path to the sea: no time steps.
//!
//! **Rebound.** Taking rock off a mountain unloads the crust, which floats up by ρc/ρm = 0.85
//! of the thickness removed. It does so over ~100 km, not per valley. So valleys cut at the
//! full rate K while the *average* height of a range falls about 6–7 times slower. That is
//! what lets one K carve young ranges and still leave old ones standing.
//!
//! **Cell means.** The solution gives river beds. A 31 km cell also holds everything between
//! its rivers, and that land hears about a change later, because small streams are slow. So
//! the drawn height is an average over the cell: from its river bed (delay 0) to its hilltops
//! (delay [`Walk::inside_yr`]). Drawing river beds as if they were the land is what covers
//! today's maps with one-cell valleys and leaves no plateau whole.
//!
//! **Spreading.** Thick crust is weak, so high ground stops rising and the crust squeezed in
//! underneath flows sideways: Tibet got wider, not higher. Today's solver only tapers uplift
//! to zero at 7 km (`ErosionParams::elevation_limit_m`), which destroys that rock. Here the
//! part taken off is handed to the surroundings, so belts widen and tops flatten.
//!
//! Left out: lakes outside closed provinces, sediment carried from one place to another
//! (ground that would sink below its river is filled to a river plain's slope), and any change
//! of the river network over time (today's network is used for the whole history).

use rg_tectonics::by_hand::lake::LakeCells;
use rg_geo::DetMath;
use crate::by_hand::Raised;
use crate::solver::{lithology, priority_flood_fill_to, ErosionParams, Network};
use crate::uplift::smooth_on_sphere;
use glam::DVec3;
use rg_geo::{CubeFace, CubeField};
use rg_noise::salt;
use rg_tectonics::grid::Grid;
use rg_tectonics::plates::{Kind, PlateModel};
use rg_tectonics::util::{bell, fbm, fbm01, lerp, par_map, ridged, smoothstep, warp3};
use rg_tectonics::{TectonicSnapshot, TectonicsParams};
use std::cmp::Reverse;
use std::collections::BinaryHeap;

#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct AgeParams {
    /// Erodibility K, m^(1−2m)/yr.
    pub k: f64,
    pub m: f64,
    /// Time since the young mountains stopped rising, Myr. 0 = still rising (Himalaya); the
    /// longer, the lower and rounder.
    pub quiet_myr: f64,
    /// How far young belts reach from their plate border, 1 = Earth-like.
    pub belt_width: f64,
    /// Amount of tablelands and closed high plateaus, 1 = Earth-like, 0 = none.
    pub plateaus: f64,
    /// Epoch edges, million years ago, from 0 (today) to the start of the history.
    pub edges_myr: Vec<f64>,
    /// Share of the removed rock's thickness that comes back up (ρc/ρm = 2800/3300).
    /// 0 = no rebound.
    pub rebound: f64,
    /// Smoothing (Gaussian σ) of the rebound: the width over which the crust bends, km.
    pub flexure_km: f64,
    /// Erodibility of quiet continental interiors relative to mountain belts (1 = the same
    /// rock everywhere): old shields are crystalline and stiff, belts are broken up.
    pub craton_k: f64,
    /// How much lower the river exponent m is on quiet land. Mountain rivers cut bedrock; those of
    /// old continents mostly carry sediment, and their profiles are less curved: small streams are
    /// relatively fast, big rivers slow. So the interior stands high but smooth, and is cut up only
    /// at its edges (southern Africa, the Great Plains).
    pub quiet_m_less: f64,
    /// How much glaciers wear down ground above the snow line of an average ice age
    /// (see [`glacier_speed`]): 1 = as on Earth, 0 = not at all. Worlds saved without this setting
    /// were made without glaciers.
    #[serde(default)]
    pub glacier_cut: f64,
    /// Height at which uplift would stop, m: uplift is cut by the share `height / limit` and
    /// that share is spread over `spread_km` (Gaussian σ). 0 = off.
    pub crust_limit_m: f64,
    pub spread_km: f64,
    /// Background uplift of all land over the whole history, mm/yr.
    pub background_mm_yr: f64,
    /// Uplift total of an old belt at full strength while it was active, m. `relief.rs`
    /// draws these belts already worn down (1300 m); this is the range they were worn from.
    pub old_belt_m: f64,
    /// Draw and unload the cell average instead of the river bed (see the module docs).
    pub cell_mean: bool,
    /// Where streams begin: the drainage area of the smallest one, km² (about 1 km² or less
    /// on Earth). Only used with `cell_mean`.
    pub stream_head_km2: f64,
    /// Rounds of "route rivers, then compute heights".
    pub iterations: u32,
    /// River plains: ground that would lie below its own river is filled with its sediment, to
    /// a slope that falls with the river's size, `plain_slope · (Q / 1000 km²)^-0.4`. So land
    /// between big rivers stands tens of metres above them (one slope for all rivers left
    /// 13-24% of the land flat to within 10 m over 150 km; Earth has almost none).
    pub plain_slope: f64,
    /// High provinces with no way out for water (Tibet, the Altiplano): ground raised at least
    /// this much on average over a range's width can close (0 = every river reaches the sea).
    pub closed_above_m: f64,
    /// Such a province stays closed only while a lake on at most this share of its catchment
    /// can evaporate all its inflow.
    pub closed_lake_share: f64,
    /// Height of tablelands (broad raised blocks such as southern Africa), m, and the longest
    /// time since they began to rise, Myr. Older ones have been worn down again.
    pub table_m: f64,
    pub table_oldest_myr: f64,
    /// Crust this high starts to flow sideways, so closed provinces level off about 1 km above
    /// it (Tibet stands at ~5 km).
    pub closed_soft_m: f64,
    /// Relief inside a closed province: how much higher its ranges stand than the uplift's own
    /// folds (drawn low, because elsewhere rivers deepen them), and the share left of the low
    /// ground between, which sediment fills (no river carries it away).
    pub closed_relief: f64,
    pub closed_basins: f64,
    /// Steepest average fall from a closed province to the valleys outside, m per m: gullies and
    /// landslides wear its rim back (the Himalayan front drops 4-5 km over about 100 km).
    pub rim_slope: f64,
}

impl Default for AgeParams {
    fn default() -> Self {
        Self {
            // Fitted to Earth's land with `craton_k`, `quiet_m_less` and `background_mm_yr`: mean
            // height on seeds 1-6 is 660 m and the median 348 (Earth 654 and 381); on seeds 29-34,
            // 690 and 367. Raised from 4.4e-6 when great collisions came in (see `history`).
            k: 4.8e-6,
            m: 0.45,
            quiet_myr: 0.0,
            belt_width: 1.0,
            plateaus: 1.0,
            edges_myr: vec![0.0, 5.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 60.0, 80.0, 100.0, 130.0, 170.0, 220.0, 280.0, 340.0, 400.0],
            rebound: 2800.0 / 3300.0,
            flexure_km: 100.0,
            craton_k: 0.07,
            quiet_m_less: 0.3,
            glacier_cut: 1.0,
            crust_limit_m: 7000.0,
            spread_km: 200.0,
            background_mm_yr: 0.0015,
            old_belt_m: 3500.0,
            cell_mean: true,
            stream_head_km2: 1.0,
            iterations: 20,
            plain_slope: 1.2e-3,
            closed_above_m: 2090.0,
            closed_lake_share: 0.1,
            table_m: 1540.0,
            table_oldest_myr: 40.0,
            closed_soft_m: 4000.0,
            closed_relief: 1.8,
            closed_basins: 0.25,
            rim_slope: 0.045,
        }
    }
}

/// Uplift through time, per node.
#[derive(Clone)]
pub struct History {
    /// Epoch edges, years ago, ascending from 0.
    pub edges_yr: Vec<f64>,
    /// `uplift[e][node]`, m/yr, for the epoch between `edges_yr[e]` and `edges_yr[e + 1]`.
    pub uplift: Vec<Vec<f32>>,
    /// Land surface when the history starts, m.
    pub start_m: Vec<f64>,
    /// Erodibility relative to K (see [`AgeParams::craton_k`]).
    pub softness: Vec<f64>,
    /// For rock bands along mountain belts (`refine_aged`): `[strength, place]` in young belts,
    /// then in old ones. `place` (m) runs across the belt, so its contours follow the belt.
    pub grain: Vec<[f32; 4]>,
}

/// Where each kind of land is and how old it is, for pictures and statistics.
pub struct Provinces {
    /// Uplift total of active convergent belts (m) and when they started (Myr ago).
    pub young_m: Vec<f64>,
    pub young_start: Vec<f64>,
    /// Old belts: strength 0..1 and when they stopped rising (Myr ago).
    pub old: Vec<f64>,
    pub old_end: Vec<f64>,
    /// Raised blocks (tablelands): strength 0..1 and when they started to rise (Myr ago).
    pub table: Vec<f64>,
    pub table_start: Vec<f64>,
}

/// Where the old, worn mountain belts run, 0 to 1: they rise from [`OLD_BELT_FROM`] on. A pure
/// function of the seed and the place, so that the rocks (`rg_pipeline::rocks`) follow the same belts.
pub fn old_belts(seed: u64, d: DVec3) -> f64 {
    let s = salt(seed, 40);
    ridged(d + warp3(d, s.wrapping_add(9), 1.6, 2) * 0.25, s.wrapping_add(1), 2.3, 3, 0.5)
}

/// Old belts begin at this value of [`old_belts`] and are complete at the second.
pub const OLD_BELT_FROM: [f64; 2] = [0.58, 0.9];

/// The land shapes of `rg_tectonics::relief` turned into uplift through time.
///
/// `relief.rs` keeps its per-node shapes private, so the few formulas needed are copied from
/// `compose` (same constants, same noise streams). What is new is only *when*:
///
/// | Shape | Rises |
/// |---|---|
/// | collision and Andean belts | from 8–60 Myr ago until today |
/// | old belts | over 60 Myr, ending 60–300 Myr ago |
/// | tablelands | over 15 Myr, starting 15–80 Myr ago |
/// | rift valleys and shoulders | over the last 25 Myr |
/// | broad swells and sags | over the last 40 Myr |
/// | islands on oceanic crust | over the last 20 Myr |
/// | ranges of islands on continental crust | over the last 40 Myr |
///
/// Everything else in `relief.rs` (the continent's base height and its general noise) is the
/// surface the history starts from. The ranges of years are assumptions, not measurements.
pub fn history(tp: &TectonicsParams, grid: &Grid, snap: &TectonicSnapshot, pm: &PlateModel, ocean: &[bool], p: &AgeParams) -> (History, Provinces) {
    let n = grid.n;
    let r = tp.radius_m;
    // The author's mountains (`by_hand`) come on top later. Nature's crust doesn't know them: their
    // heights must not count as its uplift, nor new land turn an island into a continent.
    let untouched: Option<Vec<bool>> = snap.untouched_m.as_ref().map(|f| grid.node_sample.iter().map(|&s| f.data[s as usize] <= 0.0).collect());
    let ocean = untouched.as_deref().unwrap_or(ocean);
    let height_m = snap.untouched_m.as_ref().unwrap_or(&snap.height_m);
    let (mscale, rough) = (tp.mountain_scale as f64, tp.roughness as f64);
    let cont: Vec<bool> = par_map(n, |a| snap.crust.data[grid.node_sample[a] as usize] == 1);

    // Distance inside the continental crust's edge, m (0 on oceanic crust).
    let edge: Vec<u32> = (0..n as u32).filter(|&a| !cont[a as usize] && grid.neighbors(a as usize).iter().any(|&b| cont[b as usize])).collect();
    let near_edge = grid.nearest_source(&edge, std::f32::consts::PI);
    let inland = |a: usize| if cont[a] { near_edge.dist_rad[a] as f64 * r } else { 0.0 };

    // Boundary strength, smoothed along the border: relief.rs takes the nearest boundary
    // point's own value, which steps along straight lines between two boundaries.
    assert_eq!(grid.res, tp.res, "the plate model's node numbers belong to its own grid");
    let mut strength = vec![0.0f64; n];
    let mut diving = vec![u16::MAX; n];
    let (mut cc, mut sub, mut rift) = (Vec::new(), Vec::new(), Vec::new());
    for b in &pm.bnodes {
        strength[b.node as usize] = b.strength as f64;
        diving[b.node as usize] = b.sub_plate;
        match b.kind {
            Kind::Collision => cc.push(b.node),
            Kind::Subduction if b.over_cont => sub.push(b.node),
            Kind::Rift => rift.push(b.node),
            _ => {}
        }
    }
    let rad = |m: f64| (m / r) as f32;
    let belt_width = 0.85 * p.belt_width.max(0.1); // on Earth, 5.5% of land stands above 2 km
    let wider = belt_width.max(1.0);
    let near_cc = grid.nearest_source(&cc, rad(1_900_000.0 * wider));
    let near_sub = grid.nearest_source(&sub, rad(1_300_000.0 * wider));
    let near_rift = grid.nearest_source(&rift, rad(600_000.0));
    let spread = |near: &rg_tectonics::grid::Nearest| -> Vec<f64> {
        let v: Vec<f64> = (0..n).map(|a| if near.src[a] == u32::MAX { 0.0 } else { strength[near.src[a] as usize] }).collect();
        smooth_on_sphere(grid, &v, 200_000.0, r)
    };
    let (s_cc, s_sub, s_rift) = (spread(&near_cc), spread(&near_sub), spread(&near_rift));

    // How much of an island each land node lies on: 1 up to Luzon's size, 0 from Sumatra's.
    let island = {
        let mut land: Vec<bool> = ocean.iter().map(|&o| !o).collect();
        let id = patches(grid, &mut land, 1);
        let mut km2 = vec![0.0; id.iter().max().map_or(0, |&m| m as usize) + 1];
        for a in 0..n {
            km2[id[a] as usize] += grid.weight[a] as f64 * 4.0 * std::f64::consts::PI * (r / 1000.0).powi_det(2);
        }
        move |a: usize| 1.0 - smoothstep(120_000.0, 450_000.0, km2[id[a] as usize])
    };
    let sea_nodes: Vec<u32> = (0..n as u32).filter(|&a| ocean[a as usize]).collect();
    let near_sea = grid.nearest_source(&sea_nodes, rad(400_000.0));
    let s_isle = salt(tp.seed, 76);

    // relief.rs's smooth fields, same streams and frequencies.
    let s_reg = salt(tp.seed, 40);
    let (s_det, s_rid) = (salt(tp.seed, 41), salt(tp.seed, 42));
    let oct = ((grid.res as f64).log2_det().floor() as i32 - 3).clamp(3, 6) as u32;
    let regional = grid.coarse(64, |d| fbm(d, s_reg, 2.0, 3, 0.5) as f32);
    let belts = grid.coarse(64, |d| old_belts(tp.seed, d) as f32);
    let band_warp = grid.coarse(64, |d| fbm01(d, s_reg.wrapping_add(2), 5.0, 2) as f32);
    let swell = grid.coarse(64, |d| fbm(d, s_reg.wrapping_add(3), 5.0, 3, 0.5) as f32);
    let plateau_n = grid.coarse(64, |d| fbm(d, s_reg.wrapping_add(5), 3.2, 3, 0.5) as f32);
    let sea: Vec<f64> = (0..n).filter(|&a| !cont[a]).map(|a| grid.lookup(&swell, a) as f64).collect();
    let mean = sea.iter().sum::<f64>() / sea.len().max(1) as f64;
    let sd = (sea.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / sea.len().max(1) as f64).sqrt().max(1e-9);

    // New: ages, from slow noise keyed to position, so an age never jumps inside a belt.
    let s_age = salt(tp.seed, 71);
    let age_noise = |k: u32| grid.coarse(64, move |d| smoothstep(0.25, 0.75, fbm01(d, s_age.wrapping_add(k), 2.0, 2)) as f32);
    let reach_n = age_noise(3);
    let (age_y, age_o, age_t) = (age_noise(0), age_noise(1), age_noise(2));

    // Ordinary worlds find their sea level 1200-1450 m up on this scale. Drawn (strict) coasts
    // never move it, so they get the usual value; without it their old land started 1.2 km too
    // high, and a third of it became closed plateaus with ragged edges.
    let sea_level = if snap.land_cover.is_some() { 1300.0 } else { snap.sea_level_offset_m as f64 };

    // Drawn land has more quiet interior, and the full rate raised its median to 520 m (Earth 381).
    let background_mm_yr = p.background_mm_yr * if snap.land_cover.is_some() { 1.0 / 3.0 } else { 1.0 };

    /// One node's shapes: totals in m, times in Myr ago.
    #[derive(Clone, Copy, Default)]
    struct Shape {
        young: f64,
        young_start: f64,
        old: f64,
        old_total: f64,
        old_end: f64,
        table: f64,
        table_total: f64,
        table_start: f64,
        rift: f64,
        swell: f64,
        island: f64,
        isle: f64,
        start_m: f64,
        grain: [f32; 4],
    }
    let shapes: Vec<Shape> = par_map(n, |a| {
        if ocean[a] {
            return Shape::default();
        }
        let d = grid.dir[a];
        let mut o = Shape {
            young_start: p.quiet_myr + 8.0 + 52.0 * grid.lookup(&age_y, a) as f64,
            old_end: 60.0 + 240.0 * grid.lookup(&age_o, a) as f64,
            table_start: 15.0 + (p.table_oldest_myr - 15.0) * grid.lookup(&age_t, a) as f64,
            ..Shape::default()
        };
        if !cont[a] {
            // Island arcs and hot-spot volcanoes: their tectonic height is their total.
            o.island = (height_m.data[grid.node_sample[a] as usize] as f64).max(1.0);
            return o;
        }
        let e = inland(a);
        let reg = grid.lookup(&regional, a) as f64;
        let bw = 0.8 + 0.4 * grid.lookup(&band_warp, a) as f64;
        // How far the belt reaches from its border, 0 to 1 (Tibet far, the Alps not).
        let reach = grid.lookup(&reach_n, a) as f64;
        let mut positive = 0.0;
        let mut src = u32::MAX;
        let mut from_border = 0.0;
        if near_cc.src[a] != u32::MAX {
            let dist = near_cc.dist_rad[a] as f64 * r * bw / belt_width;
            // Behind the first range the belt bends in arcs of its own. The border of two plates
            // can be straight for 1,000 km, and everything beside it was a copy of that line.
            let bend = 450_000.0 * fbm(d, salt(tp.seed, 94), r / 1_300_000.0, 3, 0.5) * smoothstep(0.0, 400_000.0, dist);
            let dist = (dist + bend).max(0.0);
            let s = s_cc[a] * mscale;
            let w = 0.35 + 0.65 * smoothstep(-100_000.0, 100_000.0, e);
            // A block of thickened crust that ends at a front, with the main range on it. The
            // plate bends down under the load, so a trough lies in front (the Ganges plain).
            // Collisions differ far more than their speeds do: Earth has one Tibet (2.5 million km²
            // above 3.5 km) and many modest belts. With equal belts our worlds had enough land
            // above 2 km, but only 0.6% above 4 km (Earth 1.9).
            let great = smoothstep(0.6, 0.95, reach);
            let s = s * (0.5 + 1.3 * great);
            // Its front wanders, and falls off within 120 km in one place and 500 km in another (the
            // Himalaya, and Tibet's southeast).
            let front = (230_000.0 + 330_000.0 * reach + 600_000.0 * great) * (1.0 + 0.8 * fbm(d, salt(tp.seed, 81), 14.0, 4, 0.6));
            let fall = 60_000.0 + 200_000.0 * smoothstep(-0.1, 0.35, fbm(d, salt(tp.seed, 82), 5.0, 2, 0.5));
            let high = 2700.0 * s * (1.0 - smoothstep(front - fall, front + fall, dist)) + 1800.0 * s * bell(dist, 120_000.0);
            let high = high * ranges_and_blocks(d, dist, great, r, tp.seed);
            o.young += (high - 500.0 * s * bell(dist - front - 150_000.0, 70_000.0)) * w;
            positive += high * w;
            src = near_cc.src[a];
            from_border = near_cc.dist_rad[a] as f64 * r;
        }
        // Only the plate on top is raised, not the one that dives.
        if near_sub.src[a] != u32::MAX && pm.plate_of[a] != diving[near_sub.src[a] as usize] {
            let dist = near_sub.dist_rad[a] as f64 * r * bw / belt_width;
            let s = s_sub[a] * mscale.max(0.3);
            let w = 0.4 + 0.6 * smoothstep(-80_000.0, 80_000.0, e);
            let front = 260_000.0 + 260_000.0 * reach;
            let high = 2300.0 * s * bell(dist - 170_000.0, 90_000.0) + 1700.0 * s * (1.0 - smoothstep(front - 50_000.0, front + 50_000.0, dist));
            o.young += (high - 350.0 * s * bell(dist - front - 130_000.0, 60_000.0)) * w;
            positive += high * w;
            src = near_sub.src[a];
            from_border = near_sub.dist_rad[a] as f64 * r;
        }
        if near_rift.src[a] != u32::MAX {
            let dist = near_rift.dist_rad[a] as f64 * r * bw;
            o.rift = s_rift[a] * (-800.0 * bell(dist, 60_000.0) + 450.0 * bell(dist - 150_000.0, 70_000.0));
        }
        o.old = smoothstep(OLD_BELT_FROM[0], OLD_BELT_FROM[1], grid.lookup(&belts, a) as f64) * smoothstep(0.0, 250_000.0, e);
        // Ridges inside the belts, stretched along strike as in relief.rs.
        let young_w = ((positive - 500.0) / 2200.0).clamp(0.0, 1.0);
        let old_w = (0.5 * o.old * mscale).min(0.7);
        // The old belts' own noise climbs from 0 to 1 over some 600 km (on Earth's radius).
        o.grain = [young_w as f32, (from_border * bw) as f32, (o.old * (1.0 - young_w)) as f32, grid.lookup(&belts, a) * (600_000.0 * r / 6.371e6) as f32];
        let folds = |q: DVec3| rough * 2100.0 * (ridged(q, s_rid, 8.0, oct, 0.6) - 0.32);
        if young_w > 0.02 {
            let c = grid.dir[src as usize];
            o.young += young_w * folds(c + (d - c) * 4.0);
        }
        o.old_total = o.old * p.old_belt_m * mscale + if old_w > 0.02 { old_w * folds(d) } else { 0.0 };
        let craton = smoothstep(500_000.0, 1_400_000.0, e) * (1.0 - young_w.max(old_w));
        o.table = smoothstep(0.12, 0.3, grid.lookup(&plateau_n, a) as f64) * smoothstep(0.0, 300_000.0, e);
        o.table_total = p.plateaus * p.table_m * o.table * (1.0 - 0.5 * craton);
        // The shapes above and below need hundreds of km of land to build up, so islands came out
        // flat: 50-160 m on average, where Earth's of 60-200,000 km² have 330 m and peaks of 1700.
        let isle = island(a);
        if isle > 0.0 {
            let from_sea = if near_sea.src[a] == u32::MAX { 1.0 } else { smoothstep(0.0, 70_000.0, near_sea.dist_rad[a] as f64 * r) };
            let some_higher = 0.7 + 0.7 * smoothstep(0.2, 0.8, fbm01(d, s_isle, 8.0, 2));
            // Waves of ~300 km: with longer ones, whole islands fell into a gap and stayed flat.
            let ranges = 0.6 + 1.8 * ridged(d, s_isle.wrapping_add(1), 20.0, 3, 0.5).powi_det(2);
            o.isle = isle * ISLAND_M * mscale * some_higher * ranges * (0.2 + 0.8 * from_sea) * (1.0 - young_w);
        }
        let ease = smoothstep(0.0, 300_000.0, e);
        o.swell = 500.0 * (grid.lookup(&swell, a) as f64 - mean) / sd * ease;
        let base = -130.0 + (1200.0 + 450.0 * reg + 500.0 * smoothstep(300_000.0, 1_600_000.0, e)) * ease;
        let general = rough * 850.0 * fbm(d, s_det, 12.0, oct, 0.55) * (0.3 + 0.7 * (1.0 - craton))
            + rough * 450.0 * (ridged(d, s_det.wrapping_add(77), 5.0, oct - 1, 0.6) - 0.35) * (1.0 - 0.6 * craton);
        o.start_m = (base - sea_level + general).max(1.0);
        o
    });

    let edges_yr: Vec<f64> = p.edges_myr.iter().map(|m| m * 1.0e6).collect();
    let uplift = (0..edges_yr.len() - 1)
        .map(|e| {
            let (young, old) = (p.edges_myr[e], p.edges_myr[e + 1]);
            // Share of a `total` spread evenly over [from, to] (Myr ago) that falls in this
            // epoch, as a rate in m/yr.
            let rate = |total: f64, from: f64, to: f64| {
                let overlap = (old.min(from) - young.max(to)).max(0.0);
                total * overlap / (from - to).max(1e-9) / ((old - young) * 1.0e6)
            };
            par_map(n, |a| {
                if ocean[a] {
                    return 0.0;
                }
                let s = &shapes[a];
                (rate(s.young, s.young_start, p.quiet_myr)
                    + rate(s.old_total, s.old_end + 60.0, s.old_end)
                    + rate(s.table_total, s.table_start, s.table_start - 15.0)
                    + rate(s.rift, 25.0, 0.0)
                    + rate(s.swell, 40.0, 0.0)
                    + rate(s.island, 20.0, 0.0)
                    + rate(s.isle, 40.0, 0.0)
                    + background_mm_yr * 1.0e-3) as f32
            })
        })
        .collect();
    let col = |f: fn(&Shape) -> f64| shapes.iter().map(f).collect::<Vec<f64>>();
    // 1 in belts and islands, `craton_k` on quiet land, blended evenly in log K.
    let softness = shapes.iter().map(|s| p.craton_k.powf_det(1.0 - (s.young / 1500.0).max(s.old).max(s.island).max(s.isle / 1000.0).clamp(0.0, 1.0))).collect();
    (
        History { edges_yr, uplift, start_m: col(|s| s.start_m), softness, grain: shapes.iter().map(|s| s.grain).collect() },
        Provinces {
            young_m: col(|s| s.young),
            young_start: col(|s| s.young_start),
            old: col(|s| s.old),
            old_end: col(|s| s.old_end),
            table: col(|s| s.table),
            table_start: col(|s| s.table_start),
        },
    )
}

/// How a wide collision belt rises unevenly behind its first range, as a factor: in ranges along
/// the belt with lower ground between, and around old stiff blocks that hardly rise at all (the
/// Tarim, the Qaidam and Sichuan between the ranges of Central Asia). With one even sheet of
/// uplift, 1,500 km of land became the same crumpled ridges from end to end. `dist`: m from the
/// border of the plates; `great`: 1 in the greatest collisions. Their plateaus stand as high as crust
/// can, so their ranges only leave gaps.
fn ranges_and_blocks(d: DVec3, dist: f64, great: f64, r: f64, seed: u64) -> f64 {
    let behind = smoothstep(150_000.0, 400_000.0, dist);
    if behind == 0.0 {
        return 1.0;
    }
    let block = smoothstep(BLOCK_FROM[0], BLOCK_FROM[1], fbm(d, salt(seed, 95), r / 900_000.0, 4, 0.5));
    // Noise that changes over 500 km across the belt and 1,400 km along it: the crust bends too
    // little to keep anything finer.
    let q = d * (r / 1_400_000.0) + DVec3::splat(dist / 500_000.0 / 3f64.sqrt());
    let ranges = (1.45 + 2.4 * fbm(q, salt(seed, 96), 1.0, 2, 0.5)).clamp(0.35, lerp(2.5, 1.2, great));
    1.0 + behind * (ranges * (1.0 - 0.95 * block) - 1.0)
}
/// Where the noise of [`ranges_and_blocks`] begins and ends to make a block: about a third of a belt.
const BLOCK_FROM: [f64; 2] = [0.0, 0.12];

/// What [`solve_history`] returns, per node.
pub struct Transient {
    /// Land height today, m (the ocean keeps the tectonic height): the cell average, or the
    /// river bed without `cell_mean`.
    pub height_m: Vec<f64>,
    /// River bed, m. Always drains to the sea; the cell average need not.
    pub bed_m: Vec<f64>,
    /// Travel time of a change from the coast to here, Myr.
    pub response_myr: Vec<f64>,
    /// Drainage area weighted by runoff, m².
    pub area_m2: Vec<f64>,
    /// Ground held up by `plain_slope` because it would lie below its river.
    pub plain: Vec<bool>,
    /// Mean height change on land in each round, m: shows whether the rivers have settled.
    pub change_m: Vec<f64>,
    /// Closed provinces: water ends here, and so does the rock.
    pub closed: Vec<bool>,
    /// The node each node's river flows to (itself at sea and in closed provinces).
    pub receiver: Vec<u32>,
    /// Uplift including rebound and spreading, `[epoch][node]`, m/yr.
    pub uplift: Vec<Vec<f32>>,
    /// Water level of inland seas (NaN elsewhere), and the ground without river sediment, m.
    pub inland_sea_m: Vec<f64>,
    pub bare_m: Vec<f64>,
    /// How late the sea's rivers reached this ground (see `newly_cut`), years.
    pub late_yr: Vec<f64>,
    /// How many times faster glaciers made erosion (see [`glacier_speed`]).
    pub ice_speed: Vec<f64>,
}

impl Transient {
    /// Take everything at the nodes `which` from `other`.
    pub(crate) fn keep(&mut self, other: &Transient, which: &dyn Fn(usize) -> bool) {
        for i in (0..self.height_m.len()).filter(|&i| which(i)) {
            self.height_m[i] = other.height_m[i];
            self.bed_m[i] = other.bed_m[i];
            self.response_myr[i] = other.response_myr[i];
            self.area_m2[i] = other.area_m2[i];
            self.plain[i] = other.plain[i];
            self.closed[i] = other.closed[i];
            self.receiver[i] = other.receiver[i];
            self.uplift.iter_mut().zip(&other.uplift).for_each(|(u, o)| u[i] = o[i]);
            self.inland_sea_m[i] = other.inland_sea_m[i];
            self.bare_m[i] = other.bare_m[i];
            self.late_yr[i] = other.late_yr[i];
            self.ice_speed[i] = other.ice_speed[i];
        }
    }
}

/// Old bars, dunes and moraines, m: too low to see, but on a plain they decide where a river
/// goes. Without them rivers cross plains along the grid's eight directions.
pub fn uneven_ground(dir: DVec3, radius_m: f64, cell_m: f64, seed: u64) -> f64 {
    40.0 * crate::jitter::roughness_at(dir, radius_m, 400_000.0, 2.0 * cell_m, salt(seed, 73))
}

/// How far each river leaves the straight way down, radians (`Network::steer`): on even slopes
/// rivers would otherwise run along the grid for hundreds of km.
pub fn bends(grid: &Grid, base: &[bool], radius_m: f64, cell_m: f64, seed: u64) -> Vec<f64> {
    par_map(grid.n, |i| if base[i] { f64::NAN } else { 50f64.to_radians() * crate::jitter::roughness_at(grid.dir[i], radius_m, 300_000.0, 2.0 * cell_m, salt(seed, 77)) })
}

/// How much faster erosion gets where glaciers cover the ground, minus one, and from how far below
/// to how far above the snow line of an average ice age that sets in, m. Fitted: on seeds 1, 3 and
/// 50, 0.01-0.03% of the land within 60° of the equator stands above today's snow line, Earth 0.02%
/// (without glaciers 0.3-0.5%).
const ICE_FASTER: f64 = 3.0;
const ICE_FROM_M: f64 = -200.0;
const ICE_FULL_M: f64 = 800.0;
/// With half as much glacier wear, a plateau loses its closed basins only this much higher, m.
const OPENS_LATER_M: f64 = 500.0;

/// How many times faster than rivers alone the ground wears down that stands this far above the
/// snow line of an average ice age, m. On Earth nearly all mountains outside the polar regions end
/// within 1,500 m above today's snow line, however fast they rise (Egholm et al. 2009).
pub fn glacier_speed(above_m: f64, cut: f64) -> f64 {
    1.0 + cut * ICE_FASTER * smoothstep(ICE_FROM_M, ICE_FULL_M, above_m)
}

/// K and the exponent m of a river's speed `K·Q^m`, on ground of this `softness` (`k` already
/// includes it). With one m everywhere, all high ground was cut up: land at 500-1000 m had 500 m of
/// relief within 55 km, where Earth has 260. See [`AgeParams::quiet_m_less`].
pub fn river_law(k: f64, softness: f64, p: &AgeParams) -> (f64, f64) {
    let quiet = if p.craton_k < 1.0 { (softness.ln_det() / p.craton_k.ln_det()).clamp(0.0, 1.0) } else { 0.0 };
    let less = p.quiet_m_less * quiet;
    (k * SAME_SPEED_M2.powf_det(less), p.m - less)
}

/// Time a change needs from a cell's river to its hilltops, years. Upstream area grows with
/// the distance from the divide as l^(1/0.55) (Hack's law), so summing dl / (K·Q^m) from the
/// stream head to the cell's full length gives the cell's own crossing time × this factor.
pub fn hilltop_yr(area: f64, wet: f64, k: f64, m: f64, stream_head_km2: f64) -> f64 {
    let e = 1.0 - m / 0.55;
    let factor = (1.0 - (stream_head_km2 * 1.0e6 / area).min(1.0).powf_det(0.55 * e)) / e;
    factor * area.sqrt() / (k * wet.powf_det(m))
}

/// Rivers this large (m², weighted by runoff) are as fast on quiet land as the usual m makes them.
const SAME_SPEED_M2: f64 = 3.0e10;

/// Slope of a river plain (see [`AgeParams::plain_slope`]); `area` weighted by runoff, m².
pub fn plain_fall(slope: f64, area: f64) -> f64 {
    (slope * (area / 1.0e9).max(0.5).powf_det(-0.4)).max(1.0e-5)
}

/// Inland seas that stand above their own shore, because the ground around them found a lower way
/// out: their cells, and how much lower they must lie. `level` is None outside such seas.
pub(crate) fn down_to_shore(grid: &Grid, ocean: &[bool], h: &[f64], level: &dyn Fn(usize) -> Option<f64>) -> Vec<(usize, f64)> {
    let mut sea: Vec<bool> = (0..grid.n).map(|i| level(i).is_some()).collect();
    let id = patches(grid, &mut sea, 1);
    let mut shore = vec![f64::INFINITY; id.iter().max().map_or(0, |&m| m as usize) + 1];
    for i in (0..grid.n).filter(|&i| sea[i]) {
        for &j in grid.neighbors(i).iter().filter(|&&j| !sea[j as usize] && !ocean[j as usize]) {
            shore[id[i] as usize] = shore[id[i] as usize].min(h[j as usize]);
        }
    }
    (0..grid.n).filter_map(|i| level(i).map(|z| (i, z - shore[id[i] as usize].max(5.0)))).filter(|&(_, by)| by > 0.0).collect()
}

/// The bed of an inland sea, m: below its water, in the same order as the real `ground`, but
/// above the ocean's level, because a height above 0 is what makes a cell land. (Stored flat at
/// the water level, the final lake step found no hollow there and the sea dried up.)
pub(crate) fn under_water(ground: f64, level: f64) -> f64 {
    let depth = (level - ground).max(0.0);
    level - (level - 1.0) * depth / (depth + level)
}

/// From a river cell to the next one, m.
pub(crate) const LEAST_FALL_M: f64 = 0.2;

/// Lower river cells until every cell drains into the next one downstream. `h` holds cell
/// averages, which can rise along a river even though its bed falls; the bed is lower still,
/// so this never digs below it. `closed` cells are the end of their rivers.
pub(crate) fn drain_along(net_stack: &[u32], receiver: &[u32], ocean: &[bool], closed: &[bool], h: &mut [f64]) {
    for &i in net_stack.iter().rev() {
        let i = i as usize;
        let r = receiver[i] as usize;
        if r != i && !ocean[r] && !closed[r] {
            h[r] = h[r].min(h[i] - LEAST_FALL_M);
        }
    }
}

/// Land whose height is decided elsewhere (an imported heightmap), per node.
#[derive(Clone, Copy)]
pub struct Given<'a> {
    pub height_m: &'a [f64],
    /// 1 = the import decides, 0 = the solver does, between = the import's soft edge.
    pub weight: &'a [f64],
    /// Held ground that no river crosses: other river basins, solved before. Empty = none.
    pub walls: &'a [bool],
    /// Held ground where rivers end: inland seas (`height_m` is their water) and closed plateaus.
    pub sinks: &'a [bool],
}

impl Given<'_> {
    /// The import alone decides this node: rivers cross it, but it never changes.
    pub(crate) fn holds(&self, i: usize) -> bool {
        self.weight[i] > 0.99
    }
}

/// Land heights from an uplift history. `runoff` is relative (1 = the land mean).
/// `net_evap` is open-water evaporation minus rain in the same unit; without it no basin can
/// close. `ep` gives the rock-strength pattern and the Rho8 seed, so both match today's solver.
/// `ice_line_m`: the snow line of an average ice age (see [`glacier_speed`]); None = no glaciers.
/// `raised`: the author's own mountains; `hist` is the crust without them.
/// `on_round(k, of)` is called as each round starts; `false` cancels (`None`).
#[allow(clippy::too_many_arguments)]
pub fn solve_history(grid: &Grid, radius_m: f64, tectonic_h: &[f64], ocean: &[bool], hist: &History, runoff: Option<&[f64]>, net_evap: Option<&[f64]>, ice_line_m: Option<&[f64]>, ep: &ErosionParams, p: &AgeParams, given: Option<Given>, mut raised: Option<Raised>, on_round: &dyn Fn(u32, u32) -> bool) -> Option<Transient> {
    let n = grid.n;
    let held: Vec<bool> = (0..n).map(|i| !ocean[i] && given.is_some_and(|g| g.holds(i))).collect();
    let wall = |i: usize| !ocean[i] && given.is_some_and(|g| g.walls.get(i) == Some(&true));
    let sink = |i: usize| given.is_some_and(|g| g.sinks.get(i) == Some(&true));
    let (rock_k, m): (Vec<f64>, Vec<f64>) = lithology(grid, radius_m, &ErosionParams { k: p.k, ..ep.clone() }).iter().zip(&hist.softness).map(|(k, &s)| river_law(k * s, s, p)).unzip();
    let area: Vec<f64> = grid.weight.iter().map(|&w| w as f64 * 4.0 * std::f64::consts::PI * radius_m * radius_m).collect();
    let mut wet: Vec<f64> = (0..n).map(|i| area[i] * runoff.map_or(1.0, |r| r[i])).collect();
    let rivers: Vec<Vec<u32>> = raised.as_ref().map(|r| r.rivers.clone()).unwrap_or_default();
    let lakes: Vec<LakeCells> = raised.as_ref().map(|r| r.lakes.clone()).unwrap_or_default();
    let lake_at = crate::by_hand::lake_at(n, &lakes);
    let on_water = |i: usize, next: usize| lake_at[i] > 0 && lake_at[i] == lake_at[next];
    rivers.iter().filter_map(|r| r.first()).for_each(|&c| wet[c as usize] += crate::by_hand::SPRING_M2);
    let epochs = hist.uplift.len();
    let dt: Vec<f64> = hist.edges_yr.windows(2).map(|w| w[1] - w[0]).collect();
    // The crust with the author's mountains in it. `hist` stays the one without: what is drawn rises
    // as it was asked to, and doesn't spread into the land around.
    let with_drawn: Option<History> = raised.as_ref().map(|r| {
        let mut h = hist.clone();
        r.add_to(&mut h.uplift, 1.0);
        h
    });
    let crust = with_drawn.as_ref().unwrap_or(hist);

    // First guess: everything the history ever raised, with no erosion.
    let mut h: Vec<f64> = (0..n)
        .map(|i| if ocean[i] { tectonic_h[i].min(-1.0) } else { (hist.start_m[i] + (0..epochs).map(|e| crust.uplift[e][i] as f64 * dt[e]).sum::<f64>()).max(1.0) })
        .collect();
    if let Some(g) = &given {
        for i in (0..n).filter(|&i| held[i]) {
            h[i] = g.height_m[i];
        }
    }
    let mut net = Network::new(n);
    net.rho8_seed = ep.rho8.then_some(ep.seed);
    net.steer = Some(bends(grid, ocean, radius_m, std::f64::consts::FRAC_PI_2 * radius_m / grid.res as f64, ep.seed));
    let mut total = crust.uplift.clone(); // tectonic uplift + rebound
    let mut rebound = vec![vec![0.0f32; n]; epochs];
    let bend = (p.rebound > 0.0).then(|| Bend::new(grid, p.flexure_km * 1.0e3, radius_m));
    let spread = (p.crust_limit_m > 0.0).then(|| Bend::new(grid, p.spread_km * 1.0e3, radius_m));
    let land: Vec<u32> = (0..n as u32).filter(|&i| !ocean[i as usize]).collect();
    let lifted = bend.as_ref().map(|b| b.over(grid, land.clone()));
    let given_to = spread.as_ref().map(|b| b.over(grid, land.clone()));
    let history_wanted = bend.is_some() || spread.is_some();
    let (mut change_m, mut plain, mut response) = (Vec::new(), vec![false; n], vec![0.0; n]);
    let rock_inside: Vec<f64> = (0..n).map(|i| if ocean[i] || !p.cell_mean { 0.0 } else { hilltop_yr(area[i], wet[i], rock_k[i], m[i], p.stream_head_km2) }).collect();
    // Glaciers make rivers and slopes answer this many times faster.
    let ice_line_m = ice_line_m.filter(|_| p.glacier_cut > 0.0);
    let (mut ice_speed, mut k, mut inside) = (vec![1.0; n], rock_k.clone(), rock_inside.clone());
    let mut mean_h = h.clone();
    // How unevenly valleys eat into high ground, about -0.5 to 0.5, over some 200 km.
    let front: Vec<f32> = par_map(n, |i| fbm(grid.dir[i], salt(ep.seed, 72), 30.0, 3, 0.5) as f32);
    // How unevenly rivers eat back into high ground elsewhere, down to the size of a cell.
    let cell_m = std::f64::consts::FRAC_PI_2 * radius_m / grid.res as f64;
    let rock: Vec<f32> = par_map(n, |i| {
        let patches = crate::jitter::roughness_at(grid.dir[i], radius_m, ROCK_M, cell_m, salt(ep.seed, 84));
        let cell = 2.0 * crate::jitter::unit_hash(salt(ep.seed, 87) as u64, i as u64) - 1.0;
        (UNEVEN_ROCK * patches + UNEVEN_CELLS * cell) as f32
    });
    let provinces = (net_evap.is_some() && p.closed_above_m > 0.0 && p.plateaus > 0.0).then(|| {
        let Some(r) = &raised else { return Provinced::new(grid, ocean, hist, &dt, p, radius_m, &front) };
        let mut h = hist.clone();
        r.add_plateaus_to(&mut h.uplift);
        let mut provinces = Provinced::new(grid, ocean, &h, &dt, p, radius_m, &front);
        r.drains().for_each(|i| provinces.inside[i] = false);
        provinces
    });
    let mut wet_out = vec![false; n]; // left a province because it was too wet to stay closed
    let mut drawn = vec![false; n]; // the bed of a drawn river
    for i in crate::by_hand::channels(&rivers) {
        (drawn[i], wet_out[i]) = (true, true);
    }
    let fall_area = |i: usize, area: f64| if drawn[i] { crate::by_hand::LIKE_LARGER * area } else { area };
    let mut iced = vec![false; n]; // left a province because ice flows out of it
    let mut to_sea = vec![false; n]; // its river ended in the sea in the last round
    let mut closed = vec![false; n];
    // Travel time from the sea by today's rivers, without the late start below.
    let mut river_yr = vec![0.0; n];
    // How late the sea's rivers reached a cell of a province, 0 (at once) to 1 (only today).
    let mut newly_cut = vec![0.0; n];
    let land_area: f64 = (0..n).filter(|&i| !ocean[i]).map(|i| area[i]).sum::<f64>().max(1.0);
    // Sinking ground too dry to overflow keeps an inland sea or salt flat (Caspian, Chad): its
    // water level, else NaN. Decided once, when the rivers have roughly settled.
    let mut inland_sea = vec![f64::NAN; n];
    let mut sea_bed = vec![f64::NAN; n]; // the ground below that water
    let mut sag = vec![0.0; n];
    let mut late_yr = vec![0.0; n];
    let uneven: Vec<f64> = par_map(n, |i| uneven_ground(grid.dir[i], radius_m, cell_m, ep.seed));
    for round in 0..p.iterations {
        if !on_round(round + 1, p.iterations) {
            return None;
        }
        // The first round has no heights yet, only everything that was ever raised.
        if let Some(line) = ice_line_m.filter(|_| round > 0) {
            for i in (0..n).filter(|&i| !ocean[i] && !held[i]) {
                // Halfway from the last round's, so that height and speed settle.
                ice_speed[i] = 0.5 * (ice_speed[i] + glacier_speed(mean_h[i] - line[i], p.glacier_cut));
                (k[i], inside[i]) = (rock_k[i] * ice_speed[i], rock_inside[i] / ice_speed[i]);
                // Lakes on a dry plateau evaporate, but ice flows out over its rim.
                let opens = line[i] + OPENS_LATER_M * (1.0 / p.glacier_cut - 1.0).max(0.0);
                iced[i] |= provinces.as_ref().is_some_and(|pv| pv.inside[i]) && mean_h[i] > opens;
                wet_out[i] |= iced[i];
            }
        }
        if let Some(pv) = &provinces {
            // Years per metre for a river with only the cell's own rain.
            // Some valleys eat into a plateau much faster than others.
            let own_yr = |i: usize| (UNEVEN_CUT * front[i] as f64).exp_det() / (k[i] * wet[i].powf_det(m[i]));
            // The first round has no response times yet: every river reaches the sea.
            let arrives = if round == 0 { vec![0.0; n] } else { pv.cut_arrives(grid, &|i| pv.inside[i] && !wet_out[i], &|i| !iced[i] || to_sea[i], &river_yr, &own_yr, radius_m) };
            for i in 0..n {
                closed[i] = pv.inside[i] && !held[i] && arrives[i].is_infinite();
                newly_cut[i] = if pv.inside[i] && !wet_out[i] && !held[i] && !closed[i] { arrives[i] / pv.age_yr[i].max(1.0) } else { 0.0 };
            }
            for i in 0..n {
                closed[i] &= !wet_out[i];
            }
        }
        // Rivers have only just reached these edges of provinces, so they may stand as cliffs.
        let fresh: Vec<bool> = (0..n).map(|i| newly_cut[i] > 0.0 || provinces.as_ref().is_some_and(|pv| pv.inside[i])).collect();
        // Years a stream with only the cell's own rain takes over `m` metres of cell `i`.
        let own_yr = |i: usize, far_m: f64| far_m / (k[i] * wet[i].powf_det(m[i])) * (rock[i] as f64).exp_det();
        // What a stream there stands above one `far_m` away whose slopes answer after `t` years, m.
        let most_rise = |i: usize, far_m: f64, t: f64, yr: f64| {
            let raised: f64 = (0..epochs).map(|e| total[e][i].max(0.0) as f64 * ((t + yr).min(hist.edges_yr[e + 1]) - t.max(hist.edges_yr[e])).max(0.0)).sum();
            let first = hist.edges_yr[epochs];
            let start = if t < first && t + yr >= first { hist.start_m[i] } else { 0.0 };
            (raised + start).max(plain_fall(p.plain_slope, wet[i]) * far_m)
        };
        // A province too wet to stay closed drains to the sea, which can add water to the next.
        let patch = loop {
            let before = closed.clone();
            let patch = patches(grid, &mut closed, SMALLEST_PATCH);
            cut_like_around(grid, &(0..n).map(|i| before[i] && !closed[i]).collect::<Vec<_>>(), &mut newly_cut);
            let ends = |i: usize| closed[i] || inland_sea[i].is_finite() || wall(i) || sink(i);
            let base: Vec<bool> = (0..n).map(|i| ocean[i] || ends(i)).collect();
            let base_h: Vec<f64> = (0..n).map(|i| if wall(i) { WALL_M } else if ends(i) { h[i] } else { 0.0 }).collect();
            let mut ground: Vec<f64> = (0..n).map(|i| if ocean[i] { h[i].max(0.0) } else if wall(i) { WALL_M } else { h[i] }).collect();
            if round > 0 {
                capture(grid, radius_m, &mut ground, &river_yr, &|i| base[i] || held[i] || fresh[i], &own_yr, &most_rise);
            }
            for i in (0..n).filter(|&i| !base[i]) {
                ground[i] += uneven[i];
            }
            crate::by_hand::sink_lakes(grid, &lakes, &mut ground);
            priority_flood_fill_to(grid, &mut ground, &base, Some(&base_h));
            net.route(grid, &ground, ocean);
            for i in (0..n).filter(|&i| ends(i)) {
                net.receiver[i] = i as u32;
            }
            crate::by_hand::follow_drawn(grid, &mut net, &rivers, &lakes, &lake_at);
            net.accumulate(&wet, ocean);
            let mut catchment = area.clone(); // plain area; `net.area` is weighted by runoff
            for &i in net.stack.iter().rev() {
                let r = net.receiver[i as usize] as usize;
                if r != i as usize {
                    catchment[r] += catchment[i as usize];
                }
            }
            let count = patch.iter().max().map_or(0, |&m| m as usize) + 1;
            let (mut inflow, mut evaporates) = (vec![0.0; count], vec![0.0; count]);
            for i in (0..n).filter(|&i| closed[i]) {
                inflow[patch[i] as usize] += net.area[i];
                evaporates[patch[i] as usize] += net_evap.map_or(0.0, |e| e[i].max(0.0)) * p.closed_lake_share * catchment[i];
            }
            let wet_ones: Vec<usize> = (0..n).filter(|&i| closed[i] && inflow[patch[i] as usize] > evaporates[patch[i] as usize]).collect();
            if wet_ones.is_empty() {
                break patch;
            }
            for i in wet_ones {
                (closed[i], wet_out[i]) = (false, true);
            }
        };
        let length: Vec<f64> = (0..n).map(|i| ((grid.dir[i] - grid.dir[net.receiver[i] as usize]).length() * radius_m).max(1.0)).collect();
        let mut link: Vec<f64> = (0..n).map(|i| if ocean[i] || on_water(i, net.receiver[i] as usize) { 0.0 } else { length[i] / (k[i] * net.area[i].powf_det(m[i])) / if drawn[i] { crate::by_hand::CUTS_FASTER } else { 1.0 } }).collect();
        // Ground the sea's rivers reached only lately still stands about as high as if they had
        // not (uplift at a steady rate began twice its mean age ago). So a province's edge climbs
        // to its rim instead of ending in a cliff.
        let mut reached_yr = vec![0.0; n];
        let mut rim = vec![false; n];
        for &i in &net.stack {
            let i = i as usize;
            let rcv = net.receiver[i] as usize;
            to_sea[i] = ocean[i] || (rcv != i && to_sea[rcv]);
            if wall(i) {
                river_yr[i] = NEVER_YR;
                continue;
            }
            if ocean[i] || closed[i] || inland_sea[i].is_finite() || sink(i) {
                river_yr[i] = 0.0;
                // Finer presets open some of this ground: rivers would have come later than anywhere.
                late_yr[i] = provinces.as_ref().filter(|_| closed[i]).map_or(0.0, |pv| 2.0 * pv.age_yr[i]);
                continue;
            }
            let late = provinces.as_ref().map_or(0.0, |pv| 2.0 * pv.age_yr[i] * newly_cut[i] * newly_cut[i]);
            late_yr[i] = late;
            river_yr[i] = link[i] + if ocean[rcv] { 0.0 } else { river_yr[rcv] };
            if held[i] {
                continue; // rivers above it answer to its fixed height, not to the sea
            }
            rim[i] = newly_cut[i] > 0.0 && (rim[rcv] || late > reached_yr[rcv] + link[i]);
            reached_yr[i] = (reached_yr[rcv] + link[i]).max(if newly_cut[i] > 0.0 { late } else { 0.0 });
            link[i] = reached_yr[i] - reached_yr[rcv];
        }
        let last = round + 1 == p.iterations;
        let base: Vec<bool> = (0..n).map(|i| ocean[i] || held[i] || closed[i] || inland_sea[i].is_finite()).collect();
        // A closed province's ground at each epoch edge: no rock leaves, so it is what was raised
        // there, levelled within the province by its own sediment.
        let mut floors: Vec<Vec<f64>> = vec![Vec::new(); n];
        if let Some(pv) = provinces.as_ref().filter(|_| closed.contains(&true)) {
            let lv = pv.leveller(grid, &closed, &patch, &area, p);
            // Raised ground at each epoch edge, today first.
            let mut raised = vec![lv.nodes.iter().map(|&i| hist.start_m[i as usize]).collect::<Vec<f64>>()];
            for e in (0..epochs).rev() {
                let before = &raised[raised.len() - 1];
                raised.push(lv.nodes.iter().zip(before).map(|(&i, h)| h + total[e][i as usize] as f64 * dt[e]).collect());
            }
            raised.reverse();
            let levels = run_blocks(raised.len(), &|e| lv.level(&raised[e]));
            for (k, &i) in lv.nodes.iter().enumerate() {
                floors[i as usize] = levels.iter().map(|l| l[k]).collect();
            }
        }
        for i in (0..n).filter(|&i| !closed[i] && inland_sea[i].is_finite()) {
            floors[i] = vec![inland_sea[i]; epochs + 1];
        }
        if let Some(g) = &given {
            for i in (0..n).filter(|&i| held[i]) {
                floors[i] = vec![g.height_m[i]; epochs + 1];
            }
        }
        let floor = |i: usize, out: &mut Vec<f64>| out.extend_from_slice(&floors[i]);
        let uplift = |i: usize, out: &mut [f64]| out.iter_mut().zip(&total).for_each(|(o, t)| *o = t[i] as f64);
        let walk = Walk { receiver: &net.receiver, base: &base, floor: &floor, link_yr: &link, inside_yr: &inside, edges_yr: &hist.edges_yr, uplift: &uplift, start_m: &hist.start_m };
        let (mut z, mut mean, mut past) = walk.heights(history_wanted && !last);

        for i in (0..n).filter(|&i| closed[i]) {
            (z[i], mean[i]) = (floors[i][0], floors[i][0]);
            if let Some(past) = &mut past {
                for e in 0..epochs {
                    past.height[e][i] = (0.5 * (floors[i][e] + floors[i][e + 1])) as f32;
                }
            }
        }
        // Imported ground: as high as drawn all along, so it lost whatever was raised there.
        for i in (0..n).filter(|&i| held[i]) {
            (z[i], mean[i]) = (floors[i][0], floors[i][0]);
            if let Some(past) = &mut past {
                let raised = |e: usize| (crust.uplift[e][i] as f64 * dt[e]).max(0.0);
                // Another river basin lost only what doesn't stand there today.
                let lost = if wall(i) || sink(i) { (1.0 - z[i] / (0..epochs).map(raised).sum::<f64>().max(z[i]).max(1.0)).max(0.0) } else { 1.0 };
                for e in 0..epochs {
                    past.height[e][i] = floors[i][0] as f32;
                    past.eroded[e][i] = (raised(e) * lost) as f32;
                }
            }
        }

        // Crust can't hold up more than about 6.5 km over a whole cell (Earth's highest 30 km
        // averages); without this, ground just outside a closed province's rim reached 9.6 km.
        // It keeps the order of heights, so rivers still run downhill.
        for i in (0..n).filter(|&i| !ocean[i] && !closed[i] && !held[i]) {
            (z[i], mean[i]) = (crust_holds(z[i]), crust_holds(mean[i]));
        }

        rims_like_plateaus(grid, &mut z, &mut mean, &rim, &|i| closed[i] || newly_cut[i] > 0.0, radius_m);

        // Receivers first, so the plain rule can lean on the finished height below.
        let mut change = 0.0;
        let mut inland = vec![false; n]; // rivers here end in an inland sea
        for &i in &net.stack {
            let i = i as usize;
            if ocean[i] {
                continue;
            }
            let rcv = net.receiver[i] as usize;
            if held[i] {
                (h[i], mean_h[i], response[i], plain[i]) = (z[i], z[i], 0.0, false);
                continue;
            }
            if !closed[i] && inland_sea[i].is_finite() {
                (h[i], mean_h[i], response[i], plain[i]) = (inland_sea[i], inland_sea[i], 0.0, true);
                inland[i] = true;
                continue;
            }
            if closed[i] {
                change += (z[i] - h[i]).abs() * area[i];
                (h[i], mean_h[i], response[i], plain[i]) = (z[i].max(1.0), z[i].max(1.0), 0.0, false);
                continue;
            }
            inland[i] = inland[rcv];
            let slope = if inland[i] { INLAND_PLAIN } else { 1.0 } * p.plain_slope;
            let floor = if ocean[rcv] { 0.0 } else { h[rcv] } + if on_water(i, rcv) { 0.0 } else { plain_fall(slope, fall_area(i, net.area[i])) * length[i] };
            plain[i] = z[i] <= floor;
            sag[i] = (floor - z[i]).max(0.0);
            let new = z[i].max(floor);
            change += (new - h[i]).abs() * area[i];
            h[i] = new;
            mean_h[i] = if lake_at[i] > 0 { new } else { mean[i].max(new) };
            response[i] = link[i] * 1.0e-6 + if ocean[rcv] { 0.0 } else { response[rcv] };
        }
        wear_rims(grid, &mut mean_h, &closed, ocean, p.rim_slope * radius_m);
        for i in (0..n).filter(|&i| closed[i]) {
            h[i] = mean_h[i];
        }
        for (i, by) in down_to_shore(grid, ocean, &h, &|i| (!closed[i] && !held[i] && inland_sea[i].is_finite()).then(|| inland_sea[i])) {
            inland_sea[i] -= by;
            sea_bed[i] -= by;
            (h[i], mean_h[i]) = (inland_sea[i], inland_sea[i]);
        }
        change_m.push(change / land_area);
        // Basins change once their rivers end inland. One whose lake now spills over, or covers too
        // much of it, drains to the sea after all: a spilling lake cuts its outlet down.
        if let (Some(runoff), Some(net_evap)) = (runoff, net_evap)
            && (round + 1 == p.iterations * 5 / 8 || round + 1 == p.iterations * 3 / 4)
        {
            let ground: Vec<f64> = (0..n).map(|i| if ocean[i] { 0.0 } else if !closed[i] && !held[i] && inland_sea[i].is_finite() { under_water(sea_bed[i], inland_sea[i]) } else { mean_h[i] }).collect();
            let lakes = crate::lakes::compute(grid, &ground, ocean, runoff, net_evap, &area);
            let (mut water, mut catchment) = (vec![0u32; n], vec![0u32; n]);
            for i in (0..n).filter(|&i| lakes.end[i] != u32::MAX) {
                catchment[lakes.end[i] as usize] += 1;
                water[lakes.end[i] as usize] += lakes.closed_lake[i] as u32;
            }
            let mut seas: Vec<bool> = inland_sea.iter().map(|z| z.is_finite()).collect();
            let id = patches(grid, &mut seas, 1);
            let mut stays = vec![false; id.iter().max().map_or(0, |&m| m as usize) + 1];
            for i in (0..n).filter(|&i| seas[i] && lakes.closed_lake[i]) {
                let b = lakes.end[i] as usize;
                stays[id[i] as usize] |= water[b] as f64 <= MOST_LAKE_LEFT * catchment[b] as f64;
            }
            for i in (0..n).filter(|&i| seas[i] && !stays[id[i] as usize]) {
                (inland_sea[i], sea_bed[i]) = (f64::NAN, f64::NAN);
            }
        }
        if let (Some(runoff), Some(net_evap)) = (runoff, net_evap)
            && round + 1 == p.iterations / 2
        {
            // The ground as it would stand without river sediment.
            let bare: Vec<f64> = (0..n).map(|i| if ocean[i] { 0.0 } else if closed[i] { h[i] } else { h[i] - sag[i] }).collect();
            // Over millions of years sediment levels a basin, so its rivers end in one place. On the
            // bare ground every dent of it would keep a lake of its own.
            let low: Vec<f64> = (0..n).map(|i| (!ocean[i] && !closed[i] && !held[i]) as u8 as f64).collect();
            let levelled = smooth_on_sphere(grid, &(0..n).map(|i| low[i] * bare[i]).collect::<Vec<f64>>(), LEVELLED_M, radius_m);
            let share = smooth_on_sphere(grid, &low, LEVELLED_M, radius_m);
            let even: Vec<f64> = (0..n).map(|i| if low[i] > 0.0 { levelled[i] / share[i].max(1e-3) } else { bare[i] }).collect();
            let lakes = crate::lakes::compute(grid, &even, ocean, runoff, net_evap, &area);
            // A small lake holds the rivers around it at one level only at the end of a wide basin
            // on quiet ground (Lake Chad, Lake Eyre). In rising mountains the land would grow
            // around it like a crater rim. The later lake step still finds the others.
            let mut seas: Vec<bool> = (0..n).map(|i| lakes.closed_lake[i] && !closed[i] && !held[i]).collect();
            let small = seas.clone();
            patches(grid, &mut seas, SMALLEST_SEA);
            let mut catchment = vec![0u32; n]; // cells that drain to a lake, by the lake's basin
            for i in (0..n).filter(|&i| lakes.end[i] != u32::MAX) {
                catchment[lakes.end[i] as usize] += 1;
            }
            let recent_rise = |i: usize| (0..epochs).filter(|&e| hist.edges_yr[e] < 40.0e6).map(|e| crust.uplift[e][i] as f64 * dt[e]).sum::<f64>();
            // A lake that covers much of its basin fills with sediment and spills over, and then its
            // outlet cuts down.
            let mut water = vec![0u32; n];
            for i in (0..n).filter(|&i| small[i]) {
                water[lakes.end[i] as usize] += 1;
            }
            for i in (0..n).filter(|&i| small[i]) {
                let b = lakes.end[i] as usize;
                seas[i] &= water[b] as f64 <= MOST_LAKE * catchment[b] as f64;
            }
            for i in 0..n {
                if small[i] && !seas[i] && (water[lakes.end[i] as usize] as f64) <= MOST_LAKE * catchment[lakes.end[i] as usize] as f64 {
                    seas[i] = catchment[lakes.end[i] as usize] >= WIDE_BASIN && recent_rise(i) < QUIET_RISE_M;
                }
            }
            // A drawn river runs through: no sea there.
            let whole = patches(grid, &mut seas, 1);
            let mut drained_by: Vec<u32> = crate::by_hand::channels(&rivers).filter(|&i| seas[i]).map(|i| whole[i]).collect();
            drained_by.sort_unstable();
            for i in (0..n).filter(|_| !drained_by.is_empty()) {
                seas[i] &= drained_by.binary_search(&whole[i]).is_err();
            }
            // Mean height of each lake's cells while their rivers still ran to the sea.
            let mut drained = vec![0.0; n];
            for i in (0..n).filter(|&i| seas[i]) {
                drained[lakes.end[i] as usize] += h[i];
            }
            let mut cells = vec![0.0f64; n];
            for i in (0..n).filter(|&i| seas[i]) {
                cells[lakes.end[i] as usize] += 1.0;
            }
            for i in (0..n).filter(|&i| seas[i]) {
                let b = lakes.end[i] as usize;
                // Land below the sea stays out of the model: a height above 0 is what makes it land.
                // All the basin's sediment stays in it, so its floor stands not far below
                // where it would if they reached the sea (Tarim 800 m, Kalahari 900 m, Chad 250 m), and
                // its lake is shallow.
                inland_sea[i] = lakes.level[i].max(BASIN_FLOOR * drained[b] / cells[b]).max(5.0);
                sea_bed[i] = inland_sea[i] - BASIN_LAKE_DEPTH * (lakes.level[i] - even[i]).max(0.0);
            }
        }
        if let Some(r) = &mut raised {
            r.steer(&mean_h, &plain, round + 1 < p.iterations / 2);
        }
        let Some(past) = past else { continue };
        // Per epoch, for each land node: the new rebound, then the new total uplift.
        let updates = run_blocks(epochs, &|e| {
            let m = land.len();
            // Rebound: 85% of what each epoch removed comes back, spread over ~100 km. The
            // removal depends on the rebound, so this converges round by round; stepping 1.6
            // times the correction is stable (the response lies between 0 and 0.85) and faster.
            let mut out: Vec<f32> = land.iter().map(|&i| rebound[e][i as usize]).collect();
            if let Some(blur) = &lifted {
                for (now, lift) in out.iter_mut().zip(blur.smooth(|k| past.eroded[e][land[k] as usize] as f64)) {
                    let target = p.rebound * lift / dt[e];
                    *now = (*now as f64 + 1.6 * (target - *now as f64)).max(0.0) as f32;
                }
            }
            // Spreading: the share of uplift that high ground can't hold goes to its surroundings.
            let tectonic = |k: usize| hist.uplift[e][land[k] as usize];
            let taken = |k: usize| tectonic(k).max(0.0) * (past.height[e][land[k] as usize] / p.crust_limit_m as f32).clamp(0.0, 1.0);
            let given = given_to.as_ref().map(|blur| blur.smooth(|k| taken(k) as f64));
            for k in 0..m {
                out.push(match &given {
                    // Halfway from the last round's value, so the two corrections can't swing.
                    Some(given) => 0.5 * (total[e][land[k] as usize] + tectonic(k) + given[k] as f32 - taken(k) + out[k]),
                    None => tectonic(k) + out[k],
                });
            }
            out
        });
        for (e, values) in updates.iter().enumerate() {
            let (lift, sum) = values.split_at(land.len());
            for (k, &i) in land.iter().enumerate() {
                rebound[e][i as usize] = lift[k];
                total[e][i as usize] = sum[k];
            }
        }
        if let Some(r) = &raised {
            // Half of what it was last round is in there already.
            r.add_to(&mut total, if given_to.is_some() { 0.5 } else { 1.0 });
        }
    }
    landslides(grid, &mut mean_h, &held, radius_m, STEEPEST_M);
    if let Some(g) = &given {
        for i in (0..n).filter(|&i| !ocean[i]) {
            mean_h[i] += (g.height_m[i] - mean_h[i]) * g.weight[i];
        }
    }
    let is_sea = |i: usize| inland_sea[i].is_finite() && !closed[i] && !held[i];
    for i in (0..n).filter(|&i| is_sea(i)) {
        mean_h[i] = under_water(sea_bed[i], inland_sea[i]);
    }
    let keep: Vec<bool> = (0..n).map(|i| closed[i] || held[i] || is_sea(i)).collect();
    let water = crate::by_hand::levels(&lakes, &|i| mean_h[i]);
    crate::by_hand::drain_with_lakes(&net, ocean, &keep, &lakes, &lake_at, &water, &mut mean_h);
    // A river from low imported land could end up below the sea.
    for i in (0..n).filter(|&i| !ocean[i] && !held[i]) {
        mean_h[i] = mean_h[i].max(1.0);
    }
    let bare_m = (0..n).map(|i| if ocean[i] { 0.0 } else if is_sea(i) { sea_bed[i] } else { h[i] - sag[i] }).collect();
    Some(Transient { height_m: mean_h, bed_m: h, response_myr: response, area_m2: net.area, plain, change_m, closed, receiver: net.receiver, uplift: total, inland_sea_m: inland_sea, bare_m, late_yr, ice_speed })
}

/// High ground that can lose its way out to the sea.
struct Provinced {
    inside: Vec<bool>,
    /// Mean age of the uplift there, years: how long rivers have had to cut in.
    age_yr: Vec<f64>,
    region: Bend,
    /// Wider than a range, narrower than a province.
    ranges: Bend,
}

/// As high as [`Given::walls`] stand in the rivers' way, m, and when a river gets there, years.
const WALL_M: f64 = 1.0e5;
const NEVER_YR: f64 = 1.0e10;

/// Ranges and basins are what differs from the mean height over this distance (Gaussian σ), m.
const RANGE_MEAN_M: f64 = 90_000.0;

/// Uplift of an island's ranges over 40 Myr, m; most of it is worn off again. Fitted to the mean
/// heights of Earth's islands.
const ISLAND_M: f64 = 3200.0;

/// Heights above 5 km squeezed into 5-6.5 km.
pub fn crust_holds(h: f64) -> f64 {
    const FREE_M: f64 = 5000.0;
    const ROOM_M: f64 = 1500.0;
    if h <= FREE_M { h } else { FREE_M + ROOM_M * (1.0 - (-(h - FREE_M) / ROOM_M).exp_det()) }
}

/// No range stands higher than this above its province, m (as the average of a cell).
const RANGES_M: f64 = 1500.0;

/// How much valleys move the outline of high ground, m of height.
const FRAYED_M: f64 = 1500.0;

/// How differently fast rivers cut into a province from outside. At 1.6 they nibbled evenly all
/// round and left a mesa; from 7 on they leave crumbs of it standing.
const UNEVEN_CUT: f64 = 4.5;

/// The same for the divides between ordinary rivers. With even rock they moved at one speed in all
/// directions of the grid, and dry high ground ended up as plates with ruler-straight edges. Patches
/// of rock alone leave some of these at any strength: it takes a difference from cell to cell too.
/// Longer waves than `ROCK_M` only move the edges.
const UNEVEN_ROCK: f64 = 3.0;
const UNEVEN_CELLS: f64 = 3.0;
const ROCK_M: f64 = 110_000.0;

/// Older uplift than this (years) can't hold a closed province up.
const YOUNG_YR: f64 = 80.0e6;

/// Closed patches smaller than this many cells (~140 km across) open up.
pub(crate) const SMALLEST_PATCH: usize = 20;
/// Inland seas smaller than this many cells (8 is ~8,000 km² at Normal) act as river mouths only
/// where at least `WIDE_BASIN` cells drain to them and the ground rose less than `QUIET_RISE_M` in
/// the last 40 Myr.
const SMALLEST_SEA: usize = 8;
const WIDE_BASIN: u32 = 30;
const QUIET_RISE_M: f64 = 600.0;
/// Largest share of its basin a closed lake may cover before sediment fills the basin, and after
/// (Titicaca 15%, the Caspian 10%, the Aral Sea 5%, Chad 1%).
const MOST_LAKE: f64 = 0.3;
const MOST_LAKE_LEFT: f64 = 0.15;
/// Width (Gaussian σ) over which sediment levels a basin, m.
const LEVELLED_M: f64 = 50_000.0;
/// Height of a closed basin's floor, as a share of the height it would have if its rivers reached
/// the sea, and depth of its lake as a share of the hollow that sediment filled.
const BASIN_FLOOR: f64 = 0.4;
const BASIN_LAKE_DEPTH: f64 = 0.3;
/// Plains of closed basins fall this much more gently than others (Chad 0.1-0.3 m per km).
pub(crate) const INLAND_PLAIN: f64 = 0.3;

impl Provinced {
    fn new(grid: &Grid, ocean: &[bool], hist: &History, dt: &[f64], p: &AgeParams, radius_m: f64, front: &[f32]) -> Self {
        // Only uplift young enough to survive: older belts have long been cut from the sea.
        let up = |i: usize, e: usize| if hist.edges_yr[e + 1] <= YOUNG_YR { hist.uplift[e][i].max(0.0) as f64 * dt[e] } else { 0.0 };
        let sum: Vec<f64> = (0..grid.n).map(|i| if ocean[i] { 0.0 } else { (0..dt.len()).map(|e| up(i, e)).sum() }).collect();
        let raised: Vec<f64> = (0..grid.n).map(|i| if ocean[i] { 0.0 } else { hist.start_m[i] + sum[i] }).collect();
        let age_yr = (0..grid.n).map(|i| (0..dt.len()).map(|e| up(i, e) * 0.5 * (hist.edges_yr[e] + hist.edges_yr[e + 1])).sum::<f64>() / sum[i].max(1.0)).collect();
        // The outline follows the ranges and is frayed by valleys. (The contour of a smoother
        // surface showed up on the map as a perfect lens.)
        let ranges = Bend::new(grid, RANGE_MEAN_M, radius_m);
        let mean = ranges.over(grid, (0..grid.n as u32).collect()).smooth(|i| raised[i]);
        let high: Vec<f64> = mean.iter().zip(front).map(|(h, &f)| h - FRAYED_M * f as f64).collect();
        let inside = (0..grid.n).map(|i| !ocean[i] && high[i] > p.closed_above_m / p.plateaus && grid.neighbors(i).iter().all(|&j| !ocean[j as usize])).collect();
        Self { inside, age_yr, region: Bend::new(grid, p.spread_km * 1.0e3, radius_m), ranges }
    }

    /// When rivers from outside reach each cell, years after the uplift (infinite = not yet).
    /// They reach an outside cell after its response time, then cross the province cell by cell,
    /// `own_yr` years per metre. `inside`: the province, without the parts that overflowed to the
    /// sea all along (their rims would stay standing as rings around ordinary land). `starts`: false
    /// for ice peaks whose rivers end inside the province: from there no cut goes out.
    fn cut_arrives(&self, grid: &Grid, inside: &dyn Fn(usize) -> bool, starts: &dyn Fn(usize) -> bool, river_yr: &[f64], own_yr: &dyn Fn(usize) -> f64, radius_m: f64) -> Vec<f64> {
        let mut arrives = vec![f64::INFINITY; grid.n];
        let mut heap = BinaryHeap::new();
        for i in (0..grid.n).filter(|&i| !inside(i) && starts(i) && grid.neighbors(i).iter().any(|&j| inside(j as usize))) {
            arrives[i] = river_yr[i];
            heap.push(Reverse((arrives[i] as u64, i as u32)));
        }
        while let Some(Reverse((t, i))) = heap.pop() {
            if t > arrives[i as usize] as u64 {
                continue;
            }
            for &j in grid.neighbors(i as usize) {
                let j = j as usize;
                let at = arrives[i as usize] + own_yr(j) * (grid.dir[i as usize] - grid.dir[j]).length() * radius_m;
                // A cut that comes too late stops there and goes no further.
                if inside(j) && at < arrives[j].min(self.age_yr[j]) {
                    arrives[j] = at;
                    heap.push(Reverse((at as u64, j as u32)));
                }
            }
        }
        arrives
    }

    /// Set up [`Leveller`] for the closed nodes; `patch` and `area` are per grid node.
    fn leveller<'a>(&'a self, grid: &Grid, closed: &[bool], patch: &[u32], area: &[f64], p: &'a AgeParams) -> Leveller<'a> {
        let nodes: Vec<u32> = (0..grid.n as u32).filter(|&i| closed[i as usize]).collect();
        let ground = |over: &'a Bend| {
            let blur = over.over(grid, nodes.clone());
            let share = blur.smooth(|_| 1.0);
            (blur, share)
        };
        Leveller {
            region: ground(&self.region),
            ranges: ground(&self.ranges),
            patch: nodes.iter().map(|&i| patch[i as usize] as usize).collect(),
            area: nodes.iter().map(|&i| area[i as usize]).collect(),
            nodes,
            p,
        }
    }
}

/// Levels ground within closed patches. Hot crust flows under a whole region, so the regional
/// height is what levels off; ranges stand on it, with filled basins between. Each patch keeps
/// its volume, up to the height where crust flows away.
struct Leveller<'a> {
    nodes: Vec<u32>,
    /// Smoothing over a region and over a range, each with the share of closed ground in reach.
    region: (Blur<'a>, Vec<f64>),
    ranges: (Blur<'a>, Vec<f64>),
    patch: Vec<usize>,
    area: Vec<f64>,
    p: &'a AgeParams,
}

impl Leveller<'_> {
    /// `raised` and the result are per closed node.
    fn level(&self, raised: &[f64]) -> Vec<f64> {
        let mean = |(blur, share): &(Blur, Vec<f64>)| -> Vec<f64> { blur.smooth(|k| raised[k]).iter().zip(share).map(|(v, s)| v / s.max(1.0e-6)).collect() };
        let (region, local) = (mean(&self.region), mean(&self.ranges));
        let relief = |k: usize| {
            let up = raised[k] - local[k];
            if up > 0.0 { RANGES_M * (1.0 - (-up * self.p.closed_relief / RANGES_M).exp_det()) } else { up * self.p.closed_basins }
        };
        let count = self.patch.iter().max().map_or(0, |&m| m) + 1;
        let (mut off, mut size) = (vec![0.0; count], vec![0.0; count]);
        for k in 0..raised.len() {
            off[self.patch[k]] += (raised[k] - region[k] - relief(k)) * self.area[k];
            size[self.patch[k]] += self.area[k];
        }
        (0..raised.len())
            .map(|k| {
                let base = region[k] + off[self.patch[k]] / size[self.patch[k]];
                let over = (base - self.p.closed_soft_m).max(0.0);
                base - over + 1000.0 * (1.0 - (-over / 1000.0).exp_det()) + relief(k)
            })
            .collect()
    }
}

/// Lower the edges of closed ground until it falls no steeper than `slope` (m per unit of arc)
/// towards the land around it.
pub(crate) fn wear_rims(grid: &Grid, h: &mut [f64], closed: &[bool], ocean: &[bool], slope: f64) {
    let mut heap: BinaryHeap<Reverse<(u64, u32)>> = (0..grid.n)
        .filter(|&i| !closed[i] && !ocean[i] && grid.neighbors(i).iter().any(|&j| closed[j as usize]))
        .map(|i| Reverse(((h[i] * 1.0e3) as u64, i as u32))) // mm: a heap needs whole numbers
        .collect();
    while let Some(Reverse((mm, i))) = heap.pop() {
        if mm > (h[i as usize] * 1.0e3) as u64 {
            continue; // lowered again since
        }
        for &j in grid.neighbors(i as usize) {
            let j = j as usize;
            let most = h[i as usize] + slope * (grid.dir[i as usize] - grid.dir[j]).length();
            if closed[j] && h[j] > most {
                h[j] = most;
                heap.push(Reverse(((most * 1.0e3) as u64, j as u32)));
            }
        }
    }
}

/// The rim of a province that the sea's rivers reached only lately stands as high as if they had
/// not, but hardly higher than the ground behind it. That ground may have been worn down long since
/// by a river that leaves on another side: then the rim stood as a wall one cell wide, 1 km above
/// its own plateau. `rim`: ground that stands high because it, or ground its river crosses, was
/// reached late; `behind`: other ground of the province. It counts by its average within some
/// [`RIM_WIDE_M`]: spreading from cell to cell instead, it left steps along the grid.
pub(crate) fn rims_like_plateaus(grid: &Grid, h: &mut [f64], mean: &mut [f64], rim: &[bool], behind: &(dyn Fn(usize) -> bool + Sync), radius_m: f64) {
    if !rim.contains(&true) {
        return;
    }
    let part: Vec<f64> = par_map(grid.n, |i| (!rim[i] && behind(i)) as u8 as f64);
    let high: Vec<f64> = h.iter().zip(&part).map(|(h, p)| h * p).collect();
    let high = crate::uplift::smooth_on_sphere(grid, &high, RIM_WIDE_M, radius_m);
    let part = crate::uplift::smooth_on_sphere(grid, &part, RIM_WIDE_M, radius_m);
    for i in (0..grid.n).filter(|&i| rim[i] && part[i] > 0.0) {
        let over = (h[i] - high[i] / part[i] - RIM_M).max(0.0) * smoothstep(0.02, 0.15, part[i]);
        h[i] -= over;
        mean[i] -= over;
    }
}
/// How wide rims are, and how far one stands above the ground behind it at most, m.
const RIM_WIDE_M: f64 = 40_000.0;
const RIM_M: f64 = 150.0;

/// Ground must stand this much too high before a river takes it over, m: less is ordinary valley
/// sides, and re-routing those every round would straighten them.
const FROZEN_M: f64 = 200.0;

/// Rivers take over ground that stands higher above its neighbour than even a stream with one
/// cell's rain could hold it. Lowers `h` there, so the rivers routed on it run to the lower side.
/// Without this, a divide moves one cell per round, and where the rounds ran out it stood as a
/// cliff along the grid, up to 1 km high and 700 km long. `answers_yr`: how long each cell takes to
/// answer to the sea; `own_yr(i, far_m)`: years such a stream takes over `far_m` metres of cell `i`;
/// `most_rise(i, far_m, t, yr)`: how far it climbs there from ground `far_m` away that answers
/// after `t` years. `keep`: cells that stay as they are.
#[allow(clippy::too_many_arguments)]
fn capture(grid: &Grid, radius_m: f64, h: &mut [f64], answers_yr: &[f64], keep: &dyn Fn(usize) -> bool, own_yr: &dyn Fn(usize, f64) -> f64, most_rise: &dyn Fn(usize, f64, f64, f64) -> f64) {
    let mm = |h: f64| (h.max(0.0) * 1.0e3) as u64; // a heap needs whole numbers
    let mut answers = answers_yr.to_vec();
    // Lowest first, so each cell is lowered to its final height the first time. A neighbour less
    // than `FROZEN_M` higher can't be taken, so most cells never enter the heap.
    let mut heap: BinaryHeap<Reverse<(u64, u32)>> =
        (0..grid.n).filter(|&i| grid.neighbors(i).iter().any(|&j| h[j as usize] > h[i] + FROZEN_M)).map(|i| Reverse((mm(h[i]), i as u32))).collect();
    while let Some(Reverse((at, i))) = heap.pop() {
        let i = i as usize;
        if at > mm(h[i]) {
            continue; // lowered again since
        }
        for &j in grid.neighbors(i) {
            let j = j as usize;
            if h[j] <= h[i] || keep(j) {
                continue;
            }
            // A step across a corner is longer: counted as one cell, it made fronts square.
            let far_m = (grid.dir[i] - grid.dir[j]).length() * radius_m;
            let yr = own_yr(j, far_m);
            let most = h[i] + most_rise(j, far_m, answers[i], yr);
            if h[j] > most + FROZEN_M {
                (h[j], answers[j]) = (most, answers[i] + yr);
                heap.push(Reverse((mm(most), j as u32)));
            }
        }
    }
}

pub const STEEPEST_M: f64 = 1300.0;

/// Landslides: no cell stands more than about 1.3 km above one 11 km away (on Earth's 11 km
/// averages the most is 1.85 km, but only one step in 100,000 passes 1.5 km). Without this, sheer
/// walls of 3-4 km ran along divides between a high plateau's rivers and the sea's. Cells in
/// `keep` stay as they are. `most_m`: the limit over 11 km ([`STEEPEST_M`]).
pub fn landslides(grid: &Grid, h: &mut [f64], keep: &[bool], radius_m: f64, most_m: f64) {
    landslides_by(grid, h, keep, radius_m, &|_| most_m);
}

/// [`landslides`] with a limit for each cell.
pub fn landslides_by(grid: &Grid, h: &mut [f64], keep: &[bool], radius_m: f64, most_m: &(dyn Fn(usize) -> f64 + Sync)) {
    let most_above = |i: usize, j: usize| {
        let far = (grid.dir[i] - grid.dir[j]).length() * radius_m;
        most_m(j) * (far / 11_000.0).powf_det(0.6)
    };
    let ground = |h: &[f64], i: usize| h[i].max(0.0); // sea cliffs count from the water
    let steep = par_map(grid.n, |i| grid.neighbors(i).iter().any(|&j| h[j as usize] > ground(h, i) + most_above(i, j as usize)));
    let mut heap: BinaryHeap<Reverse<(u64, u32)>> = (0..grid.n)
        .filter(|&i| steep[i])
        .map(|i| Reverse(((ground(h, i) * 1.0e3) as u64, i as u32)))
        .collect();
    // Lowest first, so each cell is lowered to its final height the first time.
    while let Some(Reverse((mm, i))) = heap.pop() {
        let i = i as usize;
        if mm > (ground(h, i) * 1.0e3) as u64 {
            continue; // lowered again since
        }
        for &j in grid.neighbors(i) {
            let j = j as usize;
            let most = ground(h, i) + most_above(i, j);
            if h[j] > most && !keep[j] {
                h[j] = most;
                heap.push(Reverse(((most * 1.0e3) as u64, j as u32)));
            }
        }
    }
}

/// Remains of a province too small to stay closed: rivers reached them as late as the latest cut
/// ground beside them. Alone in old land they are ordinary ground too. (Left at their full height
/// they stood in the lowland as blocks of a few cells, up to 3 km high.)
pub(crate) fn cut_like_around(grid: &Grid, small: &[bool], newly_cut: &mut [f64]) {
    let mut small = small.to_vec();
    let groups = patches(grid, &mut small, 1);
    let mut latest = vec![0.0f64; groups.iter().max().map_or(0, |&m| m as usize) + 1];
    for i in (0..grid.n).filter(|&i| small[i]) {
        for &j in grid.neighbors(i).iter().filter(|&&j| !small[j as usize]) {
            let l = &mut latest[groups[i] as usize];
            *l = l.max(newly_cut[j as usize]);
        }
    }
    for i in (0..grid.n).filter(|&i| small[i]) {
        newly_cut[i] = latest[groups[i] as usize];
    }
}

/// Number the connected closed patches from 1 (0 = open), opening those that are too small.
pub(crate) fn patches(grid: &Grid, closed: &mut [bool], smallest: usize) -> Vec<u32> {
    let mut patch = vec![0u32; grid.n];
    let mut next = 1;
    for s in 0..grid.n {
        if !closed[s] || patch[s] != 0 {
            continue;
        }
        patch[s] = next;
        let mut found = vec![s];
        let mut at = 0;
        while at < found.len() {
            for &j in grid.neighbors(found[at]) {
                if closed[j as usize] && patch[j as usize] == 0 {
                    patch[j as usize] = next;
                    found.push(j as usize);
                }
            }
            at += 1;
        }
        if found.len() < smallest {
            for i in found {
                (closed[i], patch[i]) = (false, 0);
            }
        } else {
            next += 1;
        }
    }
    patch
}

/// The exact solution on one river tree (see the module docs).
pub struct Walk<'a> {
    pub receiver: &'a [u32],
    pub base: &'a [bool],
    /// Writes an outlet's height at each epoch edge; leaving it empty = the sea, at 0 m.
    pub floor: &'a (dyn Fn(usize, &mut Vec<f64>) + Sync),
    /// Travel time across the link from each node to its receiver, years.
    pub link_yr: &'a [f64],
    /// Travel time from each node's river to the hilltops of its cell, years.
    pub inside_yr: &'a [f64],
    pub edges_yr: &'a [f64],
    /// Writes a node's uplift in every epoch, m/yr. A function, because a fine grid would need
    /// gigabytes to store it.
    pub uplift: &'a (dyn Fn(usize, &mut [f64]) + Sync),
    pub start_m: &'a [f64],
}

/// What happened in each epoch, `[epoch][node]`, m.
pub struct Past {
    /// Rock removed during the epoch.
    eroded: Vec<Vec<f32>>,
    /// Height (cell mean) halfway through it, as the average of its start and end.
    height: Vec<Vec<f32>>,
}

/// Heights inside a cell are averaged at these shares of the way from river to hilltop.
const INSIDE: [f64; 3] = [1.0 / 6.0, 0.5, 5.0 / 6.0];

/// The path from the sea to the current node: entry 0 is the outlet.
struct Path {
    /// The outlet's height at each epoch edge (empty = sea level throughout).
    floor: Vec<f64>,
    tau: Vec<f64>,
    start_m: Vec<f64>,
    /// Running sums ∫U dτ, `epochs` values per entry.
    sums: Vec<f64>,
}

impl Path {
    /// The entry at or below travel time `t`, searching entries up to `hi`, and how far `t`
    /// lies towards the next entry (0..1).
    fn place(&self, t: f64, hi: usize) -> (usize, f64) {
        let j = self.tau[..=hi].partition_point(|&x| x <= t) - 1;
        if j == hi { (j, 0.0) } else { (j, (t - self.tau[j]) / (self.tau[j + 1] - self.tau[j])) }
    }
}

impl Walk<'_> {
    /// River beds and cell means today and, if asked, the past (m).
    pub fn heights(&self, with_past: bool) -> (Vec<f64>, Vec<f64>, Option<Past>) {
        let n = self.receiver.len();
        let epochs = self.edges_yr.len() - 1;
        // Depth-first order: a node's ancestors are then always the current path.
        let mut start = vec![0u32; n + 1];
        for i in (0..n).filter(|&i| !self.base[i]) {
            start[self.receiver[i] as usize + 1] += 1;
        }
        for i in 0..n {
            start[i + 1] += start[i];
        }
        let mut fill = start.clone();
        let mut donors = vec![0u32; start[n] as usize];
        for i in (0..n).filter(|&i| !self.base[i]) {
            let r = self.receiver[i] as usize;
            donors[fill[r] as usize] = i as u32;
            fill[r] += 1;
        }
        let mut order: Vec<(u32, u32)> = Vec::with_capacity(donors.len()); // (node, depth)
        let mut cuts = vec![0usize]; // whole basins, grouped into blocks for the threads
        let mut stack: Vec<(u32, u32)> = Vec::new();
        for o in (0..n).filter(|&o| self.base[o]) {
            for &d in &donors[start[o] as usize..start[o + 1] as usize] {
                stack.push((d, 1));
                while let Some((i, depth)) = stack.pop() {
                    order.push((i, depth));
                    stack.extend(donors[start[i as usize] as usize..start[i as usize + 1] as usize].iter().map(|&c| (c, depth + 1)));
                }
                if order.len() - cuts[cuts.len() - 1] > 2000 {
                    cuts.push(order.len());
                }
            }
        }
        cuts.push(order.len());

        // One block: per node, today's river bed and cell mean, then removal and height per epoch.
        let width = if with_past { 2 + 2 * epochs } else { 2 };
        let block = |b: usize| -> Vec<f32> {
            let nodes = &order[cuts[b]..cuts[b + 1]];
            let mut out = vec![0.0f32; nodes.len() * width];
            let mut path = Path { floor: Vec::new(), tau: vec![0.0], start_m: vec![0.0], sums: vec![0.0; epochs] };
            let mut z = vec![0.0f64; epochs + 1];
            let mut up = vec![0.0f64; epochs];
            for (&(i, depth), out) in nodes.iter().zip(out.chunks_mut(width)) {
                let (i, d) = (i as usize, depth as usize);
                if d == 1 {
                    path.floor.clear();
                    (self.floor)(self.receiver[i] as usize, &mut path.floor);
                    path.start_m[0] = path.floor.last().copied().unwrap_or(0.0);
                }
                (self.uplift)(i, &mut up);
                path.tau.truncate(d);
                path.start_m.truncate(d);
                path.sums.truncate(d * epochs);
                path.tau.push(path.tau[d - 1] + self.link_yr[i]);
                path.start_m.push(self.start_m[i]);
                for (e, up) in up.iter().enumerate() {
                    path.sums.push(path.sums[(d - 1) * epochs + e] + up * self.link_yr[i]);
                }
                // One more entry for the cell's own hilltops: same uplift, further up.
                path.tau.push(path.tau[d] + self.inside_yr[i]);
                path.start_m.push(self.start_m[i]);
                for (e, up) in up.iter().enumerate() {
                    path.sums.push(path.sums[d * epochs + e] + up * self.inside_yr[i]);
                }
                let (tau, inside) = (path.tau[d], self.inside_yr[i]);
                let mean = |k: usize| {
                    if inside > 0.0 { INSIDE.iter().map(|f| self.height(&path, tau + f * inside, d + 1, k)).sum::<f64>() / INSIDE.len() as f64 } else { self.height(&path, tau, d, k) }
                };
                out[0] = self.height(&path, tau, d, 0) as f32;
                out[1] = mean(0) as f32;
                // The past only feeds the rebound and the spreading, both smoothed over 100 km
                // or more, so one height per cell is enough there: halfway up its slopes.
                let epochs_used = if with_past { epochs } else { 0 };
                for (k, z) in z.iter_mut().enumerate().take(if with_past { epochs + 1 } else { 0 }) {
                    *z = self.height(&path, tau + 0.5 * inside, if inside > 0.0 { d + 1 } else { d }, k);
                }
                for e in 0..epochs_used {
                    let raised = up[e] * (self.edges_yr[e + 1] - self.edges_yr[e]);
                    out[2 + e] = (raised - (z[e] - z[e + 1])).max(0.0) as f32;
                    out[2 + epochs + e] = (0.5 * (z[e] + z[e + 1])) as f32;
                }
            }
            out
        };
        let blocks = run_blocks(cuts.len() - 1, &block);

        let (mut bed, mut mean) = (vec![0.0f64; n], vec![0.0f64; n]);
        let empty = || vec![vec![0.0f32; n]; epochs];
        let mut past = with_past.then(|| Past { eroded: empty(), height: empty() });
        for (b, values) in blocks.iter().enumerate() {
            for (&(i, _), v) in order[cuts[b]..cuts[b + 1]].iter().zip(values.chunks(width)) {
                bed[i as usize] = v[0] as f64;
                mean[i as usize] = v[1] as f64;
                if let Some(past) = &mut past {
                    for e in 0..epochs {
                        past.eroded[e][i as usize] = v[2 + e];
                        past.height[e][i as usize] = v[2 + epochs + e];
                    }
                }
            }
        }
        (bed, mean, past)
    }

    /// Height at travel time `tau` on the path (searching entries up to `hi`), at the moment
    /// `edges_yr[k]` ago.
    fn height(&self, path: &Path, tau: f64, hi: usize, k: usize) -> f64 {
        let epochs = self.edges_yr.len() - 1;
        let sum_at = |(j, f): (usize, f64), e: usize| {
            let a = path.sums[j * epochs + e];
            if f > 0.0 { a + (path.sums[(j + 1) * epochs + e] - a) * f } else { a }
        };
        let mut upper = path.place(tau, hi);
        let mut z = 0.0;
        for e in k..epochs {
            // During epoch e the wave climbed from `lower` to `upper`.
            let t = tau - (self.edges_yr[e + 1] - self.edges_yr[k]);
            if t <= 0.0 {
                // It left the outlet within this epoch, from the height that had at the time.
                let ago = (self.edges_yr[k] + tau - self.edges_yr[e]) / (self.edges_yr[e + 1] - self.edges_yr[e]);
                let outlet = if path.floor.is_empty() { 0.0 } else { path.floor[e] + (path.floor[e + 1] - path.floor[e]) * ago };
                return z + sum_at(upper, e) + outlet;
            }
            let lower = path.place(t, (upper.0 + 1).min(hi));
            z += sum_at(upper, e) - sum_at(lower, e);
            upper = lower;
        }
        let (j, f) = upper;
        let a = path.start_m[j];
        z + if f > 0.0 { a + (path.start_m[j + 1] - a) * f } else { a }
    }
}

/// `(0..n).map(f)` over threads for a few heavy jobs (`par_map` is made for many light ones).
/// Each result depends only on its index, so the thread count never changes the output.
fn run_blocks<T: Send>(n: usize, f: &(dyn Fn(usize) -> Vec<T> + Sync)) -> Vec<Vec<T>> {
    let threads = std::thread::available_parallelism().map_or(1, |t| t.get()).min(16);
    let mut out: Vec<Vec<T>> = (0..n).map(|_| Vec::new()).collect();
    let jobs = std::sync::Mutex::new(out.iter_mut().enumerate());
    let priority = rg_geo::Priority::here();
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| {
                priority.take_on();
                loop {
                    let next = jobs.lock().unwrap().next();
                    let Some((b, slot)) = next else { break };
                    *slot = f(b);
                }
            });
        }
    });
    out
}

/// `uplift::smooth_on_sphere` split into set-up and use, because the solver smooths the same
/// grid hundreds of times. Same method: average into cells of σ/2, six passes, read back.
struct Bend {
    coarse: Grid,
    cell_of: Vec<u32>,
    weight: Vec<f64>,
}

const PASSES: usize = 6;

impl Bend {
    fn new(grid: &Grid, sigma_m: f64, radius_m: f64) -> Self {
        let res = ((std::f64::consts::FRAC_PI_2 * radius_m / (sigma_m * 0.5)).round() as u32).clamp(4, grid.res.max(4));
        let coarse = Grid::new(res);
        let probe = CubeField::<u8>::new(res);
        let cell_of: Vec<u32> = par_map(grid.n, |a| {
            let (face, u, v) = CubeFace::from_dir(grid.dir[a]);
            let at = |t: f64| ((t + 1.0) * 0.5 * res as f64).round().clamp(0.0, res as f64) as u32;
            coarse.sample_node[probe.index(face, at(u), at(v))]
        });
        let mut weight = vec![0.0f64; coarse.n];
        for (a, &c) in cell_of.iter().enumerate() {
            weight[c as usize] += grid.weight[a] as f64;
        }
        Self { coarse, cell_of, weight }
    }

    /// Prepare smoothing values that are zero everywhere except at `nodes`, read back there.
    fn over(&self, grid: &Grid, nodes: Vec<u32>) -> Blur<'_> {
        let c = &self.coarse;
        // Each pass spreads a value to the neighbouring cells, so nothing gets past six rings.
        let mut reached = vec![false; c.n];
        let mut cells: Vec<u32> = Vec::new();
        for &a in &nodes {
            let cell = self.cell_of[a as usize];
            if !std::mem::replace(&mut reached[cell as usize], true) {
                cells.push(cell);
            }
        }
        let mut ring = 0;
        for _ in 0..PASSES {
            let end = cells.len();
            for k in ring..end {
                for &b in c.neighbors(cells[k] as usize) {
                    if !std::mem::replace(&mut reached[b as usize], true) {
                        cells.push(b);
                    }
                }
            }
            ring = end;
        }
        cells.sort_unstable();
        let read = par_map(nodes.len(), |k| corners(c, grid.dir[nodes[k] as usize]));
        Blur { bend: self, share: nodes.iter().map(|&a| grid.weight[a as usize] as f64).collect(), nodes, cells, read }
    }
}

/// The four nodes of the coarser grid `c` around `dir`, and where it lies between them: the
/// corners and shares of `CubeField::sample`, but as node numbers.
pub fn corners(c: &Grid, dir: DVec3) -> ([u32; 4], [f32; 2]) {
    let (face, u, v) = CubeFace::from_dir(dir);
    let r = c.res as f64;
    let at = |t: f64| ((t + 1.0) * 0.5 * r).clamp(0.0, r);
    let (x, y) = (at(u), at(v));
    let (i, j) = ((x.floor() as u32).min(c.res - 1), (y.floor() as u32).min(c.res - 1));
    let index = CubeField::<u8> { res: c.res, data: Vec::new() };
    let corner = |di: u32, dj: u32| c.sample_node[index.index(face, i + di, j + dj)];
    ([corner(0, 0), corner(1, 0), corner(0, 1), corner(1, 1)], [(x - i as f64) as f32, (y - j as f64) as f32])
}

/// [`Bend`] for one set of nodes (see [`Bend::over`]). Works on one thread: callers run many at
/// the same time.
struct Blur<'a> {
    bend: &'a Bend,
    nodes: Vec<u32>,
    share: Vec<f64>,
    /// The coarse cells that can end up above zero.
    cells: Vec<u32>,
    /// Per node, the four coarse cells around it and where it lies between them.
    read: Vec<([u32; 4], [f32; 2])>,
}

impl Blur<'_> {
    /// `value(k)` and the result belong to the k-th node.
    fn smooth(&self, value: impl Fn(usize) -> f64) -> Vec<f64> {
        let c = &self.bend.coarse;
        let mut v = vec![0.0f64; c.n];
        for (k, &a) in self.nodes.iter().enumerate() {
            v[self.bend.cell_of[a as usize] as usize] += value(k) * self.share[k];
        }
        for &a in &self.cells {
            let w = self.bend.weight[a as usize];
            v[a as usize] = if w > 0.0 { v[a as usize] / w } else { 0.0 };
        }
        let mut next = vec![0.0f64; c.n];
        for _ in 0..PASSES {
            for &a in &self.cells {
                let nb = c.neighbors(a as usize);
                next[a as usize] = (v[a as usize] + nb.iter().map(|&b| v[b as usize]).sum::<f64>()) / (1 + nb.len()) as f64;
            }
            std::mem::swap(&mut v, &mut next);
        }
        self.read
            .iter()
            .map(|(at, [x, y])| {
                let [a, b, c, d] = at.map(|i| v[i as usize]);
                let (top, low) = (a + (b - a) * *x as f64, c + (d - c) * *x as f64);
                top + (low - top) * *y as f64
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solver::{implicit_step, Column};

    /// A river of `n` links with a side branch, uplift that varies in space and time.
    #[allow(clippy::type_complexity)]
    fn river(n: usize) -> (Vec<u32>, Vec<bool>, Vec<f64>, Vec<f64>, Vec<Vec<f32>>, Vec<f64>) {
        // Node 0 is the sea; 1..=n the trunk; the rest a branch leaving the trunk halfway.
        let total = n + n / 2 + 1;
        let receiver: Vec<u32> = (0..total).map(|i| if i == 0 { 0 } else if i == n + 1 { n as u32 / 2 } else { i as u32 - 1 }).collect();
        let base: Vec<bool> = (0..total).map(|i| i == 0).collect();
        let area: Vec<f64> = (0..total).map(|i| 1.0e9 * (1.0 + (n - (i - usize::from(i > n) * (n / 2)).min(n)) as f64)).collect();
        let edges = vec![0.0, 3.0e6, 10.0e6, 25.0e6];
        let uplift = (0..3).map(|e| (0..total).map(|i| if i == 0 { 0.0 } else { [4.0e-4, -1.0e-5, 1.5e-4f32][e] * (1.0 + 0.5 * ((i % 7) as f32)) }).collect()).collect();
        let start = (0..total).map(|i| 20.0 * i as f64).collect();
        (receiver, base, area, edges, uplift, start)
    }

    #[test]
    fn matches_the_implicit_solver_with_split_links() {
        let (receiver, base, area, edges, uplift, start) = river(24);
        let (k, m, len) = (1.0e-6, 0.45, 30_000.0);
        let n = receiver.len();
        let link: Vec<f64> = (0..n).map(|i| if base[i] { 0.0 } else { len / (k * area[i].powf_det(m)) }).collect();
        let (none, floors) = (vec![0.0; n], vec![Vec::new(); n]);
        let floor = |i: usize, out: &mut Vec<f64>| out.extend_from_slice(&floors[i]);
        let at = |i: usize, out: &mut [f64]| out.iter_mut().zip(&uplift).for_each(|(o, u)| *o = u[i] as f64);
        let walk = Walk { receiver: &receiver, base: &base, floor: &floor, link_yr: &link, inside_yr: &none, edges_yr: &edges, uplift: &at, start_m: &start };
        let (exact, _, _) = walk.heights(false);

        // The same river with every link cut into pieces, marched in small steps.
        let split = 64;
        let fine = |i: usize, s: usize| (1 + (i - 1) * split + s) as u32; // s = 0 is the seaward piece
        let nf = 1 + (n - 1) * split;
        let (mut rf, mut af, mut hf) = (vec![0u32; nf], vec![0.0; nf], vec![0.0; nf]);
        let mut uf = vec![vec![0.0f64; nf]; 3];
        for i in 1..n {
            let r = receiver[i] as usize;
            let (z0, z1) = (if base[r] { 0.0 } else { start[r] }, start[i]);
            for s in 0..split {
                let f = fine(i, s) as usize;
                rf[f] = if s > 0 { fine(i, s - 1) } else if base[r] { 0 } else { fine(r, split - 1) };
                af[f] = area[i];
                hf[f] = z0 + (z1 - z0) * (s + 1) as f64 / split as f64;
                for e in 0..3 {
                    uf[e][f] = uplift[e][i] as f64;
                }
            }
        }
        let stack: Vec<u32> = (0..nf as u32).collect(); // receivers have lower indices
        let basef: Vec<bool> = (0..nf).map(|i| i == 0).collect();
        let (lf, cell) = (vec![len / split as f64; nf], vec![1.0; nf]);
        for e in (0..3).rev() {
            let steps = 1000;
            let col = Column { receiver: &rf, stack: &stack, drainage_m2: &af, length_m: &lf, uplift_m_yr: &uf[e], base: &basef, cell_area_m2: &cell };
            for _ in 0..steps {
                implicit_step(&col, &mut hf, k, m, (edges[e + 1] - edges[e]) / steps as f64);
            }
        }
        let mean = (1..n).map(|i| exact[i]).sum::<f64>() / (n - 1) as f64;
        let err = (1..n).map(|i| (exact[i] - hf[fine(i, split - 1) as usize]).abs()).sum::<f64>() / (n - 1) as f64;
        println!("mean height {mean:.1} m, mean difference {err:.2} m ({:.3}%)", 100.0 * err / mean);
        assert!(err < 0.005 * mean, "{err} m of {mean} m");
    }

    #[test]
    fn constant_uplift_gives_the_steady_state() {
        let (receiver, base, _, _, _, start) = river(24);
        let n = receiver.len();
        let link: Vec<f64> = (0..n).map(|i| if base[i] { 0.0 } else { 1.0e5 }).collect();
        let (edges, uplift) = (vec![0.0, 10.0e6, 20.0e6], vec![vec![1.0e-3f32; n]; 2]);
        let (inside, floors) = (vec![2.0e5; n], vec![Vec::new(); n]);
        let floor = |i: usize, out: &mut Vec<f64>| out.extend_from_slice(&floors[i]);
        let at = |i: usize, out: &mut [f64]| out.iter_mut().zip(&uplift).for_each(|(o, u)| *o = u[i] as f64);
        let walk = Walk { receiver: &receiver, base: &base, floor: &floor, link_yr: &link, inside_yr: &inside, edges_yr: &edges, uplift: &at, start_m: &start };
        let (z, mean, past) = walk.heights(true);
        // z = U·τ: 100 m per link, whatever the start; and erosion balances uplift.
        for (i, z) in z.iter().enumerate().take(25) {
            assert!((z - 100.0 * i as f64).abs() < 0.01, "{i}: {z}");
        }
        // Hilltops are 200 m above the river here, so the cell mean is 100 m above it.
        assert!((1..n).all(|i| (mean[i] - z[i] - 100.0).abs() < 0.01));
        let recent = &past.unwrap().eroded[0];
        assert!((1..n).all(|i| (recent[i] - 10_000.0).abs() < 1.0));
    }

    /// Fast-rising mountains end near a low snow line and are left alone by a high one.
    #[test]
    fn glaciers_hold_cold_mountains_down() {
        let (g, radius) = (Grid::new(48), 6.371e6);
        let ocean: Vec<bool> = (0..g.n).map(|i| g.dir[i].x < 0.93).collect();
        let start: Vec<f64> = ocean.iter().map(|&o| if o { -3000.0 } else { 100.0 }).collect();
        let hist = History { edges_yr: vec![0.0, 40.0e6], uplift: vec![ocean.iter().map(|&o| if o { 0.0 } else { 6.0e-4 }).collect()], start_m: start.clone(), softness: vec![1.0; g.n], grain: Vec::new() };
        let ep = ErosionParams::default();
        let solve = |cut: f64, line: Option<f64>| {
            let line = line.map(|m| vec![m; g.n]);
            solve_history(&g, radius, &start, &ocean, &hist, None, None, line.as_deref(), &ep, &AgeParams { glacier_cut: cut, ..ep.ages.clone() }, None, None, &|_, _| true).unwrap().height_m
        };
        let highest = |h: &[f64]| h.iter().copied().fold(0.0, f64::max);
        let rivers = solve(1.0, None);
        assert!(highest(&rivers) > 3500.0, "{:.0}", highest(&rivers));
        assert!(rivers == solve(0.0, Some(1500.0)) && rivers == solve(1.0, Some(9000.0)), "no glaciers, no change");
        let cold = solve(1.0, Some(1500.0));
        assert!(highest(&cold) < 0.75 * highest(&rivers), "{:.0} -> {:.0}", highest(&rivers), highest(&cold));
        assert!(highest(&solve(2.0, Some(1500.0))) < highest(&cold));
    }

    /// An inland sea still holds water when the final lake step gets a little less inflow than
    /// the solver did. (With the bed stored flat at the water level it dried up completely.)
    #[test]
    fn inland_seas_keep_their_water() {
        let g = Grid::new(48);
        let from = |i: usize| g.dir[i].z.clamp(-1.0, 1.0).acos_det();
        let ocean: Vec<bool> = (0..g.n).map(|i| from(i) > 1.0).collect();
        let sea = |i: usize| from(i) < 0.25;
        let level = 60.0;
        let area = vec![1.0; g.n];
        let cells = (0..g.n).filter(|&i| sea(i)).count() as f64;
        // The land rises from the sea to a ridge at 0.6 and falls to the ocean beyond it.
        let catchment = (0..g.n).filter(|&i| from(i) < 0.6).count() as f64;
        // Inflow for four fifths of the sea's cells.
        let (runoff, evaporation) = (vec![0.8 * cells / catchment; g.n], vec![1.0; g.n]);
        let covered = |bed: &dyn Fn(f64) -> f64| {
            let h: Vec<f64> = (0..g.n).map(|i| if ocean[i] { -100.0 } else if sea(i) { bed(-300.0 + 1200.0 * from(i)) } else { level + 400.0 * (from(i) - 0.2).min(1.0 - from(i)) }).collect();
            let lakes = crate::lakes::compute(&g, &h, &ocean, &runoff, &evaporation, &area);
            (0..g.n).filter(|&i| sea(i) && lakes.level[i] > h[i]).count() as f64
        };
        assert_eq!(covered(&|_| level), 0.0, "the flat bed's fault is gone: is this test still needed?");
        let share = covered(&|ground| under_water(ground, level)) / cells;
        assert!((0.6..=1.0).contains(&share), "{:.0}% of the sea has water", share * 100.0);
    }

    /// A 5 km wall between two cells becomes a slope; the low side and gentle land stay.
    #[test]
    fn walls_slide_down() {
        let (g, radius) = (Grid::new(320), 6.371e6);
        let start: Vec<f64> = (0..g.n).map(|i| if g.dir[i].x > 0.0 { 5500.0 } else { 500.0 }).collect();
        let mut h = start.clone();
        landslides(&g, &mut h, &vec![false; g.n], radius, STEEPEST_M);
        let mut steepest = 0.0f64;
        for i in 0..g.n {
            assert!(g.dir[i].x > 0.0 || h[i] == 500.0, "the low side moved");
            assert!(g.dir[i].x < 0.05 || h[i] == 5500.0, "land 300 km behind the wall moved");
            for &j in g.neighbors(i) {
                let far = (g.dir[i] - g.dir[j as usize]).length() * radius;
                steepest = steepest.max((h[i] - h[j as usize]) / (far / 11_000.0).powf_det(0.6));
            }
        }
        assert!((STEEPEST_M - 100.0..STEEPEST_M + 1.0).contains(&steepest), "steepest {steepest:.0} m over 11 km");
    }

    /// Worlds with drawn coasts start from old land as low as ordinary worlds do.
    #[test]
    fn drawn_coasts_start_from_the_same_low_land() {
        let mean_start = |strict: bool| {
            let mut tp = TectonicsParams { res: 64, ..Default::default() };
            tp.conditioning.strict = strict;
            let (snap, plates, _) = rg_tectonics::generate_with_model(&tp);
            let grid = Grid::new(tp.res);
            let ocean: Vec<bool> = (0..grid.n).map(|i| snap.height_m.data[grid.node_sample[i] as usize] <= 0.0).collect();
            let (hist, _) = history(&tp, &grid, &snap, &plates, &ocean, &AgeParams::default());
            let land: Vec<f64> = (0..grid.n).filter(|&i| !ocean[i]).map(|i| hist.start_m[i]).collect();
            land.iter().sum::<f64>() / land.len() as f64
        };
        let (free, drawn) = (mean_start(false), mean_start(true));
        assert!((free - drawn).abs() < 200.0, "ordinary {free:.0} m, drawn {drawn:.0} m");
    }

    /// A plateau 5 km high in low land: its rim falls no steeper than asked, its middle keeps its
    /// height.
    #[test]
    fn rims_wear_back_to_a_slope() {
        let g = Grid::new(64);
        let radius = 6.371e6;
        let from = |i: usize| g.dir[i].z.clamp(-1.0, 1.0).acos_det() * radius;
        let closed: Vec<bool> = (0..g.n).map(|i| from(i) < 1.5e6).collect();
        let mut h: Vec<f64> = closed.iter().map(|&c| if c { 5000.0 } else { 200.0 }).collect();
        wear_rims(&g, &mut h, &closed, &vec![false; g.n], 0.01 * radius);
        for i in 0..g.n {
            for &j in g.neighbors(i) {
                let j = j as usize;
                let far = (g.dir[i] - g.dir[j]).length() * radius;
                assert!((h[i] - h[j]).abs() <= 0.01 * far + 0.01, "step of {:.0} m over {:.0} km", h[i] - h[j], far / 1000.0);
            }
            assert!(closed[i] || h[i] == 200.0, "land outside moved");
            assert!(from(i) > 0.9e6 || h[i] == 5000.0, "the middle moved");
        }
    }

    /// Crust flow levels a province's region, not the ranges on it: folds raised to 7 km come out
    /// near 5 km and still stand out from their basins.
    #[test]
    fn a_levelled_province_keeps_its_ranges() {
        let g = Grid::new(128);
        let radius = 6.371e6;
        let hist = History { edges_yr: vec![0.0, 10.0e6], uplift: vec![vec![7.0e-4; g.n]], start_m: vec![0.0; g.n], softness: vec![1.0; g.n], grain: Vec::new() };
        let p = AgeParams::default();
        let pv = Provinced::new(&g, &vec![false; g.n], &hist, &[10.0e6], &p, radius, &vec![0.0; g.n]);
        // Ranges 500 m high, about 400 km apart.
        let raised: Vec<f64> = g.dir.iter().map(|d| 7000.0 + 500.0 * (d.x * 100.0).sin_det()).collect();
        let level = pv.leveller(&g, &vec![true; g.n], &vec![0; g.n], &vec![1.0; g.n], &p).level(&raised);
        let mean = level.iter().sum::<f64>() / g.n as f64;
        let near = |i: usize| g.dir[i].x.abs() < 0.3;
        let (lo, hi) = (0..g.n).filter(|&i| near(i)).fold((f64::MAX, f64::MIN), |(lo, hi), i| (lo.min(level[i]), hi.max(level[i])));
        assert!((4800.0..5500.0).contains(&mean), "mean {mean:.0} m");
        assert!(hi - lo > 700.0, "only {:.0} m of relief left", hi - lo);
    }

    /// A closed basin whose floor rises with its land has nothing to cut down to: once the
    /// start is forgotten, everything in it lies level with the floor.
    #[test]
    fn a_rising_closed_basin_goes_flat() {
        let (receiver, base, _, _, _, start) = river(24);
        let n = receiver.len();
        let link: Vec<f64> = (0..n).map(|i| if base[i] { 0.0 } else { 1.0e5 }).collect();
        let (edges, uplift) = (vec![0.0, 10.0e6, 20.0e6], vec![vec![2.0e-4f32; n]; 2]);
        let inside = vec![2.0e5; n];
        let floors: Vec<Vec<f64>> = (0..n).map(|i| if base[i] { vec![4500.0, 2500.0, 500.0] } else { Vec::new() }).collect();
        let floor = |i: usize, out: &mut Vec<f64>| out.extend_from_slice(&floors[i]);
        let at = |i: usize, out: &mut [f64]| out.iter_mut().zip(&uplift).for_each(|(o, u)| *o = u[i] as f64);
        let walk = Walk { receiver: &receiver, base: &base, floor: &floor, link_yr: &link, inside_yr: &inside, edges_yr: &edges, uplift: &at, start_m: &start };
        let (z, mean, _) = walk.heights(false);
        for i in (0..n).filter(|&i| !base[i]) {
            assert!((z[i] - 4500.0).abs() < 1.0 && (mean[i] - 4500.0).abs() < 1.0, "node {i}: {} / {}", z[i], mean[i]);
        }
    }

    /// The solver's smoothing gives what `smooth_on_sphere` gives, also for a small patch.
    #[test]
    fn blur_matches_smooth_on_sphere() {
        let (g, radius) = (Grid::new(96), 6.371e6);
        for limit in [-1.0, 0.95] {
            let nodes: Vec<u32> = (0..g.n as u32).filter(|&i| g.dir[i as usize].z > limit).collect();
            let mut all = vec![0.0f64; g.n];
            for &i in &nodes {
                all[i as usize] = 1000.0 * (1.0 + (g.dir[i as usize].x * 30.0).sin_det());
            }
            let want = smooth_on_sphere(&g, &all, 200_000.0, radius);
            let got = Bend::new(&g, 200_000.0, radius).over(&g, nodes.clone()).smooth(|k| all[nodes[k] as usize]);
            for (k, &i) in nodes.iter().enumerate() {
                assert!((got[k] - want[i as usize]).abs() < 0.01, "node {i}: {} against {}", got[k], want[i as usize]);
            }
        }
    }

    #[test]
    fn rivers_take_over_a_tableland_that_stands_too_high() {
        let g = Grid::new(32);
        // Low ground up to 1,000 km from a point, a tableland 2 km higher around it.
        let far: Vec<f64> = (0..g.n).map(|i| (g.dir[i] - g.dir[0]).length() * 6.371e6).collect();
        let start: Vec<f64> = far.iter().map(|&d| if d < 1.0e6 { 100.0 } else { 2100.0 }).collect();
        // A stream climbs 300 m per cell, so the edge should become a ramp some seven cells wide.
        let mut h = start.clone();
        capture(&g, 6.371e6, &mut h, &vec![0.0; g.n], &|_| false, &|_, _| 1.0e6, &|_, _, _, _| 300.0);
        for i in 0..g.n {
            assert!(h[i] <= start[i]);
            assert!(start[i] > 200.0 || h[i] == start[i], "low ground moved");
            assert!(g.neighbors(i).iter().all(|&j| h[j as usize] <= h[i] + 300.0 + FROZEN_M + 1e-6), "a cliff is left at node {i}");
        }
        assert!(h.iter().any(|&z| z > 100.0 && z < 2000.0), "no ramp");
        assert!(h.contains(&2100.0), "the whole tableland went");
        // Kept cells stay.
        let mut h = start.clone();
        capture(&g, 6.371e6, &mut h, &vec![0.0; g.n], &|_| true, &|_, _| 1.0e6, &|_, _, _, _| 300.0);
        assert_eq!(h, start);
    }

    /// A rest inside ground that rivers cut late is as late; one alone in old land is ordinary ground.
    #[test]
    fn rests_of_a_province_are_cut_like_the_ground_around() {
        let g = Grid::new(16);
        let (one, other) = (0, (0..g.n).max_by(|&a, &b| g.dir[a].distance(g.dir[0]).total_cmp(&g.dir[b].distance(g.dir[0]))).unwrap());
        let small: Vec<bool> = (0..g.n).map(|i| i == one || i == other || g.neighbors(other).contains(&(i as u32))).collect();
        let mut late: Vec<f64> = (0..g.n).map(|i| if small[i] { 0.9 } else { 0.0 }).collect();
        late[g.neighbors(one)[0] as usize] = 0.4;
        cut_like_around(&g, &small, &mut late);
        assert_eq!((late[one], late[other], late[g.neighbors(other)[0] as usize]), (0.4, 0.0, 0.0));
        assert_eq!(late[g.neighbors(one)[0] as usize], 0.4);
    }

    #[test]
    fn crust_holds_at_most_six_and_a_half_km() {
        assert_eq!(crust_holds(4000.0), 4000.0);
        let heights: Vec<f64> = (0..100).map(|k| crust_holds(k as f64 * 100.0)).collect();
        assert!(heights.windows(2).all(|w| w[0] < w[1]), "a river would run uphill");
        assert!(heights[99] < 6500.0);
    }

    /// Behind its first range a collision belt has ranges, lower ground and blocks that stay low, in
    /// every world. One even sheet of uplift gave 1,500 km of the same ridges.
    #[test]
    fn a_collision_belt_is_not_one_even_block() {
        let r = 6_371_000.0;
        let n = 4000;
        let around = |seed: u64, dist: f64, great: f64| -> Vec<f64> {
            // Evenly spread over the globe (Fibonacci).
            let place = |k: usize| {
                let z = 1.0 - (2.0 * k as f64 + 1.0) / n as f64;
                let (s, c) = (k as f64 * 2.399_963).sin_cos_det();
                let flat = (1.0 - z * z).sqrt();
                DVec3::new(flat * c, flat * s, z)
            };
            (0..n).map(|k| ranges_and_blocks(place(k), dist, great, r, seed)).collect()
        };
        let share = |v: &[f64], within: std::ops::Range<f64>| v.iter().filter(|x| within.contains(x)).count() as f64 / n as f64;
        for seed in [1, 3, 27, 50] {
            assert!(around(seed, 100_000.0, 1.0).iter().all(|&f| f == 1.0), "the first range stays whole");
            for great in [0.0, 1.0] {
                let v = around(seed, 700_000.0, great);
                let (low, high) = (share(&v, 0.0..0.4), share(&v, 0.9..9.0));
                assert!((0.15..0.6).contains(&low), "seed {seed}, great {great}: {low} of the belt stays low");
                assert!(high > 0.15, "seed {seed}, great {great}: {high} of the belt is ranges");
            }
            assert!(around(seed, 700_000.0, 1.0).iter().all(|&f| f <= 1.2), "the greatest plateaus can't rise much higher");
        }
    }

    /// A rim reached late stands no wall above worn-down ground behind it, and keeps its height
    /// where that ground is as high. (On seed 3 rims stood 1 km above their own plateau.)
    #[test]
    fn late_rims_stand_no_higher_than_their_plateau() {
        let r = 6_371_000.0;
        let g = Grid::new(320);
        // The province lies west of longitude 0, its rim on the last 40 km.
        let km = |i: usize| g.dir[i].y.atan2_det(g.dir[i].x) * r / 1000.0;
        let near = |i: usize| g.dir[i].x > 0.0 && g.dir[i].z.abs() < 0.3;
        let rim: Vec<bool> = (0..g.n).map(|i| near(i) && (-40.0..0.0).contains(&km(i))).collect();
        let behind = |i: usize| near(i) && km(i) < 0.0;
        for plateau in [2000.0, 3200.0] {
            let before: Vec<f64> = (0..g.n).map(|i| if rim[i] { 3200.0 } else if behind(i) { plateau } else { 1000.0 }).collect();
            let (mut h, mut mean) = (before.clone(), before.clone());
            rims_like_plateaus(&g, &mut h, &mut mean, &rim, &behind, r);
            for i in 0..g.n {
                assert!(rim[i] || h[i] == before[i], "only the rim changes");
                assert!(!rim[i] || (h[i] - plateau - RIM_M.min(3200.0 - plateau)).abs() < 1.0, "{} m beside {plateau} m", h[i]);
                assert_eq!(h[i], mean[i]);
            }
        }
    }
}
