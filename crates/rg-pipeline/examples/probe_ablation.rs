//! Which part of the pipeline makes the land look the way it does? (foundations audit, 2026-12-22)
//!
//! Erodes one seed several times, each time with one input swapped out, and scores every
//! result with the same code at the same cell size as real Earth (~31 km at res 320).
//! Nothing here feeds back into generation: it calls the public solver with other inputs.
//!
//! ```text
//! cargo run -p rg-pipeline --release --example probe_ablation -- <seed> <out_dir> <variant,variant,...> [earth.f32]
//! ```
//!
//! `earth.f32` = raw little-endian f32, 3600 × 1800, row 0 = north, column 0 = 180° W: GMT's
//! `earth_relief_06m_p` (SRTM15+, Tozer et al. 2019) unpacked. Needed for the `earth*` variants.
//!
//! Variants (all at `RG_RES`, default 320 = Normal):
//! - `tect`      the tectonic surface before erosion (scaled to the same mean height)
//! - `base`      the shipped pipeline (tectonics → climate → erosion)
//! - `pipe`      `rg_pipeline::generate` itself: above res 320 this is Normal + refinement
//! - `flatstart` as base, but the tectonic land relief is squashed to 2% before eroding
//! - `otherstart` as base, but the starting land relief is another seed's
//! - `nobelt`    uniform uplift (no convergent belts)
//! - `noklith`, `norunoff`, `nolakes`, `norho8`, `jitter` one input off / on
//! - `myr3`, `myr120` ... that many Myr instead of 30
//! - `uelev`     uplift ∝ tectonic height (the legacy source), so `relief.rs` shapes the land
//! - `mini`      this file's own small solver on base's uplift (no lakes): control for the next two
//! - `sed`       as mini, with deposition (Yuan et al. 2019, G = 1)
//! - `sedbasin`  as sed, on uplift with foreland basins that subside
//! - `earth`     Earth's cell means; `earthpt` one 11 km sample per cell (a rougher bracket)
//! - `earthU50`, `earthU200` ... our solver on Earth's land, with the uplift that would hold
//!   Earth's relief, blurred to that many km: "the right uplift, our erosion"
//! - `earthS50m1` ... our solver for 1 Myr on Earth's heights blurred to 50 km: "the right
//!   structure, not forgotten"
#[path = "common/mod.rs"]
mod common;
use rg_geo::DetMath;
use common::env;
use glam::DVec3;
use rg_erosion::{ErosionParams, Network, UpliftSource};
use rg_geo::CubeField;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::par_map;
use rg_tectonics::TectonicSnapshot;

const R: f64 = 6_371_000.0;

/// One land surface on the solver's nodes, ready to be scored and drawn.
struct Surface {
    h: Vec<f64>,
    /// Nodes to leave out of the scores (Earth's ice sheets).
    skip: Vec<bool>,
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let seed: u64 = a[0].parse().expect("seed");
    let out = std::path::PathBuf::from(&a[1]);
    std::fs::create_dir_all(&out).unwrap();
    let earth = a.get(3).map(|p| read_earth(p));

    let mut p = rg_pipeline::WorldParams::default();
    p.tectonics.seed = seed;
    p.erosion.seed = seed;
    if let Some(r) = env("RG_RES") {
        p.tectonics.res = r;
    }
    let grid = Grid::new(p.tectonics.res);
    let snap = rg_tectonics::generate(&p.tectonics);
    let climate = Climate::on(&p, &snap);

    println!("{}", Scores::header());
    let mut base: Option<Vec<f64>> = None;
    for name in a[2].split(',') {
        let t0 = std::time::Instant::now();
        let s = variant(name, &p, &grid, &snap, &climate, earth.as_deref());
        let sc = Scores::of(&grid, &s);
        // Agreement with base over land (Pearson r), to see which inputs the land remembers.
        let r = base.as_ref().map(|b| correlation(b, &s.h)).unwrap_or(f64::NAN);
        println!("{} {:>6.3}  {:.0} s", sc.row(name), r, t0.elapsed().as_secs_f64());
        if name == "base" {
            // Must equal `world_hash`'s height_m, or this isn't the shipped pipeline.
            eprintln!("base height hash {:016x}", height_hash(&grid, &s.h));
            base = Some(s.h.clone());
        }
        draw(&grid, &s.h, &out.join(format!("s{seed}-{name}.png")));
    }
}

/// Erosion's climate inputs, computed once on the tectonic surface as the pipeline does.
struct Climate {
    rel_runoff: CubeField<f32>,
    runoff_mm: CubeField<f32>,
    net_evap: CubeField<f32>,
}

impl Climate {
    fn on(p: &rg_pipeline::WorldParams, t: &TectonicSnapshot) -> Self {
        let heights = rg_climate::LatLonGrid::from_cube_field(&t.height_m, rg_pipeline::CLIMATE_W, rg_pipeline::CLIMATE_H);
        let c = rg_climate::climate(&p.planet, &rg_climate::ClimateInput { height_m: heights, crest_m: None });
        let wb = rg_pipeline::water_balance(&p.planet, &c, &t.height_m);
        let mean = wb.mean_land_runoff_mm.max(1.0) as f32;
        let rel_runoff = CubeField { res: wb.runoff_mm.res, data: wb.runoff_mm.data.iter().map(|v| v / mean).collect() };
        let net_evap = CubeField { res: wb.pet_mm.res, data: wb.pet_mm.data.iter().zip(&wb.precip_mm.data).map(|(e, p)| e - p).collect() };
        Climate { rel_runoff, runoff_mm: wb.runoff_mm, net_evap }
    }
}

fn variant(name: &str, p: &rg_pipeline::WorldParams, grid: &Grid, snap: &TectonicSnapshot, c: &Climate, earth: Option<&[f32]>) -> Surface {
    let nodes = |f: &CubeField<f32>| -> Vec<f64> { (0..grid.n).map(|i| f.data[grid.node_sample[i] as usize] as f64).collect() };
    let plain = |h: Vec<f64>| Surface { skip: vec![false; h.len()], h };
    // The shipped erosion, with tweaked parameters and/or snapshot.
    let ship = |ep: &ErosionParams, t: &TectonicSnapshot, runoff: bool| {
        let lakes = ep.lakes.then_some((&c.runoff_mm, &c.net_evap));
        rg_erosion::erode_climate(t, p.tectonics.radius_m, ep, runoff.then_some(&c.rel_runoff), lakes)
    };
    let with = |f: &dyn Fn(&mut ErosionParams)| {
        let mut ep = p.erosion.clone();
        f(&mut ep);
        plain(nodes(&ship(&ep, snap, true).height_m))
    };
    match name {
        "tect" => plain(calibrated(grid, nodes(&snap.height_m))),
        "base" => with(&|_| {}),
        "pipe" => plain(nodes(&rg_pipeline::generate(p).tectonics.height_m)),
        "flatstart" => {
            let mut t = snap.clone();
            t.height_m.data.iter_mut().for_each(|h| {
                if *h > 0.0 {
                    *h = 1.0 + 0.02 * *h
                }
            });
            plain(nodes(&ship(&p.erosion, &t, true).height_m))
        }
        "otherstart" => {
            let mut tp = p.tectonics.clone();
            tp.seed += 1000;
            let other = rg_tectonics::generate(&tp);
            let mut t = snap.clone();
            for (h, o) in t.height_m.data.iter_mut().zip(&other.height_m.data) {
                if *h > 0.0 {
                    *h = 1.0 + 0.3 * o.abs();
                }
            }
            plain(nodes(&ship(&p.erosion, &t, true).height_m))
        }
        "nobelt" => with(&|e| e.uplift_max_mm_yr = 0.0),
        "noklith" => with(&|e| e.k_variability = 0.0),
        "norunoff" => plain(nodes(&ship(&p.erosion, snap, false).height_m)),
        "nolakes" => with(&|e| e.lakes = false),
        "norho8" => with(&|e| e.rho8 = false),
        "jitter" => with(&|e| e.node_jitter = 0.35),
        _ if name.starts_with("myr") => {
            let myr: f64 = name["myr".len()..].parse().expect("myr<number>");
            with(&|e| e.duration_myr = myr)
        }
        "uelev" => with(&|e| e.uplift_source = UpliftSource::Elevation),
        "mini" | "sed" | "sedbasin" => {
            let r = ship(&p.erosion, snap, true);
            let h0 = nodes(&snap.height_m);
            let ocean: Vec<bool> = h0.iter().map(|&h| h <= 0.0).collect();
            let mut u: Vec<f64> = nodes(&r.uplift_mm_yr).iter().map(|u| u * 1e-3).collect();
            if name == "sedbasin" {
                subside_forelands(grid, snap, &ocean, &mut u);
            }
            let g = if name == "mini" { 0.0 } else { 1.0 };
            let wet: Vec<f64> = (0..grid.n).map(|i| c.rel_runoff.sample(grid.dir[i]).clamp(0.02, 6.0) as f64).collect();
            plain(calibrated(grid, mini_solve(grid, h0, &ocean, &u, &wet, &p.erosion, g)))
        }
        "earth" => earth_cells(grid, earth.expect("needs earth.f32"), true),
        "earthpt" => earth_cells(grid, earth.expect("needs earth.f32"), false),
        _ if name.starts_with("earthU") => {
            let sigma_km: f64 = name["earthU".len()..].parse().expect("earthU<km>");
            let e = earth_cells(grid, earth.expect("needs earth.f32"), true);
            let ocean: Vec<bool> = e.h.iter().map(|&h| h <= 0.0).collect();
            // The uplift that holds Earth's own surface steady, then blurred so only the
            // broad pattern is given and every valley is the solver's own.
            let k = vec![p.erosion.k; grid.n];
            let (u, _) = rg_erosion::invert_uplift(grid, R, &e.h, &ocean, &k, None, None, &p.erosion);
            let u: Vec<f64> = blur_land(grid, &u, &ocean, sigma_km).iter().map(|v| v.max(1e-6)).collect();
            let mut h: Vec<f64> = (0..grid.n).map(|i| if ocean[i] { e.h[i] } else { 100.0 + 50.0 * hash01(i) }).collect();
            rg_erosion::solve_full(grid, R, &mut h, &ocean, &u, &k, None, None, None, &p.erosion);
            Surface { h: calibrated(grid, h), skip: e.skip }
        }
        _ if name.starts_with("earthS") => {
            // `earthS<km>m<Myr>`: start from Earth's heights blurred to that many km and erode
            // only briefly, with a slow uniform uplift, so the structure isn't forgotten.
            let (sigma, myr) = name["earthS".len()..].split_once('m').expect("earthS<km>m<Myr>");
            let e = earth_cells(grid, earth.expect("needs earth.f32"), true);
            let ocean: Vec<bool> = e.h.iter().map(|&h| h <= 0.0).collect();
            let smooth = blur_land(grid, &e.h, &ocean, sigma.parse().unwrap());
            let mut h: Vec<f64> = (0..grid.n).map(|i| if ocean[i] { e.h[i] } else { smooth[i] + 20.0 * hash01(i) }).collect();
            let ep = ErosionParams { duration_myr: myr.parse().unwrap(), ..p.erosion.clone() };
            let (u, k) = (vec![0.15e-3; grid.n], vec![ep.k; grid.n]);
            rg_erosion::solve_full(grid, R, &mut h, &ocean, &u, &k, None, None, None, &ep);
            Surface { h: calibrated(grid, h), skip: e.skip }
        }
        _ => panic!("unknown variant {name}"),
    }
}

/// Scale land so its area-weighted mean is 656 m, the pipeline's own calibration target.
fn calibrated(grid: &Grid, mut h: Vec<f64>) -> Vec<f64> {
    let (mut s, mut w) = (0.0, 0.0);
    for i in (0..grid.n).filter(|&i| h[i] > 0.0) {
        s += h[i] * grid.weight[i] as f64;
        w += grid.weight[i] as f64;
    }
    let f = 656.0 * w / s.max(1e-9);
    h.iter_mut().filter(|v| **v > 0.0).for_each(|v| *v *= f);
    h
}

/// Stream power with sediment deposition, `∂h/∂t = U − K·A^m·S + (G/A)·∫(U − ∂h/∂t) dA`
/// (Yuan et al. 2019), solved by repeating Braun & Willett's implicit pass with the sediment
/// term from the previous sweep. `G = 0` is plain stream power. No lakes: pits are filled.
fn mini_solve(grid: &Grid, mut h: Vec<f64>, ocean: &[bool], u: &[f64], wet: &[f64], p: &ErosionParams, g: f64) -> Vec<f64> {
    let n = grid.n;
    let cell: Vec<f64> = grid.weight.iter().map(|w| *w as f64 * 4.0 * std::f64::consts::PI * R * R).collect();
    let water: Vec<f64> = cell.iter().zip(wet).map(|(a, w)| a * w).collect();
    let mut net = Network::new(n);
    net.rho8_seed = Some(p.seed);
    let dt = p.duration_myr * 1e6 / p.steps as f64;
    let mut unsettled = 0.0f64;
    for _ in 0..p.steps {
        rg_erosion::priority_flood_fill(grid, &mut h, ocean);
        net.route(grid, &h, ocean);
        net.build_stack();
        net.accumulate(&cell, ocean);
        let area = net.area.clone();
        net.accumulate(&water, ocean);
        let start = h.clone();
        for _ in 0..if g > 0.0 { 60 } else { 1 } {
            // Rock removed from each cell in this step, and the sum of it passing each node.
            let removed: Vec<f64> = (0..n).map(|i| if ocean[i] { 0.0 } else { (start[i] + u[i] * dt - h[i]) * cell[i] }).collect();
            let mut flux = removed.clone();
            for &i in net.stack.iter().rev() {
                let r = net.receiver[i as usize] as usize;
                if r != i as usize {
                    flux[r] += flux[i as usize];
                }
            }
            unsettled = 0.0;
            for &i in &net.stack {
                let i = i as usize;
                if ocean[i] {
                    continue;
                }
                let r = net.receiver[i] as usize;
                let hr = if ocean[r] { 0.0 } else { h[r] };
                let l = (grid.dir[i] - grid.dir[r]).length() * R;
                let f = p.k * dt * net.area[i].powf_det(p.m) / l.max(1.0);
                // The cell's own share of the flux is implicit; the upstream share is lagged.
                let own = g * cell[i] / area[i];
                let raised = start[i] + u[i] * dt;
                let upstream = g * (flux[i] - removed[i]) / area[i];
                let new = (raised * (1.0 + own) + upstream + f * hr) / (1.0 + f + own);
                unsettled = unsettled.max((new - h[i]).abs());
                h[i] = new.max(0.1);
            }
            if unsettled < 1.0 {
                break;
            }
        }
    }
    if g > 0.0 {
        eprintln!("deposition: largest height change in the last sweep {unsettled:.1} m");
    }
    rg_erosion::priority_flood_fill(grid, &mut h, ocean);
    h
}

/// Flexural forelands, crudely: about 250–700 km from a convergent boundary the ground sinks
/// instead of rising (Ganges, Po, Persian Gulf).
fn subside_forelands(grid: &Grid, snap: &TectonicSnapshot, ocean: &[bool], u: &mut [f64]) {
    let seeds: Vec<u32> = (0..grid.n as u32)
        .filter(|&i| snap.boundary.data[grid.node_sample[i as usize] as usize] == rg_tectonics::boundary_class::CONVERGENT)
        .collect();
    let near = grid.nearest_source(&seeds, (900e3 / R) as f32);
    for i in (0..grid.n).filter(|&i| !ocean[i] && near.src[i] != u32::MAX) {
        let d = near.dist_rad[i] as f64 * R / 1000.0;
        let w = (-((d - 480.0) / 130.0).powi_det(2)).exp_det();
        u[i] = u[i] * (1.0 - w) - 0.05e-3 * w;
    }
}

/// Blur a land field to about σ km by repeated neighbour averaging that ignores the sea.
fn blur_land(grid: &Grid, v: &[f64], ocean: &[bool], sigma_km: f64) -> Vec<f64> {
    let cell_km = std::f64::consts::FRAC_PI_2 * R / 1000.0 / grid.res as f64;
    // One 3×3 box pass has σ² = 2/3 cell² per axis.
    let passes = (1.5 * (sigma_km / cell_km).powi_det(2)).round().max(1.0) as usize;
    let mut f = v.to_vec();
    for _ in 0..passes {
        f = par_map(grid.n, |i| {
            if ocean[i] {
                return 0.0;
            }
            let (mut s, mut c) = (f[i], 1.0);
            for &j in grid.neighbors(i).iter().filter(|&&j| !ocean[j as usize]) {
                s += f[j as usize];
                c += 1.0;
            }
            s / c
        });
    }
    f
}

fn hash01(i: usize) -> f64 {
    let mut z = (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    (z >> 11) as f64 / (1u64 << 53) as f64
}

const EW: usize = 3600;
const EH: usize = 1800;

fn read_earth(path: &str) -> Vec<f32> {
    let b = std::fs::read(path).expect("earth.f32");
    assert_eq!(b.len(), EW * EH * 4, "expected 3600 x 1800 f32");
    b.chunks_exact(4).map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect()
}

/// Earth on our nodes: the mean of every 0.1° pixel nearest to each node, or one pixel.
fn earth_cells(grid: &Grid, e: &[f32], mean: bool) -> Surface {
    let (mut s, mut w) = (vec![0.0f64; grid.n], vec![0.0f64; grid.n]);
    if mean {
        for r in 0..EH {
            let lat = (90.0 - (r as f64 + 0.5) * 0.1).to_radians();
            for c in 0..EW {
                let lon = (-180.0 + (c as f64 + 0.5) * 0.1).to_radians();
                let i = grid.nearest_node(DVec3::new(lat.cos_det() * lon.cos_det(), lat.cos_det() * lon.sin_det(), lat.sin_det()));
                s[i] += e[r * EW + c] as f64 * lat.cos_det();
                w[i] += lat.cos_det();
            }
        }
    }
    let ll = |i: usize| (grid.dir[i].z.asin_det().to_degrees(), grid.dir[i].y.atan2_det(grid.dir[i].x).to_degrees());
    let pixel = |i: usize| {
        let (lat, lon) = ll(i);
        let r = ((90.0 - lat) * 10.0).floor().clamp(0.0, EH as f64 - 1.0) as usize;
        let c = ((lon + 180.0) * 10.0).floor().rem_euclid(EW as f64) as usize;
        e[r * EW + c] as f64
    };
    let h = (0..grid.n).map(|i| if w[i] > 0.0 { s[i] / w[i] } else { pixel(i) }).collect();
    // Ice sheets: Antarctica, and Greenland as a rough outline that spares Iceland and Ellesmere.
    let skip = (0..grid.n)
        .map(|i| {
            let (la, lo) = ll(i);
            la < -60.0 || (la > 59.5 && lo > -57.0 && lo < -17.0 && !(la < 67.0 && lo > -26.0)) || (la > 75.0 && lo > -68.0 && lo < -11.0)
        })
        .collect();
    Surface { h, skip }
}

/// The same fingerprint as `examples/world_hash.rs`.
fn height_hash(grid: &Grid, h: &[f64]) -> u64 {
    grid.sample_node
        .iter()
        .flat_map(|&n| (h[n as usize] as f32).to_bits().to_le_bytes())
        .fold(0xcbf2_9ce4_8422_2325u64, |acc, b| (acc ^ b as u64).wrapping_mul(0x0100_0000_01b3))
}

fn correlation(a: &[f64], b: &[f64]) -> f64 {
    let v: Vec<(f64, f64)> = a.iter().zip(b).filter(|(x, y)| **x > 0.0 && **y > 0.0).map(|(x, y)| (*x, *y)).collect();
    let n = v.len() as f64;
    let (mx, my) = (v.iter().map(|p| p.0).sum::<f64>() / n, v.iter().map(|p| p.1).sum::<f64>() / n);
    let (mut xy, mut xx, mut yy) = (0.0, 0.0, 0.0);
    for (x, y) in v {
        xy += (x - mx) * (y - my);
        xx += (x - mx).powi_det(2);
        yy += (y - my).powi_det(2);
    }
    xy / (xx * yy).sqrt()
}

/// Position of each value in sorted order, for a rank correlation.
fn ranks(v: &[f64]) -> Vec<f64> {
    let mut order: Vec<usize> = (0..v.len()).collect();
    order.sort_by(|&a, &b| v[a].total_cmp(&v[b]));
    let mut r = vec![0.0; v.len()];
    order.iter().enumerate().for_each(|(k, &i)| r[i] = k as f64 + 1.0);
    r
}

/// The scorecard. Everything is measured on land nodes at the solver's own cell size.
struct Scores {
    median: f64,
    above: [f64; 3],
    /// Share of land whose 150 km window has under 100 m of relief.
    plains: f64,
    /// Share of land above 1 km whose 150 km window has under 400 m of relief (plateaus).
    high_flat: f64,
    relief: [f64; 3],
    /// Rms height difference at 31 km (m), then at longer distances relative to it.
    lag: [f64; 5],
    /// Share of land nodes higher than all their neighbours.
    peaks: f64,
    /// Rank correlation of height with distance from the sea ("every interior is a dome").
    coast_rho: f64,
    fabric: f64,
    /// Share of the plains (as above) that lie in connected patches over 300,000 km².
    big_plains: f64,
    /// Median of |height − mean of the 8 neighbours| over the 150 km relief: how much of the
    /// relief is one-cell ridges and valleys, wherever you look.
    veins: f64,
}

impl Scores {
    fn header() -> String {
        "variant     median  >1km  >2km  >4km | plains highflat | relief p10  p50  p90 | dh@31 62/31 125/31 500/31 2000/31 | peaks coast fabric bigplain veins  r(base)".into()
    }

    fn row(&self, name: &str) -> String {
        format!(
            "{name:<11} {:6.0} {:5.1} {:5.1} {:5.1} | {:5.1}% {:6.1}%  | {:9.0} {:5.0} {:5.0} | {:5.0} {:5.2} {:6.2} {:6.2} {:7.2} | {:5.2} {:5.2} {:5.2} {:7.0}% {:5.3}",
            self.median,
            self.above[0],
            self.above[1],
            self.above[2],
            self.plains,
            self.high_flat,
            self.relief[0],
            self.relief[1],
            self.relief[2],
            self.lag[0],
            self.lag[1],
            self.lag[2],
            self.lag[3],
            self.lag[4],
            self.peaks,
            self.coast_rho,
            self.fabric,
            self.big_plains,
            self.veins
        )
    }

    fn of(grid: &Grid, s: &Surface) -> Scores {
        let h = &s.h;
        let land: Vec<usize> = (0..grid.n).filter(|&i| h[i] > 0.0 && !s.skip[i]).collect();
        let wsum: f64 = land.iter().map(|&i| grid.weight[i] as f64).sum();
        let share = |f: &dyn Fn(usize) -> bool| 100.0 * land.iter().filter(|&&i| f(i)).map(|&i| grid.weight[i] as f64).sum::<f64>() / wsum;
        // Relief: highest minus lowest land in the 5×5 window (about 150 km across).
        let relief: Vec<f64> = par_map(grid.n, |i| {
            if h[i] <= 0.0 {
                return 0.0;
            }
            let (mut lo, mut hi) = (h[i], h[i]);
            for &j in grid.neighbors(i) {
                for &k in grid.neighbors(j as usize) {
                    let v = h[k as usize];
                    if v > 0.0 {
                        (lo, hi) = (lo.min(v), hi.max(v));
                    }
                }
            }
            hi - lo
        });
        let q = |f: f64, values: &[f64]| {
            let mut v: Vec<f64> = land.iter().map(|&i| values[i]).collect();
            v.sort_by(f64::total_cmp);
            v[((v.len() - 1) as f64 * f) as usize]
        };

        // Structure function: rms height difference between land points a fixed distance apart.
        let lag = [31e3, 62e3, 125e3, 500e3, 2000e3].map(|dist: f64| {
            let (mut sum, mut n) = (0.0, 0.0);
            for (k, &i) in land.iter().enumerate().step_by(3) {
                let d = grid.dir[i];
                let east = DVec3::Z.cross(d).normalize_or(DVec3::X);
                let az = std::f64::consts::TAU * hash01(k);
                let t = east * az.cos_det() + d.cross(east) * az.sin_det();
                let j = grid.nearest_node(d * (dist / R).cos_det() + t * (dist / R).sin_det());
                if j != i && h[j] > 0.0 && !s.skip[j] {
                    sum += (h[i] - h[j]).powi_det(2);
                    n += 1.0;
                }
            }
            (sum / f64::max(n, 1.0)).sqrt()
        });

        let sea: Vec<u32> = (0..grid.n as u32).filter(|&i| h[i as usize] <= 0.0).collect();
        let near = grid.nearest_source(&sea, std::f64::consts::PI as f32);
        let from_sea: Vec<f64> = land.iter().map(|&i| near.dist_rad[i] as f64).collect();
        let height: Vec<f64> = land.iter().map(|&i| h[i]).collect();
        Scores {
            median: q(0.5, h),
            above: [share(&|i| h[i] > 1000.0), share(&|i| h[i] > 2000.0), share(&|i| h[i] > 4000.0)],
            plains: share(&|i| relief[i] < 100.0),
            high_flat: share(&|i| h[i] > 1000.0 && relief[i] < 400.0),
            relief: [q(0.1, &relief), q(0.5, &relief), q(0.9, &relief)],
            lag: [lag[0], lag[1] / lag[0], lag[2] / lag[0], lag[3] / lag[0], lag[4] / lag[0]],
            peaks: share(&|i| grid.neighbors(i).iter().all(|&j| h[j as usize] < h[i])),
            coast_rho: correlation(&ranks(&from_sea), &ranks(&height)),
            fabric: fabric(grid, h, &s.skip, &relief),
            big_plains: {
                let is_plain = |i: usize| h[i] > 0.0 && !s.skip[i] && relief[i] < 100.0;
                let km2 = |i: usize| grid.weight[i] as f64 * 510.1e6;
                let mut seen = vec![false; grid.n];
                let (mut big, mut all) = (0.0, 0.0);
                for start in (0..grid.n).filter(|&i| is_plain(i)) {
                    if seen[start] {
                        continue;
                    }
                    seen[start] = true;
                    let (mut stack, mut patch) = (vec![start], 0.0);
                    while let Some(i) = stack.pop() {
                        patch += km2(i);
                        for &j in grid.neighbors(i) {
                            let j = j as usize;
                            if !seen[j] && is_plain(j) {
                                seen[j] = true;
                                stack.push(j);
                            }
                        }
                    }
                    all += patch;
                    if patch > 300_000.0 {
                        big += patch;
                    }
                }
                100.0 * big / f64::max(all, 1.0)
            },
            veins: {
                let v: Vec<f64> = par_map(grid.n, |i| {
                    let nb = grid.neighbors(i);
                    if nb.iter().any(|&j| h[j as usize] <= 0.0) {
                        return f64::NAN; // the coast itself would count as a step
                    }
                    (h[i] - nb.iter().map(|&j| h[j as usize]).sum::<f64>() / nb.len() as f64).abs() / relief[i].max(1.0)
                });
                let mut v: Vec<f64> = land.iter().map(|&i| v[i]).filter(|x| x.is_finite()).collect();
                v.sort_by(f64::total_cmp);
                v[v.len() / 2]
            },
        }
    }
}

/// How parallel the relief is in rugged land: mean structure-tensor coherence within ~200 km
/// (0 = no preferred direction, 1 = one direction). Fold belts and long ranges score high.
fn fabric(grid: &Grid, h: &[f64], skip: &[bool], relief: &[f64]) -> f64 {
    let res = grid.res as i64;
    let probe = CubeField::<u8>::new(grid.res);
    let node = |f: rg_geo::CubeFace, i: i64, j: i64| grid.sample_node[probe.index(f, i as u32, j as u32)] as usize;
    let (mut sum, mut n) = (0.0, 0.0);
    for a in (0..grid.n).step_by(7).filter(|&a| relief[a] > 800.0 && !skip[a]) {
        let (f, i, j) = grid.node_face_ij(a);
        let (i, j) = (i as i64, j as i64);
        if i < 5 || j < 5 || i > res - 5 || j > res - 5 {
            continue;
        }
        let (mut xx, mut yy, mut xy) = (0.0, 0.0, 0.0);
        for dj in -3..=3i64 {
            for di in -3..=3i64 {
                let g = |x: i64, y: i64| h[node(f, i + di + x, j + dj + y)].max(0.0);
                // Sobel gradient: smooths one-cell noise across the slope.
                let gx = g(1, 0) - g(-1, 0) + 0.5 * (g(1, 1) - g(-1, 1) + g(1, -1) - g(-1, -1));
                let gy = g(0, 1) - g(0, -1) + 0.5 * (g(1, 1) - g(1, -1) + g(-1, 1) - g(-1, -1));
                xx += gx * gx;
                yy += gy * gy;
                xy += gx * gy;
            }
        }
        if xx + yy > 0.0 {
            sum += ((xx - yy).powi_det(2) + 4.0 * xy * xy).sqrt() / (xx + yy);
            n += 1.0;
        }
    }
    sum / f64::max(n, 1.0)
}

/// World map (`RG_PNG_W` wide, default 2880): the same tint and hillshade for every surface, Earth included.
fn draw(grid: &Grid, h: &[f64], path: &std::path::Path) {
    let w: usize = env("RG_PNG_W").unwrap_or(2880);
    let ht = w / 2;
    let mut f = CubeField::<f32>::new(grid.res);
    for (k, v) in f.data.iter_mut().enumerate() {
        *v = h[grid.sample_node[k] as usize] as f32;
    }
    let lat_of = |y: usize| std::f64::consts::PI * (0.5 - (y as f64 + 0.5) / ht as f64);
    let z: Vec<f64> = par_map(w * ht, |k| {
        let lat = lat_of(k / w);
        let lon = std::f64::consts::TAU * (((k % w) as f64 + 0.5) / w as f64 - 0.5);
        let d = DVec3::new(lat.cos_det() * lon.cos_det(), lat.cos_det() * lon.sin_det(), lat.sin_det());
        // As the app does: bicubic, but the bicubic overshoot may not move the coast.
        let (smooth, drained) = (f.sample_smooth(d), f.sample_drained(d));
        if (smooth > 0.0) == (drained > 0.0) { smooth } else { drained }
    });
    let ramp = [
        (0.0, [96.0, 140.0, 96.0]),
        (200.0, [128.0, 160.0, 100.0]),
        (600.0, [190.0, 184.0, 122.0]),
        (1500.0, [186.0, 146.0, 98.0]),
        (3000.0, [150.0, 110.0, 88.0]),
        (4500.0, [235.0, 232.0, 230.0]),
        (9000.0, [255.0, 255.0, 255.0]),
    ];
    let mut img = vec![0u8; w * ht * 3];
    for y in 0..ht {
        let dy = std::f64::consts::PI * R / ht as f64;
        let dx = std::f64::consts::TAU * R * lat_of(y).cos_det().max(0.05) / w as f64;
        for x in 0..w {
            let at = |xx: usize, yy: usize| z[yy * w + xx].max(0.0);
            let v = z[y * w + x];
            let gx = (at((x + 1) % w, y) - at((x + w - 1) % w, y)) / (2.0 * dx);
            let gy = (at(x, y.saturating_sub(1)) - at(x, (y + 1).min(ht - 1))) / (2.0 * dy);
            let n = DVec3::new(-gx * 25.0, -gy * 25.0, 1.0).normalize();
            let shade = 0.35 + 0.9 * n.dot(DVec3::new(-0.5, 0.5, 0.7).normalize()).max(0.0);
            let c = if v <= 0.0 {
                let t = (-v / 6000.0).min(1.0);
                [120.0 - 70.0 * t, 160.0 - 80.0 * t, 200.0 - 70.0 * t]
            } else {
                let k = ramp.windows(2).position(|r| v < r[1].0).unwrap_or(ramp.len() - 2);
                let (a, b) = (ramp[k], ramp[k + 1]);
                let t = ((v - a.0) / (b.0 - a.0)).min(1.0);
                [0, 1, 2].map(|q| (a.1[q] + (b.1[q] - a.1[q]) * t) * shade)
            };
            for q in 0..3 {
                img[(y * w + x) * 3 + q] = c[q].clamp(0.0, 255.0) as u8;
            }
        }
    }
    let file = std::fs::File::create(path).unwrap();
    let mut enc = png::Encoder::new(std::io::BufWriter::new(file), w as u32, ht as u32);
    enc.set_color(png::ColorType::Rgb);
    enc.write_header().unwrap().write_image_data(&img).unwrap();
}
