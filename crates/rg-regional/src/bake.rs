//! The solve: route the window's own rivers, give every cell the exact height at its place on
//! its river, repeat until the rivers settle (`refine_aged` one level further down).

use rg_geo::DetMath;
use crate::fabric::Fabric;
use crate::floors;
use crate::ice::{carve, hollows, Ground};
use crate::planet::{roughness, Crossing, Planet};
use rg_geo::Window;
use glam::DVec3;
use rg_erosion::transient::{bends, crust_holds, landslides_by, plain_fall, uneven_ground, Walk, STEEPEST_M};
use rg_erosion::Network;
use rg_noise::salt;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{par_map, par_map_heavy, smoothstep};
use std::cmp::Reverse;
use std::collections::BinaryHeap;

#[derive(Clone, Debug, PartialEq)]
pub struct BakeParams {
    /// Rounds of "route rivers, then compute heights".
    pub rounds: u32,
    /// Width of the edge band in which the window fades to the planet, in planet cells (but at
    /// most an eighth of the window).
    pub band_cells: f64,
    /// Heights averaged over this many planet cells (Gaussian σ) agree with the planet's.
    pub agree_cells: f64,
    /// How strongly rock layers, faults and blocks shape the land; 0 = even ground.
    pub fabric: f64,
}

impl Default for BakeParams {
    fn default() -> Self {
        Self { rounds: 8, band_cells: 1.0, agree_cells: 1.0, fabric: 1.0 }
    }
}

/// A baked window, `n × n` samples per raster, row by row from the north-west corner.
pub struct Bake {
    pub window: Window,
    /// Ground, m above sea level (lake and sea beds included). Fjords are sea too: below 0.
    pub height_m: Vec<f32>,
    /// Which of the sea is a fjord.
    pub fjord: Vec<bool>,
    /// Water level of lakes, m; NaN where there is none.
    pub lake_level_m: Vec<f32>,
    /// Upstream area, km² (weighted by runoff, as the planet's); 0 at sea.
    pub drainage_km2: Vec<f32>,
    /// The sample each one's water flows to (itself at the end of a river).
    pub receiver: Vec<u32>,
    /// The committed rivers that enter and leave.
    pub crossings: Vec<Crossing>,
    /// Width of the edge band, m.
    pub band_m: f64,
    /// Mean height change between rounds, m: shows whether the rivers have settled.
    pub change_m: Vec<f64>,
    /// How much the uplift had to be scaled to agree with the planet (1 = not at all).
    pub scale: Vec<f32>,
    /// Root mean square of what was left to correct at the end, m (smoothed heights).
    pub corrected_m: f64,
}

impl Bake {
    /// Whether node `i` lies inside the edge band, where the raster is all the window's own.
    pub fn from_band(&self, i: usize) -> bool {
        self.window.from_edge(i) as f64 * self.window.cell_m() >= self.band_m
    }
}

/// Bake one window. The same planet, window and parameters always give the same bytes.
/// `on_round(k, of)` returns false to stop (then the result is None).
pub fn bake(planet: &Planet, w: &Window, p: &BakeParams, on_round: &dyn Fn(u32, u32) -> bool) -> Option<Bake> {
    let grid = crate::window::grid(w);
    let n = grid.n;
    let ages = &planet.input.erosion.ages;
    let seed = planet.input.erosion.seed;
    let radius = w.radius_m;
    let cell = w.cell_m();
    let edges = &planet.input.history.edges_yr;
    let epochs = edges.len() - 1;

    // --- The planet under the window ---
    let band_m = (p.band_cells * planet.cell_m()).min(w.size_m / 8.0);
    let near = planet.nodes_near(w, 2.0 * planet.cell_m());
    let mut surface: Vec<f64> = par_map(n, |i| planet.surface.macro_height(grid.dir[i]));
    drop_specks(planet, w, &grid, &near, band_m, &mut surface);
    let mut fjord = fjords(planet, w, &grid, &mut surface);
    let sea: Vec<bool> = surface.iter().map(|&h| h <= 0.0).collect();
    let Lakes { level, closed } = lakes(planet, &grid, &near, &mut surface);
    let crossings = planet.crossings(w, &near);

    // Rivers that enter bring their water along. Rivers that leave need a mouth; where two
    // leave through one cell the bigger one decides.
    let mut wet: Vec<f64> = par_map(n, |i| grid.weight[i] as f64 * 4.0 * std::f64::consts::PI * radius * radius * planet.runoff(grid.dir[i]));
    let mut leaving: Vec<Crossing> = Vec::new();
    for c in crossings.iter().filter(|c| !sea[c.at]) {
        match (c.to, leaving.iter_mut().find(|l| l.at == c.at)) {
            (None, _) => wet[c.at] += c.drainage_m2,
            (Some(_), None) => leaving.push(*c),
            (Some(_), Some(l)) if l.drainage_m2 < c.drainage_m2 => *l = *c,
            _ => {}
        }
    }
    let mouths = planet.mouths(w, &leaving);
    let mut mouth_of = vec![u32::MAX; n];
    for (k, c) in leaving.iter().enumerate() {
        mouth_of[c.at] = k as u32;
    }
    let is_mouth = |i: usize| mouth_of[i] != u32::MAX;

    // Where water leaves the picture, and where heights are given.
    let mut sink: Vec<bool> = (0..n).map(|i| sea[i] || closed[i] || is_mouth(i)).collect();
    // Committed rivers can also end on dry land (a closed basin whose lake has dried up).
    for &a in &near {
        if !planet.is_sea(a) && planet.receiver(a).is_none() && let Some((x, y)) = w.place(planet.rivers.dir[a]).filter(|&p| w.contains(p)) {
            sink[y.round() as usize * w.n + x.round() as usize] = true;
        }
    }
    let given: Vec<bool> = (0..n).map(|i| sink[i] || level[i].is_finite()).collect();
    let stands: Vec<f64> = (0..n)
        .map(|i| {
            if sea[i] {
                0.0
            } else if is_mouth(i) {
                mouths[mouth_of[i] as usize].past_m[0]
            } else if level[i].is_finite() {
                level[i] as f64
            } else {
                surface[i]
            }
        })
        .collect();

    // --- Rock and uplift ---
    // The history's cells are 31 km wide and read linearly, so a change of rock from one to the
    // next showed as a straight line on the map. Looking a few km to the side bends it.
    let under: Vec<DVec3> = par_map(n, |i| {
        let d = grid.dir[i];
        let aside = |k: u32| ASIDE_M / radius * roughness(d, radius, 60_000.0, 2_000.0, salt(seed, 82).wrapping_add(100 * k));
        (d + DVec3::new(aside(0), aside(1), aside(2))).normalize()
    });
    let band: Vec<f32> = par_map(n, |i| if sea[i] { 0.0 } else { planet.band(under[i]) as f32 });
    let (k, m): (Vec<f64>, Vec<f64>) = par_map(n, |i| planet.erodibility(under[i], band[i] as f64, 2.0 * cell)).into_iter().unzip();
    let fabric: Vec<[f32; 3]> = par_map(n, |i| {
        let f = Fabric::at(planet, grid.dir[i], cell);
        [(p.fabric * f.soft) as f32, (p.fabric * f.lift).exp_det() as f32, (p.fabric * f.head).exp_det() as f32]
    });
    let k: Vec<f64> = par_map(n, |i| k[i] * (fabric[i][0] as f64).exp_det());
    let start_m: Vec<f32> = par_map(n, |i| planet.start_m(under[i]) as f32);
    let late: Vec<f32> = par_map(n, |i| planet.late_yr(under[i]) as f32);
    let uneven: Vec<f32> = par_map(n, |i| uneven_ground(grid.dir[i], radius, cell, seed) as f32);
    // Above the stream heads nothing cuts deeper than the smallest stream would.
    let head = if p.fabric > 0.0 { 0.6 } else { 1.0 } * ages.stream_head_km2 * 1.0e6;
    // Slopes that carry no stream are evened out this often before water picks its way, over the same
    // distance at every cell size. Else each step between cells becomes a gully.
    let soil = if p.fabric > 0.0 { (4.0 * (300.0 / cell).powi_det(2)).round().clamp(1.0, 16.0) as u32 } else { 0 };
    let gather_finest_m = if p.fabric > 0.0 { (2.0 * cell).max(1_200.0) } else { 2.0 * cell };

    // Hard rock stands in steeper walls: about 27 degrees between samples 300 m apart in clay, 40 in
    // granite.
    let steepest = |i: usize| STEEPEST_M * if p.fabric > 0.0 { 1.7 * (-0.22 * fabric[i][0] as f64).exp_det().clamp(0.7, 1.3) } else { 1.0 };

    // --- Rounds ---
    // How hard flat ground is to cross, 1/8 to 8: rivers wind through the easy parts.
    let rough: Vec<f32> = par_map(n, |i| 8f64.powf_det(2.0 * roughness(grid.dir[i], radius, 12_000.0, 2.0 * cell, salt(seed, 79)) - fabric[i][0] as f64) as f32);
    // Small unevenness, −1..1. On an even slope water would run in parallel threads that never
    // meet, and the slope would stay a smooth plane; real slopes gather it into valleys.
    let uneven_slope: Vec<f32> = par_map(n, |i| roughness(grid.dir[i], radius, GATHER_M, gather_finest_m, salt(seed, 81)) as f32 - 0.9 * fabric[i][0]);
    // The first rivers already prefer soft rock and faults, else they keep the lazy angles of an even
    // slope for good. The planet's own rivers stay the lowest ground around: hard rock is raised.
    let uneven_rock: Vec<f64> = (0..n).map(|i| surface[i] + p.fabric * (0.12 * surface[i]).clamp(0.0, 150.0) * (3.0 - fabric[i][0] as f64).max(0.0)).collect();
    let guided = guide(planet, w, &near, &uneven_rock);
    drop(uneven_rock);
    let mut h: Vec<f64> = (0..n).map(|i| if given[i] { stands[i] } else { guided[i].max(0.5) }).collect();
    drop(guided);
    let mut net = Network::new(n);
    net.steer = Some(bends(&grid, &given, radius, cell, seed));
    // How much the uplift is scaled so that the window agrees with the planet.
    let mut scale = vec![1.0f64; n];
    let agree = p.agree_cells * planet.cell_m() / cell;
    let free: Vec<f64> = given.iter().map(|&g| !g as u8 as f64).collect();
    let free_share = smooth(w.n, &free, agree);
    let averaged = |v: &dyn Fn(usize) -> f64| -> Vec<f64> {
        let masked: Vec<f64> = (0..n).map(|i| if given[i] { 0.0 } else { v(i) }).collect();
        smooth(w.n, &masked, agree).iter().zip(&free_share).map(|(v, s)| v / s.max(1e-3)).collect()
    };
    let half_widths = |net: &Network| par_map(n, |i| if sea[i] { 0.0 } else { floors::half_width_m(net.area[i] * 1.0e-6, fabric[i][0] as f64, cell) });
    let mut change_m = Vec::new();
    let mut river_m_yr = vec![0.0f64; n]; // how fast rivers cut per slope
    // Fill hollows and let all water run down over `ground`.
    let find_way = |net: &mut Network, ground: &mut [f64]| {
        flood(&grid, ground, &sink, &stands, &rough);
        net.route(&grid, ground, &sea);
        for i in (0..n).filter(|&i| sink[i]) {
            net.receiver[i] = i as u32;
        }
        net.build_stack();
        net.accumulate(&wet, &sea);
    };
    for round in 0..p.rounds {
        if !on_round(round + 1, p.rounds) {
            return None;
        }
        // From the second round on: as high as the slope falls over a share of GATHER_M, and
        // less every round, so that the rivers settle.
        let steps = if round > 0 { GATHER * GATHER_M / cell * (1.0 - round as f64 / p.rounds as f64) } else { 0.0 };
        let mut even = h.clone();
        if round > 0 {
            let keep: Vec<bool> = (0..n).map(|i| given[i] || net.area[i] > head * fabric[i][2] as f64).collect();
            for _ in 0..soil {
                floors::average(&grid, &keep, &mut even);
            }
        }
        let mut ground: Vec<f64> = (0..n)
            .map(|i| {
                if given[i] {
                    return stands[i];
                }
                let fall = (h[i] - h[net.receiver[i] as usize].max(0.0)).max(0.0);
                even[i] + uneven[i] as f64 + steps * fall * uneven_slope[i] as f64
            })
            .collect();
        find_way(&mut net, &mut ground);
        let length = |i: usize| length_m(&grid, &net, i, radius);
        let mut link: Vec<f64> = par_map(n, |i| if given[i] { 0.0 } else { length(i) / (k[i] * cutting(fed(net.area[i], head * fabric[i][2] as f64, p.fabric > 0.0), m[i], p.fabric > 0.0)) });
        // Ground the sea's rivers reached only lately (see `solve_history`). The planet knows this
        // per 31 km cell; here the delay goes into the rivers, in proportion to their own travel
        // times, so the front runs up the valleys first instead of being one smooth ramp.
        let slower = delays(&net, &given, &link, &late, &|i| if is_mouth(i) { mouths[mouth_of[i] as usize].reached_yr } else { late[i] as f64 }, &averaged);
        let mut foot = vec![0.0f64; n]; // the height at the end of each cell's river
        for &i in &net.stack {
            let i = i as usize;
            if given[i] {
                foot[i] = stands[i];
                continue;
            }
            link[i] *= slower[i];
            river_m_yr[i] = length(i) / link[i];
            foot[i] = foot[net.receiver[i] as usize];
        }
        let floor = |i: usize, out: &mut Vec<f64>| {
            if is_mouth(i) {
                out.extend(&mouths[mouth_of[i] as usize].past_m);
            } else if !sea[i] {
                out.resize(epochs + 1, stands[i]);
            }
        };
        let uplift = |i: usize, out: &mut [f64]| {
            planet.uplift(under[i], band[i] as f64, surface[i], out);
            out.iter_mut().for_each(|u| *u *= scale[i] * fabric[i][1] as f64);
        };
        let start: Vec<f64> = (0..n).map(|i| start_m[i] as f64 * scale[i] * fabric[i][1] as f64).collect();
        let nothing = vec![0.0; n]; // a cell this small has no hilltops of its own
        let (bed, _, _) = Walk { receiver: &net.receiver, base: &given, floor: &floor, link_yr: &link, inside_yr: &nothing, edges_yr: edges, uplift: &uplift, start_m: &start }.heights(false);
        let before = h.clone();
        for &i in &net.stack {
            let i = i as usize;
            if !given[i] {
                let r = net.receiver[i] as usize;
                h[i] = crust_holds(bed[i]).max(h[r].max(0.0) + plain_fall(ages.plain_slope, net.area[i]) * length(i));
            }
        }
        landslides_by(&grid, &mut h, &given, radius, &steepest);
        if p.fabric > 0.0 && round >= 1 {
            // In here, so that a valley that grows into its neighbour's can take over its river.
            floors::widen(&grid, &net, &given, &half_widths(&net), radius, &mut h);
            landslides_by(&grid, &mut h, &given, radius, &steepest);
        }
        change_m.push((0..n).map(|i| (h[i] - before[i]).abs()).sum::<f64>() / n as f64);
        if round + 1 < p.rounds {
            // Relief above the river's end, wanted against solved.
            let (solved, wanted) = (averaged(&|i| h[i] - foot[i]), averaged(&|i| surface[i] - foot[i]));
            scale = par_map(n, |i| {
                let ratio = (wanted[i].max(5.0) / solved[i].max(5.0)).powf_det(0.7).clamp(0.5, 2.0);
                (scale[i] * ratio).clamp(0.05, 20.0)
            });
        }
    }

    let ev = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    let evo = ev("RG_EVO", 0.0) > 0.0;
    let mut risen: Vec<f64> = Vec::new();
    if evo {
        use crate::evolve::{coarser, evolve, finer, Rules};
        let t0 = std::time::Instant::now();
        let lift: Vec<f64> = (0..n).map(|i| fabric[i][1] as f64).collect();
        let soft = ev("RG_SOFT", 1.0);
        let k: Vec<f64> = (0..n).map(|i| k[i] * ((soft - 1.0) * fabric[i][0] as f64).exp_det()).collect();
        let steep: Vec<f64> = (0..n).map(|i| ev("RG_STEEP", 0.7) * (-0.1 * fabric[i][0] as f64).exp_det()).collect();
        let hd = ev("RG_HEAD", 0.5) * 1.0e6;
        let law = |a: f64, m: f64| cutting(a.max(hd), m, true);
        for (b, steps) in [(4usize, ev("RG_S4", 100.0) as usize), (2, ev("RG_S2", 60.0) as usize), (1, ev("RG_S1", 30.0) as usize)] {
            let c = w.n / b;
            let f = |v: &[f64]| coarser(w.n, b, v);
            let is: Vec<f64> = given.iter().map(|&g| g as u8 as f64).collect();
            let stand: Vec<f64> = (0..n).map(|i| if given[i] { stands[i] } else { 0.0 }).collect();
            let (is, stand) = (f(&is), f(&stand));
            let fixed: Vec<bool> = is.iter().map(|&g| g > 0.0).collect();
            let mut now = f(&h);
            for i in 0..c * c {
                if fixed[i] {
                    now[i] = stand[i] / is[i];
                }
            }
            let wet: Vec<f64> = f(&wet).iter().map(|v| v * (b * b) as f64).collect();
            let (surf, k, m, lift, steep) = (f(&surface), f(&k), f(&m), f(&lift), f(&steep));
            let r = Rules { n: c, cell: cell * b as f64, given: &fixed, surface: &surf, agree: agree / b as f64, lift: &lift, k: &k, m: &m, wet: &wet, steepest: &steep, river_law: &law };
            let start = now.clone();
            let rise = evolve(&r, &mut now, steps, seed ^ b as u64);
            if b == 1 {
                risen = rise;
            }
            // What changed goes onto the finer land; at the start the finer land has nothing of its own.
            let up = finer(c, &now, w.n);
            let _ = start;
            for i in (0..n).filter(|&i| !given[i]) {
                h[i] = up[i].max(0.5) + if b > 1 { 0.3 * uneven[i] as f64 } else { 0.0 };
            }
            eprintln!("evolve {b}: {:.1} s", t0.elapsed().as_secs_f64());
        }
        let mut ground = h.clone();
        find_way(&mut net, &mut ground);
        for i in (0..n).filter(|&i| !given[i]) {
            h[i] = ground[i];
            river_m_yr[i] = k[i] * law(net.area[i], m[i]);
        }
    }

    if p.fabric > 0.0 && !evo {
        // Mountains have deeper valleys than these already.
        let middle = averaged(&|i| h[i]);
        let hilly = averaged(&|i| (h[i] - middle[i]).abs());
        let deep_m = par_map(n, |i| p.fabric / (1.0 + (hilly[i] / 60.0).powi_det(2)) * floors::cut_into_plains_m(grid.dir[i], radius, surface[i], fabric[i][0] as f64, seed));
        let fresh = floors::young_valleys(&net, &given, &|i| length_m(&grid, &net, i, radius), &deep_m);
        (0..n).for_each(|i| h[i] += fresh[i]);
    }

    // --- The same planet: what still differs over about a planet cell goes ---
    let off = averaged(&|i| h[i] - surface[i]);
    let corrected_m = (off.iter().zip(&free).map(|(o, f)| o * o * f).sum::<f64>() / free.iter().sum::<f64>().max(1.0)).sqrt();
    for i in (0..n).filter(|&i| !given[i]) {
        h[i] = (h[i] - off[i]).max(1.0);
    }
    // Rivers have to keep falling. `lowest`: the least a cell can have above its river's end.
    // Where a river cuts down through high ground it leaves a slot: the walls slide, and then
    // the river carries that away too.
    let mut lowest = stands.clone();
    for &i in &net.stack {
        let i = i as usize;
        if !given[i] {
            lowest[i] = lowest[net.receiver[i] as usize] + LEAST_FALL_M;
        }
    }
    for pass in 0..2 {
        if pass > 0 {
            landslides_by(&grid, &mut h, &given, radius, &steepest);
        }
        keep_falling(&net, &given, &lowest, None, &mut h);
    }
    let from_edge_m = |i: usize| w.from_edge(i) as f64 * cell;

    // --- Glaciers ---
    let mut level = level;
    let ice = planet.input.ice.as_ref().and_then(|age| {
        let mut ice_in = vec![0.0; n];
        for c in crossings.iter().filter(|c| c.to.is_none() && !given[c.at]) {
            ice_in[c.at] += planet.ice_m2(c.from, grid.dir[c.at], age);
        }
        let now = |i: usize| {
            if evo {
                return risen[i] / planet.ice_speed(under[i]);
            }
            let mut u = vec![0.0; epochs];
            planet.uplift(under[i], band[i] as f64, surface[i], &mut u);
            u[0] * scale[i] * fabric[i][1] as f64 / planet.ice_speed(under[i])
        };
        let rises = par_map(n, now);
        let ground = Ground {
            side: w.n,
            grid: &grid,
            net: &net,
            height_m: &h,
            given: &given,
            sea: &sea,
            leaves: &(0..n).map(is_mouth).collect::<Vec<_>>(),
            // The solve's rivers had the glaciers' help. Here the ice cuts on its own account; with
            // the uplift slowed as much, the rivers' valleys stay as they are.
            river_m_yr: &par_map(n, |i| river_m_yr[i] / planet.ice_speed(under[i])),
            uplift_m_yr: &rises,
            rain: &par_map(n, |i| planet.runoff(grid.dir[i])),
            ice_in_m2: &ice_in,
        };
        let by = if evo { crate::ice::thickness(planet, w, &ground, age).map(|t| (0..n).map(|i| t[i].min(h[i] + 0.89 * t[i])).collect()) } else { carve(planet, w, &ground, age) };
        by.map(|by| (by, rises, age.fjords))
    });
    if let Some((by, rises, fjords)) = ice {
        let mut bed: Vec<f64> = (0..n).map(|i| h[i] - by[i]).collect();
        landslides_by(&grid, &mut bed, &given, radius, &steepest);
        // Rivers carry what rises, as they did before the ice.
        let mut gravel: Vec<f64> = (0..n).map(|i| if given[i] { 0.0 } else { rises[i] * cell * cell }).collect();
        for c in crossings.iter().filter(|c| c.to.is_none() && !given[c.at]) {
            gravel[c.at] += rises[c.at] * c.drainage_m2;
        }
        for &i in net.stack.iter().rev() {
            let r = net.receiver[i as usize];
            if r != i {
                gravel[r as usize] += gravel[i as usize];
            }
        }
        // The sea comes in where it may. Older lakes stay as large as the planet made them, and a
        // dry basin stays dry.
        let dug = hollows(&net, &bed, &given, &stands, &|i| is_mouth(i) || (sea[i] && fjords), cell * cell, &gravel);
        // Lakes and fjords end where the window starts to fade into the planet; a fjord needs its
        // whole way to the sea.
        let mut deep = vec![0.0; n];
        for &i in &net.stack {
            let i = i as usize;
            let r = net.receiver[i] as usize;
            let of_sea = sea[dug.sill[i] as usize];
            if !given[i] && (!of_sea || sea[r] || fjord[r]) {
                deep[i] = dug.deep_m[i] * smoothstep(band_m, 1.5 * band_m, from_edge_m(i));
                fjord[i] = of_sea && deep[i] > 0.0;
            }
        }
        // What the valleys lost comes back as rebound of the whole country, so the window keeps the
        // planet's height. `top`: the water where there is a hollow, else the ground.
        let sill = |i: usize| dug.sill[i] as usize;
        let ground = |top: &[f64], i: usize| if sill(i) == i { top[i] } else if deep[i] > 0.0 { top[sill(i)] - deep[i] } else { top[sill(i)].max(lowest[i]) };
        let mut top: Vec<f64> = (0..n).map(|i| if given[i] { stands[i] } else { bed[i] }).collect();
        let lost = averaged(&|i| if given[i] { 0.0 } else { h[i] - ground(&top, i) });
        (0..n).filter(|&i| !given[i]).for_each(|i| top[i] += lost[i]);
        keep_falling(&net, &given, &lowest, Some(&dug.sill), &mut top);
        // The rebound made some walls too steep again.
        let mut slid: Vec<f64> = (0..n).map(|i| ground(&top, i)).collect();
        landslides_by(&grid, &mut slid, &given, radius, &steepest);
        (0..n).filter(|&i| !given[i] && sill(i) == i).for_each(|i| top[i] = slid[i]);
        keep_falling(&net, &given, &lowest, Some(&dug.sill), &mut top);
        for i in (0..n).filter(|&i| !given[i]) {
            h[i] = ground(&top, i);
            if deep[i] > 0.0 && !fjord[i] {
                level[i] = top[sill(i)] as f32;
            }
        }
    }

    if p.fabric > 0.0 && ev("RG_WIDEN", 1.0) > 0.0 {
        if evo {
            let wet: Vec<bool> = (0..n).map(|i| given[i] || fjord[i] || level[i].is_finite()).collect();
            floors::fill(&grid, w.n, cell, &net, &wet, &half_widths(&net), &mut h);
        } else {
            floors::widen(&grid, &net, &given, &half_widths(&net), radius, &mut h);
        }
        // Undercut walls slide. Side rivers come down to the new floor.
        let lakes: Vec<bool> = (0..n).map(|i| given[i] || fjord[i] || level[i].is_finite()).collect();
        landslides_by(&grid, &mut h, &lakes, radius, &steepest);
        // Nothing is averaged here: crests would lose their edges, and streams would have to saw slots
        // through what the average leaves in their way (rows of dots on every valley wall).
        floors::open_corners(&grid, &net, &(0..n).map(|i| net.area[i] > 2.0e6).collect::<Vec<_>>(), &lakes, &mut h);
        // All this moved divides, so the rivers find their way once more over the finished land. What
        // is still hollow then fills up.
        let mut ground: Vec<f64> = (0..n)
            .map(|i| if given[i] { stands[i] } else if fjord[i] { 0.0 } else if level[i].is_finite() { level[i] as f64 } else { h[i] })
            .collect();
        let water = ground.clone();
        find_way(&mut net, &mut ground);
        // Lakes keep their level, so their way out is cut down to it.
        for &i in &net.stack {
            let i = i as usize;
            if lakes[i] {
                ground[i] = water[i];
            }
            lowest[i] = if lakes[i] { water[i] } else { lowest[net.receiver[i] as usize] + LEAST_FALL_M };
        }
        keep_falling(&net, &lakes, &lowest, None, &mut ground);
        // Between two parts of one lake the ground is level.
        for &i in net.stack.iter().rev() {
            let r = net.receiver[i as usize] as usize;
            if !lakes[r] {
                ground[r] = ground[r].min(ground[i as usize]);
            }
        }
        (0..n).filter(|&i| !lakes[i]).for_each(|i| h[i] = ground[i]);
    }

    // Edge band, and beds under water: the planet's surface. Land stays land.
    let height_m = (0..n)
        .map(|i| {
            if sea[i] || (given[i] && level[i].is_finite() && !is_mouth(i)) {
                return surface[i] as f32;
            }
            if fjord[i] || level[i].is_finite() || from_edge_m(i) >= band_m {
                return h[i] as f32;
            }
            let own = smoothstep(0.0, 1.0, from_edge_m(i) / band_m);
            (surface[i] + (h[i] - surface[i]) * own).max(surface[i].min(0.5)) as f32
        })
        .collect();
    Some(Bake {
        window: *w,
        height_m,
        lake_level_m: level,
        drainage_km2: net.area.iter().zip(&fjord).map(|(a, &f)| if f { 0.0 } else { (a * 1.0e-6) as f32 }).collect(),
        receiver: net.receiver,
        fjord,
        crossings,
        band_m,
        change_m,
        scale: scale.iter().map(|&s| s as f32).collect(),
        corrected_m,
    })
}

/// Every cell stands at least a little above the next one downstream. `lowest`: the least a cell can
/// have. `sill`: in a hollow, the cell that holds the water back; it counts for the whole hollow.
fn keep_falling(net: &Network, given: &[bool], lowest: &[f64], sill: Option<&[u32]>, top: &mut [f64]) {
    let sill = |i: usize| sill.map_or(i, |s| s[i] as usize);
    (0..top.len()).filter(|&i| !given[i]).for_each(|i| top[i] = top[i].max(lowest[i]));
    for &i in net.stack.iter().rev() {
        let i = i as usize;
        let next = sill(net.receiver[i] as usize);
        if sill(i) == i && !given[next] {
            top[next] = top[next].min(top[i] - LEAST_FALL_M).max(lowest[next]);
        }
    }
}

/// Per-node values in, their averages over about a planet cell out.
type Averaged<'a> = dyn Fn(&dyn Fn(usize) -> f64) -> Vec<f64> + 'a;

/// By how much each link's travel time is stretched so that, on average, changes arrive as late
/// as the planet says. `from_yr`: arrival at a river's end.
fn delays(net: &Network, given: &[bool], link: &[f64], late: &[f32], from_yr: &dyn Fn(usize) -> f64, averaged: &Averaged) -> Vec<f64> {
    let n = link.len();
    if late.iter().all(|&l| l <= 0.0) {
        return vec![1.0; n];
    }
    let (mut own, mut from) = (vec![0.0; n], vec![0.0; n]);
    for &i in &net.stack {
        let i = i as usize;
        if given[i] {
            from[i] = from_yr(i);
        } else {
            let r = net.receiver[i] as usize;
            own[i] = own[r] + link[i];
            from[i] = from[r];
        }
    }
    let (usual, wanted) = (averaged(&|i| own[i]), averaged(&|i| (late[i] as f64 - from[i]).max(0.0)));
    (0..n).map(|i| (wanted[i] / usual[i].max(1.0e4)).clamp(1.0, 50.0)).collect()
}

/// Fill hollows so that every cell drains to a sink (Priority-Flood, Barnes et al. 2014, as
/// `rg_erosion::priority_flood_fill`). The fall across filled ground varies with `rough`, so
/// the way out winds; with the same fall everywhere it ran dead straight along the grid.
fn flood(grid: &Grid, h: &mut [f64], sink: &[bool], stands: &[f64], rough: &[f32]) {
    // Whole tenths of a micrometre: a heap needs an exact order.
    let key = |h: f64| Reverse((h * 1.0e7) as i64);
    let mut done = sink.to_vec();
    let mut heap: BinaryHeap<(Reverse<i64>, Reverse<u32>)> = BinaryHeap::new();
    let mut height = h.to_vec();
    for i in (0..grid.n).filter(|&i| sink[i] && grid.neighbors(i).iter().any(|&j| !sink[j as usize])) {
        height[i] = stands[i];
        heap.push((key(stands[i]), Reverse(i as u32)));
    }
    while let Some((_, Reverse(c))) = heap.pop() {
        for &j in grid.neighbors(c as usize) {
            let j = j as usize;
            if !std::mem::replace(&mut done[j], true) {
                let far = (grid.dir[c as usize] - grid.dir[j]).length();
                height[j] = height[j].max(height[c as usize] + FLAT_FALL * far * rough[j] as f64);
                heap.push((key(height[j]), Reverse(j as u32)));
            }
        }
    }
    for i in (0..grid.n).filter(|&i| !sink[i]) {
        h[i] = height[i];
    }
}

/// Longest wave of the unevenness that gathers water into valleys, m, and its height as a share
/// of the slope's own fall over that length.
const GATHER_M: f64 = 8_000.0;
const GATHER: f64 = 0.3;

/// How far aside rock and uplift are read, m, at most.
const ASIDE_M: f64 = 25_000.0;

/// The upstream area that sets the slope. On hillsides above the first stream slopes go on getting
/// steeper up to the crest, only less so than along rivers (Alps: 11 degrees where 2 km² flow
/// together, 24 at the top). With one slope for all of them ridges were flat-topped and valleys
/// faded out uphill like the veins of a fern.
fn fed(area: f64, head: f64, steeper: bool) -> f64 {
    if area >= head {
        area
    } else if steeper {
        // Nearly the same slope all over a hillside: broad faces instead of gullies side by side.
        head * (0.2 + 0.8 * (area / head).powi_det(2))
    } else {
        head
    }
}

/// How fast water cuts per slope, for an upstream area in m². Rivers follow a power law. The steep
/// valleys above them are scoured by debris flows, and their slope depends far less on how much land
/// they drain (Stock & Dietrich 2003, 2006). With the rivers' law all the way up, side valleys were half
/// as steep as real ones and the height was all in the last kilometre below the crest: the same small
/// ridge everywhere, standing on flat valleys.
fn cutting(area: f64, m: f64, debris: bool) -> f64 {
    /// From here on it is a river, m².
    const RIVER: f64 = 200.0e6;
    const DEBRIS: f64 = 0.25;
    if debris && area < RIVER && DEBRIS < m {
        RIVER.powf_det(m) * (area / RIVER).powf_det(DEBRIS)
    } else {
        area.powf_det(m)
    }
}

fn length_m(grid: &Grid, net: &Network, i: usize, radius: f64) -> f64 {
    ((grid.dir[i] - grid.dir[net.receiver[i] as usize]).length() * radius).max(1.0)
}

/// Every cell stands at least this much above the next one downstream, m.
const LEAST_FALL_M: f64 = 0.02;

/// Fall across filled ground, m per radian: about 1 mm per km.
const FLAT_FALL: f64 = 6_371.0e-3;

struct Lakes {
    /// Water level, m; NaN = dry.
    level: Vec<f32>,
    /// Lakes without an outflow.
    closed: Vec<bool>,
}

/// The bends of a coast cut off ponds of sea water and islets that no cell of the planet knows.
/// Rivers would end in such a pond, so it becomes land; islets smaller than this many samples go.
const LEAST_ISLET: usize = 12;

fn drop_specks(planet: &Planet, w: &Window, grid: &Grid, near: &[usize], band_m: f64, surface: &mut [f64]) {
    let sea: Vec<bool> = surface.iter().map(|&h| h <= 0.0).collect();
    // Pieces that hold a cell's centre, or go on outside the window, are real.
    let mut real: Vec<bool> = (0..sea.len()).map(|i| (w.from_edge(i) as f64) * w.cell_m() < band_m).collect();
    let mut centre = vec![false; sea.len()];
    for &a in near {
        if let Some((x, y)) = w.place(planet.rivers.dir[a]).filter(|&p| w.contains(p)) {
            let i = y.round() as usize * w.n + x.round() as usize;
            centre[i] = sea[i] == planet.is_sea(a);
            real[i] |= centre[i];
        }
    }
    let mut seen = vec![false; sea.len()];
    for start in 0..sea.len() {
        if seen[start] {
            continue;
        }
        seen[start] = true;
        let (mut piece, mut k, mut is_real) = (vec![start], 0, false);
        while k < piece.len() {
            is_real |= real[piece[k]];
            for &j in grid.neighbors(piece[k]) {
                let j = j as usize;
                if sea[j] == sea[start] && !seen[j] {
                    seen[j] = true;
                    piece.push(j);
                }
            }
            k += 1;
        }
        // Close to the edge too, a few samples of water that end inside the window are no sea.
        let speck = piece.len() < LEAST_ISLET && !piece.iter().any(|&i| centre[i] || w.from_edge(i) == 0);
        if speck || (!is_real && (sea[start] || piece.len() < LEAST_ISLET)) {
            let to = if sea[start] { 1.0 } else { -1.0 };
            piece.iter().for_each(|&i| surface[i] = to);
        }
    }
}

/// The planet's fjords: their beds in `surface`, and where they are. The rivers find them as sea.
fn fjords(planet: &Planet, w: &Window, grid: &Grid, surface: &mut [f64]) -> Vec<bool> {
    /// Shores wander by up to this share of the half width, over about this many metres.
    const UNEVEN: f64 = 0.35;
    const UNEVEN_M: f64 = 6_000.0;
    let cell = w.cell_m();
    // How far each sample is inside a fjord: 0 at the shore, 1 in the middle, and the depth there.
    let mut inside = vec![(0.0f64, 0.0f64); surface.len()];
    for line in &planet.input.fjords {
        for pair in line.windows(2) {
            let (Some(p), Some(q)) = (w.place(pair[0].dir), w.place(pair[1].dir)) else { continue };
            let reach = (1.0 + UNEVEN) * pair[0].half_m.max(pair[1].half_m) / cell;
            let last = (w.n - 1) as f64;
            let (left, right) = (p.0.min(q.0) - reach, p.0.max(q.0) + reach);
            let (top, bottom) = (p.1.min(q.1) - reach, p.1.max(q.1) + reach);
            if right < 0.0 || bottom < 0.0 || left > last || top > last {
                continue;
            }
            let (dx, dy) = (q.0 - p.0, q.1 - p.1);
            for y in top.max(0.0).ceil() as usize..=bottom.min(last) as usize {
                for x in left.max(0.0).ceil() as usize..=right.min(last) as usize {
                    let (ex, ey) = (x as f64 - p.0, y as f64 - p.1);
                    let t = ((ex * dx + ey * dy) / (dx * dx + dy * dy).max(1e-12)).clamp(0.0, 1.0);
                    let mix = |a: f64, b: f64| a + (b - a) * t;
                    let i = y * w.n + x;
                    // At the edge as wide as the globe's, which goes on there.
                    let own = smoothstep(0.0, 0.1 * last, w.from_edge(i) as f64);
                    let uneven = UNEVEN * own * roughness(grid.dir[i], w.radius_m, UNEVEN_M, 2.0 * cell, salt(planet.input.erosion.seed, 83));
                    let half = mix(pair[0].half_m, pair[1].half_m) * (1.0 + uneven);
                    let far = (ex - t * dx).hypot_det(ey - t * dy) * cell;
                    let share = 1.0 - far / half.max(1.0);
                    if share > inside[i].0 {
                        inside[i] = (share, mix(pair[0].depth_m, pair[1].depth_m));
                    }
                }
            }
        }
    }
    let is = |i: usize| inside[i].0 > 0.0;
    let out: Vec<bool> = (0..surface.len()).map(|i| is(i) && surface[i] > 0.0).collect();
    for i in (0..surface.len()).filter(|&i| out[i]) {
        // Steep sides, flat bottom.
        surface[i] = -(inside[i].1 * (1.0 - (1.0 - inside[i].0).powi_det(4))).max(5.0);
    }
    out
}

/// The planet's lakes with the shores the globe shows, and beds below their water in `surface`.
fn lakes(planet: &Planet, grid: &Grid, near: &[usize], surface: &mut [f64]) -> Lakes {
    let n = surface.len();
    let any = near.iter().any(|&a| !planet.is_sea(a) && planet.lake_depth(a) > 0.0);
    if !any {
        return Lakes { level: vec![f32::NAN; n], closed: vec![false; n] };
    }
    let found: Vec<(f32, u8)> = par_map(n, |i| {
        if surface[i] <= 0.0 || rg_terrain::lake_share(&planet.input.lakes, grid.dir[i]) <= 0.0 {
            return (f32::NAN, 0);
        }
        let (mut level, mut ends) = (f64::MIN, 0);
        for a in rg_erosion::transient::corners(&planet.rivers, grid.dir[i]).0 {
            let a = a as usize;
            if !planet.is_sea(a) && planet.lake_depth(a) > 0.0 {
                level = level.max(planet.height(a) + planet.lake_depth(a));
                ends |= planet.receiver(a).is_none() as u8;
            }
        }
        if level > f64::MIN { (level as f32, ends) } else { (f32::NAN, 0) }
    });
    for (bed, (level, _)) in surface.iter_mut().zip(&found).filter(|(_, f)| f.0.is_finite()) {
        *bed = bed.min(*level as f64 - 1.0);
    }
    Lakes { level: found.iter().map(|f| f.0).collect(), closed: found.iter().map(|f| f.1 != 0).collect() }
}

/// The first ground to route on: the planet's surface, drawn down to the committed rivers near
/// them. The lines are bent by noise, because they run along the planet's own grid.
fn guide(planet: &Planet, w: &Window, near: &[usize], surface: &[f64]) -> Vec<f64> {
    let cell = w.cell_m();
    let reach = planet.cell_m() / cell;
    let (r, seed) = (w.radius_m, planet.input.erosion.seed);
    let sway = 0.45 * reach;
    let bend: Vec<(f64, f64)> = par_map(surface.len(), |i| {
        let d = w.dir((i % w.n) as f64, (i / w.n) as f64);
        let one = |k: u32| sway * roughness(d, r, 3.0 * planet.cell_m(), 2.0 * cell, salt(seed, 78).wrapping_add(100 * k));
        (one(0), one(1))
    });
    // Hills of its own, in proportion to the planet's slope: something for streams to start in.
    let n = w.n;
    let mut out: Vec<f64> = par_map(surface.len(), |i| {
        let (x, y) = (i % n, i / n);
        let (l, r_, t, b) = (x.saturating_sub(1), (x + 1).min(n - 1), y.saturating_sub(1), (y + 1).min(n - 1));
        let slope = (surface[y * n + r_] - surface[y * n + l]).hypot_det(surface[b * n + x] - surface[t * n + x]) / 2.0;
        surface[i] + (10.0 + 0.6 * slope * reach) * roughness(w.dir(x as f64, y as f64), r, 2.0 * planet.cell_m(), 2.0 * cell, salt(seed, 80))
    });
    for &a in near {
        let Some(b) = planet.receiver(a) else { continue };
        if planet.drainage_m2(a) < 3.0 * planet.cell_m().powi_det(2) {
            continue;
        }
        let (Some(p), Some(q)) = (w.place(planet.rivers.dir[a]), w.place(planet.rivers.dir[b])) else { continue };
        let (from, to) = (planet.height(a), planet.height(b).max(0.0));
        let (dx, dy) = (q.0 - p.0, q.1 - p.1);
        let range = |a: f64, b: f64| {
            let last = (w.n - 1) as f64;
            ((a.min(b) - reach - sway).clamp(0.0, last) as usize)..=((a.max(b) + reach + sway).clamp(0.0, last) as usize)
        };
        for y in range(p.1, q.1) {
            for x in range(p.0, q.0) {
                let i = y * w.n + x;
                let (px, py) = (x as f64 + bend[i].0 - p.0, y as f64 + bend[i].1 - p.1);
                let along = ((px * dx + py * dy) / (dx * dx + dy * dy)).clamp(0.0, 1.0);
                let away = (px - along * dx).hypot_det(py - along * dy) / reach;
                if away < 1.0 {
                    let line = from + (to - from) * along;
                    let pull = (1.0 - away) * (1.0 - away);
                    let start = out[i];
                    out[i] = start.min(start + (line - start) * pull);
                }
            }
        }
    }
    out
}

/// Gaussian smoothing (three box averages) of an `n × n` raster; `sigma` in cells. Outside the
/// raster counts as 0: divide by the smoothed mask.
pub(crate) fn smooth(n: usize, v: &[f64], sigma: f64) -> Vec<f64> {
    // Three boxes of half-width r have variance r(r + 1).
    let r = ((sigma * sigma + 0.25).sqrt() - 0.5).round().max(1.0) as usize;
    let mut now = v.to_vec();
    for _ in 0..3 {
        for _axis in 0..2 {
            // Average along rows and write transposed, so two passes do both directions.
            let rows: Vec<Vec<f64>> = par_map_heavy(n, |y| {
                let row = &now[y * n..(y + 1) * n];
                let mut sum: f64 = row[..r.min(n)].iter().sum();
                (0..n)
                    .map(|x| {
                        if x + r < n {
                            sum += row[x + r];
                        }
                        if x > r {
                            sum -= row[x - r - 1];
                        }
                        sum / (2 * r + 1) as f64
                    })
                    .collect()
            });
            now = par_map(n * n, |i| rows[i % n][i / n]);
        }
    }
    now
}
