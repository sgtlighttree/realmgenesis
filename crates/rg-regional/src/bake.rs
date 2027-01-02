//! One window, from the planet to finished ground: what the planet says about it, the rock, the solve
//! ([`crate::evolve`]), glaciers, valley floors, and the edge that fades into the planet.

use rg_geo::DetMath;
use crate::fabric::Fabric;
use crate::floors;
use crate::evolve::{coarser, evolve, finer, Rules, CREEP, HEADWARD};
use crate::ice::{hollows, thickness, Ground};
use crate::planet::{roughness, Crossing, Planet};
use crate::shape::{from_none, times, LandShape};
use crate::strata::Strata;
use rg_geo::Window;
use glam::DVec3;
use rg_erosion::transient::{landslides_by, uneven_ground, STEEPEST_M};
use rg_erosion::Network;
use rg_noise::salt;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{par_map, par_map_heavy, smoothstep};
use std::cmp::Reverse;
use std::collections::BinaryHeap;

#[derive(Clone, Debug, PartialEq)]
pub struct BakeParams {
    /// Width of the edge band in which the window fades to the planet, in planet cells (but at
    /// most an eighth of the window).
    pub band_cells: f64,
    /// Heights averaged over this many planet cells (Gaussian σ) agree with the planet's.
    pub agree_cells: f64,
    /// How strongly rock layers, faults and blocks shape the land; 0 = even ground.
    pub fabric: f64,
    /// What the author wants more or less of.
    pub shape: LandShape,
}

impl Default for BakeParams {
    fn default() -> Self {
        Self { band_cells: 1.0, agree_cells: 1.0, fabric: 1.0, shape: LandShape::default() }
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
    /// Root mean square of what was left to correct at the end, m (smoothed heights).
    pub corrected_m: f64,
}

impl Bake {
    /// Whether node `i` lies inside the edge band, where the raster is all the window's own.
    pub fn from_band(&self, i: usize) -> bool {
        self.window.from_edge(i) as f64 * self.window.cell_m() >= self.band_m
    }
}

/// The rock under each sample.
pub(crate) struct Rock {
    /// Where the history is read.
    pub under: Vec<DVec3>,
    /// How fast rivers cut: `k · area^m`.
    pub k: Vec<f64>,
    pub m: Vec<f64>,
    /// How soft it is, how fast it rises, and how much land its smallest streams need.
    pub fabric: Vec<[f32; 3]>,
    pub head_m2: Vec<f64>,
}

pub(crate) fn rock(planet: &Planet, grid: &Grid, w: &Window, sea: &[bool], strength: f64, shape: &LandShape) -> Rock {
    let (n, seed, radius, cell) = (grid.n, planet.input.erosion.seed, w.radius_m, w.cell_m());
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
        let f = Fabric::at(planet, grid.dir[i], cell, shape);
        [(strength * f.soft) as f32, (strength * f.lift).exp_det() as f32, (strength * f.head).exp_det() as f32]
    });
    let k: Vec<f64> = par_map(n, |i| k[i] * (fabric[i][0] as f64).exp_det());
    // Above the stream heads nothing cuts deeper than the smallest stream would.
    // Areas count by their rain, but dry country is bare and has at least as many gullies as wet.
    let head = HEAD_M2 * times(shape.valleys, 12.0, 0.15);
    let head_m2: Vec<f64> = par_map(n, |i| head * fabric[i][2] as f64 * planet.runoff(grid.dir[i]).min(1.0));
    Rock { under, k, m, fabric, head_m2 }
}

/// Hard rock stands in steeper walls: about 27 degrees between samples 300 m apart in clay, 40 in
/// granite.
pub(crate) fn steepest(soft: f64, shape: &LandShape) -> f64 {
    lean(shape) * 1.7 * STEEPEST_M * (-0.22 * soft).exp_det().clamp(0.7, 1.3)
}

/// How steep the author lets slopes be, as a share of what is natural.
pub(crate) fn lean(shape: &LandShape) -> f64 {
    times(shape.slopes, 0.4, 1.35)
}

/// Bake one window. The same planet, window and parameters always give the same bytes.
/// `on_round(k, of)` returns false to stop (then the result is None).
pub fn bake(planet: &Planet, w: &Window, p: &BakeParams, on_round: &dyn Fn(u32, u32) -> bool) -> Option<Bake> {
    bake_with_first(planet, w, p, on_round, None)
}

/// [`bake`], which also hands over a rough version when about a quarter is done: the large valleys are
/// in their places then. The end is the same with it or without.
pub fn bake_with_first(planet: &Planet, w: &Window, p: &BakeParams, on_round: &dyn Fn(u32, u32) -> bool, first: Option<&dyn Fn(Bake)>) -> Option<Bake> {
    let grid = crate::window::grid(w);
    let n = grid.n;
    let seed = planet.input.erosion.seed;
    let radius = w.radius_m;
    let cell = w.cell_m();

    // --- The planet under the window ---
    let band_m = (p.band_cells * planet.cell_m()).min(w.size_m / 8.0);
    let near = planet.nodes_near(w, 2.0 * planet.cell_m());
    let mut surface: Vec<f64> = par_map(n, |i| planet.surface.macro_height(grid.dir[i]));
    drop_specks(planet, w, &grid, &near, band_m, &mut surface);
    let (fjord, to_middle) = fjords(planet, w, &grid, &mut surface);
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
                mouths[mouth_of[i] as usize]
            } else if level[i].is_finite() {
                level[i] as f64
            } else {
                surface[i]
            }
        })
        .collect();

    // --- Rock and uplift ---
    let Rock { under, k, m, fabric, head_m2 } = rock(planet, &grid, w, &sea, p.fabric, &p.shape);
    let uneven: Vec<f32> = par_map(n, |i| uneven_ground(grid.dir[i], radius, cell, seed) as f32);
    let steepest = |i: usize| steepest(fabric[i][0] as f64, &p.shape);
    let strata = Strata::new(&grid, radius, &p.shape, seed);

    // --- The land wears down ---
    // How hard flat ground is to cross, 1/8 to 8: rivers wind through the easy parts.
    let rough: Vec<f32> = par_map(n, |i| 8f64.powf_det(2.0 * roughness(grid.dir[i], radius, 12_000.0, 2.0 * cell, salt(seed, 79)) - fabric[i][0] as f64) as f32);
    // The first rivers already prefer soft rock and faults, else they keep the lazy angles of an even
    // slope for good. The planet's own rivers stay the lowest ground around: hard rock is raised.
    let uneven_rock: Vec<f64> = (0..n).map(|i| surface[i] + p.fabric * (0.12 * surface[i]).clamp(0.0, 150.0) * (3.0 - fabric[i][0] as f64).max(0.0)).collect();
    let guided = guide(planet, w, &near, &uneven_rock);
    drop(uneven_rock);
    let mut h: Vec<f64> = (0..n).map(|i| if given[i] { stands[i] } else { guided[i].max(0.5) }).collect();
    drop(guided);
    let agree = p.agree_cells * planet.cell_m() / cell;
    let free: Vec<f64> = given.iter().map(|&g| !g as u8 as f64).collect();
    let free_share = smooth(w.n, &free, agree);
    let averaged = |v: &dyn Fn(usize) -> f64| -> Vec<f64> {
        let masked: Vec<f64> = (0..n).map(|i| if given[i] { 0.0 } else { v(i) }).collect();
        smooth(w.n, &masked, agree).iter().zip(&free_share).map(|(v, s)| v / s.max(1e-3)).collect()
    };
    let half_widths = |net: &Network| par_map(n, |i| if sea[i] { 0.0 } else { floors::half_width_m(net.area[i] * 1.0e-6, fabric[i][0] as f64, cell) });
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
    // From the solver's heights to the finished land: young valleys, ice, flat floors, rivers that fall.
    // `risen`: how fast the ground rises, m/yr.
    let finished = |mut h: Vec<f64>, risen: &[f64]| -> Bake {
        let (mut net, mut fjord, mut level) = (Network::new(n), fjord.clone(), level.clone());
        let mut ground = h.clone();
        find_way(&mut net, &mut ground);
        (0..n).filter(|&i| !given[i]).for_each(|i| h[i] = ground[i]);

        if p.fabric > 0.0 {
            // Mountains have deeper valleys than these already.
            let middle = averaged(&|i| h[i]);
            let hilly = averaged(&|i| (h[i] - middle[i]).abs());
            let much = from_none(p.shape.lowlands, 3.5);
            let deep_m = par_map(n, |i| much * p.fabric / (1.0 + (hilly[i] / 60.0).powi_det(2)) * floors::cut_into_plains_m(grid.dir[i], radius, surface[i], fabric[i][0] as f64, seed));
            let fresh = floors::young_valleys(&net, &given, &|i| length_m(&grid, &net, i, radius), &deep_m);
            (0..n).for_each(|i| h[i] += fresh[i]);
            if p.shape.lowlands != 0 {
                // What hills plains have already, too.
                let more = if much > 1.0 { 0.8 * (much - 1.0) } else { 0.85 * (much - 1.0) };
                for i in (0..n).filter(|&i| !given[i]) {
                    // A plain just above the sea has no room for deep valleys.
                    let room = (0.4 * middle[i] / hilly[i].max(1.0) - 1.0).max(0.0);
                    h[i] = (h[i] + more.min(room) / (1.0 + (hilly[i] / 60.0).powi_det(2)) * (h[i] - middle[i])).max(0.5);
                }
            }
        }

        // --- The same planet: what still differs over about a planet cell goes ---
        let off = averaged(&|i| h[i] - surface[i]);
        let corrected_m = (off.iter().zip(&free).map(|(o, f)| o * o * f).sum::<f64>() / free.iter().sum::<f64>().max(1.0)).sqrt();
        for i in (0..n).filter(|&i| !given[i]) {
            h[i] = (h[i] - off[i]).max(1.0);
        }
        // Once is enough for natural land, not for the hills and valleys an author can ask for.
        for _ in 0..if p.shape.is_natural() { 0 } else { 2 } {
            let off = averaged(&|i| h[i] - surface[i]);
            (0..n).filter(|&i| !given[i]).for_each(|i| h[i] = (h[i] - off[i]).max(1.0));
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
        let ice = planet.input.ice.as_ref().and_then(|age| {
            let mut ice_in = vec![0.0; n];
            for c in crossings.iter().filter(|c| c.to.is_none() && !given[c.at]) {
                ice_in[c.at] += planet.ice_m2(c.from, grid.dir[c.at], age);
            }
            let rises: Vec<f64> = par_map(n, |i| risen[i] / planet.ice_speed(under[i]));
            let ground = Ground {
                side: w.n,
                grid: &grid,
                net: &net,
                height_m: &h,
                given: &given,
                sea: &sea,
                leaves: &(0..n).map(is_mouth).collect::<Vec<_>>(),
                rain: &par_map(n, |i| planet.runoff(grid.dir[i])),
                ice_in_m2: &ice_in,
            };
            // Where the sea lifts the ice off the ground it stops digging.
            let digs = |shape: &LandShape| thickness(planet, w, &ground, age, shape).map(|t| (0..n).map(|i| t[i].min(h[i] + FLOATS * t[i])).collect::<Vec<_>>());
            let mut by = digs(&p.shape);
            if let (Some(by), true) = (&mut by, p.shape.ice > 0) {
                // More ice makes no more sea, so the coast stays the planet's: what usual ice leaves above
                // the sea stays above it.
                let usual = digs(&LandShape { ice: 0, ..p.shape }).unwrap_or(vec![0.0; n]);
                (0..n).for_each(|i| by[i] = by[i].min(usual[i].max(h[i] - DRY_M)));
            }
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
            // (Lakes that more ice digs are long: cut off along a straight line they'd show where it is.)
            let aside = |i: usize| if p.shape.ice > 0 { 0.8 * band_m * (0.5 + 0.5 * roughness(grid.dir[i], radius, 9_000.0, 2.0 * cell, salt(seed, 113))) } else { 0.0 };
            let mut deep = vec![0.0; n];
            for &i in &net.stack {
                let i = i as usize;
                let r = net.receiver[i] as usize;
                let of_sea = sea[dug.sill[i] as usize];
                if !given[i] && (!of_sea || sea[r] || fjord[r]) {
                    deep[i] = dug.deep_m[i] * smoothstep(band_m, 1.5 * band_m, from_edge_m(i) - aside(i));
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

        {
            let wet: Vec<bool> = (0..n).map(|i| given[i] || fjord[i] || level[i].is_finite()).collect();
            floors::fill(w.n, cell, &net, &wet, &half_widths(&net), &mut h);
            if p.shape.floors > 0 {
                let before = h.clone();
                // Wider in soft rock.
                let much = |i: usize| p.shape.floors as f64 / 100.0 * (0.35 * fabric[i][0] as f64).clamp(-0.7, 0.7).exp_det();
                floors::widen(&grid, w, &net, &wet, &much, seed, &mut h);
                // The hills around rise by what is gone, so that the country keeps its height.
                let hill = |i: usize| if wet[i] { 0.0 } else { 1.0 - ((before[i] - h[i]) / 30.0).clamp(0.0, 1.0) };
                let (gone, hills) = (averaged(&|i| if wet[i] { 0.0 } else { before[i] - h[i] }), averaged(&hill));
                let rise: Vec<f64> = (0..n).map(|i| hill(i) * gone[i].max(0.0) / hills[i].max(0.3)).collect();
                (0..n).for_each(|i| h[i] += rise[i]);
            }
            // Undercut walls slide. Side rivers come down to the new floor.
            let lakes: Vec<bool> = (0..n).map(|i| given[i] || fjord[i] || level[i].is_finite()).collect();
            landslides_by(&grid, &mut h, &lakes, radius, &steepest);
            // Fjords rise into the low ground beside them: bays where valleys come in, capes between.
            for &i in &net.stack {
                let i = i as usize;
                let up_to = DROWNED_M * (1.0 - smoothstep(FJORD_CORE, FJORD_BAYS, to_middle[i] as f64));
                if !lakes[i] && h[i] < up_to && fjord[net.receiver[i] as usize] {
                    fjord[i] = true;
                    h[i] = (0.5 * (h[i] - up_to)).min(-5.0);
                }
            }
            let lakes: Vec<bool> = (0..n).map(|i| lakes[i] || fjord[i]).collect();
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
            // Where a fjord's way out crosses its low bank, the bank is under water too. (Natural land has
            // hardly any such places, and stays as it was made before there were shapes.)
            for i in (0..n).filter(|&i| !p.shape.is_natural() && !lakes[i]) {
                if h[i] <= 0.0 {
                    (fjord[i], h[i]) = (true, -5.0);
                }
            }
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
        Bake {
            window: *w,
            height_m,
            lake_level_m: level,
            drainage_km2: net.area.iter().zip(&fjord).map(|(a, &f)| if f { 0.0 } else { (a * 1.0e-6) as f32 }).collect(),
            receiver: net.receiver,
            fjord,
            crossings: crossings.clone(),
            band_m,
            corrected_m,
        }
    };

    // Coarse first: large valleys take the most steps to find their places. `stages`: samples to a
    // block, and steps.
    let mut stages: Vec<(usize, u32)> = vec![(1, steps_for(cell))];
    while cell * (2 * stages[0].0) as f64 <= COARSEST_M {
        let b = 2 * stages[0].0;
        stages.insert(0, (b, steps_for(cell * b as f64)));
    }
    let all: u32 = stages.iter().map(|s| s.1).sum();
    let mut done = 0;
    let mut risen = Vec::new();
    let work = |s: &(usize, u32)| s.1 as f64 / (s.0 * s.0) as f64;
    let all_work: f64 = stages.iter().map(work).sum();
    let mut worked = 0.0;
    let lift: Vec<f64> = (0..n).map(|i| fabric[i][1] as f64).collect();
    let walls: Vec<f64> = (0..n).map(|i| lean(&p.shape) * (-0.1 * fabric[i][0] as f64).exp_det()).collect();
    for &(b, steps) in &stages {
        let c = w.n.div_ceil(b);
        let mean = |v: &[f64]| coarser(w.n, b, v, false);
        // A block counts as sea or lake if any of it is.
        let fixed: Vec<f64> = coarser(w.n, b, &(0..n).map(|i| given[i] as u8 as f64).collect::<Vec<_>>(), true);
        let level = coarser(w.n, b, &(0..n).map(|i| if given[i] { stands[i] } else { 0.0 }).collect::<Vec<_>>(), true);
        let mut now = mean(&h);
        (0..c * c).filter(|&i| fixed[i] > 0.0).for_each(|i| now[i] = level[i] / fixed[i]);
        let rules = Rules {
            n: c,
            cell_m: cell * b as f64,
            given: &fixed.iter().map(|&g| g > 0.0).collect::<Vec<_>>(),
            surface_m: &mean(&surface),
            agree: agree / b as f64,
            lift: &mean(&lift),
            k: &mean(&k),
            m: &mean(&m),
            head_m2: &mean(&head_m2),
            wet_m2: &coarser(w.n, b, &wet, true),
            steepest: &mean(&walls),
            creep: creep(&p.shape, cell * b as f64),
            headward: headward(&p.shape),
            strata: strata.as_ref().map(|s| s.coarser(w.n, b)),
        };
        risen = evolve(&rules, &mut now, steps, seed ^ b as u64, &mut || {
            done += 1;
            on_round(done, all)
        })?;
        let mut up = finer(c, b, &now, w.n);
        if b > 1 {
            up = bent(&up, w, &grid, b as f64 * cell, salt(seed, 89));
        }
        for i in (0..n).filter(|&i| !given[i]) {
            // Something for the smaller streams to start in.
            h[i] = up[i].max(0.5) + if b > 1 { 0.3 * uneven[i] as f64 } else { 0.0 };
        }
        worked += work(&(b, steps));
        // The last stage that ends within the first third.
        let next = stages.iter().find(|s| s.0 < b).map_or(0.0, work);
        if let Some(first) = first && worked <= FIRST_AFTER * all_work && worked + next > FIRST_AFTER * all_work {
            first(finished(h.clone(), &finer(c, b, &risen, w.n)));
        }
    }
    Some(finished(h, &risen))
}

/// Every cell stands at least a little above the next one downstream. `lowest`: the least a cell can
/// have. `sill`: in a hollow, the cell that holds the water back; it counts for the whole hollow.
pub(crate) fn keep_falling(net: &Network, given: &[bool], lowest: &[f64], sill: Option<&[u32]>, top: &mut [f64]) {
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

/// Fill hollows so that every cell drains to a sink (Priority-Flood, Barnes et al. 2014, as
/// `rg_erosion::priority_flood_fill`). The fall across filled ground varies with `rough`, so
/// the way out winds; with the same fall everywhere it ran dead straight along the grid.
pub(crate) fn flood(grid: &Grid, h: &mut [f64], sink: &[bool], stands: &[f64], rough: &[f32]) {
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

/// The land takes shape on cells up to this large first, m, then on cells half as large, and so on.
const COARSEST_M: f64 = 1_700.0;
/// The rough version comes after at most this share of the work.
const FIRST_AFTER: f64 = 1.0 / 3.0;

/// Steps on cells of this size. By then the valleys no longer move; on small cells only the small ones
/// still have to.
fn steps_for(cell_m: f64) -> u32 {
    if cell_m > 850.0 {
        100
    } else if cell_m > 420.0 {
        60
    } else if cell_m > 210.0 {
        30
    } else {
        16
    }
}

/// How much of its height above the ground around a hilltop loses to creeping soil in a pass
/// ([`Rules::creep`]) on cells of this size: the gentler the slopes that the author wants, the rounder.
pub(crate) fn creep(shape: &LandShape, cell_m: f64) -> f64 {
    let gentle = (-shape.slopes as f64 / 100.0).max(0.0);
    CREEP * times(shape.slopes.max(0), 1.0, 0.3) + (0.03 * gentle * (300.0 / cell_m).powi_det(2)).min(0.08)
}

/// How fast slopes steepen towards the crests ([`Rules::headward`]).
pub(crate) fn headward(shape: &LandShape) -> f64 {
    let v = shape.slopes as f64 / 100.0;
    HEADWARD + if v > 0.0 { 0.09 * v } else { 0.13 * v }
}

/// Land that feeds the smallest stream, m², in usual rock.
const HEAD_M2: f64 = 65_000.0;

/// Share of the ice that hangs in the water where the sea carries it.
const FLOATS: f64 = 0.89;
/// How far above the sea more ice than usual still digs, m.
const DRY_M: f64 = 5.0;

/// How far aside rock and uplift are read, m, at most.
const ASIDE_M: f64 = 25_000.0;

fn length_m(grid: &Grid, net: &Network, i: usize, radius: f64) -> f64 {
    ((grid.dir[i] - grid.dir[net.receiver[i] as usize]).length() * radius).max(1.0)
}

/// Every cell stands at least this much above the next one downstream, m.
pub(crate) const LEAST_FALL_M: f64 = 0.02;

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

/// The part of a fjord's half width that is water whatever the land beside it, how far bays reach,
/// and up to which height ground right beside that part goes under, m.
const FJORD_CORE: f64 = 0.55;
const FJORD_BAYS: f64 = 1.9;
const DROWNED_M: f64 = 110.0;

/// The ground `h`, worked out with cells of `coarse_m`, with everything moved aside a little, here one
/// way and there another. Water on a grid runs in eight directions, so valleys that were coarser
/// cells once have straight pieces with sharp turns. Now they bend, and finer steps go on from there.
fn bent(h: &[f64], w: &Window, grid: &Grid, coarse_m: f64, salt: u32) -> Vec<f64> {
    /// How far apart the bends are and how far they reach, in coarse cells.
    const APART: f64 = 7.0;
    const ASIDE: f64 = 2.2;
    let last = (w.n - 1) as f64;
    par_map(h.len(), |i| {
        // The rivers that cross the edge stay where they are.
        let reach = ASIDE * coarse_m / w.cell_m() * smoothstep(0.0, 6.0 * coarse_m, w.from_edge(i) as f64 * w.cell_m());
        let aside = |k: u32| reach * roughness(grid.dir[i], w.radius_m, APART * coarse_m, 0.4 * APART * coarse_m, salt + k);
        let (x, y) = (((i % w.n) as f64 + aside(0)).clamp(0.0, last), ((i / w.n) as f64 + aside(1)).clamp(0.0, last));
        let (x0, y0) = ((x as usize).min(w.n - 2), (y as usize).min(w.n - 2));
        let (fx, fy) = (x - x0 as f64, y - y0 as f64);
        let row = |y: usize| h[y * w.n + x0] * (1.0 - fx) + h[y * w.n + x0 + 1] * fx;
        row(y0) * (1.0 - fy) + row(y0 + 1) * fy
    })
}

/// The planet's fjords: their beds in `surface`, where their middle part is, and how far each place
/// is from the middle line, in half widths. The rivers find them as sea.
fn fjords(planet: &Planet, w: &Window, grid: &Grid, surface: &mut [f64]) -> (Vec<bool>, Vec<f32>) {
    /// Widths wander, each shore by itself, over about this many metres, between these shares.
    const UNEVEN: f64 = 1.7;
    const UNEVEN_M: f64 = 6_000.0;
    const WIDTHS: (f64, f64) = (0.6, 2.0);
    /// The planet's lines are coarse: straight pieces with corners. They bend by this many metres,
    /// over about so many.
    const ASIDE_M: f64 = 3_600.0;
    const APART_M: f64 = 13_000.0;
    /// Narrower than this from the middle to the shore it is a river. The water of the others is at
    /// least so many samples wide to each side, or it would fall apart.
    const NARROW_M: f64 = 600.0;
    const LEAST: f64 = 0.9;
    let cell = w.cell_m();
    let seed = planet.input.erosion.seed;
    // At the edge they are where and as wide as the globe's, which go on there.
    let own = |i: usize| smoothstep(0.0, 0.1 * (w.n - 1) as f64, w.from_edge(i) as f64);
    let aside: Vec<(f64, f64)> = if planet.input.fjords.is_empty() {
        vec![(0.0, 0.0); surface.len()]
    } else {
        let one = |i: usize, k: u32| own(i) * ASIDE_M / cell * roughness(grid.dir[i], w.radius_m, APART_M, 2_000.0, salt(seed, k));
        par_map(surface.len(), |i| (one(i, 97), one(i, 98)))
    };
    // How far each sample is inside a fjord: 0 at the shore, 1 in the middle, and the depth there.
    let mut inside = vec![(0.0f64, 0.0f64); surface.len()];
    let mut to_middle = vec![f32::INFINITY; surface.len()];
    for line in &planet.input.fjords {
        for pair in line.windows(2) {
            let (Some(p), Some(q)) = (w.place(pair[0].dir), w.place(pair[1].dir)) else { continue };
            let reach = (FJORD_BAYS * WIDTHS.1 * pair[0].half_m.max(pair[1].half_m) + ASIDE_M) / cell;
            let last = (w.n - 1) as f64;
            let (left, right) = (p.0.min(q.0) - reach, p.0.max(q.0) + reach);
            let (top, bottom) = (p.1.min(q.1) - reach, p.1.max(q.1) + reach);
            if right < 0.0 || bottom < 0.0 || left > last || top > last {
                continue;
            }
            let (dx, dy) = (q.0 - p.0, q.1 - p.1);
            for y in top.max(0.0).ceil() as usize..=bottom.min(last) as usize {
                for x in left.max(0.0).ceil() as usize..=right.min(last) as usize {
                    let i = y * w.n + x;
                    let (ex, ey) = (x as f64 + aside[i].0 - p.0, y as f64 + aside[i].1 - p.1);
                    let t = ((ex * dx + ey * dy) / (dx * dx + dy * dy).max(1e-12)).clamp(0.0, 1.0);
                    let mix = |a: f64, b: f64| a + (b - a) * t;
                    let own = own(i);
                    let uneven = UNEVEN * own * roughness(grid.dir[i], w.radius_m, UNEVEN_M, 2.0 * cell, salt(seed, 83));
                    let half = mix(pair[0].half_m, pair[1].half_m);
                    if half < NARROW_M && own >= 1.0 {
                        continue;
                    }
                    let half = (half * (1.0 + uneven).clamp(WIDTHS.0, WIDTHS.1)).max(own * LEAST * cell / FJORD_CORE);
                    let far = (ex - t * dx).hypot_det(ey - t * dy) * cell;
                    let share = 1.0 - far / (half * (1.0 + (FJORD_CORE - 1.0) * own)).max(1.0);
                    if own >= 1.0 {
                        to_middle[i] = to_middle[i].min((far / half.max(1.0)) as f32);
                    }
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
    (out, to_middle)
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
