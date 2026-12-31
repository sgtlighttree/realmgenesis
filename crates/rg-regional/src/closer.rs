//! A smaller window inside one that is baked already, with finer samples. Heights, shores, lakes and
//! rivers are the coarser one's, so the land stays the same when the view comes closer; the solve
//! only adds the gullies and ribs that were too small for it.

use crate::bake::{creep, flood, headward, keep_falling, lean, rock, smooth, steepest, Bake, LEAST_FALL_M};
use crate::evolve::{coarser, evolve, finer, Rules};
use crate::floors;
use crate::planet::{roughness, Planet};
use crate::shape::LandShape;
use crate::strata::Strata;
use glam::DVec3;
use rg_erosion::transient::{landslides_by, uneven_ground};
use rg_erosion::Network;
use rg_geo::{DetMath, Window};
use rg_noise::salt;
use rg_tectonics::util::{par_map, smoothstep};

/// The land it lies in, `n × n` samples per raster.
pub struct Coarse<'a> {
    pub window: Window,
    /// Ground, beds of seas and lakes included, m.
    pub height_m: &'a [f32],
    /// NaN where there is no lake.
    pub lake_level_m: &'a [f32],
    /// Sea, fjords included.
    pub sea: Vec<bool>,
    pub fjord: Vec<bool>,
    pub drainage_km2: &'a [f32],
    pub receiver: &'a [u32],
    /// Its rivers as they are drawn, downstream: place, height (m), land above (km²).
    pub rivers: Vec<Vec<(DVec3, f64, f64)>>,
    /// Smaller ones aren't among them, km².
    pub least_km2: f64,
    /// What it was made with.
    pub shape: LandShape,
}

/// Shores are rounded over so many of the coarser samples (Gaussian σ), and water is where at least so
/// much of the ground around is wet: a channel one sample wide stays open.
const ROUND: f64 = 0.8;
const WET: f64 = 0.42;
/// Heights averaged over so many of the coarser samples (Gaussian σ) stay as they were.
const AGREE: f64 = 2.5;
/// Steps on blocks of so many samples, from the coarsest that is finer than the land around.
const STAGES: [(usize, u32); 4] = [(8, 40), (4, 30), (2, 24), (1, 16)];
/// How deep the rivers are drawn into the ground to begin with, m: water finds them again.
const BED_M: f64 = 2.0;
/// Rivers with at least so much land above them stay exactly where they were, km². Smaller ones may
/// settle in the finer valley.
pub const HOLD_KM2: f64 = 60.0;
/// Rivers from outside get their water at least so many samples from the edge: beyond the edge's blocks
/// in the coarsest stage. Any nearer it ran right back out.
const COMES_IN: usize = 2 * STAGES[0].0 + 1;
/// The edge is no way out so near to where a river comes in, in samples, unless one leaves there too.
const NO_WAY_OUT: f64 = 24.0;
const LEAVES: f64 = 5.0;
/// Rivers are drawn at most so far beside where the coarser water runs, in its samples.
const COMES_ASIDE: f64 = 4.0;

/// None if `on_round(k, of)` returned false. `w` has to lie inside the coarse window.
pub fn closer(planet: &Planet, coarse: &Coarse, w: &Window, on_round: &dyn Fn(u32, u32) -> bool) -> Option<Bake> {
    let grid = crate::window::grid(w);
    let n = grid.n;
    let seed = planet.input.erosion.seed;
    let (radius, cell, size) = (w.radius_m, w.cell_m(), coarse.window.n);
    let step = coarse.window.cell_m();
    let at: Vec<(f64, f64)> = par_map(n, |i| coarse.window.place(grid.dir[i]).unwrap_or((0.0, 0.0)));

    // --- What is there already ---
    // Shores follow the coarser ones, but not their cells.
    let round = |v: &(dyn Fn(usize) -> f64 + Sync)| {
        let there = par_map(n, |i| {
            let aside = |k: u32| 0.8 * roughness(grid.dir[i], radius, 5.0 * step, 2.0 * cell, salt(seed, 101 + k));
            between(size, (at[i].0 + aside(0), at[i].1 + aside(1)), v)
        });
        smooth(w.n, &there, ROUND * step / cell)
    };
    let seas = round(&|j| coarse.sea[j] as u8 as f64);
    let lakes = round(&|j| coarse.lake_level_m[j].is_finite() as u8 as f64);
    let water: Vec<(f64, f64)> = seas.into_iter().zip(lakes).collect();
    let wet_share = |i: usize| water[i].0 + water[i].1;
    let sea: Vec<bool> = (0..n).map(|i| wet_share(i) > WET && water[i].0 >= water[i].1).collect();
    // The beds of the water alone, or the cells of the land would show in them.
    let beds = round(&|j| if coarse.sea[j] || coarse.lake_level_m[j].is_finite() { coarse.height_m[j] as f64 } else { 0.0 });
    let bed_m = |i: usize| beds[i] / wet_share(i);
    let level: Vec<f32> = par_map(n, |i| {
        if sea[i] || wet_share(i) <= WET {
            return f32::NAN;
        }
        nearest(size, at[i], &|j| coarse.lake_level_m[j].is_finite()).map_or(f32::NAN, |j| coarse.lake_level_m[j])
    });
    let fjord: Vec<bool> = par_map(n, |i| sea[i] && nearest(size, at[i], &|j| coarse.sea[j]).is_some_and(|j| coarse.fjord[j]));
    let wet_here = |i: usize| sea[i] || level[i].is_finite();
    // What stands there: ground, or the top of the water.
    let top = |j: usize| if coarse.sea[j] { 0.0 } else { coarse.height_m[j].max(coarse.lake_level_m[j]) as f64 };
    let surface: Vec<f64> = par_map(n, |i| {
        if sea[i] {
            bed_m(i).min(-1.0)
        } else if level[i].is_finite() {
            bed_m(i).min(level[i] as f64 - 1.0)
        } else {
            smooth_between(size, at[i], &top).max(0.5)
        }
    });
    let mut stands: Vec<f64> = (0..n).map(|i| if sea[i] { 0.0 } else if level[i].is_finite() { level[i] as f64 } else { surface[i] }).collect();

    // --- Water ---
    // It leaves over the edge, into the sea, and where it ended before.
    let edge = |i: usize| w.from_edge(i) == 0;
    let mut sink: Vec<bool> = (0..n).map(|i| sea[i] || edge(i)).collect();
    let mut wet: Vec<f64> = par_map(n, |i| grid.weight[i] as f64 * 4.0 * std::f64::consts::PI * radius * radius * planet.runoff(grid.dir[i]));
    let cell_of = |(x, y): (f64, f64)| {
        let to = |v: f64| (v.round().max(0.0) as usize).min(w.n - 1);
        to(y) * w.n + to(x)
    };
    let here = |d: DVec3| w.place(d).filter(|&p| w.contains(p));
    let place_of = |j: usize| here(coarse.window.dir((j % size) as f64, (j / size) as f64));
    let inside: Vec<Option<(f64, f64)>> = par_map(size * size, place_of);
    for (j, p) in inside.iter().enumerate() {
        if let Some(p) = p.filter(|_| coarse.receiver[j] as usize == j && !coarse.sea[j]) {
            sink[cell_of(p)] = true;
        }
    }
    let given: Vec<bool> = (0..n).map(|i| wet_here(i) || edge(i) || sink[i]).collect();
    let mut h: Vec<f64> = (0..n).map(|i| if given[i] { stands[i] } else { surface[i] + 0.3 * uneven_ground(grid.dir[i], radius, cell, seed) }).collect();
    // Where the large rivers are drawn, and how high; infinite elsewhere.
    let mut bed = vec![f64::INFINITY; n];
    let (mut enter, mut leave) = (Vec::new(), Vec::new());
    let mut drawn = vec![false; n];
    for line in &coarse.rivers {
        for pair in line.windows(2) {
            let (Some(p), Some(q)) = (w.place(pair[0].0), w.place(pair[1].0)) else { continue };
            if !w.contains(p) && !w.contains(q) {
                continue;
            }
            if !w.contains(q) {
                leave.push(p);
            }
            if !w.contains(p) {
                enter.push(q);
            }
            let parts = (2.0 * (q.0 - p.0).hypot_det(q.1 - p.1)).ceil().max(1.0);
            for k in 0..=parts as usize {
                let t = k as f64 / parts;
                let there = (p.0 + (q.0 - p.0) * t, p.1 + (q.1 - p.1) * t);
                if w.contains(there) {
                    let i = cell_of(there);
                    drawn[i] = true;
                    if !given[i] {
                        let water = (pair[0].1 + (pair[1].1 - pair[0].1) * t - BED_M).max(0.5);
                        if pair[0].2 >= HOLD_KM2 {
                            bed[i] = bed[i].min(water);
                            h[i] = h[i].min(bed[i]);
                        } else {
                            h[i] = h[i].min(water.max(surface[i] - 2.0 * BED_M));
                        }
                    }
                }
            }
        }
    }

    // What flows in from outside, along the coarser rivers to where they are deep enough inside. (Those
    // that leave before that are gone again.) Rivers come in where they are drawn.
    let aside = (COMES_ASIDE * step / cell).ceil() as i64;
    for j in (0..size * size).filter(|&j| inside[j].is_none()) {
        let mut on = coarse.receiver[j] as usize;
        while let Some(p) = inside[on] {
            let i = cell_of(p);
            let next = coarse.receiver[on] as usize;
            if w.from_edge(i) < COMES_IN && next != on {
                on = next;
                continue;
            }
            let river = coarse.drainage_km2[on] as f64 >= coarse.least_km2;
            wet[nearest_of(w.n, i, if river { aside } else { 0 }, &drawn)] += coarse.drainage_km2[j] as f64 * 1.0e6;
            break;
        }
    }

    let near = |i: usize, all: &[(f64, f64)], reach: f64| all.iter().any(|p| (p.0 - (i % w.n) as f64).hypot_det(p.1 - (i / w.n) as f64) < reach);
    let before = stands.clone();
    for i in (0..n).filter(|&i| edge(i) && !wet_here(i) && near(i, &enter, NO_WAY_OUT) && !near(i, &leave, LEAVES)) {
        stands[i] += 60.0;
        h[i] = stands[i];
    }

    let is_bed: Vec<bool> = (0..n).map(|i| bed[i].is_finite() && !given[i]).collect();
    banks(w.n, cell, &is_bed, &given, &mut h);

    // --- The land wears down ---
    let rock = rock(planet, &grid, w, &sea, 1.0, &coarse.shape);
    let strata = Strata::new(&grid, radius, &coarse.shape, seed);
    let soft = |i: usize| rock.fabric[i][0] as f64;
    let agree = AGREE * step / cell;
    let free: Vec<f64> = given.iter().map(|&g| !g as u8 as f64).collect();
    let share = smooth(w.n, &free, agree);
    let averaged = |v: &dyn Fn(usize) -> f64| -> Vec<f64> {
        let masked: Vec<f64> = (0..n).map(|i| if given[i] { 0.0 } else { v(i) }).collect();
        smooth(w.n, &masked, agree).iter().zip(&share).map(|(v, s)| v / s.max(1e-3)).collect()
    };
    let lift: Vec<f64> = (0..n).map(|i| rock.fabric[i][1] as f64).collect();
    let walls: Vec<f64> = (0..n).map(|i| lean(&coarse.shape) * (-0.1 * soft(i)).exp_det()).collect();
    let stages = || STAGES.into_iter().filter(|s| s.0 == 1 || s.0 as f64 * cell < 0.9 * step);
    let all: u32 = stages().map(|s| s.1).sum();
    let mut done = 0;
    for (b, steps) in stages() {
        let mean = |v: &[f64]| coarser(w.n, b, v, false);
        let fixed = coarser(w.n, b, &given.iter().map(|&g| g as u8 as f64).collect::<Vec<_>>(), true);
        let held = coarser(w.n, b, &(0..n).map(|i| if given[i] { stands[i] } else { 0.0 }).collect::<Vec<_>>(), true);
        let mut now = mean(&h);
        (0..now.len()).filter(|&i| fixed[i] > 0.0).for_each(|i| now[i] = held[i] / fixed[i]);
        let rules = Rules {
            n: w.n.div_ceil(b),
            cell_m: cell * b as f64,
            given: &fixed.iter().map(|&g| g > 0.0).collect::<Vec<_>>(),
            surface_m: &mean(&surface),
            agree: agree / b as f64,
            lift: &mean(&lift),
            k: &mean(&rock.k),
            m: &mean(&rock.m),
            head_m2: &mean(&rock.head_m2),
            wet_m2: &coarser(w.n, b, &wet, true),
            steepest: &mean(&walls),
            creep: creep(&coarse.shape, cell * b as f64),
            headward: headward(&coarse.shape),
            strata: strata.as_ref().map(|s| s.coarser(w.n, b)),
        };
        evolve(&rules, &mut now, steps, seed ^ (100 + b as u64), &mut || {
            done += 1;
            on_round(done, all)
        })?;
        let up = finer(rules.n, b, &now, w.n);
        (0..n).filter(|&i| !given[i]).for_each(|i| h[i] = up[i].max(0.5));
    }
    let off = averaged(&|i| h[i] - surface[i]);
    let corrected_m = (off.iter().zip(&free).map(|(o, f)| o * o * f).sum::<f64>() / free.iter().sum::<f64>().max(1.0)).sqrt();
    (0..n).filter(|&i| !given[i]).for_each(|i| h[i] = (h[i] - off[i]).max(0.5));

    // Towards the edge it is the coarser land again.
    let band_m = w.size_m / 8.0;
    for i in (0..n).filter(|&i| !given[i]) {
        let own = smoothstep(0.0, 1.0, w.from_edge(i) as f64 * cell / band_m);
        h[i] = surface[i] + (h[i] - surface[i]) * own;
    }

    // --- Rivers fall all the way, on floors ---
    let steepest = |i: usize| steepest(soft(i), &coarse.shape);
    let rough: Vec<f32> = par_map(n, |i| 8f64.powf_det(2.0 * roughness(grid.dir[i], radius, 12_000.0, 2.0 * cell, salt(seed, 79)) - soft(i)) as f32);
    let held: Vec<bool> = (0..n).map(|i| given[i] || wet_here(i)).collect();
    let mut net = Network::new(n);
    let mut lowest = stands.clone();
    for pass in 0..2 {
        if pass > 0 {
            let half: Vec<f64> = par_map(n, |i| if sea[i] { 0.0 } else { floors::half_width_m(net.area[i] * 1.0e-6, soft(i), cell) });
            floors::fill(w.n, cell, &net, &held, &half, &mut h);
            landslides_by(&grid, &mut h, &held, radius, &steepest);
            floors::open_corners(&grid, &net, &(0..n).map(|i| net.area[i] > 1.0e6).collect::<Vec<_>>(), &held, &mut h);
        }
        // Rivers stay where they were: over a flat floor the water would take the grid's directions.
        let dug: Vec<f64> = par_map(n, |i| if bed[i].is_finite() { grid.neighbors(i).iter().map(|&j| h[j as usize]).fold(h[i], f64::min) - BED_M } else { h[i] });
        for i in (0..n).filter(|&i| is_bed[i] && !held[i]) {
            h[i] = if pass == 0 { dug[i].min(bed[i]) } else { dug[i] }.max(0.5);
        }
        banks(w.n, cell, &is_bed, &held, &mut h);
        flood(&grid, &mut h, &sink, &stands, &rough);
        net.route(&grid, &h, &sea);
        (0..n).filter(|&i| sink[i]).for_each(|i| net.receiver[i] = i as u32);
        net.build_stack();
        net.accumulate(&wet, &sea);
        for &i in &net.stack {
            let i = i as usize;
            if held[i] {
                h[i] = stands[i];
            }
            lowest[i] = if held[i] { stands[i] } else { lowest[net.receiver[i] as usize] + LEAST_FALL_M };
        }
        keep_falling(&net, &held, &lowest, None, &mut h);
    }
    let height_m = (0..n).map(|i| if wet_here(i) { surface[i] } else if edge(i) { before[i] } else { h[i] } as f32).collect();
    Some(Bake {
        window: *w,
        height_m,
        lake_level_m: level,
        drainage_km2: (0..n).map(|i| if sea[i] { 0.0 } else { (net.area[i] * 1.0e-6) as f32 }).collect(),
        receiver: net.receiver,
        fjord,
        crossings: Vec::new(),
        band_m,
        corrected_m,
    })
}

/// The nearest of the marked samples, at most `reach` away along each side, or the place itself.
fn nearest_of(side: usize, i: usize, reach: i64, marked: &[bool]) -> usize {
    let (x, y, last) = ((i % side) as i64, (i / side) as i64, side as i64 - 1);
    let around = ((y - reach).max(0)..=(y + reach).min(last)).flat_map(|v| ((x - reach).max(0)..=(x + reach).min(last)).map(move |u| (u, v)));
    let found = around.filter(|&(u, v)| marked[v as usize * side + u as usize]).min_by_key(|&(u, v)| (u - x) * (u - x) + (v - y) * (v - y));
    found.map_or(i, |(u, v)| v as usize * side + u as usize)
}

/// The ground slopes down to the rivers: gently at the water, then steeper than any hillside, so
/// that only what is close to them changes. Dug alone they lie in trenches.
fn banks(side: usize, cell_m: f64, bed: &[bool], keep: &[bool], h: &mut [f64]) {
    const SLOPE: f64 = 0.2;
    const STEEPER_M: f64 = 350.0;
    const REACH: i64 = 6;
    let mut most = vec![f64::INFINITY; h.len()];
    for i in (0..h.len()).filter(|&i| bed[i]) {
        let (x, y) = ((i % side) as i64, (i / side) as i64);
        for v in (y - REACH).max(0)..=(y + REACH).min(side as i64 - 1) {
            for u in (x - REACH).max(0)..=(x + REACH).min(side as i64 - 1) {
                let far = ((u - x) as f64).hypot_det((v - y) as f64) * cell_m;
                let j = v as usize * side + u as usize;
                most[j] = most[j].min(h[i] + far * (SLOPE + far / STEEPER_M));
            }
        }
    }
    (0..h.len()).filter(|&i| !keep[i]).for_each(|i| h[i] = h[i].min(most[i]).max(0.5));
}

/// Read linearly between four samples.
fn between(n: usize, (x, y): (f64, f64), v: &dyn Fn(usize) -> f64) -> f64 {
    let low = |p: f64| (p.max(0.0) as usize).min(n - 2);
    let (i, j) = (low(x), low(y));
    let (fx, fy) = ((x - i as f64).clamp(0.0, 1.0), (y - j as f64).clamp(0.0, 1.0));
    let row = |j: usize| v(j * n + i) * (1.0 - fx) + v(j * n + i + 1) * fx;
    row(j) * (1.0 - fy) + row(j + 1) * fy
}

/// The same with sixteen (Catmull-Rom): through every sample, and slopes have no kinks.
fn smooth_between(n: usize, (x, y): (f64, f64), v: &dyn Fn(usize) -> f64) -> f64 {
    let (i, j) = (x.floor(), y.floor());
    let share = |t: f64| [((2.0 - t) * t - 1.0) * t * 0.5, ((3.0 * t - 5.0) * t * t + 2.0) * 0.5, ((4.0 - 3.0 * t) * t + 1.0) * t * 0.5, (t - 1.0) * t * t * 0.5];
    let (across, down) = (share(x - i), share(y - j));
    let at = |p: f64, k: usize| (p + k as f64 - 1.0).clamp(0.0, (n - 1) as f64) as usize;
    (0..16).map(|k| across[k % 4] * down[k / 4] * v(at(j, k / 4) * n + at(i, k % 4))).sum()
}

/// The nearest of the samples around a place that is one of those looked for.
fn nearest(n: usize, (x, y): (f64, f64), wanted: &dyn Fn(usize) -> bool) -> Option<usize> {
    let mut best: Option<(f64, usize)> = None;
    for j in y.round() as i64 - 2..=y.round() as i64 + 2 {
        for i in x.round() as i64 - 2..=x.round() as i64 + 2 {
            if i < 0 || j < 0 || i >= n as i64 || j >= n as i64 {
                continue;
            }
            let k = j as usize * n + i as usize;
            let far = (i as f64 - x).hypot_det(j as f64 - y);
            if wanted(k) && best.is_none_or(|b| far < b.0) {
                best = Some((far, k));
            }
        }
    }
    best.map(|b| b.1)
}
