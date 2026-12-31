//! Land that wears down step by step until its valleys have found their places.
//!
//! In every step the ground rises by what it lost lately, water runs over it, rivers cut and
//! hillsides slide. A valley that cuts faster than its neighbour takes land from it, so valleys end up
//! branching and spaced like real ones. (Before, the bake drew one river tree and set all heights
//! from it. Streams that began side by side stayed side by side: long thin ridges like a comb.)
//!
//! Heights stay the planet's: what the average over about one of its cells loses comes back as uplift.

use crate::bake::smooth;
use crate::strata::Strata;
use rg_geo::DetMath;
use rg_tectonics::util::{par_map, par_map_heavy};
use std::cmp::Reverse;
use std::collections::{BinaryHeap, VecDeque};

/// The ground and its rock, `n × n` cells.
pub struct Rules<'a> {
    pub n: usize,
    pub cell_m: f64,
    /// Cells whose height stays: sea, lakes, the ends of rivers.
    pub given: &'a [bool],
    /// The planet's height; the average over `agree` cells keeps it.
    pub surface_m: &'a [f64],
    pub agree: f64,
    /// How fast the ground rises here compared with its surroundings.
    pub lift: &'a [f64],
    /// Rivers cut `k · area^m` per slope, m/yr, and nothing cuts slower than a stream of `head_m2`.
    pub k: &'a [f64],
    pub m: &'a [f64],
    pub head_m2: &'a [f64],
    /// What each cell adds to its river, m² weighted by runoff.
    pub wet_m2: &'a [f64],
    /// The slope at which a hillside slides.
    pub steepest: &'a [f64],
    /// Share of the height difference to its neighbours that a hilltop loses to creeping soil in a pass,
    /// usually [`CREEP`].
    pub creep: f64,
    /// In the valleys above the rivers water cuts as area to this power, usually [`HEADWARD`]. The higher,
    /// the steeper the ground gets towards the crests.
    pub headward: f64,
    /// Flat-lying layers of hard and soft rock.
    pub strata: Option<Strata>,
}

/// The ground loses about this share of its relief in a step.
const SHARE: f64 = 0.05;
/// From this area on a valley is a river's, m².
const RIVER_M2: f64 = 200.0e6;
/// How far a cell's point stands from its middle, in cells. On an even grid valleys run in its eight
/// directions.
const ASIDE: f64 = 0.35;
/// How differently passable the ways down from a cell are; they change every few steps.
const WANDER: f64 = 0.5;
/// The power of the area in valleys above the rivers ([`Rules::headward`]).
pub const HEADWARD: f64 = 0.25;
/// How much soil creeps ([`Rules::creep`]) where nobody wants another shape.
pub const CREEP: f64 = 0.004;
/// Share of what is too steep that slides in a pass, and passes in a step.
const SLIDES: f64 = 0.12;
const PASSES: u32 = 3;

const AROUND: [(i32, i32); 8] = [(-1, -1), (0, -1), (1, -1), (-1, 0), (1, 0), (-1, 1), (0, 1), (1, 1)];
const FAR: [f64; 8] = {
    let d = std::f64::consts::SQRT_2;
    [d, 1.0, d, 1.0, 1.0, d, 1.0, d]
};

fn next(n: usize, i: usize, side: usize) -> Option<usize> {
    let (x, y) = ((i % n) as i32 + AROUND[side].0, (i / n) as i32 + AROUND[side].1);
    (x >= 0 && y >= 0 && x < n as i32 && y < n as i32).then(|| y as usize * n + x as usize)
}

/// A random number, 0..1, that belongs to two keys.
fn random(a: u64, b: u64) -> f64 {
    let mut x = a.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ b.wrapping_mul(0xC2B2_AE3D_27D4_EB4F);
    x = (x ^ (x >> 31)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 29)).wrapping_mul(0x94D0_49BB_1331_11EB);
    ((x ^ (x >> 32)) >> 11) as f64 / (1u64 << 53) as f64
}

/// Wear the ground `h` down for so many steps. Returns how fast it rises at the end, m/yr, or None if
/// `go_on`, asked before each step, says no.
pub fn evolve(r: &Rules, h: &mut Vec<f64>, steps: u32, seed: u64, go_on: &mut dyn FnMut() -> bool) -> Option<Vec<f64>> {
    let (n, all) = (r.n, r.n * r.n);
    let free: Vec<usize> = (0..all).filter(|&i| !r.given[i]).collect();
    let is_free: Vec<f64> = r.given.iter().map(|&g| !g as u8 as f64).collect();
    let share = smooth(n, &is_free, r.agree);
    let averaged = |v: &(dyn Fn(usize) -> f64 + Sync)| -> Vec<f64> {
        let own = par_map(all, |i| if r.given[i] { 0.0 } else { v(i) });
        let sum = smooth(n, &own, r.agree);
        par_map(all, |i| sum[i] / share[i].max(1e-3))
    };
    let lift = {
        let mean = averaged(&|i| r.lift[i]);
        par_map(all, |i| r.lift[i] / mean[i].max(1e-9))
    };
    let at = |i: usize| {
        let aside = |k: u64| ASIDE * (2.0 * random(seed, 2 * i as u64 + k) - 1.0);
        ((i % n) as f64 + aside(0), (i / n) as f64 + aside(1))
    };
    // Distance to each neighbour, m.
    let long: Vec<[f32; 8]> = par_map(all, |i| {
        let (x, y) = at(i);
        std::array::from_fn(|s| {
            next(n, i, s).map_or(1.0, |j| {
                let (u, v) = at(j);
                ((u - x).hypot_det(v - y).max(0.3) * r.cell_m) as f32
            })
        })
    });
    // How fast water cuts per slope, m/yr. Rivers follow a power law. The steep valleys above them are
    // scoured by debris flows, and their slope depends far less on how much land they drain (Stock &
    // Dietrich 2003, 2006): area^0.25. With the rivers' law all the way up side valleys were half as
    // steep as real ones, and all the height was in the last kilometre below the crest.
    let largest: Vec<f64> = par_map(all, |i| r.k[i] * RIVER_M2.powf_det(r.m[i]));
    let speed = |i: usize, area: f64| {
        let share = area.max(r.head_m2[i]) / RIVER_M2;
        largest[i] * if share >= 1.0 { share.powf_det(r.m[i]) } else if r.headward == HEADWARD { share.sqrt().sqrt() } else { share.powf_det(r.headward) }
    };
    // The neighbour on a side that water flows to: always one on the grid.
    let to = |i: usize, s: usize| (i as i64 + AROUND[s].1 as i64 * n as i64 + AROUND[s].0 as i64) as usize;
    // Years in a step; it soon finds its own length.
    let mut dt = free.first().map_or(1.0, |&i| r.cell_m / speed(i, 1.0e7));
    let mut lost = vec![0.0f64; all];
    for step in 0..steps {
        if !go_on() {
            return None;
        }
        free.iter().for_each(|&i| h[i] += lost[i] * lift[i]);
        let order = flood(n, h, r.given, seed ^ step as u64);
        // Where water goes: most of it the steepest way, the rest to the other lower neighbours.
        // With all of it going one way valleys were straight and hillsides ribbed.
        let ways: Vec<[f32; 8]> = par_map(all, |i| {
            let mut w = [0.0f32; 8];
            if r.given[i] {
                return w;
            }
            let mut most = 0.0f64;
            for (s, w) in w.iter_mut().enumerate() {
                if let Some(j) = next(n, i, s).filter(|&j| h[j] < h[i]) {
                    let passable = 1.0 + WANDER * (random(seed ^ ((i as u64) << 3 | s as u64), (step / 4) as u64) - 0.5);
                    let fall = (h[i] - h[j].max(0.0)) / long[i][s] as f64 * passable;
                    *w = fall as f32;
                    most = most.max(*w as f64);
                }
            }
            let mut sum = 0.0;
            for w in w.iter_mut().filter(|w| **w > 0.0) {
                let q = *w as f64 / most;
                *w = (q * q * q.sqrt()) as f32;
                sum += *w;
            }
            w.map(|w| if w > 0.0 { w / sum } else { 0.0 })
        });
        let mut area = r.wet_m2.to_vec();
        for &i in order.iter().rev() {
            let i = i as usize;
            for s in (0..8).filter(|&s| ways[i][s] > 0.0) {
                area[to(i, s)] += area[i] * ways[i][s] as f64;
            }
        }
        // Downstream first, so each cell sees its neighbours' new heights: stable however long a step.
        let mut cut = par_map(all, |i| if r.given[i] { 0.0 } else { speed(i, area[i]) * dt });
        // Which layer lies open changes as the land wears down.
        let layer = r.strata.as_ref().map(|s| par_map(all, |i| s.at(i, h[i])));
        if let Some(l) = &layer {
            (0..all).for_each(|i| cut[i] *= l[i].0);
        }
        let steepest = |i: usize| layer.as_ref().map_or(r.steepest[i], |l| r.steepest[i] * l[i].1);
        for i in order {
            let i = i as usize;
            let (mut a, mut b) = (h[i], 1.0);
            for s in (0..8).filter(|&s| ways[i][s] > 0.0) {
                let j = to(i, s);
                let c = cut[i] * ways[i][s] as f64 / long[i][s] as f64;
                a += c * h[j].max(0.0).min(h[i]);
                b += c;
            }
            h[i] = a / b;
        }
        for _ in 0..PASSES {
            *h = par_map(all, |i| {
                if r.given[i] {
                    return h[i];
                }
                let mut sum = 0.0;
                for (s, far) in FAR.iter().enumerate() {
                    if let Some(j) = next(n, i, s) {
                        let up = h[j].max(0.0) - h[i];
                        let over = (up.abs() - steepest(i) * r.cell_m * far).max(0.0);
                        sum += (r.creep * up + SLIDES * over.copysign(up)) / (far * far);
                    }
                }
                h[i] + sum
            });
        }
        lost = averaged(&|i| r.surface_m[i] - h[i]);
        if step % 5 == 0 {
            let mean = averaged(&|i| h[i]);
            let relief: f64 = free.iter().map(|&i| (h[i] - mean[i]).abs()).sum();
            let fell: f64 = free.iter().map(|&i| lost[i].abs()).sum();
            dt *= (2.0 * SHARE * relief / fell.max(1e-9)).sqrt().clamp(0.5, 2.0);
        }
    }
    free.iter().for_each(|&i| h[i] += lost[i] * lift[i]);
    // From the points to the middles of the cells, along the slope there.
    *h = par_map(all, |i| {
        if r.given[i] {
            return h[i];
        }
        let (x, y) = at(i);
        let (mut xx, mut xy, mut yy, mut xh, mut yh) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for j in (0..8).filter_map(|s| next(n, i, s)) {
            let (u, v) = at(j);
            let (u, v, up) = (u - x, v - y, h[j].max(0.0) - h[i]);
            let w = 1.0 / (u * u + v * v).max(0.1);
            xx += w * u * u;
            xy += w * u * v;
            yy += w * v * v;
            xh += w * u * up;
            yh += w * v * up;
        }
        let det = (xx * yy - xy * xy).max(1e-6);
        let (gx, gy) = ((xh * yy - yh * xy) / det, (yh * xx - xh * xy) / det);
        (h[i] + gx * ((i % n) as f64 - x) + gy * ((i / n) as f64 - y)).max(0.5)
    });
    Some(par_map(all, |i| (lost[i] * lift[i]).max(0.0) / dt))
}

/// Fill hollows, so that all water runs to a given cell. Returns the free cells, every one after those
/// it can drain to.
///
/// Hollows are few and small here, so each is filled from its own lowest cell up to where it spills;
/// a flood from the edge over the whole ground took most of the solve's time. Flat country has large
/// ones that spill into each other; after so much work [`flood_all`] is the shorter way.
fn flood(n: usize, h: &mut [f64], given: &[bool], seed: u64) -> Vec<u32> {
    // Whole micrometres: a heap needs an exact order.
    let key = |h: f64| (h * 1.0e6) as i64;
    let level = |h: &[f64], i: usize| if given[i] { h[i].max(0.0) } else { h[i] };
    let is_pit = |h: &[f64], i: usize| !given[i] && !(0..8).filter_map(|s| next(n, i, s)).any(|j| level(h, j) < h[i]);
    let pits = par_map(h.len(), |i| is_pit(h, i));
    let mut todo: VecDeque<u32> = (0..h.len() as u32).filter(|&i| pits[i as usize]).collect();
    // Which pit saw a cell last, and whether it is under its water (then twice the number, plus one).
    let mut seen = vec![0u32; h.len()];
    let (mut turn, mut work) = (0, 0);
    let mut heap: BinaryHeap<Reverse<(i64, u32)>> = BinaryHeap::new();
    let (mut under, mut wet) = (Vec::new(), VecDeque::new());
    while let Some(pit) = todo.pop_front() {
        if !is_pit(h, pit as usize) {
            continue; // filled along with another one
        }
        turn += 2;
        heap.clear();
        under.clear();
        heap.push(Reverse((key(h[pit as usize]), pit)));
        seen[pit as usize] = turn;
        let mut spill = None;
        if work > h.len() / 2 {
            flood_all(n, h, given, seed);
            break;
        }
        while let Some(Reverse((_, c))) = heap.pop() {
            let c = c as usize;
            work += 1;
            let lower = |j: usize| seen[j] < turn && level(h, j) < h[c];
            if given[c] || (0..8).filter_map(|s| next(n, c, s)).any(lower) {
                spill = Some(c);
                break;
            }
            seen[c] = turn + 1;
            under.push(c as u32);
            for j in (0..8).filter_map(|s| next(n, c, s)) {
                if seen[j] < turn {
                    seen[j] = turn;
                    heap.push(Reverse((key(level(h, j)), j as u32)));
                }
            }
        }
        // Without a given cell anywhere there is no way out.
        let Some(spill) = spill else { break };
        wet.push_back(spill);
        while let Some(c) = wet.pop_front() {
            for j in (0..8).filter_map(|s| next(n, c, s)) {
                if seen[j] == turn + 1 {
                    seen[j] = turn;
                    h[j] = h[j].max(level(h, c) + 1.0e-3 * (0.5 + random(seed, j as u64)));
                    wet.push_back(j);
                }
            }
        }
        // A cell on the shore may have lost its only way down.
        for &c in &under {
            todo.extend((0..8).filter_map(|s| next(n, c as usize, s)).filter(|&j| is_pit(h, j)).map(|j| j as u32));
        }
    }
    sorted(h, given)
}

/// Fill all hollows in one go, from the given cells up (Priority-Flood, Barnes et al. 2014).
fn flood_all(n: usize, h: &mut [f64], given: &[bool], seed: u64) {
    let key = |h: f64| (h * 1.0e6) as i64;
    let level = |h: &[f64], i: usize| if given[i] { h[i].max(0.0) } else { h[i] };
    let mut done = given.to_vec();
    let mut heap: BinaryHeap<Reverse<(i64, u32)>> = BinaryHeap::new();
    let mut full: VecDeque<u32> = VecDeque::new();
    for i in (0..h.len()).filter(|&i| given[i] && (0..8).any(|s| next(n, i, s).is_some_and(|j| !given[j]))) {
        heap.push(Reverse((key(level(h, i)), i as u32)));
    }
    while let Some(c) = full.pop_front().or_else(|| heap.pop().map(|Reverse((_, c))| c)) {
        let c = c as usize;
        for j in (0..8).filter_map(|s| next(n, c, s)) {
            if std::mem::replace(&mut done[j], true) {
                continue;
            }
            let least = level(h, c) + 1.0e-3 * (0.5 + random(seed, j as u64));
            if h[j] <= least {
                h[j] = least;
                full.push_back(j as u32);
            } else {
                heap.push(Reverse((key(h[j]), j as u32)));
            }
        }
    }
}

/// The cells that aren't `given` by height, lowest first. Shelves of a few cells each, then every
/// shelf on its own: several times as fast as sorting them all.
fn sorted(h: &[f64], given: &[bool]) -> Vec<u32> {
    let (low, high) = h.iter().zip(given).filter(|(_, g)| !**g).fold((f64::MAX, f64::MIN), |r, (&h, _)| (r.0.min(h), r.1.max(h)));
    let shelves = h.len() / 4 + 1;
    let per_m = (shelves - 1) as f64 / (high - low).max(1e-9);
    let shelf: Vec<u32> = par_map(h.len(), |i| if given[i] { u32::MAX } else { ((h[i] - low) * per_m) as u32 });
    let mut start = vec![0u32; shelves + 1];
    shelf.iter().filter(|&&s| s != u32::MAX).for_each(|&s| start[s as usize + 1] += 1);
    (0..shelves).for_each(|s| start[s + 1] += start[s]);
    let mut at = start.clone();
    let mut cells = vec![(0.0f64, 0u32); start[shelves] as usize];
    for (i, &s) in shelf.iter().enumerate().filter(|(_, s)| **s != u32::MAX) {
        cells[at[s as usize] as usize] = (h[i], i as u32);
        at[s as usize] += 1;
    }
    for s in start.windows(2).filter(|s| s[1] - s[0] > 1) {
        cells[s[0] as usize..s[1] as usize].sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    }
    cells.into_iter().map(|c| c.1).collect()
}

/// Blocks of `b × b` cells: their averages, or their sums.
pub fn coarser(n: usize, b: usize, v: &[f64], sum: bool) -> Vec<f64> {
    let c = n.div_ceil(b);
    par_map(c * c, |i| {
        let (x, y) = (i % c * b, i / c * b);
        let (mut all, mut of) = (0.0, 0.0);
        for y in y..(y + b).min(n) {
            for x in x..(x + b).min(n) {
                all += v[y * n + x];
                of += 1.0;
            }
        }
        if sum { all } else { all / of }
    })
}

/// Blocks back to `n × n` cells, read linearly between their middles.
pub fn finer(c: usize, b: usize, v: &[f64], n: usize) -> Vec<f64> {
    if b == 1 {
        return v.to_vec();
    }
    let rows = par_map_heavy(n, |y| {
        let at = |k: usize| {
            let p = ((k as f64 + 0.5) / b as f64 - 0.5).clamp(0.0, (c - 1) as f64);
            let low = (p as usize).min(c.saturating_sub(2));
            (low, (low + 1).min(c - 1), p - low as f64)
        };
        let (top, bottom, fy) = at(y);
        (0..n)
            .map(|x| {
                let (left, right, fx) = at(x);
                let row = |y: usize| v[y * c + left] * (1.0 - fx) + v[y * c + right] * fx;
                row(top) * (1.0 - fy) + row(bottom) * fy
            })
            .collect::<Vec<f64>>()
    });
    rows.concat()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A slope down to a given edge, with bumps: mostly small hollows, or basins that spill into
    /// each other.
    fn bumpy(n: usize, bumps_m: f64, wide: usize) -> (Vec<f64>, Vec<bool>) {
        let h = (0..n * n).map(|i| (i / n) as f64 * 0.5 + bumps_m * random(7, ((i / n / wide) * n + i % n / wide) as u64)).collect();
        (h, (0..n * n).map(|i| i < n).collect())
    }

    #[test]
    fn all_water_finds_its_way_out() {
        let n = 120;
        for (bumps_m, wide) in [(2.0, 1), (300.0, 1), (300.0, 12), (0.0, 1)] {
            let (start, given) = bumpy(n, bumps_m, wide);
            let (mut one, mut all) = (start.clone(), start.clone());
            let order = flood(n, &mut one, &given, 3);
            flood_all(n, &mut all, &given, 3);
            assert_eq!(order.len(), n * n - n);
            let mut place = vec![usize::MAX; n * n];
            order.iter().enumerate().for_each(|(k, &i)| place[i as usize] = k + 1);
            (0..n).for_each(|i| place[i] = 0);
            for i in n..n * n {
                let lower = (0..8).filter_map(|s| next(n, i, s)).filter(|&j| one[j] < one[i]).map(|j| place[j]).min();
                assert!(lower.is_some_and(|p| p < place[i]), "cell {i} holds its water");
                assert!(one[i] >= start[i]);
                // Both ways fill to the same level, but for the little falls across it.
                assert!((one[i] - all[i]).abs() < 2.0, "{} and {} at {i}", one[i], all[i]);
            }
        }
    }

    #[test]
    fn valleys_grow_on_an_even_slope() {
        let n = 96;
        let all = n * n;
        let edge = |i: usize| i < n || i >= all - n || i.is_multiple_of(n) || i % n == n - 1;
        let given: Vec<bool> = (0..all).map(edge).collect();
        // A swell 600 m high.
        let surface: Vec<f64> = (0..all)
            .map(|i| {
                let across = |v: usize| (std::f64::consts::PI * v as f64 / (n - 1) as f64).sin_det();
                600.0 * across(i % n) * across(i / n)
            })
            .collect();
        let one = vec![1.0; all];
        let rules = Rules { n, cell_m: 600.0, given: &given, surface_m: &surface, agree: 20.0, lift: &one, k: &vec![2.0e-6; all], m: &vec![0.45; all], head_m2: &vec![5.0e5; all], wet_m2: &vec![3.6e5; all], steepest: &one, creep: CREEP, headward: HEADWARD, strata: None };
        let run = || {
            let mut h: Vec<f64> = (0..all).map(|i| if given[i] { 0.0 } else { surface[i] + random(5, i as u64) }).collect();
            let rises = evolve(&rules, &mut h, 60, 1, &mut || true).unwrap();
            (h, rises)
        };
        let (h, rises) = run();
        assert!(h.iter().zip(&run().0).all(|(a, b)| a.to_bits() == b.to_bits()));
        let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
        assert!((mean(&h) - mean(&surface)).abs() < 0.12 * mean(&surface), "{} and {}", mean(&h), mean(&surface));
        assert!(rises.iter().all(|r| r.is_finite() && *r >= 0.0));
        // Along a line across the slope the ground now goes up and down.
        let row = n / 3 * n;
        let ups: f64 = (row + 20..row + n - 20).map(|i| (h[i + 1] - h[i]).abs()).sum();
        let was: f64 = (row + 20..row + n - 20).map(|i| (surface[i + 1] - surface[i]).abs()).sum();
        assert!(ups > 2.0 * was, "{ups:.0} m up and down, {was:.0} m before");
        assert!(evolve(&rules, &mut h.clone(), 5, 1, &mut || false).is_none());
    }
}
