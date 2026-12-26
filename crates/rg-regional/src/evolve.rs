//! Land that wears down step by step until its valleys have found their places.
//!
//! In every step the ground rises by what it lost lately, water runs over it, rivers cut and
//! hillsides slide. A valley that cuts faster than its neighbour takes land from it, so valleys end up
//! branching and spaced like real ones. (Before, the bake drew one river tree and set all heights
//! from it. Streams that began side by side stayed side by side: long thin ridges like a comb.)
//!
//! Heights stay the planet's: what the average over about one of its cells loses comes back as uplift.

use crate::bake::{cutting, smooth};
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
}

/// The ground loses about this share of its relief in a step.
const SHARE: f64 = 0.05;
/// How far a cell's point stands from its middle, in cells. On an even grid valleys run in its eight
/// directions.
const ASIDE: f64 = 0.35;
/// How differently passable the ways down from a cell are; they change every few steps.
const WANDER: f64 = 0.5;
/// Share of the height difference to its neighbours that a hilltop loses to creeping soil in a pass.
const CREEP: f64 = 0.002;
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
    let speed = |i: usize, area: f64| r.k[i] * cutting(area.max(r.head_m2[i]), r.m[i]);
    // Years in a step; it soon finds its own length.
    let mut dt = free.first().map_or(1.0, |&i| r.cell_m / speed(i, 1.0e7));
    let mut lost = vec![0.0f64; all];
    for step in 0..steps {
        if !go_on() {
            return None;
        }
        free.iter().for_each(|&i| h[i] += lost[i] * lift[i]);
        let mut order = flood(n, h, r.given, seed ^ step as u64);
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
                let j = next(n, i, s).expect("water stays on the grid");
                area[j] += area[i] * ways[i][s] as f64;
            }
        }
        // Downstream first, so each cell sees its neighbours' new heights: stable however long a step.
        let cut = par_map(all, |i| if r.given[i] { 0.0 } else { speed(i, area[i]) * dt });
        for i in order.drain(..) {
            let i = i as usize;
            let (mut a, mut b) = (h[i], 1.0);
            for s in (0..8).filter(|&s| ways[i][s] > 0.0) {
                let j = next(n, i, s).expect("water stays on the grid");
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
                for s in 0..8 {
                    if let Some(j) = next(n, i, s) {
                        let up = h[j].max(0.0) - h[i];
                        let over = (up.abs() - r.steepest[i] * r.cell_m * FAR[s]).max(0.0);
                        sum += (CREEP * up + SLIDES * over.copysign(up)) / (FAR[s] * FAR[s]);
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

/// Fill hollows, so that all water runs to a given cell (Priority-Flood, Barnes et al. 2014).
/// Returns the free cells, every one after those it can drain to.
fn flood(n: usize, h: &mut [f64], given: &[bool], seed: u64) -> Vec<u32> {
    // Whole micrometres: a heap needs an exact order.
    let key = |h: f64| (h * 1.0e6) as i64;
    let mut done = given.to_vec();
    let mut heap: BinaryHeap<Reverse<(i64, u32)>> = BinaryHeap::new();
    let mut hollow: VecDeque<u32> = VecDeque::new();
    for i in (0..h.len()).filter(|&i| given[i] && (0..8).any(|s| next(n, i, s).is_some_and(|j| !given[j]))) {
        heap.push(Reverse((key(h[i].max(0.0)), i as u32)));
    }
    while let Some(c) = hollow.pop_front().or_else(|| heap.pop().map(|Reverse((_, c))| c)) {
        let c = c as usize;
        for j in (0..8).filter_map(|s| next(n, c, s)) {
            if std::mem::replace(&mut done[j], true) {
                continue;
            }
            let least = h[c].max(0.0) + 1.0e-3 * (0.5 + random(seed, j as u64));
            if h[j] <= least {
                h[j] = least;
                hollow.push_back(j as u32);
            } else {
                heap.push(Reverse((key(h[j]), j as u32)));
            }
        }
    }
    let mut order: Vec<(i64, u32)> = (0..h.len()).filter(|&i| !given[i]).map(|i| (key(h[i]), i as u32)).collect();
    // Two cells within a micrometre: the exact height decides.
    order.sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| h[a.1 as usize].total_cmp(&h[b.1 as usize])).then(a.1.cmp(&b.1)));
    order.into_iter().map(|o| o.1).collect()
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
