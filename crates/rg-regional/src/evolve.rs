//! Land that wears down step by step. (prototype)

use rg_geo::DetMath;
use rg_tectonics::util::par_map;
use std::cmp::Reverse;
use std::collections::BinaryHeap;

pub struct Rules<'a> {
    pub n: usize,
    pub cell: f64,
    /// Heights that stay: sea, lakes, where rivers leave.
    pub given: &'a [bool],
    /// The planet's height, which the average over `agree` cells keeps.
    pub surface: &'a [f64],
    pub agree: f64,
    /// How fast the ground rises here, against its surroundings.
    pub lift: &'a [f64],
    pub k: &'a [f64],
    pub m: &'a [f64],
    pub wet: &'a [f64],
    /// Steepest slope of the hillsides.
    pub steepest: &'a [f64],
    pub river_law: &'a (dyn Fn(f64, f64) -> f64 + Sync),
}

fn hash(a: u64, b: u64) -> f64 {
    let mut x = a.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ b.wrapping_mul(0xC2B2_AE3D_27D4_EB4F);
    x ^= x >> 31;
    x = x.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x ^= x >> 29;
    x = x.wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^= x >> 32;
    (x >> 11) as f64 / (1u64 << 53) as f64
}

const AROUND: [(i32, i32); 8] = [(-1, -1), (0, -1), (1, -1), (-1, 0), (1, 0), (-1, 1), (0, 1), (1, 1)];

fn next(n: usize, i: usize, s: usize) -> Option<usize> {
    let (x, y) = ((i % n) as i32 + AROUND[s].0, (i / n) as i32 + AROUND[s].1);
    (x >= 0 && y >= 0 && x < n as i32 && y < n as i32).then(|| y as usize * n + x as usize)
}

fn ev(k: &str, d: f64) -> f64 {
    std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d)
}

pub fn evolve(r: &Rules, h: &mut Vec<f64>, steps: usize, seed: u64) -> Vec<f64> {
    let (n, all) = (r.n, r.n * r.n);
    let free: Vec<f64> = r.given.iter().map(|&g| !g as u8 as f64).collect();
    let share = crate::bake::smooth(n, &free, r.agree);
    let averaged = |v: &[f64]| -> Vec<f64> {
        let masked: Vec<f64> = (0..all).map(|i| v[i] * free[i]).collect();
        crate::bake::smooth(n, &masked, r.agree).iter().zip(&share).map(|(v, s)| v / s.max(1e-3)).collect()
    };
    let lift_mean = averaged(r.lift);
    let (wander, grow, creep) = (ev("RG_WANDER", 0.5), ev("RG_GROW", 0.05), ev("RG_CREEP", 0.1));
    let (split, jitter) = (ev("RG_SPLIT", 2.5), ev("RG_JITTER", 0.35));
    // The points stand unevenly, or valleys would run along the grid's eight directions.
    let at = |i: usize| ((i % n) as f64 + jitter * (2.0 * hash(seed, 2 * i as u64) - 1.0), (i / n) as f64 + jitter * (2.0 * hash(seed, 2 * i as u64 + 1) - 1.0));
    let long: Vec<[f32; 8]> = par_map(all, |i| {
        let (x, y) = at(i);
        std::array::from_fn(|s| next(n, i, s).map_or(1.0, |j| { let (u, v) = at(j); ((u - x).hypot_det(v - y).max(0.3) * r.cell) as f32 }))
    });
    let far = |s: usize| if AROUND[s].0 != 0 && AROUND[s].1 != 0 { std::f64::consts::SQRT_2 } else { 1.0 };
    let mut dt = r.cell / {
        let i = (0..all).find(|&i| !r.given[i]).unwrap_or(0);
        r.k[i] * (r.river_law)(1.0e7, r.m[i])
    };
    let mut lost = vec![0.0f64; all];
    for step in 0..steps {
        // The ground rises by what it lost lately, more on some blocks.
        for i in (0..all).filter(|&i| !r.given[i]) {
            h[i] += lost[i] * r.lift[i] / lift_mean[i];
        }
        // Water fills hollows (with gravel) and finds its way.
        flood(n, h, r.given, seed ^ step as u64);
        // Lowest first.
        let mut order: Vec<u32> = (0..all as u32).collect();
        order.sort_unstable_by(|&a, &b| h[a as usize].total_cmp(&h[b as usize]).then(a.cmp(&b)));
        let shares: Vec<[f32; 8]> = par_map(all, |i| {
            let mut w = [0.0f32; 8];
            if r.given[i] {
                return w;
            }
            let (mut best, mut most) = (0, 0.0);
            for s in 0..8 {
                if let Some(j) = next(n, i, s) {
                    let fall = (h[i] - h[j].max(0.0)) / long[i][s] as f64 * (1.0 + wander * (hash(seed ^ (i as u64) << 3 ^ s as u64, (step / 4) as u64) - 0.5));
                    if fall > 0.0 && h[j] < h[i] {
                        w[s] = fall as f32;
                        if fall > most {
                            (best, most) = (s, fall);
                        }
                    }
                }
            }
            if split <= 0.0 {
                w = [0.0; 8];
                if most > 0.0 {
                    w[best] = 1.0;
                }
            } else {
                w.iter_mut().for_each(|v| *v = ((*v as f64 / most.max(1e-12)).powf_det(split)) as f32);
                let sum: f32 = w.iter().sum();
                w.iter_mut().for_each(|v| *v /= sum.max(1e-9));
            }
            w
        });
        let mut area = r.wet.to_vec();
        for &i in order.iter().rev() {
            let i = i as usize;
            for s in 0..8 {
                if shares[i][s] > 0.0 && let Some(j) = next(n, i, s) {
                    area[j] += area[i] * shares[i][s] as f64;
                }
            }
        }
        let cut = par_map(all, |i| r.k[i] * (r.river_law)(area[i], r.m[i]) * dt);
        for &i in &order {
            let i = i as usize;
            let (mut a, mut b) = (h[i], 1.0);
            for s in 0..8 {
                if shares[i][s] > 0.0 && let Some(j) = next(n, i, s) {
                    let c = cut[i] * shares[i][s] as f64 / long[i][s] as f64;
                    a += c * h[j].max(0.0).min(h[i]);
                    b += c;
                }
            }
            h[i] = a / b;
        }
        // Hillsides: creep, and slides where they are too steep.
        for _ in 0..ev("RG_SLIDE", 3.0) as usize {
            let moved = par_map(all, |i| {
                if r.given[i] {
                    return h[i];
                }
                let mut sum = 0.0;
                for s in 0..8 {
                    if let Some(j) = next(n, i, s) {
                        let l = far(s);
                        let d = h[j].max(0.0) - h[i];
                        let most = r.steepest[i] * r.cell * l;
                        let over = (d.abs() - most).max(0.0) * d.signum();
                        sum += (creep * 0.1 * d + 0.12 * over) / (l * l);
                    }
                }
                h[i] + sum
            });
            *h = moved;
        }
        // Back to the planet's height over a few tens of km.
        let off: Vec<f64> = averaged(&(0..all).map(|i| r.surface[i] - h[i]).collect::<Vec<_>>());
        let (mut a, mut b, mut c) = (0.0, 0.0, 0.0f64);
        let mean = averaged(h);
        for i in (0..all).filter(|&i| !r.given[i]) {
            a += off[i].abs();
            b += (h[i] - mean[i]).abs();
            c += 1.0;
        }
        dt *= (grow * 2.0 * b / a.max(1e-9)).sqrt().clamp(0.7, 1.4);
        if step % 10 == 0 {
            eprintln!("  step {step}: rises {:.1} m, relief {:.0} m, dt {dt:.3e}", a / c, b / c);
        }
        lost = off;
    }
    for i in (0..all).filter(|&i| !r.given[i]) {
        h[i] = (h[i] + lost[i] * r.lift[i] / lift_mean[i]).max(0.5);
    }
    // From the uneven points to the middles of the cells, along the slope there.
    let even = par_map(all, |i| {
        if r.given[i] {
            return h[i];
        }
        let (x, y) = at(i);
        let (mut xx, mut xy, mut yy, mut xh, mut yh) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for j in (0..8).filter_map(|s| next(n, i, s)) {
            let (u, v) = at(j);
            let (u, v, d) = (u - x, v - y, h[j].max(0.0) - h[i]);
            let w = 1.0 / (u * u + v * v).max(0.1);
            xx += w * u * u;
            xy += w * u * v;
            yy += w * v * v;
            xh += w * u * d;
            yh += w * v * d;
        }
        let det = (xx * yy - xy * xy).max(1e-6);
        let (gx, gy) = ((xh * yy - yh * xy) / det, (yh * xx - xh * xy) / det);
        (h[i] + gx * ((i % n) as f64 - x) + gy * ((i / n) as f64 - y)).max(0.5)
    });
    *h = even;
    (0..all).map(|i| (lost[i] * r.lift[i] / lift_mean[i]).max(0.0) / dt).collect()
}

/// Fill hollows (Barnes et al. 2014).
fn flood(n: usize, h: &mut [f64], given: &[bool], seed: u64) {
    let key = |h: f64| Reverse((h * 1.0e6) as i64);
    let mut done = given.to_vec();
    let mut heap: BinaryHeap<(Reverse<i64>, Reverse<u32>)> = BinaryHeap::new();
    let mut pit: std::collections::VecDeque<u32> = Default::default();
    for i in 0..h.len() {
        if given[i] && (0..8).any(|s| next(n, i, s).is_some_and(|j| !given[j])) {
            heap.push((key(h[i].max(0.0)), Reverse(i as u32)));
        }
    }
    loop {
        let c = match pit.pop_front() {
            Some(c) => c as usize,
            None => match heap.pop() {
                Some((_, Reverse(c))) => c as usize,
                None => break,
            },
        };
        for s in 0..8 {
            let Some(j) = next(n, c, s) else { continue };
            if std::mem::replace(&mut done[j], true) {
                continue;
            }
            let least = h[c].max(0.0) + 1.0e-3 * (0.5 + hash(seed, j as u64));
            if h[j] <= least {
                h[j] = least;
                pit.push_back(j as u32);
            } else {
                heap.push((key(h[j]), Reverse(j as u32)));
            }
        }
    }
}

/// Averages of blocks of `b × b` cells.
pub fn coarser(n: usize, b: usize, v: &[f64]) -> Vec<f64> {
    let c = n / b;
    par_map(c * c, |i| {
        let (x, y) = (i % c * b, i / c * b);
        (0..b * b).map(|k| v[(y + k / b) * n + x + k % b]).sum::<f64>() / (b * b) as f64
    })
}

/// Back to twice as many cells a side.
pub fn finer(c: usize, v: &[f64], to: usize) -> Vec<f64> {
    let b = to / c;
    par_map(to * to, |i| {
        let at = |k: usize| ((k as f64 + 0.5) / b as f64 - 0.5).clamp(0.0, (c - 1) as f64);
        let (x, y) = (at(i % to), at(i / to));
        let (x0, y0) = ((x as usize).min(c - 2), (y as usize).min(c - 2));
        let (fx, fy) = (x - x0 as f64, y - y0 as f64);
        let g = |x: usize, y: usize| v[y * c + x];
        (g(x0, y0) * (1.0 - fx) + g(x0 + 1, y0) * fx) * (1.0 - fy) + (g(x0, y0 + 1) * (1.0 - fx) + g(x0 + 1, y0 + 1) * fx) * fy
    })
}
