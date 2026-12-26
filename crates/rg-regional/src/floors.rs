//! Flat valley floors. A river moves sideways and planes its valley to a floor of gravel, wide in
//! soft rock, hardly any in hard rock. The solve knows only how deep rivers cut, so its valleys are
//! all V-shaped.

use crate::planet::roughness;
use glam::DVec3;
use rg_erosion::Network;
use rg_geo::DetMath;
use rg_noise::salt;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::{par_map, smoothstep};
use std::cmp::Reverse;
use std::collections::BinaryHeap;

/// Half the width of the floor, m, for an upstream area in km². The upper Rhône and the Inn have
/// floors 2-3 km wide at some 5,000 km².
pub fn half_width_m(area_km2: f64, soft: f64, cell_m: f64) -> f64 {
    if area_km2 < 2.0 {
        return 0.0;
    }
    // Also in the hardest rock a gorge isn't a slot one sample wide.
    let gorge = 0.75 * cell_m * smoothstep(2.0, 12.0, area_km2);
    gorge.max(22.0 * area_km2.powf_det(0.45) * (0.8 * soft).clamp(-1.8, 1.4).exp_det())
}

/// Rise of a floor away from its river.
const RISE: f64 = 0.006;

/// How deep rivers have cut into flat country since the ice ages began, m. Sea level, rain and the
/// rising of the land changed faster than plains could follow: the Seine's valley lies 100 m deep in
/// its plain, those of Kansas 50. Nearly nothing close to sea level.
pub fn cut_into_plains_m(d: DVec3, radius: f64, ground_m: f64, soft: f64, seed: u64) -> f64 {
    let usual = 62.0 * (0.9 * roughness(d, radius, 300_000.0, 60_000.0, salt(seed, 84)) - 0.35 * soft).exp_det();
    usual.min(0.4 * ground_m.max(0.0))
}

/// Those valleys as height above the rivers: steep beside them, level further off. Grows upstream
/// everywhere, so water still runs the same way.
pub fn young_valleys(net: &Network, given: &[bool], length_m: &dyn Fn(usize) -> f64, deep_m: &[f64]) -> Vec<f64> {
    let (mut way, mut up) = (vec![0.0f64; given.len()], vec![0.0f64; given.len()]);
    for &i in &net.stack {
        let i = i as usize;
        if given[i] {
            continue;
        }
        let r = net.receiver[i] as usize;
        // The cut runs up large rivers first; on 3 km of slope it is as good as gone.
        way[i] = way[r] + length_m(i) / 3_000.0 * (net.area[i] * 1.0e-6).max(1.0).powf_det(-0.45);
        up[i] = up[r].max(deep_m[i] * (1.0 - (-way[i]).exp_det()));
    }
    up
}

/// Lower the ground beside rivers to their floor. Cells in `given` stay as they are.
pub fn widen(grid: &Grid, net: &Network, given: &[bool], half_m: &[f64], radius: f64, h: &mut [f64]) {
    // Best first by the height of the floor, so each cell gets its lowest.
    let mut heap: BinaryHeap<Reverse<(i64, u32, u32)>> = BinaryHeap::new(); // height mm, cell, metres left
    let key = |h: f64| (h * 1.0e3) as i64;
    let mut floor = vec![i64::MAX; h.len()];
    for i in (0..h.len()).filter(|&i| !given[i] && half_m[i] > 0.0 && net.receiver[i] != i as u32) {
        heap.push(Reverse((key(h[i]), i as u32, half_m[i] as u32)));
    }
    while let Some(Reverse((z, i, left))) = heap.pop() {
        let i = i as usize;
        if floor[i] <= z {
            continue;
        }
        floor[i] = z;
        for &j in grid.neighbors(i) {
            let j = j as usize;
            let far = (grid.dir[i] - grid.dir[j]).length() * radius;
            let to = z + key(RISE * far);
            // The last step reaches a cell only in part; without that floors would grow in whole cells.
            let part = ((left as f64) / far).min(1.0);
            // Only ground that drains to this river: beyond a divide the next river would need a slot
            // to get out again.
            let own = floor[net.receiver[j] as usize] != i64::MAX;
            if given[j] || !own || part < 0.15 || to >= floor[j] || key(h[j]) <= to {
                continue;
            }
            if part < 1.0 {
                let z = to as f64 * 1.0e-3;
                h[j] = h[j].min(z + (h[j] - z) * (1.0 - part));
            } else {
                heap.push(Reverse((to, j as u32, (left as f64 - far) as u32)));
            }
        }
    }
    for i in (0..h.len()).filter(|&i| floor[i] != i64::MAX) {
        h[i] = h[i].min(floor[i] as f64 * 1.0e-3);
    }
}

/// How high the ground stands `r` cells from cell `i`, above it, m: the usual side of a valley, not
/// where the river itself runs.
pub fn walls_m(side: usize, h: &[f64], i: usize, r: f64) -> f64 {
    let (x, y) = ((i % side) as f64, (i / side) as f64);
    let mut up: [f64; 16] = std::array::from_fn(|k| {
        let (sin, cos) = (k as f64 * std::f64::consts::PI / 8.0).sin_cos_det();
        let at = |v: f64| v.clamp(0.0, side as f64 - 1.001);
        let (u, v) = (at(x + r * cos), at(y + r * sin));
        let (fu, fv, c) = (u.fract(), v.fract(), v as usize * side + u as usize);
        let z = (h[c] * (1.0 - fu) + h[c + 1] * fu) * (1.0 - fv) + (h[c + side] * (1.0 - fu) + h[c + side + 1] * fu) * fv;
        (z - h[i]).max(0.0)
    });
    up.sort_unstable_by(f64::total_cmp);
    up[7..13].iter().sum::<f64>() / 6.0
}

/// Fill valleys with gravel up to a floor about `2 * half_m` wide. Its edge follows the hillsides.
pub fn fill(grid: &Grid, side: usize, cell_m: f64, net: &Network, given: &[bool], half_m: &[f64], h: &mut [f64]) {
    let n = h.len();
    let river = |i: usize| !given[i] && half_m[i] > 0.0 && net.receiver[i] != i as u32;
    // How high the ground stands where the floor should end.
    let mut deep = par_map(n, |i| {
        if !river(i) {
            return 0.0;
        }
        walls_m(side, h, i, half_m[i] / cell_m)
    });
    // Even along the river.
    for _ in 0..12 {
        let mut sum = deep.clone();
        let mut of = vec![1.0f64; n];
        for i in (0..n).filter(|&i| river(i)) {
            let r = net.receiver[i] as usize;
            if river(r) {
                let w = net.area[i] / net.area[r];
                sum[i] += deep[r];
                of[i] += 1.0;
                sum[r] += w * deep[i];
                of[r] += w;
            }
        }
        (0..n).for_each(|i| deep[i] = sum[i] / of[i]);
    }
    let mut top: Vec<f64> = (0..n).map(|i| h[i] + deep[i]).collect();
    for &i in net.stack.iter().rev() {
        let (i, r) = (i as usize, net.receiver[i as usize] as usize);
        if river(i) && river(r) {
            top[r] = top[r].min(top[i] - 0.01).max(h[r]);
        }
    }
    // Where a side river comes in, its floor starts from the larger one's.
    for &i in &net.stack {
        let (i, r) = (i as usize, net.receiver[i as usize] as usize);
        if river(i) && river(r) {
            top[i] = top[i].min(top[r] + 0.015 * cell_m).max(h[i]);
        }
    }
    // Every cell gets the floor of the river it drains to.
    let mut floor = vec![(f64::NEG_INFINITY, 0.0f64, 0u32); n]; // height, how far it goes, river cell
    for &i in &net.stack {
        let i = i as usize;
        floor[i] = if river(i) { (top[i], half_m[i], i as u32) } else if given[i] { floor[i] } else { floor[net.receiver[i] as usize] };
    }
    for i in (0..n).filter(|&i| !given[i]) {
        let (z, half, c) = floor[i];
        if z.is_finite() {
            let c = c as usize;
            let far = ((i % side) as f64 - (c % side) as f64).hypot_det((i / side) as f64 - (c / side) as f64) * cell_m;
            let z = z + RISE * far - 0.05 * (far - 2.0 * half).max(0.0);
            // No sharp edge where the hillside meets the gravel.
            let soft = 0.15 * (z - h[c]).max(0.0) + 1.0;
            let over = (h[i] - z) / soft;
            h[i] = if over >= 1.0 { h[i] } else if over <= -1.0 { z } else { z + soft * 0.25 * (over + 1.0) * (over + 1.0) };
        }
    }
    let _ = grid;
}

/// The solve gives the height of points; an elevation model gives the average of a cell. Without
/// this, steep ground is speckled where neighbouring samples belong to different slopes.
pub fn average(grid: &Grid, given: &[bool], h: &mut [f64]) {
    let new = par_map(h.len(), |i| {
        if given[i] {
            return h[i];
        }
        let next = grid.neighbors(i);
        0.5 * h[i] + 0.5 * next.iter().map(|&j| h[j as usize].max(0.0)).sum::<f64>() / next.len() as f64
    });
    h.copy_from_slice(&new);
}

/// Where a river runs on across the corner of two cells, the two cells beside that corner come down
/// most of the way to its bed. Else a river at an angle to the grid is a row of pits with walls between.
pub fn open_corners(grid: &Grid, net: &Network, beds: &[bool], keep: &[bool], h: &mut [f64]) {
    for i in (0..h.len()).filter(|&i| beds[i]) {
        let next = net.receiver[i] as usize;
        let beside = grid.neighbors(next);
        // Cells that share a side have more than two neighbours in common.
        let corner: Vec<usize> = grid.neighbors(i).iter().filter(|j| beside.contains(j)).map(|&j| j as usize).collect();
        if next == i || corner.len() != 2 {
            continue;
        }
        let bed = h[i].max(h[next]);
        for j in corner {
            if !beds[j] && !keep[j] && h[j] > bed {
                h[j] = bed + 0.35 * (h[j] - bed);
            }
        }
    }
}
