//! Flat valley floors. A river moves sideways and planes its valley to a floor of gravel, wide in
//! soft rock, hardly any in hard rock. The solve knows only how deep rivers cut, so its valleys are
//! all V-shaped.

use rg_erosion::Network;
use rg_geo::DetMath;
use rg_tectonics::grid::Grid;
use std::cmp::Reverse;
use std::collections::BinaryHeap;

/// Half the width of the floor, m, for an upstream area in km². The upper Rhône and the Inn have
/// floors 2-3 km wide at some 5,000 km².
pub fn half_width_m(area_km2: f64, soft: f64) -> f64 {
    if area_km2 < 15.0 { 0.0 } else { 28.0 * area_km2.powf_det(0.45) * (0.8 * soft).clamp(-1.8, 1.4).exp_det() }
}

/// Rise of a floor away from its river.
const RISE: f64 = 0.006;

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
            if given[j] || part < 0.15 || to >= floor[j] || key(h[j]) <= to {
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
