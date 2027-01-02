//! Drainage on imported heightmaps (s09, s10).
//!
//! A drawn heightmap has no river valleys: its slopes are smooth ramps and it is full of
//! small pits. Routed like eroded land, its rivers run ruler-straight along the lattice's
//! eight directions and every pit becomes a lake. This prepares what the **routing and the
//! lakes** see on pinned (heightmap) land. The committed heights are not touched.
//!
//! 1. **Shallow pits are drawing noise:** a depression no deeper than `pit_m` is filled, so
//!    only basins the map really draws hold a lake ([`fill_shallow_pits`]).
//! 2. **Steering:** each node gets an angle by which its river may leave the straight
//!    downhill direction ([`steering`]). `Network::route` follows that bent direction as
//!    closely as the lattice allows and still only ever steps to a lower neighbour.
//!
//! 3. **Real valleys win:** where the map itself is hilly inside a cell, rivers follow its lowest
//!    ground ([`valley_bed`]) and are not steered ([`smooth_part`]). A cell's average dams a
//!    gorge with its own sides: a real map of the Philippines had a lake in the Cagayan valley
//!    and no Agusan mouth (s10).
//!
//! The angles are keyed to the position on the globe, not to the node index, so every
//! resolution bends the same rivers the same way (Normal and Ultra must agree, s04).
use rg_geo::CubeField;
use crate::jitter::roughness_at;
use crate::solver::{Network, priority_flood_fill_eps};
use rg_tectonics::grid::Grid;
use rg_tectonics::map_rivers::{AT_SEA, UNKNOWN};
use rg_tectonics::util::par_map;

/// Depressions on heightmap land up to this deep (m) are filled before lakes are worked out
/// (s09: lakes fell from 2.6% to 1.7% of land on Klerga V2; Earth ~2–3% with far smaller lakes).
pub const PIT_M: f64 = 40.0;
/// Longest wavelength of the bends, km. Shorter ones follow down to two cells.
const BEND_WAVELENGTH_KM: f64 = 400.0;
/// The largest angle between a river's course and the straight downhill direction.
const BEND_MAX_DEG: f64 = 75.0;

/// `h` with the shallow pits of heightmap land filled to their spill height. `pin` is the
/// heightmap's weight per node (0..1).
pub fn fill_shallow_pits(grid: &Grid, h: &[f64], ocean: &[bool], pin: &[f64], pit_m: f64) -> Vec<f64> {
    let n = grid.n;
    let mut filled = h.to_vec();
    priority_flood_fill_eps(grid, &mut filled, ocean, None, 0.0);
    let in_pit = |i: usize| !ocean[i] && filled[i] - h[i] > 1e-9;
    let mut out = h.to_vec();
    let mut seen = vec![false; n];
    for start in 0..n {
        if seen[start] || !in_pit(start) {
            continue;
        }
        // Collect the whole depression, then decide by its deepest point.
        seen[start] = true;
        let (mut members, mut stack, mut deepest) = (Vec::new(), vec![start], 0.0f64);
        while let Some(i) = stack.pop() {
            members.push(i);
            deepest = deepest.max(filled[i] - h[i]);
            for &j in grid.neighbors(i) {
                let j = j as usize;
                if !seen[j] && in_pit(j) {
                    seen[j] = true;
                    stack.push(j);
                }
            }
        }
        if deepest <= pit_m {
            for i in members {
                if pin[i] >= 0.5 {
                    out[i] = filled[i];
                }
            }
        }
    }
    out
}

/// A cell whose average lies this far above its lowest ground (m) has a valley of its own.
const HAS_VALLEY_M: f64 = 50.0;

/// What rivers and lakes see on heightmap land: the lowest ground of each cell (`valley`, NaN
/// where unknown), with shallow pits filled. Elsewhere `h`.
pub fn valley_bed(grid: &Grid, h: &[f64], valley: Option<&[f64]>, ocean: &[bool], pin: &[f64]) -> Vec<f64> {
    let mut bed = h.to_vec();
    if let Some(valley) = valley {
        for i in (0..grid.n).filter(|&i| !ocean[i] && pin[i] >= 0.5) {
            bed[i] = h[i].min(valley[i]).max(1.0); // `min` skips NaN
        }
    }
    fill_shallow_pits(grid, &bed, ocean, pin, PIT_M)
}

/// How deep a map's own lakes are taken to be, m: the map shows only their surface. Drawn at
/// depths over 2 m, so the shore lies halfway between a lake cell and a dry one.
const MAP_LAKE_DEPTH_M: f64 = 4.0;

/// Fill the lakes the map itself has (`lake`), each level with its own surface.
pub fn add_map_lakes(grid: &Grid, lake: Option<&CubeField<u8>>, valley: Option<&[f64]>, ocean: &[bool], h: &mut [f64], depth: &mut [f64]) {
    let Some(lake) = lake else { return };
    for i in (0..grid.n).filter(|&i| !ocean[i] && lake.data[grid.node_sample[i] as usize] > 0) {
        // The cell's average includes some shore; its lowest ground is the water.
        let water = valley.map_or(h[i], |v| h[i].min(v[i]));
        depth[i] = depth[i].max(MAP_LAKE_DEPTH_M);
        h[i] = (water - depth[i]).max(1.0);
    }
}

/// The heightmap's weight where the drawing is smooth inside a cell, 0 where it has valleys.
pub fn smooth_part(h: &[f64], valley: Option<&[f64]>, pin: &[f64]) -> Vec<f64> {
    let Some(valley) = valley else { return pin.to_vec() };
    (0..h.len()).map(|i| if h[i] - valley[i] > HAS_VALLEY_M { 0.0 } else { pin[i] }).collect()
}

/// The way from cell `i` to the ocean nearest to where the map's river meets it (`mouth`), within
/// four steps: a bay on the map may be too narrow to have a cell of its own.
fn way_to_sea(grid: &Grid, ocean: &[bool], i: usize, mouth: usize) -> Option<Vec<usize>> {
    let far = |a: usize| (grid.dir[a] - grid.dir[mouth]).length_squared();
    let mut from = vec![(i, usize::MAX)]; // (cell, place of the one before it in this list)
    let mut ring = 0..1;
    for _ in 0..4 {
        for at in ring.clone() {
            for &b in grid.neighbors(from[at].0) {
                if from.iter().all(|f| f.0 != b as usize) {
                    from.push((b as usize, at));
                }
            }
        }
        ring = ring.end..from.len();
        if let Some(mut at) = ring.clone().filter(|&k| ocean[from[k].0]).min_by(|&a, &b| far(from[a].0).total_cmp(&far(from[b].0))) {
            let mut way = Vec::new();
            while at != usize::MAX {
                way.push(from[at].0);
                at = from[at].1;
            }
            way.reverse();
            return Some(way);
        }
    }
    None
}

/// Give imported land the map's own rivers (`downstream`, see `rg_tectonics::map_rivers`). `net`
/// must be routed and stacked; it is again afterwards. Water that ended in a lake without a way
/// out still does: the map's rivers know nothing of the climate, so they all run to the sea.
pub fn follow_map(grid: &Grid, net: &mut Network, downstream: Option<&CubeField<u32>>, pin: &[f64], ocean: &[bool], sink: &[bool]) {
    let Some(downstream) = downstream else { return };
    let before = net.receiver.clone();
    let mut stays = vec![false; grid.n];
    for &i in &net.stack {
        let i = i as usize; // after its receiver
        stays[i] = (sink[i] && !ocean[i]) || stays[before[i] as usize];
    }
    let free = |i: usize| pin[i] >= 0.5 && !sink[i] && !stays[i];
    let next = |i: usize| downstream.data[grid.node_sample[i] as usize];
    for i in (0..grid.n).filter(|&i| free(i) && next(i) < AT_SEA) {
        net.receiver[i] = next(i);
    }
    for i in (0..grid.n).filter(|&i| free(i) && next(i) >= AT_SEA && next(i) != UNKNOWN) {
        if let Some(way) = way_to_sea(grid, ocean, i, (next(i) & !AT_SEA) as usize)
            && way[..way.len() - 1].iter().all(|&a| !sink[a])
        {
            for step in way.windows(2) {
                net.receiver[step[0]] = step[1] as u32;
            }
        }
    }
    net.build_stack();
    // The map's rivers and the others may meet in a circle. The stack only holds what runs out
    // somewhere. So give the cells on each circle their old course back, until there are none.
    for _ in 0..40 {
        if net.stack.len() == grid.n {
            return;
        }
        let mut mark = vec![0u32; grid.n]; // the walk that came by here
        net.stack.iter().for_each(|&i| mark[i as usize] = u32::MAX);
        for start in 0..grid.n {
            let mut i = start;
            while mark[i] == 0 {
                mark[i] = start as u32 + 1;
                i = net.receiver[i] as usize;
            }
            if mark[i] == start as u32 + 1 {
                // Back on this walk: `i` is on a circle.
                let first = i;
                loop {
                    let next = net.receiver[i] as usize;
                    net.receiver[i] = before[i];
                    i = next;
                    if i == first {
                        break;
                    }
                }
            }
        }
        net.build_stack();
    }
    // Still not: everything that doesn't run out goes back, which always does.
    let mut runs_out = vec![false; grid.n];
    net.stack.iter().for_each(|&i| runs_out[i as usize] = true);
    for i in (0..grid.n).filter(|&i| !runs_out[i]) {
        net.receiver[i] = before[i];
    }
    net.build_stack();
}

/// Per node, the angle (radians, + = left) between a river's course and straight downhill.
/// `NaN` off the heightmap: those nodes keep plain steepest descent.
pub fn steering(grid: &Grid, radius_m: f64, pin: &[f64], seed: u64) -> Vec<f64> {
    let cell_m = std::f64::consts::FRAC_PI_2 * radius_m / grid.res as f64;
    let salt = (seed as u32) ^ 0xC0ED_17E5;
    par_map(grid.n, |i| {
        if pin[i] < 0.5 {
            return f64::NAN;
        }
        roughness_at(grid.dir[i], radius_m, BEND_WAVELENGTH_KM * 1e3, 2.0 * cell_m, salt) * BEND_MAX_DEG.to_radians()
    })
}

#[cfg(test)]
mod valley_tests {
    use super::*;

    /// s10: a real map's gorge, narrower than a cell, was dammed by its own sides.
    #[test]
    fn rivers_see_the_valley_not_the_average() {
        let grid = Grid::new(8);
        let ocean = vec![false; grid.n];
        let mut pin = vec![1.0; grid.n];
        let h = vec![500.0; grid.n];
        let mut valley = vec![490.0; grid.n];
        (valley[3], valley[4], valley[5]) = (100.0, f64::NAN, 100.0);
        pin[5] = 0.0;
        let smooth = smooth_part(&h, Some(&valley), &pin);
        assert_eq!((smooth[3], smooth[4], smooth[6]), (0.0, 1.0, 1.0), "only the gorge has its own valley");
        let bed = valley_bed(&grid, &h, Some(&valley), &ocean, &pin);
        assert!(bed[3] < 500.0, "the gorge is open: {}", bed[3]);
        assert_eq!((bed[4], bed[5]), (500.0, 500.0), "unknown valleys and free land keep their height");
        assert!(bed.iter().all(|b| b.is_finite()));
    }

    /// The map's rivers win, and where they would make a circle with the others the water still
    /// reaches the sea.
    #[test]
    fn map_rivers_always_run_out() {
        let grid = Grid::new(16);
        let h: Vec<f64> = grid.dir.iter().map(|d| 1000.0 * (d.z + 0.5)).collect();
        let sea: Vec<bool> = h.iter().map(|&v| v <= 0.0).collect();
        let mut net = Network::new(grid.n);
        net.route(&grid, &h, &sea);
        net.build_stack();
        let plain = net.receiver.clone();
        let of = |i: usize| grid.node_sample[i] as usize;
        let start = grid.nearest_node(glam::DVec3::X);
        let side = *grid.neighbors(start).iter().find(|&&j| !sea[j as usize] && j != plain[start] && plain[j as usize] as usize != start).unwrap();
        let (up, up_to) = (grid.nearest_node(glam::DVec3::Z), plain[grid.nearest_node(glam::DVec3::Z)] as usize);
        let mut map = CubeField::<u32>::new(16);
        map.data.fill(u32::MAX);
        map.data[of(start)] = side;
        map.data[of(up_to)] = up as u32; // uphill, back to where its water comes from
        follow_map(&grid, &mut net, Some(&map), &vec![1.0; grid.n], &sea, &sea);
        assert_eq!(net.receiver[start], side);
        assert_eq!(net.receiver[up_to], plain[up_to], "the circle is broken");
        assert_eq!(net.stack.len(), grid.n);
    }
}
