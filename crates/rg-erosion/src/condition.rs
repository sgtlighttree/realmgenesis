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
//! The angles are keyed to the position on the globe, not to the node index, so every
//! resolution bends the same rivers the same way (Normal and Ultra must agree, s04).
use crate::jitter::roughness_at;
use crate::solver::priority_flood_fill_eps;
use rg_tectonics::grid::Grid;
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
