//! A window as a grid for the planet's own routing.

use glam::DVec3;
use rg_geo::{DetMath, Window};
use rg_tectonics::grid::Grid;
use rg_tectonics::util::par_map;

/// The window as the kind of grid the planet's own routing works on. Node = row · n + column.
pub fn grid(w: &Window) -> Grid {
    let n = w.n;
    let dir: Vec<DVec3> = par_map(n * n, |i| w.dir((i % n) as f64, (i / n) as f64));
    let step = w.cell_m() / w.radius_m;
    // A gnomonic cell covers step² · cos³ of the angle from the centre.
    let weight = dir.iter().map(|d| (step * step * d.dot(w.centre).powi_det(3) / (4.0 * std::f64::consts::PI)) as f32).collect();
    let mut adj_start = Vec::with_capacity(n * n + 1);
    let mut adj = Vec::with_capacity(8 * n * n);
    adj_start.push(0);
    for i in 0..n * n {
        let (x, y) = ((i % n) as i64, (i / n) as i64);
        for (dy, dx) in [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)] {
            let (a, b) = (x + dx, y + dy);
            if a >= 0 && b >= 0 && a < n as i64 && b < n as i64 {
                adj.push((b * n as i64 + a) as u32);
            }
        }
        adj_start.push(adj.len() as u32);
    }
    Grid {
        // The resolution a whole planet of such cells would have: river steering reads the
        // cell size from it.
        res: (std::f64::consts::FRAC_PI_2 / step).round() as u32,
        n: n * n,
        dir,
        weight,
        adj_start,
        adj,
        min_edge: (0.99 * step) as f32,
        max_edge: (step * std::f64::consts::SQRT_2) as f32,
        // Only for converting to and from cube faces, which a window doesn't have.
        sample_node: Vec::new(),
        node_sample: Vec::new(),
    }
}
