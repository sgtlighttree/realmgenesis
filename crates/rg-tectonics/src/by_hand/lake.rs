//! Drawn lakes on a grid.

use super::{Lake, Line};
use crate::grid::Grid;
use crate::util::{fbm, par_map};
use glam::DVec3;
use rg_geo::DetMath;

/// One lake: cells that hang together, and how deep it is in each, m.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct LakeCells {
    pub cells: Vec<u32>,
    pub depth_m: Vec<f64>,
}

/// The shallowest water that counts as a lake on every map, m.
const SHALLOWEST_M: f64 = 5.0;

impl LakeCells {
    /// Digs the bed below the water, which stands as high as the lowest cell, or the water there.
    pub fn dig(&self, h: &mut [f64], depth: &mut [f64]) {
        let water = self.cells.iter().map(|&c| h[c as usize] + depth[c as usize]).fold(f64::INFINITY, f64::min);
        for (&c, d) in self.cells.iter().zip(&self.depth_m) {
            let c = c as usize;
            h[c] = (water - d).max(1.0); // what lies below 0 would be sea
            depth[c] = (water - h[c]).max(SHALLOWEST_M);
        }
    }

    pub fn level(&self, h: &[f64]) -> f64 {
        self.cells.iter().map(|&c| h[c as usize]).fold(f64::INFINITY, f64::min)
    }
}

/// How far a shore wanders from the drawn outline, as a share of half the width.
const SHORE: f64 = 0.45;

/// How far across a lake `d` lies: 0 on its line, 1 at its shore, None outside.
pub fn across(l: &Lake, line: &Line, radius_m: f64, salt: u32, d: DVec3) -> Option<f64> {
    let half = 500.0 * l.width_km;
    let spot = line.spot(d, (1.0 + SHORE) * half)?;
    let shore = 1.0 + (2.0 * SHORE * fbm(d, salt, radius_m / (0.9 * half).max(40_000.0), 3, 0.5)).clamp(-SHORE, SHORE);
    Some(spot.distance_m / (half * shore)).filter(|&t| t <= 1.0)
}

/// Where lakes can lie, per node.
pub struct Bed<'a> {
    pub ocean: &'a [bool],
    /// Nature's own inland seas.
    pub sea: &'a [bool],
    /// Closed plateaus: a lake lies on one or beside it, not across its rim.
    pub closed: &'a [bool],
    /// Not to be changed (imported heightmaps).
    pub held: &'a [bool],
}

/// The cells of each lake: on land, not at a coast (that would be a bay), not on held ground, and
/// with a shore between two lakes. A lake that falls apart keeps its largest part.
pub fn fill(grid: &Grid, lakes: &[Lake], radius_m: f64, bed: &Bed, salt: u32) -> Vec<LakeCells> {
    let water = |a: usize| bed.ocean[a] || bed.sea[a];
    let mut near_other = vec![false; grid.n];
    let mut out = Vec::new();
    for l in lakes {
        let half = 500.0 * l.width_km;
        let line = Line::new(&l.path, radius_m, 0.2 * half);
        let mut depth = par_map(grid.n, |a| {
            let coast = || grid.neighbors(a).iter().any(|&b| water(b as usize));
            match across(l, &line, radius_m, salt, grid.dir[a]) {
                Some(t) if !(water(a) || bed.held[a] || near_other[a] || coast()) => (l.depth_m * (1.0 - t.powi_det(2)).max(0.05).sqrt()).max(SHALLOWEST_M),
                _ => 0.0,
            }
        });
        let mut best = LakeCells::default();
        for start in 0..grid.n {
            if depth[start] == 0.0 {
                continue;
            }
            let mut part = LakeCells { cells: vec![start as u32], depth_m: vec![std::mem::take(&mut depth[start])] };
            let mut at = 0;
            while at < part.cells.len() {
                for &j in grid.neighbors(part.cells[at] as usize) {
                    if depth[j as usize] > 0.0 && bed.closed[j as usize] == bed.closed[start] {
                        part.cells.push(j);
                        part.depth_m.push(std::mem::take(&mut depth[j as usize]));
                    }
                }
                at += 1;
            }
            if part.cells.len() > best.cells.len() {
                best = part;
            }
        }
        for &c in &best.cells {
            near_other[c as usize] = true;
            grid.neighbors(c as usize).iter().for_each(|&j| near_other[j as usize] = true);
        }
        out.push(best);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mask::dir_of;

    #[test]
    fn lakes_are_whole_and_apart() {
        let grid = Grid::new(192);
        let ocean: Vec<bool> = (0..grid.n).map(|i| grid.dir[i].x < 0.5).collect();
        let none = vec![false; grid.n];
        let lake = |lat: f64, lon: f64, width_km: f64| Lake { path: vec![dir_of(lat, lon)], width_km, depth_m: 300.0 };
        let all = fill(&grid, &[lake(0.0, 0.0, 400.0), lake(0.0, 3.0, 400.0), lake(0.0, 120.0, 400.0)], 6.371e6, &Bed { ocean: &ocean, sea: &none, closed: &none, held: &none }, 1);
        assert!(all[0].cells.len() > 30 && !all[1].cells.is_empty() && all[2].cells.is_empty());
        assert!(!all[0].cells.iter().any(|&c| grid.neighbors(c as usize).iter().any(|j| all[1].cells.contains(j))), "no shore between them");
        let (mut h, mut depth) = (vec![800.0; grid.n], vec![0.0; grid.n]);
        all[0].dig(&mut h, &mut depth);
        assert!(all[0].cells.iter().all(|&c| (h[c as usize] + depth[c as usize] - 800.0).abs() < 1e-9), "the water isn't level");
        assert!(depth.iter().fold(0.0, |a: f64, &b| a.max(b)) > 280.0);
        // On one side of a rim, and not into a sea.
        let north: Vec<bool> = grid.dir.iter().map(|d| d.z > 0.01).collect();
        let bed = Bed { ocean: &ocean, sea: &none, closed: &north, held: &none };
        let one = &fill(&grid, &[lake(0.0, 0.0, 600.0)], 6.371e6, &bed, 1)[0];
        assert!(one.cells.len() > 30 && one.cells.iter().all(|&c| north[c as usize] == north[one.cells[0] as usize]));
        let one = &fill(&grid, &[lake(0.0, 0.0, 600.0)], 6.371e6, &Bed { sea: &north, closed: &none, ..bed }, 1)[0];
        assert!(one.cells.len() > 30 && one.cells.iter().all(|&c| grid.neighbors(c as usize).iter().all(|&j| !north[j as usize])));
    }
}
