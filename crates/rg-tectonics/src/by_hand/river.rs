//! Drawn rivers on a grid: chains of cells, each a neighbour of the last, from the source to the
//! sea.

use super::Line;
use crate::grid::Grid;
use crate::util::fbm;
use glam::DVec3;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};

/// How far a course may leave the drawn line where the sea is in its way, and how closely it keeps
/// to it elsewhere (or two cells, if that is more), m.
const STRAY_CELLS: f64 = 4.0;
const LOOSE_M: f64 = 15_000.0;

/// The land the rivers are laid on, per node.
pub struct Ground<'a> {
    pub ocean: &'a [bool],
    /// Where rivers end inland: seas and closed plateaus.
    pub inland: &'a [bool],
    /// Not to be changed (imported heightmaps): a river that would cross it is left out.
    pub held: &'a [bool],
    pub height_m: &'a [f64],
}

/// One course per line, empty where there can't be one. Its last cell is where the river ends: the
/// ocean, an inland end, or a cell of an earlier river. A line that stops on open land is carried on
/// along the lowest way from there.
pub fn lay(grid: &Grid, lines: &[Vec<DVec3>], radius_m: f64, g: &Ground, salt: u32) -> Vec<Vec<u32>> {
    let mut taken = vec![false; grid.n];
    lines
        .iter()
        .map(|line| {
            let cells = along(grid, line, radius_m, g.ocean, salt).and_then(|c| finish(grid, c, g, &taken)).unwrap_or_default();
            let cells = if cells.iter().any(|&c| g.held[c as usize]) { Vec::new() } else { cells };
            cells.iter().for_each(|&c| taken[c as usize] |= !g.ocean[c as usize]);
            cells
        })
        .collect()
}

/// The end of a course: where it first joins another river, or comes into the sea it ends in, or
/// else the way water would find from its last cell.
fn finish(grid: &Grid, mut cells: Vec<u32>, g: &Ground, taken: &[bool]) -> Option<Vec<u32>> {
    let ends = |c: u32| g.ocean[c as usize] || g.inland[c as usize];
    if let Some(k) = cells.iter().position(|&c| taken[c as usize]) {
        cells.truncate(k + 1);
        return (cells.len() > 1).then_some(cells);
    }
    while cells.len() > 1 && ends(cells[cells.len() - 1]) && ends(cells[cells.len() - 2]) {
        cells.pop();
    }
    let last = *cells.last()?;
    if !ends(last) {
        // Fill up from here until the water runs over into something.
        let mm = |i: u32| (g.height_m[i as usize].max(0.0) * 1.0e3) as u64; // a heap needs whole numbers
        let mut from: BTreeMap<u32, u32> = cells.iter().map(|&c| (c, c)).collect();
        let mut heap = BinaryHeap::from([Reverse((mm(last), last))]);
        let mut out = None;
        while let Some(Reverse((level, c))) = heap.pop() {
            if ends(c) || taken[c as usize] {
                out = Some(c);
                break;
            }
            for &j in grid.neighbors(c as usize) {
                if let std::collections::btree_map::Entry::Vacant(e) = from.entry(j) {
                    e.insert(c);
                    heap.push(Reverse((level.max(mm(j)), j)));
                }
            }
        }
        let mut way = vec![out?];
        while from[&way[way.len() - 1]] != last {
            way.push(from[&way[way.len() - 1]]);
        }
        cells.extend(way.iter().rev());
    }
    (cells.len() > 1).then_some(cells)
}

/// The cheapest way from the source to the mouth along the line: neighbouring cells, over land.
fn along(grid: &Grid, path: &[DVec3], radius_m: f64, sea: &[bool], salt: u32) -> Option<Vec<u32>> {
    let cell_m = grid.spacing_rad() * radius_m;
    let mut line = Line::new(path, radius_m, 0.1 * cell_m);
    let at_sea = |d: DVec3| sea[grid.nearest_node(d)];
    // Drawn from the mouth to the source.
    if at_sea(line.points()[0]) && !at_sea(line.points()[line.points().len() - 1]) {
        let back: Vec<DVec3> = path.iter().rev().copied().collect();
        line = Line::new(&back, radius_m, 0.1 * cell_m);
    }
    let long = line.length_m();
    let steps = (long / (0.25 * cell_m)).ceil().max(1.0) as usize;
    let touches: Vec<usize> = (0..=steps).map(|k| grid.nearest_node(line.at(long * k as f64 / steps as f64))).collect();
    // The last stretch of land is the one that counts, and the first cell of the sea after it.
    let last_land = touches.iter().rposition(|&c| !sea[c])?;
    let mouth = *touches.get(last_land + 1).unwrap_or(&touches[last_land]) as u32;

    // From the mouth upstream to whatever can be reached. Cells off the line cost more, and some
    // ground more than other, so that a river doesn't run along the grid.
    let loose_m = LOOSE_M.max(2.0 * cell_m);
    let wave_m = 90_000f64.max(5.0 * cell_m);
    let far_m = STRAY_CELLS * cell_m.max(LOOSE_M);
    let mut best: BTreeMap<u32, (u64, u32)> = BTreeMap::from([(mouth, (0, mouth))]); // cost, next cell down
    let mut heap = BinaryHeap::from([Reverse((0u64, mouth))]);
    while let Some(Reverse((cost, c))) = heap.pop() {
        if cost > best[&c].0 {
            continue;
        }
        for &j in grid.neighbors(c as usize) {
            let d = grid.dir[j as usize];
            if sea[j as usize] {
                continue;
            }
            let Some(spot) = line.spot(d, far_m) else { continue };
            let off = spot.distance_m / loose_m;
            let step = (d - grid.dir[c as usize]).length() * radius_m / cell_m;
            let rough = (0.5 + 2.0 * fbm(d, salt, radius_m / wave_m, 3, 0.6)).clamp(0.0, 1.0);
            // Whole numbers, so that ties are ties on every computer.
            let now = cost + (1000.0 * step * (0.15 + 3.0 * rough * rough + 0.7 * off * off)) as u64;
            if best.get(&j).is_none_or(|b| now < b.0) {
                best.insert(j, (now, c));
                heap.push(Reverse((now, j)));
            }
        }
    }
    // The reached cell nearest to the source.
    let start = line.at(0.0);
    let far = |c: u32| (grid.dir[c as usize] - start).length();
    let mut at = *best.keys().min_by(|a, b| far(**a).total_cmp(&far(**b)).then(a.cmp(b)))?;
    let mut cells = vec![at];
    while best[&at].1 != at {
        at = best[&at].1;
        cells.push(at);
    }
    Some(cells)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mask::dir_of;
    use rg_geo::DetMath;

    #[test]
    fn courses_are_chains_that_end_somewhere() {
        let grid = Grid::new(128);
        // Land between 0 and 40° E, higher in the east, with a sea in it.
        let lon = |i: usize| grid.dir[i].y.atan2_det(grid.dir[i].x).to_degrees();
        let ocean: Vec<bool> = (0..grid.n).map(|i| !(0.0..40.0).contains(&lon(i))).collect();
        let inland: Vec<bool> = (0..grid.n).map(|i| grid.dir[i].dot(dir_of(-40.0, 20.0)) > 0.998).collect();
        let height_m: Vec<f64> = (0..grid.n).map(|i| if ocean[i] { -100.0 } else { 20.0 * lon(i) }).collect();
        let lines: Vec<Vec<DVec3>> = [
            &[(20.0, 30.0), (10.0, 20.0), (15.0, 8.0), (12.0, -4.0)][..],
            &[(-32.0, -4.0), (-25.0, 8.0), (-20.0, 20.0), (-20.0, 30.0)], // from the sea upstream
            &[(-5.0, 25.0), (13.0, 14.0)],                                // over the first one, or to it
            &[(40.0, 30.0), (40.0, 25.0)],                                // stops on open land
            &[(-50.0, 30.0), (-40.0, 20.0)],                              // into the inland sea
        ]
        .iter()
        .map(|l| l.iter().map(|&(a, o)| dir_of(a, o)).collect())
        .collect();
        let held = vec![false; grid.n];
        let ground = Ground { ocean: &ocean, inland: &inland, held: &held, height_m: &height_m };
        let all = lay(&grid, &lines, 6.371e6, &ground, 1);
        for c in &all {
            assert!(c.len() > 2 && c.windows(2).all(|p| grid.neighbors(p[0] as usize).contains(&p[1])));
            assert!(c[..c.len() - 1].iter().all(|&a| !ocean[a as usize]));
            assert!((1..c.len()).all(|k| !c[..k].contains(&c[k])), "a circle");
        }
        let end = |k: usize| all[k][all[k].len() - 1] as usize;
        assert!(ocean[end(0)] && ocean[end(1)] && ocean[end(3)] && inland[end(4)]);
        assert!(all[0].contains(&(end(2) as u32)), "the third joins the first");
        assert!((grid.dir[all[1][0] as usize] - dir_of(-20.0, 30.0)).length() < 1.5 * grid.spacing_rad());
        // Not across an imported map.
        let held: Vec<bool> = (0..grid.n).map(|i| grid.dir[i].dot(dir_of(10.0, 20.0)) > 0.99).collect();
        assert!(lay(&grid, &lines, 6.371e6, &Ground { held: &held, ..ground }, 1)[0].is_empty());
    }
}
