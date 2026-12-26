//! Drawn rivers on a grid: chains of cells, each a neighbour of the last, from the source to the
//! sea.

use super::Line;
use super::lake::LakeCells;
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
/// ocean, an inland end, a lake, or a cell of an earlier river. A line that stops on open land is
/// carried on along the lowest way from there.
///
/// A lake has one way out: the first river that leaves it. Later ones end in it. If rivers only run
/// into it, the first of them goes on out of it along the lowest way.
pub fn lay(grid: &Grid, lines: &[Vec<DVec3>], lakes: &[LakeCells], radius_m: f64, g: &Ground, salt: u32) -> Vec<Vec<u32>> {
    let mut lake_at = BTreeMap::new();
    for (k, l) in lakes.iter().enumerate() {
        lake_at.extend(l.cells.iter().map(|&c| (c, k)));
    }
    let mut w = Waters { grid, g, lake_at, next: BTreeMap::new(), exits: vec![None; lakes.len()] };
    let lay_one = |line: &Vec<DVec3>| along(grid, line, radius_m, g.ocean, salt).and_then(|c| w.course(c)).unwrap_or_default();
    let mut all: Vec<Vec<u32>> = lines.iter().map(lay_one).collect();
    for cells in &mut all {
        let ends_in_lake = cells.last().is_some_and(|c| w.lake_at.contains_key(c) && !w.taken(*c));
        if let Some(on) = ends_in_lake.then(|| w.way_out(cells)).flatten() {
            cells.extend(on);
            w.register(cells);
        }
    }
    all
}

/// The courses so far.
struct Waters<'a> {
    grid: &'a Grid,
    g: &'a Ground<'a>,
    lake_at: BTreeMap<u32, usize>,
    /// The next cell down a river, for all its cells but the last.
    next: BTreeMap<u32, u32>,
    /// Per lake: the cell its water leaves from, if a river does that.
    exits: Vec<Option<u32>>,
}

impl Waters<'_> {
    fn ends(&self, c: u32) -> bool {
        self.g.ocean[c as usize] || self.g.inland[c as usize]
    }

    /// In a river, or in a lake that has its way out.
    fn taken(&self, c: u32) -> bool {
        self.next.contains_key(&c) || self.lake_at.get(&c).is_some_and(|&l| self.exits[l].is_some())
    }

    /// If the diagonal step from `a` to `b` jumps over a river: the river's cell to end in instead.
    fn jumped(&self, a: u32, b: u32) -> Option<u32> {
        let beside_b = self.grid.neighbors(b as usize);
        let both: Vec<u32> = self.grid.neighbors(a as usize).iter().copied().filter(|c| beside_b.contains(c)).collect();
        let [p, q] = both[..] else { return None };
        [(p, q), (q, p)].into_iter().find(|(p, q)| self.next.get(p) == Some(q)).map(|(_, q)| q)
    }

    /// Whether the water of `c` comes to one of the cells `own`, or to a lake that has one of them.
    fn leads_back(&self, mut c: u32, own: &[u32]) -> bool {
        let lakes: Vec<usize> = own.iter().filter_map(|c| self.lake_at.get(c).copied()).collect();
        loop {
            let lake = self.lake_at.get(&c).copied();
            if own.contains(&c) || lake.is_some_and(|l| lakes.contains(&l)) {
                return true;
            }
            let exit = lake.and_then(|l| self.exits[l]).filter(|&e| e != c);
            match exit.or_else(|| self.next.get(&c).copied()) {
                Some(n) => c = n,
                None => return false,
            }
        }
    }

    fn register(&mut self, course: &[u32]) {
        for step in course.windows(2) {
            self.next.insert(step[0], step[1]);
            let lake = |c: &u32| self.lake_at.get(c).copied();
            if let Some(l) = lake(&step[0]).filter(|&l| lake(&step[1]) != Some(l)) {
                self.exits[l] = Some(step[0]); // the last time counts
            }
        }
    }

    /// What becomes of the way along a line: it ends where it first joins another river, or comes
    /// into the sea or lake it ends in.
    fn course(&mut self, mut cells: Vec<u32>) -> Option<Vec<u32>> {
        let mut joined = false;
        for k in 0..cells.len() {
            if k > 0
                && let Some(c) = self.jumped(cells[k - 1], cells[k])
            {
                cells[k] = c;
            }
            if self.taken(cells[k]) {
                cells.truncate(k + 1);
                joined = true;
                break;
            }
        }
        if !joined {
            while cells.len() > 1 && self.ends(cells[cells.len() - 1]) && self.ends(cells[cells.len() - 2]) {
                cells.pop();
            }
            let last = *cells.last()?;
            if let Some(l) = self.lake_at.get(&last) {
                let before = cells.iter().rposition(|c| self.lake_at.get(c) != Some(l))?;
                cells.truncate(before + 2);
            } else if !self.ends(last) {
                cells.extend(self.way_out(&cells)?);
            }
        }
        let held = cells.iter().any(|&c| self.g.held[c as usize]);
        // Out of a lake and back into it by another river would be a circle.
        let around = cells.last().is_some_and(|&c| {
            let leaves: Vec<u32> = cells.windows(2).filter(|s| self.lake_at.get(&s[0]).is_some_and(|l| self.lake_at.get(&s[1]) != Some(l))).map(|s| s[0]).collect();
            self.leads_back(c, &leaves)
        });
        if cells.len() < 2 || held || around {
            return None;
        }
        self.register(&cells);
        Some(cells)
    }

    /// How a course goes on from its last cell: fills up from there until the water runs over into
    /// something that doesn't bring it back.
    fn way_out(&self, cells: &[u32]) -> Option<Vec<u32>> {
        let last = *cells.last()?;
        let lake = self.lake_at.get(&last);
        // mm: a heap needs whole numbers. The lake itself is no hill.
        let mm = |i: u32| if lake.is_some() && self.lake_at.get(&i) == lake { 0 } else { (self.g.height_m[i as usize].max(0.0) * 1.0e3) as u64 };
        let mut from: BTreeMap<u32, u32> = cells.iter().map(|&c| (c, c)).collect();
        let mut heap = BinaryHeap::from([Reverse((mm(last), last))]);
        while let Some(Reverse((level, c))) = heap.pop() {
            let taken = self.taken(c);
            if self.g.held[c as usize] || taken && self.leads_back(c, cells) {
                continue;
            }
            if self.ends(c) || taken {
                let mut way = vec![c];
                while from[&way[way.len() - 1]] != last {
                    way.push(from[&way[way.len() - 1]]);
                }
                way.reverse();
                return Some(way);
            }
            for &j in self.grid.neighbors(c as usize) {
                let free = !from.contains_key(&j) && self.jumped(c, j).is_none();
                if free {
                    from.insert(j, c);
                    heap.push(Reverse((level.max(mm(j)), j)));
                }
            }
        }
        None
    }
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
        let all = lay(&grid, &lines, &[], 6.371e6, &ground, 1);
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
        assert!(lay(&grid, &lines, &[], 6.371e6, &Ground { held: &held, ..ground }, 1)[0].is_empty());
    }
    /// Two rivers through one lake, one that stops in it, and one out of it and round into it again.
    #[test]
    fn a_lake_has_one_way_out() {
        let grid = Grid::new(128);
        let lon = |i: usize| grid.dir[i].y.atan2_det(grid.dir[i].x).to_degrees();
        let ocean: Vec<bool> = (0..grid.n).map(|i| !(0.0..40.0).contains(&lon(i))).collect();
        let height_m: Vec<f64> = (0..grid.n).map(|i| if ocean[i] { -100.0 } else { 20.0 * lon(i) }).collect();
        let none = vec![false; grid.n];
        let ground = Ground { ocean: &ocean, inland: &none, held: &none, height_m: &height_m };
        let cells: Vec<u32> = (0..grid.n as u32).filter(|&i| grid.dir[i as usize].dot(dir_of(0.0, 20.0)) > 0.997).collect();
        let lake = LakeCells { depth_m: vec![100.0; cells.len()], cells };
        let line = |l: &[(f64, f64)]| -> Vec<DVec3> { l.iter().map(|&(a, o)| dir_of(a, o)).collect() };
        let through = line(&[(3.0, 32.0), (0.0, 20.0), (3.0, -3.0)]);
        let also_through = line(&[(-15.0, 30.0), (0.0, 20.0), (-15.0, -3.0)]);
        let stops = line(&[(15.0, 32.0), (0.0, 20.0)]);
        let into = |c: &[u32]| lake.cells.contains(c.last().unwrap());
        let lakes = [lake.clone()];
        let all = lay(&grid, &[through.clone(), also_through.clone(), stops.clone()], &lakes, 6.371e6, &ground, 1);
        assert!(ocean[*all[0].last().unwrap() as usize] && into(&all[1]) && into(&all[2]));
        // Without the first, the second leaves. With only the third, that one goes on.
        let all = lay(&grid, &[stops.clone(), also_through], &lakes, 6.371e6, &ground, 1);
        assert!(into(&all[0]) && ocean[*all[1].last().unwrap() as usize]);
        let all = lay(&grid, &[stops], &lakes, 6.371e6, &ground, 1);
        assert!(ocean[*all[0].last().unwrap() as usize]);
        let around = line(&[(0.0, 20.0), (12.0, 20.0), (12.0, 32.0), (0.0, 32.0), (0.0, 20.0)]);
        assert!(lay(&grid, &[around], &lakes, 6.371e6, &ground, 1)[0].is_empty());
    }

    /// No two rivers cross, not even between cells.
    #[test]
    fn rivers_join_where_they_meet() {
        let grid = Grid::new(192);
        let ocean: Vec<bool> = (0..grid.n).map(|i| grid.dir[i].x < 0.7).collect();
        let height_m: Vec<f64> = (0..grid.n).map(|i| 3000.0 * (grid.dir[i].x - 0.7)).collect();
        let none = vec![false; grid.n];
        let ground = Ground { ocean: &ocean, inland: &none, held: &none, height_m: &height_m };
        for k in 0..40 {
            let tilt = 4.0 + k as f64;
            let lines = [vec![dir_of(tilt, 20.0), dir_of(-tilt, -60.0)], vec![dir_of(-tilt, 22.0), dir_of(tilt, -60.0)]];
            let all = lay(&grid, &lines, &[], 6.371e6, &ground, k);
            assert!(all[0].contains(all[1].last().unwrap()), "crossed at {k}");
        }
    }
}
