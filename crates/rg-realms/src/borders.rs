//! Borders as lines. The realm grid is cut into triangles with a cell at each corner. Where
//! the corners have different owners a border passes from triangle to triangle, so its points
//! are triangle centres. At most three owners meet in a triangle: every junction joins exactly
//! three lines, and lines never cross. The territories on both sides use the *same* line.

use crate::ground::Ground;
use crate::NOBODY;
use glam::DVec3;
use rg_geo::{CubeFace, CubeField};
use rg_tectonics::grid::Grid;
use std::collections::BTreeMap;

/// Territories reach this many cells into the water, so the real coastline can cut them.
const COASTAL_CELLS: usize = 2;
/// Around a territory of up to so many cells the lines stay close to the grid. Smoothed, or
/// pulled to a river from both sides, it would lose most of its land.
const SMALL_CELLS: u32 = 8;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
pub enum BorderKind {
    /// Between two owners, on land.
    Land,
    /// Where an owner's land ends and nobody's begins.
    Frontier,
    /// In the water: between two coastal strips, or the outer edge of one.
    Water,
}

/// One stretch of border between two owners.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Border {
    /// Unit vectors, about one per half cell. A closed line repeats its first point.
    pub line: Vec<DVec3>,
    /// Owner on the left when walking along `line`, seen from above ([`NOBODY`] = nobody).
    pub left: u16,
    pub right: u16,
    pub kind: BorderKind,
    /// Share of the line that runs along a sizeable river or mountain crest, 0..1.
    pub natural: f64,
}

#[derive(Clone, Debug, Default, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Borders {
    pub lines: Vec<Border>,
}

impl Borders {
    /// The outlines of one owner's territory, as closed rings with the territory on the left
    /// (so holes run the other way round). The first point is not repeated. They run through
    /// coastal water: cut them with the coastline.
    pub fn rings(&self, owner: u16) -> Vec<Vec<DVec3>> {
        let bits = |p: DVec3| p.to_array().map(f64::to_bits);
        // Each piece with the owner on its left, by its starting point. An owner touches a
        // junction once, so there is only one way on from each point.
        let mut from: BTreeMap<[u64; 3], Vec<DVec3>> = BTreeMap::new();
        for b in &self.lines {
            if b.left == owner {
                from.insert(bits(b.line[0]), b.line.clone());
            } else if b.right == owner {
                from.insert(bits(b.line[b.line.len() - 1]), b.line.iter().rev().copied().collect());
            }
        }
        let mut rings = Vec::new();
        while let Some((_, mut ring)) = from.pop_first() {
            while let Some(more) = from.remove(&bits(ring[ring.len() - 1])) {
                ring.extend(&more[1..]);
            }
            ring.pop();
            rings.push(ring);
        }
        rings
    }
}

/// The owner of every land cell, carried out over the nearest cells of water.
pub fn with_coastal_water(grid: &Grid, land: &[bool], owner: &[u16]) -> Vec<u16> {
    let mut out: Vec<u16> = (0..grid.n).map(|a| if land[a] { owner[a] } else { NOBODY }).collect();
    let mut done = land.to_vec();
    for _ in 0..COASTAL_CELLS {
        let (before, was_done) = (out.clone(), done.clone());
        for a in 0..grid.n {
            if done[a] {
                continue;
            }
            // From the closest neighbour, so that the strip runs straight out from the coast.
            let near = grid.neighbors(a).iter().map(|&b| b as usize).filter(|&b| was_done[b] && before[b] != NOBODY);
            if let Some(b) = near.min_by(|&p, &q| grid.dir[p].distance(grid.dir[a]).total_cmp(&grid.dir[q].distance(grid.dir[a])).then(p.cmp(&q))) {
                (out[a], done[a]) = (before[b], true);
            }
        }
    }
    out
}

/// A border's step from one triangle to the next, through the grid edge between two cells.
#[derive(Clone, Copy)]
struct Crossing {
    cells: [usize; 2],
    /// Indices into the list of triangles that borders pass through.
    triangles: [usize; 2],
}

/// Borders, and where each triangle's point ended up.
pub struct Traced {
    pub borders: Borders,
    points: BTreeMap<u32, DVec3>,
}

/// Find all borders of `owner` (one value per grid node, water included). `outer`: borders that
/// are there already; where these run through the same triangles they use the same points.
pub fn trace(grid: &Grid, land: &[bool], owner: &[u16], ground: &Ground, outer: Option<&Traced>) -> Traced {
    let (centres, numbers, crossings) = crossings(grid, owner);
    // The crossings at each triangle: two where a border passes, three at a junction.
    let mut at: Vec<Vec<usize>> = vec![Vec::new(); centres.len()];
    for (k, c) in crossings.iter().enumerate() {
        at[c.triangles[0]].push(k);
        at[c.triangles[1]].push(k);
    }
    let pinned: Vec<Option<DVec3>> = numbers.iter().map(|n| outer?.points.get(n).copied()).collect();
    let mut cells = vec![0u32; NOBODY as usize + 1];
    (0..grid.n).filter(|&a| land[a]).for_each(|a| cells[owner[a] as usize] += 1);
    // The same where a territory is only one or two cells wide.
    let near = |a: usize| grid.neighbors(a).iter().map(|&b| b as usize);
    let inner = |a: usize| near(a).all(|b| !land[b] || owner[b] == owner[a]);
    let narrow = |a: usize| land[a] && owner[a] != NOBODY && !inner(a) && !near(a).any(|b| land[b] && owner[b] == owner[a] && inner(b));
    let small = |t: usize| at[t].iter().flat_map(|&k| crossings[k].cells).any(|a| cells[owner[a] as usize] <= SMALL_CELLS || narrow(a));
    let points = smooth(grid, &centres, &crossings, &at, ground, &pinned, &small);

    let kind = |c: &Crossing| {
        let [a, b] = c.cells;
        match (land[a] && land[b], owner[a] == NOBODY || owner[b] == NOBODY) {
            (false, _) => BorderKind::Water,
            (true, true) => BorderKind::Frontier,
            (true, false) => BorderKind::Land,
        }
    };
    // Lines begin where three meet or the kind changes; what is left after those are loops.
    let begins = |t: usize| at[t].len() != 2 || kind(&crossings[at[t][0]]) != kind(&crossings[at[t][1]]);
    let mut used = vec![false; crossings.len()];
    let mut lines = Vec::new();
    let mut follow = |start: usize, first: usize, used: &mut [bool]| {
        let (mut t, mut k) = (start, first);
        let mut line = vec![points[t]];
        let mut natural = 0;
        loop {
            used[k] = true;
            let [p, q] = crossings[k].triangles;
            t = if p == t { q } else { p };
            line.push(points[t]);
            let [a, b] = crossings[k].cells;
            natural += usize::from(ground.step(a, b).is_natural_border());
            if t == start || begins(t) {
                break;
            }
            k = if at[t][0] == k { at[t][1] } else { at[t][0] };
        }
        // Which side is which, from the unsmoothed first step.
        let c = &crossings[first];
        let [a, b] = c.cells;
        let to = if c.triangles[0] == start { c.triangles[1] } else { c.triangles[0] };
        let left = centres[start].cross(centres[to] - centres[start]);
        let a_left = (grid.dir[a] - grid.dir[b]).dot(left) > 0.0;
        let (left, right) = if a_left { (owner[a], owner[b]) } else { (owner[b], owner[a]) };
        let natural = natural as f64 / (line.len() - 1) as f64;
        unfold(&mut line);
        lines.push(Border { line, left, right, kind: kind(c), natural });
    };
    for t in (0..at.len()).filter(|&t| begins(t)) {
        for &k in &at[t] {
            if !used[k] {
                follow(t, k, &mut used);
            }
        }
    }
    for k in 0..crossings.len() {
        if !used[k] {
            follow(crossings[k].triangles[0], k, &mut used);
        }
    }
    Traced { borders: Borders { lines }, points: numbers.into_iter().zip(points).collect() }
}

/// Drop points where the line turns back on itself (by more than a right angle), and short spurs:
/// out along a river and back. Two neighbours pulled to the same river from either side can end
/// up in the wrong order. The ends stay: other lines begin there.
fn unfold(line: &mut Vec<DVec3>) {
    let mut i = 1;
    while line.len() > 4 && i + 1 < line.len() {
        let (before, after) = (line[i] - line[i - 1], line[i + 1] - line[i]);
        // Points i.. to skip over, when what follows is much closer than the way along the line.
        let spur = (2..=4).find(|&n| {
            let way = line.get(i - 1..=i + n).map(|w| w.windows(2).map(|s| s[0].distance(s[1])).sum::<f64>());
            way.is_some_and(|way| line[i - 1].distance(line[i + n]) < 0.4 * way)
        });
        let drop = if before.dot(after) < 0.0 { 1 } else { spur.unwrap_or(0) };
        if drop > 0 && line.len() - drop >= 4 {
            line.drain(i..i + drop);
            i = i.saturating_sub(1).max(1); // the turn before it may be sharp now
        } else {
            i += 1;
        }
    }
}

/// The centres and numbers of all triangles that a border passes through, and the steps between them.
fn crossings(grid: &Grid, owner: &[u16]) -> (Vec<DVec3>, Vec<u32>, Vec<Crossing>) {
    let index = CubeField::<u8> { res: grid.res, data: Vec::new() };
    let (mut centres, mut numbers, mut number) = (Vec::new(), Vec::new(), 0u32);
    // (cell, cell, triangle), for every triangle side with a different owner at each end.
    let mut sides: Vec<(usize, usize, usize)> = Vec::new();
    for face in CubeFace::ALL {
        for j in 0..grid.res {
            for i in 0..grid.res {
                let node = |i: u32, j: u32| grid.sample_node[index.index(face, i, j)] as usize;
                let (p, q, r, s) = (node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1));
                for [a, b, c] in [[p, q, r], [p, r, s]] {
                    number += 1;
                    if owner[a] == owner[b] && owner[b] == owner[c] {
                        continue;
                    }
                    for (x, y) in [(a, b), (b, c), (c, a)] {
                        if owner[x] != owner[y] {
                            sides.push((x.min(y), x.max(y), centres.len()));
                        }
                    }
                    numbers.push(number);
                    centres.push((grid.dir[a] + grid.dir[b] + grid.dir[c]).normalize());
                }
            }
        }
    }
    // Every side belongs to two triangles, which end up next to each other.
    sides.sort_unstable();
    let crossings = sides.chunks_exact(2).map(|s| Crossing { cells: [s[0].0, s[0].1], triangles: [s[0].2, s[1].2] }).collect();
    (centres, numbers, crossings)
}

/// Take the zigzag out of the lines and lay those that follow a river onto it, without moving
/// any point far enough to cross another line. Points in `pinned` stay there.
fn smooth(grid: &Grid, centres: &[DVec3], crossings: &[Crossing], at: &[Vec<usize>], ground: &Ground, pinned: &[Option<DVec3>], small: &dyn Fn(usize) -> bool) -> Vec<DVec3> {
    let farthest = 0.5 * grid.spacing_rad();
    let small: Vec<bool> = (0..centres.len()).map(small).collect();
    let river = |t: usize| {
        if small[t] {
            return None;
        }
        let along = at[t].iter().map(|&k| crossings[k].cells).find(|c| ground.step(c[0], c[1]).river_h >= 10.0)?;
        ground.river_near(along, centres[t]).filter(|p| p.distance(centres[t]) < 1.8 * farthest)
    };
    let rivers: Vec<Option<DVec3>> = (0..centres.len()).map(river).collect();
    let mut points: Vec<DVec3> = pinned.iter().zip(centres).map(|(p, c)| p.unwrap_or(*c)).collect();
    for _ in 0..12 {
        let before = points.clone();
        for (t, here) in at.iter().enumerate().filter(|t| pinned[t.0].is_none()) {
            let next = here.iter().map(|&k| {
                let [p, q] = crossings[k].triangles;
                before[if p == t { q } else { p }]
            });
            let mean = next.sum::<DVec3>() / here.len() as f64;
            points[t] = match rivers[t] {
                Some(bank) => (0.2 * mean + 0.8 * bank).normalize(),
                None => (centres[t] + (0.5 * (before[t] + mean) - centres[t]).clamp_length_max(if small[t] { 0.3 * farthest } else { farthest })).normalize(),
            };
        }
    }
    points
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_line_that_doubles_back_is_straightened() {
        let p = |x: f64, y: f64| DVec3::new(x, y, 1.0);
        // The third and fourth points are in the wrong order.
        let mut line = vec![p(0.0, 0.0), p(1.0, 0.0), p(3.0, 0.1), p(2.0, 0.0), p(4.0, 0.0), p(5.0, 0.0)];
        unfold(&mut line);
        assert!(line.windows(3).all(|w| (w[1] - w[0]).dot(w[2] - w[1]) > 0.0), "{line:?}");
        assert_eq!((line[0], line[line.len() - 1]), (p(0.0, 0.0), p(5.0, 0.0)));
        // Out and back in small turns.
        let mut spur = vec![p(0.0, 0.0), p(1.0, 0.0), p(1.2, 1.0), p(1.6, 1.0), p(1.8, 0.0), p(3.0, 0.0)];
        unfold(&mut spur);
        assert_eq!(spur, [p(0.0, 0.0), p(1.0, 0.0), p(1.8, 0.0), p(3.0, 0.0)]);
        // A right angle is a real corner.
        let mut corner = vec![p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(1.0, 2.0), p(2.0, 2.0)];
        unfold(&mut corner);
        assert_eq!(corner.len(), 5);
    }
}
