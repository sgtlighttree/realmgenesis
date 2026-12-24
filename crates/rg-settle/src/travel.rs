//! Travel over the society grid. Costs are whole seconds (integers), so searches order their
//! work the same on every machine; ties go to the lower node.

use rg_geo::DetMath;
use crate::habitat::Cell;
use crate::sites::TOWN_RIVER;
use rg_climate::Koppen;
use rg_tectonics::grid::Grid;
use std::cmp::Reverse;
use std::collections::BinaryHeap;

pub const FAR: u32 = u32::MAX;
pub const HOUR: f64 = 3600.0;

pub struct Travel<'a> {
    pub grid: &'a Grid,
    /// Seconds along each entry of `grid.adj`, the same in both directions.
    cost: Vec<u32>,
}

/// Sailing speed, km/h (about 4 knots). An estimate: ORBIS gives days per route, not a speed.
const SAIL_KMH: f64 = 8.0;
/// Loading and waiting for a ship, hours.
const EMBARK_H: f64 = 8.0;

impl<'a> Travel<'a> {
    pub fn new(grid: &'a Grid, cells: &[Cell], radius_m: f64) -> Self {
        // A cell is crossed on foot when at least a third of it is land.
        let on_foot = |c: &Cell| c.land + c.lake > 0.35;
        let mut cost = Vec::with_capacity(grid.adj.len());
        for a in 0..grid.n {
            for &b in grid.neighbors(a) {
                // Lower node first, so both directions round to the same number.
                let (p, q) = (a.min(b as usize), a.max(b as usize));
                let (ca, cb) = (&cells[p], &cells[q]);
                let km = (grid.dir[p] - grid.dir[q]).length() * radius_m / 1000.0;
                let hours = match (on_foot(ca), on_foot(cb)) {
                    (true, true) => walk_hours(ca, cb, km),
                    (false, false) => km / SAIL_KMH,
                    _ => km / SAIL_KMH + EMBARK_H,
                };
                cost.push((hours * HOUR).round() as u32);
            }
        }
        Travel { grid, cost }
    }

    fn edges(&self, a: usize) -> impl Iterator<Item = (u32, u32)> + '_ {
        let range = self.grid.adj_start[a] as usize..self.grid.adj_start[a + 1] as usize;
        range.map(|e| (self.grid.adj[e], self.cost[e]))
    }

    /// Lower `dist` to the travel time from `from`, going no further than `limit` seconds.
    /// Called once per new town, `dist` stays the time to the *nearest* town.
    pub fn add_source(&self, dist: &mut [u32], from: usize, limit: u32) {
        dist[from] = 0;
        let mut heap = BinaryHeap::from([Reverse((0u32, from as u32))]);
        while let Some(Reverse((d, a))) = heap.pop() {
            if d > dist[a as usize] {
                continue;
            }
            for (b, c) in self.edges(a as usize) {
                let nd = d + c;
                if nd <= limit && nd < dist[b as usize] {
                    dist[b as usize] = nd;
                    heap.push(Reverse((nd, b)));
                }
            }
        }
    }

    /// Which of `sources` each node reaches first (index into `sources`; `u32::MAX` beyond
    /// `limit` seconds).
    pub fn nearest(&self, sources: &[usize], limit: u32) -> Vec<u32> {
        let mut dist = vec![FAR; self.grid.n];
        let mut owner = vec![u32::MAX; self.grid.n];
        let mut heap = BinaryHeap::new();
        for (k, &s) in sources.iter().enumerate() {
            dist[s] = 0;
            owner[s] = k as u32;
            heap.push(Reverse((0u32, s as u32)));
        }
        while let Some(Reverse((d, a))) = heap.pop() {
            if d > dist[a as usize] {
                continue;
            }
            for (b, c) in self.edges(a as usize) {
                let nd = d + c;
                if nd <= limit && nd < dist[b as usize] {
                    dist[b as usize] = nd;
                    owner[b as usize] = owner[a as usize];
                    heap.push(Reverse((nd, b)));
                }
            }
        }
        owner
    }

    /// Spread `value` to neighbours `passes` times, more along easy ways than hard ones: what a
    /// market can draw from the country around it.
    pub fn spread(&self, value: &[f64], passes: usize) -> Vec<f64> {
        let mut v = value.to_vec();
        for _ in 0..passes {
            v = rg_tectonics::util::par_map(v.len(), |a| {
                let (mut sum, mut weight) = (0.0, 0.0);
                for (b, c) in self.edges(a) {
                    let w = 1.0 / (c as f64 + 1.0);
                    sum += w * v[b as usize];
                    weight += w;
                }
                0.5 * v[a] + 0.5 * sum / weight
            });
        }
        v
    }
}

/// Hours to walk between two neighbouring cells: Tobler's hiking function (Tobler 1993),
/// 6·exp(−3.5·|slope + 0.05|) km/h, averaged over both directions. The slope between cell
/// means hides the ups and downs on the way, so it is trebled (our estimate).
fn walk_hours(a: &Cell, b: &Cell, km: f64) -> f64 {
    let slope = 3.0 * (a.height_m - b.height_m).abs() / (km * 1000.0);
    let hours = |s: f64| km / (6.0 * (-3.5 * (s + 0.05).abs()).exp_det());
    let rough = |c: &Cell| match Koppen::from_u8(c.koppen) {
        Some(Koppen::EF) => 4.0,
        Some(Koppen::BWh | Koppen::BWk | Koppen::ET | Koppen::Af) => 1.6,
        _ => 1.0,
    };
    // Goods went by river for a fraction of the road price (ORBIS: 0.0034 down and 0.0068 up
    // against 0.035 denarii per kg·km), though no faster, so a river counts as a shorter way.
    let river = if a.discharge_m3s >= TOWN_RIVER && b.discharge_m3s >= TOWN_RIVER { 0.6 } else { 1.0 };
    0.5 * (hours(slope) + hours(-slope)) * 0.5 * (rough(a) + rough(b)) * river
}
