//! Boats on the rivers: from each town on a large river down to the next one.

use crate::land::cell_of;
use crate::lines::{length_km, rounded};
use crate::{Routes, RoutesInput, SeaRoute, TownAt};
use glam::DVec3;
use rg_tectonics::grid::Grid;
use std::collections::BTreeMap;

/// Smallest river for goods boats, m³/s: twice the Thames at London. As for river ports in `rg-settle`.
pub const BOATS_M3S: f32 = 100.0;
/// Goods boats, km per day. No source for freight; half of what rowed military boats made
/// (design document, §2).
const DOWN_KM: f64 = 60.0;
const UP_KM: f64 = 25.0;
/// Steeper than this (metres per km, over `REACH_KM`) are rapids that no boat goes up. The Rhine
/// falls 0.5 m per km where it was hardest to sail. Our choice.
const RAPIDS: f64 = 1.0;
const REACH_KM: f64 = 40.0;
/// A town this near to the river is on it, km.
const BESIDE_KM: f64 = 12.0;
/// Nobody goes further by boat without passing a town.
const LONGEST_KM: f64 = 1500.0;

/// Where the river goes next: the end of the stretch that begins here.
struct Rivers<'a> {
    input: &'a RoutesInput<'a>,
    /// By start: end and discharge. A river has one way down from every point.
    down: BTreeMap<[u32; 3], (DVec3, f32)>,
}

/// Single precision, as rivers are saved: the end of one stretch is exactly the start of the next.
fn key(d: DVec3) -> [u32; 3] {
    d.as_vec3().to_array().map(f32::to_bits)
}

pub fn add_routes(input: &RoutesInput, grid: &Grid, towns: &[TownAt], routes: &mut Routes) {
    let radius_km = input.radius_m / 1000.0;
    let large = || input.rivers.iter().filter(|r| r.discharge_m3s >= BOATS_M3S);
    let rivers = Rivers { input, down: large().map(|r| (key(r.from), (r.to, r.discharge_m3s))).collect() };
    let mut near: BTreeMap<u32, Vec<(DVec3, f32)>> = BTreeMap::new();
    for r in large() {
        near.entry(grid.nearest_node(r.from) as u32).or_default().push((r.from, r.discharge_m3s));
    }
    // The point of the river each town stands at: of the largest one beside it.
    let mut at: BTreeMap<[u32; 3], u32> = BTreeMap::new();
    let mut starts: Vec<(u32, DVec3)> = Vec::new();
    for t in towns {
        let Some(knot) = routes.knots.iter().position(|k| k.town == Some(t.id)) else { continue };
        let a = grid.nearest_node(t.dir);
        let cells = grid.neighbors(a).iter().copied().chain([a as u32]);
        let beside = cells.filter_map(|c| near.get(&c)).flatten().filter(|p| p.0.distance(t.dir) * radius_km <= BESIDE_KM);
        // Of equally large points the nearest; the order of the list decides nothing.
        let best = beside.max_by(|p, q| p.1.total_cmp(&q.1).then(q.0.distance(t.dir).total_cmp(&p.0.distance(t.dir))).then(key(p.0).cmp(&key(q.0))));
        let Some(&(point, _)) = best else { continue };
        // Two towns at one point: the larger one's quay serves both.
        if let std::collections::btree_map::Entry::Vacant(e) = at.entry(key(point)) {
            e.insert(knot as u32);
            starts.push((knot as u32, point));
        }
    }
    for (knot, point) in starts {
        let Some((path, end)) = rivers.next_town(point, &at, radius_km) else { continue };
        let ends = [knot, end];
        let same = |s: &SeaRoute| s.ends == ends || s.ends == [end, knot];
        if routes.sea.iter().any(|s| s.river && same(s)) {
            continue;
        }
        let mut line = rounded(&path, radius_km, |_| true);
        let last = line.len() - 1;
        (line[0], line[last]) = (routes.knots[knot as usize].at, routes.knots[end as usize].at);
        let km = length_km(&line, radius_km);
        let months = rivers.months(&path);
        if months != 0 {
            routes.sea.push(SeaRoute { ends, line, km, out_days: km / DOWN_KM, home_days: km / UP_KM, months, ferry: false, river: true });
        }
    }
}

impl Rivers<'_> {
    /// Down the river to the next town: the way, and the town's knot. `None`: rapids, the sea or
    /// the river's end come first.
    fn next_town(&self, start: DVec3, towns: &BTreeMap<[u32; 3], u32>, radius_km: f64) -> Option<(Vec<DVec3>, u32)> {
        // Rivers run through the samples of the height field, so the nearest one is the river's own.
        let height = |d: DVec3| (self.input.height_m.nearest(d) as f64).max(0.0);
        let mut path = vec![start];
        let mut km = vec![0.0];
        loop {
            let here = path[path.len() - 1];
            let (next, _) = *self.down.get(&key(here))?;
            let along = km[km.len() - 1] + here.distance(next) * radius_km;
            if along > LONGEST_KM || key(next) == key(here) {
                return None;
            }
            path.push(next);
            km.push(along);
            // The fall over the last reach.
            let from = km.iter().rposition(|&k| along - k >= REACH_KM).unwrap_or(0);
            let drop = height(path[from]) - height(next);
            if drop > RAPIDS * (along - km[from]).max(REACH_KM) {
                return None;
            }
            if let Some(&town) = towns.get(&key(next)) {
                return Some((path, town));
            }
        }
    }

    /// The months in which the river isn't frozen along the way: 0 °C or more on average.
    fn months(&self, path: &[DVec3]) -> u16 {
        let c = self.input.climate;
        let open = |m: usize| {
            path.iter().all(|&d| {
                let (x, y) = cell_of(c.width, c.height, d);
                c.temp_c[c.index(x, y)][m] >= 0.0
            })
        };
        (0..12).filter(|&m| open(m)).map(|m| 1 << m).sum()
    }
}
