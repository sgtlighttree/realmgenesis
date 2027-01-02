//! Ships: how the wind speeds or slows each step over the water, and which ports are joined.

use rg_geo::DetMath;
use crate::land::{cell_of, mirror, tangents};
use crate::lines::{length_km, pulled, rounded};
use crate::roads::without_longest;
use crate::travel::{By, HARBOUR_DAYS, Travel};
use crate::{RoutesInput, Routes, SeaRoute, TownAt};
use glam::DVec3;
use rg_tectonics::grid::Grid;
use rg_tectonics::util::par_map;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};

const FAR: u32 = u32::MAX;
const NO_WAY: u32 = u32::MAX;
const DAY_S: f64 = 86_400.0;
/// Months with colder air than this: the sea is frozen, °C. As the climate map has it.
const ICE_C: f32 = -6.0;
/// Up a bay or a river mouth to the town: rowed, towed or with the tide.
const INSHORE_KNOTS: f64 = 3.0;
/// Hours under way in a day: along a coast ships anchor for the night (our estimate).
const COAST_HOURS: f64 = 14.0;
/// Longest trip between neighbouring small ports, and longest ferry. Our estimates.
const COASTAL_DAYS: f64 = 5.0;
const FERRY_KM: f64 = 100.0;
/// People that make a port one that ships cross the open sea for (seats of states do too).
const GREAT_PORT: u32 = 50_000;
/// Longest voyage without a port on the way, days. Our estimate.
const VOYAGE_DAYS: f64 = 40.0;
/// No direct route when changing ships on the way takes at most this many times as long.
const CHANGE: f64 = 1.25;

pub struct Sea<'a> {
    grid: &'a Grid,
    input: &'a RoutesInput<'a>,
    radius_km: f64,
    /// A place on the water in each cell, if any.
    at: Vec<Option<DVec3>>,
    /// Close to land.
    coast: Vec<bool>,
    /// Seconds along each entry of `grid.adj`, mean over the months and over both directions.
    cost: Vec<u32>,
}

/// Speed in knots with a wind of `wind` m/s at `off` radians from dead astern. Casson (1951):
/// single ships made 4 to 6 with a fair wind, fleets 1 to 1.5 against it; the rest are our estimates.
pub fn knots(wind: f64, off: f64) -> f64 {
    if wind < 2.0 {
        return 2.0;
    }
    let off = off.to_degrees();
    // 5 with the wind, 3.5 from the side, 1.75 against it, without steps in between.
    if off < 90.0 { 5.0 - 1.5 * (off / 90.0).powi_det(2) } else { 3.5 - 1.75 * ((off - 90.0) / 90.0).powf_det(0.7) }
}

impl<'a> Sea<'a> {
    pub fn new(input: &'a RoutesInput<'a>, grid: &'a Grid) -> Self {
        let mut sea = Sea { grid, input, radius_km: input.radius_m / 1000.0, at: Vec::new(), coast: Vec::new(), cost: Vec::new() };
        sea.at = par_map(grid.n, |a| sea.place_in(a));
        sea.coast = par_map(grid.n, |a| grid.neighbors(a).iter().any(|&b| rg_terrain::is_land(input.height_m, grid.dir[b as usize])));
        let cost = par_map(grid.n, |a| {
            // Every way once, from its lower cell.
            let step = |&b: &u32| {
                let (p, q) = (a, b as usize);
                if p > q {
                    return NO_WAY;
                }
                let Some((from, to)) = sea.at[p].zip(sea.at[q]) else { return NO_WAY };
                let coast = sea.coast[p] && sea.coast[q];
                if (sea.coast[p] || sea.coast[q]) && !sea.is_open(from, to) {
                    return NO_WAY;
                }
                // Four months tell the seasons apart, and keep this quick.
                let months = [0, 3, 6, 9].map(|m| Some(sea.days(from, to, m, coast)? + sea.days(to, from, m, coast)?));
                let open: Vec<f64> = months.into_iter().flatten().collect();
                if open.is_empty() { NO_WAY } else { (open.iter().sum::<f64>() / open.len() as f64 / 2.0 * DAY_S).round() as u32 }
            };
            grid.neighbors(a).iter().map(step).collect::<Vec<_>>()
        });
        sea.cost = cost.into_iter().flatten().collect();
        mirror(grid, &mut sea.cost);
        sea
    }

    fn is_sea(&self, d: DVec3) -> bool {
        !rg_terrain::is_land(self.input.height_m, d)
    }

    /// Open water in cell `a`, as near to its middle as there is any.
    fn place_in(&self, a: usize) -> Option<DVec3> {
        let d = self.grid.dir[a];
        if self.input.height_m.nearest(d) < -500.0 {
            return Some(d);
        }
        let (east, north) = tangents(d);
        let step = self.grid.spacing_rad() / 5.0;
        let mut best: Option<(i32, DVec3)> = None;
        for (x, y) in (-2..=2).flat_map(|x| (-2..=2).map(move |y| (x, y))) {
            let p = (d + east * (x as f64 * step) + north * (y as f64 * step)).normalize();
            let far = x * x + y * y;
            if best.is_none_or(|b| far < b.0) && self.is_sea(p) {
                best = Some((far, p));
            }
        }
        best.map(|b| b.1)
    }

    /// Water all the way.
    fn is_open(&self, p: DVec3, q: DVec3) -> bool {
        let n = (p.distance(q) * self.radius_km / 6.0).ceil() as usize;
        (1..n).all(|k| self.is_sea(p.lerp(q, k as f64 / n as f64).normalize()))
    }

    /// Days from `p` to `q`, a short way, in one month. `None` = ice.
    fn days(&self, p: DVec3, q: DVec3, month: usize, coast: bool) -> Option<f64> {
        let mid = (p + q).normalize();
        let c = self.input.climate;
        let (x, y) = cell_of(c.width, c.height, mid);
        let k = c.index(x, y);
        if c.temp_c[k][month] < ICE_C {
            return None;
        }
        let (east, north) = tangents(mid);
        let wind = east * c.wind_u[k][month] as f64 + north * c.wind_v[k][month] as f64;
        let speed = wind.length();
        let off = if speed > 0.0 { wind.angle_between(q - p) } else { 0.0 };
        let hours = p.distance(q) * self.radius_km / (1.852 * knots(speed, off));
        Some(hours / if coast { COAST_HOURS } else { 24.0 })
    }

    fn edges(&self, a: usize) -> impl Iterator<Item = (usize, u32)> + '_ {
        let range = self.grid.adj_start[a] as usize..self.grid.adj_start[a + 1] as usize;
        range.map(|e| (self.grid.adj[e] as usize, self.cost[e])).filter(|e| e.1 != NO_WAY)
    }

    /// The cell a harbour's ships start from.
    fn cell_of_port(&self, water: DVec3) -> Option<usize> {
        let a = self.grid.nearest_node(water);
        let near = self.grid.neighbors(a).iter().map(|&b| b as usize).chain([a]);
        let wet = near.filter(|&b| self.at[b].is_some() && self.edges(b).next().is_some());
        wet.min_by(|&b, &c| self.at[b].unwrap().distance(water).total_cmp(&self.at[c].unwrap().distance(water)).then(b.cmp(&c)))
    }

    /// Seconds from `start` to all cells within `limit`, and where one comes from.
    fn search(&self, start: usize, limit: u32) -> (BTreeMap<u32, u32>, Vec<u32>) {
        let mut time = vec![FAR; self.grid.n];
        let mut from = vec![u32::MAX; self.grid.n];
        let mut reached = BTreeMap::new();
        time[start] = 0;
        let mut heap = BinaryHeap::from([Reverse((0u32, start as u32))]);
        while let Some(Reverse((t, a))) = heap.pop() {
            if t > time[a as usize] {
                continue;
            }
            reached.insert(a, t);
            for (b, c) in self.edges(a as usize) {
                if t + c < time[b] && t + c <= limit {
                    (time[b], from[b]) = (t + c, a);
                    heap.push(Reverse((t + c, b as u32)));
                }
            }
        }
        (reached, from)
    }

    /// The finished route along the cells of `path`, and how much of it is open water, km.
    fn route(&self, ports: [&PortAt; 2], path: &[usize]) -> Option<(SeaRoute, f64)> {
        let mut points = vec![ports[0].water];
        points.extend(path.iter().filter_map(|&a| self.at[a]));
        points.push(ports[1].water);
        points.dedup();
        let direct = |p: DVec3, q: DVec3| self.is_open(p, q).then(|| p.distance(q));
        // Straight over open water, but not too far: the wind has a say too.
        let points = pulled(&points, direct, 1.0, 25);
        let mut line = rounded(&points, self.radius_km, |d| self.is_sea(d));
        let months: Vec<Option<(f64, f64)>> = (0..12)
            .map(|m| {
                line.windows(2).try_fold((0.0, 0.0), |sum, w| {
                    let coast = self.coast[self.grid.nearest_node(w[0])];
                    Some((sum.0 + self.days(w[0], w[1], m, coast)?, sum.1 + self.days(w[1], w[0], m, coast)?))
                })
            })
            .collect();
        let mut open: Vec<(f64, f64)> = months.iter().flatten().copied().collect();
        open.sort_by(|a, b| (a.0 + a.1).total_cmp(&(b.0 + b.1)));
        open.truncate(6);
        if open.is_empty() {
            return None;
        }
        // The town lies up to a cell or two from open water, up its bay or river.
        let water_km = length_km(&line, self.radius_km);
        for (k, p) in ports.iter().enumerate() {
            if p.town.distance(p.water) * self.radius_km > 1.0 {
                line.insert(if k == 0 { 0 } else { line.len() }, p.town);
            }
        }
        let km = length_km(&line, self.radius_km);
        let inshore = (km - water_km) / (1.852 * INSHORE_KNOTS * COAST_HOURS);
        let mean = |f: fn(&(f64, f64)) -> f64| open.iter().map(f).sum::<f64>() / open.len() as f64 + inshore;
        let route = SeaRoute {
            ends: [ports[0].knot, ports[1].knot],
            km,
            line,
            out_days: mean(|m| m.0),
            home_days: mean(|m| m.1),
            months: (0..12).filter(|&m| months[m].is_some()).map(|m| 1 << m).sum(),
            ferry: false,
            river: false,
        };
        Some((route, water_km))
    }
}

struct PortAt {
    knot: u32,
    cell: usize,
    town: DVec3,
    water: DVec3,
    great: bool,
}

/// The way through both searches' meeting point: from port `p` to port `q`.
type Way = (u32, Vec<usize>);

pub fn add_routes(sea: &Sea, towns: &[TownAt], routes: &mut Routes) {
    let mut ports: Vec<PortAt> = Vec::new();
    for t in towns {
        let Some((water, _)) = t.harbour else { continue };
        let (Some(cell), Some(knot)) = (sea.cell_of_port(water), routes.knots.iter().position(|k| k.town == Some(t.id))) else { continue };
        // Two in one cell: the larger one's harbour serves both.
        if ports.iter().all(|p| p.cell != cell) {
            ports.push(PortAt { knot: knot as u32, cell, town: t.dir, water, great: t.population >= GREAT_PORT || t.seat });
        }
    }
    let make = |p: usize, q: usize, path: &[usize]| sea.route([&ports[p], &ports[q]], path);

    let near = neighbours(sea, &ports);
    // Ferries: between two road networks, the shortest crossing.
    let network = Travel::networks(routes);
    let mut ferries: BTreeMap<(u32, u32), SeaRoute> = BTreeMap::new();
    for ((p, q), (_, path)) in &near {
        let (a, b) = (network[ports[*p as usize].knot as usize], network[ports[*q as usize].knot as usize]);
        if a == b {
            continue;
        }
        if let Some(r) = make(*p as usize, *q as usize, path).filter(|r| r.1 <= FERRY_KM).map(|r| r.0) {
            let best = ferries.entry((a.min(b), a.max(b))).or_insert_with(|| r.clone());
            if r.km < best.km {
                *best = r;
            }
        }
    }
    let ferries: Vec<SeaRoute> = ferries.into_values().map(|r| SeaRoute { ferry: true, ..r }).collect();
    routes.sea.extend(ferries);

    // Coasting from port to port.
    let ways: BTreeMap<(u32, u32), u32> = near.iter().map(|(&k, w)| (k, w.0)).collect();
    let is_there = |routes: &Routes, r: &SeaRoute| routes.sea.iter().any(|s| s.ends == r.ends);
    for (time, p, q) in without_longest(&ways) {
        if time as f64 > COASTAL_DAYS * DAY_S {
            break; // shortest first
        }
        if let Some(r) = make(p, q, &near[&(p as u32, q as u32)].1).map(|r| r.0).filter(|r| !is_there(routes, r)) {
            routes.sea.push(r);
        }
    }

    // Great ports trade directly with each other, unless ships pass a port on the way anyway.
    let great: Vec<usize> = (0..ports.len()).filter(|&p| ports[p].great).collect();
    let limit = (VOYAGE_DAYS * DAY_S) as u32;
    let found = par_map(great.len(), |k| {
        let start = ports[great[k]].cell;
        let (time, from) = sea.search(start, limit);
        let way = |&q: &usize| {
            let end = ports[q].cell;
            let t = *time.get(&(end as u32))?;
            let mut path = vec![end];
            while path[path.len() - 1] != start {
                path.push(from[path[path.len() - 1]] as usize);
            }
            path.reverse();
            Some((t, great[k], q, path))
        };
        great[k + 1..].iter().filter_map(way).collect::<Vec<_>>()
    });
    let mut found: Vec<(u32, usize, usize, Vec<usize>)> = found.into_iter().flatten().collect();
    found.sort_unstable();
    for (time, p, q, path) in found {
        let days = time as f64 / DAY_S + HARBOUR_DAYS;
        let to = routes.knots[ports[q].knot as usize].town.expect("ports are towns");
        let from = routes.knots[ports[p].knot as usize].town.expect("ports are towns");
        let mut by_change = f64::INFINITY;
        let journeys = Travel::new(routes).from_town(from, By::Sea, |t, _| t == to);
        if let Some(j) = journeys.last().filter(|j| j.to == to) {
            by_change = j.walk_days;
        }
        if by_change > CHANGE * days
            && let Some((r, _)) = make(p, q, &path)
        {
            routes.sea.push(r);
        }
    }
}

/// Ports whose waters touch, with the way between them.
fn neighbours(sea: &Sea, ports: &[PortAt]) -> BTreeMap<(u32, u32), Way> {
    let n = sea.grid.n;
    let (mut time, mut owner, mut from) = (vec![FAR; n], vec![u32::MAX; n], vec![u32::MAX; n]);
    let limit = (COASTAL_DAYS * DAY_S) as u32;
    let mut heap = BinaryHeap::new();
    for (k, p) in ports.iter().enumerate() {
        (time[p.cell], owner[p.cell]) = (0, k as u32);
        heap.push(Reverse((0u32, p.cell as u32)));
    }
    while let Some(Reverse((t, a))) = heap.pop() {
        if t > time[a as usize] {
            continue;
        }
        for (b, c) in sea.edges(a as usize) {
            if t + c < time[b] && t + c <= limit {
                (time[b], owner[b], from[b]) = (t + c, owner[a as usize], a);
                heap.push(Reverse((t + c, b as u32)));
            }
        }
    }
    let mut best: BTreeMap<(u32, u32), (u32, usize, usize)> = BTreeMap::new();
    for a in (0..n).filter(|&a| owner[a] != u32::MAX) {
        for (b, c) in sea.edges(a) {
            if owner[b] != u32::MAX && owner[a] < owner[b] {
                let way = (time[a] + c + time[b], a, b);
                best.entry((owner[a], owner[b])).and_modify(|w| *w = way.min(*w)).or_insert(way);
            }
        }
    }
    let back = |mut a: usize| {
        let mut path = vec![a];
        while from[a] != u32::MAX {
            a = from[a] as usize;
            path.push(a);
        }
        path
    };
    best.into_iter()
        .map(|(k, (t, a, b))| {
            let mut path = back(a);
            path.reverse();
            path.extend(back(b));
            (k, (t, path))
        })
        .collect()
}
