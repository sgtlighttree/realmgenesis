//! Which cells get a road. One search over the whole planet finds which towns are neighbours.
//! Every road would rather follow an older one, so trunk roads appear by themselves.

use crate::land::{Land, NO_WAY};
use crate::{RoadClass, RoutesInput, TownAt};
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap};

const FAR: u32 = u32::MAX;
/// A day's journey on foot, seconds: 30 km on the flat.
const DAY: u32 = 6 * 3600;
/// The seats of two states are neighbours up to here. The way leads through many towns.
const LONGEST_MAIN: u32 = 200 * DAY;
/// Nobody builds a longer way than this to a single town.
const LONGEST: u32 = 40 * DAY;
/// Neighbours further apart than this are joined by a trail, not a road.
const FAR_OUT: u32 = 20 * DAY;
/// A neighbour in another state counts as this many times further away. Our estimate.
const ABROAD: f64 = 1.4;
/// People that make a town a city on a main road.
const CITY: u32 = 50_000;

/// The roads as steps on the grid.
pub struct Laid {
    /// The class of the road along each entry of `grid.adj`, equal in both directions.
    pub class: Vec<Option<RoadClass>>,
}

impl Laid {
    /// A road of at least this class along the path.
    pub fn set(&mut self, land: &Land, path: &[usize], new: RoadClass) {
        for w in path.windows(2) {
            for (a, b) in [(w[0], w[1]), (w[1], w[0])] {
                let e = edges(land, a).find(|&e| land.grid.adj[e] as usize == b).expect("neighbours");
                self.class[e] = self.class[e].max(Some(new));
            }
        }
    }
}

/// Dijkstra's search, with arrays that are kept between searches.
pub struct Search {
    time: Vec<u32>,
    from: Vec<u32>,
    touched: Vec<u32>,
}

impl Search {
    pub fn new(n: usize) -> Self {
        Search { time: vec![FAR; n], from: vec![u32::MAX; n], touched: Vec::new() }
    }

    /// The quickest way from `start` to the first cell for which `goal(cell, time)` holds, at
    /// most `limit` seconds away. `cost(a, b, e)`: seconds for entry `e` of `grid.adj`, `NO_WAY` = none.
    pub fn run(&mut self, land: &Land, start: usize, limit: u32, cost: impl Fn(usize, u32) -> u32, mut goal: impl FnMut(usize, u32) -> bool) -> Option<(u32, Vec<usize>)> {
        for a in self.touched.drain(..) {
            self.time[a as usize] = FAR;
        }
        self.time[start] = 0;
        self.from[start] = u32::MAX;
        self.touched.push(start as u32);
        let mut heap = BinaryHeap::from([Reverse((0u32, start as u32))]);
        while let Some(Reverse((t, a))) = heap.pop() {
            let a = a as usize;
            if t > self.time[a] {
                continue;
            }
            if goal(a, t) {
                let mut path = vec![a];
                while self.from[path[path.len() - 1]] != u32::MAX {
                    path.push(self.from[path[path.len() - 1]] as usize);
                }
                path.reverse();
                return Some((t, path));
            }
            for e in edges(land, a) {
                let c = cost(e, land.grid.adj[e]);
                if c == NO_WAY {
                    continue;
                }
                let (b, next) = (land.grid.adj[e] as usize, t.saturating_add(c));
                if next <= limit && next < self.time[b] {
                    if self.time[b] == FAR {
                        self.touched.push(b as u32);
                    }
                    self.time[b] = next;
                    self.from[b] = a as u32;
                    heap.push(Reverse((next, b as u32)));
                }
            }
        }
        None
    }
}

pub fn edges(land: &Land, a: usize) -> std::ops::Range<usize> {
    land.grid.adj_start[a] as usize..land.grid.adj_start[a + 1] as usize
}

/// Off the road one walks at 0.6 of the pace (Tobler 1993).
pub fn rough(road_s: u32) -> u32 {
    if road_s == NO_WAY { NO_WAY } else { (road_s as u64 * 5 / 3) as u32 }
}

struct Builder<'a> {
    land: &'a Land<'a>,
    laid: Laid,
    /// Cells with a main road, or the seat of a state.
    joined: Vec<bool>,
    search: Search,
}

impl Builder<'_> {
    /// Build the quickest way between two cells, on old roads where they help.
    fn join(&mut self, p: usize, q: usize, limit: u32, class: RoadClass) {
        self.join_to(p, limit, class, |_, a| a == q);
    }

    fn join_to_main(&mut self, p: usize) {
        self.join_to(p, LONGEST, RoadClass::Main, |joined, a| joined[a]);
    }

    fn join_to(&mut self, start: usize, limit: u32, new: RoadClass, goal: impl Fn(&[bool], usize) -> bool) {
        let Builder { land, laid, joined, search } = self;
        // A main road is worth a small detour: it has inns and bridges.
        let cost = |e: usize, _| match laid.class[e] {
            Some(RoadClass::Main) => land.road_s[e] / 5 * 4,
            Some(_) => land.road_s[e],
            None => rough(land.road_s[e]),
        };
        let Some((_, path)) = search.run(land, start, limit, cost, |a, _| goal(joined, a)) else { return };
        laid.set(land, &path, new);
        if new == RoadClass::Main {
            for &a in &path {
                joined[a] = true;
            }
        }
    }
}

pub fn lay(land: &Land, input: &RoutesInput, towns: &[TownAt]) -> Laid {
    let grid = land.grid;
    // The largest town of each cell.
    let mut town_at: BTreeMap<usize, &TownAt> = BTreeMap::new();
    for t in towns {
        town_at.entry(grid.nearest_node(t.dir)).or_insert(t);
    }
    let mut b = Builder { land, laid: Laid { class: vec![None; grid.adj.len()] }, joined: vec![false; grid.n], search: Search::new(grid.n) };

    // 1. From town to neighbouring town, the shortest way first. Of three neighbours only the
    // two shorter ways are built, which still joins all that can be joined.
    let cells: Vec<usize> = town_at.keys().copied().collect();
    let state = |k: usize| input.states.nearest(town_at[&cells[k]].dir);
    // Fewer roads lead abroad.
    let abroad = |p: usize, q: usize| if state(p) == state(q) { 1.0 } else { ABROAD };
    for (time, p, q) in neighbours(land, &cells, LONGEST, abroad) {
        let nomads = town_at[&cells[p]].only_trails || town_at[&cells[q]].only_trails;
        let trail = !input.roads || nomads || time > FAR_OUT;
        b.join(cells[p], cells[q], LONGEST, if trail { RoadClass::Trail } else { RoadClass::Side });
    }

    // 2. Main roads between the seats of neighbouring states. They follow the roads there are,
    // so they pass through towns.
    if input.roads {
        let seats: Vec<usize> = cells.iter().copied().filter(|a| town_at[a].seat).collect();
        for &a in &seats {
            b.joined[a] = true;
        }
        for (_, p, q) in neighbours(land, &seats, LONGEST_MAIN, |_, _| 1.0) {
            b.join(seats[p], seats[q], LONGEST_MAIN, RoadClass::Main);
        }
        // 3. Every other city to the nearest main road, the largest first.
        let mut cities: Vec<(Reverse<u32>, u32, usize)> = town_at.iter().filter(|(_, t)| t.population >= CITY).map(|(&a, t)| (Reverse(t.population), t.id, a)).collect();
        cities.sort_unstable();
        for (.., a) in cities {
            b.join_to_main(a);
        }
    }
    without_triangles(land, &mut b.laid.class, 0..grid.n);
    b.laid
}

/// Which of these cells are neighbours in travel time: `(time, index, index)`, shortest first.
/// `longer(p, q)` makes a way count as longer than it is.
fn neighbours(land: &Land, seats: &[usize], limit: u32, longer: impl Fn(usize, usize) -> f64) -> Vec<(u32, usize, usize)> {
    let n = land.grid.n;
    let (mut time, mut owner) = (vec![FAR; n], vec![u32::MAX; n]);
    let mut heap = BinaryHeap::new();
    for (k, &s) in seats.iter().enumerate() {
        (time[s], owner[s]) = (0, k as u32);
        heap.push(Reverse((0u32, s as u32)));
    }
    while let Some(Reverse((t, a))) = heap.pop() {
        let a = a as usize;
        if t > time[a] {
            continue;
        }
        for e in edges(land, a) {
            let (b, c) = (land.grid.adj[e] as usize, rough(land.road_s[e]));
            if c != NO_WAY && t + c < time[b] && t + c <= limit / 2 {
                (time[b], owner[b]) = (t + c, owner[a]);
                heap.push(Reverse((t + c, b as u32)));
            }
        }
    }
    // Where two areas touch, the quickest way across.
    let mut ways: BTreeMap<(u32, u32), u32> = BTreeMap::new();
    for a in (0..n).filter(|&a| owner[a] != u32::MAX) {
        for e in edges(land, a) {
            let b = land.grid.adj[e] as usize;
            if land.road_s[e] != NO_WAY && owner[b] != u32::MAX && owner[a] < owner[b] {
                let whole = time[a] + rough(land.road_s[e]) + time[b];
                ways.entry((owner[a], owner[b])).and_modify(|w| *w = whole.min(*w)).or_insert(whole);
            }
        }
    }
    for (&(p, q), w) in &mut ways {
        *w = (*w as f64 * longer(p as usize, q as usize)) as u32;
    }
    without_longest(&ways)
}

/// Of any three that are all neighbours, the longest way isn't needed: one goes through the
/// third. Sorted by time; ties go to the lower ids.
pub fn without_longest(ways: &BTreeMap<(u32, u32), u32>) -> Vec<(u32, usize, usize)> {
    let mut beside: BTreeMap<u32, BTreeSet<u32>> = BTreeMap::new();
    for &(p, q) in ways.keys() {
        beside.entry(p).or_default().insert(q);
        beside.entry(q).or_default().insert(p);
    }
    let rank = |p: u32, q: u32| {
        let k = (p.min(q), p.max(q));
        (ways[&k], k)
    };
    let needed = |&(&(p, q), _): &(&(u32, u32), &u32)| !beside[&p].intersection(&beside[&q]).any(|&r| rank(p, r).max(rank(q, r)) < rank(p, q));
    let mut out: Vec<_> = ways.iter().filter(needed).map(|(&(p, q), &t)| (t, p as usize, q as usize)).collect();
    out.sort_unstable();
    out
}

/// Where roads meet on neighbouring cells they can form a tiny triangle: its longest side goes.
/// Looks at these cells.
pub fn without_triangles(land: &Land, class: &mut [Option<RoadClass>], cells: impl Iterator<Item = usize>) {
    let grid = land.grid;
    for a in cells {
        for e in edges(land, a) {
            let b = grid.adj[e] as usize;
            if a > b || class[e].is_none() {
                continue;
            }
            let has = |p: usize, q: usize| edges(land, p).find(|&f| grid.adj[f] as usize == q && class[f].is_some()).map(|f| land.road_s[f]);
            let longest = |&c: &u32| {
                let sides = has(a, c as usize).zip(has(b, c as usize));
                sides.is_some_and(|(p, q)| p.max(q) < land.road_s[e])
            };
            if let Some(&c) = grid.neighbors(a).iter().find(|c| longest(c)) {
                let gone = class[e].take();
                let back = edges(land, b).find(|&f| grid.adj[f] as usize == a).expect("neighbours");
                class[back] = None;
                // The way round carries what went here.
                for (p, q) in [(a, c as usize), (b, c as usize)] {
                    for (p, q) in [(p, q), (q, p)] {
                        let f = edges(land, p).find(|&f| grid.adj[f] as usize == q).expect("neighbours");
                        class[f] = class[f].max(gone);
                    }
                }
            }
        }
    }
}
