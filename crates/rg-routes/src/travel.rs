//! How long it takes to get around on a finished network.

use crate::{Road, RoadClass, Routes, SeaRoute};
use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};

/// How a day's journey on foot (30 km on the flat) compares: hours of walking per day.
pub const WALK_H_PER_DAY: f64 = 6.0;
/// Kilometres a day on the flat. Sources: the design document, §2.
pub const WALK_KM: f64 = 30.0;
pub const HORSE_KM: f64 = 56.0;
pub const CART_KM: f64 = 24.0;
/// Days to find a ship and load it.
pub const HARBOUR_DAYS: f64 = 1.0 / 3.0;
/// The same for a river boat at each town on its way.
pub const QUAY_DAYS: f64 = 0.1;

/// One leg of a journey.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Leg {
    /// Index into `Routes::roads`; `true` = from its first end to its second.
    Road(u32, bool),
    /// Index into `Routes::sea`.
    Ship(u32, bool),
}

#[derive(Clone, Debug, PartialEq)]
pub struct Journey {
    /// The town at the end.
    pub to: u32,
    /// Days on foot, ships included.
    pub walk_days: f64,
    /// The part of them on board.
    pub ship_days: f64,
    pub road_km: f64,
    pub sea_km: f64,
    pub legs: Vec<Leg>,
}

impl Journey {
    /// Days on a horse or with a cart (`km_per_day` on the flat).
    pub fn days(&self, km_per_day: f64) -> f64 {
        (self.walk_days - self.ship_days) * WALK_KM / km_per_day + self.ship_days
    }
}

/// Which ways a traveller takes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum By {
    /// Roads, and ferries where a road needs one.
    Land,
    /// Ships only.
    Sea,
    Both,
}

/// The network as a graph. Make it once per world; a search takes well below a millisecond.
pub struct Travel<'a> {
    routes: &'a Routes,
    /// The legs that leave each knot, with where they lead.
    legs: Vec<Vec<(u32, Leg)>>,
}

/// For each knot: seconds from the start, and the knot and leg one arrives by.
type Reached = BTreeMap<u32, (u64, Option<(u32, Leg)>)>;

impl<'a> Travel<'a> {
    pub fn new(routes: &'a Routes) -> Self {
        let mut legs = vec![Vec::new(); routes.knots.len()];
        for (k, r) in routes.roads.iter().enumerate() {
            legs[r.ends[0] as usize].push((r.ends[1], Leg::Road(k as u32, true)));
            legs[r.ends[1] as usize].push((r.ends[0], Leg::Road(k as u32, false)));
        }
        for (k, r) in routes.sea.iter().enumerate() {
            legs[r.ends[0] as usize].push((r.ends[1], Leg::Ship(k as u32, true)));
            legs[r.ends[1] as usize].push((r.ends[0], Leg::Ship(k as u32, false)));
        }
        Travel { routes, legs }
    }

    pub fn road(&self, k: u32) -> &'a Road {
        &self.routes.roads[k as usize]
    }

    pub fn ship(&self, k: u32) -> &'a SeaRoute {
        &self.routes.sea[k as usize]
    }

    /// Days on foot for a leg, and how many of them on board.
    fn days(&self, leg: Leg) -> (f64, f64) {
        match leg {
            Leg::Road(k, _) => (self.road(k).walk_h / WALK_H_PER_DAY, 0.0),
            Leg::Ship(k, out) => {
                let s = self.ship(k);
                let days = if s.river { QUAY_DAYS } else { HARBOUR_DAYS } + if out { s.out_days } else { s.home_days };
                (days, days)
            }
        }
    }

    /// The journeys to the nearest towns from the town with this id, the quickest first, until
    /// `enough(town, how many so far)`.
    pub fn from_town(&self, id: u32, by: By, mut enough: impl FnMut(u32, usize) -> bool) -> Vec<Journey> {
        let Some(start) = self.routes.knots.iter().position(|k| k.town == Some(id)) else { return Vec::new() };
        let mut found = Vec::new();
        // Time in seconds: whole numbers, so that the order is always the same.
        let mut best: Reached = BTreeMap::from([(start as u32, (0, None))]);
        let mut heap = BinaryHeap::from([Reverse((0u64, start as u32))]);
        while let Some(Reverse((t, a))) = heap.pop() {
            if t > best[&a].0 {
                continue;
            }
            if let (Some(town), true) = (self.routes.knots[a as usize].town, a as usize != start) {
                found.push(self.journey(town, a, &best));
                if enough(town, found.len()) {
                    break;
                }
            }
            for &(b, leg) in &self.legs[a as usize] {
                let ok = match (by, leg) {
                    (By::Both, _) | (By::Land, Leg::Road(..)) => true,
                    (By::Land, Leg::Ship(k, _)) => self.ship(k).ferry,
                    (By::Sea, leg) => matches!(leg, Leg::Ship(..)),
                };
                let next = t.saturating_add((self.days(leg).0 * 86_400.0).round() as u64);
                if ok && best.get(&b).is_none_or(|o| next < o.0) {
                    best.insert(b, (next, Some((a, leg))));
                    heap.push(Reverse((next, b)));
                }
            }
        }
        found
    }

    fn journey(&self, to: u32, mut at: u32, best: &Reached) -> Journey {
        let mut j = Journey { to, walk_days: 0.0, ship_days: 0.0, road_km: 0.0, sea_km: 0.0, legs: Vec::new() };
        while let Some((before, leg)) = best[&at].1 {
            let (all, ship) = self.days(leg);
            (j.walk_days, j.ship_days) = (j.walk_days + all, j.ship_days + ship);
            match leg {
                Leg::Road(k, _) => j.road_km += self.road(k).km,
                Leg::Ship(k, _) => j.sea_km += self.ship(k).km,
            }
            j.legs.push(leg);
            at = before;
        }
        j.legs.reverse();
        j
    }

    /// Which road network each knot belongs to: the lowest knot of it.
    pub fn networks(routes: &Routes) -> Vec<u32> {
        let mut root: Vec<u32> = (0..routes.knots.len() as u32).collect();
        fn find(root: &mut [u32], mut a: u32) -> u32 {
            while root[a as usize] != a {
                root[a as usize] = root[root[a as usize] as usize];
                a = root[a as usize];
            }
            a
        }
        for r in &routes.roads {
            let (a, b) = (find(&mut root, r.ends[0]), find(&mut root, r.ends[1]));
            root[a.max(b) as usize] = a.min(b);
        }
        (0..root.len() as u32).map(|a| find(&mut root, a)).collect()
    }
}

/// Is this road good for carts?
pub fn takes_carts(class: RoadClass) -> bool {
    class > RoadClass::Trail
}
