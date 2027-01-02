//! Lanes: dirt tracks from each village to the nearest road of the world, or to a village on the way.
//!
//! Every village looks for one way out only: to the nearest road, or to a village that is closer to
//! a road than it is itself. So no lane is laid twice, and all of them lead to a road in the end.
//! Nothing depends on the tile that asks: a lane belongs to the square its village stands in.

use super::land::Water;
use super::lines::{Lines, Way, WayKind};
use super::town::{gap, plan_m, radius_m};
use super::{Scenery, tile_of};
use crate::World;
use glam::{DVec2, DVec3};
use rg_geo::TileId;
use rg_scenery::land::soft;
use rg_scenery::town::{Site, Town, VILLAGE_LEVEL, even};
use rg_scenery::{Frame, kit::id};
use rg_terrain::TerrainSampler;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};
use std::sync::{Arc, Mutex, OnceLock};

/// No lane leads to anything further away, m.
pub(super) const FAR_M: f64 = 4500.0;
/// Nor does it stray further than this from the straight line.
const ROOM_M: f64 = 600.0;
/// The ground is looked at in squares of this size.
const CELL_M: f64 = 16.0;
/// A bridge over a wider river is too much for a village.
const WIDEST_RIVER_M: f64 = 24.0;
/// Steeper ground is never crossed, metres up for each metre along.
const STEEPEST: f64 = 0.45;

/// Something worked out once for each square of [`VILLAGE_LEVEL`], and kept. Beyond `most` squares all
/// are forgotten and worked out again, with the same result.
pub(super) struct Squares<T> {
    most: usize,
    known: Mutex<HashMap<TileId, Arc<OnceLock<Arc<T>>>>>,
}

impl<T> Squares<T> {
    pub fn new(most: usize) -> Self {
        Self { most, known: Mutex::default() }
    }

    /// A second thread that asks for the same square waits for the first.
    pub fn get(&self, square: TileId, make: impl FnOnce() -> T) -> Arc<T> {
        let slot = {
            let mut all = self.known.lock().expect("nobody panics with it");
            if all.len() > self.most {
                all.clear();
            }
            all.entry(square).or_default().clone()
        };
        slot.get_or_init(|| Arc::new(make())).clone()
    }
}

/// Where the village of a square stands, known before it is built.
pub(super) struct Spot {
    /// Without roads.
    pub site: Site,
    /// How far the nearest road of the world is, m, and where; not inside a town, and none beyond [`FAR_M`].
    pub road: Option<(f64, DVec3)>,
}

/// Where a lane may lead.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Goal {
    Road(DVec3),
    Village(TileId, DVec3),
}

impl Goal {
    fn dir(&self) -> DVec3 {
        match *self {
            Goal::Road(d) | Goal::Village(_, d) => d,
        }
    }
}

/// Why a village has no lane.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Alone {
    /// Neither a road nor a village that is closer to one. (Others may still lead to it.)
    NobodyNear,
    /// Water, cliffs or fields in between.
    NoWay,
}

pub(super) struct Lane {
    /// Empty if a street of the village already meets the road.
    pub line: Lines,
}

/// The squares around one, `n` to each side and itself.
pub(super) fn squares_around(square: TileId, n: i32, planet_m: f64) -> Vec<TileId> {
    let frame = Frame::of_tile(square, planet_m);
    let size = square_m(planet_m);
    let mut all: Vec<TileId> = (-n..=n).flat_map(|y| (-n..=n).map(move |x| DVec2::new(x as f64, y as f64))).map(|p| tile_of(frame.dir(p * size), VILLAGE_LEVEL)).collect();
    all.sort();
    all.dedup();
    all
}

/// The squares within `reach_m` of a place, and maybe some more.
pub(super) fn squares_within(frame: &Frame, reach_m: f64) -> Vec<TileId> {
    // Closer together than a square is wide, also near the corners of the cube.
    let steps = (reach_m / (0.3 * square_m(frame.radius_m))).ceil().max(1.0) as i32;
    let mut all: Vec<TileId> = (-steps..=steps).flat_map(|y| (-steps..=steps).map(move |x| DVec2::new(x as f64, y as f64))).map(|p| tile_of(frame.dir(p * (reach_m / steps as f64)), VILLAGE_LEVEL)).collect();
    all.sort();
    all.dedup();
    all
}

/// How wide a square is in the middle of a face of the cube.
pub(super) fn square_m(planet_m: f64) -> f64 {
    std::f64::consts::FRAC_PI_2 * planet_m / (1u64 << VILLAGE_LEVEL) as f64
}

/// How far a place is from the line between two others.
fn beside(p: DVec2, a: DVec2, b: DVec2) -> f64 {
    let d = b - a;
    p.distance(a + d * ((p - a).dot(d) / d.length_squared().max(1e-9)).clamp(0.0, 1.0))
}

/// The end of a street that fades out, from its tip to where it is whole (see `Town::ways`).
fn tip<'a>(town: &Town, way: &'a [DVec2]) -> &'a [DVec2] {
    let whole = 0.95 * town.reach_m / std::f64::consts::SQRT_2 - 90.0;
    &way[..way.iter().position(|p| p.abs().max_element() < whole).map_or(way.len(), |k| k + 1)]
}

impl Scenery {
    /// Where the lane of a village may lead, the nearest first.
    pub(super) fn goals(&self, world: &World, sampler: &TerrainSampler, square: TileId) -> Arc<Vec<Goal>> {
        self.goals.get(square, || {
            let spot = self.spot(world, sampler, square);
            let Some(me) = spot.as_ref() else { return Vec::new() };
            // A strict order, so that no two villages lead to each other.
            let rank = |s: &Spot| s.road.map_or(f64::MAX, |r| r.0);
            let mut all: Vec<(f64, Goal)> = me.road.iter().map(|r| (r.0, Goal::Road(r.1))).collect();
            for other in squares_around(square, 2, self.radius_m).into_iter().filter(|s| *s != square) {
                let Some(o) = &*self.spot(world, sampler, other) else { continue };
                let far = o.site.middle.distance(me.site.middle) * self.radius_m;
                if far < FAR_M && rank(o).total_cmp(&rank(me)).then(other.cmp(&square)).is_lt() {
                    all.push((far, Goal::Village(other, o.site.middle)));
                }
            }
            all.sort_by(|a, b| a.0.total_cmp(&b.0));
            all.into_iter().take(3).map(|g| g.1).collect()
        })
    }

    /// Where the streets of a village should lead: to its own goal and to those who come to it.
    pub(super) fn ways_out(&self, world: &World, sampler: &TerrainSampler, square: TileId) -> Vec<DVec3> {
        let mut out: Vec<DVec3> = self.goals(world, sampler, square).first().map(Goal::dir).into_iter().collect();
        for other in squares_around(square, 2, self.radius_m) {
            if matches!(self.goals(world, sampler, other).first(), Some(Goal::Village(to, _)) if *to == square) {
                out.extend(self.spot(world, sampler, other).as_ref().as_ref().map(|s| s.site.middle));
            }
        }
        out
    }

    /// The lane that begins at the village of a square, if there is a village.
    pub(super) fn lane(&self, world: &World, sampler: &TerrainSampler, square: TileId) -> Arc<Option<Result<Lane, Alone>>> {
        self.lanes.get(square, || {
            (*self.spot(world, sampler, square)).as_ref()?;
            let goals = self.goals(world, sampler, square);
            let points = goals.iter().find_map(|g| self.find(world, sampler, square, *g));
            Some(points.ok_or(if goals.is_empty() { Alone::NobodyNear } else { Alone::NoWay }).map(|points| {
                let mut line = Lines::new(self.radius_m);
                line.add(points.iter().map(|d| (*d, 0.5 * WayKind::Lane.width_m())), WayKind::Lane);
                line.sort();
                Lane { line }
            }))
        })
    }

    /// The lanes that come within `reach_m` of a place.
    pub(super) fn lanes_near(&self, world: &World, sampler: &TerrainSampler, frame: &Frame, reach_m: f64) -> Vec<Way> {
        if world.alive.is_none() {
            return Vec::new();
        }
        let mut out = Vec::new();
        for square in squares_within(frame, reach_m + FAR_M + ROOM_M) {
            let Some(spot) = &*self.spot(world, sampler, square) else { continue };
            let from = frame.at(spot.site.middle);
            // Only then is it worth looking for its way.
            let may = |g: &Goal| beside(DVec2::ZERO, from, frame.at(g.dir())) < reach_m + ROOM_M + 2.0 * CELL_M;
            if self.goals(world, sampler, square).iter().any(may)
                && let Some(Ok(lane)) = &*self.lane(world, sampler, square)
            {
                out.extend(lane.line.near(frame, reach_m));
            }
        }
        out
    }

    /// The easiest way from a village to its goal, or to a road on the way there.
    fn find(&self, world: &World, sampler: &TerrainSampler, square: TileId, goal: Goal) -> Option<Vec<DVec3>> {
        let home = self.village(world, sampler, square);
        let home = (*home).as_ref()?;
        let there = match goal {
            Goal::Village(square, _) => Some(self.village(world, sampler, square)),
            Goal::Road(_) => None,
        };
        let there = match &there {
            Some(t) => Some((**t).as_ref()?),
            None => None,
        };
        let frame = home.frame;
        let to = frame.at(goal.dir());
        let roads = self.roads.near(&frame, to.length() + ROOM_M);
        if home.ways().iter().any(|w| w[tip(home, w).len() - 1..].iter().any(|p| gap(&roads, *p) < 1.0)) {
            return Some(Vec::new());
        }
        let mut search = Search::new(self, world, sampler, frame, to, roads);
        let tips = |t: &Town| -> Vec<Vec<DVec2>> { t.ways().iter().map(|w| tip(t, w).iter().map(|p| frame.at(t.frame.dir(*p))).collect()).collect() };
        let (starts, ends) = (tips(home), there.map_or(Vec::new(), tips));
        search.open = starts.iter().chain(&ends).flatten().copied().collect();
        let first = |tips: &[Vec<DVec2>]| tips.iter().map(|t| t[0]).collect::<Vec<DVec2>>();
        let mut line = search.way(&first(&starts), &first(&ends))?;
        search.smooth(&mut line);
        // Along under the ends of both streets, which fade out.
        let street = |tips: &[Vec<DVec2>], p: DVec2| tips.iter().find(|t| t[0] == p).cloned().unwrap_or_default();
        let mut all = street(&starts, line[0]);
        all.reverse();
        all.pop();
        let last = line.pop()?;
        all.extend(line);
        let end = street(&ends, last);
        if end.is_empty() { all.push(last) } else { all.extend(end) }
        let mut all = even(&all, 0.5 * CELL_M);
        search.smooth(&mut all);
        let mut all = even(&all, 1.2 * CELL_M);
        // Where it turns back on itself a ribbon would twist: cut such corners off.
        while let Some(k) = (1..all.len() - 1).find(|&k| (all[k] - all[k - 1]).normalize_or_zero().dot((all[k + 1] - all[k]).normalize_or_zero()) < 0.0) {
            all.remove(k);
        }
        Some(all.into_iter().map(|p| frame.dir(p)).collect())
    }
}

/// Looks for a way over squares of [`CELL_M`]; each is looked at when the search first comes by.
struct Search<'a> {
    known: &'a Scenery,
    world: &'a World,
    water: Water<'a>,
    frame: Frame,
    /// Where to, as the crow flies.
    to: DVec2,
    low: DVec2,
    wide: i32,
    high: i32,
    roads: Vec<Way>,
    rivers: Vec<Way>,
    /// The villages and towns (middle, half the plan) that may be in the way.
    villages: Vec<(TileId, DVec2, f64)>,
    towns: Vec<(DVec2, f64)>,
    /// Ends of streets, through the fields of their villages.
    open: Vec<DVec2>,
    seed: u32,
    height: Vec<f32>,
    wet: Vec<Option<bool>>,
    /// How hard a metre is there; not finite where no lane can be.
    hard: Vec<f32>,
}

impl<'a> Search<'a> {
    fn new(known: &'a Scenery, world: &'a World, sampler: &'a TerrainSampler, frame: Frame, to: DVec2, roads: Vec<Way>) -> Self {
        let low = to.min(DVec2::ZERO) - ROOM_M;
        let size = ((to.max(DVec2::ZERO) + ROOM_M - low) / CELL_M).ceil();
        let (wide, high) = (size.x as i32 + 1, size.y as i32 + 1);
        let all = (wide * high) as usize;
        let reach = to.length() + ROOM_M;
        let mut villages = Vec::new();
        for square in squares_within(&frame, reach + 900.0) {
            if let Some(s) = &*known.spot(world, sampler, square) {
                // On bad ground a village takes more room than thought.
                villages.push((square, frame.at(s.site.middle), 1.5 * plan_m(radius_m(s.site.people))));
            }
        }
        let people = |k: usize| world.alive.as_ref().map_or(0, |a| a.society.settlements[k].population);
        let towns = known.towns.iter().filter(|t| t.dir.distance(frame.up) * frame.radius_m < t.reach_m + reach).map(|t| (frame.at(t.dir), plan_m(radius_m(people(t.index))))).collect();
        Self {
            known,
            world,
            water: Water { world, sampler },
            frame,
            to,
            low,
            wide,
            high,
            roads,
            rivers: known.rivers.near(&frame, reach),
            villages,
            towns,
            open: Vec::new(),
            seed: rg_noise::salt(world.params.tectonics.seed, 0x1A4E),
            height: vec![f32::NAN; all],
            wet: vec![None; all],
            hard: vec![f32::NAN; all],
        }
    }

    fn at(&self, (i, j): (i32, i32)) -> DVec2 {
        self.low + DVec2::new(i as f64, j as f64) * CELL_M
    }

    fn cell_of(&self, p: DVec2) -> (i32, i32) {
        let q = ((p - self.low) / CELL_M).round();
        (q.x as i32, q.y as i32)
    }

    fn index(&self, (i, j): (i32, i32)) -> Option<usize> {
        (i >= 0 && j >= 0 && i < self.wide && j < self.high).then(|| (j * self.wide + i) as usize)
    }

    fn height(&mut self, c: (i32, i32)) -> f64 {
        let Some(k) = self.index(c) else { return 0.0 };
        if self.height[k].is_nan() {
            self.height[k] = self.water.sampler.macro_height(self.frame.dir(self.at(c))).max(0.0) as f32;
        }
        self.height[k] as f64
    }

    fn is_wet(&mut self, c: (i32, i32)) -> bool {
        let Some(k) = self.index(c) else { return true };
        if self.wet[k].is_none() {
            self.wet[k] = Some(self.water.at(self.frame.dir(self.at(c))));
        }
        self.wet[k] == Some(true)
    }

    fn hard(&mut self, c: (i32, i32)) -> f32 {
        let Some(k) = self.index(c) else { return f32::INFINITY };
        if self.hard[k].is_nan() {
            self.hard[k] = self.look(c).unwrap_or(f32::INFINITY);
        }
        self.hard[k]
    }

    /// Nothing where a lane can't be.
    fn look(&mut self, c: (i32, i32)) -> Option<f32> {
        let p = self.at(c);
        if beside(p, DVec2::ZERO, self.to) > ROOM_M || (0..9).any(|k| self.is_wet((c.0 + k % 3 - 1, c.1 + k / 3 - 1))) {
            return None;
        }
        let rise = DVec2::new(self.height((c.0 + 1, c.1)) - self.height((c.0 - 1, c.1)), self.height((c.0, c.1 + 1)) - self.height((c.0, c.1 - 1))).length() / (2.0 * CELL_M);
        if rise > STEEPEST || self.is_taken(p, 9.0) {
            return None;
        }
        let mut river = 1.0;
        for r in &self.rivers {
            if r.stretch.gap(p) < 1.2 * CELL_M {
                if 2.0 * r.stretch.half(0.5) > WIDEST_RIVER_M {
                    return None;
                }
                // Straight across, and only if the way around is long.
                river = 8.0;
            }
        }
        let bends = 0.5 + 0.5 * soft(p, 260.0, self.seed);
        Some((river * (1.0 + 0.7 * bends.clamp(0.0, 1.0) + (9.0 * rise) * (9.0 * rise))) as f32)
    }

    /// Whether houses or fields of a village are there (or so close), or a town.
    fn is_taken(&self, p: DVec2, close_m: f64) -> bool {
        if self.towns.iter().any(|(at, half)| (p - *at).abs().max_element() < *half) {
            return true;
        }
        if self.open.iter().any(|o| o.distance(p) < 1.5 * CELL_M) {
            return false;
        }
        let around = [DVec2::ZERO, DVec2::X, DVec2::Y, -DVec2::X, -DVec2::Y].map(|o| self.frame.dir(p + o * close_m));
        self.villages.iter().filter(|(_, at, half)| (p - *at).abs().max_element() < *half).any(|(square, ..)| {
            let village = self.known.village(self.world, self.water.sampler, *square);
            let Some(town) = &*village else { return false };
            let own = town.frame.at(around[0]);
            // Farms stand alone at the edge of the fields.
            let house = |m: u32| m <= id::LONGHOUSE || (id::WINDMILL..=id::GRANARY).contains(&m);
            around.iter().any(|d| town.keeps(*d)) || town.stands.iter().any(|s| s.near && house(s.model) && s.at.distance(own) < 22.0)
        })
    }

    /// The easiest way from one of `starts` to one of `ends`, or to any road if that comes first.
    fn way(&mut self, starts: &[DVec2], ends: &[DVec2]) -> Option<Vec<DVec2>> {
        const STEPS: [(i32, i32); 16] = [
            (1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1),
            (2, 1), (2, -1), (-2, 1), (-2, -1), (1, 2), (1, -2), (-1, 2), (-1, -2),
        ];
        let all = self.hard.len();
        let (mut cost, mut from) = (vec![f32::MAX; all], vec![(0, 0); all]);
        let to = self.to;
        // Never more than what is still to come, so the first way that arrives is the easiest. (With
        // a road for a goal only nearly so.)
        let left = |p: DVec2| if ends.is_empty() { p.distance(to) } else { ends.iter().map(|e| e.distance(p)).fold(f64::MAX, f64::min) };
        let key = |cost: f32, p: DVec2| ((cost as f64 + left(p)) * 16.0) as u64;
        let goals: Vec<(i32, i32)> = ends.iter().map(|e| self.cell_of(*e)).collect();
        let mut open = BinaryHeap::new();
        for s in starts {
            let c = self.cell_of(*s);
            if self.hard(c).is_finite() && let Some(k) = self.index(c) {
                cost[k] = 0.0;
                from[k] = c;
                open.push(Reverse((key(0.0, self.at(c)), c)));
            }
        }
        // Who has to go so far around stays alone.
        let most = key(600.0 + 5.0 * to.length() as f32, to);
        while let Some(Reverse((sum, c))) = open.pop() {
            let k = self.index(c)?;
            let p = self.at(c);
            if sum > key(cost[k], p) {
                continue;
            }
            if sum > most {
                return None;
            }
            let end = goals.iter().position(|g| *g == c).map(|g| ends[g]).or_else(|| self.road_at(p));
            if let Some(end) = end {
                let mut cells = vec![c];
                let mut now = c;
                while let Some(k) = self.index(now).filter(|k| from[*k] != now) {
                    now = from[k];
                    cells.push(now);
                }
                let mut line: Vec<DVec2> = cells.iter().rev().map(|c| self.at(*c)).collect();
                let start = starts.iter().find(|s| self.cell_of(**s) == now)?;
                line[0] = *start;
                if line.len() == 1 { line.push(end) } else { *line.last_mut()? = end }
                return Some(line);
            }
            let hard = self.hard(c);
            for (x, y) in STEPS {
                let next = (c.0 + x, c.1 + y);
                let Some(n) = self.index(next) else { continue };
                // Between the two squares that a long step passes.
                let passes = [(x / 2, y / 2), (x - x / 2, y - y / 2)].map(|(a, b)| (c.0 + a, c.1 + b));
                if !self.hard(next).is_finite() || (x * y).abs() == 2 && passes.iter().any(|c| !self.hard(*c).is_finite()) {
                    continue;
                }
                let sum = cost[k] + ((x * x + y * y) as f32).sqrt() * CELL_M as f32 * 0.5 * (hard + self.hard(next));
                if sum < cost[n] {
                    cost[n] = sum;
                    from[n] = c;
                    open.push(Reverse((key(sum, self.at(next)), next)));
                }
            }
        }
        None
    }

    /// The middle of a road that is here.
    fn road_at(&self, p: DVec2) -> Option<DVec2> {
        let on = |w: &Way| {
            let (a, d) = (w.stretch.a, w.stretch.b - w.stretch.a);
            a + d * ((p - a).dot(d) / d.length_squared().max(1e-9)).clamp(0.0, 1.0)
        };
        self.roads.iter().filter(|w| w.stretch.gap(p) < 0.75 * CELL_M).map(on).min_by(|a, b| a.distance(p).total_cmp(&b.distance(p)))
    }

    /// Without the corners of the squares, but not into what it went around.
    fn smooth(&mut self, line: &mut [DVec2]) {
        for _ in 0..8 {
            let old = line.to_vec();
            for k in 1..line.len() - 1 {
                let p = old[k] * 0.5 + (old[k - 1] + old[k + 1]) * 0.25;
                if self.hard(self.cell_of(p)).is_finite() && !self.is_taken(p, 3.0) {
                    line[k] = p;
                }
            }
        }
    }
}
