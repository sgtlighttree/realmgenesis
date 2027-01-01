//! Borders and roads with bends. The realms are drawn on cells of 31 km, so their lines have a point
//! every 15 km or so, and up close they were straight sticks beside rivers that wind.
//!
//! A border that goes along a river lies on the river as it is drawn. Everything else is bent by
//! one field of small shifts. It depends on nothing but the place, so lines that share a stretch
//! still share it, and lines that didn't cross still don't. Two borders never take the same
//! stretch of a river, or there would be no land left between them. All this is only for
//! drawing ([`as_drawn`]), as with the rivers' lines.

use super::Alive;
use crate::close_up::CloseUp;
use crate::river_lines::{Courses, STEPS};
use crate::World;
use glam::DVec3;
use rg_erosion::RiverSegment;
use rg_geo::DetMath;
use rg_realms::{Border, BorderKind, Borders, Realms, NOBODY};
use rg_routes::Routes;
use rg_tectonics::util::{par_map_heavy, warp3};
use std::collections::{HashMap, HashSet};

/// Lengths are in radians, as the cells are: a kilometre on a planet as big as Earth.
const KM: f64 = 1.0 / 6371.0;
/// Between the points of a border.
const STEP: f64 = 4.0 * KM;
/// The longest bends, and how far they lead aside. More than this and lines would begin to fold.
const BEND: f64 = 70.0 * KM;
const ASIDE: f64 = 13.0 * KM;
/// Around towns, bridges and passes nothing moves.
const STILL: [f64; 2] = [3.0 * KM, 25.0 * KM];
/// A border this close to a river goes along it. (Borders run along the cells, and rivers are drawn up to
/// `river_lines::ASIDE_MOST` away from theirs.)
const BESIDE: f64 = 24.0 * KM;
/// The same in a close-up, whose rivers can be a cell away from the planet's.
const BESIDE_IN_CLOSE_UP: f64 = 20.0 * KM;
/// On the last stretch before that it comes over bit by bit.
const COMES_OVER: f64 = 45.0 * KM;
/// Shorter than this it only crosses the river.
const SHORTEST: f64 = 32.0 * KM;
/// Upstream land of the smallest river that takes a border along, km² on a planet as big as Earth.
const LEAST_KM2: f64 = 2.0e4;
/// It doesn't go onto a river where that comes so close to another border.
const NARROW: f64 = 6.0 * KM;
/// Except so close to its ends: others begin there.
const AT_ENDS: f64 = 20.0 * KM;
/// And its own points may be closer, so many before and after.
const NEXT: usize = 4;
/// How far from a state border (as drawn) the end of a province's may be to be moved onto it.
const ONTO_STATE: f64 = 40.0 * KM;

/// Points by the cube of space they are in, to find those less than half a cube away.
#[derive(Clone, Default)]
pub(crate) struct Near {
    /// How far to look: half a cube.
    size: f64,
    /// Only asked for one cube at a time, so their order doesn't matter.
    cubes: HashMap<[i32; 3], Vec<u32>>,
    points: Vec<DVec3>,
}

impl Near {
    pub(crate) fn new(points: Vec<DVec3>, size: f64) -> Near {
        let mut cubes: HashMap<[i32; 3], Vec<u32>> = HashMap::new();
        for (k, &p) in points.iter().enumerate() {
            cubes.entry((p / (2.0 * size)).to_array().map(|v| v.floor() as i32)).or_default().push(k as u32);
        }
        Near { size, cubes, points }
    }

    /// The points in the cubes around, among them all that are less than the size away.
    fn around(&self, d: DVec3) -> impl Iterator<Item = u32> {
        // In each direction its own cube and the one it is closer to.
        let near = (d / (2.0 * self.size)).to_array().map(|v| {
            let own = v.floor();
            [own as i32, if v - own < 0.5 { own as i32 - 1 } else { own as i32 + 1 }]
        });
        let cubes = (0..8).map(move |k| [near[0][k & 1], near[1][k >> 1 & 1], near[2][k >> 2]]);
        cubes.filter_map(|cube| self.cubes.get(&cube)).flatten().copied()
    }

    /// The nearest point and how far it is, if that is less than the size.
    pub(crate) fn nearest(&self, d: DVec3) -> Option<(usize, f64)> {
        let mut best = (self.size, None);
        for p in self.around(d) {
            let far = self.points[p as usize].distance(d);
            if far < best.0 || far == best.0 && best.1.is_some_and(|b| p < b) {
                best = (far, Some(p));
            }
        }
        best.1.map(|p| (p as usize, best.0))
    }
}

/// The small shift at each place.
struct Bends {
    salt: u32,
    still: Near,
}

impl Bends {
    fn new(seed: u64, still: Vec<DVec3>) -> Bends {
        Bends { salt: rg_noise::salt(seed, 0x62_656e64), still: Near::new(still, STILL[1]) }
    }

    fn at(&self, d: DVec3) -> DVec3 {
        let free = self.still.nearest(d).map_or(1.0, |(_, far)| ((far - STILL[0]) / (STILL[1] - STILL[0])).clamp(0.0, 1.0));
        rounded(d + warp3(d, self.salt, 1.0 / BEND, 4) * (ASIDE * free * free * (3.0 - 2.0 * free)))
    }
}

/// To 6 m, so that the points take less room in a file.
fn rounded(d: DVec3) -> DVec3 {
    (d.normalize() * 1.0e6).round() / 1.0e6
}

/// The large rivers as they are drawn.
#[derive(Clone, Default)]
struct Rivers {
    near: Near,
    /// The point after each one on the way down.
    next: Vec<Option<u32>>,
    /// They all lie within this of the first point.
    across: f64,
}

impl Rivers {
    fn new(rivers: &[RiverSegment], radius_m: f64) -> Rivers {
        // As precise as in a file, so that a loaded world gives the same borders.
        let as_saved = |d: DVec3| d.as_vec3().as_dvec3();
        // The small ones too: a river's course depends on all that flows into it.
        let all: Vec<RiverSegment> = rivers.iter().map(|r| RiverSegment { from: as_saved(r.from), to: as_saved(r.to), ..*r }).collect();
        let courses = Courses::new(&all, &[]);
        let drawn: Vec<usize> = courses.drawn().filter(|&i| all[i].area_km2 as f64 >= least_km2(radius_m)).collect();
        let mut first = vec![None; all.len()];
        drawn.iter().enumerate().for_each(|(k, &i)| first[i] = Some((k * STEPS) as u32));
        let (mut points, mut next) = (Vec::new(), Vec::new());
        for &i in &drawn {
            let reach = courses.reach(i);
            for k in 0..STEPS {
                points.push(reach.at(k as f64 / STEPS as f64));
                next.push(if k + 1 < STEPS { Some(points.len() as u32) } else { courses.next(i).and_then(|j| first[j]) });
            }
        }
        Rivers { near: Near::new(points, BESIDE), next, across: 2.0 }
    }

    /// Those of a close-up.
    fn in_close_up(c: &CloseUp) -> Rivers {
        let (points, next) = c.courses(least_km2(c.window.radius_m) as f32);
        Rivers { near: Near::new(points, BESIDE_IN_CLOSE_UP), next, across: 1.5 * c.window.size_m / c.window.radius_m }
    }

    /// Along the water from one point to another: down one river and, if they are on two that meet,
    /// up the other.
    fn between(&self, from: usize, to: usize, longest: f64) -> Option<Vec<u32>> {
        let down = |k: usize| {
            let mut length = 0.0;
            let mut at = k as u32;
            std::iter::successors(Some(at), move |&p| {
                let n = self.next[p as usize]?;
                length += self.near.points[at as usize].distance(self.near.points[n as usize]);
                at = n;
                (length < longest).then_some(n)
            })
        };
        let a: Vec<u32> = down(from).collect();
        let mut b: Vec<u32> = Vec::new();
        for p in down(to) {
            b.push(p);
            if let Some(k) = a.iter().position(|&q| q == p) {
                return Some(a[..k].iter().chain(b.iter().rev()).copied().collect());
            }
        }
        None
    }

    fn line(&self, way: &[u32]) -> Vec<DVec3> {
        way.iter().map(|&k| self.near.points[k as usize]).collect()
    }
}

fn least_km2(radius_m: f64) -> f64 {
    LEAST_KM2 * (radius_m * KM / 1000.0).powi_det(2)
}

fn length(line: &[DVec3]) -> f64 {
    line.windows(2).map(|p| p[0].distance(p[1])).sum()
}

/// The line as a curve through its points, with a point about every `STEP`.
fn curved(line: &[DVec3]) -> Vec<DVec3> {
    let last = line.len() - 1;
    let closed = last > 2 && line[0] == line[last];
    let before = if closed { line[last - 1] } else { 2.0 * line[0] - line[1] };
    let after = if closed { line[1] } else { 2.0 * line[last] - line[last - 1] };
    let at = |k: usize| match k {
        0 => before,
        k if k > last + 1 => after,
        k => line[k - 1],
    };
    let mut out = vec![line[0]];
    for k in 1..=last {
        let (p0, p1, p2, p3) = (at(k - 1), at(k), at(k + 1), at(k + 2));
        let steps = (p1.distance(p2) / STEP).ceil().max(1.0) as usize;
        for s in 1..steps {
            let t = s as f64 / steps as f64;
            out.push(0.5 * ((2.0 * p1) + (p2 - p0) * t + (2.0 * p0 - 5.0 * p1 + 4.0 * p2 - p3) * (t * t) + (3.0 * p1 - p0 - 3.0 * p2 + p3) * (t * t * t)));
        }
        out.push(p2);
    }
    out
}

/// A stretch of a line that goes along a river: the first and last point the river takes the place
/// of, and the points of the river between.
type Along = (usize, usize, Vec<u32>);

/// Find the stretches of `line` that go along a river. `free`: may the points from the first to the
/// second go this way?
fn along_rivers(line: &[DVec3], rivers: &Rivers, free: &dyn Fn(usize, usize, &[DVec3]) -> bool) -> Vec<Along> {
    /// So many points in between may be further away.
    const GAP: usize = 3;
    let near: Vec<Option<(usize, f64)>> = line.iter().map(|&p| rivers.near.nearest(p)).collect();
    let mut runs: Vec<(usize, usize)> = Vec::new();
    // The ends of a line belong to others too.
    for k in (1..line.len().saturating_sub(1)).filter(|&k| near[k].is_some()) {
        match runs.last_mut() {
            Some(r) if k - r.1 <= GAP + 1 => r.1 = k,
            _ => runs.push((k, k)),
        }
    }
    let mut out = Vec::new();
    runs.reverse();
    while let Some((a, b)) = runs.pop() {
        let far = |k: &usize| near[*k].map_or(f64::MAX, |n| n.1);
        let closest = |mut of: std::ops::RangeInclusive<usize>| {
            let first = of.next()?;
            Some(of.fold(first, |p, q| if far(&q) < far(&p) { q } else { p }))
        };
        // Go over to the river where it is closest.
        let (Some(from), Some(to)) = (closest(a..=b.min(a + GAP)), closest(a.max(b.saturating_sub(GAP))..=b)) else { continue };
        if from >= to {
            continue;
        }
        let stretch = &line[from..=to];
        let long = length(stretch);
        if long < SHORTEST {
            continue;
        }
        let (Some(p), Some(q)) = (near[from], near[to]) else { continue };
        let way = rivers.between(p.0, q.0, 2.0 * long + 4.0 * rivers.near.size).filter(|way| {
            let way = rivers.line(way);
            let all_beside = |a: &[DVec3], b: &[DVec3]| a.iter().all(|p| b.iter().any(|q| q.distance(*p) < 1.7 * rivers.near.size));
            // Both ways round: a border can also go up one bank and come back on the other.
            way.len() > 1 && (0.5 * long..1.7 * long + rivers.near.size).contains(&length(&way)) && all_beside(&way, stretch) && all_beside(stretch, &way) && free(from, to, &way)
        });
        match way {
            Some(way) => out.push((from, to, way)),
            // Two rivers one after the other, perhaps.
            None => {
                let middle = (a + b) / 2;
                runs.push((middle + 1, b));
                runs.push((a, middle));
            }
        }
    }
    out
}

/// For the points of a river: the border that lies there or close by, and up to which of its points.
type Taken = Vec<Option<(u32, usize)>>;

/// Leave out what comes close to a stretch another border has, and take the rest for border `me`.
fn take(runs: &mut Vec<Along>, me: u32, line: &[DVec3], rivers: &Rivers, taken: &mut Taken) {
    let ends = [line[0], line[line.len() - 1]];
    runs.retain(|(from, to, way)| {
        let points = &rivers.near.points;
        let others = |k: u32| taken[k as usize].is_some_and(|(of, until)| of != me || until + NEXT < *from);
        let free = !way.iter().any(|&k| others(k) && ends.iter().all(|e| e.distance(points[k as usize]) > AT_ENDS));
        if free {
            for &k in way {
                let at = points[k as usize];
                for q in rivers.near.around(at).filter(|&q| points[q as usize].distance(at) < NARROW) {
                    let one = &mut taken[q as usize];
                    if one.is_none_or(|(of, _)| of == me) {
                        *one = Some((me, *to));
                    }
                }
            }
        }
        free
    });
}

/// The line with these stretches laid on the river. Its ends stay.
fn onto_rivers(mut line: Vec<DVec3>, runs: &[Along], rivers: &Rivers) -> Vec<DVec3> {
    let runs: Vec<(usize, usize, Vec<DVec3>)> = runs.iter().map(|(from, to, way)| (*from, *to, rivers.line(way))).collect();
    // Before and after each: the nearer to the river, the more of the way over to it.
    let mut free = 1; // the first point belongs to other lines too
    for (k, (from, to, way)) in runs.iter().enumerate() {
        let until = runs.get(k + 1).map_or(line.len() - 1, |r| r.0);
        let over = [way[0] - line[*from], way[way.len() - 1] - line[*to]];
        come_over(&mut line, (free..*from).rev(), *from, over[0]);
        come_over(&mut line, *to + 1..until, *to, over[1]);
        free = *to + 1;
    }
    let mut out = Vec::with_capacity(line.len());
    let mut done = 0;
    for (from, to, way) in runs {
        out.extend(&line[done..from]);
        out.extend(way.into_iter().map(rounded));
        done = to + 1;
    }
    out.extend(&line[done..]);
    out.dedup();
    out
}

/// Shift the points `at`, one after the other on the way from point `start`, by less and less of `by`.
/// Nothing is left of it at the last one.
fn come_over(line: &mut [DVec3], at: impl Iterator<Item = usize>, start: usize, by: DVec3) {
    let mut way = 0.0;
    let mut before = line[start];
    let mut points = Vec::new();
    for k in at {
        way += line[k].distance(before);
        before = line[k];
        points.push((k, way));
        if way > COMES_OVER {
            break;
        }
    }
    for (k, far) in points {
        let t = 1.0 - (far / way).min(1.0);
        line[k] = rounded(line[k] + by * (t * t * (3.0 - 2.0 * t)));
    }
}

/// Where all the lines are, to keep them apart.
struct Space {
    near: Near,
    /// Where the points of each line begin.
    first: Vec<usize>,
}

impl Space {
    fn new(lines: &[&[DVec3]], others: &[DVec3]) -> Space {
        let first = lines.iter().scan(0, |n, l| Some(std::mem::replace(n, *n + l.len()))).collect();
        Space { near: Near::new(lines.iter().copied().chain([others]).flatten().copied().collect(), NARROW), first }
    }

    /// Is there land beside `way`, which is to replace the points `from..=to` of line `k`?
    fn is_free(&self, k: usize, from: usize, to: usize, way: &[DVec3]) -> bool {
        let end = |p: &DVec3| [self.first[k], self.first.get(k + 1).map_or(self.near.points.len(), |&n| n) - 1].into_iter().any(|e| self.near.points[e].distance(*p) < AT_ENDS);
        let own = self.first[k] + from.saturating_sub(NEXT)..=self.first[k] + to + NEXT;
        // At the ends of a line others begin.
        way.iter().filter(|p| !end(p)).all(|&p| !self.near.around(p).any(|i| !own.contains(&(i as usize)) && self.near.points[i as usize].distance(p) < NARROW))
    }
}

/// Everything that shapes a border.
struct Shaping {
    bends: Bends,
    /// The planet's, then those of the close-ups: there the borders go along their own rivers.
    rivers: Vec<Rivers>,
}

impl Shaping {
    fn nothing_taken(&self) -> Vec<Taken> {
        self.rivers.iter().map(|r| vec![None; r.next.len()]).collect()
    }

    /// Give the lines their bends and lay them on rivers. Their ends only get the bends. `others`:
    /// points of borders that are drawn already.
    fn shape(&self, borders: &mut [&mut Border], others: &[DVec3], taken: &mut [Taken]) {
        // Another number for each border, also after those that are drawn already.
        let first = others.len() as u32;
        let bent = par_map_heavy(borders.len(), |k| {
            let b: &Border = borders[k];
            // Nobody sees those on the water.
            let line = if b.kind == BorderKind::Water { b.line.clone() } else { curved(&b.line) };
            line.into_iter().map(|p| self.bends.at(p)).collect()
        });
        borders.iter_mut().zip(bent).for_each(|(b, line)| b.line = line);
        for (r, taken) in self.rivers.iter().zip(taken) {
            let Some(&middle) = r.near.points.first() else { continue };
            let lines: Vec<&[DVec3]> = borders.iter().map(|b| if b.kind == BorderKind::Water { &[][..] } else { &b.line[..] }).collect();
            let space = Space::new(&lines, others);
            let runs = par_map_heavy(lines.len(), |k| {
                let near = lines[k].iter().any(|p| p.distance(middle) < r.across);
                if near { along_rivers(lines[k], r, &|from, to, way| space.is_free(k, from, to, way)) } else { Vec::new() }
            });
            for (k, (b, mut runs)) in borders.iter_mut().zip(runs).enumerate() {
                take(&mut runs, first + k as u32, &b.line, r, taken);
                if !runs.is_empty() {
                    b.line = onto_rivers(std::mem::take(&mut b.line), &runs, r);
                }
            }
        }
    }
}

/// The people as they are drawn, with bends in their borders and roads. `None` if nobody lives there.
/// What the world keeps are the plain lines: they are the same at every detail.
pub fn as_drawn(w: &World) -> Option<Alive> {
    let mut a = w.alive.clone()?;
    let seed = w.params.tectonics.seed;
    let mut rivers = vec![Rivers::new(w.hydrology.as_ref().map_or(&[], |h| &h.rivers), w.params.tectonics.radius_m)];
    rivers.extend(par_map_heavy(w.close_ups.len(), |k| Rivers::in_close_up(&w.close_ups[k])));
    let shaping = Shaping { bends: Bends::new(seed, a.society.settlements.iter().map(|t| t.dir).collect()), rivers };
    let all = |b: &mut Borders, taken: &mut [Taken]| shaping.shape(&mut b.lines.iter_mut().collect::<Vec<_>>(), &[], taken);
    all(&mut a.realms.culture_borders, &mut shaping.nothing_taken());
    all(&mut a.religion_borders, &mut shaping.nothing_taken());
    let mut taken = shaping.nothing_taken();
    all(&mut a.realms.state_borders, &mut taken);
    provinces(&mut a.realms, &shaping, &mut taken);
    roads(seed, &mut a.routes);
    Some(a)
}

/// The provinces' borders, once those of the states are drawn: where they are the same border they
/// become the same line, and the others end on it.
fn provinces(r: &mut Realms, shaping: &Shaping, taken: &mut [Taken]) {
    let bits = |p: DVec3| p.to_array().map(f64::to_bits);
    let ends = |b: &Border| [b.line[0], b.line[b.line.len() - 1]];
    let state = |o: u16| r.provinces.get(o as usize).map_or(NOBODY, |p| p.state);
    let between_states = |b: &Border| state(b.left) != state(b.right);
    let on_states = Near::new(r.state_borders.lines.iter().flat_map(|b| b.line.iter().copied()).collect(), ONTO_STATE);
    // Where the ends go. All lines that meet there go along.
    let mut moved: HashMap<[u64; 3], DVec3> = HashMap::new();
    let mut used: HashSet<[u64; 3]> = HashSet::new();
    for p in r.province_borders.lines.iter().filter(|b| between_states(b)).flat_map(ends) {
        if moved.contains_key(&bits(p)) {
            continue;
        }
        // No two to the same place, or an outline would touch itself there.
        let bent = shaping.bends.at(p);
        let free = on_states.around(bent).map(|k| on_states.points[k as usize]).filter(|q| !used.contains(&bits(*q)));
        let to = free.map(|q| (q.distance(bent), q)).min_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.to_array().partial_cmp(&b.1.to_array()).expect("no NaN")));
        let to = to.map_or(bent, |t| t.1);
        used.insert(bits(to));
        moved.insert(bits(p), to);
    }
    let as_states: Vec<Option<Vec<DVec3>>> = par_map_heavy(r.province_borders.lines.len(), |k| {
        let b = &r.province_borders.lines[k];
        let [from, to] = ends(b).map(|p| moved.get(&bits(p)));
        let (from, to, owners) = (*from?, *to?, [state(b.left), state(b.right)]);
        if !between_states(b) {
            return None;
        }
        let long = length(&b.line);
        let of_both = r.state_borders.lines.iter().filter(|s| [s.left, s.right] == owners || [s.right, s.left] == owners);
        let ways = of_both.filter_map(|s| stretch(&s.line, from, to, s.left == owners[0]));
        ways.map(|way| (length(&way) / long, way)).filter(|(share, _)| (0.4..2.5).contains(share)).min_by(|a, b| (a.0 - 1.0).abs().total_cmp(&(b.0 - 1.0).abs())).map(|(_, way)| way)
    });
    let to: Vec<[Option<DVec3>; 2]> = r.province_borders.lines.iter().map(|b| ends(b).map(|p| moved.get(&bits(p)).copied())).collect();
    let mut own: Vec<(&mut Border, [Option<DVec3>; 2])> = Vec::new();
    for ((b, as_state), to) in r.province_borders.lines.iter_mut().zip(as_states).zip(to) {
        match as_state {
            Some(line) => b.line = line,
            None => own.push((b, to)),
        }
    }
    shaping.shape(&mut own.iter_mut().map(|(b, _)| &mut **b).collect::<Vec<_>>(), &on_states.points, taken);
    for (b, [first, last]) in own {
        let line = &mut b.line;
        let n = line.len() - 1;
        if let Some(p) = first {
            let by = p - line[0];
            come_over(line, 1..n, 0, by);
            line[0] = p;
        }
        if let Some(p) = last {
            let by = p - line[n];
            come_over(line, (1..n).rev(), n, by);
            line[n] = p;
        }
    }
}

/// The part of a line between two of its points, forwards or backwards; a closed one also goes on over
/// its beginning, once around if the points are the same.
fn stretch(line: &[DVec3], from: DVec3, to: DVec3, forwards: bool) -> Option<Vec<DVec3>> {
    let mut line = line.to_vec();
    if !forwards {
        line.reverse();
    }
    let closed = line[0] == line[line.len() - 1];
    let i = line.iter().position(|&p| p == from)?;
    if closed {
        line.pop();
        line.rotate_left(i);
        line.push(from);
        let k = 1 + line[1..].iter().position(|&p| p == to)?;
        return Some(line[..=k].to_vec());
    }
    let k = line.iter().position(|&p| p == to)?;
    (i < k).then(|| line[i..=k].to_vec())
}

/// Bend the roads. Towns, bridges and passes stay where they are.
pub(crate) fn roads(seed: u64, routes: &mut Routes) {
    let towns = routes.knots.iter().filter(|k| k.town.is_some()).map(|k| k.at);
    let still = towns.chain(routes.crossings.iter().map(|c| c.at)).chain(routes.passes.iter().map(|p| p.at)).collect();
    let bends = Bends::new(seed, still);
    let of_forks: Vec<bool> = routes.knots.iter().map(|k| k.town.is_none()).collect();
    let bent = par_map_heavy(routes.roads.len(), |k| {
        let r = &routes.roads[k];
        let last = r.line.len() - 1;
        let ends = r.ends.map(|e| of_forks[e as usize]);
        let point = |(i, &p): (usize, &DVec3)| if i == 0 && !ends[0] || i == last && !ends[1] { p } else { bends.at(p) };
        r.line.iter().enumerate().map(point).collect::<Vec<_>>()
    });
    routes.roads.iter_mut().zip(bent).for_each(|(r, line)| r.line = line);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alive::tests::peopled_world;
    use std::collections::BTreeMap;

    /// A point so many kilometres east and north of 0° N, 0° E.
    fn at(east: f64, north: f64) -> DVec3 {
        DVec3::new(1.0, east * KM, north * KM).normalize()
    }

    /// From west to east, a bend every 120 km.
    fn river() -> Vec<RiverSegment> {
        let point = |k: i32| at(30.0 * k as f64, 10.0 * (k as f64 * std::f64::consts::TAU / 4.0).sin_det());
        (-10..10).map(|k| RiverSegment { from: point(k), to: point(k + 1), area_km2: 1.0e5 }).collect()
    }

    #[test]
    fn a_border_along_a_river_lies_on_it() {
        let rivers = Rivers::new(&river(), 6.371e6);
        // It comes from the north, goes along the river from west to east, and leaves to the south.
        let mut line: Vec<DVec3> = (0..8).map(|k| at(-150.0, 120.0 - 15.0 * k as f64)).collect();
        line.extend((0..20).map(|k| at(-142.0 + 15.0 * k as f64, 0.0)));
        line.extend((0..8).map(|k| at(150.0, -15.0 - 15.0 * k as f64)));
        let out = on_its_river(curved(&line), &rivers);
        assert_eq!((out[0], out[out.len() - 1]), (line[0], line[line.len() - 1]));
        let off = |p: &DVec3| rivers.near.nearest(*p).map_or(f64::MAX, |n| n.1) / KM;
        let middle: Vec<&DVec3> = out.iter().filter(|p| (p.y / KM).abs() < 100.0).collect();
        let far = middle.iter().map(|p| off(p)).fold(0.0, f64::max);
        assert!(middle.len() > 40 && far < 0.1, "{} points, {far} km off: it should go along every bend", middle.len());
        // No steps, no way back.
        for p in out.windows(3) {
            assert!(p[0].distance(p[1]) < 9.0 * KM, "a step of {} km", p[0].distance(p[1]) / KM);
            let at = |d: DVec3| [d.y / KM, d.z / KM].map(|v| v.round());
            let (a, b) = (p[1] - p[0], p[2] - p[1]);
            assert!(a.dot(b) > -0.5 * a.length() * b.length(), "back at {:?} {:?} {:?}", at(p[0]), at(p[1]), at(p[2]));
        }
        // Straight across, it stays as it is.
        let across: Vec<DVec3> = (0..40).map(|k| at(7.0, 80.0 - 4.0 * k as f64)).collect();
        assert_eq!(on_its_river(across.clone(), &rivers), across);
    }

    fn on_its_river(line: Vec<DVec3>, rivers: &Rivers) -> Vec<DVec3> {
        let runs = along_rivers(&line, rivers, &|_, _, _| true);
        onto_rivers(line, &runs, rivers)
    }

    /// Up one bank and down the other: land stays between.
    #[test]
    fn a_tongue_along_a_river_stays() {
        for reach in [BESIDE, BESIDE_IN_CLOSE_UP] {
            let mut rivers = Rivers::new(&river(), 6.371e6);
            rivers.near.size = reach;
            rivers.near = Near::new(rivers.near.points.clone(), reach);
            let north = (0..17).map(|k| at(-280.0 + 15.0 * k as f64, 9.0));
            let line = curved(&north.clone().chain(north.rev().map(|p| DVec3::new(p.x, p.y, -p.z))).collect::<Vec<_>>());
            let twice = |p: DVec3, q: DVec3| p.y * q.z - q.y * p.z;
            let area = |line: &[DVec3]| (line.windows(2).map(|p| twice(p[0], p[1])).sum::<f64>() + twice(line[line.len() - 1], line[0])).abs() / 2.0;
            let space = Space::new(&[&line], &[]);
            let mut runs = along_rivers(&line, &rivers, &|from, to, way| space.is_free(0, from, to, way));
            take(&mut runs, 0, &line, &rivers, &mut vec![None; rivers.next.len()]);
            let out = onto_rivers(line.clone(), &runs, &rivers);
            assert!(length(&out) > 0.8 * length(&line), "{} km of {}", length(&out) / KM, length(&line) / KM);
            assert!(area(&out) > 0.35 * area(&line), "{} of the land left", area(&out) / area(&line));
        }
    }

    #[test]
    fn nothing_moves_beside_a_town() {
        let bends = Bends::new(7, vec![at(0.0, 0.0)]);
        let moved = |p: DVec3| bends.at(p).distance(p) / KM;
        assert!(moved(at(1.0, 1.0)) < 0.01);
        let far: Vec<f64> = (0..400).map(|k| moved(at(40.0 + 9.0 * k as f64, 60.0))).collect();
        let (mean, most) = (far.iter().sum::<f64>() / 400.0, far.iter().copied().fold(0.0, f64::max));
        assert!((1.0..6.0).contains(&mean) && most < 14.0, "{mean} {most}");
    }

    /// Where lines meet they still do, so every territory is closed.
    #[test]
    fn borders_still_meet() {
        let a = as_drawn(&peopled_world()).unwrap();
        let bits = |p: DVec3| p.to_array().map(f64::to_bits);
        for (borders, owners) in [(&a.realms.state_borders, a.realms.states.len()), (&a.realms.province_borders, a.realms.provinces.len()), (&a.religion_borders, a.religions.len())] {
            let mut ends: BTreeMap<[u64; 3], usize> = BTreeMap::new();
            for b in &borders.lines {
                [b.line[0], b.line[b.line.len() - 1]].into_iter().for_each(|p| *ends.entry(bits(p)).or_default() += 1);
            }
            assert!(!ends.is_empty() && ends.values().all(|&n| n >= 2), "a line ends alone");
            let points: usize = borders.lines.iter().filter(|b| b.left != rg_realms::NOBODY).chain(borders.lines.iter().filter(|b| b.right != rg_realms::NOBODY)).map(|b| b.line.len() - 1).sum();
            assert_eq!((0..owners).flat_map(|o| borders.rings(o as u16)).map(|r| r.len()).sum::<usize>(), points);
        }
        // And provinces end on the border of their state.
        let points: std::collections::BTreeSet<_> = a.realms.state_borders.lines.iter().flat_map(|b| b.line.iter().map(|&p| bits(p))).collect();
        let state = |o: u16| a.realms.provinces.get(o as usize).map(|p| p.state);
        let (on, all) = a.realms.province_borders.lines.iter().filter(|b| state(b.left) != state(b.right)).fold((0, 0), |(on, all), b| (on + b.line.iter().filter(|&&p| points.contains(&bits(p))).count(), all + b.line.len()));
        assert!(on * 100 >= all * 97, "{on} of {all} points on a state border");
    }
}
