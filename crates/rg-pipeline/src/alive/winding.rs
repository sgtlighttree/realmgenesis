//! Borders and roads with bends. The realms are drawn on cells of 31 km, so their lines have a point
//! every 15 km or so, and up close they were straight sticks beside rivers that wind.
//!
//! A border that goes along a river lies on the river as it is drawn. Everything else is bent by
//! one field of small shifts. It depends on nothing but the place, so lines that share a stretch
//! still share it, and lines that didn't cross still don't. All this is only for drawing
//! ([`as_drawn`]), as with the rivers' lines.

use super::Alive;
use crate::close_up::CloseUp;
use crate::river_lines::{Courses, STEPS};
use crate::World;
use glam::DVec3;
use rg_erosion::RiverSegment;
use rg_geo::DetMath;
use rg_realms::{Border, BorderKind};
use rg_routes::Routes;
use rg_tectonics::util::{par_map_heavy, warp3};
use std::collections::HashMap;

/// Lengths are in radians, as the cells are: a kilometre on a planet as big as Earth.
const KM: f64 = 1.0 / 6371.0;
/// Between the points of a border.
const STEP: f64 = 4.0 * KM;
/// The longest bends, and how far they lead aside. More than this and lines would begin to fold.
const BEND: f64 = 70.0 * KM;
const ASIDE: f64 = 13.0 * KM;
/// Around towns, bridges and passes nothing moves.
const STILL: [f64; 2] = [3.0 * KM, 25.0 * KM];
/// A border this close to a river goes along it.
const BESIDE: f64 = 12.0 * KM;
/// The same in a close-up, whose rivers can be a cell away from the planet's.
const BESIDE_IN_CLOSE_UP: f64 = 20.0 * KM;
/// On the last stretch before that it comes over bit by bit.
const COMES_OVER: f64 = 30.0 * KM;
/// Shorter than this it only crosses the river.
const SHORTEST: f64 = 32.0 * KM;
/// Upstream land of the smallest river that takes a border along, km² on a planet as big as Earth.
const LEAST_KM2: f64 = 2.0e4;

/// Points by the cube of space they are in, to find those less than half a cube away.
#[derive(Clone, Default)]
struct Near {
    /// How far to look: half a cube.
    size: f64,
    /// Only asked for one cube at a time, so their order doesn't matter.
    cubes: HashMap<[i32; 3], Vec<u32>>,
    points: Vec<DVec3>,
}

impl Near {
    fn new(points: Vec<DVec3>, size: f64) -> Near {
        let mut cubes: HashMap<[i32; 3], Vec<u32>> = HashMap::new();
        for (k, &p) in points.iter().enumerate() {
            cubes.entry((p / (2.0 * size)).to_array().map(|v| v.floor() as i32)).or_default().push(k as u32);
        }
        Near { size, cubes, points }
    }

    /// The nearest point and how far it is, if that is less than the size.
    fn nearest(&self, d: DVec3) -> Option<(usize, f64)> {
        // In each direction its own cube and the one it is closer to.
        let near = (d / (2.0 * self.size)).to_array().map(|v| {
            let own = v.floor();
            [own as i32, if v - own < 0.5 { own as i32 - 1 } else { own as i32 + 1 }]
        });
        let mut best = (self.size, None);
        for k in 0..8 {
            let cube = [near[0][k & 1], near[1][k >> 1 & 1], near[2][k >> 2]];
            for &p in self.cubes.get(&cube).into_iter().flatten() {
                let far = self.points[p as usize].distance(d);
                if far < best.0 || far == best.0 && best.1.is_some_and(|b| p < b) {
                    best = (far, Some(p));
                }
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
        let large: Vec<RiverSegment> = rivers.iter().filter(|r| r.area_km2 as f64 >= least_km2(radius_m)).map(|r| RiverSegment { from: as_saved(r.from), to: as_saved(r.to), ..*r }).collect();
        let courses = Courses::new(&large, &[]);
        let drawn: Vec<usize> = courses.drawn().collect();
        let mut first = vec![None; large.len()];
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
    fn between(&self, from: usize, to: usize, longest: f64) -> Option<Vec<DVec3>> {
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
                let way = a[..k].iter().chain(b.iter().rev());
                return Some(way.map(|&k| self.near.points[k as usize]).collect());
            }
        }
        None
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

/// Lay the stretches of `line` that go along a river on it: each as the first and last point it takes
/// the place of, and the way between.
fn along_rivers(line: &[DVec3], rivers: &Rivers) -> Vec<(usize, usize, Vec<DVec3>)> {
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
            let beside = |p: &DVec3| stretch.iter().map(|q| q.distance(*p)).fold(f64::MAX, f64::min);
            way.len() > 1 && length(way) < 1.7 * long + rivers.near.size && way.iter().all(|p| beside(p) < 1.7 * rivers.near.size)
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

/// The line with the stretches that go along a river laid on it. Its ends stay.
fn onto_rivers(mut line: Vec<DVec3>, rivers: &Rivers) -> Vec<DVec3> {
    let runs = along_rivers(&line, rivers);
    // Before and after each: the nearer to the river, the more of the way over to it.
    let mut free = 0;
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

/// The people as they are drawn, with bends in their borders and roads. `None` if nobody lives there.
/// What the world keeps are the plain lines: they are the same at every detail.
pub fn as_drawn(w: &World) -> Option<Alive> {
    let mut a = w.alive.clone()?;
    let seed = w.params.tectonics.seed;
    let bends = Bends::new(seed, a.society.settlements.iter().map(|t| t.dir).collect());
    let rivers = Rivers::new(w.hydrology.as_ref().map_or(&[], |h| &h.rivers), w.params.tectonics.radius_m);
    // In a close-up the borders go along its own rivers.
    let finer = par_map_heavy(w.close_ups.len(), |k| Rivers::in_close_up(&w.close_ups[k]));
    let mut lines: Vec<&mut Border> = [&mut a.realms.culture_borders, &mut a.realms.state_borders, &mut a.realms.province_borders, &mut a.religion_borders].into_iter().flat_map(|b| &mut b.lines).collect();
    let drawn = par_map_heavy(lines.len(), |k| {
        let b: &Border = lines[k];
        if b.kind == BorderKind::Water {
            return b.line.iter().map(|&p| bends.at(p)).collect(); // nobody sees these
        }
        let mut line = onto_rivers(curved(&b.line).into_iter().map(|p| bends.at(p)).collect(), &rivers);
        for r in finer.iter().filter(|r| !r.next.is_empty()) {
            if line.iter().any(|p| p.distance(r.near.points[0]) < r.across) {
                line = onto_rivers(line, r);
            }
        }
        line
    });
    lines.iter_mut().zip(drawn).for_each(|(b, line)| b.line = line);
    roads(seed, &mut a.routes);
    Some(a)
}

/// Bend the roads. Towns, bridges and passes stay where they are.
fn roads(seed: u64, routes: &mut Routes) {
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
        let out = onto_rivers(curved(&line), &rivers);
        assert_eq!((out[0], out[out.len() - 1]), (line[0], line[line.len() - 1]));
        let off = |p: &DVec3| rivers.near.nearest(*p).map_or(f64::MAX, |n| n.1) / KM;
        let middle: Vec<&DVec3> = out.iter().filter(|p| (p.y / KM).abs() < 100.0).collect();
        assert!(middle.len() > 40 && middle.iter().all(|p| off(p) < 0.1), "it goes along every bend");
        // No steps, no way back.
        for p in out.windows(3) {
            assert!(p[0].distance(p[1]) < 9.0 * KM, "a step of {} km", p[0].distance(p[1]) / KM);
            assert!((p[1] - p[0]).dot(p[2] - p[1]) > 0.0);
        }
        // Straight across, it stays as it is.
        let across: Vec<DVec3> = (0..40).map(|k| at(7.0, 80.0 - 4.0 * k as f64)).collect();
        assert_eq!(onto_rivers(across.clone(), &rivers), across);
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
    }
}
