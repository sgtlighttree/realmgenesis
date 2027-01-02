//! Roads and rivers of the whole planet, found by place.

use crate::alive::rg_routes::RoadClass;
use glam::{DVec2, DVec3};
use rg_geo::CubeFace;
use rg_scenery::Frame;
use std::collections::HashMap;

/// Lines are found by tiles of this level of the cube-sphere (39 km on an Earth).
const BUCKETS: u32 = 1 << 8;
/// Corners of roads are rounded over at most so many metres to each side.
const ROUND_M: f64 = 250.0;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WayKind {
    /// From a village to a road; not one of the world's.
    Lane,
    Trail,
    Side,
    Main,
    River,
}

impl WayKind {
    pub fn of(class: RoadClass) -> Self {
        match class {
            RoadClass::Trail => Self::Trail,
            RoadClass::Side => Self::Side,
            RoadClass::Main => Self::Main,
        }
    }

    /// Of roads.
    pub fn width_m(self) -> f64 {
        match self {
            Self::Lane => 2.8,
            Self::Trail => 2.0,
            Self::Side => 4.0,
            _ => 6.5,
        }
    }
}

/// A straight piece of a road or river, in metres on a [`Frame`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stretch {
    pub a: DVec2,
    pub b: DVec2,
    /// To the left of the way at both ends, as long as half its width. Neighbours share them.
    pub side: [DVec2; 2],
}

impl Stretch {
    /// How far a place is from its edge, metres; below 0 inside.
    pub fn gap(&self, p: DVec2) -> f64 {
        let (d, q) = (self.b - self.a, p - self.a);
        let t = (q.dot(d) / d.length_squared().max(1e-9)).clamp(0.0, 1.0);
        q.distance(d * t) - self.half(t)
    }

    pub fn half(&self, t: f64) -> f64 {
        let [a, b] = self.side.map(|s| s.length());
        a + (b - a) * t
    }
}

/// A road or river near a place.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Way {
    /// Of roads of the world: the index into `routes.roads`.
    pub of: u32,
    pub kind: WayKind,
    pub stretch: Stretch,
}

struct Point {
    dir: DVec3,
    half_m: f32,
    of: u32,
}

pub(super) struct Lines {
    radius_m: f64,
    points: Vec<Point>,
    kinds: Vec<WayKind>,
    /// Bucket → the stretches (from point `i` to `i + 1`) that have their middle in it.
    buckets: HashMap<u32, Vec<u32>>,
    widest_m: f64,
    longest_m: f64,
}

fn bucket(d: DVec3) -> u32 {
    let (face, u, v) = CubeFace::from_dir(d);
    let cell = |c: f64| (((c + 1.0) * 0.5 * BUCKETS as f64).max(0.0) as u32).min(BUCKETS - 1);
    (face as u32 * BUCKETS + cell(v)) * BUCKETS + cell(u)
}

impl Lines {
    pub fn new(radius_m: f64) -> Self {
        Self { radius_m, points: Vec::new(), kinds: Vec::new(), buckets: HashMap::new(), widest_m: 0.0, longest_m: 0.0 }
    }

    fn bucket_m(&self) -> f64 {
        std::f64::consts::FRAC_PI_2 * self.radius_m / BUCKETS as f64
    }

    /// A line of directions, each with half the width there.
    pub fn add(&mut self, line: impl Iterator<Item = (DVec3, f64)>, kind: WayKind) {
        let of = self.kinds.len() as u32;
        self.kinds.push(kind);
        let long = self.bucket_m() / 8.0;
        let first = self.points.len();
        for (dir, half) in line {
            self.widest_m = self.widest_m.max(half);
            let last = self.points[first..].last().map(|p| (p.dir, p.half_m as f64));
            if let Some((from, was)) = last {
                let m = from.distance(dir) * self.radius_m;
                if m < 0.5 {
                    continue;
                }
                let parts = (m / long).ceil().max(1.0);
                self.longest_m = self.longest_m.max(m / parts);
                for k in 1..parts as u32 {
                    let t = k as f64 / parts;
                    self.points.push(Point { dir: from.lerp(dir, t).normalize(), half_m: (was + (half - was) * t) as f32, of });
                }
            }
            self.points.push(Point { dir, half_m: half as f32, of });
        }
    }

    /// Once all lines are in.
    pub fn sort(&mut self) {
        for i in 1..self.points.len() {
            let (a, b) = (&self.points[i - 1], &self.points[i]);
            if a.of == b.of {
                self.buckets.entry(bucket(a.dir + b.dir)).or_default().push(i as u32 - 1);
            }
        }
    }

    /// How many points all lines have.
    pub fn count(&self) -> usize {
        self.points.len()
    }

    /// All that come within `reach_m` of a place, always in the same order.
    pub fn near(&self, frame: &Frame, reach_m: f64) -> Vec<Way> {
        let reach = reach_m + self.widest_m + 0.5 * self.longest_m;
        // Points so close together that no bucket lies between them, also at the corners of the cube,
        // where buckets are smaller.
        let steps = (reach / (0.5 * self.bucket_m())).ceil() as i32;
        let mut here: Vec<u32> = Vec::new();
        for y in -steps..=steps {
            for x in -steps..=steps {
                here.push(bucket(frame.dir(DVec2::new(x as f64, y as f64) * (reach / steps.max(1) as f64))));
            }
        }
        here.sort_unstable();
        here.dedup();
        let mut found: Vec<u32> = here.iter().filter_map(|b| self.buckets.get(b)).flatten().copied().collect();
        found.sort_unstable();
        let way = |i: u32| {
            let i = i as usize;
            let (p, q) = (&self.points[i], &self.points[i + 1]);
            let (a, b) = (frame.at(p.dir), frame.at(q.dir));
            let of = |k: usize| self.points.get(k).filter(|o| o.of == p.of).map(|o| frame.at(o.dir));
            // At a corner the edges meet in the middle between both directions.
            let left = |at: DVec2, from: DVec2, to: DVec2, half: f32| {
                let (d, e) = ((at - from).normalize_or_zero(), (to - at).normalize_or_zero());
                let along = (d + e).normalize_or(d);
                along.perp() * (half as f64 / along.dot(if d == DVec2::ZERO { e } else { d }).max(0.6))
            };
            let before = i.checked_sub(1).and_then(of).unwrap_or(a);
            let after = of(i + 2).unwrap_or(b);
            Way { of: p.of, kind: self.kinds[p.of as usize], stretch: Stretch { a, b, side: [left(a, before, b, p.half_m), left(b, a, after, q.half_m)] } }
        };
        found.into_iter().map(way).filter(|w| w.stretch.gap(DVec2::ZERO) < reach_m).collect()
    }
}

/// The same line with its corners rounded; its ends stay.
pub(super) fn rounded(line: &[DVec3], radius_m: f64) -> Vec<DVec3> {
    const PARTS: u32 = 4;
    if line.len() < 3 {
        return line.to_vec();
    }
    let mut out = vec![line[0]];
    for w in line.windows(3) {
        let cut = |q: DVec3| {
            let m = w[1].distance(q) * radius_m;
            w[1].lerp(q, (ROUND_M / m.max(1e-3)).min(0.4))
        };
        let (from, to) = (cut(w[0]), cut(w[2]));
        for k in 0..=PARTS {
            let t = k as f64 / PARTS as f64;
            out.push(from.lerp(w[1], t).lerp(w[1].lerp(to, t), t).normalize());
        }
    }
    out.push(line[line.len() - 1]);
    out
}
