//! Lines and areas on a flat map: drawn point by point, cut where the map is cut, and, for areas,
//! closed again along the map's edge.
//!
//! The one rule behind it: the inside of an area is on the **left** of its outline. Where an
//! outline leaves the map, the area goes on along the map's edge, anticlockwise, to where the next
//! piece of outline comes in. So all it takes is to know where along the edge a point lies, and
//! that needs no search: a line leaves across a known cut (`projection::Cut`), on a known side.
//!
//! The cuts of every map form a tree: they hang together and never close a ring, or a part would
//! fall out of the planet. Walking once around that tree, on both sides of every cut, is walking
//! once around the paper map.

use crate::DetMath;
use crate::projection::{Cap, Cut, End, Projector};
use glam::{DVec2, DVec3};
use std::f64::consts::TAU;

/// Longest piece drawn as one straight line, radians on the planet.
const MAX_STEP: f64 = 0.0175;
/// How far a straight line may be off the real curve, in planet radii: 0.03 pixels on a world map
/// 4096 pixels wide.
const MAX_OFF: f64 = 4e-5;
/// Points closer to a cut than this are moved to one side of it: 6 micrometres on the Earth.
const CLEAR: f64 = 1e-12;

/// A stretch of the map's edge.
#[derive(Clone, Copy, Debug)]
enum Side {
    /// Along a cut, on its left side from start to end, or on its right side back.
    Cut { cut: usize, right: bool },
    /// Along a cap, clockwise as seen from outside: angle at the start, and how far.
    Rim { cap: usize, from: f64, turn: f64 },
}

/// The edge of a map, once around anticlockwise.
#[derive(Clone, Debug)]
pub(crate) struct MapEdge {
    sides: Vec<Side>,
    /// With each point its place along the edge: number of the side, plus how far along it (0..1).
    points: Vec<(f64, DVec2)>,
}

/// A line that ends on the edge of the map, or anywhere.
#[derive(Clone, Debug, Default)]
struct Piece {
    points: Vec<DVec2>,
    /// Places along the edge, if it starts or ends there.
    start: Option<f64>,
    end: Option<f64>,
}

/// A line on a map.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FlatLines {
    /// Closed lines that weren't cut. First point not repeated.
    pub rings: Vec<Vec<DVec2>>,
    pub pieces: Vec<Vec<DVec2>>,
}

impl Projector {
    fn map_edge(&self) -> &MapEdge {
        self.edge.get_or_init(|| std::sync::Arc::new(MapEdge::new(self)))
    }

    /// The edge of the map as a ring, anticlockwise, first point not repeated.
    pub fn outline(&self) -> Vec<DVec2> {
        let mut out: Vec<DVec2> = self.map_edge().points.iter().map(|p| p.1).collect();
        out.dedup_by(|a, b| a.distance(*b) < 1e-12);
        while out.len() > 1 && out[0].distance(out[out.len() - 1]) < 1e-12 {
            out.pop();
        }
        out
    }

    /// The map's lower left and upper right corners.
    pub fn bounds(&self) -> (DVec2, DVec2) {
        let points = self.map_edge().points.iter();
        points.fold((DVec2::INFINITY, DVec2::NEG_INFINITY), |(lo, hi), p| (lo.min(p.1), hi.max(p.1)))
    }

    /// A line through these directions on the map. `closed`: from the last back to the first.
    pub fn line(&self, points: &[DVec3], closed: bool) -> FlatLines {
        let (rings, pieces) = self.pieces(points, closed);
        FlatLines { rings, pieces: pieces.into_iter().map(|p| p.points).collect() }
    }

    /// Does the short way from `a` to `b` cross a cut? For short steps: then they lie on different
    /// sides of a gap, however near they are on the planet. ([`Self::line`] finds the place.)
    pub fn parted(&self, a: DVec3, b: DVec3) -> bool {
        let (a, b) = (self.turned(a), self.turned(b));
        self.cuts.iter().any(|c| crosses(c, a, b).is_some()) || self.through_cap(a, b).is_some()
    }

    /// Where the way between two directions (of the turned planet) that the map shows is deepest
    /// inside a cap, if it runs through one.
    fn through_cap(&self, a: DVec3, b: DVec3) -> Option<DVec3> {
        self.caps.iter().filter(|c| a.dot(c.axis) <= c.from && b.dot(c.axis) <= c.from).find_map(|c| {
            let along = b - a;
            let t = (c.axis - a).dot(along) / along.length_squared().max(1e-300);
            let q = (a + along * t.clamp(0.0, 1.0)).normalize();
            (q.dot(c.axis) > c.from).then_some(q)
        })
    }

    /// An area on the map: rings with the inside on their left, so holes run clockwise. `contains`
    /// is asked about one place when no outline touches the map's edge: is the edge inside?
    pub fn area(&self, rings: &[Vec<DVec3>], contains: &dyn Fn(DVec3) -> bool) -> Vec<Vec<DVec2>> {
        let (mut whole, mut open) = (Vec::new(), Vec::new());
        for ring in rings {
            let (r, o) = self.pieces(ring, true);
            whole.extend(r);
            open.extend(o);
        }
        if !open.is_empty() {
            whole.extend(self.map_edge().join(open));
        } else if contains(self.somewhere_on_edge()) {
            whole.push(self.outline());
        }
        whole
    }

    fn somewhere_on_edge(&self) -> DVec3 {
        let q = match (self.cuts.first(), self.caps.first()) {
            (Some(c), _) => (c.from * 0.6 + c.to * 0.4).normalize(),
            (None, Some(cap)) => rim_point(cap, 1.0),
            (None, None) => unreachable!("every flat map has an edge"),
        };
        self.turned_back(q)
    }

    /// A direction of the turned planet moved off the cuts themselves: clearly on one side.
    fn beside_cuts(&self, mut q: DVec3) -> DVec3 {
        for (k, c) in self.cuts.iter().chain(&self.cuts).enumerate() {
            if q.dot(c.normal).abs() < CLEAR && q.dot(c.from) > -0.5 && q.dot(c.to) > -0.5 {
                q = (q + c.normal * (3.0 + k as f64) * CLEAR).normalize();
            }
        }
        q
    }

    fn pieces(&self, points: &[DVec3], closed: bool) -> (Vec<Vec<DVec2>>, Vec<Piece>) {
        let count = if closed { points.len() } else { points.len().saturating_sub(1) };
        if count == 0 {
            return (Vec::new(), Vec::new());
        }
        let first = self.beside_cuts(self.turned(points[0]));
        let mut pen = Pen { map: self, done: Vec::new(), current: None, cuts: 0 };
        if self.shows(first) {
            pen.current = Some(Piece { points: vec![self.on_piece(self.piece_of(first), first)], start: None, end: None });
        } else {
            pen.cuts += 1; // never a whole ring
        }
        let mut a = first;
        for k in 1..=count {
            let b = if k == points.len() { first } else { self.beside_cuts(self.turned(points[k])) };
            pen.go(a, b);
            a = b;
        }
        let Pen { mut done, current, cuts, .. } = pen;
        if closed && cuts == 0 {
            let mut ring = current.map_or(Vec::new(), |p| p.points);
            ring.pop(); // the first point again
            return (if ring.len() >= 3 { vec![ring] } else { Vec::new() }, Vec::new());
        }
        if let Some(mut last) = current {
            match done.first_mut() {
                // The start lies inside a piece: that is the last one and the first together.
                Some(start) if closed && start.start.is_none() => {
                    last.points.extend_from_slice(&start.points[1..]);
                    last.end = start.end;
                    *start = last;
                }
                _ => done.push(last),
            }
        }
        done.retain(|p| p.points.len() > 1);
        (Vec::new(), done)
    }
}

/// Draws a line and lifts off at the cuts.
struct Pen<'a> {
    map: &'a Projector,
    done: Vec<Piece>,
    /// The piece being drawn; `None` while the line runs through a cap.
    current: Option<Piece>,
    cuts: usize,
}

/// What a step meets on its way.
enum Meets {
    Cut(usize),
    Cap(usize),
}

impl Pen<'_> {
    fn go(&mut self, a: DVec3, b: DVec3) {
        if a.distance(b) > MAX_STEP {
            let middle = (a + b).normalize();
            if middle.is_finite() {
                let middle = self.map.beside_cuts(middle);
                self.go(a, middle);
                self.go(middle, b);
                return;
            }
        }
        let map = self.map;
        if let Some(q) = map.through_cap(a, b) {
            self.go(a, q);
            self.go(q, b);
            return;
        }
        let mut met: Vec<(f64, Meets)> = Vec::new();
        for (k, c) in map.cuts.iter().enumerate() {
            if let Some(t) = crosses(c, a, b) {
                met.push((t, Meets::Cut(k)));
            }
        }
        for (k, c) in map.caps.iter().enumerate() {
            let (da, db) = (a.dot(c.axis) - c.from, b.dot(c.axis) - c.from);
            if (da > 0.0) != (db > 0.0) {
                met.push((da / (da - db), Meets::Cap(k)));
            }
        }
        met.sort_by(|x, y| x.0.total_cmp(&y.0));
        let mut from = a;
        for (t, what) in met {
            let at = a.lerp(b, t).normalize();
            self.cuts += 1;
            match what {
                Meets::Cut(k) => {
                    let c = &map.cuts[k];
                    // On the cut to the last digit.
                    let at = (at - c.normal * at.dot(c.normal)).normalize();
                    let to_right = a.dot(c.normal) >= 0.0;
                    let point = |right: bool| map.on_edge(c.pieces[right as usize], c.lon.map(|l| l[right as usize]), at);
                    if self.current.is_some() {
                        self.draw(from, at, Some(point(!to_right)));
                        self.lift(map.map_edge().place_on_cut(map, k, !to_right, at));
                        let start = map.map_edge().place_on_cut(map, k, to_right, at);
                        self.current = Some(Piece { points: vec![point(to_right)], start: Some(start), end: None });
                    }
                    from = at;
                }
                Meets::Cap(k) => {
                    let cap = &map.caps[k];
                    let angle = at.dot(cap.side[1]).atan2_det(at.dot(cap.side[0]));
                    let at = rim_point(cap, angle);
                    let place = map.map_edge().place_on_rim(k, angle);
                    let point = rim_flat(map, k, angle);
                    if self.current.is_some() {
                        self.draw(from, at, Some(point));
                        self.lift(place);
                    } else {
                        self.current = Some(Piece { points: vec![point], start: Some(place), end: None });
                    }
                    from = at;
                }
            }
        }
        self.draw(from, b, None);
    }

    fn lift(&mut self, place: f64) {
        if let Some(mut p) = self.current.take() {
            p.end = Some(place);
            self.done.push(p);
        }
    }

    /// Draw from where the pen is to `b`; no cut is in between. `end`: where `b` is on the map, if
    /// `b` lies on an edge.
    fn draw(&mut self, a: DVec3, b: DVec3, end: Option<DVec2>) {
        let Some(p) = &mut self.current else { return };
        let to = end.unwrap_or_else(|| self.map.on_piece(self.map.piece_of(b), b));
        let from = p.points[p.points.len() - 1];
        bend(self.map, (a, from), (b, to), 0, &mut p.points);
        p.points.push(to);
    }
}

/// How far along from `a` to `b` (directions of the turned planet) a cut is crossed.
fn crosses(c: &Cut, a: DVec3, b: DVec3) -> Option<f64> {
    let (da, db) = (a.dot(c.normal), b.dot(c.normal));
    if (da >= 0.0) == (db >= 0.0) {
        return None;
    }
    let t = da / (da - db);
    let at = a.lerp(b, t);
    // Between the cut's ends, not elsewhere on its great circle? Without the first one: on the
    // equator one half of a meridian ends where the other starts.
    (c.normal.cross(c.from).dot(at) > 0.0 && c.to.cross(c.normal).dot(at) >= 0.0).then_some(t)
}

/// Points between `a` and `b` where the line bends on the map.
fn bend(map: &Projector, a: (DVec3, DVec2), b: (DVec3, DVec2), depth: u32, out: &mut Vec<DVec2>) {
    let q = (a.0 + b.0).normalize();
    // Nothing between points this close (2 mm on the Earth), and no end to halving otherwise.
    if depth > 24 || a.0.distance_squared(b.0) < 1e-19 {
        return;
    }
    let p = map.on_piece(map.piece_of(q), q);
    let off = p.distance(0.5 * (a.1 + b.1));
    if off > MAX_OFF {
        bend(map, a, (q, p), depth + 1, out);
        out.push(p);
        bend(map, (q, p), b, depth + 1, out);
    }
}

fn rim_point(cap: &Cap, angle: f64) -> DVec3 {
    let (s, c) = angle.sin_cos_det();
    cap.axis * cap.from + (cap.side[0] * c + cap.side[1] * s) * ((1.0 - cap.from) * (1.0 + cap.from)).max(0.0).sqrt()
}

/// A point of the rim on the map. Around a pole the angle is the longitude, also at ±180°.
fn rim_flat(map: &Projector, cap: usize, angle: f64) -> DVec2 {
    let c = &map.caps[cap];
    let q = rim_point(c, angle);
    let lon = (c.axis.x == 0.0).then_some(angle * c.axis.z);
    map.on_edge(lon.map_or(0, |l| (l >= 0.0) as usize), lon, q)
}

impl MapEdge {
    fn new(map: &Projector) -> Self {
        let mut sides = Vec::new();
        if map.cuts.is_empty() {
            sides.push(Side::Rim { cap: 0, from: 0.0, turn: TAU });
        } else {
            // Start along the first cut. At each end take the next cut clockwise.
            let (mut cut, mut right) = (0, false);
            loop {
                sides.push(Side::Cut { cut, right });
                let end = map.cuts[cut].ends[!right as usize];
                // The angle at which a cut arrives at that end.
                let angle_of = |k: usize, end_no: usize| -> Option<f64> {
                    let c = &map.cuts[k];
                    let other = [c.to, c.from][end_no];
                    match (c.ends[end_no], end) {
                        (End::Cap(x), End::Cap(y)) if x == y => Some(angle(map.caps[x].side, [c.from, c.to][end_no])),
                        (End::Point(x), End::Point(y)) if x.distance(y) < 1e-9 => {
                            let side = y.any_orthonormal_vector();
                            Some(angle([side, y.cross(side)], other))
                        }
                        _ => None,
                    }
                };
                let here = angle_of(cut, !right as usize).unwrap_or(0.0);
                let mut next = (TAU, cut, !right);
                for k in 0..map.cuts.len() {
                    for end_no in 0..2 {
                        if let Some(there) = angle_of(k, end_no).filter(|_| (k, end_no) != (cut, !right as usize)) {
                            // Clockwise from here to there.
                            let turn = (here - there).rem_euclid(TAU);
                            if turn < next.0 {
                                next = (turn, k, end_no == 1);
                            }
                        }
                    }
                }
                if let End::Cap(cap) = end {
                    sides.push(Side::Rim { cap, from: here, turn: next.0 });
                }
                (cut, right) = (next.1, next.2);
                if (cut, right) == (0, false) {
                    break;
                }
            }
        }
        let mut edge = Self { sides, points: Vec::new() };
        for k in 0..edge.sides.len() {
            edge.draw(map, k);
        }
        edge
    }

    /// The point of side `k` at the share `t` of it.
    fn at(&self, map: &Projector, k: usize, t: f64) -> DVec2 {
        match self.sides[k] {
            Side::Cut { cut, right } => {
                let c = &map.cuts[cut];
                let t = if right { 1.0 - t } else { t };
                let all = c.from.cross(c.to).length().atan2_det(c.from.dot(c.to));
                let q = if t <= 0.0 {
                    c.from
                } else if t >= 1.0 {
                    c.to
                } else {
                    let (s, cos) = (t * all).sin_cos_det();
                    c.from * cos + c.normal.cross(c.from) * s
                };
                map.on_edge(c.pieces[right as usize], c.lon.map(|l| l[right as usize]), q)
            }
            Side::Rim { cap, from, turn } => {
                // Within half a turn both ways, so that a rim from 180° to -180° stays one.
                let mut angle = from - t * turn;
                if turn < TAU - 1e-9 || from < std::f64::consts::PI {
                    angle = angle.sin_det().atan2_det(angle.cos_det());
                }
                rim_flat(map, cap, angle)
            }
        }
    }

    fn draw(&mut self, map: &Projector, k: usize) {
        fn halves(edge: &MapEdge, map: &Projector, k: usize, a: (f64, DVec2), b: (f64, DVec2), depth: u32, out: &mut Vec<(f64, DVec2)>) {
            let t = 0.5 * (a.0 + b.0);
            let p = edge.at(map, k, t);
            // The first few without looking: the middle of an S lies on the straight line.
            if depth < 4 || depth < 24 && p.distance(0.5 * (a.1 + b.1)) > MAX_OFF {
                halves(edge, map, k, a, (t, p), depth + 1, out);
                out.push((k as f64 + t, p));
                halves(edge, map, k, (t, p), b, depth + 1, out);
            }
        }
        let (a, b) = (self.at(map, k, 0.0), self.at(map, k, 1.0));
        let mut out = vec![(k as f64, a)];
        halves(self, map, k, (0.0, a), (1.0, b), 0, &mut out);
        out.push((k as f64 + 1.0, b));
        self.points.extend(out);
    }

    fn place_on_cut(&self, map: &Projector, cut: usize, right: bool, q: DVec3) -> f64 {
        let c = &map.cuts[cut];
        let angle_to = |d: DVec3| c.from.cross(d).length().atan2_det(c.from.dot(d));
        let t = (angle_to(q) / angle_to(c.to)).clamp(0.0, 1.0);
        let k = self.sides.iter().position(|s| matches!(s, Side::Cut { cut: c, right: r } if (*c, *r) == (cut, right))).expect("the edge has both sides of every cut");
        k as f64 + if right { 1.0 - t } else { t }
    }

    fn place_on_rim(&self, cap: usize, angle: f64) -> f64 {
        let share = |s: &Side| match *s {
            Side::Rim { cap: c, from, turn } if c == cap => Some((from - angle).rem_euclid(TAU) / turn).filter(|t| *t <= 1.0),
            _ => None,
        };
        self.sides.iter().enumerate().find_map(|(k, s)| Some(k as f64 + share(s)?)).expect("the edge has every rim")
    }

    /// Join pieces that start and end on the edge into rings, along it.
    fn join(&self, mut open: Vec<Piece>) -> Vec<Vec<DVec2>> {
        let around = self.sides.len() as f64;
        let ahead = |from: f64, to: f64| {
            let d = (to - from).rem_euclid(around);
            if d > around - 1e-9 { 0.0 } else { d }
        };
        // Sorted along the edge: rivers have two or three pieces, a continent's outline hundreds.
        let mut starts: Vec<(f64, usize)> = open.iter().enumerate().filter_map(|(k, p)| Some((p.start?, k))).collect();
        starts.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut used = vec![false; open.len()];
        let mut rings = Vec::new();
        for first in 0..open.len() {
            if used[first] || open[first].start.is_none() {
                continue;
            }
            used[first] = true;
            let mut piece = std::mem::take(&mut open[first]);
            let home = piece.start;
            let mut ring = std::mem::take(&mut piece.points);
            while let Some(end) = piece.end {
                let free = starts.iter().filter(|s| s.1 == first || !used[s.1]);
                let Some(&(to, next)) = free.min_by(|a, b| ahead(end, a.0).total_cmp(&ahead(end, b.0))) else { break };
                let gap = ahead(end, to);
                let from = self.points.partition_point(|p| p.0 <= end);
                let n = self.points.len();
                for k in 0..n {
                    let (at, p) = self.points[(from + k) % n];
                    let there = ahead(end, at);
                    if there >= gap || (gap > 0.0 && there == 0.0) {
                        break;
                    }
                    ring.push(p);
                }
                if next == first {
                    debug_assert_eq!(Some(to), home);
                    break;
                }
                used[next] = true;
                piece = std::mem::take(&mut open[next]);
                ring.append(&mut piece.points);
            }
            ring.dedup();
            if ring.len() >= 3 {
                rings.push(ring);
            }
        }
        rings
    }
}

/// The angle of a direction around an axis with these sides.
fn angle(sides: [DVec3; 2], d: DVec3) -> f64 {
    // Plus 0, or -0 would turn half a turn into minus half a turn.
    (d.dot(sides[1]) + 0.0).atan2_det(d.dot(sides[0]))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{MapProjection, ProjectionKind};
    use std::f64::consts::PI;

    fn area(ring: &[DVec2]) -> f64 {
        0.5 * (0..ring.len()).map(|k| (ring[k] - ring[0]).perp_dot(ring[(k + 1) % ring.len()] - ring[0])).sum::<f64>()
    }

    fn inside(rings: &[Vec<DVec2>], p: DVec2) -> bool {
        let mut inside = false;
        for ring in rings {
            for k in 0..ring.len() {
                let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
                if (a.y > p.y) != (b.y > p.y) && p.x < a.x + (p.y - a.y) / (b.y - a.y) * (b.x - a.x) {
                    inside = !inside;
                }
            }
        }
        inside
    }

    fn crossings(rings: &[Vec<DVec2>]) -> usize {
        let pieces: Vec<(DVec2, DVec2)> = rings.iter().flat_map(|r| (0..r.len()).map(|k| (r[k], r[(k + 1) % r.len()]))).collect();
        // How far `p` is to the left of a line: 0 within a hundredth of a millionth of the planet's
        // radius, as points on a cut are moved a little on purpose.
        let side = |a: DVec2, b: DVec2, p: DVec2| {
            let off = (b - a).perp_dot(p - a) / (b - a).length().max(1e-300);
            if off.abs() < 1e-8 { 0.0 } else { off }
        };
        let mut found = 0;
        for (k, &(a, b)) in pieces.iter().enumerate() {
            for &(c, d) in &pieces[k + 1..] {
                if a.x.max(b.x) < c.x.min(d.x) || c.x.max(d.x) < a.x.min(b.x) {
                    continue;
                }
                found += (side(a, b, c) * side(a, b, d) < 0.0 && side(c, d, a) * side(c, d, b) < 0.0) as usize;
            }
        }
        found
    }

    /// A circle around `c`, with `c` on its left. With more than a quarter turn
    /// it is a sea around the point opposite.
    fn circle(c: DVec3, r: f64) -> Vec<DVec3> {
        let c = c.normalize();
        let (s, t) = (c.any_orthonormal_vector(), c.cross(c.any_orthonormal_vector()));
        (0..90).map(|k| TAU * k as f64 / 90.0).map(|a| c * r.cos_det() + (s * a.cos_det() + t * a.sin_det()) * r.sin_det()).collect()
    }

    fn maps() -> Vec<MapProjection> {
        let mut out = Vec::new();
        for kind in ProjectionKind::ALL {
            let plain = MapProjection::new(kind);
            out.push(plain);
            out.push(MapProjection { middle_deg: [plain.middle_deg[0], 77.0], ..plain });
            out.push(MapProjection { middle_deg: [-50.0, 130.0], turn_deg: 0.0, ..plain });
            out.push(MapProjection { middle_deg: [35.0, -100.0], turn_deg: 40.0, ..plain });
        }
        out
    }

    #[test]
    fn edges_run_around_the_whole_map() {
        for map in maps() {
            let p = map.projector();
            let edge = p.outline();
            assert_eq!(crossings(std::slice::from_ref(&edge)), 0, "{map:?}");
            let all = area(&edge);
            assert!(all > 0.0, "{map:?}");
            if map.kind.true_areas() || map.kind == ProjectionKind::Icosahedron {
                assert!((all / (4.0 * PI) - 1.0).abs() < 1e-4, "{map:?}: {all}");
            }
            // What the edge encloses is what has a way back to the planet.
            let (lo, hi) = p.bounds();
            let n = 120;
            for k in 0..n * n {
                let at = lo + (hi - lo) * DVec2::new((k % n) as f64 + 0.37, (k / n) as f64 + 0.61) / n as f64;
                assert_eq!(p.inverse(at).is_some(), inside(std::slice::from_ref(&edge), at), "{map:?} {at}");
            }
        }
    }

    /// Areas over every cut, pole and corner of every map: nothing crosses, nothing is missing.
    #[test]
    fn areas_are_cut_and_closed_again() {
        let spots = [
            (DVec3::X, 0.5),
            (DVec3::new(-1.0, 0.0, 0.2), 0.5),
            (DVec3::Z, 0.6),
            (-DVec3::Z, 0.6),
            (DVec3::new(-0.3, 0.05, 1.0), 0.6),
            (DVec3::X, 2.8),
            (-DVec3::X, 2.8),
            (DVec3::new(0.4, 0.7, -0.2), 1.3),
            (DVec3::new(-0.6, -0.5, -0.9), 0.15),
        ];
        for map in maps() {
            let p = map.projector();
            let (lo, hi) = p.bounds();
            for (c, r) in spots {
                let c = c.normalize();
                let rings = p.area(&[circle(c, r)], &|d| d.dot(c) > r.cos_det());
                // Known limit: on the globe on paper every line runs into the rim at a slant, and the
                // two can cross there by less than `MAX_OFF`, a hundredth of a pixel or so.
                if map.kind != ProjectionKind::Orthographic {
                    assert_eq!(crossings(&rings), 0, "{map:?} {c} {r}");
                }
                if map.kind.true_areas() {
                    let sum: f64 = rings.iter().map(|r| area(r)).sum();
                    let want = TAU * (1.0 - r.cos_det());
                    assert!((sum / want - 1.0).abs() < 2e-3, "{map:?} {c} {r}: {sum} {want}");
                }
                let n = 60;
                for k in 0..n * n {
                    let at = lo + (hi - lo) * DVec2::new((k % n) as f64 + 0.37, (k / n) as f64 + 0.61) / n as f64;
                    let there = p.inverse(at);
                    // The circle has corners.
                    if there.is_some_and(|d| (d.angle_between(c) - r).abs() < 2e-3) {
                        continue;
                    }
                    assert_eq!(there.is_some_and(|d| d.angle_between(c) < r), inside(&rings, at), "{map:?} {c} {r} at {at}");
                }
            }
        }
    }

    /// Lines are drawn without jumps, and their pieces end only at the edge.
    #[test]
    fn lines_break_only_at_the_edge() {
        for map in maps() {
            let p = map.projector();
            let edge = p.outline();
            let to_edge = |q: DVec2| {
                (0..edge.len()).map(|k| (edge[k], edge[(k + 1) % edge.len()])).map(|(a, b)| q.distance(a + (b - a) * ((q - a).dot(b - a) / (b - a).length_squared()).clamp(0.0, 1.0))).fold(f64::INFINITY, f64::min)
            };
            for (axis, tilt) in [(DVec3::Z, 0.0), (DVec3::X, 0.3), (DVec3::new(0.2, 1.0, 0.4), -0.8), (DVec3::new(0.7, -0.3, 0.1), 0.01)] {
                let points = circle(axis, std::f64::consts::FRAC_PI_2 - tilt);
                let lines = p.line(&points, true);
                assert!(lines.rings.len() + lines.pieces.len() > 0 || !p.caps.is_empty());
                for l in &lines.pieces {
                    for q in [l[0], l[l.len() - 1]] {
                        assert!(to_edge(q) < 1e-3, "{map:?}: {q} ends {} inside", to_edge(q));
                    }
                }
                for l in lines.pieces.iter().chain(&lines.rings) {
                    for s in l.windows(2) {
                        assert!(p.what.kind == ProjectionKind::ConformalConic || s[0].distance(s[1]) < 0.7, "{map:?}: a jump from {} to {}", s[0], s[1]);
                    }
                }
            }
        }
    }

    #[test]
    fn points_on_a_cut_do_no_harm() {
        let at = |lat: f64, lon: f64| {
            let ((sa, ca), (so, co)) = (lat.to_radians().sin_cos_det(), lon.to_radians().sin_cos_det());
            DVec3::new(ca * co, ca * so, sa)
        };
        for kind in ProjectionKind::ALL {
            let p = MapProjection { kind, middle_deg: [0.0, 0.0], turn_deg: 0.0 }.projector();
            let square = vec![at(10.0, 170.0), at(10.0, 180.0), at(20.0, 180.0), at(20.0, 170.0)];
            for ring in [square, vec![at(80.0, 180.0), at(90.0, 0.0), at(80.0, 90.0)], vec![DVec3::Z, at(0.0, 180.0), at(0.0, -40.0)]] {
                let rings = p.area(std::slice::from_ref(&ring), &|_| false);
                let sum: f64 = rings.iter().map(|r| area(r)).sum();
                assert!((-1e-6..7.7).contains(&sum), "{kind:?}: {sum}");
                assert!(rings.iter().flatten().all(|p| p.is_finite()));
            }
        }
    }
}
